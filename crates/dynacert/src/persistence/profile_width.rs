//! Exact width criterion for finite ordered profiles.
//!
//! Level i has a nonempty population of variables with values in the
//! given finite poset. Its binary label must equal the right side of
//! its equation. Below the top each right side is isotone in all levels
//! through i+1, with no access beyond. At the top the only unrestricted
//! dependence is on the bottom, all others remain isotone at fixed bottom.
//! The question is whether one can choose equations with no solution.
//!
//! A layer with no rise can contradict itself directly. Otherwise every
//! cut needs at least the product of the rise counts strictly above it.
//! One ascending path and one potential certify each maximum rise count.
//! No external program or timing hypothesis is tested by this module.
use super::binary::{fields, index, label, natural, tuple};
use rug::Integer;
use serde_json::{json, Value};

enum Order {
    Cube,
    Dag { out: Vec<Vec<usize>>, order: Vec<usize> },
}

impl Order {
    fn read(value: Option<&Value>, n: usize) -> Result<Self, String> {
        let Some(edges) = value else {
            if !n.is_power_of_two() {
                return Err("implicit Boolean cube needs a power of two labels".into());
            }
            return Ok(Self::Cube);
        };
        let mut out = vec![vec![]; n];
        let mut incoming = vec![0usize; n];
        for pair in edges.as_array().ok_or("expected directed edges")? {
            let e = tuple(pair, 2)?;
            let i = index(&e[0], n)?;
            let j = index(&e[1], n)?;
            incoming[j] += 1;
            out[i].push(j);
        }
        let mut order: Vec<usize> = (0..n).filter(|&i| incoming[i] == 0).collect();
        let mut head = 0;
        while head < order.len() {
            for &j in &out[order[head]] {
                incoming[j] -= 1;
                if incoming[j] == 0 {
                    order.push(j);
                }
            }
            head += 1;
        }
        if order.len() != n {
            return Err("profile order contains a cycle".into());
        }
        Ok(Self::Dag { out, order })
    }

    fn has_edge(&self, x: usize, y: usize) -> bool {
        match self {
            Self::Dag { out, .. } => out[x].contains(&y),
            Self::Cube => x < y && (x ^ y).is_power_of_two(),
        }
    }

    fn visit(&self, n: usize, mut f: impl FnMut(usize, usize)) {
        match self {
            Self::Dag { out, order } => {
                for &x in order {
                    for &y in &out[x] {
                        f(x, y);
                    }
                }
            }
            Self::Cube => {
                for x in 0..n {
                    let mut remaining = (n - 1) ^ x;
                    while remaining != 0 {
                        let bit = remaining & remaining.wrapping_neg();
                        f(x, x | bit);
                        remaining -= bit;
                    }
                }
            }
        }
    }
}

struct Level<'a> {
    width: Integer,
    labels: &'a [u8],
    order: Order,
}

impl<'a> Level<'a> {
    fn read(v: &'a Value) -> Result<Self, String> {
        fields(v, &["width", "labels", "edges"])?;
        let width = natural(&v["width"])?;
        if width == 0 {
            return Err("positive level width required".into());
        }
        let labels = v["labels"].as_str().ok_or("expected label string")?.as_bytes();
        if labels.is_empty() || labels.iter().any(|b| !matches!(b, b'0' | b'1')) {
            return Err("expected nonempty binary labels".into());
        }
        let order = Order::read(v.get("edges"), labels.len())?;
        Ok(Self { width, labels, order })
    }

    fn rise(&self, x: usize, y: usize) -> usize {
        usize::from(self.labels[x] < self.labels[y])
    }

    fn find(&self) -> Value {
        let n = self.labels.len();
        let mut prev = vec![None; n];
        let mut rank = vec![0usize; n];
        let mut peak = 0;
        self.order.visit(n, |x, y| {
            let next = rank[x] + self.rise(x, y);
            if rank[y] < next {
                rank[y] = next;
                prev[y] = Some(x);
                if rank[y] > rank[peak] {
                    peak = y;
                }
            }
        });
        let mut path = vec![peak];
        while let Some(x) = prev[peak] {
            path.push(x);
            peak = x;
        }
        path.reverse();
        json!({"rank":rank,"path":path})
    }

    /// Check only a lower witness and dual differences. The potential
    /// need not be the pointwise least one produced by search.
    fn check(&self, v: &Value) -> Result<usize, String> {
        fields(v, &["rank", "path"])?;
        let n = self.labels.len();
        let rank: Vec<_> = tuple(&v["rank"], n)?.iter().map(label).collect::<Result<_, _>>()?;
        let path = v["path"]
            .as_array()
            .filter(|w| !w.is_empty() && w.len() <= n)
            .ok_or("expected a nonempty path in the profile order")?;
        let mut x = index(&path[0], n)?;
        let mut rises = 0;
        for p in &path[1..] {
            let y = index(p, n)?;
            if !self.order.has_edge(x, y) {
                return Err("path skips a required edge".into());
            }
            rises += self.rise(x, y);
            x = y;
        }
        // Bound before addition. Any forward path has fewer than n edges.
        if rank.iter().any(|&v| v > rises as u64) {
            return Err("potential exceeds attained rise count".into());
        }
        let mut valid = true;
        self.order.visit(n, |x, y| valid &= rank[x] + self.rise(x, y) as u64 <= rank[y]);
        if !valid {
            return Err("invalid potential difference".into());
        }
        Ok(rises)
    }
}

struct Rules<'a> {
    levels: Vec<Level<'a>>,
}

impl<'a> Rules<'a> {
    fn standard(v: &'a Value) -> Result<Self, String> {
        fields(v, &["levels", "certificate"])?;
        let levels = v["levels"]
            .as_array()
            .filter(|a| a.len() >= 2)
            .ok_or("at least two levels required, bottom first")?
            .iter()
            .map(Level::read)
            .collect::<Result<_, _>>()?;
        Ok(Self { levels })
    }

    fn prove(&self, certificate: &Value) -> Result<Value, String> {
        let evidence = tuple(certificate, self.levels.len())?;
        let rises: Vec<_> =
            self.levels.iter().zip(evidence).map(|(level, c)| level.check(c)).collect::<Result<_, _>>()?;
        let local = rises.iter().position(|&r| r == 0);
        let mut bottom = Integer::from(1u8);
        let mut cut = Value::Null;
        if local.is_none() {
            for i in (0..self.levels.len() - 1).rev() {
                bottom *= rises[i + 1];
                if cut.is_null() && self.levels[i].width < bottom {
                    cut = json!({"level":i,"available":self.levels[i].width.to_string(),
                            "required":bottom.to_string()});
                }
            }
        }
        Ok(json!({
            "verdict":if cut.is_null() {"proved"} else {"false"},
            "rises":rises,
            "bottom":bottom.to_string(),
            "local":local,
            "cut":cut,
            "certificate":certificate
        }))
    }
}

/// Each level has a decimal width and a zero-indexed bit string of
/// labels. Edges define a finite order by reachability. If absent, use
/// inclusion of the binary index masks. The reported cut, if any, is the
/// highest insufficient one. "bottom" is the minimum bottom width when
/// the remaining widths can be chosen freely (each at least one).
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard(d)?;
    match d.get("certificate") {
        Some(c) => rules.prove(c),
        None => {
            let cert = Value::Array(rules.levels.iter().map(Level::find).collect());
            rules.prove(&cert)
        }
    }
}
