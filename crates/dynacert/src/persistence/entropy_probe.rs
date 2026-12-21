//! Conditional sign of topological entropy from noisy distance tables.
//! The net, variation, error bounds, expansivity and periodic tracing are premises.
//! The common finite test and the graph certificate are exact.
use crate::{api::q, graph::scc};
use rug::Rational as Q;
use serde_json::{json, Value};

struct Rules {
    max_sites: usize,
}

impl Rules {
    fn standard() -> Self {
        // Keep the dense adjacency and pair tables within 2^20 entries each.
        Self { max_sites: 1024 }
    }
}

fn nonnegative(v: &Value) -> Result<Q, String> {
    let a = q(v)?;
    if a < 0 {
        return Err("nonnegative distance or bound required".into());
    }
    Ok(a)
}

fn row(v: &Value, n: usize) -> Result<&[Value], String> {
    v.as_array().filter(|x| x.len() == n).map(Vec::as_slice).ok_or("square matrix required".into())
}

fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

// A cyclic component's period is the gcd of the internal edge discrepancies.
// A transient singleton has period zero and gets no residue class.
fn classes(succ: &[Vec<usize>]) -> (Vec<usize>, Vec<usize>, Vec<usize>) {
    let (comp, sizes) = scc(succ);
    let mut depth = vec![usize::MAX; succ.len()];
    let mut periods = vec![0; sizes.len()];
    for root in 0..succ.len() {
        if depth[root] != usize::MAX {
            continue;
        }
        let c = comp[root];
        depth[root] = 0;
        let mut stack = vec![root];
        while let Some(i) = stack.pop() {
            for &j in &succ[i] {
                if comp[j] != c {
                    continue;
                }
                let h = depth[i] + 1;
                if depth[j] == usize::MAX {
                    depth[j] = h;
                    stack.push(j);
                }
                periods[c] = gcd(periods[c], h.abs_diff(depth[j]));
            }
        }
    }
    (comp, depth, periods)
}

fn decide(succ: &[Vec<usize>], near: &[Vec<bool>]) -> Result<Value, String> {
    let (comp, depth, period) = classes(succ);
    let n = succ.len();
    let mut labels = Vec::with_capacity(n);
    for i in 0..n {
        let c = comp[i];
        let p = period[c];
        if p == 0 {
            labels.push(Value::Null);
            continue;
        }
        let residue = depth[i] % p;
        for j in 0..i {
            if comp[j] == c && depth[j] % p == residue && !near[j][i] {
                return Ok(json!({"case":"positive_entropy","pair":[j,i],"period":p,
                    "full_shift_iterate_upper":2*(n*n-1)}));
            }
        }
        labels.push(json!([c, residue]));
    }
    let count: usize = period.iter().sum();
    if count == 0 {
        return Err("no cyclic component in the observed graph".into());
    }
    Ok(json!({"case":"zero_entropy","classes":labels,"recurrent_points_upper":count}))
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard();
    let task = d["task"].as_str().ok_or("missing task")?;
    if !matches!(task, "search" | "verify") {
        return Err("task must be search or verify".into());
    }
    if task == "verify" && !d["certificate"].is_object() {
        return Err("missing certificate".into());
    }
    let mode = d["mode"].as_str().ok_or("missing mode")?;
    if !matches!(mode, "forward" | "bilateral") {
        return Err("mode must be forward or bilateral".into());
    }
    let n = d["site_distance"]
        .as_array()
        .filter(|x| !x.is_empty() && x.len() <= rules.max_sites)
        .map(Vec::len)
        .ok_or("invalid site count")?;
    let images = row(&d["image_distance"], n)?;
    let sites = row(&d["site_distance"], n)?;
    let r = nonnegative(&d["radius"])?;
    let w = nonnegative(&d["variation"])?;
    let e = nonnegative(&d["image_error"])?;
    let f = nonnegative(&d["site_error"])?;
    let delta = nonnegative(&d["shadow_step"])?;
    let eta = nonnegative(&d["shadow_radius"])?;
    let sigma = nonnegative(&d["expansivity"])?;
    if sigma <= 0 {
        return Err("positive expansive constant required".into());
    }
    let arc = Q::from(&r + &w) + &e;
    let close = r.clone().max(eta) * 2u32 + &f;
    let mut near = vec![vec![false; n]; n];
    let mut succ = vec![Vec::new(); n];
    for i in 0..n {
        let a = row(&images[i], n)?;
        let b = row(&sites[i], n)?;
        let mut hits_net = false;
        for j in 0..n {
            let u = nonnegative(&a[j])?;
            let v = nonnegative(&b[j])?;
            if (i == j && v > f) || (j < i && v != q(&sites[j][i])?) {
                return Err("site distance table must be symmetric with compatible diagonal".into());
            }
            if u <= Q::from(&r + &e) {
                hits_net = true;
            }
            if u <= arc {
                succ[i].push(j);
            }
            near[i][j] = v <= close;
        }
        if !hits_net {
            return Err("image misses the claimed net".into());
        }
    }
    if Q::from(&arc + &e) > delta || Q::from(&close * 2u32) >= sigma {
        return Ok(json!({"verdict":"not_concluded","reason":"insufficient_scale_bounds"}));
    }
    let cert = decide(&succ, &near)?;
    if task == "verify" && d["certificate"] != cert {
        return Err("certificate differs from the canonical graph test".into());
    }
    Ok(json!({"verdict":"proved","scope":"conditional_entropy_sign","mode":mode,
        "max_sites":rules.max_sites,"arc_threshold":arc.to_string(),"near_threshold":close.to_string(),
        "certificate":cert}))
}
