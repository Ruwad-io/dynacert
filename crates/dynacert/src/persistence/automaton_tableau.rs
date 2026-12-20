//! Local safety of a radius-one cellular automaton on the integer line.
//! A layered diagram assigns a nonempty set of symbols to each space-time
//! address, read least significant bits first. An optional repeated layer
//! is checked by reachability for every number of repetitions, including zero.
//! The checker uses only the supplied rule and certificate. The independent
//! linear generator supplies examples and has no role in the verdict.
use serde_json::{json, Value};
use std::collections::BTreeSet;

struct Rules {
    // Two more site bits than time bits give a period of 4 * (time horizon + 1).
    site_guards: usize,
}

impl Rules {
    fn standard() -> Self {
        Self { site_guards: 2 }
    }
}

type Layer = Vec<Vec<usize>>;

struct System {
    size: usize,
    rule: Vec<usize>,
    blank: usize,
    seed: usize,
    forbidden: Vec<bool>,
}

struct Diagram {
    start: usize,
    prefix: Vec<Layer>,
    repeat: Option<Layer>,
    tail: Vec<Layer>,
    labels: Vec<Vec<usize>>,
}

fn fields(d: &Value, keys: &[&str]) -> Result<(), String> {
    let map = d.as_object().ok_or("expected an object")?;
    if keys.len() != map.len() || keys.iter().any(|&k| !map.contains_key(k)) {
        return Err(format!("expected exactly these fields: {}", keys.join(", ")));
    }
    Ok(())
}

fn array(v: &Value) -> Result<&[Value], String> {
    v.as_array().map(Vec::as_slice).ok_or_else(|| "expected an array".into())
}

fn index(v: &Value) -> Result<usize, String> {
    v.as_u64().and_then(|x| usize::try_from(x).ok()).ok_or_else(|| "expected a nonnegative integer".into())
}

fn bounded(v: &Value, limit: usize) -> Result<usize, String> {
    let x = index(v)?;
    if x >= limit {
        return Err(format!("index {x} must be less than {limit}"));
    }
    Ok(x)
}

fn symbols(v: &Value, size: usize) -> Result<Vec<usize>, String> {
    let mut result = array(v)?.iter().map(|x| bounded(x, size)).collect::<Result<Vec<_>, _>>()?;
    result.sort_unstable();
    result.dedup();
    Ok(result)
}

impl System {
    fn parse(d: &Value) -> Result<Self, String> {
        fields(d, &["mode", "alphabet", "rule", "blank", "seed", "forbidden", "certificate"])?;
        let size = index(&d["alphabet"])?;
        let values = array(&d["rule"])?;
        if size == 0 || size.checked_pow(3) != Some(values.len()) {
            return Err("expected a positive alphabet and alphabet^3 rule entries".into());
        }
        let rule = values.iter().map(|x| bounded(x, size)).collect::<Result<Vec<_>, _>>()?;
        let blank = bounded(&d["blank"], size)?;
        let seed = bounded(&d["seed"], size)?;
        let mut forbidden = vec![false; size];
        for i in symbols(&d["forbidden"], size)? {
            forbidden[i] = true;
        }
        Ok(Self { size, rule, blank, seed, forbidden })
    }

    fn update(&self, l: usize, c: usize, r: usize) -> usize {
        self.rule[(l * self.size + c) * self.size + r]
    }
}

fn layer(v: &Value, arity: usize, next_width: usize) -> Result<Layer, String> {
    let rows = array(v)?;
    if rows.is_empty() {
        return Err("empty layer".into());
    }
    rows.iter()
        .map(|row| {
            let children = array(row)?;
            if children.len() != arity {
                return Err(format!("expected {arity} children per node"));
            }
            children.iter().map(|x| bounded(x, next_width)).collect()
        })
        .collect()
}

// Parsing backwards checks every reference, including those in unreachable nodes.
fn layers(v: &[Value], arity: usize, next: &mut usize) -> Result<Vec<Layer>, String> {
    let mut result = Vec::with_capacity(v.len());
    for level in v.iter().rev() {
        let graph = layer(level, arity, *next)?;
        *next = graph.len();
        result.push(graph);
    }
    result.reverse();
    Ok(result)
}

impl Diagram {
    fn parse(d: &Value, size: usize, rules: &Rules) -> Result<Self, String> {
        fields(d, &["start", "prefix", "repeat", "tail", "labels"])?;
        let mut labels = Vec::new();
        for v in array(&d["labels"])? {
            let label = symbols(v, size)?;
            if label.is_empty() {
                return Err("empty label".into());
            }
            labels.push(label);
        }
        let mut width = labels.len();
        let guard = array(&d["tail"])?;
        if guard.len() != rules.site_guards {
            return Err(format!("expected {} site-only layers", rules.site_guards));
        }
        let tail = layers(guard, 2, &mut width)?;
        let repeat = if d["repeat"].is_null() {
            None
        } else {
            let graph = layer(&d["repeat"], 4, width)?;
            if graph.len() != width {
                return Err("repeated layer must have the width of the first site-only layer".into());
            }
            Some(graph)
        };
        let prefix = layers(array(&d["prefix"])?, 4, &mut width)?;
        let start = bounded(&d["start"], width)?;
        Ok(Self { start, prefix, repeat, tail, labels })
    }
}

/// Nodes refer, in order, to (t,x-1), (t,x), (t,x+1), (t+1,x).
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Product {
    nodes: [usize; 4],
    borrow: usize,
    carry_x: usize,
    carry_t: usize,
    zero_x: bool,
    zero_t: bool,
}

impl Product {
    fn start(start: usize) -> Self {
        Self { nodes: [start; 4], borrow: 1, carry_x: 1, carry_t: 1, zero_x: true, zero_t: true }
    }

    fn step(self, layer: &Layer, letter: usize, time: bool) -> Self {
        let x = letter % 2;
        let t = letter / 2;
        let [l, c, r, n] = self.nodes;
        let next_t = if time { (t ^ self.carry_t) * 2 } else { 0 };
        Self {
            nodes: [
                layer[l][2 * t + (x ^ self.borrow)],
                layer[c][letter],
                layer[r][2 * t + (x ^ self.carry_x)],
                layer[n][next_t + x],
            ],
            borrow: self.borrow & (1 - x),
            carry_x: self.carry_x & x,
            carry_t: if time { self.carry_t & t } else { self.carry_t },
            zero_x: self.zero_x && x == 0,
            zero_t: self.zero_t && t == 0,
        }
    }
}

struct Entry {
    node: Product,
    predecessor: Option<(usize, usize)>,
}

// The predecessor forest stores one representative per product state. No
// coordinate or time bound has to fit in a machine word.
fn reach(d: &Diagram) -> (Vec<Entry>, usize) {
    let mut history = vec![Entry { node: Product::start(d.start), predecessor: None }];
    let mut first = 0;
    for graph in &d.prefix {
        let end = history.len();
        let mut seen = BTreeSet::new();
        for i in first..end {
            for letter in 0..4 {
                let node = history[i].node.step(graph, letter, true);
                if seen.insert(node) {
                    history.push(Entry { node, predecessor: Some((i, letter)) });
                }
            }
        }
        first = end;
    }
    if let Some(graph) = &d.repeat {
        let mut seen: BTreeSet<_> = history[first..].iter().map(|entry| entry.node).collect();
        let mut i = first;
        while i < history.len() {
            for letter in 0..4 {
                let node = history[i].node.step(graph, letter, true);
                if seen.insert(node) {
                    history.push(Entry { node, predecessor: Some((i, letter)) });
                }
            }
            i += 1;
        }
    }
    (history, first)
}

fn address(history: &[Entry], mut index: usize, high: usize, guards: usize) -> Value {
    let mut site = format!("{high:0guards$b}");
    let mut time = String::new();
    while let Some((parent, letter)) = history[index].predecessor {
        site.push(if letter % 2 == 0 { '0' } else { '1' });
        time.push(if letter < 2 { '0' } else { '1' });
        index = parent;
    }
    let bits = time.len();
    if time.is_empty() {
        time.push('0');
    }
    json!({"time_bits":bits, "time_binary":time, "site_binary":site})
}

fn violation(system: &System, d: &Diagram, p: Product) -> Option<Value> {
    let [l, c, r, n] = p.nodes.map(|i| &d.labels[i]);
    if p.zero_t {
        let expected = if p.zero_x { system.seed } else { system.blank };
        if c.binary_search(&expected).is_err() {
            return Some(json!({"kind":"initial_condition","expected":expected,"label":c}));
        }
    }
    // At the last time the overflow of t+1 disables exactly this test.
    if p.carry_t == 0 {
        for &a in l {
            for &b in c {
                for &e in r {
                    let expected = system.update(a, b, e);
                    if n.binary_search(&expected).is_err() {
                        return Some(json!({"kind":"local_step","triple":[a,b,e],"expected":expected,"next_label":n}));
                    }
                }
            }
        }
    }
    None
}

fn verify(system: &System, d: &Diagram, rules: &Rules) -> Value {
    let (history, first) = reach(d);
    let mut report = json!({
        "verdict":"not concluded",
        "scope":{"min_time_bits":d.prefix.len(),"all_larger":d.repeat.is_some()},
        "product_states":history.len(),
        "terminal_states":history.len()-first,
    });
    let mut certain = None;
    let mut possible = None;
    for i in first..history.len() {
        for high in 0..1 << rules.site_guards {
            let mut p = history[i].node;
            for (j, graph) in d.tail.iter().enumerate() {
                p = p.step(graph, (high >> j) & 1, false);
            }
            if let Some(mut error) = violation(system, d, p) {
                error["address"] = address(&history, i, high, rules.site_guards);
                report["certificate_error"] = error;
                return report;
            }
            let label = &d.labels[p.nodes[1]];
            if certain.is_none() && label.iter().all(|&x| system.forbidden[x]) {
                certain = Some((i, high, label));
            } else if possible.is_none() && label.iter().any(|&x| system.forbidden[x]) {
                possible = Some((i, high, label));
            }
        }
    }
    // Only after every initial and successor inclusion holds can an entire
    // forbidden label certify a real violation. Mixed labels give no verdict.
    if let Some((i, high, label)) = certain {
        report["verdict"] = json!("false");
        report["counterexample"] = json!({"address":address(&history,i,high,rules.site_guards),"label":label});
    } else if let Some((i, high, label)) = possible {
        report["mixed_label"] = json!({"address":address(&history,i,high,rules.site_guards),"label":label});
    } else {
        report["verdict"] = json!("proved");
    }
    report
}

// For the impulse at 0, the polynomial (L z + C + R z^-1)^t over F_2
// factors over the set bits of t. Track the parity of the number of paths
// with each of the three possible signed carries (-1, 0, 1).
fn linear_step(mask: usize, letter: usize, coefficients: &[usize]) -> usize {
    let mut next = 0;
    for i in 0..3 {
        if mask & (1 << i) == 0 {
            continue;
        }
        for j in 0..3 {
            let enabled = if letter < 2 { j == 1 } else { coefficients[j] == 1 };
            if !enabled {
                continue;
            }
            // i encodes carry i-1. Coefficient j has exponent 1-j.
            let shifted = i + 2 - j;
            if shifted % 2 == letter % 2 {
                next ^= 1 << (shifted / 2);
            }
        }
    }
    next
}

fn linear(d: &Value, rules: &Rules) -> Result<Value, String> {
    fields(d, &["mode", "coefficients"])?;
    let coefficients = array(&d["coefficients"])?.iter().map(|x| bounded(x, 2)).collect::<Result<Vec<_>, _>>()?;
    if coefficients.len() != 3 {
        return Err("expected three binary coefficients in left, center, right order".into());
    }
    let make = |arity| -> Layer {
        (0..8).map(|mask| (0..arity).map(|letter| linear_step(mask, letter, &coefficients)).collect()).collect()
    };
    let labels: Vec<_> = (0_u32..8).map(|mask| [mask.count_ones() % 2]).collect();
    let rule: Vec<_> =
        (0_usize..8).map(|i| (0..3).map(|j| coefficients[j] * ((i >> (2 - j)) & 1)).sum::<usize>() % 2).collect();
    Ok(json!({
        "mode":"check", "alphabet":2, "rule":rule, "blank":0, "seed":1, "forbidden":[],
        "certificate":{
            "start":2, "prefix":[], "repeat":make(4), "tail":vec![make(2);rules.site_guards], "labels":labels
        }
    }))
}

/// "linear" returns a proposed replay input. "check" validates an arbitrary
/// diagram and decides only the claimed avoidance of the forbidden symbols.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard();
    match d["mode"].as_str() {
        Some("linear") => linear(d, &rules),
        Some("check") => {
            let system = System::parse(d)?;
            let diagram = Diagram::parse(&d["certificate"], system.size, &rules)?;
            Ok(verify(&system, &diagram, &rules))
        }
        _ => Err("expected mode 'linear' or 'check'".into()),
    }
}
