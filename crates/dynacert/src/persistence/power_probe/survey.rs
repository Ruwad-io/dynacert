//! The integer schedule and separated verifier from SurveyInteger and ReadPadding.
//! Checking uses the actual products, independently of how the schedule was found.
use super::{fields, interval, small, stages, weight, Grid, Integer, Product, Rules, Schedule, Stage, Q};
use crate::persistence::power_invariant::probe_table;
use serde_json::{json, Value};

// The constants below specify the theorem's family, filter and alphabet.
// They are not numerical solver tolerances.
const FIRST: u32 = 26;
const MAX_EXPONENT: u32 = 1024;
const MODULUS: u32 = 40_000;
const CENTRE: u32 = MODULUS / 2;
const FILTER: [i32; 21] =
    [-31, 62, -123, 244, -482, 937, -1740, 2903, -3864, 3516, -2076, 1158, -640, 353, -195, 108, -59, 33, -18, 10, -5];
const LOW: u32 = 16;
const EXTRA: u32 = 3;
const SLOTS: u32 = 170;
const ZERO: &[usize] = &[3, 0, 0, 2, 0, 2, 1]; // YAAXAXB
const ONE: &[usize] = &[3, 0, 2, 0, 2, 1]; // YAXAXB
const REP_ZERO: u32 = 257;
const REP_ONE: u32 = 256;
const CAP: u32 = 77;
// d=4, length<77*2^M, hence width<616*2^-40. The tail variation
// is <231*2^-36. Both fit between 1/150000 and 1/160000.
const GUARD: u32 = 40;
const TAIL_OFFSET: u32 = 36;
const MARGIN: i32 = 160_000;

fn threshold() -> Q {
    Q::from((7, 4112))
}

fn sign(v: &Value) -> Result<i32, String> {
    v.as_i64().filter(|x| (-1..=1).contains(x)).map(|x| x as i32).ok_or("expected -1, 0 or 1".into())
}

struct Goal {
    labels: Vec<i32>,
    tail: i32,
    last: u32,
}

impl Goal {
    fn parse(d: &Value) -> Result<Self, String> {
        let v = d["labels"]
            .as_array()
            .filter(|a| !a.is_empty() && a.len() <= (MAX_EXPONENT - FIRST + 1) as usize)
            .ok_or("invalid labels")?;
        let labels = v.iter().map(sign).collect::<Result<Vec<_>, _>>()?;
        let tail = d.get("tail").map_or(Ok(0), sign)?;
        if tail == 0 && labels.iter().all(|&x| x == 0) {
            return Err("no requested sign".into());
        }
        let last = FIRST - 1 + labels.len() as u32;
        if tail != 0 && last + TAIL_OFFSET - 1 > MAX_EXPONENT {
            return Err("tail exceeds exponent limit".into());
        }
        Ok(Self { labels, tail, last })
    }

    fn label(&self, n: u32) -> i32 {
        if n < FIRST {
            return 0;
        }
        self.labels.get((n - FIRST) as usize).copied().unwrap_or(self.tail)
    }

    fn target(&self, n: u32) -> i32 {
        let v = self.label(n);
        if n >= FIRST && v == 0 {
            self.tail
        } else {
            v
        }
    }

    fn propose(&self) -> Probe {
        let orientation = if self.tail > 0 { -1 } else { 1 };
        let mut stages: Vec<Stage> = vec![];
        let mut add = |increment: u32, length: Integer| {
            if let Some(last) = stages.last_mut().filter(|p| p.increment == increment) {
                last.length += length;
            } else {
                stages.push(Stage { increment, length });
            }
        };
        for j in (LOW..=self.last + EXTRA).rev() {
            let signal: i32 = FILTER.iter().enumerate().map(|(i, &c)| c * self.target(j + i as u32 - 10)).sum();
            let increment = (CENTRE as i32 + orientation * signal) as u32;
            debug_assert!(increment < MODULUS);
            add(increment, Integer::from(SLOTS) << (j - LOW));
        }
        add(CENTRE, Integer::from(SLOTS));
        Probe { orientation, schedule: Schedule { modulus: MODULUS, start: 0, stages } }
    }
}

struct Probe {
    orientation: i32,
    schedule: Schedule,
}

impl Probe {
    fn parse(d: &Value) -> Result<Self, String> {
        fields(d, &["orientation", "stages"])?;
        let orientation = sign(&d["orientation"])?;
        if orientation == 0 {
            return Err("orientation must be a sign".into());
        }
        let schedule = Schedule { modulus: MODULUS, start: 0, stages: stages(&d["stages"], MODULUS)? };
        Ok(Self { orientation, schedule })
    }

    fn encode(&self) -> Value {
        let stages =
            self.schedule.stages.iter().map(|p| json!([p.increment, p.length.to_string()])).collect::<Vec<_>>();
        json!({"orientation":self.orientation,"stages":stages})
    }

    fn length(&self) -> Integer {
        let ([z, o], _) = self.schedule.counts();
        z * (ZERO.len() as u32 * REP_ZERO) + o * (ONE.len() as u32 * REP_ONE) + 1
    }

    fn probability(&self, n: Option<u32>, bits: u32) -> Result<(Q, Q), String> {
        let table = probe_table(n)?.map(|a| Grid::from_matrix(&a, bits));
        let word = |symbols: &[usize]| symbols.iter().fold(table[0].unit(), |m, &k| m.then(&table[k]));
        let zero = word(ZERO).repeated(&Integer::from(REP_ZERO));
        let one = word(ONE).repeated(&Integer::from(REP_ONE));
        let product = self.schedule.run(&zero, &one).then(&table[3]);
        Ok(product.read(&[Q::new(), Q::new(), Q::new(), Q::from(1)], &[true, false, false, false]))
    }

    fn check(&self, goal: &Goal, length: &Integer, rules: &Rules) -> Result<Value, String> {
        if length >= &(Integer::from(CAP) << goal.last) {
            return Err("probe too long".into());
        }
        let count = goal.labels.iter().filter(|&&s| s != 0).count() as u64
            + if goal.tail != 0 { u64::from(TAIL_OFFSET) } else { 0 };
        if weight(&self.schedule) * count > rules.probe_cost {
            return Err("probe replay budget exceeded".into());
        }
        let bits = goal.last + GUARD;
        let mut results = Vec::new();
        let mut gap = Q::from(1);
        let mut record = |n: Value, bounds: (Q, Q), label: i32| {
            let raw =
                if label * self.orientation > 0 { bounds.0.clone() - threshold() } else { threshold() - &bounds.1 };
            if raw < gap {
                gap = raw;
            }
            results.push(json!({"exponent":n,"probability":interval(&bounds)}));
        };
        let end = if goal.tail == 0 { goal.last + 1 } else { goal.last + TAIL_OFFSET };
        for n in FIRST..end {
            let label = goal.label(n);
            if label != 0 {
                record(json!(n), self.probability(Some(n), bits)?, label);
            }
        }
        if goal.tail != 0 {
            let (lo, hi) = self.probability(None, bits)?;
            let variation = (Q::from(length) * 3u32) >> end;
            record(
                json!({"at_least":end}),
                ((lo - &variation).max(Q::new()), (hi + variation).min(Q::from(1))),
                goal.tail,
            );
        }
        let verdict = if gap >= Q::from((1, MARGIN)) { "separated" } else { "unknown" };
        Ok(json!({"verdict":verdict,"bits":bits,"threshold":threshold().to_string(),
            "margin":Q::from((1,MARGIN)).to_string(),"guaranteed_gap":gap.to_string(),
            "certificate":self.encode(),"length":length.to_string(),"bounds":results}))
    }
}

pub(super) fn run(d: &Value, rules: &Rules) -> Result<Value, String> {
    if d["task"] == "value" {
        fields(d, &["task", "certificate", "exponent"])?;
        let p = Probe::parse(&d["certificate"])?;
        let length = p.length();
        if length > (Integer::from(CAP) << MAX_EXPONENT) {
            return Err("probe exceeds evaluation limit".into());
        }
        let n = if d["exponent"] == "limit" {
            None
        } else {
            let a = small(&d["exponent"], MAX_EXPONENT)?;
            if a < FIRST {
                return Err("exponent below 26".into());
            }
            Some(a)
        };
        let bits = length.significant_bits() + GUARD;
        let bounds = p.probability(n, bits)?;
        return Ok(
            json!({"verdict":"enclosed","bits":bits,"length":length.to_string(),"probability":interval(&bounds)}),
        );
    }
    let goal = Goal::parse(d)?;
    let p = if d["task"] == "check" {
        fields(d, &["task", "labels", "tail", "certificate"])?;
        Probe::parse(&d["certificate"])?
    } else {
        fields(d, &["task", "labels", "tail"])?;
        goal.propose()
    };
    let length = p.length();
    if d["task"] == "plan" {
        return Ok(json!({"verdict":"planned","certificate":p.encode(),"length":length.to_string()}));
    }
    p.check(&goal, &length, rules)
}
