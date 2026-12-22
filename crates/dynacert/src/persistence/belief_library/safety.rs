//! Safety and eventual safety. The gap has different meanings in these two cases.
use super::supports::{Counter, Graph};
use super::{fields, index, report, support, Arm, Effort, Front, Model, Row, Rules, Q};
use crate::persistence::probability::distribution;
use serde_json::{json, Value};

impl Model {
    fn kill(&mut self, safe: &Row) {
        for a in &mut self.actions {
            for m in &mut a.signals {
                for (i, r) in m.iter_mut().enumerate() {
                    for (j, p) in r.iter_mut().enumerate() {
                        if safe[i] == 0 || safe[j] == 0 {
                            *p = Q::new()
                        }
                    }
                }
            }
        }
    }

    fn minimum(&self) -> String {
        self.actions
            .iter()
            .flat_map(|a| a.signals.iter().flatten().flatten())
            .filter(|p| **p > 0)
            .min()
            .expect("nonempty stochastic model")
            .to_string()
    }
}

fn best(model: &Model, f: &Front, prior: &Row) -> (Q, Value) {
    let (id, x) = f.best(prior);
    let plan = f.policy(model, id);
    (x, plan)
}

pub(super) fn call(d: &Value) -> Result<Value, String> {
    let verify = d["task"] == "verify";
    let discover = d["task"] == "discover";
    let safety = d["task"] == "safety";
    if verify || discover {
        fields(d, &["task", "states", "actions", "safe", "library"])?;
    } else {
        fields(d, &["task", "states", "actions", "safe", "library", "horizon", "prior", "certificate"])?;
    }
    let mut model = Model::read(d)?;
    if model.actions.is_empty() {
        return Err("safety requires at least one action".into());
    }
    let safe = support(&d["safe"], model.n)?;
    let graph = Graph::new(&model, &safe);
    if verify {
        let checked = graph.verify(&d["library"])?;
        return Ok(json!({"verdict":"valid_rules","rules":checked.len(),"library":d["library"]}));
    }
    let (prior, h) = if discover {
        (vec![], 0)
    } else {
        if model.actions.iter().any(|a| a.cost != 1) {
            return Err("quantitative safety uses unit steps".into());
        }
        let h = index(&d["horizon"], Rules::BUDGET + usize::from(safety))?;
        (distribution(&d["prior"], model.n)?, h)
    };
    let mut count = Counter::default();
    let chain = match graph.complete(&mut count) {
        Ok(chain) => chain,
        Err(reason) => {
            return Ok(json!({"verdict":"not_concluded","reason":reason,
                      "support_work":count.json(),"limits":Rules::standard()}))
        }
    };
    let library = match d.get("library") {
        Some(v) => v.clone(),
        None => graph.discover(&chain)?,
    };
    let mut checked = graph.verify(&library)?;
    checked.sort_unstable();
    if checked != chain {
        return Err("expected exactly the maximal safety supports".into());
    }
    let mut answer = json!({"verdict":"complete","library":library,
          "support_work":count.json(),"limits":Rules::standard(),
          "min_positive":model.minimum(),"block":count.rank.max(1)});
    if discover {
        return Ok(answer);
    }
    let mut effort = Effort::default();
    let a = Arm { terminal: graph.terminal(&chain), budget: h };
    if safety {
        model.kill(&safe)
    }
    let pair = Front::build(&model, &a, &mut effort).and_then(|f| {
        let next = if safety {
            Front::survival(&model, &Arm { terminal: vec![safe], budget: h }, &mut effort)
        } else {
            Front::build(&model, &Arm { budget: h + 1, ..a }, &mut effort)
        }?;
        Ok((f, next))
    });
    let (first, second) = match pair {
        Ok(pair) => pair,
        Err(reason) => {
            answer["verdict"] = json!("not_concluded");
            answer["reason"] = json!(reason);
            answer["work"] = effort.json();
            return Ok(answer);
        }
    };
    let comparison = report(&model, &first, &second, &effort, d.get("certificate"))?;
    if comparison["verdict"] == "not_concluded" {
        answer["verdict"] = json!("not_concluded");
        answer["reason"] = comparison["reason"].clone();
        answer["work"] = effort.json();
        return Ok(answer);
    }
    let fixed = comparison["upper"] == "0";
    let (x, first_policy) = best(&model, &first, &prior);
    let (y, second_policy) = best(&model, &second, &prior);
    if x > y {
        return Err("inconsistent monotonicity".into());
    }
    let (lower, upper) =
        if safety { (x.clone(), y.clone()) } else { (y.clone(), if fixed { y.clone() } else { Q::from(1) }) };
    answer["verdict"] = json!(if lower == upper { "exact" } else { "bounded" });
    answer["all_priors_exact"] = json!(fixed);
    answer["lower"] = json!(lower.to_string());
    answer["upper"] = json!(upper.to_string());
    answer["at_prior"] = json!({"first":x.to_string(),"second":y.to_string(),
        "first_plan":first_policy,"second_plan":second_policy});
    answer["comparison_kind"] = json!(if safety { "survival_gap" } else { "one_step_gain" });
    answer["comparison"] = comparison;
    Ok(answer)
}
