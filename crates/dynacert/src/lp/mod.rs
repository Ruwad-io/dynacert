//! Single LP builder of G.
//!
//! The calling module (stage 0, MH-F, faces, Dulac…) only provides a discretised instance of scheme A:
//! the sparse matrix L (row = (cell, test point), column = basis function), the vector ψ, the threshold c and the
//! form of the question. It never talks to the engine. No home-made solver: Clarabel (interior point,
//! interior dual) is the second engine; HiGHS (dual simplex) is tried first, chosen by benchmark. With `Engine::Auto`
//! (the default), a HiGHS failure (status other than optimal, infeasible or unbounded) is retried with Clarabel, and
//! the report names the engine used and the reason of the fallback. The LP **proves nothing**: it proposes; the exact judge (Bernstein, rationals) proves.
//!
//! Forms:
//! - `Margin`     : max t  s.t.  ψ_i + (L a)_i ≥ c + t for each row,  |a_k| ≤ bound;
//! - `Elastic` : min Σ_cells s  s.t.  ψ_i + (L a)_i + s_{cell(i)} ≥ c + δ,  s ≥ 0,  |a_k| ≤ bound.
//! The dual (one weight ≥ 0 per row, summing to 1 for the margin form) is always returned: it is the discrete dual measure.
mod clarabel_link;
pub mod conic;
pub(crate) mod cover;
mod highs_link;

/// Internal settings on a fixed scale; the report returns the value used.
#[derive(Clone, Debug)]
pub struct Rules {
    /// bound on the coefficients |a_k| (normalisation of the primal cone)
    pub bound_a: f64,
    /// Clarabel tolerances (gap and feasibility); 1e-9: Clarabel's default tightened by a factor 10
    pub tolerance: f64,
    /// maximum engine iterations (Clarabel: 200 by default; G's LPs are ill-conditioned)
    pub max_iterations: u32,
    /// threshold on the defect ‖Lᵀy‖₁ above which the box is considered active
    pub defect_threshold: f64,
    /// maximum number of doublings of the box radius (budget of the fixed rule, lemma B)
    pub max_doublings: u32,
}

impl Rules {
    pub fn standard() -> Self {
        Rules { bound_a: 1.0, tolerance: 1e-9, max_iterations: 500, defect_threshold: 1e-8, max_doublings: 30 }
    }
}

#[derive(Clone, Debug)]
pub enum Form {
    Margin,
    /// `cell[i]`: cell of row i (0..n_cells); `delta`: target margin
    Elastic {
        delta: f64,
        cell: Vec<usize>,
        n_cells: usize,
    },
}

/// Discretised instance of scheme A: sparse L as triplets (row, column, value).
#[derive(Clone, Debug)]
pub struct LpProblem {
    pub n_rows: usize,
    pub n_base: usize,
    pub l: Vec<(usize, usize, f64)>,
    pub psi: Vec<f64>,
    pub c: f64,
    pub form: Form,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Status {
    Optimal,
    Infeasible,
    Unbounded,
    Failure(String),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Engine {
    /// default: HiGHS (dual simplex, fastest on the benchmark), then Clarabel if HiGHS fails
    Auto,
    /// old name of `Auto` (mistranslation of « défaut »), kept while callers move; same behaviour.
    /// To be removed once no caller uses it.
    Defect,
    Highs,
    Clarabel,
}

impl Engine {
    /// Engine named in a JSON input: "auto" (or absent), "highs", "clarabel".
    pub fn from_name(s: Option<&str>) -> Result<Engine, String> {
        match s {
            None | Some("auto") => Ok(Engine::Auto),
            Some("highs") => Ok(Engine::Highs),
            Some("clarabel") => Ok(Engine::Clarabel),
            Some(x) => Err(format!("engine: \"auto\", \"highs\" or \"clarabel\", not \"{}\"", x)),
        }
    }
}

#[derive(Clone, Debug)]
pub struct SolutionLp {
    pub status: Status,
    /// coefficients a (proposed wall, floating point)
    pub primal: Vec<f64>,
    /// t for the margin form; Σ s for the elastic form
    pub margin: f64,
    /// weight ≥ 0 per row: the discrete dual measure
    pub dual: Vec<f64>,
    /// z: multipliers of the box |a_k| ≤ bound; Lᵀy + z = 0
    pub box_dual: Vec<f64>,
    /// ‖Lᵀy‖₁: 0 if the box is inactive; otherwise y is a measure "with defect"
    pub defect: f64,
    /// box radius kept by the doubling rule
    pub bound_used: f64,
    pub interior_dual: bool,
    pub engine: &'static str,
    /// with `Engine::Auto`: why the first engine was left (None if it answered)
    pub fallback: Option<String>,
    pub seconds: f64,
    pub rules: Rules,
}

/// Consistency check of the dual (not a proof): max_k |(Lᵀ y)_k| and min_i y_i.
pub fn dual_residual(p: &LpProblem, y: &[f64]) -> (f64, f64) {
    let mut lt = vec![0.0; p.n_base];
    for &(i, j, v) in &p.l {
        lt[j] += v * y[i];
    }
    let r = lt.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let mn = y.iter().cloned().fold(f64::INFINITY, f64::min);
    (r, mn)
}

fn validate(p: &LpProblem) -> Result<(), String> {
    if p.psi.len() != p.n_rows {
        return Err(format!("ψ has {} entries for {} rows", p.psi.len(), p.n_rows));
    }
    if let Some(&(i, j, _)) = p.l.iter().find(|&&(i, j, _)| i >= p.n_rows || j >= p.n_base) {
        return Err(format!("entry of L out of range: ({}, {})", i, j));
    }
    if p.l.iter().chain(std::iter::empty()).any(|t| !t.2.is_finite())
        || p.psi.iter().any(|x| !x.is_finite())
        || !p.c.is_finite()
    {
        return Err("non-finite value in L, ψ or c".into());
    }
    if let Form::Elastic { cell, n_cells, delta } = &p.form {
        if cell.len() != p.n_rows || cell.iter().any(|&k| k >= *n_cells) || !delta.is_finite() {
            return Err("elastic form: invalid row → cell map".into());
        }
    }
    Ok(())
}

pub fn solve_lp(p: &LpProblem, engine: Engine) -> SolutionLp {
    solve_with(p, engine, &Rules::standard())
}

pub fn solve_with(p: &LpProblem, engine: Engine, r: &Rules) -> SolutionLp {
    if let Err(e) = validate(p) {
        return SolutionLp {
            status: Status::Failure(e),
            primal: vec![],
            margin: f64::NAN,
            dual: vec![],
            box_dual: vec![],
            defect: f64::NAN,
            bound_used: r.bound_a,
            interior_dual: false,
            engine: "none",
            fallback: None,
            seconds: 0.0,
            rules: r.clone(),
        };
    }
    // fixed rule (lemma B): while the defect exceeds the threshold, double the box radius
    let mut rr = r.clone();
    let mut s;
    let mut k = 0;
    loop {
        s = match engine {
            Engine::Highs => highs_link::solve_lp(p, &rr),
            Engine::Clarabel => clarabel_link::solve_lp(p, &rr),
            Engine::Auto | Engine::Defect => {
                fallback_rule(highs_link::solve_lp(p, &rr), "highs", || clarabel_link::solve_lp(p, &rr))
            }
        };
        complete(p, &mut s);
        s.bound_used = rr.bound_a;
        if s.status != Status::Optimal || !(s.defect > rr.defect_threshold) || k >= rr.max_doublings {
            break;
        }
        rr.bound_a *= 2.0;
        k += 1;
    }
    s.rules = r.clone();
    s
}

/// Rule of `Engine::Auto`: keep the first answer unless it is a failure (optimal, infeasible and unbounded are
/// answers); on a failure, run the second engine and record why the first one was left.
fn fallback_rule(first: SolutionLp, name: &str, second: impl FnOnce() -> SolutionLp) -> SolutionLp {
    match &first.status {
        Status::Failure(e) => {
            let mut s = second();
            s.fallback = Some(format!("{}: {}", name, e));
            s.seconds += first.seconds;
            s
        }
        _ => first,
    }
}

/// Compute the defect ‖Lᵀy‖₁.
fn complete(p: &LpProblem, s: &mut SolutionLp) {
    if s.dual.len() != p.n_rows {
        return;
    }
    let mut lt = vec![0.0; p.n_base];
    for &(i, j, v) in &p.l {
        lt[j] += v * s.dual[i];
    }
    s.defect = lt.iter().map(|x| x.abs()).sum();
}

/// JSON front end (dynacert_py): {"n_rows", "n_base", "l": [[i, j, v], …], "psi": […], "c", "form": "margin" |
/// {"elastic": {"delta", "cell": […], "n_cells"}}} → SolutionLp as JSON.
pub fn from_json(v: &serde_json::Value) -> Result<LpProblem, String> {
    let u = |k: &str| v[k].as_u64().map(|x| x as usize).ok_or(format!("field {} missing", k));
    let f = |x: &serde_json::Value| x.as_f64().ok_or("number expected".to_string());
    let l = v["l"]
        .as_array()
        .ok_or("field l missing")?
        .iter()
        .map(|t| {
            let a = t.as_array().ok_or("triplet expected")?;
            if a.len() != 3 {
                return Err("triplet expected".to_string());
            }
            Ok((a[0].as_u64().ok_or("index")? as usize, a[1].as_u64().ok_or("index")? as usize, f(&a[2])?))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let psi = v["psi"].as_array().ok_or("field psi missing")?.iter().map(f).collect::<Result<Vec<_>, _>>()?;
    let form = match &v["form"] {
        serde_json::Value::String(s) if s == "margin" => Form::Margin,
        e if e.get("elastic").is_some() => {
            let e = &e["elastic"];
            Form::Elastic {
                delta: f(&e["delta"])?,
                cell: e["cell"]
                    .as_array()
                    .ok_or("cell")?
                    .iter()
                    .map(|x| x.as_u64().map(|y| y as usize).ok_or("index".to_string()))
                    .collect::<Result<_, _>>()?,
                n_cells: e["n_cells"].as_u64().ok_or("n_cells")? as usize,
            }
        }
        _ => return Err("form: \"margin\" or {\"elastic\": …}".into()),
    };
    Ok(LpProblem { n_rows: u("n_rows")?, n_base: u("n_base")?, l, psi, c: f(&v["c"])?, form })
}

pub fn to_json_value(s: &SolutionLp) -> serde_json::Value {
    serde_json::json!({
        "status": match &s.status { Status::Optimal => "optimal".to_string(), Status::Infeasible => "infeasible".into(),
                                     Status::Unbounded => "unbounded".into(), Status::Failure(e) => format!("failure: {}", e) },
        "primal": s.primal, "margin": s.margin, "dual": s.dual, "box_dual": s.box_dual, "defect": s.defect,
        "bound_used": s.bound_used, "interior_dual": s.interior_dual,
        "engine": s.engine, "fallback": s.fallback, "seconds": s.seconds,
        "rules": {"bound_a": s.rules.bound_a, "tolerance": s.rules.tolerance, "max_iterations": s.rules.max_iterations,
                   "defect_threshold": s.rules.defect_threshold, "max_doublings": s.rules.max_doublings},
    })
}

/// Full JSON door, for `api::call("lp", …)`: parse, solve with the engine named by the optional key "engine"
/// ("auto" by default), output.
pub fn call_json(d: &serde_json::Value) -> Result<serde_json::Value, String> {
    let p = from_json(d)?;
    let engine = Engine::from_name(d.get("engine").and_then(|x| x.as_str()))?;
    Ok(to_json_value(&solve_lp(&p, engine)))
}

/// Write a LpProblem in the input format of `from_json` (benchmarks, exchanges with the bindings).
pub fn problem_to_json(p: &LpProblem) -> serde_json::Value {
    let form = match &p.form {
        Form::Margin => serde_json::json!("margin"),
        Form::Elastic { delta, cell, n_cells } => {
            serde_json::json!({"elastic": {"delta": delta, "cell": cell, "n_cells": n_cells}})
        }
    };
    serde_json::json!({"n_rows": p.n_rows, "n_base": p.n_base,
        "l": p.l.iter().map(|&(i, j, v)| serde_json::json!([i, j, v])).collect::<Vec<_>>(),
        "psi": p.psi, "c": p.c, "form": form})
}

#[cfg(test)]
mod tests {
    use super::*;

    fn answer(status: Status, engine: &'static str) -> SolutionLp {
        SolutionLp {
            status,
            primal: vec![],
            margin: 0.0,
            dual: vec![],
            box_dual: vec![],
            defect: 0.0,
            bound_used: 1.0,
            interior_dual: false,
            engine,
            fallback: None,
            seconds: 1.0,
            rules: Rules::standard(),
        }
    }

    #[test]
    fn fallback_only_on_failure() {
        for st in [Status::Optimal, Status::Infeasible, Status::Unbounded] {
            let s = fallback_rule(answer(st.clone(), "highs"), "highs", || panic!("second engine must not run"));
            assert_eq!((s.status, s.engine, s.fallback), (st, "highs", None));
        }
        let s = fallback_rule(answer(Status::Failure("Unknown".into()), "highs"), "highs", || {
            answer(Status::Optimal, "clarabel")
        });
        assert_eq!((s.status, s.engine), (Status::Optimal, "clarabel"));
        assert_eq!(s.fallback.as_deref(), Some("highs: Unknown"));
        assert_eq!(s.seconds, 2.0);
    }

    #[test]
    fn engine_names() {
        assert_eq!(Engine::from_name(None), Ok(Engine::Auto));
        assert_eq!(Engine::from_name(Some("auto")), Ok(Engine::Auto));
        assert_eq!(Engine::from_name(Some("highs")), Ok(Engine::Highs));
        assert_eq!(Engine::from_name(Some("clarabel")), Ok(Engine::Clarabel));
        assert!(Engine::from_name(Some("glpk")).is_err());
    }
}
