//! Single dynacert API: JSON in, JSON out.
//!
//! One door for the binaries (`dynacert-*`) and for the Python bindings (`dynacert.call`). Each binary only reads a
//! file and calls `call(name, input)`. Rationals and polynomials are parsed here, once (they used to be copied into
//! four binaries). An unreadable input returns `Err` (refusal), never an acceptance. Old French command names, keys
//! and values are translated on input by `legacy`.
//!
//! Commands (binary name without the "dynacert-" prefix): verify (simplices, field "mode": exact | interval), slice,
//! graph, param_range, dulac, staircase, degenerate, lp (single LP builder, src/lp/), and the others listed in
//! `COMMANDS`. Depths `depth`, `exact_depth` are read from the input with the
//! same defaults as the former binaries (settings to be replaced by fixed rules).
//!
//! Created on 2026-12-20 by moving the binaries' code, with no change to any computation (outputs compared before
//! and after, see tests/api.rs).
use crate::degenerate::{self, Field as FieldDeg, PolQ, Wall};
use crate::dulac::{cherkas, plane_charts, uniform_descartes, verify_m, PolyXQ};
use crate::param_range::{self, Task, Verdict};
use crate::Issue;
use rayon::prelude::*;
use rug::Rational;
use serde_json::{json, Value};
use std::collections::BTreeMap;

/// List of commands, for the bindings and the error messages.
pub const COMMANDS: &[&str] = &[
    "active_price",
    "action_cover",
    "causal_cover",
    "memory_rate",
    "sector_response",
    "modal_floor",
    "chain_gain",
    "branch_pressure",
    "belief_library",
    "box_power",
    "bus_guard",
    "tree_ports",
    "local_ports",
    "metric_rate",
    "switch_rate",
    "affine_roundtrip",
    "word_factors",
    "automatic_balance",
    "automaton_tableau",
    "entropy_probe",
    "forecast_balance",
    "graph_lift",
    "fluid_tail",
    "gram_tail",
    "gate_audit",
    "gate_span",
    "grid_contact",
    "invariant_lemma",
    "lemma_cover",
    "query_memory",
    "ks_modes",
    "local_repair",
    "majority_trace",
    "mixed_obstruction",
    "mixing_radius",
    "mode_probe",
    "moment_contact",
    "orbit_envelope",
    "orbit_horizon",
    "orbit_budget",
    "posterior_reach",
    "power_invariant",
    "power_probe",
    "prefix_energy",
    "priority_capacity",
    "profile_chain",
    "profile_cuts",
    "profile_roles",
    "profile_parity",
    "profile_vote",
    "profile_width",
    "proof_balance",
    "quadratic_return",
    "query_exposure",
    "record_tail",
    "retry_word",
    "rule_escape",
    "safe_load",
    "shattered_columns",
    "sign_rank",
    "sofic_entropy",
    "sofic_usc",
    "sofic_mme",
    "sofic_frequency",
    "span_support",
    "sparse_clock",
    "stack_trace",
    "stack_safety",
    "test_cover",
    "trace_cuts",
    "allen_cahn",
    "squeeze_bound",
    "transition_bound",
    "birth_death",
    "ordered_passage",
    "delayed_passage",
    "min",
    "verify",
    "slice",
    "graph",
    "param_range",
    "dulac",
    "staircase",
    "degenerate",
    "lp",
    "scale",
    "gluing",
    "witness",
    "return_map",
    "return_folds",
    "return_branch",
    "return_count",
    "return_wall",
    "polar_barrier",
    "section",
    "lean_emul",
    "twist_cones",
    "learning_cover",
    "poly_cover",
    "exclusion",
    "exclusion_judge",
    "separatrix_loop",
    "mh_cells",
    "focal_submersion",
    "focal_rank",
    "focal_curve",
    "origin_slope",
    "equilibrium_indices",
    "walls",
    "orbits",
    "tubes",
    "passage_tube",
    "return_cover",
    "learning_cover",
    "mwu_basins",
    "transfer_bound",
    "contact_matrix",
    "darboux_rings",
    "cubic_chart",
    "cubic_frame",
    "cubic_two",
    "homogeneous_fold",
    "polycycle_breaks",
    "polycycle_bound",
    "polycycle_cyclicity",
    "transfer_discover",
    "contact_discover",
    "dulac_chain",
    "transfer_graph",
    "contact_auto",
    "contact_basis",
    "polycycle_cone",
    "polycycle_split",
    "polycycle_blocks",
    "polycycle_partial",
    "polycycle_identity",
    "dulac_rolle",
    "polycycle_upper",
    "torus_contact",
    "cycle_contact",
    "cycle_fold",
    "ellipsoid_trap",
    "grid_transient",
    "grid_from_matpower",
    "chebyshev",
    "chebyshev_abelian",
    "chebyshev_log",
    "logpoly_sign",
    "centre_darboux",
    "centre_reversible",
    "centre_composition",
    "focal_values",
    "ideal_cofactors",
    "bautin_closed",
    "ideal_radical",
    "groebner_check",
    "toric_dulac",
    "cad2",
    "lienard",
    "shooting",
];

/// Single entry point. Old French command names, keys and values are accepted (see `legacy`).
pub fn call(name: &str, d: &Value) -> Result<Value, String> {
    let name = crate::legacy::command(name);
    let d = &crate::legacy::normalize(d);
    match name {
        "switch_rate" => crate::persistence::switch_rate::call_json(d),
        "causal_cover" => crate::persistence::causal_cover::call_json(d),
        "memory_rate" => crate::persistence::memory_rate::call_json(d),
        "sector_response" => crate::persistence::sector_response::call_json(d),
        "belief_library" => crate::persistence::belief_library::call_json(d),
        "box_power" => crate::persistence::box_power::call_json(d),
        "bus_guard" => crate::persistence::bus_guard::call_json(d),
        "tree_ports" => crate::persistence::tree_ports::call_json(d),
        "local_ports" => crate::persistence::local_ports::call_json(d),
        "metric_rate" => crate::persistence::metric_rate::call_json(d),
        "branch_pressure" => crate::persistence::branch_pressure::call_json(d),
        "chain_gain" => crate::persistence::chain_gain::call_json(d),
        "modal_floor" => crate::persistence::modal_floor::call_json(d),
        "action_cover" => crate::persistence::action_cover::call_json(d),
        "active_price" => crate::persistence::active_price::call_json(d),
        "affine_roundtrip" => crate::persistence::affine_roundtrip::call_json(d),
        "word_factors" => crate::persistence::word_factors::call_json(d),
        "automatic_balance" => crate::persistence::automatic_balance::call_json(d),
        "automaton_tableau" => crate::persistence::automaton_tableau::call_json(d),
        "entropy_probe" => crate::persistence::entropy_probe::call_json(d),
        "forecast_balance" => crate::persistence::forecast_balance::call_json(d),
        "graph_lift" => crate::persistence::squeeze::lift::call_json(d),
        "fluid_tail" => crate::persistence::fluid_tail::call_json(d),
        "gram_tail" => crate::persistence::gram_tail::call_json(d),
        "gate_audit" => crate::persistence::gate_span::audit::call_json(d),
        "gate_span" => crate::persistence::gate_span::call_json(d),
        "grid_contact" => crate::persistence::grid_contact::call_json(d),
        "invariant_lemma" => crate::persistence::knowledge::call_json(d),
        "lemma_cover" => crate::persistence::lemma_cover::call_json(d),
        "query_memory" => crate::persistence::query_memory::call_json(d),
        "ks_modes" => crate::persistence::ks_modes::call_json(d),
        "local_repair" => crate::persistence::local_repair::call_json(d),
        "mixing_radius" => crate::persistence::mixing_radius::call_json(d),
        "majority_trace" => crate::persistence::majority_trace::call_json(d),
        "mixed_obstruction" => crate::persistence::mixed_obstruction::call_json(d),
        "mode_probe" => crate::persistence::mode_probe::call_json(d),
        "moment_contact" => crate::persistence::moment_contact::call_json(d),
        "orbit_envelope" => crate::persistence::orbit_envelope::call_json(d),
        "orbit_horizon" => crate::persistence::orbit_horizon::call_json(d),
        "orbit_budget" => crate::persistence::orbit_budget::call_json(d),
        "posterior_reach" => crate::persistence::posterior_reach::call_json(d),
        "power_invariant" => crate::persistence::power_invariant::call_json(d),
        "power_probe" => crate::persistence::power_probe::call_json(d),
        "prefix_energy" => crate::persistence::prefix_energy::call_json(d),
        "priority_capacity" => crate::persistence::priority_capacity::call_json(d),
        "profile_chain" => crate::persistence::profile_chain::call_json(d),
        "profile_cuts" => crate::persistence::profile_cuts::call_json(d),
        "profile_roles" => crate::persistence::profile_roles::call_json(d),
        "profile_parity" => crate::persistence::profile_parity::call_json(d),
        "profile_vote" => crate::persistence::profile_vote::call_json(d),
        "profile_width" => crate::persistence::profile_width::call_json(d),
        "proof_balance" => crate::persistence::proof_balance::call_json(d),
        "quadratic_return" => crate::persistence::quadratic_return::call_json(d),
        "query_exposure" => crate::persistence::query_exposure::call_json(d),
        "record_tail" => crate::persistence::record_tail::call_json(d),
        "retry_word" => crate::persistence::retry_word::call_json(d),
        "rule_escape" => crate::persistence::rule_escape::call_json(d),
        "safe_load" => crate::persistence::safe_load::call_json(d),
        "shattered_columns" => crate::persistence::shattered_columns::call_json(d),
        "sign_rank" => crate::persistence::sign_rank::call_json(d),
        "sofic_entropy" => crate::persistence::sofic_entropy::call_json(d),
        "sofic_frequency" => crate::persistence::sofic_entropy::frequency_json(d),
        "sofic_mme" => crate::persistence::sofic_entropy::mme_json(d),
        "sofic_usc" => crate::persistence::sofic_entropy::usc_json(d),
        "span_support" => crate::persistence::gate_span::support::call_json(d),
        "sparse_clock" => crate::persistence::sparse_clock::call_json(d),
        "stack_trace" => crate::persistence::stack::trace(d),
        "stack_safety" => crate::persistence::stack::safety::call_json(d),
        "test_cover" => crate::persistence::test_cover::call_json(d),
        "trace_cuts" => crate::persistence::trace_cuts::call_json(d),
        "allen_cahn" => crate::persistence::allen_cahn::call_json(d),
        "squeeze_bound" => crate::persistence::squeeze::call_json(d),
        "transition_bound" => crate::persistence::transition::call_json(d),
        "birth_death" => crate::birth_death::call_json(d),
        "ordered_passage" => crate::birth_death::ordered_json(d),
        "delayed_passage" => crate::birth_death::delayed_json(d),
        "verify" => {
            let mode = d["mode"].as_str().ok_or("verify: field \"mode\" (exact | interval) missing")?;
            crate::simplex::run_check(d, mode)
        }
        "slice" => slice(d),
        "graph" => graph(d),
        "param_range" => param_range(d),
        "dulac" => dulac(d),
        "staircase" => staircase(d),
        "degenerate" => degenerate(d),
        "lp" => crate::lp::call_json(d),
        // exact minimum of subdivided Bernstein bounds (theorem box, stage-0 judge)
        "min" => crate::bernstein::min_json(d),
        // relative certificates, heterogeneous Morse graph, witness → judge (THEORIE-RZ)
        "scale" => scale(d),
        "gluing" => crate::gluing::call_json(d, u(d, "depth", 30), u(d, "exact_depth", 6)),
        "witness" => crate::witness::call_json(d, &crate::witness::Rules::standard()),
        // certified first-return map around a focus (dynacert::flow::polar)
        "return_map" => return_(d),
        "return_folds" => return_folds(d),
        "return_count" => std::panic::catch_unwind(|| crate::flow::polar::branch::wall::count(d))
            .map_err(|_| "polar count arithmetic failure")?,
        "return_wall" => std::panic::catch_unwind(|| crate::flow::polar::branch::wall::call(d))
            .map_err(|_| "polar arithmetic failure")?,
        "return_branch" => {
            std::panic::catch_unwind(|| crate::flow::polar::branch::call(d)).map_err(|_| "polar arithmetic failure")?
        }
        "polar_barrier" => {
            std::panic::catch_unwind(|| crate::flow::polar::barrier::call(d)).map_err(|_| "polar arithmetic failure")?
        }
        "section" | "separatrix_loop" => {
            let driver =
                if name == "section" { crate::flow::section::section_json } else { crate::separatrix::call_json };
            let mut out = driver(d)?;
            if let Some(widths) = d["problem"].get("cubic_radii") {
                out["cubic_radii"] = widths.clone();
            }
            Ok(out)
        }
        "lean_emul" => crate::lean_emul::call_json(d, &crate::lean_emul::Rules::standard()),
        // certified cones of a twist map (conservative case, criterion C-K)
        "twist_cones" => crate::twist_cones::call_json(d),
        // certified topological chaos of multiplicative weights in finite games (THEORIE-CHAOS-JEUX)
        "learning_cover" => crate::learning_cover::call_json(d),
        "mwu_basins" => crate::learning_cover::basins_json(d),
        // certified topological chaos of a natural Hamiltonian flow on an energy level (THEORIE-YM, theorem YM-C)
        "return_cover" => crate::return_cover::call_json(d),
        "poly_cover" => crate::poly_cover::call_json(d),
        // certified exclusion of periodic orbits away from holes and at infinity, any dimension (THEORIE-EX)
        "exclusion" => crate::exclusion::call_json(d),
        "exclusion_judge" => crate::exclusion::judge_json(d),

        // tube of lemma TL along a trajectory arc, judged exactly (THEORIE-PONT)
        "passage_tube" => crate::passage::call_json(d),
        // exact invariant ellipsoid around an attracting equilibrium of a quadratic field (THEORIE-PONT §8)
        "ellipsoid_trap" => crate::ellipsoid::call_json(d),
        // certified transient stability of lossless power networks (THEORIE-RESEAUX-ELECTRIQUES, GR-1 to GR-4)
        "grid_transient" => crate::grid_transient::call_json(d),
        // classical Kron-reduced model of a MATPOWER case, input of grid_transient
        "grid_from_matpower" => crate::grid_matpower::call_json(d),
        // algebraic certificates (THEORIE-CERTIFICATS-ALGEBRIQUES): Chebyshev systems by exact Wronskians, centres
        // (Darboux, reversibility, composition), exact focal values, ideal cofactors, closed Bautin ideal (CA-*)
        "chebyshev" => crate::algcert::chebyshev::call_json(d),
        "chebyshev_abelian" => crate::algcert::chebyshev::abelian_json(d),
        "chebyshev_log" => crate::algcert::logpoly::chebyshev_json(d),
        "logpoly_sign" => crate::algcert::logpoly::sign_json(d),
        "centre_darboux" => crate::algcert::centre::call_json(d, "darboux"),
        "centre_reversible" => crate::algcert::centre::call_json(d, "reversible"),
        "centre_composition" => crate::algcert::centre::composition_json(d),
        "focal_values" => crate::algcert::bautin::focal_json(d),
        "ideal_cofactors" => crate::algcert::bautin::cofactors_json(d),
        "bautin_closed" => crate::algcert::bautin::closed_json(d),
        "transfer_bound" => crate::persistence::transfer::call(d),
        "contact_matrix" => crate::algcert::contact_matrix::call(d),
        "darboux_rings" => crate::algcert::rings::call(d),
        "cubic_frame" => crate::algcert::chart::frame(d),
        "cubic_chart" => crate::algcert::chart::call(d),
        "cubic_two" => crate::algcert::homogeneous::full(d),
        "homogeneous_fold" => crate::algcert::homogeneous::call(d),
        "polycycle_cyclicity" => crate::algcert::polycycle::cyclicity(d),
        "polycycle_breaks" => crate::algcert::polycycle::breaks(d),
        "polycycle_bound" => crate::algcert::polycycle::call(d),
        "transfer_discover" => crate::persistence::transfer::discover(d),
        "contact_discover" => crate::algcert::contact_matrix::discover(d),
        "dulac_chain" => crate::algcert::dulac_chain::call(d),
        "transfer_graph" => crate::persistence::transfer::infer_graph(d),
        "contact_auto" => crate::algcert::contact_matrix::auto(d),
        "contact_basis" => crate::algcert::contact_matrix::basis(d),
        "polycycle_cone" => crate::algcert::polycycle_split::cone(d),
        "polycycle_split" => crate::algcert::polycycle_split::call(d),
        "polycycle_blocks" => crate::algcert::polycycle_blocks::call(d),
        "polycycle_partial" => crate::algcert::polycycle_partial::call(d),
        "polycycle_identity" => crate::algcert::polycycle_identity::call(d),
        "dulac_rolle" => crate::algcert::dulac_rolle::call(d),
        "polycycle_upper" => crate::algcert::polycycle_upper::call(d),
        "torus_contact" => crate::algcert::torus::call(d),
        "cycle_contact" => crate::algcert::cycle::call_json(d),
        "cycle_fold" => crate::algcert::fold::call_json(d),
        "ideal_radical" => crate::algcert::ideal::radical_json(d),
        "groebner_check" => crate::algcert::ideal::groebner_json(d),
        // MH-F area-rate certificate of a polynomial flow on cells (THEORIE-MH §I.4 bis, THEORIE-SH (C2))
        "mh_cells" => crate::mh_cells::call_json(d),
        // Transverse simultaneous zeros in a Cartesian coefficient slice.
        "focal_submersion" => {
            std::panic::catch_unwind(|| crate::focal::submersion::call(d)).map_err(|_| "focal arithmetic failure")?
        }
        // exact rank mod p of the linear parts of focal values: lower bounds on small cycles (THEORIE-MINORATION)
        "focal_rank" => crate::focal::call_json(d, &crate::focal::Rules::standard()),
        // exact focal values along a rational curve, Newton polygon, certified small cycles (MIN-8)
        "focal_curve" => crate::focal::curve_json(d),
        "origin_slope" => crate::focal::origin::call(d),
        "equilibrium_indices" => std::panic::catch_unwind(|| crate::focal::equilibrium_indices::call_json(d))
            .map_err(|_| "equilibrium arithmetic failure")?,
        // floating-point wall margins of a tube in dimension n (search layer, not a proof)
        "walls" => crate::walls::call_json(d),
        // floating-point orbit search: Poincaré returns, saddle periodic orbits, homoclinic points (not a proof)
        "orbits" => crate::orbits::call_json(d),
        // floating-point tube along an orbit piece; its nodes are the input of "walls" (not a proof)
        "tubes" => crate::tubes::call_json(d),
        // toric Dulac certificate on the open quadrant: SAGE search (Clarabel) + exact circuit judge (THEORIE-DT)
        "toric_dulac" => crate::toric_dulac::call_json(d, &crate::toric_dulac::Rules::standard()),
        // exact CAD sign certificate of H(x, λ) on {λ > 0, condition, x > a(λ)} (THEORIE-CHERKAS §10–§11)
        "cad2" => crate::cad2::call_json(d, &crate::cad2::Rules::standard()),
        "lienard" => crate::lienard::call_json(d, &crate::lienard::Rules::standard()),
        "shooting" => crate::shooting::call_json(d, &crate::shooting::Rules::standard()),
        _ => Err(format!("unknown command \"{name}\"; commands: {}", COMMANDS.join(", "))),
    }
}

// ---------- shared parsing ----------

/// Rational: string "p/q" (or a decimal accepted by rug) or a JSON integer.
pub fn q(v: &Value) -> Result<Rational, String> {
    match v {
        Value::String(s) => s.parse::<Rational>().map_err(|_| format!("unreadable rational: {s}")),
        Value::Number(n) => n.as_i64().map(Rational::from).ok_or_else(|| format!("integer expected: {n}")),
        _ => Err(format!("unreadable coefficient: {v}")),
    }
}
fn qs(v: &Value) -> Result<Vec<Rational>, String> {
    v.as_array().ok_or_else(|| format!("list expected: {v}"))?.iter().map(q).collect()
}
fn u(d: &Value, key: &str, defect: usize) -> usize {
    d[key].as_u64().map_or(defect, |x| x as usize)
}
fn outcome_json(i: &Issue) -> Value {
    match i {
        Issue::Proved => json!("proved"),
        Issue::NotConcluded => json!("not_concluded"),
        Issue::False { witness } => json!({"false": witness.iter().map(|x| x.to_string()).collect::<Vec<_>>()}),
    }
}
/// Polynomial in (x, y) with coefficients affine in m parameters: [[[i, j], [c0, c1, …, cm]], …].
fn poly_affine(m: usize, v: &Value) -> Result<PolyXQ, String> {
    let mut mon = vec![];
    for t in v.as_array().ok_or("polynomial: list expected")? {
        let e = t[0].as_array().ok_or("polynomial: exponents expected")?;
        if e.len() != 2 {
            return Err("polynomial: two exponents expected".into());
        }
        let (i, j) = (e[0].as_u64().ok_or("exponent")? as usize, e[1].as_u64().ok_or("exponent")? as usize);
        let coefficients = qs(&t[1])?;
        if coefficients.len().saturating_sub(1) > m {
            return Err("polynomial: affine coefficient too long".into());
        }
        mon.push(((i, j), coefficients));
    }
    Ok(PolyXQ::from_affine(m, &mon))
}
fn box_param(d: &Value) -> Result<Vec<(Rational, Rational)>, String> {
    d["box"].as_array().ok_or("box missing")?.iter().map(|b| Ok((q(&b[0])?, q(&b[1])?))).collect()
}

// ---------- tube slices and tube graph (THEORIE-G §1, §5–6, contract §8) ----------

pub fn slice(d: &Value) -> Result<Value, String> {
    let (depth, exact_depth) = (u(d, "depth", 10), u(d, "exact_depth", 4));
    let n = d["n"].as_u64().ok_or("n missing")? as usize;
    if n == 0 || d["slices"].as_array().is_none_or(Vec::is_empty) {
        return Err("slice: positive dimension and nonempty slices required".into());
    }
    let ch = crate::input::field(d, n)?;
    let trs = d["slices"]
        .as_array()
        .ok_or("slices")?
        .iter()
        .map(|t| crate::input::slice(t, n, &ch))
        .collect::<Result<Vec<_>, String>>()?;
    let t0 = std::time::Instant::now();
    let res: Vec<Value> = trs
        .par_iter()
        .map(|t| {
            let mut tests = serde_json::Map::new();
            for x in crate::slice::verify(t, depth, exact_depth) {
                let (outcome, witness) = match &x.outcome {
                    Issue::Proved => ("proved", Value::Null),
                    Issue::NotConcluded => ("not_concluded", Value::Null),
                    Issue::False { witness } => {
                        ("false", json!(witness.iter().map(|c| c.to_string()).collect::<Vec<_>>()))
                    }
                };
                tests.insert(
                    x.name,
                    json!({"outcome": outcome, "interval_cells": x.interval_cells,
                                       "exact_cells": x.exact_cells, "witness": witness}),
                );
            }
            json!({"tests": tests})
        })
        .collect();
    let ok = res.iter().all(|r| r["tests"].as_object().unwrap().values().all(|t| t["outcome"] == "proved"));
    Ok(json!({"ok": ok, "slices": res, "t": t0.elapsed().as_secs_f64()}))
}

pub fn graph(d: &Value) -> Result<Value, String> {
    let (depth, exact_depth) = (u(d, "depth", 10), u(d, "exact_depth", 4));
    let g = crate::input::graph(d)?;
    let t0 = std::time::Instant::now();
    let r = crate::graph::verify_graph(&g, depth, exact_depth);
    let mut out = crate::graph::report_json(&r);
    out["t"] = json!(t0.elapsed().as_secs_f64());
    Ok(out)
}

// ---------- parameter range ----------

pub fn param_range(d: &Value) -> Result<Value, String> {
    let depth = u(d, "depth", 40);
    let ts: Vec<(String, Task)> = d["tasks"]
        .as_array()
        .ok_or("tasks missing")?
        .iter()
        .map(|t| {
            let phi = t["phi"].as_array().ok_or("phi")?.iter().map(qs).collect::<Result<Vec<_>, String>>()?;
            Ok((
                t["name"].as_str().unwrap_or("").to_string(),
                Task { phi, r: qs(&t["r"])?, lo: q(&t["lo"])?, hi: q(&t["hi"])? },
            ))
        })
        .collect::<Result<_, String>>()?;
    let res: Vec<Value> = ts.par_iter().map(|(name, t)| match param_range::verify(t, depth) {
        Verdict::Proved { cells, min_margin } => json!({"name": name, "outcome": "proved", "cells": cells, "min_margin": min_margin.to_f64()}),
        Verdict::NotConcluded { cells, remainder } => json!({"name": name, "outcome": "not_concluded", "cells": cells, "remainder": [remainder.0.to_string(), remainder.1.to_string()]}),
        Verdict::False { s, value } => json!({"name": name, "outcome": "false", "s": s.to_string(), "value": value.to_f64()}),
    }).collect();
    let ok = res.iter().all(|r| r["outcome"] == "proved");
    Ok(json!({"ok": ok, "tasks": res}))
}

// ---------- Dulac–Cherkas (THEORIE-B) ----------

pub fn dulac(d: &Value) -> Result<Value, String> {
    let m = d["m"].as_u64().ok_or("m missing")? as usize;
    let box_param = box_param(d)?;
    if box_param.len() != m {
        return Err("box of dimension m".into());
    }
    let (p, qq, v) = (poly_affine(m, &d["P"])?, poly_affine(m, &d["Q"])?, poly_affine(m, &d["V"])?);
    let kappa = q(&d["kappa"])?;
    if kappa == 0 {
        return Err("κ ≠ 0".into());
    }
    let r0 = q(&d["R0"])?;
    let hole = if d["hole"].is_null() { None } else { Some(q(&d["hole"])?) };
    if r0 <= 0 || hole.as_ref().is_some_and(|r| r < &0 || r > &r0) {
        return Err("dulac: invalid chart radii".into());
    }
    let (depth, exact_depth) = (u(d, "depth", 30), u(d, "exact_depth", 6));
    // mode "F": prove F(x, y; q) > 0 directly on the charts (equilibria, Jacobian, …)
    let mp =
        if d.get("F").is_some_and(|f| !f.is_null()) { poly_affine(m, &d["F"])? } else { cherkas(&p, &qq, &v, &kappa) };
    let charts = plane_charts(&r0, hole.as_ref());
    let (dd, rap) = verify_m(&mp, &box_param, &charts, depth, exact_depth);
    let ok = dd % 2 == 0 && rap.iter().all(|c| c.outcome == Issue::Proved);
    let charts_j: Vec<Value> =
        rap.iter().map(|c| json!({"name": c.name, "outcome": outcome_json(&c.outcome), "cells": c.cells})).collect();
    let mut zeros = vec![];
    let mut best: Option<usize> = None;
    if let Some(dirs) = d["directions"].as_array() {
        for dir in dirs {
            let (x0, y0) = (q(&dir[0][0])?, q(&dir[0][1])?);
            let (dx, dy) = (q(&dir[1][0])?, q(&dir[1][1])?);
            let z = uniform_descartes(&v, (&x0, &y0), (&dx, &dy), &box_param, 24);
            if let Some(k) = z {
                best = Some(best.map_or(k, |b| b.min(k)));
            }
            zeros.push(json!(z));
        }
    }
    // correction C3: no bound is published unless M > 0 is proved; the bound assumes a QUADRATIC field (theorem P)
    let bound = if ok { best.map(|b| if hole.is_some() { b + 4 } else { b }) } else { None };
    Ok(json!({"ok": ok, "D": dd, "charts": charts_j, "zeros": zeros, "nest_bound": bound}))
}

pub fn staircase(d: &Value) -> Result<Value, String> {
    let m = d["m"].as_u64().ok_or("m missing")? as usize;
    let box_param = box_param(d)?;
    if box_param.len() != m {
        return Err("box of dimension m".into());
    }
    let (p, qq, v) = (poly_affine(m, &d["P"])?, poly_affine(m, &d["Q"])?, poly_affine(m, &d["V"])?);
    let kappa = q(&d["kappa"])?;
    if kappa == 0 {
        return Err("κ ≠ 0".into());
    }
    let r0 = q(&d["R0"])?;
    let radius = q(&d["hole_radius"])?;
    let rh = radius.to_f64();
    if r0 <= 0 || radius < 0 || radius > r0 || !rh.is_finite() {
        return Err("staircase: invalid chart radii".into());
    }
    let walks = u(d, "walks", 12);
    if walks.checked_add(1).is_none() {
        return Err("staircase: walks overflow".into());
    }
    let (depth, exact_depth) = (u(d, "depth", 30), u(d, "exact_depth", 6));
    let mp = cherkas(&p, &qq, &v, &kappa);
    let (charts, corners) = degenerate::staircase_charts(&r0, rh, walks);
    let (dd, rap) = verify_m(&mp, &box_param, &charts, depth, exact_depth);
    let ok = dd % 2 == 0 && rap.iter().all(|c| c.outcome == Issue::Proved);
    let charts_j: Vec<Value> = rap
        .iter()
        .filter(|c| c.outcome != Issue::Proved)
        .map(|c| json!({"name": c.name, "outcome": outcome_json(&c.outcome), "cells": c.cells}))
        .collect();
    let zero = Rational::new();
    let mut zeros = vec![];
    let mut best: Option<usize> = None;
    // starting points: 0, then points on the boundary of the hole (the theorem holds for any start in the closed hole)
    let kk = corners.len() - 1;
    let mi = kk / 2;
    let (am, bm) = (corners[mi].0.clone(), corners[mi].1.clone());
    let neg = |x: &Rational| Rational::from(-x);
    let mut starts: Vec<((Rational, Rational), (i32, i32))> = vec![];
    for (dx, dy) in [(1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, 1), (1, -1), (-1, -1)] {
        starts.push(((zero.clone(), zero.clone()), (dx, dy)));
    }
    starts.push(((corners[0].0.clone(), zero.clone()), (1, 0)));
    starts.push(((neg(&corners[0].0), zero.clone()), (-1, 0)));
    starts.push(((zero.clone(), corners[kk].1.clone()), (0, 1)));
    starts.push(((zero.clone(), neg(&corners[kk].1)), (0, -1)));
    starts.push(((am.clone(), bm.clone()), (1, 1)));
    starts.push(((neg(&am), bm.clone()), (-1, 1)));
    starts.push(((am.clone(), neg(&bm)), (1, -1)));
    starts.push(((neg(&am), neg(&bm)), (-1, -1)));
    for ((x0, y0), (dx, dy)) in starts {
        let (dx, dy) = (Rational::from(dx), Rational::from(dy));
        let z = uniform_descartes(&v, (&x0, &y0), (&dx, &dy), &box_param, 24);
        if let Some(k) = z {
            best = Some(best.map_or(k, |b| b.min(k)));
        }
        zeros.push(json!(z));
    }
    let bound = if ok { best.map(|b| b + 1) } else { None };
    let rects: Vec<Value> = charts
        .iter()
        .filter_map(|(n, c)| match c {
            crate::dulac::Chart::Rect { x0, x1, y0, y1 } => {
                Some(json!([n, x0.to_string(), x1.to_string(), y0.to_string(), y1.to_string()]))
            }
            _ => None,
        })
        .collect();
    Ok(json!({"ok": ok, "D": dd, "unproved_charts": charts_j, "zeros": zeros, "bound_outside_hole": bound,
              "corners": corners.iter().map(|(a, b)| json!([a.to_string(), b.to_string()])).collect::<Vec<_>>(), "rects": rects}))
}

// ---------- Rolle wall near a weak focus (THEORIE-ROLLE) ----------

/// Field coefficients P, Q: [[i, j, [[q_exponents, coef], …]], …].
fn degenerate_pol(m: usize, v: &Value) -> Result<BTreeMap<(usize, usize), PolQ>, String> {
    let mut z = BTreeMap::new();
    for t in v.as_array().ok_or("P or Q: list expected")? {
        let (i, j) = (t[0].as_u64().ok_or("i")? as usize, t[1].as_u64().ok_or("j")? as usize);
        let mut c = PolQ::new();
        for mon in t[2].as_array().ok_or("monomials")? {
            let e: Vec<usize> =
                mon[0].as_array().ok_or("exponents")?.iter().map(|x| x.as_u64().unwrap_or(0) as usize).collect();
            if e.len() != m {
                return Err("exponents of length m".into());
            }
            *c.entry(e).or_default() += q(&mon[1])?;
        }
        c.retain(|_, x| *x != 0);
        if !c.is_empty() {
            z.insert((i, j), c);
        }
    }
    Ok(z)
}

pub fn degenerate(d: &Value) -> Result<Value, String> {
    let m = d["m"].as_u64().ok_or("m missing")? as usize;
    let qc = qs(&d["center"])?;
    let h = qs(&d["half"])?;
    if qc.len() != m || h.len() != m {
        return Err("center and half of length m".into());
    }
    let lam = (q(&d["lambda"][0])?, q(&d["lambda"][1])?);
    let ch = FieldDeg { m, p: degenerate_pol(m, &d["P"])?, s: degenerate_pol(m, &d["Q"])? };
    let wall = Wall {
        k: u(d, "k", 1),
        n: u(d, "N", 9),
        nl: u(d, "Nl", 4),
        nq: u(d, "Nq", 4),
        rc: q(&d["Rc"])?,
        rho: q(&d["rho"])?,
        depth: u(d, "depth", 20),
        exact_depth: u(d, "exact_depth", 4),
        fn2: d["fn"].as_bool().unwrap_or(false),
    };
    let t0 = std::time::Instant::now();
    if d["series"].as_bool().unwrap_or(false) {
        // "series" mode: d_N(r0; ℓ, ε) = Σ_j Σ (2π)^a ℓ^n ε^α c r0^j, interval coefficients c = [lo, hi] (f64, directed
        // rounding), and ε_err ≥ sup |d − d_N| on |r0| ≤ R' (complex), ℓ ∈ [λlo, λhi], |ε_i| ≤ h_i.
        let lmax = std::cmp::max(lam.0.clone().abs(), lam.1.clone().abs());
        let dev = degenerate::expand_fn(&ch, &qc, wall.n, wall.nl, wall.nq, wall.fn2);
        let err = degenerate::error_bound(&dev, &h, &lmax, &wall.rc);
        let mut terms = vec![];
        for j in 1..=wall.n {
            for ((a, al), c) in &dev.d[j] {
                if c.lo == 0.0 && c.hi == 0.0 {
                    continue;
                }
                terms.push(
                    json!({"r0": j, "two_pi": a, "lambda": al[0], "eps": al[1..].to_vec(), "lo": c.lo, "hi": c.hi}),
                );
            }
        }
        return Ok(json!({
            "mode": "series", "N": wall.n, "Nl": wall.nl, "Nq": wall.nq, "Rc": wall.rc.to_string(), "fn": wall.fn2,
            "rational_pi_error": "1e-50", "terms": terms,
            "error": err.as_ref().map(|e| json!({"q": e.eps.to_string(), "f": e.eps.to_f64()})),
            "outcome": if err.is_some() { "ok" } else { "error bootstrap impossible: R' too large or N too small" },
            "seconds": t0.elapsed().as_secs_f64()
        }));
    }
    let r = degenerate::verify(&ch, &qc, &h, (&lam.0, &lam.1), &wall);
    let f = |x: &Rational| json!({"q": x.to_string(), "f": x.to_f64()});
    Ok(json!({
        "ok": r.ok, "k": wall.k, "N": wall.n, "rho": f(&r.rho), "rho0": f(&r.rho0), "rho0_r": f(&r.rho0_r), "G": r.gsup.to_f64(),
        "C": r.c.to_f64(), "eps": r.eps.to_f64(), "defect": r.defect.to_f64(), "remainder": r.remainder.to_f64(),
        "eps_margin": r.eps_margin.to_f64(), "wall_norm_lower": f(&r.wall_norm_lower),
        "pi_error": r.pi_error.to_f64(), "sign": r.sign, "center_value": r.center_value, "outcome": r.outcome,
        "cells": r.cells, "series_seconds": r.series_seconds, "D_s": r.coeffs, "seconds": t0.elapsed().as_secs_f64()
    }))
}

// ---------- relative certificate by blow-up (THEORIE-RZ, REL-2) ----------

/// Defaults: all weights equal to 1 (homogeneous blow-up); depth = 12, exact_depth = 4 (as for the 2D–3D judges above,
/// to be replaced by the fixed scale of HARMONISATION §5.4); s0 is part of the question (size of the zone).
pub fn scale(d: &Value) -> Result<Value, String> {
    let (depth, exact_depth) = (u(d, "depth", 12), u(d, "exact_depth", 4));
    let phi = crate::scale::poly_json(&d["poly"])?;
    let w: Vec<usize> = match d["weights"].as_array() {
        Some(a) => {
            a.iter().map(|x| x.as_u64().map(|x| x as usize).ok_or("unreadable weight")).collect::<Result<_, _>>()?
        }
        None => vec![1; phi.nvars()],
    };
    let s0 = q(&d["s0"]).map_err(|e| format!("s0: {e}"))?;
    let t0 = std::time::Instant::now();
    let r = crate::scale::certify(&phi, &w, &s0, depth, exact_depth)?;
    let mut out = crate::scale::report_json(&r);
    out["t"] = json!(t0.elapsed().as_secs_f64());
    Ok(out)
}

// ---------- certified first return (dynacert::flow) ----------

pub(crate) type AffineTerm = ((usize, usize), Rational, Rational);
pub(crate) fn affine_terms(v: &Value) -> Result<Vec<AffineTerm>, String> {
    let mut out = vec![];
    for t in v.as_array().ok_or("polynomial: list expected")? {
        let e = t[0].as_array().ok_or("polynomial: exponents expected")?;
        if e.len() != 2 {
            return Err("polar return: two exponents expected".into());
        }
        let (i, j) = (e[0].as_u64().ok_or("exponent")? as usize, e[1].as_u64().ok_or("exponent")? as usize);
        // The second variational equation forms products of three polar monomials.
        if i.checked_add(j).and_then(|d| d.checked_add(1)).and_then(|d| d.checked_mul(3)).is_none() {
            return Err("polar return: degree overflow".into());
        }
        let c = qs(&t[1])?;
        if c.len() != 2 {
            return Err("polar return: affine coefficient of length 2 expected".into());
        }
        out.push(((i, j), c[0].clone(), c[1].clone()));
    }
    Ok(out)
}

/// RP-Φ (THEORIE-RETOUR §7 quater) for UF-K (K4), one parameter (m = 1): no fold (F = ∂_sF = 0) of the displacement
/// F(s, λ) of the polar return with s in the segments and λ in the box Q. Input: as `return_map` with m = 1, plus
/// "lambda0" (rational in Q) and "alpha" (rational > 0). Hypothesis, certified elsewhere and stated in the output:
/// ∂_λF ≥ α on the segments × Q (UF-K (K2) with a margin: `section` task "monotone", "margin" α). On a piece J:
/// F(J, λ0) has a strict sign σ and |F(J, λ0)| ≤ M (order-2 Taylor form); then every zero of F over J lies in the
/// band B = [λ0 − σM/α, λ0] ∩ Q, and the piece is cleared when 0 ∉ ∂_sF(J × B). Otherwise the piece is split.
fn return_folds(d: &Value) -> Result<Value, String> {
    use crate::arith::{Iv, Num};
    use rayon::prelude::*;
    if u(d, "m", 0) != 1 {
        return Err("return_folds: m = 1 expected".into());
    }
    let pv = box_param(d)?;
    if pv.len() != 1 || d["box"][0].as_array().map(Vec::len) != Some(2) || pv[0].0 > pv[0].1 {
        return Err("return_folds: one ordered parameter interval expected".into());
    }
    let lam0 = crate::api::q(&d["lambda0"])?;
    // α > 0: lower bound of ∂_λF on the segments × Q (hypothesis, certified by `section` task "monotone" with
    // "margin" α)
    let alpha = q(&d["alpha"])?;
    if alpha <= 0 {
        return Err("return_folds: alpha > 0 expected".into());
    }
    if lam0 < pv[0].0 || lam0 > pv[0].1 {
        return Err("return_folds: lambda0 outside the box".into());
    }
    let (tp, tq) = (affine_terms(&d["P"])?, affine_terms(&d["Q"])?);
    // the polar return with λ in [l1, l2] (exact rationals, outward rounding of c0 + c1 λ)
    let ret = |l1: &Rational, l2: &Rational| -> Result<crate::flow::Return, String> {
        let at = |t: &[((usize, usize), Rational, Rational)]| -> Vec<((usize, usize), Iv)> {
            t.iter()
                .map(|(e, c0, c1)| {
                    let (a, b) =
                        (Rational::from(c0 + &Rational::from(c1 * l1)), Rational::from(c0 + &Rational::from(c1 * l2)));
                    let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                    (*e, Iv { lo: Iv::from_q(&lo).lo, hi: Iv::from_q(&hi).hi })
                })
                .collect()
        };
        crate::flow::Return::new_one(&at(&tp), &at(&tq))
    };
    let r0 = ret(&lam0, &lam0)?;
    let rules = crate::flow::Rules::standard();
    // Use the same implication for a whole segment and for every fallback piece.
    // The exact quotient of the binary upper bound M by the input margin also
    // covers the case where a floating-point division would round down to zero.
    let certify = |lo: f64, hi: f64| -> Option<(Iv, Rational, Rational, Iv)> {
        let (f, _) = r0.taylor2(lo, hi)?;
        if !(f.lo.is_finite() && f.hi.is_finite() && f.lo <= f.hi && (f.lo > 0.0 || f.hi < 0.0)) {
            return None;
        }
        let beta = Rational::from_f64(f.lo.abs().max(f.hi.abs()))? / &alpha;
        let (l1, l2) = if f.lo > 0.0 {
            ((&lam0 - beta).max(pv[0].0.clone()), lam0.clone())
        } else {
            (lam0.clone(), (&lam0 + beta).min(pv[0].1.clone()))
        };
        let (_, fs) = ret(&l1, &l2).ok()?.taylor2(lo, hi)?;
        (fs.lo.is_finite() && fs.hi.is_finite() && fs.lo <= fs.hi && (fs.lo > 0.0 || fs.hi < 0.0))
            .then_some((f, l1, l2, fs))
    };
    let mut segments = vec![];
    for sg in d["segments"].as_array().ok_or("return_folds: segments missing")? {
        let (left, right) = (q(&sg[0])?, q(&sg[1])?);
        let (a, b) = (Iv::from_q(&left).lo, Iv::from_q(&right).hi);
        if sg.as_array().map(Vec::len) != Some(2) || left >= right || !(0.0 < a && (b + b).is_finite()) {
            return Err("return_folds: segment 0 < a < b expected".into());
        }
        if let Some((f, l1, l2, fs)) = certify(a, b) {
            segments.push(json!({"a": sg[0], "b": sg[1], "pieces": 1, "unresolved": [], "no_fold": true,
                "whole_segment": {"displacement": [f.lo, f.hi], "band": [l1.to_string(), l2.to_string()],
                                  "spatial_derivative": [fs.lo, fs.hi]}}));
            continue;
        }
        // pieces of the first level in parallel, then a depth-first split of each
        let n0 = 64usize;
        let mut nodes: Vec<f64> = (0..n0).map(|i| a + (b - a) * (i as f64 / n0 as f64)).collect();
        nodes.retain(|&x| x < b);
        nodes.dedup();
        nodes.push(b);
        let res: Vec<(usize, Vec<(f64, f64)>)> = nodes
            .par_windows(2)
            .map(|pair| {
                let (mut cleared, mut left) = (0usize, vec![]);
                let mut stack = vec![(pair[0], pair[1], 0usize)];
                while let Some((lo, hi, k)) = stack.pop() {
                    let m = 0.5 * (lo + hi);
                    if certify(lo, hi).is_some() {
                        cleared += 1;
                    } else if k >= rules.count_depth || !(lo < m && m < hi) {
                        left.push((lo, hi));
                    } else {
                        stack.push((m, hi, k + 1));
                        stack.push((lo, m, k + 1));
                    }
                }
                (cleared, left)
            })
            .collect();
        let cleared: usize = res.iter().map(|r| r.0).sum();
        let left: Vec<(f64, f64)> = res.into_iter().flat_map(|r| r.1).collect();
        segments.push(json!({"a": sg[0], "b": sg[1], "pieces": cleared, "unresolved": left,
                             "no_fold": left.is_empty()}));
    }
    Ok(json!({"segments": segments, "theorem": "RP-Phi", "lambda0": lam0.to_string(),
              "hypothesis": format!("d F/d lambda > {} on the segments x box (UF-K K2 with margin), certified separately", d["alpha"]),
              "rules": format!("{:?}", rules)}))
}

/// Input: {"m", "box" (if m > 0), "P", "Q" (same form as `dulac`, coefficients affine in m parameters),
/// "segments": [["a", "b"], …]} (0 < a < b on the ray θ = 0). Output: per segment, exact number of zeros of the
/// displacement (cycles crossing the segment, all simple), uniformly on the box, or the unresolved pieces.
pub fn return_(d: &Value) -> Result<Value, String> {
    use crate::arith::{Iv, Num};
    let m = u(d, "m", 0);
    let pv = if m > 0 { box_param(d)? } else { vec![] };
    if pv.len() != m {
        return Err("return_map: box of dimension m expected".into());
    }
    let reads = |v: &Value| -> Result<Vec<((usize, usize), Iv)>, String> {
        let mut out = vec![];
        for t in v.as_array().ok_or("polynomial: list expected")? {
            let e = t[0].as_array().ok_or("polynomial: exponents expected")?;
            let (i, j) = (e[0].as_u64().ok_or("exponent")? as usize, e[1].as_u64().ok_or("exponent")? as usize);
            let c = qs(&t[1])?;
            if c.len() != m + 1 {
                return Err("return_map: affine coefficient of length m + 1 expected".into());
            }
            // exact enclosure of c0 + Σ c_k q_k on the box, then outward rounding
            let (mut lo, mut hi) = (c[0].clone(), c[0].clone());
            for k in 0..m {
                let (a, b) = (Rational::from(&c[k + 1] * &pv[k].0), Rational::from(&c[k + 1] * &pv[k].1));
                if a < b {
                    lo += &a;
                    hi += &b;
                } else {
                    lo += &b;
                    hi += &a;
                }
            }
            out.push(((i, j), Iv { lo: Iv::from_q(&lo).lo, hi: Iv::from_q(&hi).hi }));
        }
        Ok(out)
    };
    let ret = crate::flow::Return::new_one(&reads(&d["P"])?, &reads(&d["Q"])?)?;
    let mut segments = vec![];
    for sg in d["segments"].as_array().ok_or("return_map: segments missing")? {
        let (a, b) = (q(&sg[0])?, q(&sg[1])?);
        let (af, bf) = (Iv::from_q(&a).lo, Iv::from_q(&b).hi);
        if !(0.0 <= af && af < bf) {
            return Err("return_map: segment 0 ≤ a < b expected (a = 0: ]0, b], focus excluded)".into());
        }
        let c = ret.count(af, bf);
        segments.push(json!({"a": a.to_string(), "b": b.to_string(), "a_f64": af, "b_f64": bf, "zeros": c.zeros,
                          "pieces": c.pieces, "unresolved": c.unresolved}));
    }
    Ok(json!({"segments": segments, "rules": format!("{:?}", crate::flow::Rules::standard())}))
}
