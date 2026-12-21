//! Minimax loss for noisy complete-cycle queries over a unit cube.
//! Exact rationals for a specified product model, not an inference about an unknown dynamical system.
//! The proof and oracle assumptions are in ORBIT_BUDGET.md.
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};

struct Rules {
    min_period: u64,
}

impl Rules {
    fn standard() -> Self {
        // The two phase directions must have a nonzero edge length.
        Self { min_period: 2 }
    }
}

fn positive(v: &Value, name: &str) -> Result<u64, String> {
    v[name].as_u64().filter(|x| *x > 0).ok_or_else(|| format!("{name} must be a positive integer"))
}

fn nonnegative(v: &Value, name: &str) -> Result<Q, String> {
    let a = q(&v[name])?;
    if a < 0 {
        return Err(format!("{name} must be nonnegative"));
    }
    Ok(a)
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard();
    let period = positive(d, "period")?;
    if period < rules.min_period {
        return Err("period must be at least two".into());
    }
    let dimension = positive(d, "dimension")?;
    let n = positive(d, "cells_per_axis")?;
    let noise = nonnegative(d, "noise")?;
    let slope = nonnegative(d, "slope")?;
    // floor(p^2/4) = floor(p/2) * ceil(p/2), with no machine-sized product.
    let phase = Q::from(period / 2) * period.div_ceil(2) / period;
    let lambda = Q::from(&slope / &phase).min(Q::from(1));
    let radius = Q::from((1, n)) / 2u32;
    let mut penalty = Q::from(&phase - &slope).max(Q::from(0));
    let mut factors = Vec::new();
    for mode in d["modes"].as_array().ok_or("modes must be an array")? {
        let r = nonnegative(mode, "radius")?;
        let rate = nonnegative(mode, "rate")?;
        if rate >= 1 {
            return Err("each rate must be strictly below one".into());
        }
        let gap = Q::from(1) - rate;
        let mu = slope.clone().min(gap.clone().recip());
        penalty += r * (Q::from(1) - Q::from(&mu * &gap));
        factors.push(mu.to_string());
    }
    let uncertainty = radius.clone() + noise.clone() * 2u32;
    let cost = Q::from(&uncertainty + &penalty);
    let offset = Q::from(&cost - &noise);
    let certificate = json!({
        "period": period, "grid_power": [n,dimension],
        "cover_radius": radius.to_string(), "mean_phase_distance": phase.to_string(),
        "phase_coefficient": lambda.to_string(), "transverse_coefficients": factors,
        "proof_penalty": penalty.to_string(), "subtract_from_min_reading_mean": offset.to_string(),
        "worst_certified_loss": cost.to_string(), "minimax_absolute_error": (uncertainty / 2u32).to_string()
    });
    if let Some(claim) = d.get("certificate") {
        if *claim != certificate {
            return Err("certificate differs from the exact product-model budget".into());
        }
    }
    Ok(json!({"verdict":"proved","model":"unit_cube_cycle_contractions","certificate":certificate}))
}
