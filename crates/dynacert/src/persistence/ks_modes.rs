//! Global absorbing ball and spectral cone on odd periodic Kuramoto--Sivashinsky.
//! See KS_MODES.md. This checks an infinite-tail estimate, not a Galerkin orbit.
use crate::{api::q, ellipsoid::posdef};
use rug::Rational as Q;
use serde_json::{json, Value};

struct Rules {
    beta: Vec<Q>,
    mu: Q,
    cap: Q,
    radius: Q,
    background_norm: Q,
    saturation: Q,
    head: usize,
    max_modes: usize,
    tail_factor: usize,
    relative: Q,
}
impl Rules {
    // Limit certificate denominators in the exponential upper bound.
    const MAX_BITS: u32 = 4096;
    fn standard() -> Self {
        // A three-harmonic trial chosen by floating Cholesky screening.
        // Exact Schur and norm tests below must pass at the requested viscosity.
        Self {
            beta: vec![Q::from((9, 4)), Q::from((13, 4)), Q::from(1)],
            mu: Q::from((1, 2)),
            cap: Q::from(24),
            radius: Q::from(7),
            background_norm: Q::from((14, 5)),
            saturation: Q::from(10),
            head: 12,       // twice the largest frequency of the trial
            max_modes: 128, // limit on trial cuts, unrelated to PDE dimension
            tail_factor: 4, // evaluate the near-gap sum through four times the cut
            relative: Q::from((97, 100)),
        } // retain at least three percent coercivity
    }
    fn beta_at(&self, k: usize) -> Q {
        if k == 0 || k % 2 != 0 {
            return Q::new();
        }
        self.beta.get(k / 2 - 1).cloned().unwrap_or_default()
    }
    fn background(&self, nu: &Q) -> Result<Value, String> {
        let n = self.head;
        let width = 2 * self.beta.len();
        let b: Vec<_> = (1..=n).map(|k| self.beta_at(k) * 2u32 / k).collect();
        let norm: Q = b.iter().map(|x| x.clone().square()).sum();
        let bound: Q = self.beta.iter().map(|v| v.clone().abs() * 2u32).sum();
        let tail = lambda(nu, n + 1) - &self.mu - &bound;
        if n < width
            || tail <= 0
            || !increasing(nu, n + 1)
            || norm >= self.background_norm.clone().square()
            || self.cap >= self.mu.clone() * self.radius.clone().square()
            || self.background_norm.clone() + &self.radius >= self.saturation
        {
            return Err("unproved absorption or tail bound".into());
        }
        let cost = bound.square() / &tail;
        let mut matrix = vec![vec![Q::new(); n + 1]; n + 1];
        for i in 1..=n {
            for j in 1..=n {
                matrix[i - 1][j - 1] = self.beta_at(i + j) - self.beta_at(i.abs_diff(j));
            }
            matrix[i - 1][i - 1] += lambda(nu, i) - &self.mu;
            if i > n - width {
                matrix[i - 1][i - 1] -= &cost;
            }
            let edge = -(lambda(nu, i) - self.mu.clone() * 2u32) * &b[i - 1] / 2u32;
            matrix[i - 1][n] = edge.clone();
            matrix[n][i - 1] = edge;
        }
        matrix[n][n] = self.cap.clone() - self.mu.clone() * &norm;
        if !posdef(&matrix) {
            return Err("background Schur matrix is not positive definite".into());
        }
        Ok(json!({"beta":self.beta.iter().map(Q::to_string).collect::<Vec<_>>(),
           "head":n,"mu":self.mu.to_string(),"cap":self.cap.to_string(),
           "background_norm_squared":norm.to_string(),"tail_lower":tail.to_string(),
           "schur_cost":cost.to_string(),"ball_radius":self.radius.to_string(),
           "origin_bound":(self.radius.clone()+&self.background_norm).to_string(),
           "saturation":self.saturation.to_string()}))
    }

    fn cone(&self, nu: &Q, m: usize) -> Option<Value> {
        if !(1..=self.max_modes).contains(&m) || !increasing(nu, m + 1) {
            return None;
        }
        let gamma = (lambda(nu, m) + lambda(nu, m + 1)) / 2u32;
        let last = m * self.tail_factor;
        let first = last + 1;
        if gamma <= 0 || nu.clone() * first * first * first * first / 2u32 < gamma.clone() + first * first {
            return None;
        }
        let mut gap = lambda(nu, m + 1) - &gamma;
        let mut sum = Q::from(2) / nu / last;
        for k in 1..=last {
            let d = if k <= m { gamma.clone() - lambda(nu, k) } else { lambda(nu, k) - &gamma };
            if d <= 0 {
                return None;
            }
            if d < gap {
                gap = d.clone();
            }
            sum += Q::from(k * k) / d;
        }
        if (self.saturation.clone() * 2u32).square() * &sum >= self.relative.clone().square() * &gap {
            return None;
        }
        let dissipation = (Q::from(1) - &self.relative) * &gap;
        Some(json!({"modes":m,"gamma":gamma.to_string(),"gap":gap.to_string(),
          "sum_through":last,"weighted_sum_upper":sum.to_string(),"relative":self.relative.to_string(),
          "coercivity":dissipation.to_string(),"inverse_lipschitz_squared":2}))
    }
}

fn increasing(nu: &Q, k: usize) -> bool {
    nu.clone() * 2u32 * k * k >= 1
}
fn lambda(nu: &Q, k: usize) -> Q {
    nu.clone() * k * k * k * k - k * k
}

// Error of a field reconstructed by terminal matching, conditional on a
// validated projected residual. All arguments bound norms, not squares.
fn terminal_bound(v: &Value, cone: &Value, rules: &Rules) -> Result<Value, String> {
    let time = q(&v["time"])?;
    let noise = q(&v["noise"])?;
    let residual = q(&v["residual"])?;
    let force = q(&v["force_error"])?;
    if time < 0 || noise < 0 || residual < 0 || force < 0 {
        return Err("negative time or uncertainty".into());
    }
    let gamma = q(&cone["gamma"])?;
    let coercivity = q(&cone["coercivity"])?;
    // exp(347/500)>2 by its first six Taylor terms. Cap output size;
    // using fewer powers of two only increases the upper bound.
    let bits: Q = (gamma.clone() * &time * 1000u32 / 347u32).floor();
    let powers = bits.numer().to_u32().unwrap_or(u32::MAX).min(Rules::MAX_BITS);
    let initial = rules.saturation.clone().square() / (rug::Integer::from(1) << powers);
    let mismatch = (noise.clone() + &residual).square() * 2u32;
    let forcing = force.clone().square() / (coercivity * gamma * 4u32);
    let total = initial.clone() + &mismatch + &forcing;
    Ok(json!({"time":time.to_string(),"noise":noise.to_string(),"residual":residual.to_string(),
      "force_error":force.to_string(),"initial_squared":initial.to_string(),"data_squared":mismatch.to_string(),
      "forcing_squared":forcing.to_string(),"error_squared_upper":total.to_string()}))
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let nu = q(&d["nu"])?;
    if nu <= 0 {
        return Err("positive viscosity expected".into());
    }
    let rules = Rules::standard();
    let background = rules.background(&nu)?;
    let cone = match d["task"].as_str() {
        Some("search") => (1..=rules.max_modes).find_map(|m| rules.cone(&nu, m)),
        Some("verify") => d["certificate"]["cone"]["modes"]
            .as_u64()
            .and_then(|v| usize::try_from(v).ok())
            .and_then(|m| rules.cone(&nu, m)),
        _ => return Err("task must be search or verify".into()),
    }
    .ok_or("no verified spectral cut")?;
    let mut certificate = json!({"nu":nu.to_string(),"background":background,"cone":cone});
    if let Some(value) = d.get("nu_max") {
        let high = q(value)?;
        if high < nu {
            return Err("reversed viscosity interval".into());
        }
        // The energy comparison is affine before eliminating the high modes.
        // Each signed distance from the spectral midpoint increases in nu,
        // and the tail majorant decreases. One fixed cut therefore suffices.
        certificate["background_at_max"] = rules.background(&high)?;
        certificate["nu_max"] = json!(high.to_string());
    }
    if let Some(value) = d.get("fit") {
        certificate["fit"] = terminal_bound(value, &certificate["cone"], &rules)?;
    }
    if d["task"] == "verify" && d["certificate"] != certificate {
        return Err("mode witness differs from reconstruction".into());
    }
    Ok(json!({"scope":"odd_periodic_ks_global_attractor_fourier_projection",
      "verdict":"proved","modes":certificate["cone"]["modes"],"certificate":certificate}))
}
