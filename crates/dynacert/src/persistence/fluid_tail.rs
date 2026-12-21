//! Certify high-mode squeezing and Gaussian record simulation after low-mode interventions.
use super::binary::{fields, label};
use crate::api::q;
use rug::{ops::Pow, Integer, Rational as Q};
use serde_json::{json, Value};

struct Data {
    nu: Q,
    lambda: Q,
    radius: Q,
    tube: Q,
    step: Q,
    force: Q,
    offset: Q,
    retain: Q,
    noise: Q,
    modes: u32,
    prefix: u32,
    tolerance: Q,
}

fn scalar(v: &Value) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > 96) {
        return Err("scalar too long".into());
    }
    q(v)
}
impl Data {
    fn read(v: &Value) -> Result<Self, String> {
        let nu = scalar(&v["viscosity"])?;
        if nu <= 0 {
            return Err("positive viscosity required".into());
        }
        let lambda = match v["equation"].as_str() {
            Some("ks") => (nu.clone() + 1u32).square() / 4u32 / &nu,
            Some("ns2") => Q::new(),
            _ => return Err("expected ks or ns2".into()),
        };
        let modes = label(&v["cutoff"])?;
        let prefix = label(&v["prefix"])?;
        if modes == 0 || modes > u64::from(u32::MAX) || prefix > 512 {
            return Err("unsupported cutoff or prefix".into());
        }
        let d = Self {
            nu,
            lambda,
            radius: scalar(&v["radius"])?,
            tube: scalar(&v["tube"])?,
            step: scalar(&v["step_scale"])?,
            force: scalar(&v["forcing"])?,
            offset: scalar(&v["offset"])?,
            retain: scalar(&v["retain"])?,
            noise: scalar(&v["noise"])?,
            modes: modes as u32,
            prefix: prefix as u32,
            tolerance: scalar(&v["tolerance"])?,
        };
        if d.radius <= 0
            || d.tube <= d.radius
            || d.step <= 0
            || d.noise <= 0
            || d.offset < 0
            || d.force < 0
            || !(0..=1).contains(&d.retain)
            || !(0..=1).contains(&d.tolerance)
        {
            return Err("invalid norm, noise, retention, step or tolerance".into());
        }
        Ok(d)
    }

    fn derive(&self) -> Value {
        let t = self.step.clone().square() * &self.nu;
        let den = Q::from(1) - self.lambda.clone() * &t;
        if den <= 0 {
            return json!({"stop":"linear_growth"});
        }
        let b = den.recip();
        let source = t.clone() * &self.force + self.tube.clone().square() * &self.step;
        let lip = b.clone() * 2u32 * &self.tube * &self.step;
        if b.clone() * (&self.radius + source.clone()) >= self.tube || lip >= 1 {
            return json!({"stop":"local_tube"});
        }
        let a = (t.clone() * &self.nu * self.modes * self.modes + 1u32).recip();
        let g = b.clone() / (Q::from(1) - &lip);
        let q = b.clone() * &a + lip * &g;
        let h = b * (a * &self.radius + source);
        let rr = self.retain.clone().square();
        let c = (Q::from(1) - &rr) * q.clone().square() + rr * g.clone().square();
        let mut p = json!({"time":t.to_string(),"growth":g.to_string(),"high_gain":q.to_string(),
        "squeezing":q<1,"high_radius":h.to_string(),"contraction_squared":c.to_string()});
        if h + self.retain.clone() * &self.tube + &self.offset > self.radius {
            p["stop"] = json!("return_tube");
        } else if c >= 1 {
            p["stop"] = json!("contraction");
        } else {
            let bound =
                (g * &self.radius / &self.noise).square() * c.clone().pow(self.prefix) / 6u32 / (Q::from(1) - c);
            // Outward ceiling on a fixed grid, then clip to the probability range.
            let grid = Integer::from(1) << 128u32;
            let num = (bound * &grid).ceil().numer().clone().min(grid.clone());
            p["tv_squared_upper"] = json!(Q::from((num, grid)).to_string());
        }
        p
    }

    fn check(&self, claimed: Option<&Value>) -> Result<Value, String> {
        let proof = self.derive();
        if claimed.is_some_and(|p| p != &proof) {
            return Err("invalid fluid certificate".into());
        }
        let sufficient =
            proof.get("tv_squared_upper").map(q).transpose()?.is_some_and(|x| x <= self.tolerance.clone().square());
        Ok(json!({"verdict":if sufficient{"sufficient"}else{"undetermined"},"certificate":proof}))
    }
}
pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = [
        "task",
        "equation",
        "viscosity",
        "radius",
        "tube",
        "step_scale",
        "forcing",
        "offset",
        "retain",
        "noise",
        "cutoff",
        "prefix",
        "tolerance",
        "certificate",
    ];
    let claimed = match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..keys.len() - 1])?;
            None
        }
        Some("verify") => {
            fields(d, &keys)?;
            Some(&d["certificate"])
        }
        _ => return Err("expected search or verify".into()),
    };
    Data::read(d)?.check(claimed)
}
