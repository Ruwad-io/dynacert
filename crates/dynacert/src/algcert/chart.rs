//! Inclusion of an affine-parameter cubic family (all 20 coefficients)
//! in a normalized family (18 nonconstant coefficients), after moving
//! a simple equilibrium. The target's dynamical conclusions are external.
mod moving;
use super::{rational_box, SPoly as Poly};
use crate::api::{affine_terms, q};
use crate::graph::{solves, Mat};
use rug::{ops::Pow, Rational as R};
use serde_json::{json, Value};

fn id() -> Mat {
    vec![vec![R::from(1), R::new()], vec![R::new(), R::from(1)]]
}
fn pair(v: &Value) -> Result<Vec<R>, String> {
    v.as_array().filter(|a| a.len() == 2).ok_or("pair expected")?.iter().map(q).collect()
}
fn table(p: &Poly, i: u32, j: u32, k: u32) -> R {
    p.t.get(&vec![i, j, k]).cloned().unwrap_or_default()
}
fn coeff(p: &Poly, i: u32, j: u32, l: &R) -> R {
    table(p, i, j, 0) + table(p, i, j, 1) * l
}
fn bound(p: &Poly, i: u32, j: u32, l: &(R, R)) -> R {
    coeff(p, i, j, &l.0).abs().max(coeff(p, i, j, &l.1).abs())
}
fn monomials() -> impl Iterator<Item = (u32, u32)> {
    (0..=3).flat_map(|d| (0..=d).map(move |i| (i, d - i)))
}
fn read(v: &Value, target: bool) -> Result<[Poly; 2], String> {
    let mut out = [Poly::zero(3), Poly::zero(3)];
    for (p, name) in out.iter_mut().zip(["P", "Q"]) {
        for ((i, j), a, b) in affine_terms(&v[name])? {
            if i + j > 3 || (target && i + j == 0) {
                return Err("degree above three or constant in target".into());
            }
            let base = Poly::var(3, 0).pow(i as u32).mul(&Poly::var(3, 1).pow(j as u32));
            *p = p.add(&base.scale(&a)).add(&base.mul(&Poly::var(3, 2)).scale(&b));
        }
    }
    Ok(out)
}
fn compose(f: &[Poly; 2], axes: &[Poly; 2], m: &Mat, scale: &R) -> [Poly; 2] {
    let mut out = [Poly::zero(3), Poly::zero(3)];
    for (i, p) in f.iter().enumerate() {
        for (e, c) in &p.t {
            let t = axes[0].pow(e[0]).mul(&axes[1].pow(e[1])).mul(&Poly::var(3, 2).pow(e[2])).scale(c);
            for j in 0..2 {
                out[j] = out[j].add(&t.scale(&R::from(&m[j][i] * scale)));
            }
        }
    }
    out
}
fn write(p: &Poly) -> Value {
    Value::Array(
        monomials()
            .filter_map(|(i, j)| {
                let a = table(p, i, j, 0);
                let b = table(p, i, j, 1);
                (a != 0 || b != 0).then(|| json!([[i, j], [a.to_string(), b.to_string()]]))
            })
            .collect(),
    )
}
fn binom(n: u32, k: u32) -> u32 {
    if k == 0 || k == n {
        1
    } else {
        n
    }
}

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    evaluate(d, false)
}

pub(crate) fn frame(d: &Value) -> Result<Value, String> {
    evaluate(d, true)
}

fn evaluate(d: &Value, moving: bool) -> Result<Value, String> {
    if !moving && (d.get("frame").is_some() || d.get("source_box").is_some()) {
        return Err("use cubic_frame for a moving frame".into());
    }
    let target = &d["target"];
    if target["m"] != 1 {
        return Err("target must have one parameter".into());
    }
    let l = rational_box(&target["box"], 1)?.remove(0);
    let tol = q(&target["coefficient_radius"])?;
    // A scalar is shorthand for four equal radii. Apply each radius
    // before translation and composition, in the physical monomial basis.
    let (eps, radii) = if let Some(v) = d["source_radius"].as_array() {
        if v.len() != 4 {
            return Err("one source radius per degree 0..3 required".into());
        }
        let v = v.iter().map(q).collect::<Result<Vec<_>, _>>()?;
        let report = json!(v.iter().map(ToString::to_string).collect::<Vec<_>>());
        (v, report)
    } else {
        let v = q(&d["source_radius"])?;
        (vec![v.clone(); 4], json!(v.to_string()))
    };
    let r = q(&d["root_radius"])?;
    let time = q(&d["time"])?;
    if eps.iter().any(|e| e < &0) || tol < 0 || r <= 0 || time <= 0 {
        return Err("invalid widths or time scale".into());
    }
    let shift = pair(&d["origin"])?;
    let matrix = d["matrix"]
        .as_array()
        .filter(|a| a.len() == 2)
        .ok_or("2 x 2 matrix required")?
        .iter()
        .map(pair)
        .collect::<Result<Mat, _>>()?;
    let inv = solves(&matrix, &id()).ok_or("singular frame")?;
    let x = [Poly::var(3, 0), Poly::var(3, 1)];
    let shifted = std::array::from_fn::<_, 2, _>(|i| x[i].sub(&Poly::constant(3, shift[i].clone())));
    let dot = |row: &Vec<R>, v: &[Poly; 2]| v[0].scale(&row[0]).add(&v[1].scale(&row[1]));
    let axes = std::array::from_fn(|i| dot(&matrix[i], &x).add(&Poly::constant(3, shift[i].clone())));
    let canonical = read(target, true)?;
    let source = if d["source"] == "pushforward" {
        let inverse_axes = std::array::from_fn(|i| dot(&inv[i], &shifted));
        compose(&canonical, &inverse_axes, &matrix, &time.clone().recip())
    } else {
        read(&d["source"], false)?
    };
    let field = compose(&source, &axes, &inv, &time);
    // Independent Cartesian errors include the two constants. Triangle
    // bounds are taken after combining each individual transformed monomial.
    let mut noise = [Poly::zero(3), Poly::zero(3)];
    for (i, j) in monomials() {
        let mut t = axes[0].pow(i).mul(&axes[1].pow(j));
        for v in t.t.values_mut() {
            v.abs_mut();
        }
        for k in 0..2 {
            let row = inv[k][0].clone().abs() + inv[k][1].clone().abs();
            noise[k] = noise[k].add(&t.scale(&(row * &eps[(i + j) as usize] * &time)));
        }
    }
    let mid = R::from(&l.0 + &l.1) / R::from(2);
    let jac: Mat = field.iter().map(|p| vec![coeff(p, 1, 0, &mid), coeff(p, 0, 1, &mid)]).collect();
    let Some(y) = solves(&jac, &id()) else {
        return Ok(json!({"proved":false,"reason":"singular linearization"}));
    };
    let (mut displacement, mut lipschitz, mut worst) = (R::new(), R::new(), R::new());
    let mut bounds = vec![];
    for k in 0..2 {
        let g = x[k].sub(&dot(&y[k], &field));
        let err = dot(&vec![y[k][0].clone().abs(), y[k][1].clone().abs()], &noise);
        let mut mapping = R::new();
        let mut lip = R::new();
        for (i, j) in monomials() {
            let w = bound(&g, i, j, &l) + table(&err, i, j, 0);
            mapping += w.clone() * r.clone().pow(i + j);
            if i + j == 0 {
                continue;
            }
            lip += w * (i + j) * r.clone().pow(i + j - 1);
        }
        displacement = displacement.max(mapping);
        lipschitz = lipschitz.max(lip);
    }
    // A fixed point is in the image. This improves the bootstrap
    // radius and preserves an exact zero when every constant vanishes.
    for k in 0..2 {
        for (i, j) in monomials().filter(|(i, j)| i + j > 0) {
            let mut drift = bound(&field[k].sub(&canonical[k]), i, j, &l) + table(&noise[k], i, j, 0);
            for (a, b) in monomials().filter(|&(a, b)| a >= i && b >= j && a + b > i + j) {
                let c = bound(&field[k], a, b, &l) + table(&noise[k], a, b, 0);
                drift += c * binom(a, i) * binom(b, j) * displacement.clone().pow(a + b - i - j);
            }
            worst = worst.max(drift.clone());
            bounds.push(json!([k, i, j, drift.to_string()]));
        }
    }
    let root = displacement < r && lipschitz < 1;
    let mut out = json!({"proved":root && worst<=tol,"root":root,"mapping_bound":displacement.to_string(),
 "lipschitz":lipschitz.to_string(),"root_radius":r.to_string(),"source_radius":radii,
 "target_radius":tol.to_string(),"worst":worst.to_string(),"shift_bounds":bounds,
 "box":target["box"],"source":{"P":write(&source[0]),"Q":write(&source[1])}});
    if moving {
        out["proved"] = json!(false);
        if root {
            if field.iter().zip(&canonical).any(|(a, b)| !a.sub(b).is_zero()) {
                return Err("moving frame requires matching nominal polynomials".into());
            }
            moving::verify(&mut out, d, &canonical, &noise, &l, &displacement, &tol)?;
        }
    }
    Ok(out)
}
