//! Finite graph to a common global Lipschitz certificate, on clipped affine cubes.
//! The cover, center images, consistency inequalities, cycle and prices are checked exactly.
use super::{cover, q, Point, Row, Rules, Q};
use crate::persistence::transition;
use serde_json::{json, Value};

fn values(p: &Point) -> Vec<String> {
    p.iter().map(ToString::to_string).collect()
}

fn distance(x: &Point, y: &Point) -> Q {
    x.iter().zip(y).map(|(a, b)| Q::from(a - b).abs()).max().unwrap_or_default()
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard();
    let map =
        d["map"].as_array().filter(|x| !x.is_empty() && x.len() <= rules.max_entries).ok_or("invalid map dimension")?;
    let rows = map.iter().map(|r| Row::parse(r, map.len())).collect::<Result<Vec<_>, _>>()?;
    let resolution = q(&d["resolution"])?;
    let t = q(&d["tolerance"])?;
    if t < 0 || resolution <= 0 || resolution > 1 {
        return Err("require nonnegative step tolerance and resolution in (0,1]".into());
    }
    let (centers, h, counts, _) = cover(&rows, &t, &resolution, &rules)?;
    let delay = counts.len() - 1;
    let sites: Vec<_> = centers.iter().map(values).collect();
    if d["task"] == "sites" {
        return Ok(json!({"sites":sites,"radius":h.to_string(),"cover_sizes":counts}));
    }
    let slope = q(&d["slope"])?;
    let eps = q(&d["noise"])?;
    if slope < 0 || eps < 0 {
        return Err("nonnegative slope and reading error required".into());
    }
    let v = d["readings"]
        .as_array()
        .filter(|a| a.len() == sites.len())
        .ok_or("one reading per site required")?
        .iter()
        .map(q)
        .collect::<Result<Vec<_>, _>>()?;
    for (i, x) in centers.iter().enumerate() {
        for (j, y) in centers[..i].iter().enumerate() {
            if Q::from(&v[i] - &v[j]).abs() > distance(x, y) + Q::from(&eps * 2u32) {
                return Err("readings incompatible with the error and Lipschitz bounds".into());
            }
        }
    }
    let samples: Vec<_> = centers
        .iter()
        .enumerate()
        .map(|(i, x)| {
            let image: Point = rows.iter().map(|r| r.eval(x).clamp(&Q::from(-1), &Q::from(1))).collect();
            json!([sites[i], values(&image), v[i].to_string()])
        })
        .collect();
    let sol = transition::call_json(&json!({"samples":samples,"slope":slope.to_string(),
        "task":d["task"],"certificate":d["certificate"]}))?;
    let cert = &sol["certificate"];
    let beta = q(&cert["value"])?;
    let prices = cert["potential"].as_array().ok_or("missing labels")?.iter().map(q).collect::<Result<Vec<_>, _>>()?;
    let span = Q::from(prices.iter().max().ok_or("missing label")? - prices.iter().min().ok_or("missing label")?);
    let lip = rows.iter().map(|r| &r.lip).max().ok_or("empty map")?;
    let charge = &h + Q::from(lip + 1u32) * &h * &slope;
    let lower = beta - &charge - &eps;
    let mut explicit = slope.clone();
    for _ in 0..delay {
        explicit = explicit * lip + 1u32;
    }
    let mut bound = explicit.clone();
    if t > 0 {
        let path = ((span + 2 * (delay + 1)) / t).max(slope);
        bound = bound.min(path);
    }
    let gap = charge + eps * 2u32;
    Ok(json!({"scope":"common_lower_bound_clipped_cube","verdict":"proved",
        "sites":sites,"cover_sizes":counts,"radius":h.to_string(),"delay":delay,
        "lower":lower.to_string(),"explicit_slope":explicit.to_string(),
        "slope_bound":bound.to_string(),"gap_above_nominal_defect":gap.to_string(),
        "certificate":cert}))
}
