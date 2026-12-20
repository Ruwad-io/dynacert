//! Exact certificate for a paired loop on Z^d. Rows contain the linear
//! coefficients followed by the translation. The forward map is integral.
//! The rational reverse map is defined on integer states with integral image.
//! R F = id implies R^k F^k = id for every k >= 0, including definedness.
//! No external program, control flow, guards or loop counts are verified.
use crate::api::q;
use crate::graph::{matmul, Mat};
use rug::Rational;
use serde_json::{json, Value};

struct Rules {
    reverse_may_be_partial: bool,
}
impl Rules {
    fn standard() -> Self {
        // Only images of forward steps need an integral reverse step.
        Self { reverse_may_be_partial: true }
    }
}

fn parse(rows: &Value, n: usize, allow_fractions: bool) -> Result<Mat, String> {
    let rows = rows.as_array().filter(|v| v.len() == n).ok_or("expected matching dimensions")?;
    let mut m = Mat::with_capacity(n + 1);
    for row in rows {
        let row = row.as_array().filter(|r| r.len() == n + 1).ok_or("expected d coefficients and a translation")?;
        let coefficients = row.iter().map(q).collect::<Result<Vec<_>, _>>()?;
        if !allow_fractions && coefficients.iter().any(|c| !c.is_integer()) {
            return Err("forward map must preserve integer states".into());
        }
        m.push(coefficients);
    }
    let mut last = vec![Rational::new(); n + 1];
    last[n] = Rational::from(1);
    m.push(last);
    Ok(m)
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard();
    let obj = d.as_object().ok_or("expected a pair of affine maps")?;
    if obj.len() != 2 || !obj.contains_key("forward") || !obj.contains_key("reverse") {
        return Err("expected only forward and reverse".into());
    }
    let n = d["forward"].as_array().filter(|r| !r.is_empty()).ok_or("empty forward map")?.len();
    let f = parse(&d["forward"], n, false)?;
    let r = parse(&d["reverse"], n, rules.reverse_may_be_partial)?;
    let product = matmul(&r, &f);
    // Test the origin first, then the standard basis. If the origin is fixed,
    // a wrong linear column gives an actual counterexample with no offset.
    for j in std::iter::once(n).chain(0..n) {
        if (0..n).any(|i| product[i][j] != i32::from(i == j)) {
            let input: Vec<_> = (0..n).map(|i| i32::from(i == j)).collect();
            let output: Vec<_> = (0..n).map(|i| product[i][j].to_string()).collect();
            return Ok(json!({"verdict":"false","iterations":1,"input":input,"rational_output":output}));
        }
    }
    Ok(json!({"verdict":"proved","dimension":n,"iterations":"all_nonnegative"}))
}
