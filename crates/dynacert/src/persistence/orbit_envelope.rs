//! Bound every linear readout of every finite word on a three-state stochastic orbit.
//! Search combines a reachable inner hull and a common LP envelope. See ORBIT_ENVELOPE.md.
use super::{
    binary::{fields, index, tuple},
    probability::{distribution, dot, Matrix, Row},
};
use crate::api::q;
use grid::Grid;
use inner::Envelope;
use rug::{Integer, Rational as Q};
use serde_json::{json, Value};

mod grid;
mod inner;
mod propose;

// A side is ordered by the positions of the minimum, middle and maximum.
const ORDERS: [[usize; 3]; 6] = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];

struct Rules;
impl Rules {
    // Bit growth and exact work on both generated and submitted proofs.
    const LETTERS: usize = 24;
    const WEIGHT_BYTES: usize = 512;
    const SCALE_BITS: u32 = 128;
    const DEPTH: usize = 64;
    const WORDS: usize = 384;
    const READOUTS: usize = 128;
    const FORWARD: usize = 12_000;
    // At most 6*(KNOTS-1) variables. The largest proposed two-scale
    // mesh has 8^3 - 2*8^2 + 3 = 387 nodes.
    const KNOTS: usize = 387;
    const DYADIC: [u32; 3] = [2, 4, 8];
    // Candidate reconstructions only. Exact checks never read a tolerance.
    const ROUND: [f64; 4] = [1e-7, 1e-9, 1e-11, 0.];
    fn json() -> Value {
        json!({"letters":Self::LETTERS,"weight_bytes":Self::WEIGHT_BYTES,"scale_bits":Self::SCALE_BITS,
        "max_depth":Self::DEPTH,"words":Self::WORDS,"readouts":Self::READOUTS,"knots":Self::KNOTS,"forward":Self::FORWARD,
        "mesh_denominators":Self::DYADIC,"proposal_rounding":Self::ROUND})
    }
}

fn list(v: &Value, max: usize) -> Result<&[Value], String> {
    v.as_array().filter(|x| x.len() <= max).map(Vec::as_slice).ok_or("list length out of range".into())
}
fn rational(v: &Value) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > Rules::WEIGHT_BYTES) {
        return Err("coefficient too long".into());
    }
    q(v)
}
fn strings(v: &Row) -> Vec<String> {
    v.iter().map(ToString::to_string).collect()
}

struct Model {
    prior: Row,
    letters: Vec<Matrix>,
}

impl Model {
    fn read(d: &Value) -> Result<Self, String> {
        let prior = distribution(&d["prior"], 3)?;
        let mut letters = Vec::new();
        let mut scale = Integer::from(1);
        for v in list(&d["letters"], Rules::LETTERS)? {
            let m = tuple(v, 3)?.iter().map(|r| distribution(r, 3)).collect::<Result<Matrix, _>>()?;
            for p in m.iter().flatten() {
                scale.lcm_mut(p.denom());
                if scale.significant_bits() > Rules::SCALE_BITS {
                    return Err("transition scale too large".into());
                }
            }
            letters.push(m);
        }
        Ok(Self { prior, letters })
    }
}

fn readouts(d: &Value) -> Result<Matrix, String> {
    let Some(queries) = d.get("readouts") else { return Ok(vec![]) };
    list(queries, Rules::READOUTS)?.iter().map(|f| tuple(f, 3)?.iter().map(rational).collect()).collect()
}

fn envelopes(p: &[inner::Point]) -> Vec<Envelope> {
    (0..6).map(|side| Envelope::from(p, side)).collect()
}

fn check(model: &Model, certificate: &Value, queries: &Matrix, eps: &Q) -> Result<Value, String> {
    fields(certificate, &["grid", "heights", "words"])?;
    let g = Grid::read(&certificate["grid"])?;
    let h = tuple(&certificate["heights"], g.dim())?.iter().map(rational).collect::<Result<Row, _>>()?;
    g.check(model, &h)?;
    let points = inner::replay(model, &certificate["words"])?;
    let (gap, where_max) = g.gap(&envelopes(&points), &h);
    if gap < 0 {
        return Err("inconsistent support bounds".into());
    }
    let mut answers = Vec::new();
    for f in queries {
        let (i, value) = inner::best(&points, f);
        let edge = g.readout(f);
        let bound = edge.evaluate(&h);
        let width = bound.clone() - &value;
        if width < 0 || width > gap.clone() * (edge.a + edge.b) {
            return Err("inconsistent readout width".into());
        }
        answers.push(json!({"lower":value.to_string(),"upper":bound.to_string(),
            "width":width.to_string(),"word_index":i,"word":points[i].word}));
    }
    let verdict = if gap == 0 {
        "exact"
    } else if gap <= *eps {
        "within_tolerance"
    } else {
        "bounded"
    };
    Ok(json!({"verdict":verdict,"gap":gap.to_string(),"gap_witness":where_max,"answers":answers,
       "certificate":certificate,"inequalities":g.dim()*(model.letters.len()+1),"limits":Rules::json()}))
}

/// A certificate is a mathematical claim. Every receipt rechecks the
/// complete statement against the submitted prior and transition kernel.
/// The supplied readouts are never consulted when discovering the proof.
pub fn call_json(d: &Value) -> Result<Value, String> {
    fields(d, &["prior", "letters", "readouts", "tolerance", "certificate"])?;
    let model = Model::read(d)?;
    let queries = readouts(d)?;
    let eps = rational(&d["tolerance"])?;
    if !(0..=1).contains(&eps) {
        return Err("expected tolerance in [0,1]".into());
    }
    if let Some(v) = d.get("certificate") {
        return check(&model, v, &queries, &eps);
    }
    let (points, visits) = inner::explore(&model);
    let result = propose::find(&model, &points, &envelopes(&points), &eps);
    let words = points.iter().map(|p| &p.word).collect::<Vec<_>>();
    let cert = json!({"grid":strings(&result.grid.knots),"heights":strings(&result.heights),"words":words});
    let mut report = check(&model, &cert, &queries, &eps)?;
    report["search"] = json!({"linear_programs":result.programs,"forward_steps":visits});
    Ok(report)
}
