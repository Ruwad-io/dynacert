//! Discovery and independent replay of universal safety lemmas.
//! Public contract, boundary theorem and resource limits in INVARIANT_LEMMA.md.
use super::binary::{fields, tuple};
use crate::api::q;
use chart::{dot, Lemma, Span, System};
use cone::Cone;
use rug::Rational as Q;
use serde_json::{json, Value};

mod budget;
mod chart;
mod cone;
mod lean;
mod session;
mod surd;
pub use session::Session;

type Row = Vec<Q>;

struct Rules;
impl Rules {
    const DIMENSION: usize = 32;
    const MODES: usize = 16;
    const INPUT_BYTES: usize = 64;
    const FORM_BYTES: usize = 512;
    const OUTPUT_BYTES: usize = 32768;
    const SCALE_BITS: u32 = 512;
    const IMAGES: usize = 200_000;
    const LEMMAS: usize = 32;
    const LEAN_PROOFS: usize = 96;
    const LEAN_TERMS: usize = 40000;
    const STREAM: usize = 256;
    const ROLLING: usize = 8;
    const SIGNATURE_MODES: usize = 4;
    const SIGNATURE_DIM: usize = 8;
    const SIGNATURE_DEPTH: usize = 3;
    const WORD_DEPTH: usize = 32;
    const WORD_TERMS: usize = 50_000;
}

fn scalar(v: &Value, limit: usize) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > limit) {
        return Err("coefficient too long".into());
    }
    q(v)
}
fn row(v: &Value, n: usize, limit: usize) -> Result<Row, String> {
    tuple(v, n)?.iter().map(|x| scalar(x, limit)).collect()
}

#[derive(Default)]
struct Trace {
    directions: usize,
    intervals: usize,
    images: usize,
    probes: usize,
    words: usize,
}
impl Trace {
    fn data(&self) -> Value {
        json!({"directions":self.directions,"intervals":self.intervals,
            "ray_images":self.images,"library_probes":self.probes,"word_steps":self.words})
    }
}

fn word_proves(system: &System, start: &[Q], w: &Value) -> Result<bool, String> {
    let w = w.as_array().filter(|v| v.len() <= Rules::WORD_DEPTH).ok_or("invalid word")?;
    let mut x = start.to_vec();
    for a in w {
        let i = a.as_u64().and_then(|i| usize::try_from(i).ok()).ok_or("invalid mode index")?;
        let m = system.modes.get(i).ok_or("unknown mode")?;
        x = m.iter().map(|r| dot(r, &x)).collect();
    }
    Ok(dot(&system.goal, &x) < 0)
}

fn short_word(system: &System, start: &[Q], trace: &mut Trace) -> Option<Value> {
    use std::collections::VecDeque;
    let mut front = VecDeque::from([(Vec::new(), start.to_vec())]);
    let limit = Rules::WORD_TERMS / (start.len() * start.len());
    while let Some((w, x)) = front.pop_front() {
        if w.len() >= Rules::WORD_DEPTH {
            break;
        }
        for (i, m) in system.modes.iter().enumerate() {
            if trace.words >= limit {
                return None;
            }
            trace.words += 1;
            let mut next = w.clone();
            next.push(i);
            let y: Row = m.iter().map(|r| dot(r, &x)).collect();
            if dot(&system.goal, &y) < 0 {
                return Some(json!({"word":next}));
            }
            front.push_back((next, y));
        }
    }
    None
}

fn verify(system: &System, start: &[Q], cert: &Value, trace: &mut Trace) -> Result<&'static str, String> {
    if let Some(v) = cert.get("lemma") {
        fields(cert, &["lemma"])?;
        let lemma = Lemma::read(v)?;
        if lemma.admits(start) && lemma.valid(system, trace) {
            return Ok("safe");
        }
    } else if let Some(w) = cert.get("word") {
        fields(cert, &["word"])?;
        if word_proves(system, start, w)? {
            return Ok("violated");
        }
    } else if cert.get("exhaustion").and_then(Value::as_bool) == Some(true) {
        fields(cert, &["exhaustion"])?;
        let outside = match system.span() {
            Span::Higher => false,
            Span::Line { nonnegative, .. } => {
                let a = dot(&system.goal, start);
                a < 0 || (!nonnegative && a > 0)
            }
            Span::Plane { chart, modes } => Cone::excludes(&modes, dot(&chart.h, start), dot(&chart.g, start), trace)?,
        };
        if outside {
            return Ok("violated");
        }
    }
    Err("invalid or inapplicable proof".into())
}

fn learn(system: &System) -> Result<Value, String> {
    let mut trace = Trace::default();
    let Some((rank, lemma)) = system.span().learn(system, &mut trace)? else {
        return Ok(json!({"verdict":"inconclusive","reason":"observable_rank_above_two"}));
    };
    let v = lemma.data();
    let mut replay = Trace::default();
    if !Lemma::read(&v)?.valid(system, &mut replay) {
        return Err("failed to replay discovered lemma".into());
    }
    Ok(json!({"verdict":"learned","rank":rank,"lemma":v,"search":trace.data(),"replay":replay.data()}))
}

fn solve(system: &System, start: &[Q], library: &[Value]) -> Result<Value, String> {
    let mut trace = Trace::default();
    let mut source = json!("discovery");
    let mut cert = None;
    if dot(&system.goal, start) < 0 {
        cert = Some(json!({"word":[]}));
        source = json!("initial");
    }
    if cert.is_none() {
        for (i, v) in library.iter().enumerate() {
            trace.probes += 1;
            let lemma = Lemma::read(v)?;
            if lemma.admits(start) && lemma.valid(system, &mut trace) {
                cert = Some(json!({"lemma":lemma.data()}));
                source = json!({"library":i});
                break;
            }
        }
    }
    if cert.is_none() {
        let learned = system.span().learn(system, &mut trace)?;
        let strengthening = if learned.is_none() { system.strengthen(&mut trace)? } else { None };
        if let Some((_, lem)) = learned.as_ref().filter(|(_, l)| l.admits(start)) {
            cert = Some(json!({"lemma":lem.data()}));
        } else if let Some(lem) = strengthening.as_ref().filter(|l| l.admits(start)) {
            cert = Some(json!({"lemma":lem.data()}));
            source = json!("strengthening");
        } else if let Some(w) = short_word(system, start, &mut trace) {
            cert = Some(w);
            source = json!("word");
        } else if learned.is_some() {
            cert = Some(json!({"exhaustion":true}));
            source = json!("exhaustion");
        }
    }
    let Some(cert) = cert else {
        return Ok(json!({"verdict":"inconclusive","reason":"observable_rank_above_two","search":trace.data()}));
    };
    let mut replay = Trace::default();
    let verdict = verify(system, start, &cert, &mut replay)?;
    Ok(json!({"verdict":verdict,"certificate":cert,"source":source,"search":trace.data(),"replay":replay.data()}))
}

/// A stored lemma is untrusted. All its identities, endpoint signs, input
/// membership and implication of the requested observation are rechecked.
pub fn call_json(d: &Value) -> Result<Value, String> {
    if d["task"] == "compare" {
        return budget::compare(d);
    }
    if d["task"] == "stream" {
        return session::stream(d);
    }
    if d["task"] == "signature" {
        return session::signature(d);
    }
    if d["task"] == "lean" {
        return lean::export(d);
    }
    let system = System::read(d)?;
    match d["task"].as_str() {
        Some("learn") => {
            fields(d, &["task", "goal", "modes"])?;
            learn(&system)
        }
        Some("check") => {
            fields(d, &["task", "goal", "modes", "lemma"])?;
            let lemma = Lemma::read(&d["lemma"])?;
            let mut trace = Trace::default();
            if !lemma.valid(&system, &mut trace) {
                return Err("invalid lemma".into());
            }
            Ok(json!({"verdict":"sufficient","replay":trace.data()}))
        }
        Some(task @ ("verify" | "solve")) => {
            let start = row(&d["initial"], system.goal.len() - 1, Rules::INPUT_BYTES)?;
            system.check_scale(&start)?;
            if task == "verify" {
                fields(d, &["task", "goal", "modes", "initial", "certificate"])?;
                let mut trace = Trace::default();
                let verdict = verify(&system, &start, &d["certificate"], &mut trace)?;
                Ok(json!({"verdict":verdict,"certificate":d["certificate"],"replay":trace.data()}))
            } else {
                fields(d, &["task", "goal", "modes", "initial", "library"])?;
                let library = match d.get("library") {
                    None => &[][..],
                    Some(v) => v.as_array().filter(|xs| xs.len() <= Rules::LEMMAS).ok_or("invalid library")?.as_slice(),
                };
                solve(&system, &start, library)
            }
        }
        _ => Err("expected learn, check, solve, verify, lean, stream, compare or signature".into()),
    }
}
