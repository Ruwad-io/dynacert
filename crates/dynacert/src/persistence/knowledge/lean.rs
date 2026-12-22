//! Emit declarations from checked algebraic predicates and explicit words.
//! Only canonical rationals and program-generated identifiers reach Lean.
//! The caller still has to elaborate the source and verify the declarations.
use super::{fields, row, verify, Cone, Lemma, Row, Rules, System, Trace, Q};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

use super::chart::{dot, pull, Chart};
use super::surd::Root;

const HEADER: &str = include_str!("Kernel.lean");

fn number(x: &Q) -> String {
    format!("({x} : ℝ)")
}
fn form(r: &[Q]) -> String {
    let mut terms = Vec::new();
    if r[0] != 0 {
        terms.push(number(&r[0]))
    }
    for (i, c) in r[1..].iter().enumerate() {
        if c != &0 {
            terms.push(format!("{} * x.x{}", number(c), i))
        }
    }
    if terms.is_empty() {
        return "(0 : ℝ)".into();
    }
    format!("({})", terms.join(" + "))
}

fn predicate(l: &Lemma) -> Result<String, String> {
    Ok(match l {
        Lemma::Line { h, equality } => format!("0 {} {}", if *equality { "=" } else { "≤" }, form(h)),
        Lemma::Plane { chart, cone } => {
            let y = form(&chart.h);
            let z = form(&chart.g);
            match cone.as_ref() {
                Cone::Apex => format!("{y} = 0 ∧ {z} = 0"),
                Cone::Range { lower, upper } => {
                    if let (Some(a), Some(b)) = (lower.as_rational(), upper.as_rational()) {
                        let (a, b) = (number(a), number(b));
                        let s = format!("({y} + {z})");
                        format!("0 ≤ {s} ∧ {a} * {s} ≤ {y} ∧ {y} ≤ {b} * {s}")
                    } else {
                        format!("wedge {} {} {y} {z}", real(lower), real(upper))
                    }
                }
            }
        }
    })
}

#[derive(Default)]
struct Module {
    out: String,
    dims: BTreeSet<usize>,
    modes: BTreeMap<Vec<Row>, usize>,
    goals: BTreeMap<Row, usize>,
    lemmas: BTreeMap<String, usize>,
    preservation: BTreeSet<(usize, usize)>,
    implication: BTreeSet<(usize, usize)>,
    manifest: Vec<Value>,
}

impl Module {
    fn state(&mut self, n: usize) {
        if self.dims.insert(n) {
            writeln!(self.out, "\nstructure State{n} where").unwrap();
            for i in 0..n {
                writeln!(self.out, "  x{i} : ℝ").unwrap()
            }
        }
    }

    fn mode(&mut self, n: usize, m: &[Row]) -> usize {
        if let Some(i) = self.modes.get(m) {
            return *i;
        }
        let i = self.modes.len();
        self.modes.insert(m.to_vec(), i);
        let fs = m.iter().map(|r| form(r)).collect::<Vec<_>>().join(", ");
        writeln!(self.out, "\ndef mode{i} (x : State{n}) : State{n} := ⟨{fs}⟩").unwrap();
        i
    }

    fn goal(&mut self, n: usize, r: &Row) -> usize {
        if let Some(i) = self.goals.get(r) {
            return *i;
        }
        let i = self.goals.len();
        self.goals.insert(r.clone(), i);
        writeln!(self.out, "\ndef goal{i} (x : State{n}) : ℝ := {}", form(r)).unwrap();
        i
    }

    fn lemma(&mut self, n: usize, l: &Lemma) -> Result<usize, String> {
        let key = l.data().to_string();
        if let Some(i) = self.lemmas.get(&key) {
            return Ok(*i);
        }
        let i = self.lemmas.len();
        self.lemmas.insert(key, i);
        let pred = predicate(l)?;
        writeln!(
            self.out,
            r#"
def inv{i} (x : State{n}) : Prop := {pred}

theorem transfer{i} {{M : Type}} (T : M → State{n} → State{n})
    (ok : ∀ a x, inv{i} x → inv{i} (T a x))
    (x : State{n}) (hx : inv{i} x) (w : List M) : inv{i} (run T x w) := by
  induction w generalizing x with
  | nil => exact hx
  | cons a w ih => exact ih (T a x) (ok a x hx)"#
        )
        .unwrap();
        Ok(i)
    }

    fn conditions(
        &mut self,
        n: usize,
        k: usize,
        modes: &[usize],
        g: usize,
        lemma: &Lemma,
        s: &System,
    ) -> Result<(), String> {
        for (j, i) in modes.iter().enumerate() {
            if self.preservation.insert((k, *i)) {
                writeln!(self.out, "\ntheorem keep{k}_{i} (x : State{n}) (hx : inv{k} x) : inv{k} (mode{i} x) := by")
                    .unwrap();
                if let Some((chart, l, u)) = algebraic(lemma) {
                    let a = chart.affine(&pull(&chart.h, &s.modes[j])).ok_or("projection failed")?;
                    let b = chart.affine(&pull(&chart.g, &s.modes[j])).ok_or("projection failed")?;
                    let x = cuts(&a.0[0], &b.0[0], l, u);
                    let y = cuts(&a.0[1], &b.0[1], l, u);
                    let z = cuts(&a.1, &b.1, l, u);
                    writeln!(
                        self.out,
                        "  unfold inv{k} at hx\n  simp only [inv{k}, mode{i}, wedge]\n  refine ⟨?_, ?_, ?_⟩"
                    )
                    .unwrap();
                    for t in 0..3 {
                        writeln!(self.out, "  · exact {}", bound(&x[t], &y[t], &z[t], l, u)).unwrap();
                    }
                } else {
                    writeln!(self.out, "  simp only [inv{k}, mode{i}] at *").unwrap();
                    if matches!(lemma, Lemma::Line { .. }) {
                        writeln!(self.out, "  linarith").unwrap();
                    } else {
                        writeln!(self.out, "  repeat' apply And.intro\n  all_goals linarith").unwrap();
                    }
                }
            }
        }
        if self.implication.insert((k, g)) {
            writeln!(self.out, "\ntheorem implies{k}_{g} (x : State{n}) (hx : inv{k} x) : 0 ≤ goal{g} x := by")
                .unwrap();
            if let Some((chart, l, u)) = algebraic(lemma) {
                let ([a, b], c) = chart.affine(&s.goal).ok_or("output projection failed")?;
                let proof = bound(&Root::rational(a), &Root::rational(b), &Root::rational(c), l, u);
                writeln!(self.out, "  unfold inv{k} at hx\n  unfold goal{g}\n  exact {proof}").unwrap();
            } else {
                writeln!(self.out, "  simp only [inv{k}, goal{g}] at *\n  linarith").unwrap();
            }
        }
        Ok(())
    }

    fn add(&mut self, s: &System, x: &[Q], cert: &Value) -> Result<(), String> {
        let i = self.manifest.len();
        let n = x.len();
        self.state(n);
        let ms: Vec<_> = s.modes.iter().map(|m| self.mode(n, m)).collect();
        let g = self.goal(n, &s.goal);
        let init = x.iter().map(number).collect::<Vec<_>>().join(", ");
        writeln!(self.out, "\ndef start{i} : State{n} := ⟨{init}⟩\n\ninductive Letter{i} where").unwrap();
        for j in 0..ms.len() {
            writeln!(self.out, "  | a{j}").unwrap()
        }
        writeln!(self.out, "\ndef step{i} : Letter{i} → State{n} → State{n}").unwrap();
        for (j, m) in ms.iter().enumerate() {
            writeln!(self.out, "  | .a{j} => mode{m}").unwrap()
        }
        let mut item = json!({"name":format!("Learned.answer{i}"),"goal":g,"modes":ms});
        if let Some(lemma) = cert.get("lemma") {
            let l = Lemma::read(lemma)?;
            let k = self.lemma(n, &l)?;
            self.conditions(n, k, &ms, g, &l, s)?;
            writeln!(
                self.out,
                r#"
theorem closed{i} (a : Letter{i}) (x : State{n}) (hx : inv{k} x) : inv{k} (step{i} a x) := by
  cases a with"#
            )
            .unwrap();
            for (j, m) in ms.iter().enumerate() {
                writeln!(self.out, "  | a{j} => exact keep{k}_{m} x hx").unwrap();
            }
            writeln!(self.out, "\ntheorem initial{i} : inv{k} start{i} := by").unwrap();
            if let Some((chart, lo, hi)) = algebraic(&l) {
                let y = dot(&chart.h, x);
                let z = dot(&chart.g, x);
                writeln!(self.out, "  simp only [inv{k}, start{i}, wedge]\n  refine ⟨?_, ?_, ?_⟩").unwrap();
                for t in cuts(&y, &z, lo, hi) {
                    writeln!(self.out, "  · exact {}", positive(&t)).unwrap();
                }
            } else {
                writeln!(self.out, "  norm_num [inv{k}, start{i}]").unwrap();
            }
            writeln!(
                self.out,
                r#"
theorem answer{i} (w : List Letter{i}) : 0 ≤ goal{g} (run step{i} start{i} w) :=
  implies{k}_{g} _ (transfer{k} step{i} closed{i} start{i} initial{i} w)"#
            )
            .unwrap();
            item["transfer"] = json!(format!("Learned.transfer{k}"));
        } else if let Some(word) = cert.get("word").and_then(Value::as_array) {
            let path = word.iter().map(|v| format!(".a{}", v.as_u64().unwrap())).collect::<Vec<_>>().join(", ");
            let mut defs = vec![format!("goal{g}"), "run".into(), format!("start{i}")];
            if !word.is_empty() {
                defs.push(format!("step{i}"));
                for j in word.iter().map(|v| ms[v.as_u64().unwrap() as usize]).collect::<BTreeSet<_>>() {
                    defs.push(format!("mode{j}"));
                }
            }
            writeln!(
                self.out,
                "\ntheorem answer{i} : goal{g} (run step{i} start{i} [{path}]) < 0 := by\n  norm_num [{}]",
                defs.join(", ")
            )
            .unwrap();
            item["word"] = json!(word);
        } else {
            return Err("structural exhaustion has no Lean exporter".into());
        }
        writeln!(self.out, "\n#print axioms answer{i}").unwrap();
        self.manifest.push(item);
        Ok(())
    }
}

pub(super) fn export(d: &Value) -> Result<Value, String> {
    fields(d, &["task", "proofs"])?;
    let proofs =
        d["proofs"].as_array().filter(|v| (1..=Rules::LEAN_PROOFS).contains(&v.len())).ok_or("invalid proof count")?;
    let mut m = Module { out: HEADER.to_owned(), ..Default::default() };
    let mut terms = 0;
    for proof in proofs {
        fields(proof, &["task", "initial", "goal", "modes", "certificate"])?;
        if proof["task"] != "verify" {
            return Err("expected a verify request".into());
        }
        let s = System::read(proof)?;
        let n = s.goal.len() - 1;
        terms += (n + 1) * (n * s.modes.len() + 2);
        if terms > Rules::LEAN_TERMS {
            return Err("Lean export limit".into());
        }
        let x = row(&proof["initial"], n, Rules::INPUT_BYTES)?;
        s.check_scale(&x)?;
        verify(&s, &x, &proof["certificate"], &mut Trace::default())?;
        m.add(&s, &x, &proof["certificate"])?;
    }
    m.out.push_str("\nend Learned\nend\n");
    Ok(json!({"verdict":"source","lean":m.out,"declarations":m.manifest,"distinct_lemmas":m.lemmas.len(),
            "distinct_preservations":m.preservation.len(),"distinct_implications":m.implication.len()}))
}

fn algebraic(l: &Lemma) -> Option<(&Chart, &Root, &Root)> {
    if let Lemma::Plane { chart, cone } = l {
        if let Cone::Range { lower, upper } = cone.as_ref() {
            if lower.as_rational().is_none() || upper.as_rational().is_none() {
                return Some((chart, lower, upper));
            }
        }
    }
    None
}

fn real(root: &Root) -> String {
    let (a, b, d) = root.coefficients();
    if b == &0 {
        number(a)
    } else {
        format!("({} + {} * Real.sqrt {})", number(a), number(b), number(d))
    }
}

// The three homogeneous inequalities of a wedge evaluated on a rational pair.
fn cuts(y: &Q, z: &Q, l: &Root, u: &Root) -> [Root; 3] {
    let s = y.clone() + z;
    [Root::rational(s.clone()), l.affine(-s.clone(), y), u.affine(s, &(-y.clone()))]
}

fn positive(v: &Root) -> String {
    let (a, b, d) = v.coefficients();
    if b == &0 {
        return format!("(replaceNN (show 0 ≤ {} by norm_num) (by ring))", number(a));
    }
    format!(
        "(replaceNN (root2 {} {} {} (by norm_num) (by norm_num [test2])) (by ring))",
        number(a),
        number(b),
        number(d)
    )
}

// A*t+B*(1-t). The bound is in one quadratic field and the ray
// parameter may be in another. Lean checks the expansion by ring.
fn end_sign(a: &Root, b: &Root, t: &Root) -> String {
    let (p, r, d) = a.coefficients();
    let (q, s, f) = b.coefficients();
    debug_assert_eq!(d, f);
    let (u, v, e) = t.coefficients();
    let da = p.clone() - q;
    let db = r.clone() - s;
    let x = da.clone() * u + q;
    let y = db.clone() * u + s;
    let z = da * v;
    let w = db * v;
    if w == 0 && z == 0 {
        return positive(&Root::new(x, y, d.clone()));
    }
    if w == 0 && y == 0 {
        return positive(&Root::new(x, z, e.clone()));
    }
    format!(
        "(replaceNN (root4 {} {} {} {} {} {} (by norm_num) (by norm_num) (by norm_num [test4, test2])) (by ring))",
        number(&x),
        number(&y),
        number(&z),
        number(&w),
        number(d),
        number(e)
    )
}

fn bound(a: &Root, b: &Root, c: &Root, l: &Root, u: &Root) -> String {
    format!(
        "replaceNN (onWedge {} {} {} hx {} {} {}) (by ring)",
        real(a),
        real(b),
        real(c),
        positive(c),
        end_sign(a, b, l),
        end_sign(a, b, u)
    )
}
