//! Emit the concrete rational statement and all data needed by the Lean
//! checker. Source generation is not a claim that the kernel has run.
use super::{Mass, Recipe, Rule, System, Ticket, Q};
use std::fmt::Write;

fn join<T: ToString>(xs: impl IntoIterator<Item = T>) -> String {
    xs.into_iter().map(|x| x.to_string()).collect::<Vec<_>>().join(", ")
}

fn vec_q(v: &[Q]) -> String {
    format!("![{}]", join(v.iter().map(|p| format!("({p})"))))
}
fn word(w: &str) -> String {
    format!("[{}]", join(w.chars().map(|c| format!(".{c}"))))
}

fn header(p: &Rule, t: Ticket) -> String {
    format!(
        "import PowerExport
open GPower GLogic GFour GFour.Rates GFour.Rates.Exact Member Matrix Set FirstOrder
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
namespace GPowerGenerated

def data : Data where
  T := {}
  δ := 1/4
  Tp := by decide +kernel
  Tb := by decide +kernel
  dp := by decide +kernel
  db := by decide +kernel
  N := {}
  bound := by decide +kernel

def ix : Ticket := ⟨{}⟩
",
        p.threshold,
        p.exponent,
        join(t)
    )
}

pub(super) fn member(p: &Rule, x: &Mass, t: Ticket, inside: bool) -> String {
    let mut s = header(p, t);
    let rel = if inside { "∈" } else { "∉" };
    let field = if inside { "1" } else { "2" };
    writeln!(
        s,
        "def z : Law4 := {}
theorem result : guarded data z ix = some {inside} := by decide +kernel
theorem membership : liftVec z {rel} Exact.certified data :=
  (verified data z).2.2.{field}.mp ⟨ix, result⟩

#print axioms GPowerGenerated.membership
end GPowerGenerated",
        vec_q(x)
    )
    .unwrap();
    s
}

pub(super) fn transfer(
    system: &System,
    p: &Rule,
    labels: &[usize],
    t: Ticket,
    plan: &[Recipe],
    exact: bool,
    indices: [Option<usize>; 4],
) -> String {
    let mut s = header(p, t);
    let n = system.prior.len();
    let m = system.letters.len();
    let matrices = system
        .letters
        .iter()
        .map(|a| {
            let rows = a.iter().map(|r| join(r.iter().map(|v| format!("({v})")))).collect::<Vec<_>>();
            format!("!![{}]", rows.join(";\n     "))
        })
        .collect::<Vec<_>>();
    let cert =
        plan.iter().map(|r| format!("⟨{}, {}, {}⟩", word(&r.left), word(&r.right), r.weight)).collect::<Vec<_>>();
    writeln!(
        s,
        "def action : Fin {m} → Matrix (Fin {n}) (Fin {n}) ℚ :=
  ![{} ]
def init : Fin {n} → ℚ := {}
def marked : Fin {n} → Bool := ![{}]
def label : Fin {n} → Fin 4 := ![{}]
def cert : Fin {m} → Recipe Symbol :=
  ![{}]

theorem stochastic : Probabilistic action init := by decide +kernel
theorem ok : Valid data action init marked label cert ix := by decide +kernel
theorem all_words (w : List (Fin {m})) : score action init marked w ≤ {} := ok.upper w

#print axioms GPowerGenerated.stochastic
#print axioms GPowerGenerated.all_words",
        matrices.join(",\n    "),
        vec_q(&system.prior),
        join(&system.marked),
        join(labels),
        cert.join(",\n    "),
        p.threshold
    )
    .unwrap();
    if exact {
        let [Some(a), Some(b), k, Some(y)] = indices else { unreachable!("the lower-bound generators were checked") };
        writeln!(
            s,
            "
theorem start_ok : Starts init label := by decide +kernel
theorem rA : Realizes data action label {a} .A := by decide +kernel
theorem rB : Realizes data action label {b} .B := by decide +kernel
theorem rY : Realizes data action label {y} .Y := by decide +kernel
theorem exact_result : optimum action init marked = data.T :=
  ok.exact start_ok rA rB rY

#print axioms GPowerGenerated.exact_result"
        )
        .unwrap();
        if let Some(k) = k {
            writeln!(
                s,
                "
theorem rX : Realizes data action label {k} .X := by decide +kernel
theorem forced {{L : Language}} [L.Structure ℝ] [RealField L]
    {{A : Set ℝ}} {{S : Set (Fin {n} → ℝ)}}
    (h : Invariant action init marked S (3/4)) (hd : A.Definable L S) :
    (∅ : Set ℝ).Definable₁ L integers := by
  apply ok.force start_ok rA rB rX rY (by decide +kernel) _ hd
  rw [show (1:ℝ)-(data.δ:ℝ) = 3/4 by norm_num [data] ]
  exact h

#print axioms GPowerGenerated.forced"
            )
            .unwrap();
        }
    }
    s.push_str("end GPowerGenerated\n");
    s
}
