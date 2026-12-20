//! Validated integrator of dynacert.
//!
//! Taylor method in Moore intervals for an autonomous system u' = N_i(u) / D_i(u) (`Poly<Iv>` polynomials):
//! (a) a priori enclosure E such that u0 + [0, h]·F(E) ⊆ E (Picard lemma: the solution from u0 exists on
//! [0, h] and stays in E); (b) u(t) ∈ Σ_{k<p} c_k(u0) t^k + c_p(E) t^p, where c_k are the Taylor coefficients
//! computed by automatic differentiation (u_{k+1} = F(u)_k / (k + 1)) and c_p(E) bounds the order-p coefficient
//! along any path in E (Lagrange remainder; autonomous system). Iv arithmetic (outward rounding).
//! Wrapping control: Lohner sets c + B·r (`Set::Doubleton`, `lohner`), with DΦ from the variational equation
//! (`variational`); a box input with `with_dphi` also goes through Lohner.
//!
//! Modules: `jet` (Taylor jets), `picard` (one validated step), `variational` (DΦ over a step), `lohner`
//! (wrapping control), `section` (first return to a hyperplane, certified count of its fixed points), `polar`
//! (first return near a planar focus).
//! No setting in the API: `Rules::standard()`. An arithmetic panic (non-finite interval) becomes NotConcluded.
//! Written on 2026-12-20; not yet reviewed.
pub(crate) mod jet;
/// Generic Taylor jets (Iv for enclosures, f64 for the search layer).
pub use jet::{eval_serie, taylor_sparse, JetNum, Sparse, SparseField};
mod lohner;
mod picard;
pub mod polar;
pub mod prim;
pub mod section;
#[cfg(test)]
mod tests_lohner;
mod variational;

use crate::arith::{Iv, Num};
use crate::poly::Poly;
pub use polar::{Count, Displacement, Return};
pub use section::{first_return, hit, Hyperplane, Section};

/// Fixed rules of the module (one value, one reason).
#[derive(Clone, Debug)]
pub struct Rules {
    /// Taylor order p: 10 is enough for steps ≈ 1/40 in double precision (remainder ≈ h^p)
    pub order: usize,
    /// maximum step length: 1/40 keeps the O(h²) dependency excess below the tube width
    pub max_step: f64,
    /// steps per turn for the polar return (2π / 256 ≈ 0.0245, same reason)
    pub steps_per_turn: usize,
    /// Picard iterations before giving up
    pub iter_picard: usize,
    /// relative widening of a component that overflows
    pub inflate: f64,
    /// beyond these sizes the enclosure is useless: refuse instead of a floating-point overflow
    pub max_width: f64,
    pub abs_max: f64,
    /// splitting depth of `count`
    pub count_depth: usize,
    /// if a step fails, double the number of steps, at most this many times (stiff fields: Lorenz)
    pub doublings: usize,
    /// count of the fixed points of a return: depth below which Krawczyk on a Newton-centred box is not tried
    /// (large pieces: the Newton point is far from a zero)
    pub centre_depth: usize,
    /// count with parameters: splitting depth of the parameter box (2^8 parts at most)
    pub parameter_depth: usize,
    /// crossing of a section: shortenings of the crossing step (each divides the excess ρ-width × |g|)
    pub refinements: usize,
    /// crossing of a section: step lengths tried (max_step, max_step / 2, …) before giving up on the set
    pub crossing_tries: usize,
    /// crossing of a section by a set long along the flow: steps allowed between the first contact and the end
    pub crossing_steps: usize,
    /// crossing: Newton iterations for the centre's crossing time (quadratic convergence: 30 is ample)
    pub newton_iterations: usize,
    /// crossing: stop short of the centre's crossing time by this many times the set's own crossing spread
    /// |g(X)| / S (2: every point is still before the section, checked)
    pub centre_margin: f64,
    /// crossing: length of the final mean-value step, in units of that margin (4 > 2 × 2 covers the spread)
    pub centre_window: f64,
}
impl Rules {
    pub fn standard() -> Self {
        Rules {
            order: 10,
            max_step: 1.0 / 40.0,
            steps_per_turn: 256,
            iter_picard: 30,
            inflate: 0.2,
            max_width: 1e3,
            abs_max: 1e6,
            count_depth: 16,
            doublings: 8,
            centre_depth: 2,
            parameter_depth: 8,
            refinements: 6,
            crossing_tries: 2,
            crossing_steps: 64,
            newton_iterations: 30,
            centre_margin: 2.0,
            centre_window: 4.0,
        }
    }
}

/// Verdict of an integrator: it proves an enclosure or does not conclude; it never refutes.
#[derive(Clone, Debug)]
pub enum Issue<T> {
    Proved(T),
    NotConcluded(String),
}

/// Auxiliary analytic quantity w = φ(ℓ(u)), ℓ(u) = c + Σ_l a_l u_l (see `prim`).
#[derive(Clone, Debug, PartialEq)]
pub struct Aux {
    pub f: prim::Prim,
    pub a: Vec<Iv>,
    pub c: Iv,
}
impl Aux {
    pub(crate) fn arg(&self, u: &[Iv]) -> Iv {
        self.a.iter().zip(u).fold(self.c, |s, (a, x)| s.add(&a.mul(x)))
    }
}

/// Field u'_i = num_i / den_i (den_i = None: 1). The polynomials have `n + aux.len()` variables: the state u, then
/// the auxiliary quantities w_j = φ_j(ℓ_j(u)) (empty `aux`: a rational field in u).
#[derive(Clone, Debug)]
pub struct Field {
    pub n: usize,
    pub num: Vec<Poly<Iv>>,
    pub den: Vec<Option<Poly<Iv>>>,
    pub aux: Vec<Aux>,
}
impl Field {
    /// rational field in u (no auxiliary quantity)
    pub fn rational(n: usize, num: Vec<Poly<Iv>>, den: Vec<Option<Poly<Iv>>>) -> Self {
        Field { n, num, den, aux: vec![] }
    }
    /// (u, w(u)) on a box
    pub(crate) fn extended(&self, u: &[Iv]) -> Option<Vec<Iv>> {
        let mut x = u.to_vec();
        for a in &self.aux {
            x.push(prim::eval_iv(a.f, &a.arg(u))?);
        }
        Some(x)
    }
    /// enclosure of the field on a box (None if a denominator may vanish)
    pub fn value(&self, u: &[Iv]) -> Option<Vec<Iv>> {
        self.f(u)
    }
    /// enclosure of the Jacobian matrix ∂F_i/∂u_j on a box (the one of the variational equation)
    pub fn jacobian(&self, u: &[Iv]) -> Option<Vec<Vec<Iv>>> {
        variational::Derivatives::of(self).jacobian(self, u)
    }
    pub(crate) fn f(&self, u: &[Iv]) -> Option<Vec<Iv>> {
        let x = self.extended(u)?;
        (0..self.n)
            .map(|i| {
                let a = jet::eval(&self.num[i], &x);
                match &self.den[i] {
                    None => Some(a),
                    Some(d) => jet::div(&a, &jet::eval(d, &x)),
                }
            })
            .collect()
    }
}

/// Set of initial conditions.
#[derive(Clone, Debug)]
pub enum Set {
    BoxDomain(Vec<Iv>),
    /// c + B·r (Lohner): c a small box, B a float matrix, r a box of coordinates
    Doubleton {
        center: Vec<Iv>,
        b: Vec<Vec<f64>>,
        r: Vec<Iv>,
    },
}

#[derive(Clone, Debug)]
pub struct Enclosure {
    pub end_: Set,
    /// (box containing the solution over the step, exact duration of the step)
    pub tubes: Vec<(Vec<Iv>, Iv)>,
    pub dphi: Option<Vec<Vec<Iv>>>,
}

pub(crate) fn without_panic<T>(f: impl FnOnce() -> Option<T>) -> Option<T> {
    let h = std::panic::take_hook();
    std::panic::set_hook(Box::new(|_| {}));
    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
    std::panic::set_hook(h);
    r.unwrap_or(None)
}

/// Integrate over `duration` (interval, duree.lo > 0) with equal steps ≤ max_step (the last one absorbs the uncertainty).
pub(crate) fn integrate_box(c: &Field, x0: &[Iv], duration: &Iv, n_steps: usize, r: &Rules) -> Option<Enclosure> {
    let h = (duration.lo / n_steps as f64).next_down();
    let mut u = x0.to_vec();
    let mut tubes = vec![];
    for k in 0..n_steps {
        let hk = if k + 1 < n_steps {
            Iv { lo: h, hi: h }
        } else {
            duration.sub(&Iv { lo: h, hi: h }.mul(&Iv { lo: (n_steps - 1) as f64, hi: (n_steps - 1) as f64 }))
        };
        if hk.lo < 0.0 {
            return None;
        }
        let (end_, e) = picard::step(c, &u, &hk, r)?;
        tubes.push((e, hk));
        u = end_;
    }
    Some(Enclosure { end_: Set::BoxDomain(u), tubes, dphi: None })
}

/// Public API: enclosure of Φ_t(X0) for t ∈ duration (and of DΦ_t if `with_dphi`).
pub fn integrate_(c: &Field, x0: &Set, duration: &Iv, with_dphi: bool) -> Issue<Enclosure> {
    let r = Rules::standard();
    if !(duration.lo > 0.0) {
        return Issue::NotConcluded("non-positive duration".into());
    }
    let d0 = match x0 {
        Set::BoxDomain(x) if !with_dphi => {
            // plain boxes keep the former path (frozen verdicts of `polar` and of the replays)
            let mut n_steps = ((duration.hi / r.max_step).ceil() as usize).max(1);
            for _ in 0..=r.doublings {
                if let Some(e) = without_panic(|| integrate_box(c, x, duration, n_steps, &r)) {
                    return Issue::Proved(e);
                }
                n_steps *= 2;
            }
            return Issue::NotConcluded("Picard enclosure not found or enclosure too wide".into());
        }
        Set::BoxDomain(x) => lohner::Doubleton::box_(x),
        Set::Doubleton { center, b, r } => lohner::Doubleton { c: center.clone(), b: b.clone(), r: r.clone() },
    };
    let mut n_steps = ((duration.hi / r.max_step).ceil() as usize).max(1);
    for _ in 0..=r.doublings {
        if let Some((d, tubes, dphi)) = without_panic(|| lohner::integrate(c, &d0, duration, n_steps, with_dphi, &r)) {
            let end_ = Set::Doubleton { center: d.c, b: d.b, r: d.r };
            return Issue::Proved(Enclosure { end_, tubes, dphi });
        }
        n_steps *= 2;
    }
    Issue::NotConcluded("Lohner step impossible (Picard enclosure, QR or inverse)".into())
}

/// Enclosure of 2π (π to within 1e−50, see degenere::rational_pi).
pub fn two_pi() -> Iv {
    let (v, e) = crate::degenerate::rational_pi();
    let lo = rug::Rational::from(&v - &e) * 2u32;
    let hi = rug::Rational::from(&v + &e) * 2u32;
    Iv { lo: Iv::from_q(&lo).lo, hi: Iv::from_q(&hi).hi }
}

#[cfg(test)]
mod tests {
    use super::jet::{from_, pt};
    use super::*;

    fn rotation() -> Field {
        // u' = (u2, −u1)
        Field {
            n: 2,
            num: vec![from_(2, &[(vec![0, 1], pt(1.0))]), from_(2, &[(vec![1, 0], pt(-1.0))])],
            den: vec![None, None],
            aux: vec![],
        }
    }
    fn end_(e: Issue<Enclosure>) -> Vec<Iv> {
        match e {
            Issue::Proved(Enclosure { end_: Set::BoxDomain(u), .. }) => u,
            other => panic!("{:?}", other.err()),
        }
    }
    impl<T> Issue<T> {
        fn err(&self) -> String {
            match self {
                Issue::NotConcluded(s) => s.clone(),
                _ => "proved".into(),
            }
        }
    }

    /// test 1: linear system, enclosure ∋ exp(tA)u0 = (cos 1, −sin 1)
    #[test]
    fn linear() {
        let u = end_(integrate_(&rotation(), &Set::BoxDomain(vec![pt(1.0), pt(0.0)]), &pt(1.0), false));
        let (c, s) = (1f64.cos(), -(1f64.sin()));
        assert!(u[0].lo <= c + 1e-15 && c - 1e-15 <= u[0].hi, "{:?}", u[0]);
        assert!(u[1].lo <= s + 1e-15 && s - 1e-15 <= u[1].hi, "{:?}", u[1]);
        assert!(u[0].hi - u[0].lo < 1e-12);
    }

    /// test 5: mutation of a Taylor coefficient → test 1 must fail
    #[test]
    fn mutation() {
        jet::MUTATION.with(|m| m.set(1e-6));
        let u = end_(integrate_(&rotation(), &Set::BoxDomain(vec![pt(1.0), pt(0.0)]), &pt(1.0), false));
        jet::MUTATION.with(|m| m.set(0.0));
        let (c, s) = (1f64.cos(), -(1f64.sin()));
        let contains_point = u[0].lo <= c && c <= u[0].hi && u[1].lo <= s && s <= u[1].hi;
        assert!(!contains_point, "the mutation is not detected: {:?}", u);
    }

    /// test 4: Lorenz r = 28 from (1, 1, 1), t = 1/2; mpmath reference (30 digits)
    #[test]
    fn lorenz_short() {
        let c = Field {
            n: 3,
            num: vec![
                from_(3, &[(vec![0, 1, 0], pt(10.0)), (vec![1, 0, 0], pt(-10.0))]),
                from_(3, &[(vec![1, 0, 0], pt(28.0)), (vec![1, 0, 1], pt(-1.0)), (vec![0, 1, 0], pt(-1.0))]),
                from_(3, &[(vec![1, 1, 0], pt(1.0)), (vec![0, 0, 1], Iv::from_q(&rug::Rational::from((-8, 3))))]),
            ],
            den: vec![None, None, None],
            aux: vec![],
        };
        let u = end_(integrate_(&c, &Set::BoxDomain(vec![pt(1.0); 3]), &pt(0.5), false));
        let r = [1.198_272_968_049_544_8, -8.867_197_729_737_15, 32.454_740_211_503_754];
        for i in 0..3 {
            assert!(u[i].lo <= r[i] + 1e-14 && r[i] - 1e-14 <= u[i].hi, "{} {:?}", i, u[i]);
            // without Lohner the wrapping widens the enclosure (≈ 7e−4 here); lohner.rs must tighten it (test 3)
            assert!(u[i].hi - u[i].lo < 1e-2, "{} {:?}", i, u[i]);
        }
    }

    // test 3 (wrapping over 100 turns) is in tests_lohner.rs
}
