// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/surface/bspline_coincide.rs` and
// `solidcore/crates/solidcore-kernel/src/surface/bspline_coincide/exact_verify.rs` (pin
// 22ba5d37ce, new at #4547), which have no upstream.
// Changes: only what `Surface::base_coincidence_check` reaches through
// `certify_nurbs_full_coincidence` is moved: Stage 0 (`exact_structural_full_coincidence`), the
// box disproof, Stage 1 (the eight dihedral maps of the domains and the two identities, each
// through the corner, raw-point and exact checks) and the overhang proofs a whole coincidence
// reads, and Stage 2 (`propose_subpatch_maps`, in `coincide/propose.rs`). The graph-peel
// verdicts of a partial coincidence, the boundary segments and the tolerance proximity are not
// moved: scx asks only the boolean's question (the pin's `BooleanQuestion`, #31553, #32774), which
// stops at the first cell that is not identical, reads witnesses on nets of up to 16384 knots and
// spends at most `MAX_EXACT_WORK` ([`within_budget`]; past it, decision site
// `CoincideBudget`: not certified under `Proofs::Sample`, [`full`] otherwise; no cancellation). The net is read from a `NurbsSurface<3>` (homogeneous points `w P` and weights),
// never clipped, so the pin's `RawPoles::Cartesian`, `clip_domain` and `SurfaceNet` are not
// moved (Stage 2 reads `crate::bezier::patches` for the floating Boehm pieces): the box
// disproof before Stage 1 bounds the control net, and the average normal of
// `union_univalent_default_normal` reads the exact pieces rounded. The grid disproof
// (`fp_map_definitely_not_identical`, PF4645) reads the raw nets with interval witnesses
// ([`raw_map_grid_disproved`]) in place of the floating pieces, and the pin's floating disproof
// on the pieces' boxes is not moved; so are its probes (`fp_map_has_point_mismatch`,
// [`raw_map_probes_apart`]) and its per-cell disproof (`fp_cell_clearly_apart`, [`cell_apart`],
// its pieces' box test not moved). The pin's `ExactRat` is `scx_num::rational::Rational`; its
// `None` past the size bound is the `checked_*` operations' `None`, read as not certified.
// Written here: `Coincidence::qualifies` (the pin's `qualifies_as_full_coincidence`),
// `Coincidence::overlap`, `RawNet::of`, `RawNet::bounds`, [`full`] and the tests marked as ours.
//! Certified exact coincidence of two NURBS surfaces (the pin's `bspline_coincide`, P8).
//!
//! Two rational tensor-product surfaces `A(u, v)` and `B(s, t)` with positive weights are
//! proved one surface over the overlap of their domains only by an explicit axis-aligned
//! affine map `phi: (u, v) -> (s, t)` under which the homogeneous cross product
//!
//! `D_k = X_{A,k} W_B - X_{B,k} W_A == 0`  (`k in {x, y, z}`)
//!
//! vanishes on every Bernstein coefficient of each common Bézier span, in exact rational
//! arithmetic ([`Rational`]). Floating point only disproves a map, never proves one. The maps
//! tried are the pin's Stage 0 (the nets themselves equal under one of the eight dihedral
//! orientations, their knots mapped exactly), Stage 1 (the eight orientations carrying one
//! domain onto the other, then the two identities, with or without the axes swapped) and
//! Stage 2 (sub-patch maps proposed in floating point from probe points inverted onto the
//! other surface: one domain onto part of the other, as a wall and its taller twin).
//!
//! [`full`] answers `Surface::base_coincidence_check`'s question: whether the two surfaces are
//! wholly one where both are (`whole_surface == false`: every overlap cell identical and the
//! parts outside the overlap proved apart), or are one surface over both whole domains
//! (`whole_surface == true`). `None` is "not certified", never "not coincident".

use core::cmp::Ordering;

use crate::{NurbsSurface, ParamAxis};
use scx_num::interval::Ivl;
use scx_num::rational::Rational;

/// Maximum degree of a single patch supported by the exact Bernstein product (62 = 31 + 31
/// fits comfortably in `u128` binomials).
const MAX_PATCH_DEGREE: usize = 31;

/// Maximum number of common grid cells evaluated in one candidate check (guards against
/// crafted high-knot surfaces).
const MAX_GRID_CELLS: usize = 262_144;

/// An axis-aligned affine parameter map `phi: A -> B` (the pin's `AffineMap`).
///
/// - When `!swap_uv`: `(s, t) = (au * u + bu, av * v + bv)`.
/// - When `swap_uv`:  `(s, t) = (av * v + bv, au * u + bu)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AffineMap {
    /// Whether `A`'s `(u, v)` axes swap to `B`'s `(t, s)` axes.
    pub swap_uv: bool,
    /// Linear slope on `A`'s `u` coordinate (nonzero).
    pub au: f64,
    /// Affine offset on `A`'s `u` coordinate.
    pub bu: f64,
    /// Linear slope on `A`'s `v` coordinate (nonzero).
    pub av: f64,
    /// Affine offset on `A`'s `v` coordinate.
    pub bv: f64,
}

impl AffineMap {
    /// `phi(u, v)`, rounded: `B`'s parameters of `A`'s `(u, v)`.
    #[must_use]
    pub fn apply(&self, u: f64, v: f64) -> (f64, f64) {
        let su = self.au * u + self.bu;
        let sv = self.av * v + self.bv;
        if self.swap_uv { (sv, su) } else { (su, sv) }
    }

    /// `phi^-1(s, t)`, rounded: `A`'s parameters of `B`'s `(s, t)`.
    #[must_use]
    pub fn invert(&self, s: f64, t: f64) -> (f64, f64) {
        let (x, y) = if self.swap_uv { (t, s) } else { (s, t) };
        ((x - self.bu) / self.au, (y - self.bv) / self.av)
    }

    /// Whether the map keeps the parameters' orientation (the pin's
    /// `AffineMap::keeps_orientation`): its Jacobian's determinant, `au av` without the swap
    /// and `-au av` with it, is positive. Where `A = B o phi`, `A`'s normal `A_u x A_v` is that
    /// determinant times `B`'s `B_s x B_t`, so it runs `B`'s way exactly when this holds.
    ///
    /// The two slopes' signs are compared, not their product: both are finite and nonzero,
    /// but their product rounds to zero for slopes near `2^-600` (two domains `2^300` and
    /// `2^-300` wide; the pin's product reads such a map as turning, review 1218zzCJ).
    #[must_use]
    pub fn keeps_orientation(&self) -> bool {
        ((self.au > 0.0) == (self.av > 0.0)) != self.swap_uv
    }

    /// [`AffineMap::apply`] with each end's drift clamped into `dom_b` (the pin's
    /// `AffineMap::apply_clamped`).
    fn apply_clamped(&self, u: f64, v: f64, dom_b: [f64; 4]) -> (f64, f64) {
        let (s, t) = self.apply(u, v);
        (s.clamp(dom_b[0], dom_b[1]), t.clamp(dom_b[2], dom_b[3]))
    }

    /// `B`'s rectangle `[s0, s1, t0, t1]` carried back into `A`'s `(u, v)`, rounded (the pin's
    /// `AffineMap::pullback_rect`); `None` for a slope of zero or a rectangle with no width.
    fn pullback_rect(&self, dom_b: [f64; 4]) -> Option<[f64; 4]> {
        if !(self.au.is_finite()
            && self.bu.is_finite()
            && self.av.is_finite()
            && self.bv.is_finite()
            && self.au != 0.0
            && self.av != 0.0)
        {
            return None;
        }
        let (bu_range, bv_range) = if self.swap_uv {
            ((dom_b[2], dom_b[3]), (dom_b[0], dom_b[1]))
        } else {
            ((dom_b[0], dom_b[1]), (dom_b[2], dom_b[3]))
        };
        let inv_u = |x: f64| (x - self.bu) / self.au;
        let inv_v = |y: f64| (y - self.bv) / self.av;
        let (ua, ub) = (inv_u(bu_range.0), inv_u(bu_range.1));
        let (va, vb) = (inv_v(bv_range.0), inv_v(bv_range.1));
        let (u0, u1) = if ua <= ub { (ua, ub) } else { (ub, ua) };
        let (v0, v1) = if va <= vb { (va, vb) } else { (vb, va) };
        (u0.is_finite() && u1.is_finite() && v0.is_finite() && v1.is_finite() && u0 < u1 && v0 < v1)
            .then_some([u0, u1, v0, v1])
    }
}

/// A certified coincidence of two surfaces under one map (the parts of the pin's
/// `CertifiedCoincidence` its whole-coincidence answer reads).
#[derive(Clone, Copy, Debug, PartialEq)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "the pin's certificate flags, each read by `qualifies`"
)]
pub struct Coincidence {
    /// The proved parameter map `phi: A -> B`.
    pub map: AffineMap,
    /// The overlap `[u0, u1, v0, v1]` of `A`'s domain and `B`'s carried back by `map`, in `A`'s
    /// parameters (each end the exact one rounded).
    pub overlap: [f64; 4],
    /// Whether the overlap covers all of `A`'s domain.
    pub covers_all_a: bool,
    /// Whether the overlap covers all of `B`'s domain.
    pub covers_all_b: bool,
    /// Whether every cell of the overlap grid is proved identical.
    pub all_overlap_identical: bool,
    /// Whether the parts outside the overlap are proved not to meet: one domain wholly
    /// inside the overlap, one projection univalent over both, or every overhanging piece's
    /// box apart from every piece of the other.
    pub overhangs_disjoint: bool,
    /// The exact overlap in `A`'s parameters and its image under the map in `B`'s, each
    /// `[u0, u1, v0, v1]` with every end rounded inward, so each box lies in the exact
    /// overlap (unlike [`Coincidence::overlap`], rounded to nearest); `None` where an end has
    /// no finite double inside it.
    pub inside: Option<[[f64; 4]; 2]>,
}

impl Coincidence {
    /// Whether the box `r` (`[u0, u1, v0, v1]`) of `A`'s parameters lies in the proved
    /// overlap, where `A` is `B` carried by the map point for point.
    #[must_use]
    pub fn covers_in_a(&self, r: [f64; 4]) -> bool {
        self.inside.is_some_and(|[a, _]| holds(a, r))
    }

    /// Whether the box `r` (`[s0, s1, t0, t1]`) of `B`'s parameters lies in the map's image
    /// of the proved overlap, where `B` is `A` carried by the map point for point.
    #[must_use]
    pub fn covers_in_b(&self, r: [f64; 4]) -> bool {
        self.inside.is_some_and(|[_, b]| holds(b, r))
    }

    /// Whether the pair is wholly coincident (the pin's `qualifies_as_full_coincidence`):
    /// with `whole_surface`, both domains covered and every cell identical; without, every
    /// overlap cell identical (never a partial coincidence) and the overhangs apart.
    #[must_use]
    pub const fn qualifies(&self, whole_surface: bool) -> bool {
        if !self.all_overlap_identical {
            return false;
        }
        if whole_surface {
            self.covers_all_a && self.covers_all_b
        } else {
            self.overhangs_disjoint
        }
    }
}

/// Whether `a` and `b` are certified wholly coincident (the pin's
/// `certify_nurbs_full_coincidence`, as `Surface::base_coincidence_check` asks it), with the
/// certificate: `None` where it is not certified (not coincident, coincident only in part,
/// a map no stage proposes, a degree past 31, or an exact value past
/// [`scx_num::rational::MAX_BITS`]), never a wrong `Some`.
///
/// perf: the eight-plus-two candidate maps are disproved in floating point, by enclosures
/// at a few points ([`raw_map_probes_apart`]) and at the common grid's cell midpoints
/// ([`raw_map_grid_disproved`]), and by up to four exact point evaluations each where the
/// enclosures at those points meet; the exact Bézier pieces are built only for a map that
/// survives, and a span's cross product only where its corners agree. Where none certifies,
/// the floating pieces are blossomed and Stage 2's proposals (up to 24) go through the same
/// checks, as in the pin.
#[must_use]
pub fn full(a: &NurbsSurface<3>, b: &NurbsSurface<3>, whole_surface: bool) -> Option<Coincidence> {
    asked(a, b, whole_surface, &mut Work::unlimited())
}

/// [`full`] within the pin's budget of exact work ([`Work`]).
fn asked(
    a: &NurbsSurface<3>,
    b: &NurbsSurface<3>,
    whole_surface: bool,
    work: &mut Work,
) -> Option<Coincidence> {
    let ra = RawNet::of(a)?;
    let rb = RawNet::of(b)?;
    certify([a, b], &ra, &rb, whole_surface, work).filter(|c| c.qualifies(whole_surface))
}

/// The pin's most exact work in one check of the boolean's question (`MAX_EXACT_WORK`), over
/// all its candidate maps: one unit per Bézier piece decomposed exactly and per grid cell
/// restricted exactly. Past it the pin answers not certified and the boolean falls back to its
/// tolerance checks.
const MAX_EXACT_WORK: usize = 16_384;

/// The exact work one check may still do (the pin's `ExactWork`, without its cancellation:
/// the caller here has none to ask). Once a charge is refused the check is spent: every later
/// charge is refused too, so a check that spent its budget certifies nothing after it.
struct Work {
    left: usize,
    spent: bool,
}

impl Work {
    /// No limit ([`full`]).
    const fn unlimited() -> Self {
        Self::within(usize::MAX)
    }

    /// At most `units`.
    const fn within(units: usize) -> Self {
        Self {
            left: units,
            spent: false,
        }
    }

    /// Takes `units`; `None` once the budget is spent.
    fn charge(&mut self, units: usize) -> Option<()> {
        if self.spent {
            return None;
        }
        let Some(left) = self.left.checked_sub(units) else {
            self.spent = true;
            return None;
        };
        self.left = left;
        Some(())
    }
}

/// [`full`] within the pin's [`MAX_EXACT_WORK`], as the pin's boolean asks it
/// (`certify_nurbs_full_coincidence_cancellable`): `Some` with [`full`]'s own answer where the
/// budget did not bind (no charge was refused, so every step [`full`] takes was taken), `None`
/// where the proof needs more. The decision site `CoincideBudget` (code 59, row PF4645) asks
/// it before its arms: a pair within the budget is answered as [`full`] answers it, unmarked;
/// only a pair past it reaches [`sampled::spent`] under Sample, or [`full`] under Prove.
// The outer `None` is the budget spent, the inner the certificate's own answer.
pub fn within_budget(
    a: &NurbsSurface<3>,
    b: &NurbsSurface<3>,
    whole_surface: bool,
) -> Option<Option<Coincidence>> {
    let mut work = Work::within(MAX_EXACT_WORK);
    let answer = asked(a, b, whole_surface, &mut work);
    if answer.is_none() && work.spent {
        return None;
    }
    Some(answer)
}

/// The sampled arm of the decision site `CoincideBudget` (code 59, row PF4645).
pub mod sampled {
    use scx_num::cert::{Licence, Unproved};

    use super::Coincidence;

    /// A pair whose proof needs more than the pin's [`super::MAX_EXACT_WORK`]
    /// ([`super::within_budget`] is `None`) answers not certified, which the caller's general
    /// method then reads, as the pin's boolean falls back to its tolerance checks; [`super::full`]
    /// (the Prove arm) has no budget.
    pub fn spent(licence: &Licence<'_>) -> Unproved<Option<Coincidence>> {
        licence.unproved(None)
    }
}

/// A surface's own control net as the certificate reads it (the pin's `RawBSplineNet` of
/// homogeneous poles, never clipped).
#[derive(Clone, Debug)]
struct RawNet {
    u_degree: usize,
    v_degree: usize,
    u_count: usize,
    v_count: usize,
    u_knots: Vec<f64>,
    v_knots: Vec<f64>,
    /// Row-major `i * v_count + j` homogeneous poles `[w x, w y, w z, w]`, `w > 0`.
    poles: Vec<[f64; 4]>,
    /// `[U[p], U[n], V[q], V[m]]`.
    domain: [f64; 4],
}

impl RawNet {
    /// The net of `s` (the pin's `SurfaceNet::from_nurb` checks); `None` for a degree of zero
    /// or past [`MAX_PATCH_DEGREE`], or an empty domain.
    fn of(s: &NurbsSurface<3>) -> Option<Self> {
        let (p, q) = (s.degree(ParamAxis::U), s.degree(ParamAxis::V));
        if p == 0 || q == 0 || p > MAX_PATCH_DEGREE || q > MAX_PATCH_DEGREE {
            return None;
        }
        let pts = s.points();
        let (u_count, v_count) = (pts.nrows(), pts.ncols());
        let u_knots = s.knots(ParamAxis::U).to_vec();
        let v_knots = s.knots(ParamAxis::V).to_vec();
        if u_count <= p
            || v_count <= q
            || u_knots.len() != u_count.checked_add(p + 1)?
            || v_knots.len() != v_count.checked_add(q + 1)?
        {
            return None;
        }
        let poles: Vec<[f64; 4]> = match (s.weighted_points(), s.weights()) {
            (Some(wp), Some(w)) => wp
                .points()
                .iter()
                .zip(w.points())
                .map(|(&[x, y, z], &w)| [x, y, z, w])
                .collect(),
            _ => pts
                .points()
                .iter()
                .map(|&[x, y, z]| [x, y, z, 1.0])
                .collect(),
        };
        if poles.len() != u_count.checked_mul(v_count)?
            || !poles
                .iter()
                .all(|h| h.iter().all(|x| x.is_finite()) && h[3] > 0.0)
        {
            return None;
        }
        let domain = [
            *u_knots.get(p)?,
            *u_knots.get(u_count)?,
            *v_knots.get(q)?,
            *v_knots.get(v_count)?,
        ];
        if !(domain[0] < domain[1] && domain[2] < domain[3]) {
            return None;
        }
        Some(Self {
            u_degree: p,
            v_degree: q,
            u_count,
            v_count,
            u_knots,
            v_knots,
            poles,
            domain,
        })
    }

    /// Pole `idx` exactly.
    fn exact_at(&self, idx: usize) -> Option<[Rational; 4]> {
        pole_to_exact(self.poles.get(idx)?)
    }

    /// The box `[lo x, lo y, lo z, hi x, hi y, hi z]` of the Cartesian control points (each
    /// rounded once: the box is widened by the caller's pad) and their largest magnitude.
    /// How many Bézier pieces the net decomposes into: its nonempty knot spans in `u` times
    /// those in `v` (the pin charges one unit of exact work for each).
    fn pieces(&self) -> usize {
        let spans = |k: &[f64]| {
            k.windows(2)
                .filter(|w| matches!(w, [a, b] if a < b))
                .count()
        };
        spans(&self.u_knots).saturating_mul(spans(&self.v_knots))
    }

    fn bounds(&self) -> Option<([f64; 6], f64)> {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        let mut mag = 0.0_f64;
        for h in &self.poles {
            let inv_w = 1.0 / h[3];
            for ((l, u), &hc) in lo.iter_mut().zip(hi.iter_mut()).zip(h.iter().take(3)) {
                let x = hc * inv_w;
                if !x.is_finite() {
                    return None;
                }
                *l = l.min(x);
                *u = u.max(x);
                mag = mag.max(x.abs());
            }
        }
        lo[0]
            .is_finite()
            .then_some(([lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]], mag))
    }
}

/// Fallible preallocation for exact and enclosure builders. An invalid or unallocatable
/// capacity declines this proof instead of panicking.
fn try_vec<T>(capacity: usize) -> Option<Vec<T>> {
    let mut out = Vec::new();
    out.try_reserve_exact(capacity).ok()?;
    Some(out)
}

/// `x` exactly, `None` where it is not finite.
fn exact(x: f64) -> Option<Rational> {
    Rational::from_f64(x).ok()
}

/// Whether the box `r` lies in the box `within` (both `[u0, u1, v0, v1]`).
fn holds(within: [f64; 4], r: [f64; 4]) -> bool {
    within[0] <= r[0] && r[1] <= within[1] && within[2] <= r[2] && r[3] <= within[3]
}

/// The double nearest `r` on its side `up` (the least at or above `r`) or down (the most at
/// or below it); `None` where that double is not finite.
fn rounded(r: &Rational, up: bool) -> Option<f64> {
    // the right side of `r` for the side asked
    let fits = |f: f64| -> Option<bool> {
        let o = exact(f)?.checked_cmp(r)?;
        Some(o == Ordering::Equal || (o == Ordering::Greater) == up)
    };
    let toward = |f: f64| if up { f.next_down() } else { f.next_up() };
    let away = |f: f64| if up { f.next_up() } else { f.next_down() };
    // the approximation lies a few units from `r`: step out until on the right side, then
    // back while the next step still is
    let mut f = r.to_f64_approx();
    for _ in 0..8 {
        if fits(f)? {
            for _ in 0..8 {
                let g = toward(f);
                if !(g.is_finite() && fits(g)?) {
                    break;
                }
                f = g;
            }
            return Some(f);
        }
        f = away(f);
    }
    None
}

/// `[u0, u1, v0, v1]` with every end rounded inward ([`rounded`]).
fn inward(r: &[Rational; 4]) -> Option<[f64; 4]> {
    Some([
        rounded(&r[0], true)?,
        rounded(&r[1], false)?,
        rounded(&r[2], true)?,
        rounded(&r[3], false)?,
    ])
}

/// The overlap `o` of `A`'s parameters and its image under `map` in `B`'s, each rounded
/// inward ([`Coincidence::inside`]).
fn inside(map: &ExactAffineMap, o: &[Rational; 4]) -> Option<[[f64; 4]; 2]> {
    let (s0, t0) = map.apply_pair(&o[0], &o[2])?;
    let (s1, t1) = map.apply_pair(&o[1], &o[3])?;
    let sorted = |a: Rational, b: Rational| -> Option<[Rational; 2]> {
        Some(if a.checked_cmp(&b)? == Ordering::Greater {
            [b, a]
        } else {
            [a, b]
        })
    };
    let [sl, sh] = sorted(s0, s1)?;
    let [tl, th] = sorted(t0, t1)?;
    Some([inward(o)?, inward(&[sl, sh, tl, th])?])
}

/// Exact axis-aligned affine parameter map `phi: A -> B` over `Rational`.
#[derive(Clone, Debug, PartialEq, Eq)]
struct ExactAffineMap {
    pub swap_uv: bool,
    pub au: Rational,
    pub bu: Rational,
    pub av: Rational,
    pub bv: Rational,
}

impl ExactAffineMap {
    fn identity(swap_uv: bool) -> Self {
        Self {
            swap_uv,
            au: Rational::one(),
            bu: Rational::zero(),
            av: Rational::one(),
            bv: Rational::zero(),
        }
    }

    fn dihedral_domain(
        dom_a: &[Rational; 4],
        dom_b: &[Rational; 4],
        swap_uv: bool,
        flip_u: bool,
        flip_v: bool,
    ) -> Option<Self> {
        let du_a = dom_a[1].checked_sub(&dom_a[0])?;
        let dv_a = dom_a[3].checked_sub(&dom_a[2])?;
        if du_a.signum() <= 0 || dv_a.signum() <= 0 {
            return None;
        }
        let (target_u, target_v) = if swap_uv {
            ((&dom_b[2], &dom_b[3]), (&dom_b[0], &dom_b[1]))
        } else {
            ((&dom_b[0], &dom_b[1]), (&dom_b[2], &dom_b[3]))
        };
        let (tu0, tu1) = if flip_u {
            (target_u.1, target_u.0)
        } else {
            (target_u.0, target_u.1)
        };
        let (tv0, tv1) = if flip_v {
            (target_v.1, target_v.0)
        } else {
            (target_v.0, target_v.1)
        };
        let au = tu1.checked_sub(tu0)?.checked_div(&du_a)?;
        let bu = tu0.checked_sub(&au.checked_mul(&dom_a[0])?)?;
        let av = tv1.checked_sub(tv0)?.checked_div(&dv_a)?;
        let bv = tv0.checked_sub(&av.checked_mul(&dom_a[2])?)?;
        if au.is_zero() || av.is_zero() {
            return None;
        }
        Some(Self {
            swap_uv,
            au,
            bu,
            av,
            bv,
        })
    }

    fn to_f64_map(&self) -> Option<AffineMap> {
        let au = self.au.to_f64_approx();
        let bu = self.bu.to_f64_approx();
        let av = self.av.to_f64_approx();
        let bv = self.bv.to_f64_approx();
        if !(au.is_finite()
            && bu.is_finite()
            && av.is_finite()
            && bv.is_finite()
            && au != 0.0
            && av != 0.0)
        {
            return None;
        }
        Some(AffineMap {
            swap_uv: self.swap_uv,
            au,
            bu,
            av,
            bv,
        })
    }

    fn apply_u(&self, u: &Rational) -> Option<Rational> {
        self.au.checked_mul(u)?.checked_add(&self.bu)
    }

    fn apply_v(&self, v: &Rational) -> Option<Rational> {
        self.av.checked_mul(v)?.checked_add(&self.bv)
    }

    fn inv_u(&self, x: &Rational) -> Option<Rational> {
        x.checked_sub(&self.bu)?.checked_div(&self.au)
    }

    fn inv_v(&self, y: &Rational) -> Option<Rational> {
        y.checked_sub(&self.bv)?.checked_div(&self.av)
    }

    fn pullback_rect(&self, dom_b: &[Rational; 4]) -> Option<[Rational; 4]> {
        let (bu_range, bv_range) = if self.swap_uv {
            ((&dom_b[2], &dom_b[3]), (&dom_b[0], &dom_b[1]))
        } else {
            ((&dom_b[0], &dom_b[1]), (&dom_b[2], &dom_b[3]))
        };
        let ua = self.inv_u(bu_range.0)?;
        let ub = self.inv_u(bu_range.1)?;
        let va = self.inv_v(bv_range.0)?;
        let vb = self.inv_v(bv_range.1)?;
        let (u0, u1) = if ua.checked_cmp(&ub)? == Ordering::Greater {
            (ub, ua)
        } else {
            (ua, ub)
        };
        let (v0, v1) = if va.checked_cmp(&vb)? == Ordering::Greater {
            (vb, va)
        } else {
            (va, vb)
        };
        if u0.checked_cmp(&u1)? != Ordering::Less || v0.checked_cmp(&v1)? != Ordering::Less {
            return None;
        }
        Some([u0, u1, v0, v1])
    }

    fn apply_pair(&self, u: &Rational, v: &Rational) -> Option<(Rational, Rational)> {
        let su = self.apply_u(u)?;
        let sv = self.apply_v(v)?;
        Some(if self.swap_uv { (sv, su) } else { (su, sv) })
    }

    fn remap_piece_b(&self, b: &ExactBezCell) -> Option<ExactBezCell> {
        let rect = self.pullback_rect(&[b.u0.clone(), b.u1.clone(), b.v0.clone(), b.v1.clone()])?;
        let (du, dv) = if self.swap_uv {
            (b.dv, b.du)
        } else {
            (b.du, b.dv)
        };
        let flip_u = self.au.signum() < 0;
        let flip_v = self.av.signum() < 0;
        let mut c = try_vec(b.c.len())?;
        for i in 0..=du {
            let si = if flip_u { du - i } else { i };
            for j in 0..=dv {
                let sj = if flip_v { dv - j } else { j };
                let src = if self.swap_uv {
                    sj * (b.dv + 1) + si
                } else {
                    si * (b.dv + 1) + sj
                };
                c.push(b.c.get(src)?.clone());
            }
        }
        Some(ExactBezCell {
            u0: rect[0].clone(),
            u1: rect[1].clone(),
            v0: rect[2].clone(),
            v1: rect[3].clone(),
            du,
            dv,
            c,
        })
    }
}

/// Exact rational Bézier cell over `[u0, u1] x [v0, v1]` with homogeneous `Rational` poles.
#[derive(Clone, Debug)]
struct ExactBezCell {
    pub u0: Rational,
    pub u1: Rational,
    pub v0: Rational,
    pub v1: Rational,
    pub du: usize,
    pub dv: usize,
    pub c: Vec<[Rational; 4]>,
}

/// Exact rational B-spline surface decomposed into exact `ExactBezCell`s.
#[derive(Clone, Debug)]
struct ExactNet {
    pub u_degree: usize,
    pub v_degree: usize,
    pub u_knots: Vec<Rational>,
    pub v_knots: Vec<Rational>,
    pub domain: [Rational; 4],
    pub pieces: Vec<ExactBezCell>,
}

fn f64_slice_to_exact(vals: &[f64]) -> Option<Vec<Rational>> {
    let mut out = try_vec(vals.len())?;
    for &x in vals {
        out.push(exact(x)?);
    }
    Some(out)
}

fn pole_to_exact(h: &[f64; 4]) -> Option<[Rational; 4]> {
    let w = exact(h[3])?;
    if w.signum() <= 0 {
        return None;
    }
    Some([exact(h[0])?, exact(h[1])?, exact(h[2])?, w])
}

/// Stage 0 fast exact structural check directly on raw B-spline control nets (zero Boehm
/// decomposition): checks all 8 dihedral orientations for exact knot affine equivalence and exact
/// projective control-pole equality `X_A * w_B == X_B * w_A` (handling arbitrary positive weight
/// gauges including `2^+-600`).
fn exact_structural_full_coincidence(a: &RawNet, b: &RawNet) -> Option<Coincidence> {
    let ua_k = f64_slice_to_exact(&a.u_knots)?;
    let va_k = f64_slice_to_exact(&a.v_knots)?;
    let ub_k = f64_slice_to_exact(&b.u_knots)?;
    let vb_k = f64_slice_to_exact(&b.v_knots)?;
    let dom_a = [
        ua_k.get(a.u_degree)?.clone(),
        ua_k.get(a.u_count)?.clone(),
        va_k.get(a.v_degree)?.clone(),
        va_k.get(a.v_count)?.clone(),
    ];
    let dom_b = [
        ub_k.get(b.u_degree)?.clone(),
        ub_k.get(b.u_count)?.clone(),
        vb_k.get(b.v_degree)?.clone(),
        vb_k.get(b.v_count)?.clone(),
    ];
    for swap_uv in [false, true] {
        let (b_du, b_dv, b_nu, b_nv, b_uk, b_vk) = if swap_uv {
            (b.v_degree, b.u_degree, b.v_count, b.u_count, &vb_k, &ub_k)
        } else {
            (b.u_degree, b.v_degree, b.u_count, b.v_count, &ub_k, &vb_k)
        };
        if a.u_degree != b_du
            || a.v_degree != b_dv
            || a.u_count != b_nu
            || a.v_count != b_nv
            || ua_k.len() != b_uk.len()
            || va_k.len() != b_vk.len()
        {
            continue;
        }
        for flip_u in [false, true] {
            for flip_v in [false, true] {
                let Some(map) =
                    ExactAffineMap::dihedral_domain(&dom_a, &dom_b, swap_uv, flip_u, flip_v)
                else {
                    continue;
                };
                // Verify every knot of A maps EXACTLY to the corresponding knot of B.
                let mut knots_match = true;
                for (i, ka) in ua_k.iter().enumerate() {
                    let bi = if flip_u { b_uk.len() - 1 - i } else { i };
                    let Some(kb) = b_uk.get(bi) else {
                        knots_match = false;
                        break;
                    };
                    if map.apply_u(ka).as_ref() != Some(kb) {
                        knots_match = false;
                        break;
                    }
                }
                if !knots_match {
                    continue;
                }
                for (j, ka) in va_k.iter().enumerate() {
                    let bj = if flip_v { b_vk.len() - 1 - j } else { j };
                    let Some(kb) = b_vk.get(bj) else {
                        knots_match = false;
                        break;
                    };
                    if map.apply_v(ka).as_ref() != Some(kb) {
                        knots_match = false;
                        break;
                    }
                }
                if !knots_match {
                    continue;
                }
                // Verify exact projective pole equality `X_A * w_B == X_B * w_A` (constant gauge
                // scaling `w_B / w_A = const` across the net is required for rational B-splines so
                // the rational basis weights stay projectively equivalent!).
                let mut gauge: Option<Rational> = None;
                let mut poles_match = true;
                'poles: for i in 0..a.u_count {
                    let si = if flip_u { a.u_count - 1 - i } else { i };
                    for j in 0..a.v_count {
                        let sj = if flip_v { a.v_count - 1 - j } else { j };
                        let idx_a = i * a.v_count + j;
                        let idx_b = if swap_uv {
                            sj * b.v_count + si
                        } else {
                            si * b.v_count + sj
                        };
                        // Bit-identical shortcut when poles and weights are identical.
                        if a.poles.get(idx_a) == b.poles.get(idx_b)
                            && gauge.as_ref().is_none_or(|g| *g == Rational::one())
                        {
                            if gauge.is_none() {
                                gauge = Some(Rational::one());
                            }
                            continue;
                        }
                        let (Some(pa), Some(pb)) = (a.exact_at(idx_a), b.exact_at(idx_b)) else {
                            poles_match = false;
                            break 'poles;
                        };
                        let Some(ratio) = pb[3].checked_div(&pa[3]) else {
                            poles_match = false;
                            break 'poles;
                        };
                        match &gauge {
                            None => gauge = Some(ratio),
                            Some(g) if *g == ratio => {}
                            Some(_) => {
                                poles_match = false;
                                break 'poles;
                            }
                        }
                        for (a_coord, b_coord) in pa.iter().take(3).zip(pb.iter().take(3)) {
                            let (Some(lhs), Some(rhs)) =
                                (a_coord.checked_mul(&pb[3]), b_coord.checked_mul(&pa[3]))
                            else {
                                poles_match = false;
                                break 'poles;
                            };
                            if lhs != rhs {
                                poles_match = false;
                                break 'poles;
                            }
                        }
                    }
                }
                if !poles_match {
                    continue;
                }
                let f64_map = map.to_f64_map()?;
                let u_grid = exact_distinct_breaks(&ua_k, &dom_a[0], &dom_a[1])?;
                let v_grid = exact_distinct_breaks(&va_k, &dom_a[2], &dom_a[3])?;
                let mu = u_grid.len().checked_sub(1)?;
                let nv = v_grid.len().checked_sub(1)?;
                if mu == 0 || nv == 0 || mu.checked_mul(nv)? > MAX_GRID_CELLS {
                    return None;
                }
                return Some(Coincidence {
                    map: f64_map,
                    overlap: dom_a.each_ref().map(Rational::to_f64_approx),
                    covers_all_a: true,
                    covers_all_b: true,
                    all_overlap_identical: true,
                    overhangs_disjoint: true,
                    inside: inside(&map, &dom_a),
                });
            }
        }
    }
    None
}

fn exact_distinct_breaks(
    knots: &[Rational],
    lo: &Rational,
    hi: &Rational,
) -> Option<Vec<Rational>> {
    let mut out = vec![lo.clone(), hi.clone()];
    for k in knots {
        if k.checked_cmp(lo)? == Ordering::Greater && k.checked_cmp(hi)? == Ordering::Less {
            out.push(k.clone());
        }
    }
    sort_and_dedup_exact(&mut out)?;
    Some(out)
}

impl ExactNet {
    /// Builds an exact rational Bézier decomposition via exact `Rational` Boehm knot insertion
    /// from raw input `f64` knots and homogeneous poles.
    fn from_raw(raw: &RawNet) -> Option<Self> {
        let (p, q) = (raw.u_degree, raw.v_degree);
        if p == 0 || q == 0 || p > MAX_PATCH_DEGREE || q > MAX_PATCH_DEGREE {
            return None;
        }
        let u_knots = f64_slice_to_exact(&raw.u_knots)?;
        let v_knots = f64_slice_to_exact(&raw.v_knots)?;
        if raw.u_count <= p
            || raw.v_count <= q
            || u_knots.len() != raw.u_count.checked_add(p + 1)?
            || v_knots.len() != raw.v_count.checked_add(q + 1)?
            || raw.poles.len() != raw.u_count.checked_mul(raw.v_count)?
        {
            return None;
        }
        let domain = [
            u_knots.get(p)?.clone(),
            u_knots.get(raw.u_count)?.clone(),
            v_knots.get(q)?.clone(),
            v_knots.get(raw.v_count)?.clone(),
        ];
        if domain[0].checked_cmp(&domain[1])? != Ordering::Less
            || domain[2].checked_cmp(&domain[3])? != Ordering::Less
        {
            return None;
        }
        let mut rows_h: Vec<Vec<[Rational; 4]>> = try_vec(raw.u_count)?;
        for i in 0..raw.u_count {
            let mut row = try_vec(raw.v_count)?;
            for j in 0..raw.v_count {
                row.push(raw.exact_at(i * raw.v_count + j)?);
            }
            rows_h.push(row);
        }
        let mut v_decomposed = try_vec(rows_h.len())?;
        for row in rows_h {
            v_decomposed.push(decompose_curve_exact(&v_knots, q, row)?);
        }
        let v_spans = v_decomposed.first().map_or(0, Vec::len);
        if v_spans == 0 {
            return None;
        }
        let mut pieces = Vec::new();
        for s in 0..v_spans {
            let v_span = v_decomposed.first()?.get(s)?;
            let mut columns = try_vec(q.checked_add(1)?)?;
            for j in 0..=q {
                let mut col = try_vec(v_decomposed.len())?;
                for row in &v_decomposed {
                    col.push(row.get(s)?.points.get(j)?.clone());
                }
                columns.push(decompose_curve_exact(&u_knots, p, col)?);
            }
            let u_spans = columns.first().map_or(0, Vec::len);
            for r in 0..u_spans {
                let u_span = columns.first()?.get(r)?;
                let mut c = try_vec(p.checked_add(1)?.checked_mul(q.checked_add(1)?)?)?;
                for i in 0..=p {
                    for col in &columns {
                        c.push(col.get(r)?.points.get(i)?.clone());
                    }
                }
                pieces.push(ExactBezCell {
                    u0: u_span.t0.clone(),
                    u1: u_span.t1.clone(),
                    v0: v_span.t0.clone(),
                    v1: v_span.t1.clone(),
                    du: p,
                    dv: q,
                    c,
                });
            }
        }
        Some(Self {
            u_degree: p,
            v_degree: q,
            u_knots,
            v_knots,
            domain,
            pieces,
        })
    }
}

struct ExactCurveSpan {
    t0: Rational,
    t1: Rational,
    points: Vec<[Rational; 4]>,
}

fn span_of_exact(knots: &[Rational], p: usize, n: usize, t: &Rational) -> Option<usize> {
    if t.checked_cmp(knots.get(n + 1)?)? != Ordering::Less {
        let mut k = n;
        while k > p && knots.get(k)?.checked_cmp(knots.get(k + 1)?)? != Ordering::Less {
            k -= 1;
        }
        return Some(k);
    }
    let mut k = p;
    while k < n && knots.get(k + 1)?.checked_cmp(t)? != Ordering::Greater {
        k += 1;
    }
    Some(k)
}

/// Inserts `t` once into the degree-`p` curve of `knots` and `points` (Boehm), in place: the
/// `p` points the insertion changes are worked out and put in for the `p - 1` they replace, the
/// others only shift, and `t` goes in after its span.
fn insert_knot_exact(
    knots: &mut Vec<Rational>,
    p: usize,
    points: &mut Vec<[Rational; 4]>,
    t: &Rational,
) -> Option<()> {
    let n = points.len().checked_sub(1)?;
    let k = span_of_exact(knots, p, n, t)?;
    let head_end = k.checked_sub(p)?;
    let one = Rational::one();
    let mut changed = try_vec(p)?;
    for i in (head_end + 1)..=k {
        let ki = knots.get(i)?;
        let kip = knots.get(i + p)?;
        let denom = kip.checked_sub(ki)?;
        if denom.signum() <= 0 {
            return None;
        }
        let alpha = t.checked_sub(ki)?.checked_div(&denom)?;
        let one_minus = one.checked_sub(&alpha)?;
        let a = points.get(i - 1)?;
        let b = points.get(i)?;
        let h = [
            one_minus
                .checked_mul(&a[0])?
                .checked_add(&alpha.checked_mul(&b[0])?)?,
            one_minus
                .checked_mul(&a[1])?
                .checked_add(&alpha.checked_mul(&b[1])?)?,
            one_minus
                .checked_mul(&a[2])?
                .checked_add(&alpha.checked_mul(&b[2])?)?,
            one_minus
                .checked_mul(&a[3])?
                .checked_add(&alpha.checked_mul(&b[3])?)?,
        ];
        changed.push(h);
    }
    // Points `head_end + 1 .. k` give way to the `p` changed ones; `k ..` shift on by one.
    if p == 0 || k > n || k.checked_add(1)? > knots.len() {
        return None;
    }
    // Room for one more of each before either is touched: a capacity that cannot be had declines
    // the proof (as `try_vec` does) and leaves both as they were.
    points.try_reserve(1).ok()?;
    knots.try_reserve(1).ok()?;
    points.splice((head_end + 1)..k, changed);
    knots.splice((k + 1)..=k, [t.clone()]);
    Some(())
}

fn decompose_curve_exact(
    knots_in: &[Rational],
    p: usize,
    points_in: Vec<[Rational; 4]>,
) -> Option<Vec<ExactCurveSpan>> {
    let mut knots = knots_in.to_vec();
    let mut points = points_in;
    let n0 = points.len().checked_sub(1)?;
    let start = knots.get(p)?.clone();
    let end = knots.get(n0 + 1)?.clone();
    if start.checked_cmp(&end)? != Ordering::Less {
        return None;
    }
    let mut values = Vec::new();
    for k in &knots {
        if k.checked_cmp(&start)? != Ordering::Less && k.checked_cmp(&end)? != Ordering::Greater {
            values.push(k.clone());
        }
    }
    sort_and_dedup_exact(&mut values)?;
    for t in values {
        let mut mult = knots.iter().filter(|&k| k == &t).count();
        while mult < p {
            insert_knot_exact(&mut knots, p, &mut points, &t)?;
            mult += 1;
        }
    }
    let mut spans = Vec::new();
    for (k, pair) in knots.windows(2).enumerate().take(points.len()).skip(p) {
        if let [t0, t1] = pair
            && t0.checked_cmp(t1)? == Ordering::Less
            && t0.checked_cmp(&start)? != Ordering::Less
            && t1.checked_cmp(&end)? != Ordering::Greater
        {
            let seg = points.get((k - p)..=k)?.to_vec();
            spans.push(ExactCurveSpan {
                t0: t0.clone(),
                t1: t1.clone(),
                points: seg,
            });
        }
    }
    Some(spans)
}

/// Exact de Casteljau restriction of `cell` to `[cu0, cu1] x [cv0, cv1]` with ZERO snapping.
fn exact_restrict_cell(
    cell: &ExactBezCell,
    cu0: &Rational,
    cu1: &Rational,
    cv0: &Rational,
    cv1: &Rational,
) -> Option<ExactBezCell> {
    let du_span = cell.u1.checked_sub(&cell.u0)?;
    let dv_span = cell.v1.checked_sub(&cell.v0)?;
    if du_span.signum() <= 0 || dv_span.signum() <= 0 {
        return None;
    }
    let s0 = cu0.checked_sub(&cell.u0)?.checked_div(&du_span)?;
    let s1 = cu1.checked_sub(&cell.u0)?.checked_div(&du_span)?;
    let t0 = cv0.checked_sub(&cell.v0)?.checked_div(&dv_span)?;
    let t1 = cv1.checked_sub(&cell.v0)?.checked_div(&dv_span)?;
    let zero = Rational::zero();
    let one = Rational::one();
    if s0.checked_cmp(&zero)? == Ordering::Less
        || s1.checked_cmp(&one)? == Ordering::Greater
        || s0.checked_cmp(&s1)? != Ordering::Less
        || t0.checked_cmp(&zero)? == Ordering::Less
        || t1.checked_cmp(&one)? == Ordering::Greater
        || t0.checked_cmp(&t1)? != Ordering::Less
    {
        return None;
    }
    let mut out = cell.clone();
    if s0 != zero || s1 != one {
        out = exact_restrict_dir(&out, 0, &s0, &s1)?;
    }
    if t0 != zero || t1 != one {
        out = exact_restrict_dir(&out, 1, &t0, &t1)?;
    }
    out.u0 = cu0.clone();
    out.u1 = cu1.clone();
    out.v0 = cv0.clone();
    out.v1 = cv1.clone();
    Some(out)
}

fn exact_restrict_dir(
    cell: &ExactBezCell,
    dir: usize,
    lo: &Rational,
    hi: &Rational,
) -> Option<ExactBezCell> {
    let zero = Rational::zero();
    let one = Rational::one();
    if *lo == zero && *hi == one {
        return Some(cell.clone());
    }
    let left = if *hi == one {
        cell.clone()
    } else {
        exact_split_dir(cell, dir, hi)?.0
    };
    if *lo == zero {
        return Some(left);
    }
    let x = lo.checked_div(hi)?;
    Some(exact_split_dir(&left, dir, &x)?.1)
}

fn exact_split_dir(
    cell: &ExactBezCell,
    dir: usize,
    x: &Rational,
) -> Option<(ExactBezCell, ExactBezCell)> {
    let (du, dv) = (cell.du, cell.dv);
    let (n, m) = if dir == 0 { (du, dv) } else { (dv, du) };
    let idx = |i: usize, j: usize| {
        if dir == 0 {
            i * (dv + 1) + j
        } else {
            j * (dv + 1) + i
        }
    };
    let z4 = [
        Rational::zero(),
        Rational::zero(),
        Rational::zero(),
        Rational::zero(),
    ];
    let mut left = vec![z4.clone(); cell.c.len()];
    let mut right = vec![z4.clone(); cell.c.len()];
    let mut work = vec![z4; n + 1];
    let ox = Rational::one().checked_sub(x)?;
    for j in 0..=m {
        for i in 0..=n {
            work.get_mut(i)?.clone_from(cell.c.get(idx(i, j))?);
        }
        for r in 0..=n {
            left.get_mut(idx(r, j))?.clone_from(work.first()?);
            right.get_mut(idx(n - r, j))?.clone_from(work.get(n - r)?);
            for i in 0..(n - r) {
                let a = work.get(i)?.clone();
                let b = work.get(i + 1)?.clone();
                let slot = work.get_mut(i)?;
                for ((s, av), bv) in slot.iter_mut().zip(&a).zip(&b) {
                    *s = ox.checked_mul(av)?.checked_add(&x.checked_mul(bv)?)?;
                }
            }
        }
    }
    Some((
        ExactBezCell {
            u0: cell.u0.clone(),
            u1: cell.u1.clone(),
            v0: cell.v0.clone(),
            v1: cell.v1.clone(),
            du,
            dv,
            c: left,
        },
        ExactBezCell {
            u0: cell.u0.clone(),
            u1: cell.u1.clone(),
            v0: cell.v0.clone(),
            v1: cell.v1.clone(),
            du,
            dv,
            c: right,
        },
    ))
}

/// Exact projective cross-product `D_k = X_{A,k} W_B - X_{B,k} W_A` in tensor Bernstein form.
struct ExactCrossDiff {
    comp: [Vec<Rational>; 3],
}

impl ExactCrossDiff {
    fn all_zero(&self) -> bool {
        self.comp
            .iter()
            .all(|vec| vec.iter().all(Rational::is_zero))
    }
}

fn exact_pascal_ratios(p1: usize, p2: usize) -> Option<Vec<Rational>> {
    let total = p1.checked_add(p2)?;
    if total > 2 * MAX_PATCH_DEGREE {
        return None;
    }
    let rows = pascal_u128(total)?;
    let r1 = rows.get(p1)?;
    let r2 = rows.get(p2)?;
    let rt = rows.get(total)?;
    let mut out = try_vec(p1.checked_add(1)?.checked_mul(p2.checked_add(1)?)?)?;
    for i in 0..=p1 {
        let c1 = *r1.get(i)?;
        for m in 0..=p2 {
            let c2 = *r2.get(m)?;
            let ct = *rt.get(i + m)?;
            let num = Rational::from_u128(c1.checked_mul(c2)?);
            let den = Rational::from_u128(ct);
            out.push(num.checked_div(&den)?);
        }
    }
    Some(out)
}

fn exact_cross_product_diff(a: &ExactBezCell, b: &ExactBezCell) -> Option<ExactCrossDiff> {
    if a.du > MAX_PATCH_DEGREE
        || a.dv > MAX_PATCH_DEGREE
        || b.du > MAX_PATCH_DEGREE
        || b.dv > MAX_PATCH_DEGREE
    {
        return None;
    }
    let wa0 = &a.c.first()?[3];
    let wb0 = &b.c.first()?[3];
    let const_w_a = a.c.iter().all(|h| h[3] == *wa0);
    let const_w_b = b.c.iter().all(|h| h[3] == *wb0);

    // Exact constant-weight equal-degree shortcut: mathematically identical to the full tensor
    // product divided by the constant basis sum `1`, with degree `(a.du, a.dv)`.
    if const_w_a && const_w_b && a.du == b.du && a.dv == b.dv {
        let len = a.c.len();
        let mut comp = [try_vec(len)?, try_vec(len)?, try_vec(len)?];
        for (ha, hb) in a.c.iter().zip(&b.c) {
            for ((slot, av), bv) in comp
                .iter_mut()
                .zip(ha.iter().take(3))
                .zip(hb.iter().take(3))
            {
                let d = av.checked_mul(wb0)?.checked_sub(&bv.checked_mul(wa0)?)?;
                slot.push(d);
            }
        }
        return Some(ExactCrossDiff { comp });
    }

    let du = a.du + b.du;
    let dv = a.dv + b.dv;
    let out_len = (du + 1).checked_mul(dv + 1)?;
    let ru = exact_pascal_ratios(a.du, b.du)?;
    let rv = exact_pascal_ratios(a.dv, b.dv)?;
    let mut comp = [
        vec![Rational::zero(); out_len],
        vec![Rational::zero(); out_len],
        vec![Rational::zero(); out_len],
    ];
    for i in 0..=a.du {
        for m in 0..=b.du {
            let fac_u = ru.get(i * (b.du + 1) + m)?;
            let out_i = i + m;
            for j in 0..=a.dv {
                let ha = a.c.get(i * (a.dv + 1) + j)?;
                for n in 0..=b.dv {
                    let hb = b.c.get(m * (b.dv + 1) + n)?;
                    let fac = fac_u.checked_mul(rv.get(j * (b.dv + 1) + n)?)?;
                    let out_idx = out_i * (dv + 1) + (j + n);
                    for ((c_vec, av), bv) in comp
                        .iter_mut()
                        .zip(ha.iter().take(3))
                        .zip(hb.iter().take(3))
                    {
                        let term = av
                            .checked_mul(&hb[3])?
                            .checked_sub(&bv.checked_mul(&ha[3])?)?;
                        if !term.is_zero() {
                            let prod = fac.checked_mul(&term)?;
                            let slot = c_vec.get_mut(out_idx)?;
                            *slot = slot.checked_add(&prod)?;
                        }
                    }
                }
            }
        }
    }
    Some(ExactCrossDiff { comp })
}

/// Puts `vals` in ascending order and keeps one of each value, `None` if a comparison passes the
/// size bound. Equal values are equal structurally, so it does not matter which of them stays.
///
/// perf: a grid's list has both ends of every cell, so it is long and nearly all duplicates. The
/// distinct ones so far are kept in order at its front, and each value is looked up among them,
/// the greatest first: a list that is in order takes one comparison a value. Nothing is copied,
/// and `sort_by` is not used as it may panic where a comparison has no answer.
fn sort_and_dedup_exact(vals: &mut Vec<Rational>) -> Option<()> {
    let mut distinct = 0_usize;
    'vals: for i in 0..vals.len() {
        let v = vals.get(i)?;
        let (mut lo, mut hi) = (0, distinct);
        let mut at = hi.saturating_sub(1);
        while lo < hi {
            match vals.get(at)?.checked_cmp(v)? {
                Ordering::Less => lo = at + 1,
                Ordering::Greater => hi = at,
                Ordering::Equal => continue 'vals,
            }
            at = lo.midpoint(hi);
        }
        // behind the distinct ones lies a duplicate, or `v` itself
        vals.swap(distinct, i);
        vals.get_mut(lo..=distinct)?.rotate_right(1);
        distinct += 1;
    }
    vals.truncate(distinct);
    Some(())
}

fn build_exact_common_grid(
    lo: &Rational,
    hi: &Rational,
    pieces_a: &[ExactBezCell],
    pieces_b: &[ExactBezCell],
    is_u: bool,
) -> Option<Vec<Rational>> {
    let mut out = vec![lo.clone(), hi.clone()];
    for p in pieces_a.iter().chain(pieces_b.iter()) {
        let (p0, p1) = if is_u { (&p.u0, &p.u1) } else { (&p.v0, &p.v1) };
        if p0.checked_cmp(lo)? == Ordering::Greater && p0.checked_cmp(hi)? == Ordering::Less {
            out.push(p0.clone());
        }
        if p1.checked_cmp(lo)? == Ordering::Greater && p1.checked_cmp(hi)? == Ordering::Less {
            out.push(p1.clone());
        }
    }
    sort_and_dedup_exact(&mut out)?;
    Some(out)
}

/// The pin's bound on the knots of a net the point witnesses read when the boolean asks its
/// yes/no question (`MAX_RAW_WITNESS_KNOTS_BOOLEAN`; `MAX_RAW_WITNESS_KNOTS`, 256, for its
/// other callers, which scx does not have): a loft through many sections has over a thousand
/// knots, and without the witness its exact decomposition costs minutes.
const MAX_RAW_WITNESS_KNOTS: usize = 16_384;
const MAX_RAW_WITNESS_DEGREE: usize = 8;

/// Positive-weight raw tensor de Boor evaluation using one-ULP outward IEEE
/// operations. Not finding a single strict span (including at a knot or near
/// overflow) means the probe is unavailable, not equal.
fn raw_interval_curve(
    knots: &[f64],
    degree: usize,
    count: usize,
    t: Ivl,
    mut pole: impl FnMut(usize) -> Option<[Ivl; 4]>,
) -> Option<[Ivl; 4]> {
    if !t.is_finite() || degree > MAX_RAW_WITNESS_DEGREE {
        return None;
    }
    let span = (degree..count).find(|&i| {
        knots.get(i).is_some_and(|&k| k < t.lo) && knots.get(i + 1).is_some_and(|&k| t.hi < k)
    })?;
    let first = span.checked_sub(degree)?;
    let mut d = [[Ivl::from(0.0); 4]; MAX_RAW_WITNESS_DEGREE + 1];
    for (j, slot) in d.iter_mut().take(degree + 1).enumerate() {
        *slot = pole(first + j)?;
    }
    for r in 1..=degree {
        for j in (r..=degree).rev() {
            let i = first + j;
            let left = Ivl::from(*knots.get(i)?);
            let right = Ivl::from(*knots.get(i + degree + 1 - r)?);
            let den = right.sub_ulp(left);
            if !den.is_positive() {
                return None;
            }
            let alpha = t.sub_ulp(left).div_ulp(den);
            if !alpha.is_finite() {
                return None;
            }
            // On this strict span and a nondecreasing knot vector the exact
            // de Boor fraction lies in [0,1], independently of rounding.
            let alpha = Ivl::new(alpha.lo.max(0.0), alpha.hi.min(1.0));
            let beta = Ivl::from(1.0).sub_ulp(alpha);
            let before = *d.get(j - 1)?;
            let slot = d.get_mut(j)?;
            for (value, prev) in slot.iter_mut().zip(before) {
                *value = value.mul_ulp(alpha).add_ulp(prev.mul_ulp(beta));
            }
        }
    }
    let result = *d.get(degree)?;
    result.iter().all(|x| x.is_finite()).then_some(result)
}

fn eval_raw_interval_point(net: &RawNet, u: Ivl, v: Ivl) -> Option<[Ivl; 3]> {
    let h = raw_interval_curve(&net.u_knots, net.u_degree, net.u_count, u, |i| {
        let row = i.checked_mul(net.v_count)?;
        raw_interval_curve(&net.v_knots, net.v_degree, net.v_count, v, |j| {
            let idx = row.checked_add(j)?;
            let h = *net.poles.get(idx)?;
            (h.iter().all(|x| x.is_finite()) && h[3] > 0.0).then_some(h.map(Ivl::from))
        })
    })?;
    if !h[3].is_positive() {
        return None;
    }
    let xyz = [h[0], h[1], h[2]].map(|x| x.div_ulp(h[3]));
    xyz.iter().all(|x| x.is_finite()).then_some(xyz)
}

/// At an exactly clamped natural corner the one-sided tensor basis tends to the
/// corresponding corner control point. Enclose those four limits once for all eight
/// full-domain dihedral maps. The span immediately inside each end must be nonempty.
fn clamped_corner_intervals(net: &RawNet, domain: [f64; 4]) -> Option<[[Ivl; 3]; 4]> {
    let clamped = |k: &[f64], degree: usize, count: usize| -> Option<(f64, f64)> {
        let (&lo, &hi) = k.get(degree).zip(k.get(count))?;
        (lo.is_finite()
            && hi.is_finite()
            && lo < hi
            && k.get(..=degree)?.iter().all(|&value| value == lo)
            && k.get(count..)?.iter().all(|&value| value == hi)
            && lo < *k.get(degree.checked_add(1)?)?
            && *k.get(count.checked_sub(1)?)? < hi)
            .then_some((lo, hi))
    };
    let (u0, u1) = clamped(&net.u_knots, net.u_degree, net.u_count)?;
    let (v0, v1) = clamped(&net.v_knots, net.v_degree, net.v_count)?;
    if [u0, u1, v0, v1] != domain {
        return None;
    }
    let poles = &net.poles;
    let last_u = net.u_count.checked_sub(1)?.checked_mul(net.v_count)?;
    let last_v = net.v_count.checked_sub(1)?;
    let mut corners = [[Ivl::from(0.0); 3]; 4];
    for (slot, i) in corners
        .iter_mut()
        .zip([0, last_v, last_u, last_u.checked_add(last_v)?])
    {
        let [x, y, z, w] = *poles.get(i)?;
        if !w.is_finite() || w <= 0.0 || ![x, y, z].iter().all(|v| v.is_finite()) {
            return None;
        }
        *slot = [x, y, z].map(|v| {
            let v = Ivl::from(v);
            if w == 1.0 { v } else { v.div_ulp(Ivl::from(w)) }
        });
        if !slot.iter().all(|value| value.is_finite()) {
            return None;
        }
    }
    Some(corners)
}

/// If two one-sided corner limits differ under the map, the surfaces cannot
/// agree on the adjacent open cells. Agreement or overlapping enclosures
/// proves nothing; a mismatch also does not rule out partial coincidence.
fn dihedral_corner_mismatch(
    a: &[[Ivl; 3]; 4],
    b: &[[Ivl; 3]; 4],
    swap: bool,
    flip_u: bool,
    flip_v: bool,
) -> bool {
    a.iter().enumerate().any(|(i, source)| {
        let u = (i >= 2) ^ flip_u;
        let v = (i & 1 != 0) ^ flip_v;
        let (u, v) = if swap { (v, u) } else { (u, v) };
        b.get(2 * usize::from(u) + usize::from(v))
            .is_some_and(|target| {
                source
                    .iter()
                    .zip(target)
                    .any(|(x, y)| x.hi < y.lo || y.hi < x.lo)
            })
    })
}

/// A few exact dyadic fractions specify corresponding arguments on both ends
/// of a direct whole-domain dihedral map, without evaluating a rounded affine
/// inverse. Every elementary operation encloses its real result by one ULP;
/// we reject only if one Cartesian coordinate interval is strictly disjoint.
/// Unknowns, agreement, and non-dihedral maps keep the existing verifier.
fn raw_dihedral_fp_mismatch(
    a: &RawNet,
    b: &RawNet,
    swap: bool,
    flip_u: bool,
    flip_v: bool,
) -> bool {
    if [a, b].into_iter().any(|r| {
        r.u_degree.max(r.v_degree) > MAX_RAW_WITNESS_DEGREE
            || r.u_knots.len().saturating_add(r.v_knots.len()) > MAX_RAW_WITNESS_KNOTS
    }) {
        return false;
    }
    let lerp = |k: &[f64], degree: usize, count: usize, f| {
        let Some((&lo, &hi)) = k.get(degree).zip(k.get(count)) else {
            return Ivl::whole();
        };
        Ivl::from(lo).add_ulp(Ivl::from(hi).sub_ulp(Ivl::from(lo)).mul_ulp(Ivl::from(f)))
    };
    let at = |r: &RawNet, u, v| {
        eval_raw_interval_point(
            r,
            lerp(&r.u_knots, r.u_degree, r.u_count, u),
            lerp(&r.v_knots, r.v_degree, r.v_count, v),
        )
    };
    for (u, v) in [(0.5, 0.5), (0.25, 0.75), (0.75, 0.25), (0.125, 0.375)] {
        let ub = if flip_u { 1.0 - u } else { u };
        let vb = if flip_v { 1.0 - v } else { v };
        let target = if swap { at(b, vb, ub) } else { at(b, ub, vb) };
        if let (Some(x), Some(y)) = (at(a, u, v), target)
            && x.iter().zip(y).any(|(x, y)| x.hi < y.lo || y.hi < x.lo)
        {
            return true;
        }
    }
    false
}

/// Exact nonvanishing Cox basis values at a point strictly within its knot span.
/// The first value is for control index `span - degree`. All divided knot
/// differences include the strict positive containing span.
fn raw_basis_at(
    knots: &[Rational],
    degree: usize,
    count: usize,
    t: &Rational,
) -> Option<(usize, Vec<Rational>)> {
    let mut span = None;
    for k in degree..count {
        if t.checked_cmp(knots.get(k)?)? == Ordering::Greater
            && t.checked_cmp(knots.get(k + 1)?)? == Ordering::Less
        {
            span = Some(k);
            break;
        }
    }
    let span = span?;
    let mut basis = vec![Rational::zero(); degree.checked_add(1)?];
    *basis.first_mut()? = Rational::one();
    for d in 1..=degree {
        let mut saved = Rational::zero();
        for r in 0..d {
            let left = t.checked_sub(knots.get((span + r + 1).checked_sub(d)?)?)?;
            let right = knots.get(span + r + 1)?.checked_sub(t)?;
            let slot = basis.get_mut(r)?;
            let share = slot.checked_div(&left.checked_add(&right)?)?;
            *slot = saved.checked_add(&right.checked_mul(&share)?)?;
            saved = left.checked_mul(&share)?;
        }
        *basis.get_mut(d)? = saved;
    }
    Some((span.checked_sub(degree)?, basis))
}

fn eval_raw_homogeneous(
    net: &RawNet,
    ku: &[Rational],
    kv: &[Rational],
    u: &Rational,
    v: &Rational,
) -> Option<[Rational; 4]> {
    let (iu, nu) = raw_basis_at(ku, net.u_degree, net.u_count, u)?;
    let (iv, nv) = raw_basis_at(kv, net.v_degree, net.v_count, v)?;
    let mut out = core::array::from_fn(|_| Rational::zero());
    for (i, bu) in nu.iter().enumerate() {
        let row = iu.checked_add(i)?.checked_mul(net.v_count)?;
        for (j, bv) in nv.iter().enumerate() {
            let h = net.exact_at(row.checked_add(iv)?.checked_add(j)?)?;
            let weight = bu.checked_mul(bv)?;
            for (sum, coord) in out.iter_mut().zip(&h) {
                *sum = sum.checked_add(&coord.checked_mul(&weight)?)?;
            }
        }
    }
    Some(out)
}

/// A constructive disagreement at one point inside this candidate's exact
/// overlap disproves *full* identity for this map. Never use it to discard a
/// partial SSI certificate, or to establish coincidence on equality.
fn raw_map_has_point_mismatch(
    a: &RawNet,
    b: &RawNet,
    map: &ExactAffineMap,
    da: &[Rational; 4],
    db: &[Rational; 4],
) -> Option<bool> {
    if [a, b].into_iter().any(|r| {
        r.u_degree.max(r.v_degree) > MAX_RAW_WITNESS_DEGREE
            || r.u_knots.len().saturating_add(r.v_knots.len()) > MAX_RAW_WITNESS_KNOTS
    }) {
        return None;
    }
    let pa = map.pullback_rect(db)?;
    let overlap_axis = |a0: usize, a1: usize| -> Option<(&Rational, &Rational)> {
        let (da0, da1, pa0, pa1) = (da.get(a0)?, da.get(a1)?, pa.get(a0)?, pa.get(a1)?);
        let lo = if da0.checked_cmp(pa0)? == Ordering::Less {
            pa0
        } else {
            da0
        };
        let hi = if da1.checked_cmp(pa1)? == Ordering::Greater {
            pa1
        } else {
            da1
        };
        (lo.checked_cmp(hi)? == Ordering::Less).then_some((lo, hi))
    };
    let (u0, u1) = overlap_axis(0, 1)?;
    let (v0, v1) = overlap_axis(2, 3)?;
    let du = u1.checked_sub(u0)?;
    let dv = v1.checked_sub(v0)?;
    let (au, av) = (
        f64_slice_to_exact(&a.u_knots)?,
        f64_slice_to_exact(&a.v_knots)?,
    );
    let (bu, bv) = (
        f64_slice_to_exact(&b.u_knots)?,
        f64_slice_to_exact(&b.v_knots)?,
    );
    let mut compared = false;
    let probes = [(0.5, 0.5), (0.25, 0.75), (0.75, 0.25), (0.125, 0.375)];
    for (i, (fu, fv)) in probes.into_iter().enumerate() {
        // Keep the existing work limit unless all three regular probes were
        // unavailable (for example, every u landed on an interior knot).
        if i == 3 && compared {
            break;
        }
        let u = u0.checked_add(&du.checked_mul(&exact(fu)?)?)?;
        let v = v0.checked_add(&dv.checked_mul(&exact(fv)?)?)?;
        let (s, t) = map.apply_pair(&u, &v)?;
        let (Some(pa), Some(pb)) = (
            eval_raw_homogeneous(a, &au, &av, &u, &v),
            eval_raw_homogeneous(b, &bu, &bv, &s, &t),
        ) else {
            continue;
        };
        if !exact_rat_hom_eq(&pa, &pb)? {
            return Some(true);
        }
        compared = true;
    }
    compared.then_some(false)
}

/// Whether the raw nets show that no cell of the overlap is identical under `map` (the
/// pin's `fp_map_definitely_not_identical`, its witnesses proved): the overlap's common grid
/// of both nets' knots (`b`'s pulled back by `map`), and in every cell the two surfaces'
/// enclosures at its midpoint ([`eval_raw_interval_point`], `b`'s at the midpoint's image
/// enclosed from the exact map) more than `tol` apart. An identical cell agrees at every
/// point of it, so enclosures apart at a point inside each cell prove no cell identical;
/// `tol` is the pin's (`1e-6` of the magnitude and its pad, read from the whole nets here,
/// at least the pin's per-piece value), so no map is skipped that the pin keeps. `false`
/// ("not shown") wherever the grid merged a break within the pin's `knot_merge_eps` (a
/// narrow strip), a midpoint has no enclosure (a degree past
/// [`MAX_RAW_WITNESS_DEGREE`]), or the cells are past [`MAX_GRID_CELLS`]; the exact check
/// then decides.
///
/// perf: per candidate map, two sorted break lists and, per common grid cell until one
/// cell's enclosures meet, two interval de Boor evaluations of the raw nets; no exact
/// arithmetic past the map's four coefficients.
fn raw_map_grid_disproved(a: &RawNet, b: &RawNet, map: &ExactAffineMap, tol: f64) -> bool {
    let Some(fp) = map.to_f64_map() else {
        return false;
    };
    let Some(rect_b) = fp.pullback_rect(b.domain) else {
        return false;
    };
    let u0 = a.domain[0].max(rect_b[0]);
    let u1 = a.domain[1].min(rect_b[1]);
    let v0 = a.domain[2].max(rect_b[2]);
    let v1 = a.domain[3].min(rect_b[3]);
    if !(u0 < u1 && v0 < v1) {
        // The exact pull-back may still meet `a`'s domain by a rounding: not shown.
        return false;
    }
    let Some([au, bu, av, bv]) = enclose_map(map) else {
        return false;
    };
    // `b`'s knots in `a`'s axes: an `s` knot on `u` (on `v` where the axes swap), a `t` knot
    // on the other.
    let (s_on, t_on): (Vec<f64>, Vec<f64>) = (
        b.u_knots
            .iter()
            .map(|&k| fp.invert(k, b.domain[2]))
            .map(|(u, v)| if fp.swap_uv { v } else { u })
            .collect(),
        b.v_knots
            .iter()
            .map(|&k| fp.invert(b.domain[0], k))
            .map(|(u, v)| if fp.swap_uv { u } else { v })
            .collect(),
    );
    let (b_u, b_v) = if fp.swap_uv {
        (&t_on, &s_on)
    } else {
        (&s_on, &t_on)
    };
    let (u_grid, u_merged) = common_grid(u0, u1, &a.u_knots, b_u);
    let (v_grid, v_merged) = common_grid(v0, v1, &a.v_knots, b_v);
    if u_merged || v_merged {
        return false;
    }
    let (Some(mu), Some(nv)) = (u_grid.len().checked_sub(1), v_grid.len().checked_sub(1)) else {
        return false;
    };
    if mu == 0 || nv == 0 || mu.saturating_mul(nv) > MAX_GRID_CELLS {
        return false;
    }
    for cu in u_grid.windows(2) {
        let &[cu0, cu1] = cu else { return false };
        let um = 0.5 * (cu0 + cu1);
        let su = au.mul_ulp(Ivl::from(um)).add_ulp(bu);
        for cv in v_grid.windows(2) {
            let &[cv0, cv1] = cv else { return false };
            let vm = 0.5 * (cv0 + cv1);
            let sv = av.mul_ulp(Ivl::from(vm)).add_ulp(bv);
            if points_apart((a, b), map.swap_uv, (um, vm), (su, sv), tol) != Some(true) {
                return false;
            }
        }
    }
    true
}

/// Whether `a` at `(u, v)` and `b` at the image `(su, sv)` of that point under a map (`s`
/// on `v` and `t` on `u` where `swap` swaps the axes) are enclosed more than `tol` apart
/// ([`eval_raw_interval_point`]): `Some(true)` proves the map no identity at that point;
/// `None` where either has no enclosure there (a knot, a degree past
/// [`MAX_RAW_WITNESS_DEGREE`], outside the net's domain). The least distance between the
/// two boxes is read; any positive gap is a proof, the pin's `tol` keeps it no wider than
/// the pin's floating test.
fn points_apart(
    (a, b): (&RawNet, &RawNet),
    swap: bool,
    (u, v): (f64, f64),
    (su, sv): (Ivl, Ivl),
    tol: f64,
) -> Option<bool> {
    let (s, t) = if swap { (sv, su) } else { (su, sv) };
    let pa = eval_raw_interval_point(a, Ivl::from(u), Ivl::from(v))?;
    let pb = eval_raw_interval_point(b, s, t)?;
    let gap2: f64 = pa
        .iter()
        .zip(&pb)
        .map(|(x, y)| {
            let g = (x.lo - y.hi).max(y.lo - x.hi).max(0.0);
            g * g
        })
        .sum();
    Some(gap2.partial_cmp(&(tol * tol)) == Some(Ordering::Greater))
}

/// `map`'s four coefficients enclosed (`[au, bu, av, bv]`).
fn enclose_map(map: &ExactAffineMap) -> Option<[Ivl; 4]> {
    Some([
        enclose_rational(&map.au)?,
        enclose_rational(&map.bu)?,
        enclose_rational(&map.av)?,
        enclose_rational(&map.bv)?,
    ])
}

/// The pin's `fp_map_has_point_mismatch` (#31553), its witnesses proved: at four points of
/// the overlap of `a`'s domain and `b`'s carried back by `map` (the pin's fractions of it),
/// the two surfaces enclosed apart at one ([`points_apart`]). The pin asks for more than its
/// `tol` between two rounded points; enclosures with any gap are already a proof, so one such
/// pair excludes whole identity (not partial: the caller defers the map, as for
/// [`raw_map_has_point_mismatch`]). Unlike that witness it has no knot limit. `false` where nothing could be compared.
///
/// perf: per candidate map, at most four pairs of interval de Boor evaluations of the raw
/// nets.
fn raw_map_probes_apart(a: &RawNet, b: &RawNet, map: &ExactAffineMap) -> bool {
    let Some(fp) = map.to_f64_map() else {
        return false;
    };
    let Some(rect_b) = fp.pullback_rect(b.domain) else {
        return false;
    };
    let u0 = a.domain[0].max(rect_b[0]);
    let u1 = a.domain[1].min(rect_b[1]);
    let v0 = a.domain[2].max(rect_b[2]);
    let v1 = a.domain[3].min(rect_b[3]);
    if !(u0 < u1 && v0 < v1) {
        return false;
    }
    let Some([au, bu, av, bv]) = enclose_map(map) else {
        return false;
    };
    [(0.5, 0.5), (0.25, 0.75), (0.75, 0.25), (0.375, 0.125)]
        .into_iter()
        .any(|(fu, fv)| {
            let u = u0 + fu * (u1 - u0);
            let v = v0 + fv * (v1 - v0);
            let su = au.mul_ulp(Ivl::from(u)).add_ulp(bu);
            let sv = av.mul_ulp(Ivl::from(v)).add_ulp(bv);
            points_apart((a, b), map.swap_uv, (u, v), (su, sv), 0.0) == Some(true)
        })
}

/// The pin's per-cell floating disprove in its exact check (`fp_cell_clearly_apart`,
/// #32774), its witness proved: the exact cell `[u0, u1] x [v0, v1]` of `a`'s chart is not
/// identical under `map` where the surfaces are enclosed more than `tol` apart at its
/// midpoint ([`points_apart`]). The midpoint is rounded to a double and checked inside the
/// cell in exact arithmetic, so the witness is a point of the cell. `false` ("cannot tell")
/// otherwise; the pin's test of the pieces' boxes is not moved.
fn cell_apart(
    (a, b): (&RawNet, &RawNet),
    ([au, bu, av, bv], swap): ([Ivl; 4], bool),
    [u0, u1, v0, v1]: [&Rational; 4],
    tol: f64,
) -> bool {
    let inside = |lo: &Rational, hi: &Rational| -> Option<f64> {
        let m = 0.5 * (lo.to_f64_approx() + hi.to_f64_approx());
        let x = exact(m)?;
        (x.checked_cmp(lo)? == Ordering::Greater && x.checked_cmp(hi)? == Ordering::Less)
            .then_some(m)
    };
    let (Some(u), Some(v)) = (inside(u0, u1), inside(v0, v1)) else {
        return false;
    };
    let su = au.mul_ulp(Ivl::from(u)).add_ulp(bu);
    let sv = av.mul_ulp(Ivl::from(v)).add_ulp(bv);
    points_apart((a, b), swap, (u, v), (su, sv), tol) == Some(true)
}

/// The breaks of `a_knots` and `b_knots` inside `[lo, hi]` with both ends, and whether any
/// was dropped or merged within the pin's `knot_merge_eps` of another (the pin's
/// `build_common_grid_checked` over its pieces' ends, which are the knots).
fn common_grid(lo: f64, hi: f64, a_knots: &[f64], b_knots: &[f64]) -> (Vec<f64>, bool) {
    // The pin's `knot_merge_eps`.
    let eps = 64.0 * f64::EPSILON * (hi - lo).abs().max(lo.abs()).max(hi.abs()).max(1.0);
    let mut raw = vec![lo, hi];
    let mut dropped_or_merged = false;
    for &x in a_knots.iter().chain(b_knots) {
        if x > lo && x < hi {
            if x <= lo + eps || x >= hi - eps {
                dropped_or_merged = true;
            } else {
                raw.push(x);
            }
        }
    }
    raw.sort_by(f64::total_cmp);
    let mut merged: Vec<f64> = Vec::new();
    for x in raw {
        match merged.last_mut() {
            Some(prev) if (x - *prev).abs() <= eps => {
                if x != *prev {
                    dropped_or_merged = true;
                }
                if x == hi {
                    *prev = hi;
                }
            }
            _ => merged.push(x),
        }
    }
    if let Some(first) = merged.first_mut() {
        *first = lo;
    }
    if let Some(last) = merged.last_mut() {
        *last = hi;
    }
    (merged, dropped_or_merged)
}

/// An interval holding `r` exactly: its nearest double widened each way, the ends checked
/// against `r` in exact arithmetic. `None` where they do not hold it.
fn enclose_rational(r: &Rational) -> Option<Ivl> {
    let x = r.to_f64_approx();
    if !x.is_finite() {
        return None;
    }
    let (lo, hi) = (
        scx_num::interval::round_down(x),
        scx_num::interval::round_up(x),
    );
    let below = exact(lo)?.checked_cmp(r)? != Ordering::Greater;
    let above = exact(hi)?.checked_cmp(r)? != Ordering::Less;
    (below && above).then(|| Ivl::new(lo, hi))
}

///
/// The scan starts at `from` (the last piece found) and wraps, where the pin's starts at the
/// first: the grid's cells are walked in the pieces' order, so the next cell's piece is
/// usually the same or the next, and a net of `n` pieces is read in about `n` comparisons
/// rather than `n^2 / 2`. The answer is the pin's: the pieces partition the domain (their
/// breaks distinct), so a cell of positive width lies in one piece only.
fn find_exact_piece_covering<'a>(
    pieces: &'a [ExactBezCell],
    from: &mut usize,
    u0: &Rational,
    u1: &Rational,
    v0: &Rational,
    v1: &Rational,
) -> Option<&'a ExactBezCell> {
    let start = (*from).min(pieces.len());
    let (head, tail) = pieces.split_at(start);
    for (k, p) in tail.iter().chain(head).enumerate() {
        if p.u0.checked_cmp(u0)? != Ordering::Greater
            && p.u1.checked_cmp(u1)? != Ordering::Less
            && p.v0.checked_cmp(v0)? != Ordering::Greater
            && p.v1.checked_cmp(v1)? != Ordering::Less
        {
            *from = (start + k) % pieces.len();
            return Some(p);
        }
    }
    None
}

fn is_c0_continuous_exact(
    knots: &[Rational],
    deg: usize,
    lo: &Rational,
    hi: &Rational,
) -> Option<bool> {
    let mut i = 0;
    while i < knots.len() {
        let k = knots.get(i)?;
        let mut j = i + 1;
        while j < knots.len() && knots.get(j) == Some(k) {
            j += 1;
        }
        let mult = j - i;
        if k.checked_cmp(lo)? == Ordering::Greater
            && k.checked_cmp(hi)? == Ordering::Less
            && mult > deg
        {
            return Some(false);
        }
        i = j;
    }
    Some(true)
}

fn ivl_add((a0, a1): (f64, f64), (b0, b1): (f64, f64)) -> (f64, f64) {
    let sum = Ivl::new(a0, a1).add_ulp(Ivl::new(b0, b1));
    (sum.lo, sum.hi)
}

fn ivl_sub((a0, a1): (f64, f64), (b0, b1): (f64, f64)) -> (f64, f64) {
    let diff = Ivl::new(a0, a1).sub_ulp(Ivl::new(b0, b1));
    (diff.lo, diff.hi)
}

fn ivl_mul((a0, a1): (f64, f64), (b0, b1): (f64, f64)) -> (f64, f64) {
    let prod = Ivl::new(a0, a1).mul_ulp(Ivl::new(b0, b1));
    (prod.lo, prod.hi)
}

/// Outward `f64` interval enclosing an `Rational` (guaranteed `lo <= exact <= hi`).
fn exact_to_ivl(r: &Rational) -> Option<(f64, f64)> {
    if r.is_zero() {
        return Some((0.0, 0.0));
    }
    let f = r.to_f64_approx();
    if !f.is_finite() {
        return None;
    }
    let pad = 8.0 * f64::EPSILON * f.abs() + f64::MIN_POSITIVE;
    Some(((f - pad).next_down(), (f + pad).next_up()))
}

fn outward_derivative_hull_exact(cell: &ExactBezCell, dir: usize) -> Option<Vec<[(f64, f64); 3]>> {
    let first = cell.c.first()?;
    let w0 = &first[3];
    if w0.signum() <= 0 {
        return None;
    }
    let exact_const_w = cell.c.iter().all(|h| &h[3] == w0);
    let mut out = Vec::new();
    if exact_const_w {
        if dir == 0 {
            for i in 0..cell.du {
                for j in 0..=cell.dv {
                    let a = cell.c.get(i * (cell.dv + 1) + j)?;
                    let b = cell.c.get((i + 1) * (cell.dv + 1) + j)?;
                    out.push([
                        exact_to_ivl(&b[0].checked_sub(&a[0])?.checked_div(w0)?)?,
                        exact_to_ivl(&b[1].checked_sub(&a[1])?.checked_div(w0)?)?,
                        exact_to_ivl(&b[2].checked_sub(&a[2])?.checked_div(w0)?)?,
                    ]);
                }
            }
        } else {
            for i in 0..=cell.du {
                for j in 0..cell.dv {
                    let a = cell.c.get(i * (cell.dv + 1) + j)?;
                    let b = cell.c.get(i * (cell.dv + 1) + j + 1)?;
                    out.push([
                        exact_to_ivl(&b[0].checked_sub(&a[0])?.checked_div(w0)?)?,
                        exact_to_ivl(&b[1].checked_sub(&a[1])?.checked_div(w0)?)?,
                        exact_to_ivl(&b[2].checked_sub(&a[2])?.checked_div(w0)?)?,
                    ]);
                }
            }
        }
        return Some(out);
    }

    // Rational numerator `W * dH' - dW * H'` with exact weight normalization by `w0` and exact
    // origin shift `H' = H_norm - O * W_norm`, converted to outward intervals.
    let origin = [
        first[0].checked_div(w0)?,
        first[1].checked_div(w0)?,
        first[2].checked_div(w0)?,
    ];
    let mut shifted: Vec<[(f64, f64); 4]> = try_vec(cell.c.len())?;
    for h in &cell.c {
        if h[3].signum() <= 0 {
            return None;
        }
        let wn = h[3].checked_div(w0)?;
        let sx = h[0]
            .checked_div(w0)?
            .checked_sub(&origin[0].checked_mul(&wn)?)?;
        let sy = h[1]
            .checked_div(w0)?
            .checked_sub(&origin[1].checked_mul(&wn)?)?;
        let sz = h[2]
            .checked_div(w0)?
            .checked_sub(&origin[2].checked_mul(&wn)?)?;
        shifted.push([
            exact_to_ivl(&sx)?,
            exact_to_ivl(&sy)?,
            exact_to_ivl(&sz)?,
            exact_to_ivl(&wn)?,
        ]);
    }
    let (n_du, n_dv) = if dir == 0 {
        (cell.du.checked_sub(1)?, cell.dv)
    } else {
        (cell.du, cell.dv.checked_sub(1)?)
    };
    let mut dh: Vec<[(f64, f64); 4]> =
        try_vec(n_du.checked_add(1)?.checked_mul(n_dv.checked_add(1)?)?)?;
    for i in 0..=n_du {
        for j in 0..=n_dv {
            let a = shifted.get(i * (cell.dv + 1) + j)?;
            let b = if dir == 0 {
                shifted.get((i + 1) * (cell.dv + 1) + j)?
            } else {
                shifted.get(i * (cell.dv + 1) + j + 1)?
            };
            dh.push([
                ivl_sub(b[0], a[0]),
                ivl_sub(b[1], a[1]),
                ivl_sub(b[2], a[2]),
                ivl_sub(b[3], a[3]),
            ]);
        }
    }
    let ru = bern_product_ratios(cell.du, n_du)?;
    let rv = bern_product_ratios(cell.dv, n_dv)?;
    let out_du = cell.du + n_du;
    let out_dv = cell.dv + n_dv;
    let mut acc = vec![[(0.0_f64, 0.0_f64); 3]; (out_du + 1).checked_mul(out_dv + 1)?];
    for i in 0..=cell.du {
        for m in 0..=n_du {
            let fu = ru.get(i * (n_du + 1) + m)?.bound;
            for j in 0..=cell.dv {
                let h = shifted.get(i * (cell.dv + 1) + j)?;
                for n in 0..=n_dv {
                    let d = dh.get(m * (n_dv + 1) + n)?;
                    let fv = rv.get(j * (n_dv + 1) + n)?.bound;
                    let fac = fu.mul_ulp(fv);
                    let fac = (fac.lo, fac.hi);
                    let idx = (i + m) * (out_dv + 1) + (j + n);
                    let slot = acc.get_mut(idx)?;
                    for ((s, &dv), &hv) in
                        slot.iter_mut().zip(d.iter().take(3)).zip(h.iter().take(3))
                    {
                        let term = ivl_sub(ivl_mul(h[3], dv), ivl_mul(d[3], hv));
                        *s = ivl_add(*s, ivl_mul(fac, term));
                    }
                }
            }
        }
    }
    Some(acc)
}

/// Checks rigorous outward global univalence of exact projection
/// `pi(v) = (dir[k] * v[a] - dir[a] * v[k], dir[k] * v[b] - dir[b] * v[k])`
/// across all exact pieces of `A` and remapped `B`.
fn pieces_univalent_exact_proj(
    pieces_a: &[ExactBezCell],
    pieces_b: &[ExactBezCell],
    dir: &[Rational; 3],
    dom_k: usize,
) -> bool {
    let (dir_k, dir_a, dir_b) = match dom_k {
        0 => (&dir[0], &dir[1], &dir[2]),
        1 => (&dir[1], &dir[0], &dir[2]),
        _ => (&dir[2], &dir[0], &dir[1]),
    };
    let (Some(dk), Some(da), Some(db)) = (
        exact_to_ivl(dir_k),
        exact_to_ivl(dir_a),
        exact_to_ivl(dir_b),
    ) else {
        return false;
    };
    let proj = |v: [(f64, f64); 3]| -> [(f64, f64); 2] {
        let (vk, va, vb) = match dom_k {
            0 => (v[0], v[1], v[2]),
            1 => (v[1], v[0], v[2]),
            _ => (v[2], v[0], v[1]),
        };
        [
            ivl_sub(ivl_mul(dk, va), ivl_mul(da, vk)),
            ivl_sub(ivl_mul(dk, vb), ivl_mul(db, vk)),
        ]
    };
    let mut u_vecs: Vec<[(f64, f64); 2]> = Vec::new();
    let mut v_vecs: Vec<[(f64, f64); 2]> = Vec::new();
    for piece in pieces_a.iter().chain(pieces_b.iter()) {
        let (Some(gu), Some(gv)) = (
            outward_derivative_hull_exact(piece, 0),
            outward_derivative_hull_exact(piece, 1),
        ) else {
            return false;
        };
        for v in gu {
            u_vecs.push(proj(v));
        }
        for v in gv {
            v_vecs.push(proj(v));
        }
    }
    if u_vecs.is_empty() || v_vecs.is_empty() {
        return false;
    }
    let mut sign: i8 = 0;
    for u in &u_vecs {
        for v in &v_vecs {
            let det = ivl_sub(ivl_mul(u[0], v[1]), ivl_mul(u[1], v[0]));
            if !(det.0.is_finite() && det.1.is_finite()) {
                return false;
            }
            if det.0 > 0.0 {
                if sign < 0 {
                    return false;
                }
                sign = 1;
            } else if det.1 < 0.0 {
                if sign > 0 {
                    return false;
                }
                sign = -1;
            } else {
                return false;
            }
        }
    }
    sign != 0
}

fn union_univalent_default_normal(
    a_ex: &ExactNet,
    b_ex: &ExactNet,
    pieces_b_ex: &[ExactBezCell],
) -> bool {
    if is_c0_continuous_exact(
        &a_ex.u_knots,
        a_ex.u_degree,
        &a_ex.domain[0],
        &a_ex.domain[1],
    ) != Some(true)
        || is_c0_continuous_exact(
            &a_ex.v_knots,
            a_ex.v_degree,
            &a_ex.domain[2],
            &a_ex.domain[3],
        ) != Some(true)
        || is_c0_continuous_exact(
            &b_ex.u_knots,
            b_ex.u_degree,
            &b_ex.domain[0],
            &b_ex.domain[1],
        ) != Some(true)
        || is_c0_continuous_exact(
            &b_ex.v_knots,
            b_ex.v_degree,
            &b_ex.domain[2],
            &b_ex.domain[3],
        ) != Some(true)
    {
        return false;
    }

    let try_f64_dir = |raw: [f64; 3]| -> bool {
        let len = norm3(raw);
        if !(len > 0.0 && len.is_finite()) {
            return false;
        }
        let d = scale3(raw, 1.0 / len);
        let (Some(dx), Some(dy), Some(dz)) = (exact(d[0]), exact(d[1]), exact(d[2])) else {
            return false;
        };
        let dom_k = if d[0].abs() >= d[1].abs() && d[0].abs() >= d[2].abs() {
            0
        } else if d[1].abs() >= d[2].abs() {
            1
        } else {
            2
        };
        pieces_univalent_exact_proj(&a_ex.pieces, pieces_b_ex, &[dx, dy, dz], dom_k)
    };

    // 1. Average aligned unit normal across all cells of `A` (optimal for curved heightfields
    //    and wavy lofts whose corner normal tilts steeply relative to the sheet average).
    let mut avg = [0.0_f64; 3];
    let mut first_n: Option<[f64; 3]> = None;
    for cell in &a_ex.pieces {
        // The pin reads its floating Boehm pieces of `A`; these are the exact pieces rounded,
        // a candidate direction only (each is proved exactly below).
        let c: Vec<[f64; 4]> = cell
            .c
            .iter()
            .map(|h| h.each_ref().map(Rational::to_f64_approx))
            .collect();
        if let Some((_, ds, dt)) = eval_bez_cell(cell.du, cell.dv, &c, 0.5, 0.5) {
            let n = cross3(ds, dt);
            let len = norm3(n);
            if len > 0.0 && len.is_finite() {
                let mut u = scale3(n, 1.0 / len);
                if let Some(f0) = first_n {
                    if u[0] * f0[0] + u[1] * f0[1] + u[2] * f0[2] < 0.0 {
                        u = [-u[0], -u[1], -u[2]];
                    }
                } else {
                    first_n = Some(u);
                }
                avg[0] += u[0];
                avg[1] += u[1];
                avg[2] += u[2];
            }
        }
    }
    if try_f64_dir(avg) {
        return true;
    }

    // 2. Exact coordinate axes `(0, 0, 1)`, `(0, 1, 0)`, `(1, 0, 0)` (exact heightfield graphs).
    let axes = [
        ([Rational::zero(), Rational::zero(), Rational::one()], 2),
        ([Rational::zero(), Rational::one(), Rational::zero()], 1),
        ([Rational::one(), Rational::zero(), Rational::zero()], 0),
    ];
    for (dir_ex, dom_k) in axes {
        if pieces_univalent_exact_proj(&a_ex.pieces, pieces_b_ex, &dir_ex, dom_k) {
            return true;
        }
    }

    // 3. First cell center normal as fallback.
    first_n.is_some_and(try_f64_dir)
}

fn exact_cell_bounds_ivl(cell: &ExactBezCell) -> Option<[(f64, f64); 3]> {
    let mut bnd = [(f64::INFINITY, f64::NEG_INFINITY); 3];
    for h in &cell.c {
        if h[3].signum() <= 0 {
            return None;
        }
        for (slot, hk) in bnd.iter_mut().zip(h.iter().take(3)) {
            let (lo, hi) = exact_to_ivl(&hk.checked_div(&h[3])?)?;
            slot.0 = slot.0.min(lo);
            slot.1 = slot.1.max(hi);
        }
    }
    bnd.iter()
        .all(|&(lo, hi)| lo.is_finite() && hi.is_finite() && lo <= hi)
        .then_some(bnd)
}

fn ivl_boxes_strictly_disjoint(a: &[(f64, f64); 3], b: &[(f64, f64); 3]) -> bool {
    a.iter().zip(b).any(|(ai, bi)| ai.1 < bi.0 || bi.1 < ai.0)
}

/// Checks whether every overhanging exact piece of `A` (outside exact `overlap`) has a strictly
/// disjoint outward 3D bounding box from EVERY exact piece of `B` (including `Identical` cells!),
/// and symmetrically every overhanging exact piece of `B` is strictly disjoint from EVERY exact
/// piece of `A`.
fn overhangs_disjoint_from_all_exact(
    pieces_a: &[ExactBezCell],
    pieces_b: &[ExactBezCell],
    overlap: &[Rational; 4],
) -> bool {
    let strictly_inside = |p: &ExactBezCell| -> Option<bool> {
        Some(
            p.u0.checked_cmp(&overlap[0])? != Ordering::Less
                && p.u1.checked_cmp(&overlap[1])? != Ordering::Greater
                && p.v0.checked_cmp(&overlap[2])? != Ordering::Less
                && p.v1.checked_cmp(&overlap[3])? != Ordering::Greater,
        )
    };
    let Some(mut boxes_a) = try_vec(pieces_a.len()) else {
        return false;
    };
    for pa in pieces_a {
        let Some(ba) = exact_cell_bounds_ivl(pa) else {
            return false;
        };
        boxes_a.push(ba);
    }
    let Some(mut boxes_b) = try_vec(pieces_b.len()) else {
        return false;
    };
    for pb in pieces_b {
        let Some(bb) = exact_cell_bounds_ivl(pb) else {
            return false;
        };
        boxes_b.push(bb);
    }
    for (pa, ba) in pieces_a.iter().zip(&boxes_a) {
        if strictly_inside(pa) == Some(true) {
            continue;
        }
        for bb in &boxes_b {
            if !ivl_boxes_strictly_disjoint(ba, bb) {
                return false;
            }
        }
    }
    for (pb, bb) in pieces_b.iter().zip(&boxes_b) {
        if strictly_inside(pb) == Some(true) {
            continue;
        }
        for ba in &boxes_a {
            if !ivl_boxes_strictly_disjoint(ba, bb) {
                return false;
            }
        }
    }
    true
}

/// Exact certification of one candidate `ExactAffineMap` over `ExactNet`s.
/// A different corresponding corner rules out identity on the entire span.
fn exact_corners_agree(a: &ExactBezCell, b: &ExactBezCell) -> Option<bool> {
    let edge_corners = |cell: &ExactBezCell| {
        let u_last = cell.du * (cell.dv + 1);
        [0, cell.dv, u_last, u_last + cell.dv]
    };
    for (i, j) in edge_corners(a).into_iter().zip(edge_corners(b)) {
        if !exact_rat_hom_eq(a.c.get(i)?, b.c.get(j)?)? {
            return Some(false);
        }
    }
    Some(true)
}

/// The part of `a`'s domain that `b`'s, carried back by a map to `rect`, shares with it:
/// `None` where they share no area, and the map pairs no cell.
fn exact_overlap(dom_a: &[Rational; 4], rect: &[Rational; 4]) -> Option<[Rational; 4]> {
    let later = |x: &Rational, y: &Rational| -> Option<Rational> {
        let less = x.checked_cmp(y)? == Ordering::Less;
        Some(if less { y.clone() } else { x.clone() })
    };
    let sooner = |x: &Rational, y: &Rational| -> Option<Rational> {
        let more = x.checked_cmp(y)? == Ordering::Greater;
        Some(if more { y.clone() } else { x.clone() })
    };
    let (u0, u1) = (later(&dom_a[0], &rect[0])?, sooner(&dom_a[1], &rect[1])?);
    let (v0, v1) = (later(&dom_a[2], &rect[2])?, sooner(&dom_a[3], &rect[3])?);
    let some = u0.checked_cmp(&u1)? == Ordering::Less && v0.checked_cmp(&v1)? == Ordering::Less;
    some.then_some([u0, u1, v0, v1])
}

fn exact_certify_with_map(
    (a, b): (&RawNet, &RawNet),
    a_ex: &ExactNet,
    b_ex: &ExactNet,
    map: &ExactAffineMap,
    tol: Option<f64>,
    work: &mut Work,
) -> Option<Coincidence> {
    let rect_b_in_a = map.pullback_rect(&b_ex.domain)?;
    let [u0, u1, v0, v1] = exact_overlap(&a_ex.domain, &rect_b_in_a)?;

    let mut b_remapped_ex = try_vec(b_ex.pieces.len())?;
    for pb in &b_ex.pieces {
        b_remapped_ex.push(map.remap_piece_b(pb)?);
    }

    let u_grid_ex = build_exact_common_grid(&u0, &u1, &a_ex.pieces, &b_remapped_ex, true)?;
    let v_grid_ex = build_exact_common_grid(&v0, &v1, &a_ex.pieces, &b_remapped_ex, false)?;
    let mu = u_grid_ex.len().checked_sub(1)?;
    let nv = v_grid_ex.len().checked_sub(1)?;
    if mu == 0 || nv == 0 || mu.checked_mul(nv)? > MAX_GRID_CELLS {
        return None;
    }

    // Refuse C^{-1} discontinuous inputs (interior knot multiplicity > degree, e.g. a
    // full-multiplicity jump knot `[0, 0, 1/2, 1/2, 1, 1]` on degree 1) unconditionally,
    // including on the all-identical path so interior grid boundaries never cancel across
    // a 3D jump discontinuity.
    let c0_all = is_c0_continuous_exact(
        &a_ex.u_knots,
        a_ex.u_degree,
        &a_ex.domain[0],
        &a_ex.domain[1],
    ) == Some(true)
        && is_c0_continuous_exact(
            &a_ex.v_knots,
            a_ex.v_degree,
            &a_ex.domain[2],
            &a_ex.domain[3],
        ) == Some(true)
        && is_c0_continuous_exact(
            &b_ex.u_knots,
            b_ex.u_degree,
            &b_ex.domain[0],
            &b_ex.domain[1],
        ) == Some(true)
        && is_c0_continuous_exact(
            &b_ex.v_knots,
            b_ex.v_degree,
            &b_ex.domain[2],
            &b_ex.domain[3],
        ) == Some(true);
    if !c0_all {
        return None;
    }

    // The boolean's question is whether every cell is identical, so the first cell that is not
    // answers it (the pin's `stop_at_mismatch`, #32774): `None`. A cell whose enclosures at a
    // point inside it are apart is not identical without its exact restriction (the pin's
    // floating per-cell disprove, enclosed here).
    let witness = tol.zip(enclose_map(map));
    let (mut at_a, mut at_b) = (0, 0);
    let apart = |lo: &Rational, hi: &Rational, lo2: &Rational, hi2: &Rational| {
        witness
            .is_some_and(|(tol, m)| cell_apart((a, b), (m, map.swap_uv), [lo, hi, lo2, hi2], tol))
    };
    for i in 0..mu {
        let cu0 = u_grid_ex.get(i)?;
        let cu1 = u_grid_ex.get(i + 1)?;
        for j in 0..nv {
            let cv0 = v_grid_ex.get(j)?;
            let cv1 = v_grid_ex.get(j + 1)?;
            if apart(cu0, cu1, cv0, cv1) {
                return None;
            }
            work.charge(1)?;
            let pa = find_exact_piece_covering(&a_ex.pieces, &mut at_a, cu0, cu1, cv0, cv1)?;
            let pb = find_exact_piece_covering(&b_remapped_ex, &mut at_b, cu0, cu1, cv0, cv1)?;
            let ra = exact_restrict_cell(pa, cu0, cu1, cv0, cv1)?;
            let rb = exact_restrict_cell(pb, cu0, cu1, cv0, cv1)?;
            // Do not build a full rational cross-product just to reject a span
            // whose exact corresponding corner already disagrees.
            if exact_corners_agree(&ra, &rb) == Some(false)
                || !exact_cross_product_diff(&ra, &rb)?.all_zero()
            {
                return None;
            }
        }
    }

    let covers_all_a = u0 == a_ex.domain[0]
        && u1 == a_ex.domain[1]
        && v0 == a_ex.domain[2]
        && v1 == a_ex.domain[3];
    let covers_all_b = u0 == rect_b_in_a[0]
        && u1 == rect_b_in_a[1]
        && v0 == rect_b_in_a[2]
        && v1 == rect_b_in_a[3];

    let f64_map = map.to_f64_map()?;

    // The pin's graph-peel certification of a partial coincidence (its step 2) is not reached:
    // the question stopped at the first cell that is not identical.

    // Step 3: Rigorous overhang disjointness directly on exact `ExactBezCell`s (NEVER assuming
    // non-self-intersection without proof, zero floating-point Boehm error).
    let u_grid_f64: Vec<f64> = u_grid_ex.iter().map(Rational::to_f64_approx).collect();
    let v_grid_f64: Vec<f64> = v_grid_ex.iter().map(Rational::to_f64_approx).collect();
    if !u_grid_f64.windows(2).all(|w| matches!(w, [a, b] if a < b))
        || !v_grid_f64.windows(2).all(|w| matches!(w, [a, b] if a < b))
    {
        return None;
    }
    let overlap_ex = [u0, u1, v0, v1];
    let overhangs_disjoint = (covers_all_a && covers_all_b)
        || union_univalent_default_normal(a_ex, b_ex, &b_remapped_ex)
        || overhangs_disjoint_from_all_exact(&a_ex.pieces, &b_remapped_ex, &overlap_ex);

    if !b_grid_f64_strictly_ordered(map, &u_grid_ex, &v_grid_ex, &b_ex.domain) {
        return None;
    }

    Some(Coincidence {
        map: f64_map,
        overlap: overlap_ex.each_ref().map(Rational::to_f64_approx),
        covers_all_a,
        covers_all_b,
        all_overlap_identical: true,
        overhangs_disjoint,
        inside: inside(map, &overlap_ex),
    })
}

fn exact_rat_hom_eq(a: &[Rational; 4], b: &[Rational; 4]) -> Option<bool> {
    if a[3].signum() <= 0 || b[3].signum() <= 0 {
        return None;
    }
    for (ak, bk) in a.iter().take(3).zip(b.iter().take(3)) {
        if ak.checked_mul(&b[3])? != bk.checked_mul(&a[3])? {
            return Some(false);
        }
    }
    Some(true)
}

/// The pin's `ExactCertData::b_grid_f64_strictly_ordered`: every exact break of `A`'s grid
/// maps to a finite double inside `B`'s exact domain, the images strictly ordered (no span of
/// `B` collapsed by rounding).
fn b_grid_f64_strictly_ordered(
    map: &ExactAffineMap,
    u_grid_a: &[Rational],
    v_grid_a: &[Rational],
    dom_b: &[Rational; 4],
) -> bool {
    let check_axis = |vals: &[Rational],
                      apply: &dyn Fn(&Rational) -> Option<Rational>,
                      slope_pos: bool,
                      lo_b: &Rational,
                      hi_b: &Rational|
     -> bool {
        let mut mapped_f64 = Vec::new();
        for v in vals {
            let Some(mv) = apply(v) else {
                return false;
            };
            if mv.checked_cmp(lo_b) == Some(Ordering::Less)
                || mv.checked_cmp(hi_b) == Some(Ordering::Greater)
            {
                return false;
            }
            let f = mv.to_f64_approx();
            if !f.is_finite() {
                return false;
            }
            mapped_f64.push(f);
        }
        if slope_pos {
            mapped_f64.windows(2).all(|w| matches!(w, [a, b] if a < b))
        } else {
            mapped_f64.windows(2).all(|w| matches!(w, [a, b] if a > b))
        }
    };
    let (b_u_lo, b_u_hi, b_v_lo, b_v_hi) = if map.swap_uv {
        (&dom_b[2], &dom_b[3], &dom_b[0], &dom_b[1])
    } else {
        (&dom_b[0], &dom_b[1], &dom_b[2], &dom_b[3])
    };
    check_axis(
        u_grid_a,
        &|u| map.apply_u(u),
        map.au.signum() > 0,
        b_u_lo,
        b_u_hi,
    ) && check_axis(
        v_grid_a,
        &|v| map.apply_v(v),
        map.av.signum() > 0,
        b_v_lo,
        b_v_hi,
    )
}

/// A deferred map cannot qualify as full, but it can be an earlier partial
/// match. Preserve the original first-match result before releasing a later
/// full positive. For a later negative the public P8 boolean is unchanged.
fn p8_restore_prefix<M, T>(
    candidate: T,
    qualifies: bool,
    deferred: &[M],
    exact: impl FnMut(&M) -> Option<T>,
) -> T {
    if qualifies {
        deferred.iter().find_map(exact).unwrap_or(candidate)
    } else {
        candidate
    }
}

/// A map put off until a later one certifies ([`p8_restore_prefix`]).
enum Deferred {
    /// The dihedral map of the domains (axes swapped, `u` turned, `v` turned), not built: its
    /// corners or points were enclosed apart, which needs no exact map.
    Dihedral([bool; 3]),
    /// Any other, and a dihedral map its corners and points let through.
    Map(Box<ExactAffineMap>),
}

/// The pin's `certify_bspline_coincidence_inner` as `base_coincidence_check` calls it (the
/// structural shortcut allowed, `p8_whole_surface` given): Stage 0, the box disproof,
/// Stage 1 and Stage 2 (the sub-patch maps [`propose::propose_subpatch_maps`] proposes, read
/// off `surfaces`' floating pieces).
fn certify(
    surfaces: [&NurbsSurface<3>; 2],
    a: &RawNet,
    b: &RawNet,
    whole_surface: bool,
    work: &mut Work,
) -> Option<Coincidence> {
    // Stage 0: Instant exact structural match directly on raw B-spline control nets (zero Boehm
    // decomposition; handles clones, dihedral orientations, affine knot remaps, and arbitrary
    // positive weight gauges including `2^+-600`).
    if let Some(cert) = exact_structural_full_coincidence(a, b) {
        return Some(cert);
    }

    // Fast bounding-box disprove when Euclidean bounds are finite. The pin bounds its
    // floating Bézier pieces; here the control net's own box (the surface lies in the hull of
    // its points, the weights positive), as wide or wider: it disproves no pair the pin's
    // does not.
    if let (Some((box_a, mag_a)), Some((box_b, mag_b))) = (a.bounds(), b.bounds()) {
        let mag = mag_a.max(mag_b);
        let pad = 1024.0 * f64::EPSILON * mag.max(1.0);
        if boxes_disjoint(&box_a, &box_b, pad) {
            return None;
        }
    }

    let dom_a_ex = a.domain.each_ref().map(|&x| exact(x));
    let dom_b_ex = b.domain.each_ref().map(|&x| exact(x));
    let [Some(a0), Some(a1), Some(a2), Some(a3)] = dom_a_ex else {
        return None;
    };
    let [Some(b0), Some(b1), Some(b2), Some(b3)] = dom_b_ex else {
        return None;
    };
    let dom_a_ex = [a0, a1, a2, a3];
    let dom_b_ex = [b0, b1, b2, b3];

    // Lazily constructed exact `ExactNet`s (only built if at least one candidate survives the
    // fast disprove filters).
    let mut exact_pair: Option<(ExactNet, ExactNet)> = None;
    // The pin's grid disproof (`fp_map_definitely_not_identical`), its witnesses enclosed
    // from the raw nets ([`raw_map_grid_disproved`]): a map on which no cell can be
    // identical is skipped before the exact pieces are built (PF4645).
    let tol = a.bounds().zip(b.bounds()).map(|((_, ma), (_, mb))| {
        let mag = ma.max(mb).max(1.0);
        1e-6 * mag + 1024.0 * f64::EPSILON * mag
    });
    let mut exact_cert = |cand: &ExactAffineMap| -> Option<Coincidence> {
        if exact_pair.is_none() {
            // A map that pairs no area of the two pairs no cell, whatever the nets: read off the
            // domains, before the pieces. Two pieces of one wall cut across its length keep its
            // knots, so the identity takes one's end to the other's start (PF6371: a sweep of 16
            // walls in 3 pieces, less its hole, built 119 pairs of nets for such maps alone).
            exact_overlap(&dom_a_ex, &cand.pullback_rect(&dom_b_ex)?)?;
            // Decomposing the nets exactly is exact work too: one unit per piece, before it.
            work.charge(a.pieces().checked_add(b.pieces())?)?;
            let ex_a = ExactNet::from_raw(a)?;
            let ex_b = ExactNet::from_raw(b)?;
            exact_pair = Some((ex_a, ex_b));
        }
        let (ex_a, ex_b) = exact_pair.as_ref()?;
        exact_certify_with_map((a, b), ex_a, ex_b, cand, tol, work)
    };
    let grid_disproves =
        |cand: &ExactAffineMap| tol.is_some_and(|tol| raw_map_grid_disproved(a, b, cand, tol));
    let corner_intervals =
        clamped_corner_intervals(a, a.domain).zip(clamped_corner_intervals(b, b.domain));
    let dihedral = |[swap_uv, flip_u, flip_v]: [bool; 3]| {
        ExactAffineMap::dihedral_domain(&dom_a_ex, &dom_b_ex, swap_uv, flip_u, flip_v)
    };
    // Whether enclosures at the corners or at a few points exclude full identity under a
    // dihedral map (not partial identity, so the map is deferred). perf: asked before the map is
    // built exactly, which the pin does first: unlike nets build none of the eight.
    let dihedral_apart = |[swap, fu, fv]: [bool; 3]| {
        corner_intervals
            .as_ref()
            .is_some_and(|(ca, cb)| dihedral_corner_mismatch(ca, cb, swap, fu, fv))
            || raw_dihedral_fp_mismatch(a, b, swap, fu, fv)
    };
    let mut deferred = Vec::new();
    let mut try_exact = |cand: &ExactAffineMap, deferred: &mut Vec<Deferred>| {
        // Points of the two nets apart under the map exclude full identity: the map is
        // deferred. perf: enclosures are asked first ([`raw_map_probes_apart`]) and exact points
        // only where they meet, where the pin asks its exact points first; either defers the
        // map, so the order changes no answer.
        if raw_map_probes_apart(a, b, cand)
            || raw_map_has_point_mismatch(a, b, cand, &dom_a_ex, &dom_b_ex) == Some(true)
        {
            deferred.push(Deferred::Map(Box::new(cand.clone())));
            return None;
        }
        // The pin disproves on the grid before the points; here after them, a deferred map
        // disproved on the grid if it is read again: the same maps skipped in the same order,
        // the grid walked only for a map about to reach the exact pieces (perf).
        if grid_disproves(cand) {
            return None;
        }
        let cert = exact_cert(cand)?;
        let full = cert.qualifies(whole_surface);
        // Restore the original order if a later full match would otherwise hide an earlier
        // partial one.
        Some(p8_restore_prefix(cert, full, deferred, |previous| {
            let built;
            let previous = match previous {
                Deferred::Map(m) => m,
                Deferred::Dihedral(turns) => {
                    built = dihedral(*turns)?;
                    &built
                }
            };
            if grid_disproves(previous) {
                return None;
            }
            exact_cert(previous)
        }))
    };

    // Stage 1: Direct exact affine candidates in `Rational` (zero numerical inversion). The
    // eight dihedral maps differ from one another by the swap or by a slope's sign.
    let turns = [false, true].into_iter().flat_map(|swap| {
        [false, true]
            .into_iter()
            .flat_map(move |fu| [false, true].map(|fv| [swap, fu, fv]))
    });
    for t in turns.clone() {
        if dihedral_apart(t) {
            deferred.push(Deferred::Dihedral(t));
        } else if let Some(m) = dihedral(t)
            && let Some(cert) = try_exact(&m, &mut deferred)
        {
            return Some(cert);
        }
    }
    let mut seen_exact: Vec<ExactAffineMap> = Vec::new();
    for swap_uv in [false, true] {
        let [b0, b1, b2, b3] = b.domain;
        let onto = if swap_uv { [b2, b3, b0, b1] } else { b.domain };
        // One domain on both sides: the identity is a dihedral map, tried above.
        if a.domain != onto {
            let m = ExactAffineMap::identity(swap_uv);
            if let Some(cert) = try_exact(&m, &mut deferred) {
                return Some(cert);
            }
            seen_exact.push(m);
        }
    }

    // Stage 2: affine sub-patch candidates proposed by normal-cone-filtered Gauss-Newton and
    // the Jacobians (propose only: every candidate still passes the exact check). The pin
    // bounds its floating pieces before Stage 1 and runs Stage 2 only where they all have
    // finite boxes, with their magnitude and pad; their boxes apart disprove the pair (the
    // net's boxes above are as wide or wider).
    let [sa, sb] = surfaces;
    let pa = propose::Pieces::of(sa, a.domain)?;
    let pb = propose::Pieces::of(sb, b.domain)?;
    let ((box_a, mag_a), (box_b, mag_b)) = (pa.bounds(), pb.bounds());
    let mag = mag_a.max(mag_b);
    let pad = 1024.0 * f64::EPSILON * mag.max(1.0);
    if boxes_disjoint(&box_a, &box_b, pad) {
        return None;
    }
    let proposed = propose::propose_subpatch_maps(&pa, &pb, mag, pad);
    if !proposed.is_empty() {
        seen_exact.extend(turns.filter_map(dihedral));
    }
    for map_fp in proposed {
        for m_ex in [
            propose::rationalized_map(&map_fp),
            propose::exact_map(&map_fp),
        ]
        .into_iter()
        .flatten()
        {
            if !seen_exact.contains(&m_ex) {
                seen_exact.push(m_ex.clone());
                if let Some(cert) = try_exact(&m_ex, &mut deferred) {
                    return Some(cert);
                }
            }
        }
    }
    None
}

struct BernRatio {
    /// The ratio rounded once (read by Stage 2's normal-cone filter).
    nearest: f64,
    bound: Ivl,
}

/// Bernstein product ratios with integer casts and division each enclosed.
fn bern_product_ratios(p1: usize, p2: usize) -> Option<Vec<BernRatio>> {
    let total = p1.checked_add(p2)?;
    if total > 2 * MAX_PATCH_DEGREE {
        return None;
    }
    let rows = pascal_u128(total)?;
    let r1 = rows.get(p1)?;
    let r2 = rows.get(p2)?;
    let rt = rows.get(total)?;
    let mut out = Vec::new();
    for i in 0..=p1 {
        let c1 = *r1.get(i)?;
        for m in 0..=p2 {
            let c2 = *r2.get(m)?;
            let ct = *rt.get(i + m)?;
            let num = c1.checked_mul(c2)?;
            #[allow(clippy::cast_precision_loss)]
            let to_f64 = |n: u128| {
                let f = n as f64;
                let bound = if n <= 1 << 53 {
                    Ivl::from(f)
                } else {
                    Ivl::outward_ulp(f, f)
                };
                (f, bound)
            };
            let (numerator, num_bound) = to_f64(num);
            let (denominator, den_bound) = to_f64(ct);
            out.push(BernRatio {
                nearest: numerator / denominator,
                bound: num_bound.div_ulp(den_bound),
            });
        }
    }
    Some(out)
}

/// Pascal's triangle in `u128` up to row `max_n`.
fn pascal_u128(max_n: usize) -> Option<Vec<Vec<u128>>> {
    let mut rows: Vec<Vec<u128>> = Vec::new();
    for n in 0..=max_n {
        let mut row = Vec::new();
        for k in 0..=n {
            if k == 0 || k == n {
                row.push(1);
            } else {
                let prev = rows.get(n - 1)?;
                let sum = prev.get(k - 1)?.checked_add(*prev.get(k)?)?;
                row.push(sum);
            }
        }
        rows.push(row);
    }
    Some(rows)
}

fn eval_bez_cell(
    du: usize,
    dv: usize,
    poles: &[[f64; 4]],
    s: f64,
    t: f64,
) -> Option<([f64; 3], [f64; 3], [f64; 3])> {
    let (bu, dbu) = bernstein_and_deriv(du, s)?;
    let (bv, dbv) = bernstein_and_deriv(dv, t)?;
    let mut h = [0.0_f64; 4];
    let mut hs = [0.0_f64; 4];
    let mut ht = [0.0_f64; 4];
    for i in 0..=du {
        let bi = *bu.get(i)?;
        let dbi = *dbu.get(i)?;
        for j in 0..=dv {
            let bj = *bv.get(j)?;
            let dbj = *dbv.get(j)?;
            let c = *poles.get(i * (dv + 1) + j)?;
            let w0 = bi * bj;
            let ws = dbi * bj;
            let wt = bi * dbj;
            for ((hc, (hsc, htc)), &cc) in
                h.iter_mut().zip(hs.iter_mut().zip(ht.iter_mut())).zip(&c)
            {
                *hc += w0 * cc;
                *hsc += ws * cc;
                *htc += wt * cc;
            }
        }
    }
    if !(h[3].is_finite() && h[3] > 0.0) {
        return None;
    }
    let inv_w = 1.0 / h[3];
    let p = [h[0] * inv_w, h[1] * inv_w, h[2] * inv_w];
    let ds = [
        (hs[0] - p[0] * hs[3]) * inv_w,
        (hs[1] - p[1] * hs[3]) * inv_w,
        (hs[2] - p[2] * hs[3]) * inv_w,
    ];
    let dt = [
        (ht[0] - p[0] * ht[3]) * inv_w,
        (ht[1] - p[1] * ht[3]) * inv_w,
        (ht[2] - p[2] * ht[3]) * inv_w,
    ];
    Some((p, ds, dt))
}

/// Bernstein basis values and derivatives of degree `n` at `t`.
fn bernstein_and_deriv(n: usize, t: f64) -> Option<(Vec<f64>, Vec<f64>)> {
    let mut b = vec![0.0_f64; n + 1];
    let mut db = vec![0.0_f64; n + 1];
    *b.first_mut()? = 1.0;
    let s = 1.0 - t;
    for k in 1..=n {
        if k == n {
            let mut left = 0.0;
            for (i, d) in db.iter_mut().enumerate() {
                let right = if i < n {
                    b.get(i).copied().unwrap_or(0.0)
                } else {
                    0.0
                };
                #[allow(clippy::cast_precision_loss)]
                {
                    *d = (n as f64) * (left - right);
                }
                left = right;
            }
        }
        let mut saved = 0.0;
        for o in b.iter_mut().take(k) {
            let temp = *o;
            *o = saved + s * temp;
            saved = t * temp;
        }
        *b.get_mut(k)? = saved;
    }
    Some((b, db))
}

fn boxes_disjoint(a: &[f64; 6], b: &[f64; 6], pad: f64) -> bool {
    a[3] + pad < b[0]
        || b[3] + pad < a[0]
        || a[4] + pad < b[1]
        || b[4] + pad < a[1]
        || a[5] + pad < b[2]
        || b[5] + pad < a[2]
}

fn scale3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm3(a: [f64; 3]) -> f64 {
    let m = a[0].abs().max(a[1].abs()).max(a[2].abs());
    if !(m > 0.0 && m.is_finite()) {
        return m;
    }
    let (x, y, z) = (a[0] / m, a[1] / m, a[2] / m);
    m * (x * x + y * y + z * z).sqrt()
}

mod propose;
mod proximity;

pub use proximity::{MAX_REFINED_POINTS, within_tolerance, within_tolerance_over};

#[cfg(test)]
mod tests;
