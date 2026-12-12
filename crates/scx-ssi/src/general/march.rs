// Written for solidcorex. Apache-2.0.
//! The march (research 73 §4.5, rows SM7 and SM8): NURBS against NURBS, from the survey's
//! seeds and nodes to certified [`Branch`]es.
//!
//! # The step
//!
//! From a point `x` of the intersection (the middle of `S_A(u, v)` and `S_B(s, t)`), the
//! predictor moves `h` along the tangent `T = n_A x n_B / |n_A x n_B|`. The corrector is
//! Newton on the four unknowns `(u, v, s, t)` of
//!
//! ```text
//! S_A(u, v) - S_B(s, t) = 0,    (m - x0) . T = 0,
//! ```
//!
//! `m` the middle of the two points and `x0 = x + h T`: the plane across the curve at the
//! step. It is converged when the gap `|S_A - S_B|` is within a quarter of the coincidence
//! times `sin(angle(n_A, n_B))` (the conditioning bound: the point is then within a quarter
//! of the coincidence of the curve) or within the rounding of the points' size, and the plane
//! within a quarter of the coincidence. It iterates while each correction is at most half the
//! last after the first two, with no fixed count: a correction that stops contracting fails
//! the step.
//!
//! `h` is the least of three analytic bounds at `x` (73 §4.5, §24), from the curve's
//! curvature `kappa`: the normal curvatures `k_A`, `k_B` of the two surfaces along `T` give
//! the curvature vector `k = a n_A + b n_B` with `k . n_A = k_A`, `k . n_B = k_B`:
//!
//! 1. turn: `h kappa <= THETA_MAX`;
//! 2. the Hermite span's deviation: `kappa^3 h^4 / 384 <= FIT tol`, an eighth of the
//!    coincidence (a cubic Hermite span through two points of a circle with their tangents
//!    leaves it by about that; the step is the span, and the room left is the residual
//!    enclosure's overestimate, so fewer spans are split);
//! 3. a tenth of the extents' size (a plane against a plane has no curvature to bound it);
//!
//! and at most twice the last step taken. A step is rejected and halved when the corrector
//! fails, when it travels less than a quarter or more than twice `h`, when the tangent
//! turns by more than `2 THETA_MAX`, or when a seed lies beside its span, nearer than a 64th
//! of the chord but not on it (below): the span is off the curve by more than its bound
//! allowed, and would pass the seed; below the resolution the march is
//! [`SsiError::Stalled`] there. One unit of the budget is charged per step tried, and the
//! stop polled after it.
//!
//! The march is bounded as the pin bounds its traces, whatever the budget: a walk takes at
//! most [`MAX_WALK_STEPS`] steps (the pin's `MAX_TRACE_POINTS`) and the march tries at most
//! [`MAX_MARCH_TRIES`] steps over all its walks (the pin's `MAX_START_LOOP_TRACE_STEPS`);
//! past either it is `Stalled` where it got to. A walk moved across a seam that leaves by
//! the same seam again at once, short of a quarter step, has run into a pole on the seam
//! (the tangent's uv velocity points out of the extent on both sides): it is `Stalled`
//! there, as the pin's trace ends at a singular point, rather than hop from side to side.
//!
//! # Where an arc ends (linking by identity)
//!
//! Every curve of the intersection within the extents meets a seed (73 §4.4): it ends on the
//! extents' rim at a seed, or crosses a piece edge or a ray at one. The seeds are the
//! survey's, in its order, kept once (`Seed::same_as`). Each step's span (the cubic Hermite
//! of its ends' points and tangents, the output's span) is matched against them: a seed
//! within four times the coincidence of the span, with its uv between the step's ends on
//! both surfaces, is on it and is used (a seed is never a vertex). An arc ends
//!
//! - at the extents' rim: the step whose prediction leaves an extent is solved on that edge
//!   (the fourth equation fixing the coordinate) and must meet a seed there, or the march is
//!   `Stalled` (it has left the curve it was on). A curve the answer already holds along the
//!   rim ([`Along`], a stretch of one patch's side on the other) is as certain as a seed: an
//!   exit within four coincidences of it, at its own parameters on both surfaces, ends there
//!   at a [`NodeKind::Stretch`] node, where the caller splits the stretch. A step whose
//!   predicted exit already lies on such a curve ends at its touch, not solved on the edge
//!   (`March::along_exit`, PF3008): the rim is all intersection there, so the edge solve
//!   fixes no point of it;
//! - at a periodic seam (an extent edge whose two sides are one curve of points): the arc is
//!   cut at a [`NodeKind::Seam`] node and continues from the other side;
//! - at a node ([`CriticalKind::Node`](super::CriticalKind::Node)): when the node is within
//!   two steps ahead, a step halfway to it if it is farther than one, then one span to it,
//!   the seeds on that span used as a step's are;
//! - at its start seed: a closed loop.
//!
//! A used seed met again (other than the one just passed and the start) is a curve traced
//! twice: `Stalled` there, never a duplicate branch.
//!
//! # The order
//!
//! Arcs leave each node along the four null directions of the relative form (the difference
//! of the two second fundamental forms in the common tangent plane: two crossing branches),
//! node by node; then each unused rim seed, inward (a seed whose curve only grazes a corner,
//! entering one extent and leaving another within the coincidence, is no arc: it is the
//! answer's touch there, row PF1073); then each unused seed left, which is on a
//! closed loop (or, if the march from it reaches an end, on an arc marched both ways and
//! joined). Each branch is oriented along `n_A x n_B` at its middle chord.
//!
//! # The answer
//!
//! A branch is a C1 cubic B-spline, and each pcurve is one on the same knot vector: per span
//! the cubic Hermite of its ends' points with their tangents (the 3D curve's the unit `T`,
//! each pcurve's the uv velocity of `T`), on a parameter of the span's length estimated
//! from its chord and turn (`span_length`), every inner knot twice. On a knot line across
//! which a NURBS surface is only continuous (the knot's multiplicity is its degree) the
//! curve may turn: a vertex there takes each span's tangent from the piece that span lies
//! on, and keeps a triple knot where they differ (C0). Where a pcurve's span
//! would leave its extent, or cross a knot line its ends do not straddle where the surface
//! is less than three times differentiable, its ends' velocity components on that axis are
//! cut by Fritsch-Carlson's rule, so it is monotone between them there. A closed branch
//! ends at its first vertex again; where that vertex is on a periodic seam, on the seam's
//! side nearer the last one, so no pcurve span crosses the whole period.
//!
//! Every span is then proved (`certify`, 73 §24):
//!
//! - its residual on each surface, `e(t) = S(p(t)) - c(t)`: the Hermite interpolant of the
//!   ends' `e` and `e'` (enclosed at the points) is at most `max |e_i| + 4 delta (|e_0'| +
//!   |e_1'|) / 27`, and the rest at most `delta^4 / 384 sup |e''''|`, `e''''` the
//!   composition's fourth derivative enclosed from the surface's partials to order four
//!   over the span's uv box and the pcurve's Bézier derivatives (where a knot line inside
//!   the box leaves the surface less than three times differentiable, the order-two form
//!   `delta^2 / 8 (sup |e''| + sup |H''|)`); a knot line the ends straddle is first cut by a
//!   vertex solved on it;
//! - its distance to the intersection: a parametric Krawczyk test on the four offsets of
//!   the pcurves' points, `S_A - S_B = 0` and `n . ((S_A + S_B) / 2 - c(t)) = 0` (`n` the
//!   chord's direction, or the ends' tangents' where the chord is too short to have one),
//!   from the residuals and the Jacobian enclosed over the uv boxes widened by the test's
//!   radius: when it closes, each `c(t)` has a unique intersection point on its plane
//!   within the residual plus the Jacobian times the radius.
//!
//! A span whose residual exceeds the coincidence, or whose distance exceeds four of them,
//! is split at a vertex solved on the plane across its middle; below the resolution, one
//! with no bound at all is [`SsiError::Uncertified`]. Beside a crossing node the normals
//! agree, so the bound loosens there: the vertices' own coincidence over the angle between
//! the surfaces, which no split shrinks, and at the node the test fails. A span split six
//! times keeps the looser bound the test still proves, or else the node's own bound plus
//! the span's reach from it (always so for a span ending at a node): once within a quarter
//! of a thousand coincidences (or the rounding's square root at the points' size), or
//! within the reach of a touch, the square root of the coincidence times the points' size,
//! once the span is no longer than its distance to the node (no split halves the bound;
//! where the test ran, after one more split, whose halves it may close on) or the
//! resolution stops splitting it, or within twice the node's error, where a gap between the
//! surfaces within the coincidence leaves no point of the curve to split at.
//! Where the caller gives an aim, a span beside a node whose bound by the node is past it is
//! split on until the resolution or the corrector stops it, and the bound of the spans with
//! no node end is kept with balls about the nodes that hold the others
//! ([`Away`](super::Away), row PF2451): a crossing is then bounded tightly up to a ball
//! about its node of a few resolutions.
//! One unit of the budget is charged per refinement pass, per span tested and per vertex
//! solved; a knot cut that adds no vertex is taken at most once per end and line family of
//! a span (row PF3168), so no pass repeats a cut that adds nothing forever. The
//! [`Certificate`] holds the greatest bounds, plus the rounding of the points' size.
//!
//! # Through traced points
//!
//! [`through`] writes and proves a branch through points another trace found (the field
//! path's, row PF968), in place of a walk: from the first point, the next kept is the
//! farthest within the step bound at the last kept one along the points' chords; each is
//! solved onto both surfaces on the plane across the points' chord there, and may move by
//! at most eight coincidences. An open arc's ends are the traced points themselves, as the
//! cubic keeps them: the edges and vertices they meet were placed there. Each span's
//! Hermite arc is then measured against the curve at its thirds, solved there on the planes
//! across it to the step's share of the coincidence ([`FIT`]), and cut at them while it is
//! off by more and cutting still brings it nearer (row PF1170 c): the step bound reads the curvature at one end only, and where
//! it grows along the span the arc stood several times that share off the curve. The vertices
//! are then proved as the march's own are. A point that will not solve or a span that will
//! not prove gives no branch.

use std::sync::Arc;

use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::loops::{Critical, Seed};
use super::net::up;
use super::touch_end::{self, Arm, Clear, Corner, Hairpin, TouchEnd};
use super::traced::{Branch, Certificate, End, Ends, Node, NodeKind, OnSurface, Rim, Touch};
use crate::error::SsiError;

mod certify;

/// The largest turn of the tangent over one step (radians), as the pin's (`max_turn`).
const THETA_MAX: f64 = 0.06;

/// `cos(2 THETA_MAX)`: a step whose tangent turns by more is rejected.
const COS_TURN: f64 = 0.992_808_635_853_866_3;

/// The extents' size over this is the longest step.
const LONGEST: f64 = 10.0;

/// The fraction of the coincidence a step's Hermite span is sized for: its deviation is
/// about `kappa^3 h^4 / 384` (module docs).
const FIT: f64 = 0.125;

/// A traced point [`through`] solves may move by this many coincidences: the trace's own
/// bound on a point (its sag at a seam cut) is within the bar, eight of them.
const THROUGH_MOVE: f64 = 8.0;

/// The work [`through`] may spend: this many units a traced point, plus [`THROUGH_BASE`].
const THROUGH_WORK: u64 = 2;
/// See [`THROUGH_WORK`].
const THROUGH_BASE: u64 = 64;

/// A seed within this many coincidences of a step's span is on it.
pub(super) const NEAR: f64 = 4.0;

/// The steps to either side of an exit on a stretch over which the point where the surfaces
/// touch is bracketed ([`March::stretch_touch`]): the step's length in as many parts.
const TOUCH_SCAN: u32 = 16;

/// The most steps one walk takes, as the pin's trace (`MAX_TRACE_POINTS`: upstream fails a
/// trace on its 5000th point, "the tolerance is too small or a surface is poorly defined").
/// A walk past it is [`SsiError::Stalled`] where it got to.
const MAX_WALK_STEPS: usize = 5000;

/// The most steps the march tries over all its walks, as the pin bounds the traces of one
/// start-point loop together (`MAX_START_LOOP_TRACE_STEPS`, HANG-52: 95 times the most it
/// measured over its SSI corpus). A march past it is [`SsiError::Stalled`] where it got to.
const MAX_MARCH_TRIES: u64 = 50_000;

/// The march's answer: branches and the nodes their ends name.
pub(crate) struct Marched {
    pub branches: Vec<Branch>,
    pub nodes: Vec<Node>,
    /// The rim seeds whose curve only grazes a corner: the one point of it within the
    /// extents, in the caller's order of the surfaces.
    pub grazed: Vec<Touch>,
    /// What the answer owes: [`Owed::KnotRayStrand`] where the walk went on past a crossing
    /// corner across a wedge whose hairpin is sampled ([`Hairpin::Sampled`], row PF2533).
    pub owed: Option<Owed>,
}

impl Marched {
    /// Whether the march reached touch end `t`: a node of its branches lies within the
    /// end's reach, as an arc arriving there makes one ([`March::touch_vert`]).
    pub(crate) fn reaches(&self, t: &TouchEnd) -> bool {
        self.nodes
            .iter()
            .any(|n| (n.point - t.point).length() <= NEAR * t.err)
    }
}

/// Which way a curve leaves a rim seed into the extents ([`March::inward`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Way {
    /// Along this sign of `n_A x n_B`.
    In(f64),
    /// Neither: the curve enters one extent and leaves another within the coincidence, so
    /// the seed is its one point within both (a grazed corner).
    Corner,
    /// No edge the seed is on decides it.
    Undecided,
}

/// One surface as the march reads it.
struct Side<'a> {
    s: &'a Surface,
    /// The surface's NURBS form, for the certificate's enclosures.
    n: Option<Arc<NurbsSurface<3>>>,
    e: Extent2d,
    /// Whether the extent's `u` (then `v`) edges are one curve of points: a periodic seam.
    seam: [bool; 2],
}

impl<'a> Side<'a> {
    fn new(s: &'a Surface, e: &Extent2d, tol: f64) -> Self {
        Self {
            s,
            n: certify::nurbs(s, e),
            e: *e,
            seam: [seam(s, e, 0, tol), seam(s, e, 1, tol)],
        }
    }

    fn lo(&self, axis: usize) -> f64 {
        if axis == 0 {
            self.e.x_min()
        } else {
            self.e.y_min()
        }
    }

    fn hi(&self, axis: usize) -> f64 {
        if axis == 0 {
            self.e.x_max()
        } else {
            self.e.y_max()
        }
    }

    /// The second-order jet at `uv`, from the span inside the extent at its upper ends.
    fn eval(&self, uv: Point2) -> Option<Eval> {
        self.eval_from(uv, self.sides_at(uv))
    }

    /// The pieces [`Self::eval`] reads at `uv`: the one above on each axis, inside the
    /// extent at its upper ends.
    fn sides_at(&self, uv: Point2) -> [Approach; 2] {
        [
            if uv.x >= self.e.x_max() {
                Approach::Below
            } else {
                Approach::Above
            },
            if uv.y >= self.e.y_max() {
                Approach::Below
            } else {
                Approach::Above
            },
        ]
    }

    /// The second-order jet at `uv`, from the pieces `side` names on each axis.
    fn eval_from(&self, uv: Point2, side: [Approach; 2]) -> Option<Eval> {
        let j = self.s.jet::<2>(uv, side);
        let e = Eval {
            p: j.point().to_point(),
            su: j.get(1, 0)?,
            sv: j.get(0, 1)?,
            suu: j.get(2, 0)?,
            suv: j.get(1, 1)?,
            svv: j.get(0, 2)?,
        };
        let ok = e.p.is_finite()
            && [e.su, e.sv, e.suu, e.suv, e.svv]
                .iter()
                .all(|v| v.is_finite());
        ok.then_some(e)
    }
}

/// Whether the extent's two edges across `axis` are one curve of points within `tol`.
fn seam(s: &Surface, e: &Extent2d, axis: usize, tol: f64) -> bool {
    (0..=4).all(|i| {
        let f = f64::from(i) / 4.0;
        let (lo, hi) = if axis == 0 {
            let v = e.y_min() + (e.y_max() - e.y_min()) * f;
            (Point2::new(e.x_min(), v), Point2::new(e.x_max(), v))
        } else {
            let u = e.x_min() + (e.x_max() - e.x_min()) * f;
            (Point2::new(u, e.y_min()), Point2::new(u, e.y_max()))
        };
        (s.point(lo) - s.point(hi)).length() <= tol
    })
}

#[derive(Clone, Copy, Debug)]
struct Eval {
    p: Point3,
    su: Vec3,
    sv: Vec3,
    suu: Vec3,
    suv: Vec3,
    svv: Vec3,
}

impl Eval {
    /// The uv velocity of the unit tangent `t` (least squares on `[S_u S_v]`).
    fn velocity(&self, t: Vec3) -> Option<Vec2> {
        let (a, b, c) = (
            self.su.dot(self.su),
            self.su.dot(self.sv),
            self.sv.dot(self.sv),
        );
        let (r, s) = (self.su.dot(t), self.sv.dot(t));
        let det = a * c - b * b;
        (det > 0.0 && det.is_finite())
            .then(|| Vec2::new((c * r - b * s) / det, (a * s - b * r) / det))
    }

    /// The second derivative along the uv direction `w`.
    fn second(&self, w: Vec2) -> Vec3 {
        self.suu * (w.x * w.x) + self.suv * (2.0 * w.x * w.y) + self.svv * (w.y * w.y)
    }

    fn normal(&self) -> Option<Vec3> {
        self.su.cross(self.sv).normalized().map(Vec3::from)
    }
}

/// A point of the intersection: the two surfaces' uv and jets.
#[derive(Clone, Copy, Debug)]
struct State {
    uv: [Point2; 2],
    j: [Eval; 2],
    /// The middle of the two points.
    p: Point3,
    /// `|S_A - S_B|`.
    gap: f64,
}

impl State {
    fn new(uv: [Point2; 2], j: &[Eval; 2]) -> Self {
        let [ja, jb] = *j;
        Self {
            uv,
            j: *j,
            p: ja.p.midpoint(jb.p),
            gap: (ja.p - jb.p).length(),
        }
    }
}

/// The curve's local frame at a [`State`].
#[derive(Clone, Copy, Debug)]
struct Frame {
    /// `n_A x n_B`, unit.
    t: Vec3,
    /// The curvature.
    kappa: f64,
    /// The uv velocities of `t`.
    vel: [Vec2; 2],
}

fn frame(st: &State) -> Option<Frame> {
    let [ja, jb] = st.j;
    let (na, nb) = (ja.normal()?, jb.normal()?);
    let c = na.cross(nb);
    let sin = c.length();
    if sin.partial_cmp(&1e-12) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let t = c * (1.0 / sin);
    let (va, vb) = (ja.velocity(t)?, jb.velocity(t)?);
    let (ka, kb) = (na.dot(ja.second(va)), nb.dot(jb.second(vb)));
    // |k|^2 = (a + b)^2 (1 + c) / 2 + (a - b)^2 (1 - c) / 2 with a + b = (k_A + k_B) / (1 + c)
    // and a - b = (k_A - k_B) (1 + c) / sin^2: no cancellation as the normals close up
    // near a node (`n_B` taken as `-n_B` when they point apart).
    let (kb, cos) = if na.dot(nb) < 0.0 {
        (-kb, -na.dot(nb))
    } else {
        (kb, na.dot(nb))
    };
    let (sum, diff) = (ka + kb, ka - kb);
    let k2 = sum * sum / (2.0 * (1.0 + cos)) + diff * diff * (1.0 + cos) / (2.0 * sin * sin);
    let kappa = k2.max(0.0).sqrt();
    kappa.is_finite().then_some(Frame {
        t,
        kappa,
        vel: [va, vb],
    })
}

/// The uv accelerations along the curve at `st` (per unit length squared), one per surface:
/// the curvature vector `C''` lies in the normal plane, with `C'' . n_A = k_A` and
/// `C'' . n_B = k_B` (each surface's normal curvature along `t`), so
/// `C'' = ((k_A - c k_B) n_A + (k_B - c k_A) n_B) / s^2` for `c = n_A . n_B` and
/// `s^2 = 1 - c^2`; on each surface `S_u u'' + S_v v'' = C'' - S''(w)`, solved as the
/// velocity is (least squares on `[S_u S_v]`).
fn uv_accel(st: &State, fr: &Frame) -> Option<[Vec2; 2]> {
    let [ja, jb] = st.j;
    let (na, nb) = (ja.normal()?, jb.normal()?);
    let [va, vb] = fr.vel;
    let (ka, kb) = (na.dot(ja.second(va)), nb.dot(jb.second(vb)));
    let c = na.dot(nb);
    let s2 = na.cross(nb).length_squared();
    if s2.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let cc = na * ((ka - c * kb) / s2) + nb * ((kb - c * ka) / s2);
    let aa = ja.velocity(cc - ja.second(va))?;
    let ab = jb.velocity(cc - jb.second(vb))?;
    [aa.x, aa.y, ab.x, ab.y]
        .iter()
        .all(|x| x.is_finite())
        .then_some([aa, ab])
}

/// The corrector's fourth equation.
#[derive(Clone, Copy, Debug)]
enum Fix {
    /// `(m - x0) . n = 0`.
    Plane { x0: Point3, n: Vec3 },
    /// Coordinate `axis` of surface `k` is `at`.
    Edge { k: usize, axis: usize, at: f64 },
}

enum Corr {
    Done(Box<State>),
    /// An iterate left surface `k`'s extent across `axis`, at the edge `at`.
    Left {
        k: usize,
        axis: usize,
        at: f64,
        uv: [Point2; 2],
    },
    Failed,
}

/// `x` of the 4 x 4 system `[m | r]`, by Gaussian elimination with partial pivoting.
pub(super) fn solve4(mut m: [[f64; 5]; 4]) -> Option<[f64; 4]> {
    for c in 0..4 {
        let (pr, _) = m
            .iter()
            .enumerate()
            .skip(c)
            .map(|(r, row)| (r, row.get(c).map_or(0.0, |x| x.abs())))
            .fold(None, |best: Option<(usize, f64)>, (r, x)| match best {
                Some((_, b)) if b >= x => best,
                _ => Some((r, x)),
            })?;
        m.swap(c, pr);
        let (top, rest) = m.split_at_mut(c + 1);
        let piv = top.last()?;
        let p = *piv.get(c)?;
        if !(p.abs() > 0.0 && p.is_finite()) {
            return None;
        }
        for row in rest.iter_mut() {
            let f = *row.get(c)? / p;
            for (x, y) in row.iter_mut().zip(piv.iter()) {
                *x -= f * y;
            }
        }
    }
    let mut x = [0.0; 4];
    for c in (0..4).rev() {
        let row = m.get(c)?;
        let mut s = *row.get(4)?;
        for (j, xj) in x.iter().enumerate().skip(c + 1) {
            s -= row.get(j)? * xj;
        }
        *x.get_mut(c)? = s / row.get(c)?;
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

fn coord(uv: &[Point2; 2], k: usize, axis: usize) -> f64 {
    let [a, b] = uv;
    let p = if k == 0 { a } else { b };
    if axis == 0 { p.x } else { p.y }
}

fn set_coord(uv: &mut [Point2; 2], k: usize, axis: usize, x: f64) {
    let [a, b] = uv;
    let p = if k == 0 { a } else { b };
    if axis == 0 {
        p.x = x;
    } else {
        p.y = x;
    }
}

/// A vertex of an arc: a point of the intersection with its tangent, the Hermite data of
/// the output's spans either side.
#[derive(Clone, Copy, Debug)]
struct Vert {
    p: Point3,
    uv: [Point2; 2],
    /// The unit tangent, oriented along the march.
    t: Vec3,
    /// The uv velocities of `t` on each surface.
    vel: [Vec2; 2],
    /// At a crossing node: the node's distance to the intersection (`NodeRec::err`).
    node: Option<f64>,
    /// On a knot line across which a surface's first partials may jump (its knot's
    /// multiplicity is the degree): the unit tangent and uv velocities the curve arrives
    /// with, from the side the span before lies on, where they differ from `t` and `vel`
    /// (the side the span after lies on). The output keeps the vertex, a triple knot.
    arrive: Option<(Vec3, [Vec2; 2])>,
    /// Whether `t`, `vel` and `arrive` were taken from the sides of the spans either side
    /// (`certify`'s `sided`); cleared where the vertex moves.
    sided: bool,
    /// Where `certify`'s `limit` cut `vel` (and `arrive`'s velocities) for a span the vertex
    /// ends: the velocities it had before, in that `certify`'s list. A span it ends that is
    /// later cut gives them back, so the cut is decided again for the shorter spans (row
    /// PF2137: a cut kept after its span was split left a pcurve's velocity 27% short between
    /// two spans that did not need it, a kink of image radius 9.4e-5 in a trim whose exact
    /// curve has radius 1.7).
    limited: Option<CutAt>,
}

/// An index into `certify`'s list of the velocities vertices had before `limit` cut them
/// ([`Vert::limited`]); four bytes, so `Vert` keeps its size.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct CutAt(core::num::NonZeroU32);

impl CutAt {
    /// The `i`th entry; `None` past `u32::MAX - 1` entries.
    fn at(i: usize) -> Option<Self> {
        let n = u32::try_from(i).ok()?.checked_add(1)?;
        core::num::NonZeroU32::new(n).map(Self)
    }

    /// The entry's index.
    fn index(self) -> Option<usize> {
        usize::try_from(self.0.get() - 1).ok()
    }
}

impl Vert {
    /// The vertex for the march the other way.
    fn reversed(self) -> Self {
        let [a, b] = self.vel;
        match self.arrive {
            Some((t, [c, d])) => Self {
                t: -t,
                vel: [-c, -d],
                arrive: Some((-self.t, [-a, -b])),
                ..self
            },
            None => Self {
                t: -self.t,
                vel: [-a, -b],
                ..self
            },
        }
    }

    /// The vertex as the span ending at it reads it: with the tangent it arrives with.
    fn arriving(self) -> Self {
        match self.arrive {
            Some((t, vel)) => Self {
                t,
                vel,
                arrive: None,
                ..self
            },
            None => self,
        }
    }
}

/// The cubic Hermite span between two points with unit tangents, on a parameter of the arc
/// length's estimate [`span_length`], as Bézier control points over `[0, 1]`.
#[derive(Clone, Copy, Debug)]
struct Hermite {
    b: [Point3; 4],
}

/// The parameter length of the span from `p0` to `p1` with unit tangents `t0`, `t1`: the
/// chord times `1 + |t1 - t0|^2 / 24`, a circular arc's length over its chord to the fourth
/// order in the turn, so unit tangents are the curve's derivatives to that order.
pub(super) fn span_length(p0: Point3, t0: Vec3, p1: Point3, t1: Vec3) -> f64 {
    let d = t1 - t0;
    (p1 - p0).length() * (1.0 + d.dot(d) / 24.0)
}

impl Hermite {
    fn new(p0: Point3, t0: Vec3, p1: Point3, t1: Vec3) -> Self {
        let h = span_length(p0, t0, p1, t1) / 3.0;
        Self {
            b: [p0, p0 + t0 * h, p1 - t1 * h, p1],
        }
    }

    fn point(&self, s: f64) -> Point3 {
        let [b0, b1, b2, b3] = self.b;
        let r = 1.0 - s;
        let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
        let o = Point3::new(0.0, 0.0, 0.0);
        o + (b0 - o) * w[0] + (b1 - o) * w[1] + (b2 - o) * w[2] + (b3 - o) * w[3]
    }

    /// The first and second derivatives in `s`.
    fn derivs(&self, s: f64) -> (Vec3, Vec3) {
        let [b0, b1, b2, b3] = self.b;
        let (d0, d1, d2) = (b1 - b0, b2 - b1, b3 - b2);
        let r = 1.0 - s;
        let first = (d0 * (r * r) + d1 * (2.0 * r * s) + d2 * (s * s)) * 3.0;
        let second = ((d1 - d0) * r + (d2 - d1) * s) * 6.0;
        (first, second)
    }

    /// The least and greatest `x` of the control points, which bound the span's.
    fn x_range(&self) -> (f64, f64) {
        self.b
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), p| {
                (l.min(p.x), h.max(p.x))
            })
    }

    /// The parameter in `[0, 1]` of the span's point nearest `q`: from the chord's, four
    /// Newton steps on `(c - q) . c' = 0`.
    fn nearest(&self, q: Point3) -> f64 {
        let [b0, .., b3] = self.b;
        let d = b3 - b0;
        let dd = d.dot(d);
        let mut s = if dd > 0.0 {
            ((q - b0).dot(d) / dd).clamp(0.0, 1.0)
        } else {
            0.0
        };
        for _ in 0..4 {
            let (c1, c2) = self.derivs(s);
            let e = self.point(s) - q;
            let g = e.dot(c1);
            let dg = c1.dot(c1) + e.dot(c2);
            if dg > 0.0 && dg.is_finite() {
                s = (s - g / dg).clamp(0.0, 1.0);
            }
        }
        s
    }
}

/// How an arc ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Cut {
    Rim(Rim),
    Node(usize),
    /// The seed the march started from (an interior one), to be joined.
    Start,
}

struct Run {
    verts: Vec<Vert>,
    start: Cut,
    end: Cut,
}

/// A curve the answer already holds along the extents' rim: a stretch of one patch's side
/// on the other, over `over` of its parameter, with its pcurves in the march's order.
pub(super) struct Along<'c> {
    pub(super) curve: &'c Curve,
    pub(super) over: Extent1d,
    pub(super) pcurves: &'c [Curve2; 2],
}

/// A seed as the march uses it.
struct SeedRec {
    point: Point3,
    uv: [Point2; 2],
    rim: Option<Rim>,
    used: bool,
}

/// A node the survey proved: the four directions its branches leave along.
struct NodeRec {
    point: Point3,
    uv: [Point2; 2],
    slots: [(Vec3, bool); 4],
    /// The node's distance to the intersection (`Node::err`).
    err: f64,
}

/// The marcher's state across arcs.
struct March<'a, 'b> {
    sides: [Side<'a>; 2],
    tol: f64,
    res: f64,
    /// The bound the caller needs of each branch's certificate (`within` of
    /// [`super::intersect`]): a span proved only to the march's own bar but looser than this
    /// is split until it is within it, or keeps its bound where the split cannot shorten it.
    /// `None`: the march's own bar.
    aim: Option<f64>,
    hmax: f64,
    seeds: Vec<SeedRec>,
    /// Seed indices by x.
    by_x: Vec<usize>,
    nodes: Vec<NodeRec>,
    /// The nodes made on the way (seams, stretches), after the crossing nodes.
    made: Vec<Node>,
    /// The curves an exit may end on ([`Along`]).
    along: &'b [Along<'b>],
    /// The proved crossing nodes where the surfaces touch, which a branch arriving within two
    /// steps joins ([`TouchEnd`], row PF1102).
    touch: &'b [TouchEnd],
    /// The arms of each touch end that is a crossing corner of both nets, in `touch`'s
    /// order (empty for any other end): the directions its branches arrive along (row
    /// PF2546).
    arms: Vec<Vec<Arm>>,
    /// The wedges about each such end proved clear of the curve within its node bound's
    /// reach, in `touch`'s order (row PF2533): no arc joins the end across one.
    clear: Vec<Vec<Clear>>,
    /// Each such end's corner pair with its node bound's reach, in `touch`'s order (`None`
    /// for any other end): the spans beside it are bracketed there (row PF2533,
    /// [`Corner::bracket`]).
    corners: Vec<Option<(Corner<'a>, f64)>>,
    /// The walk went on past a crossing corner across a sampled hairpin (row PF2533): the
    /// answer owes [`Owed::KnotRayStrand`].
    sampled_hairpin: bool,
    budget: &'b mut Budget,
    stop: &'b Stop,
    /// The steps tried so far, against [`MAX_MARCH_TRIES`].
    tries: u64,
    /// The certificate's vertex terms (`certify::March::ends`), by the vertex's bits: a vertex
    /// is an end of the spans either side of it, at every depth they are split to.
    ends: std::collections::BTreeMap<[u64; 12], (f64, f64)>,
    /// Each side's stated gap from the surface it stands for, in the march's order (row
    /// PF2656, [`super::intersect_read`]): where given, each span the Krawczyk test proves is
    /// proved again with its residuals widened by the gaps, for
    /// [`Certificate::definitions`]. `None`: no gap stated.
    gaps: Option<[f64; 2]>,
}

impl<'a, 'b> March<'a, 'b> {
    fn new(
        surfaces: [&'a Surface; 2],
        extents: [&Extent2d; 2],
        along: &'b [Along<'b>],
        tol: f64,
        res: f64,
        aim: Option<Length>,
        budget: &'b mut Budget,
        stop: &'b Stop,
    ) -> Self {
        let [sa, sb] = surfaces;
        let [ea, eb] = extents;
        let sides = [Side::new(sa, ea, tol), Side::new(sb, eb, tol)];
        March {
            hmax: longest(&sides),
            sides,
            tol,
            res,
            aim: aim.map(Length::mm),
            seeds: Vec::new(),
            by_x: Vec::new(),
            nodes: Vec::new(),
            made: Vec::new(),
            along,
            touch: &[],
            arms: Vec::new(),
            clear: Vec::new(),
            corners: Vec::new(),
            sampled_hairpin: false,
            gaps: None,
            budget,
            stop,
            tries: 0,
            ends: std::collections::BTreeMap::new(),
        }
    }
}

/// The point of the intersection on the periodic seam line `uv` lies on (one coordinate of
/// one side at its extent's edge, exactly): solved there from `uv` as [`through`] solves an
/// arc's end on a seam (PF1528), at the coincidence `tol`. Its uv on both surfaces, its
/// point and the surfaces' gap there; `None` where `uv` is on no seam, will not solve, or
/// solves further from the traced point `p` than [`through`] lets a point move: the march's
/// own [`THROUGH_MOVE`] coincidences (a traced point's sag at a seam cut is within the bar,
/// eight of them), the limit `through` puts on a proved arc's end solved on the seam. A
/// decision rule, not a retry: the end either moves once or stays as traced.
/// Solved once for a seam node, the arcs on its two sides end at the same bits (row PF970).
#[allow(clippy::too_many_arguments)]
pub(super) fn seam_point(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    uv: [Point2; 2],
    p: Point3,
    tol: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([Point2; 2], Point3, f64)>, SsiError> {
    budget.charge(1)?;
    stop.check()?;
    let m = March::new(surfaces, extents, &[], tol, res, None, budget, stop);
    let Some(fix) = m.on_seam(&uv) else {
        return Ok(None);
    };
    Ok(match m.correct(uv, fix) {
        Corr::Done(st) if (st.p - p).length() <= THROUGH_MOVE * tol => Some((st.uv, st.p, st.gap)),
        _ => None,
    })
}

/// The branch through `pts`, points of one arc of the intersection in order (each with its
/// uv on both surfaces), as the march writes and proves its own at the coincidence `tol`
/// and resolution `res` (module docs, "Through traced points"): `None` where a point will
/// not solve or a span will not prove. `closed`: the last point is the first, and the branch
/// is a loop. Errs only when the budget or the stop cuts it.
#[allow(clippy::too_many_arguments)]
pub(super) fn through(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    pts: &[([Point2; 2], Point3)],
    closed: bool,
    tol: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Branch>, SsiError> {
    let n = pts.len();
    if n < 2 || (closed && n < 4) {
        return Ok(None);
    }
    // The proof may cost at most a few units a point (a branch that will not prove, as along
    // a crease, gives up there): the work is charged to the caller's budget either way. Where
    // the caller's remainder is the smaller, running out is the caller's: the answer must not
    // depend on how much budget was left, so it is the caller's exhaustion, not a fallback.
    let share = THROUGH_WORK * n as u64 + THROUGH_BASE;
    let cap = share.min(budget.remaining());
    let mut own = Budget::new(cap);
    let got = through_in(surfaces, extents, pts, closed, tol, res, &mut own, stop);
    budget.charge(own.used().min(cap))?;
    match got {
        Err(SsiError::Budget(_)) if cap == share => Ok(None),
        other => other,
    }
}

/// [`through`] on its own budget.
#[allow(clippy::too_many_arguments)]
fn through_in(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    pts: &[([Point2; 2], Point3)],
    closed: bool,
    tol: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Branch>, SsiError> {
    let n = pts.len();
    let mut m = March::new(surfaces, extents, &[], tol, res, None, budget, stop);
    let Some((first, mut fr)) = m.through_vert(pts, 0, closed)? else {
        return Ok(None);
    };
    let mut verts = vec![first];
    let mut i = 0;
    while i + 1 < n {
        // The farthest point within the step the curve allows at the last kept one,
        // along the points' chords; at least the next point.
        let h = m.bound(&fr);
        let mut j = i + 1;
        let mut run = pts
            .get(i)
            .zip(pts.get(j))
            .map_or(0.0, |(a, b)| (b.1 - a.1).length());
        while let (Some(a), Some(b)) = (pts.get(j), pts.get(j + 1)) {
            let d = (b.1 - a.1).length();
            if run + d > h {
                break;
            }
            run += d;
            j += 1;
        }
        // A loop's last point is its first: the branch closes it.
        if closed && j + 1 == n {
            break;
        }
        let Some((v, f)) = m.through_vert(pts, j, closed)? else {
            return Ok(None);
        };
        // The step bound reads the curvature at the last kept vertex alone; where the curve
        // bends more along the span, its Hermite arc leaves the curve by more than the step
        // was sized for. The arc is measured against the curve at its thirds and the span cut
        // there while it is off by more than that share of the coincidence (row PF1170 c).
        // perf: two corrector solves per kept span, and the cut spans' own (case-cost total
        // 1.035x; up to 5.3x on a small boolean, SD rows).
        if let Some(&last) = verts.last() {
            let Some(between) = m.through_thirds(last, v, f64::INFINITY)? else {
                return Ok(None);
            };
            verts.extend(between);
        }
        verts.push(v);
        fr = f;
        i = j;
    }
    let cut = if closed {
        Cut::Start
    } else {
        Cut::Rim(Rim::Both)
    };
    let run = Run {
        verts,
        start: cut,
        end: cut,
    };
    let b = match m.branch(run, 0, false) {
        Ok(Some(b)) => b,
        Err(e @ (SsiError::Stopped | SsiError::Budget(_))) => return Err(e),
        // The proof's refusal is handed up as `None`: the field path then writes its dense
        // cubic, scx's own fallback, and its answer owes `Owed::ScxRetry` (PF1216, tagged at
        // `field::proved`'s caller).
        Ok(None) | Err(_) => return Ok(None),
    };
    // The march orients a branch as the points are oriented; where it turned an open one
    // round (a middle chord across the normals' turn), its ends are not the points' ends.
    // The ends are told apart in both charts, not in space: a run cut at a periodic seam
    // at both ends (a closed curve the seam crosses once) starts and ends at one point,
    // each end on its own side of the seam, and in space rounding alone told them apart
    // (PF1528).
    if !closed {
        let t0 = b.curve.knots().first().copied();
        let (Some(t0), Some(a), Some(z)) = (t0, pts.first(), pts.last()) else {
            return Ok(None);
        };
        let off = |uv: &[Point2; 2]| {
            b.pcurves
                .iter()
                .zip(uv)
                .map(|(c, q)| (c.point(t0) - *q).length())
                .fold(0.0, f64::max)
        };
        if off(&a.0) > off(&z.0) {
            return Ok(None);
        }
    }
    Ok(Some(b))
}

/// The reaches of a node's bound for points of size `reach` (module docs, "The answer"):
/// `near`, a quarter of a thousand coincidences or the rounding's square root at that size,
/// and the cap, the larger of `near` and the square root of the coincidence times the size
/// (a touch's reach).
pub(super) fn node_reach(tol: f64, reach: f64) -> (f64, f64) {
    let near = (256.0 * tol).max(2.0 * gamma(64).sqrt() * reach);
    (near, near.max((tol * reach).sqrt()))
}

fn stalled(at: Point3, h: f64) -> SsiError {
    SsiError::Stalled {
        at,
        step: Length::from_mm(h.max(0.0)),
    }
}

/// Branches through `seeds` and `nodes` (in the survey's order) of `surfaces` over
/// `extents`, at the coincidence `tol` and resolution `res` (module docs). With `swap`, the
/// answer is for the operands the other way round: pcurves and rims swapped and every
/// branch reversed, from the same points, so it is the same bits either way.
pub(crate) fn march(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    seeds: &[Seed],
    nodes: &[&Critical],
    along: &[Along<'_>],
    touch: &[TouchEnd],
    tol: f64,
    res: f64,
    aim: Option<Length>,
    gaps: Option<[f64; 2]>,
    swap: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, SsiError> {
    let [sa, sb] = surfaces;
    let [ea, eb] = extents;
    let mut m = March::new([sa, sb], [ea, eb], along, tol, res, aim, budget, stop);
    m.gaps = gaps;
    m.touch = touch;
    m.arms = touch.iter().map(|t| touch_end::arms([sa, sb], t)).collect();
    // perf: per crossing-corner touch end, its lobes' first- and second-order terms over
    // pieces of at most 0.01 rad (a Hessian enclosure per held quadrant per piece).
    m.corners = touch
        .iter()
        .map(|t| touch_end::corner_of([sa, sb], t).map(|k| (k, m.touch_cap(t))))
        .collect();
    m.clear = m
        .corners
        .iter()
        .map(|k| {
            k.as_ref()
                .map_or_else(Vec::new, |(k, cap)| k.clear(*cap, m.res))
        })
        .collect();
    for s in seeds {
        // A seed within a touch end's reach is the end itself: the curve has no tangent
        // there to march along, and the branches through it arrive from the others
        // ([`March::owns`]).
        let at_touch = touch.iter().any(|t| m.owns(t, s.point));
        // A seed off its extent by rounding (a corner of a torus's two seams) is put on
        // its edge, where the walk from it starts inside (row PF1165).
        let uv = m.clamp(s.uv);
        let st = m.state(uv).ok_or_else(|| stalled(s.point, 0.0))?;
        let rim = m.seed_rim(&st);
        m.seeds.push(SeedRec {
            point: s.point,
            uv,
            rim,
            used: at_touch,
        });
    }
    let mut by_x: Vec<usize> = (0..m.seeds.len()).collect();
    by_x.sort_by(|&i, &j| {
        let x = |k: usize| m.seeds.get(k).map_or(0.0, |s| s.point.x);
        x(i).total_cmp(&x(j)).then(i.cmp(&j))
    });
    m.by_x = by_x;
    for c in nodes {
        let st = m.state(c.uv).ok_or_else(|| stalled(c.point, 0.0))?;
        let (dirs, least) = null_directions(&st).ok_or_else(|| stalled(c.point, 0.0))?;
        // The surfaces part as `gap + D(x) |x|^2 / 2` about the node, so the curve passes
        // within `sqrt(2 gap / |lambda|)` of it, `lambda` the form's eigenvalue of the
        // other sign: at most the least in size. A gap within the rounding of the points
        // is no gap: an exact crossing, through the node.
        let reach = st.j[0].p.max_dimension().max(st.j[1].p.max_dimension());
        let gap = (st.gap - 64.0 * 16.0 * f64::EPSILON * reach).max(0.0);
        let off = (2.0 * gap / least).sqrt();
        // A node within a touch end's reach is that end: no arc leaves it (the curve has
        // no direction to step along there), and the branches through it arrive from the
        // seeds (row PF1102).
        let at_touch = touch
            .iter()
            .any(|t| (t.point - c.point).length() <= NEAR * t.err);
        m.nodes.push(NodeRec {
            point: c.point,
            uv: c.uv,
            slots: dirs.map(|d| (d, at_touch)),
            err: if off.is_finite() {
                m.tol.max(up(1.01 * off))
            } else {
                f64::INFINITY
            },
        });
    }
    let mut runs = Vec::new();
    // Arcs from the nodes, slot by slot.
    for n in 0..m.nodes.len() {
        for slot in 0..4 {
            let Some(&(d, used)) = m.nodes.get(n).and_then(|r| r.slots.get(slot)) else {
                continue;
            };
            if used {
                continue;
            }
            m.use_slot(n, slot);
            runs.extend(m.leave_node(n, d)?);
        }
    }
    // Arcs from the rim, inward; a seed at a grazed corner is a point of the intersection.
    let mut grazed = Vec::new();
    for i in 0..m.seeds.len() {
        let Some(s) = m.seeds.get(i) else { continue };
        let (Some(rim), false) = (s.rim, s.used) else {
            continue;
        };
        let (point, uv) = (s.point, s.uv);
        m.use_seed(i);
        let st = m.state(uv).ok_or_else(|| stalled(point, 0.0))?;
        match m.inward(&st, point)? {
            Way::In(sign) => runs.extend(m.walk(st, sign, Cut::Rim(rim), Some(i), None)?),
            Way::Corner => grazed.push(Touch {
                point,
                uv: if swap { [uv[1], uv[0]] } else { uv },
            }),
            Way::Undecided => {}
        }
    }
    // The seeds left: closed loops (or arcs between nodes, marched both ways).
    for i in 0..m.seeds.len() {
        let Some(s) = m.seeds.get(i) else { continue };
        if s.used {
            continue;
        }
        let (point, uv) = (s.point, s.uv);
        m.use_seed(i);
        let st = m.state(uv).ok_or_else(|| stalled(point, 0.0))?;
        let fwd = m.walk(st, 1.0, Cut::Start, Some(i), None)?;
        if fwd.last().is_some_and(|r| r.end == Cut::Start) {
            runs.extend(close(fwd));
        } else {
            let bwd = m.walk(st, -1.0, Cut::Start, Some(i), None)?;
            if bwd.last().is_some_and(|r| r.end == Cut::Start) {
                return Err(stalled(point, 0.0));
            }
            runs.extend(join(bwd, fwd));
        }
    }
    let mut out_nodes: Vec<Node> = m
        .nodes
        .iter()
        .map(|n| Node {
            point: n.point,
            uv: n.uv,
            kind: NodeKind::Crossing,
        })
        .collect();
    let crossing = out_nodes.len();
    out_nodes.extend(m.made.iter().copied());
    let mut branches = Vec::with_capacity(runs.len());
    for r in runs {
        if let Some(b) = m.branch(r, crossing, swap)? {
            branches.push(b);
        }
    }
    if swap {
        for n in &mut out_nodes {
            n.uv.swap(0, 1);
        }
    }
    Ok(Marched {
        branches,
        nodes: out_nodes,
        grazed,
        owed: m.sampled_hairpin.then_some(Owed::KnotRayStrand),
    })
}

/// A tenth of the size of the extents' images (sampled), the longest step.
fn longest(sides: &[Side<'_>; 2]) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for sd in sides {
        for i in 0..=4 {
            for j in 0..=4 {
                let (fu, fv) = (f64::from(i) / 4.0, f64::from(j) / 4.0);
                let uv = Point2::new(
                    sd.e.x_min() + (sd.e.x_max() - sd.e.x_min()) * fu,
                    sd.e.y_min() + (sd.e.y_max() - sd.e.y_min()) * fv,
                );
                let p = sd.s.point(uv).to_array();
                for ((l, h), x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
                    *l = l.min(x);
                    *h = h.max(x);
                }
            }
        }
    }
    let d = lo.iter().zip(hi).fold(0.0_f64, |m, (l, h)| m.max(h - l));
    if d.is_finite() && d > 0.0 {
        d / LONGEST
    } else {
        1.0
    }
}

/// The four directions two branches leave a node along: the null directions of the
/// difference of the surfaces' second fundamental forms (both along `n_A`) in the common
/// tangent plane, each both ways.
fn null_directions(st: &State) -> Option<([Vec3; 4], f64)> {
    let [ja, jb] = st.j;
    let n = ja.normal()?;
    let e1 = ja.su.normalized().map(Vec3::from)?;
    let e2 = n.cross(e1);
    let form = |j: &Eval, w: Vec3| -> Option<f64> { Some(n.dot(j.second(j.velocity(w)?))) };
    let w = (e1 + e2) * core::f64::consts::FRAC_1_SQRT_2;
    let (a1, a2, a12) = (form(&ja, e1)?, form(&ja, e2)?, form(&ja, w)?);
    let (b1, b2, b12) = (form(&jb, e1)?, form(&jb, e2)?, form(&jb, w)?);
    // D(x e1 + y e2) = a x^2 + 2 b x y + c y^2; D(w) = (a + 2 b + c) / 2.
    let a = a1 - b1;
    let c = a2 - b2;
    let b = (a12 - b12) - 0.5 * (a + c);
    let disc = b * b - a * c;
    if disc.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let r = disc.sqrt();
    // The eigenvalues' product is `-disc`: the least in size is `disc` over the greatest.
    let least = disc / (0.5 * (a + c).abs() + (0.25 * (a - c) * (a - c) + b * b).sqrt());
    let dir = |x: f64, y: f64| (e1 * x + e2 * y).normalized().map(Vec3::from);
    let (d1, d2) = if a.abs() >= c.abs() {
        // a x^2 + 2 b x + c = 0 with y = 1, by the stable pair of roots.
        let q = -(b + b.signum() * r);
        (dir(q / a, 1.0)?, dir(c / q, 1.0)?)
    } else {
        let q = -(b + b.signum() * r);
        (dir(1.0, q / c)?, dir(1.0, a / q)?)
    };
    Some(([d1, -d1, d2, -d2], least))
}

/// The runs of a closed march (its last run ends at its start): one closed run, or the last
/// joined to the first across the start.
fn close(mut runs: Vec<Run>) -> Vec<Run> {
    if runs.len() <= 1 {
        return runs;
    }
    let first = runs.remove(0);
    if let Some(last) = runs.last_mut() {
        last.verts.extend(first.verts);
        last.end = first.end;
    }
    runs
}

/// A march both ways from one seed, as runs in one direction: `bwd` reversed, then `fwd`,
/// the two joined at the seed.
fn join(bwd: Vec<Run>, fwd: Vec<Run>) -> Vec<Run> {
    let mut out: Vec<Run> = bwd
        .into_iter()
        .rev()
        .map(|r| {
            let verts = r.verts.into_iter().rev().map(Vert::reversed).collect();
            Run {
                verts,
                start: r.end,
                end: r.start,
            }
        })
        .collect();
    let mut fwd = fwd.into_iter();
    if let (Some(last), Some(f0)) = (out.last_mut(), fwd.next()) {
        last.verts.extend(f0.verts.into_iter().skip(1));
        last.end = f0.end;
    }
    out.extend(fwd);
    out
}

impl March<'_, '_> {
    /// The vertex at point `i` of `pts` ([`through`]) and its frame, solved onto both
    /// surfaces: an end of an open arc as traced, any other point on the plane across the
    /// points' chord there. Oriented along the
    /// points; `None` where the corrector fails or moves the point more than eight times the
    /// coincidence.
    fn through_vert(
        &mut self,
        pts: &[([Point2; 2], Point3)],
        i: usize,
        closed: bool,
    ) -> Result<Option<(Vert, Frame)>, SsiError> {
        self.budget.charge(1)?;
        self.stop.check()?;
        let n = pts.len();
        let Some(&(uv, p)) = pts.get(i) else {
            return Ok(None);
        };
        // Neighbours: a loop's first point follows its last but one.
        let prev = match i.checked_sub(1) {
            Some(j) => pts.get(j),
            None if closed => n.checked_sub(2).and_then(|j| pts.get(j)),
            None => None,
        };
        let next = pts.get(i + 1);
        let dir = match (prev, next) {
            (Some(a), Some(b)) => b.1 - a.1,
            (None, Some(b)) => b.1 - p,
            (Some(a), None) => p - a.1,
            (None, None) => return Ok(None),
        };
        let Some(st) = self.state(uv) else {
            return Ok(None);
        };
        // An open run's end on the rim is the traced rim point itself, as the cubic keeps it:
        // the edges and vertices it meets were placed there. One on a periodic seam is solved
        // on the seam line (PF1528): the trace cuts there on its chord, off both surfaces by
        // up to the chord's sag, and no span ending at that point proves once it is shorter
        // than the resolution. Inside, the point is solved again on a plane across the
        // neighbour chord.
        let end = !closed && (i == 0 || i + 1 == n);
        let st = if let Some(fix) = end.then(|| self.on_seam(&uv)).flatten() {
            let Corr::Done(st) = self.correct(uv, fix) else {
                return Ok(None);
            };
            st
        } else if end {
            Box::new(State { p, ..st })
        } else {
            let Some(d) = dir.normalized() else {
                return Ok(None);
            };
            let fix = Fix::Plane {
                x0: p,
                n: Vec3::from(d),
            };
            let Corr::Done(st) = self.correct(uv, fix) else {
                return Ok(None);
            };
            st
        };
        if (st.p - p).length() > THROUGH_MOVE * self.tol {
            return Ok(None);
        }
        let Some(fr) = frame(&st) else {
            return Ok(None);
        };
        let sign = if fr.t.dot(dir) >= 0.0 { 1.0 } else { -1.0 };
        Ok(Some((Self::vert(&st, &fr, sign), fr)))
    }

    /// The seam line `uv` lies on, as the fix that solves a point on it: an extent edge of a
    /// side whose two edges on that axis are one curve of points.
    fn on_seam(&self, uv: &[Point2; 2]) -> Option<Fix> {
        (0..2).find_map(|k| {
            let sd = self.side(k);
            (0..2).find_map(|axis| {
                let x = coord(uv, k, axis);
                let on = x == sd.lo(axis) || x == sd.hi(axis);
                (on && sd.seam.get(axis).copied().unwrap_or(false)).then_some(Fix::Edge {
                    k,
                    axis,
                    at: x,
                })
            })
        })
    }

    /// The vertices [`through`] puts between the kept vertices `a` and `b`, in order: none
    /// where the Hermite arc between them is within [`FIT`] of the coincidence of the curve at
    /// its thirds (the points solved onto both surfaces on the planes across the arc there,
    /// from the uvs as far between theirs: an arc's error from its end tangents' lengths
    /// peaks near them, from the curve's bending at its middle, which they straddle), else
    /// those two points and the vertices each third needs in turn. A third is not cut again
    /// where its arc is no nearer the curve than the whole one's was (the miss is then not the
    /// arc's to mend: cutting in three takes an arc's error to about an eightieth), nor a span
    /// no longer than the resolution; the certificate bounds each either way. A third that
    /// will not solve leaves its span uncut, as the step bound sized it: the measure only
    /// adds vertices, and a span it cannot read is proved as it stands (a refusal here sent
    /// the branch to the field path's dense fallback, bulge 48.05 and 2708 #3). A third cut in
    /// is oriented along the arc there.
    fn through_thirds(
        &mut self,
        a: Vert,
        b: Vert,
        before: f64,
    ) -> Result<Option<Vec<Vert>>, SsiError> {
        if (b.p - a.p).length() <= self.res {
            return Ok(Some(Vec::new()));
        }
        let arc = Hermite::new(a.p, a.t, b.p, b.t);
        let mut solved = [None, None];
        let mut off = 0.0_f64;
        for (k, s) in [1.0 / 3.0, 2.0 / 3.0].into_iter().enumerate() {
            self.budget.charge(1)?;
            self.stop.check()?;
            let x0 = arc.point(s);
            let Some(d) = arc.derivs(s).0.normalized() else {
                return Ok(Some(Vec::new()));
            };
            let [aa, ab] = a.uv;
            let [ba, bb] = b.uv;
            let guess = [aa + (ba - aa) * s, ab + (bb - ab) * s];
            let fix = Fix::Plane {
                x0,
                n: Vec3::from(d),
            };
            // Measured solved to the share of the coincidence it is measured against, on its
            // plane and onto both surfaces, so the corrector's own stop does not read as the
            // arc's error.
            let Corr::Done(st) = self.correct_to(guess, fix, FIT * self.tol, FIT * self.tol) else {
                return Ok(Some(Vec::new()));
            };
            off = off.max((st.p - x0).length());
            if let Some(v) = solved.get_mut(k) {
                *v = Some((st.uv, fix, Vec3::from(d)));
            }
        }
        if off <= FIT * self.tol || off >= before {
            return Ok(Some(Vec::new()));
        }
        // The two thirds are cut in: each is placed onto both surfaces to rounding, as the
        // traced points the march keeps are, a few Newton steps on from its measured point
        // (only here, not for a span left uncut). A vertex cut in here is the curve's own
        // point, and a curve on a plane stays on it to rounding (one solved only to the share
        // stood off it by up to 4e-11, past the exact pcurve test, and its edge's gap search
        // then ran out of work, pf87 edge 12).
        let mut at = [a; 2];
        for (v, third) in at.iter_mut().zip(solved) {
            let Some((uv, fix, along)) = third else {
                return Ok(Some(Vec::new()));
            };
            let Corr::Done(st) = self.correct_to(uv, fix, FIT * self.tol, 0.0) else {
                return Ok(Some(Vec::new()));
            };
            let Some(fr) = frame(&st) else {
                return Ok(Some(Vec::new()));
            };
            // Oriented along the arc at its third, the normal of the plane it was solved on,
            // not along `a`'s tangent: where the curve turns past a right angle between `a`
            // and the third, `a`'s tangent read it backwards, and the arc from it then looped
            // back onto `a`, so each cut put a third at `a` again and the span was cut down
            // to rounding (a cut ball shelled, pf44: 1734 vertices on one branch, spans down
            // to 7e-12, against 330 so oriented; the shell's check then ran for hours).
            let sign = if fr.t.dot(along) >= 0.0 { 1.0 } else { -1.0 };
            *v = Self::vert(&st, &fr, sign);
        }
        let [p, q] = at;
        let mut out = Vec::new();
        for (x, y, last) in [(a, p, Some(p)), (p, q, Some(q)), (q, b, None)] {
            let Some(between) = self.through_thirds(x, y, off)? else {
                return Ok(None);
            };
            out.extend(between);
            out.extend(last);
        }
        Ok(Some(out))
    }

    fn side(&self, k: usize) -> &Side<'_> {
        let [a, b] = &self.sides;
        if k == 0 { a } else { b }
    }

    fn state(&self, uv: [Point2; 2]) -> Option<State> {
        let [ua, ub] = uv;
        let ja = self.side(0).eval(ua)?;
        let jb = self.side(1).eval(ub)?;
        Some(State::new(uv, &[ja, jb]))
    }

    fn use_seed(&mut self, i: usize) {
        if let Some(s) = self.seeds.get_mut(i) {
            s.used = true;
        }
    }

    fn use_slot(&mut self, n: usize, slot: usize) {
        if let Some(s) = self.nodes.get_mut(n).and_then(|r| r.slots.get_mut(slot)) {
            s.1 = true;
        }
    }

    /// The uv distance on surface `k` along `axis` that is `tol` in 3D at `st`.
    fn uv_tol(&self, st: &State, k: usize, axis: usize) -> f64 {
        let [ja, jb] = &st.j;
        let j = if k == 0 { ja } else { jb };
        let d = if axis == 0 { j.su } else { j.sv };
        let len = d.length();
        if len > 0.0 {
            NEAR * self.tol / len
        } else {
            0.0
        }
    }

    /// Whether `st` is on surface `k`'s extent edge across `axis` (not a seam).
    fn on_edge(&self, st: &State, k: usize, axis: usize) -> Option<bool> {
        let sd = self.side(k);
        if sd.seam.get(axis).copied().unwrap_or(false) {
            return None;
        }
        let x = coord(&st.uv, k, axis);
        let e = self.uv_tol(st, k, axis);
        if (x - sd.lo(axis)).abs() <= e {
            Some(true)
        } else if (sd.hi(axis) - x).abs() <= e {
            Some(false)
        } else {
            None
        }
    }

    /// Which rims `st` is on.
    fn rim_of(&self, st: &State) -> Option<Rim> {
        let on = |k| (0..2).any(|axis| self.on_edge(st, k, axis).is_some());
        match (on(0), on(1)) {
            (true, true) => Some(Rim::Both),
            (true, false) => Some(Rim::A),
            (false, true) => Some(Rim::B),
            (false, false) => None,
        }
    }

    /// Which rims the seed at `st` is on: those within [`NEAR`] coincidences
    /// ([`Self::on_edge`]) that the curve crosses there, not one it only touches
    /// ([`Self::touches`]).
    fn seed_rim(&self, st: &State) -> Option<Rim> {
        let on = |k| (0..2).any(|axis| self.crossed_edge(st, k, axis).is_some());
        match (on(0), on(1)) {
            (true, true) => Some(Rim::Both),
            (true, false) => Some(Rim::A),
            (false, true) => Some(Rim::B),
            (false, false) => None,
        }
    }

    /// Whether `st`, an exit across surface `k`'s `axis`, is also on another extent edge the
    /// curve only touches there ([`Self::touches`]): a corner the curve leaves by grazing one
    /// rim and crossing the other.
    fn touched_corner(&self, st: &State, k: usize, axis: usize) -> bool {
        (0..2)
            .flat_map(|j| (0..2).map(move |ax| (j, ax)))
            .filter(|&e| e != (k, axis))
            .any(|(j, ax)| {
                self.on_edge(st, j, ax)
                    .is_some_and(|low| self.touches(st, j, ax, low))
            })
    }

    /// [`Self::on_edge`], for an edge the curve crosses at `st`: `None` also where it only
    /// touches it ([`Self::touches`]).
    fn crossed_edge(&self, st: &State, k: usize, axis: usize) -> Option<bool> {
        let low = self.on_edge(st, k, axis)?;
        (!self.touches(st, k, axis, low)).then_some(low)
    }

    /// Whether the curve through `st` only touches surface `k`'s extent edge across `axis`
    /// (low or high) rather than crossing it: to second order (its uv velocity and
    /// acceleration, [`uv_accel`]) it turns back into the extent and goes past the edge by
    /// no more than the [`NEAR`] coincidences a seed is taken as on it within
    /// ([`Self::uv_tol`]). Such an edge is a tangent contact (row PF1545: a crease ending
    /// where its round's rail crosses a sharp edge runs along that edge there, so it meets
    /// it in a touch at the corner and lies within the coincidence of it for a long way
    /// before): the curve leaves the extent elsewhere, and a seed beside the contact is
    /// inside, not on the rim. Where the curve has no frame there is no second order, and
    /// the edge is taken as crossed, as before.
    fn touches(&self, st: &State, k: usize, axis: usize, low: bool) -> bool {
        let Some(fr) = frame(st) else {
            return false;
        };
        let (Some(v), Some(acc)) = (fr.vel.get(k), uv_accel(st, &fr)) else {
            return false;
        };
        let Some(a) = acc.get(k) else {
            return false;
        };
        let into = |w: &Vec2| {
            let x = if axis == 0 { w.x } else { w.y };
            if low { x } else { -x }
        };
        let (c, a) = (into(v), into(a));
        if a.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return false;
        }
        let sd = self.side(k);
        let x = coord(&st.uv, k, axis);
        let depth = if low {
            x - sd.lo(axis)
        } else {
            sd.hi(axis) - x
        };
        // the depth at the curve's turn, `depth + c s + a s^2 / 2` least at `s = -c / a`
        let least = depth - c * c / (2.0 * a);
        least >= -self.uv_tol(st, k, axis)
    }

    /// The sign of `n_A x n_B` that enters every extent the rim seed at `st` is on;
    /// [`Way::Corner`] when it enters one and leaves another (the curve only grazes a corner:
    /// the seed is its one point within the extents, row PF1073).
    ///
    /// An edge within the seeds' reach may lie ahead of the seed rather than at it: where a
    /// branch crosses from one rim to another in less than that reach, the way in is the one
    /// that runs on for more than the coincidence before any edge. A shorter run is the
    /// grazed corner: its two ends are one seed (`Seed::same_as`).
    fn inward(&self, st: &State, at: Point3) -> Result<Way, SsiError> {
        let fr = frame(st).ok_or_else(|| stalled(at, 0.0))?;
        // How far the curve runs along each sign to an edge it leaves by.
        let (mut plus, mut minus) = (f64::INFINITY, f64::INFINITY);
        let [va, vb] = fr.vel;
        for (k, v) in [(0, va), (1, vb)] {
            let sd = self.side(k);
            for axis in 0..2 {
                // An edge the curve only touches bounds neither way: it stays inside on both.
                let Some(low) = self.crossed_edge(st, k, axis) else {
                    continue;
                };
                let c = if axis == 0 { v.x } else { v.y };
                let c = if low { c } else { -c };
                let x = coord(&st.uv, k, axis);
                let depth = if low {
                    x - sd.lo(axis)
                } else {
                    sd.hi(axis) - x
                };
                // Along the edge within the rounding of the velocity: tangent to the rim when
                // on it. A seed inside the extent, within the seeds' reach of an edge it runs
                // along, does not leave by that edge either way (row PF1813: a crossing a
                // zone and a half beside a piece's straight side): it bounds neither.
                if c.abs() <= 1e-9 * (v.x.abs() + v.y.abs()) {
                    // perf: such a seed is now traced where it stalled (row PF1813): +25% on
                    // the poking-void NURBS twins in scx-check, same findings.
                    if depth > 0.0 {
                        continue;
                    }
                    return Err(stalled(at, 0.0));
                }
                let run = depth.max(0.0) / c.abs();
                if c > 0.0 {
                    minus = minus.min(run);
                } else {
                    plus = plus.min(run);
                }
            }
        }
        Ok(match (plus.is_finite(), minus.is_finite()) {
            (false, true) => Way::In(1.0),
            (true, false) => Way::In(-1.0),
            (false, false) => Way::Undecided,
            (true, true) => match (plus > self.tol, minus > self.tol) {
                (true, false) => Way::In(1.0),
                (false, true) => Way::In(-1.0),
                (false, false) => Way::Corner,
                (true, true) => Way::Undecided,
            },
        })
    }

    /// The step bound at a point (module docs).
    fn bound(&self, fr: &Frame) -> f64 {
        let k = fr.kappa;
        if k > 0.0 {
            self.hmax
                .min(THETA_MAX / k)
                .min((384.0 * FIT * self.tol / (k * k * k)).sqrt().sqrt())
        } else {
            self.hmax
        }
    }

    /// Newton from `uv` on the system with `fix` (module docs).
    fn correct(&self, uv: [Point2; 2], fix: Fix) -> Corr {
        // perf: the tighter gap costs Newton steps on every march vertex (16654#12 +45%
        // instructions); the aim bound needs the march vertices this close (row PF1556).
        let gap = self.aim.map_or(self.tol, |aim| aim.min(self.tol));
        self.correct_to(uv, fix, self.tol, gap)
    }

    /// [`Self::correct`] with the fix met to the coincidence `fix_tol` and the surfaces'
    /// gap closed to `gap_tol` (never below the rounding of the points' size) in place of the
    /// march's.
    fn correct_to(&self, mut uv: [Point2; 2], fix: Fix, fix_tol: f64, gap_tol: f64) -> Corr {
        if let Fix::Edge { k, axis, at } = fix {
            set_coord(&mut uv, k, axis, at);
        }
        let mut last = f64::INFINITY;
        let mut iter = 0_usize;
        let mut tiny = false;
        loop {
            let Some(st) = self.state(uv) else {
                return Corr::Failed;
            };
            let [ja, jb] = st.j;
            let d = ja.p - jb.p;
            let reach = ja.p.max_dimension().max(jb.p.max_dimension());
            let floor = 16.0 * f64::EPSILON * reach;
            let sin = match (ja.normal(), jb.normal()) {
                (Some(a), Some(b)) => a.cross(b).length(),
                _ => return Corr::Failed,
            };
            let gtol = (0.25 * gap_tol * sin).max(floor);
            let (res4, row4) = match fix {
                Fix::Plane { x0, n } => (
                    (st.p - x0).dot(n),
                    [
                        0.5 * ja.su.dot(n),
                        0.5 * ja.sv.dot(n),
                        0.5 * jb.su.dot(n),
                        0.5 * jb.sv.dot(n),
                    ],
                ),
                Fix::Edge { k, axis, .. } => {
                    let mut r = [0.0; 4];
                    if let Some(x) = r.get_mut(2 * k + axis) {
                        *x = 1.0;
                    }
                    (0.0, r)
                }
            };
            let fix_ok = match fix {
                Fix::Plane { .. } => res4.abs() <= 0.25 * fix_tol,
                Fix::Edge { .. } => true,
            };
            if st.gap <= gtol && fix_ok {
                return Corr::Done(Box::new(st));
            }
            if tiny {
                // The corrections reached the rounding of the uv: done if the gap is within
                // the rounding of the points' size, else no root here.
                return if st.gap <= 64.0 * floor.max(f64::MIN_POSITIVE) && fix_ok {
                    Corr::Done(Box::new(st))
                } else {
                    Corr::Failed
                };
            }
            let row = |a: f64, b: f64, c: f64, e: f64, r: f64| [a, b, -c, -e, -r];
            let m = [
                row(ja.su.x, ja.sv.x, jb.su.x, jb.sv.x, d.x),
                row(ja.su.y, ja.sv.y, jb.su.y, jb.sv.y, d.y),
                row(ja.su.z, ja.sv.z, jb.su.z, jb.sv.z, d.z),
                {
                    let [a, b, c, e] = row4;
                    [a, b, c, e, -res4]
                },
            ];
            let Some([du, dv, ds, dt]) = solve4(m) else {
                return Corr::Failed;
            };
            let size = du.abs().max(dv.abs()).max(ds.abs()).max(dt.abs());
            if iter >= 2 && size > 0.5 * last {
                return Corr::Failed;
            }
            let [ua, ub] = uv;
            uv = [
                Point2::new(ua.x + du, ua.y + dv),
                Point2::new(ub.x + ds, ub.y + dt),
            ];
            let scale = ua.x.abs().max(ua.y.abs()).max(ub.x.abs()).max(ub.y.abs()) + 1.0;
            tiny = size <= 4.0 * f64::EPSILON * scale;
            match fix {
                Fix::Plane { .. } => {
                    if let Some(left) = self.left(&uv) {
                        return left;
                    }
                }
                Fix::Edge { k, axis, at } => {
                    uv = self.clamp(uv);
                    set_coord(&mut uv, k, axis, at);
                }
            }
            last = size;
            iter += 1;
        }
    }

    /// The first extent edge `uv` is past, as [`Corr::Left`], with `uv` clamped.
    fn left(&self, uv: &[Point2; 2]) -> Option<Corr> {
        for k in 0..2 {
            let sd = self.side(k);
            for axis in 0..2 {
                let x = coord(uv, k, axis);
                let at = if x < sd.lo(axis) {
                    sd.lo(axis)
                } else if x > sd.hi(axis) {
                    sd.hi(axis)
                } else {
                    continue;
                };
                return Some(Corr::Left {
                    k,
                    axis,
                    at,
                    uv: self.clamp(*uv),
                });
            }
        }
        None
    }

    fn clamp(&self, uv: [Point2; 2]) -> [Point2; 2] {
        let [a, b] = uv;
        let c = |p: Point2, sd: &Side<'_>| {
            Point2::new(
                p.x.clamp(sd.e.x_min(), sd.e.x_max()),
                p.y.clamp(sd.e.y_min(), sd.e.y_max()),
            )
        };
        [c(a, self.side(0)), c(b, self.side(1))]
    }

    /// The vertex at `st`, along `sign` times its frame's tangent.
    fn vert(st: &State, fr: &Frame, sign: f64) -> Vert {
        let [va, vb] = fr.vel;
        Vert {
            p: st.p,
            uv: st.uv,
            t: fr.t * sign,
            vel: [va * sign, vb * sign],
            node: None,
            arrive: None,
            sided: false,
            limited: None,
        }
    }

    /// The vertex at node `n` along the unit direction `d` (one of its null directions, or
    /// the reverse of one): the surfaces' normals agree there, so the tangent is `d`.
    fn node_vert(&self, n: usize, d: Vec3) -> Option<Vert> {
        let node = self.nodes.get(n)?;
        let st = self.state(node.uv)?;
        let [ja, jb] = st.j;
        Some(Vert {
            p: node.point,
            uv: node.uv,
            t: d,
            vel: [ja.velocity(d)?, jb.velocity(d)?],
            node: Some(node.err),
            arrive: None,
            sided: false,
            limited: None,
        })
    }

    /// Whether `uv` is within the chord's uv box from `a` to `b` on both surfaces (on a seam
    /// axis, also when shifted by the period), widened on each axis by the box's size and by
    /// half the chord's length in uv: where a coordinate turns along the curve, both ends lie
    /// on one side of the point between them.
    fn uv_between(&self, uv: [Point2; 2], a: [Point2; 2], b: [Point2; 2], shift: bool) -> bool {
        let ok = |k: usize| {
            let sd = self.side(k);
            let luv = (0..2)
                .map(|axis| (coord(&b, k, axis) - coord(&a, k, axis)).abs())
                .fold(0.0_f64, f64::max);
            (0..2).all(|axis| {
                let (x0, x1) = (coord(&a, k, axis), coord(&b, k, axis));
                let x = coord(&uv, k, axis);
                let w = sd.hi(axis) - sd.lo(axis);
                let m = (x1 - x0).abs().max(0.5 * luv).max(1e-9 * w);
                let inside = |x: f64| x >= x0.min(x1) - m && x <= x0.max(x1) + m;
                inside(x)
                    || (shift
                        && sd.seam.get(axis).copied().unwrap_or(false)
                        && (inside(x + w) || inside(x - w)))
            })
        };
        ok(0) && ok(1)
    }

    /// The unused or used seeds on the step's span from `a` to `b` (the Hermite cubic of
    /// their points and tangents along `sign`), by their place along it.
    fn seeds_on(
        &self,
        a: &State,
        fa: &Frame,
        b: &State,
        fb: &Frame,
        sign: f64,
    ) -> Vec<(f64, usize)> {
        let c = Hermite::new(a.p, fa.t * sign, b.p, fb.t * sign);
        self.seeds_near(&c, &a.uv, &b.uv)
    }

    /// The seeds within `NEAR` coincidences of the span `c`, with uv between `a` and `b`
    /// (`uv_between`), by their place along it.
    fn seeds_near(&self, c: &Hermite, a: &[Point2; 2], b: &[Point2; 2]) -> Vec<(f64, usize)> {
        self.seeds_within(c, a, b, NEAR * self.tol)
            .into_iter()
            .map(|(lam, _, i)| (lam, i))
            .collect()
    }

    /// Whether a seed beside the step's span from `a` to `b` is nearer it than a 64th of the
    /// chord but not on it (`seeds_near`): the span is off the curve there by more than its
    /// bound allowed, and a shorter step meets the seed rather than passing it.
    fn seed_beside(&self, a: &State, fa: &Frame, b: &State, sign: f64) -> bool {
        let Some(fb) = frame(b) else { return false };
        let c = Hermite::new(a.p, fa.t * sign, b.p, fb.t * sign);
        let r = NEAR * self.tol;
        let wide = (b.p - a.p).length() / 64.0;
        wide > r
            && self
                .seeds_within(&c, &a.uv, &b.uv, wide)
                .iter()
                .any(|&(_, d, _)| d > r)
    }

    /// The seeds on the span `c` between node `n` and a vertex, with uv between `a` and `b`;
    /// `None` where one lies beside it ([`Self::seed_beside`]).
    ///
    /// The node stands for a crossing the surfaces may miss by their gap: the curve is then a
    /// hyperbola and the span's end its asymptote. The surfaces part as `x . D x / 2`, and
    /// `D d` along an asymptote `d` is square to it and `sqrt(|l1 l2|)` long, `l1` and `l2`
    /// the form's eigenvalues. So the point `s` along its nearer asymptote and `t <= s` along
    /// the other is `gap / (s sqrt(|l1 l2|))` off the nearer: at most `err^2 / (2 s)`, as
    /// `err` is at least `sqrt(2 gap / l)`, `l` the lesser eigenvalue. Its distance `x` from
    /// the node is at most `2 s`, so it is at most `err^2 / x` off, and never over `err`. A
    /// seed that near is on the span.
    fn seeds_at_node(
        &self,
        n: usize,
        c: &Hermite,
        a: &[Point2; 2],
        b: &[Point2; 2],
    ) -> Option<Vec<usize>> {
        let node = self.nodes.get(n)?;
        let r = NEAR * self.tol;
        let wide = (c.point(1.0) - c.point(0.0)).length() / 64.0;
        self.seeds_within(c, a, b, wide.max(r))
            .into_iter()
            .map(|(_, d, i)| {
                let x = (self.seeds.get(i)?.point - node.point).length();
                let off = node.err.min(node.err * node.err / x);
                (d <= r + off).then_some(i)
            })
            .collect()
    }

    /// The seeds within `r` of the span `c`, with uv between `a` and `b`, with their place
    /// along it and distance from it, by place.
    fn seeds_within(
        &self,
        c: &Hermite,
        a: &[Point2; 2],
        b: &[Point2; 2],
        r: f64,
    ) -> Vec<(f64, f64, usize)> {
        let (lo, hi) = c.x_range();
        let (x0, x1) = (lo - r, hi + r);
        let from = self
            .by_x
            .partition_point(|&i| self.seeds.get(i).is_some_and(|s| s.point.x < x0));
        let mut out = Vec::new();
        for &i in self.by_x.iter().skip(from) {
            let Some(s) = self.seeds.get(i) else { continue };
            if s.point.x > x1 {
                break;
            }
            let lam = c.nearest(s.point);
            let d = (s.point - c.point(lam)).length();
            if d <= r && self.uv_between(s.uv, *a, *b, true) {
                out.push((lam, d, i));
            }
        }
        out.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.2.cmp(&y.2)));
        out
    }

    /// The node of `kind` at `st`: a crossing node already there, or one made, if new.
    fn made_node(&mut self, st: &State, kind: NodeKind) -> usize {
        let at = self.nodes.len();
        // A crossing made where a proved crossing node already lies (a touch end the survey's
        // node stands on) is that node: one node, not two a rounding apart (row PF2110).
        if kind == NodeKind::Crossing
            && let Some(n) = self
                .nodes
                .iter()
                .position(|n| (n.point - st.p).length() <= NEAR * self.tol)
        {
            return n;
        }
        if let Some(i) = self
            .made
            .iter()
            .position(|n| n.kind == kind && (n.point - st.p).length() <= NEAR * self.tol)
        {
            return at + i;
        }
        self.made.push(Node {
            point: st.p,
            uv: st.uv,
            kind,
        });
        at + self.made.len() - 1
    }

    /// The last vertex of an arc whose exit `e` lands on a curve of [`Self::along`], arriving
    /// along the unit `d`, with its node: within [`NEAR`] coincidences of the curve and at its
    /// own parameters on both surfaces. The node is made if new; the vertex is a node's, whose
    /// distance to the intersection is its distance to the curve, or the coincidence. At the
    /// point where the surfaces touch the vertex's tangent is the curve's, oriented by `d`
    /// (the section's limit tangent there); elsewhere it is `d`.
    fn along_end(&mut self, e: &State, d: Vec3, h: f64) -> Result<Option<(Vert, usize)>, SsiError> {
        let Some(AlongNode {
            node: n,
            off,
            at,
            along,
        }) = self.along_node(e, h)?
        else {
            return Ok(None);
        };
        // At the touch the section arrives along the stretch: its limit tangent there is the
        // stretch's, oriented the way the walk arrives (PF3008), not the tangent the last step
        // started with, which a long last span into the touch leaves far off it.
        let d = along.map_or(d, |tau| if tau.dot(d) < 0.0 { -tau } else { tau });
        let e = &at;
        let [ja, jb] = &e.j;
        let (Some(va), Some(vb)) = (ja.velocity(d), jb.velocity(d)) else {
            return Ok(None);
        };
        let v = Vert {
            p: e.p,
            uv: e.uv,
            t: d,
            vel: [va, vb],
            node: Some(self.tol.max(off)),
            arrive: None,
            sided: false,
            limited: None,
        };
        Ok(Some((v, n)))
    }

    /// The node where the exit `e` lands on a curve of [`Self::along`] (see
    /// [`Self::along_end`]), made if new, with the exit's distance to the curve, the node's
    /// state and, at a touch, the curve's tangent ([`AlongNode`]). Two curves of the
    /// intersection meet only where the surfaces touch (where they cross, the intersection is
    /// one curve), so the node is the point of the curve where the normals agree
    /// ([`Self::stretch_touch`]) when one lies within the step `h` of the exit: the exit
    /// itself is solved on a rim that is all intersection there, which fixes no point of it
    /// (PF1685).
    fn along_node(&mut self, e: &State, h: f64) -> Result<Option<AlongNode>, SsiError> {
        for a in self.along {
            let f = match a
                .curve
                .invert_within(e.p, Some(&a.over), self.budget, self.stop)
            {
                Ok(f) => f.into_foot(),
                Err(CurveError::Exhausted(x)) => return Err(x.into()),
                Err(CurveError::Stopped) => return Err(SsiError::Stopped),
                Err(_) => continue,
            };
            if f.distance > NEAR * self.tol {
                continue;
            }
            let sheet = a
                .pcurves
                .iter()
                .zip(&e.uv)
                .enumerate()
                .all(|(k, (pc, uv))| {
                    let d = pc.point(f.at) - *uv;
                    d.x.abs() <= self.uv_tol(e, k, 0) && d.y.abs() <= self.uv_tol(e, k, 1)
                });
            if sheet {
                let (at, off, along) = match self.stretch_touch(a, f.at, h)? {
                    Some((t, s)) => {
                        let tau = a.curve.jet::<1>(s, Approach::Above).d[0];
                        (t, t.gap, tau.normalized().map(Vec3::from))
                    }
                    None => (*e, f.distance, None),
                };
                return Ok(Some(AlongNode {
                    node: self.made_node(&at, NodeKind::Stretch),
                    off,
                    at,
                    along,
                }));
            }
        }
        Ok(None)
    }

    /// The point of the curve `a` within `h` of its parameter `s0` (in space) where the
    /// surfaces touch, nearest `s0`: a root of `g(s) = (n_A x n_B) . C'(s)`, the sine of the
    /// angle between the normals about the curve (both surfaces hold the curve, so both
    /// normals are across it), bracketed by a sign change on [`TOUCH_SCAN`] steps out to
    /// either side and halved until no parameter lies between the bracket's ends. Halved only
    /// to the resolution, the node stood up to half of it along the curve from the touch,
    /// which a vertex the two operands share there does not record (PF1685: `4.3e-6` from a
    /// rod's and a thread's common rim vertex, their uses that far apart in uv). `None`
    /// where `g` changes sign nowhere in the window (the exit stands as solved).
    fn stretch_touch(
        &mut self,
        a: &Along<'_>,
        s0: f64,
        h: f64,
    ) -> Result<Option<(State, f64)>, SsiError> {
        let at = |m: &Self, s: f64| -> Option<(State, f64)> {
            let [pa, pb] = a.pcurves;
            let st = m.state([pa.point(s), pb.point(s)])?;
            let [ja, jb] = st.j;
            let tau = a.curve.jet::<1>(s, Approach::Above).d[0];
            Some((st, ja.normal()?.cross(jb.normal()?).dot(tau)))
        };
        let Some((_, g0)) = at(self, s0) else {
            return Ok(None);
        };
        let speed = a.curve.jet::<1>(s0, Approach::Above).d[0].length();
        if !(speed > 0.0 && h > 0.0) {
            return Ok(None);
        }
        let ds = h / speed / f64::from(TOUCH_SCAN);
        // The nearest bracket: the steps outward on both sides in turn.
        let mut last = [(s0, g0); 2];
        let mut bracket = None;
        'scan: for i in 1..=TOUCH_SCAN {
            for (k, dir) in [-1.0, 1.0].into_iter().enumerate() {
                let s = a.over.clamp_value(s0 + dir * ds * f64::from(i));
                self.budget.charge(1)?;
                let Some((_, g)) = at(self, s) else { continue };
                let Some(&(sp, gp)) = last.get(k) else {
                    continue;
                };
                if g == 0.0 || (g < 0.0) != (gp < 0.0) {
                    bracket = Some(if dir < 0.0 {
                        [(s, g), (sp, gp)]
                    } else {
                        [(sp, gp), (s, g)]
                    });
                    break 'scan;
                }
                if let Some(l) = last.get_mut(k) {
                    *l = (s, g);
                }
            }
        }
        let Some([(mut lo, mut glo), (mut hi, _)]) = bracket else {
            return Ok(None);
        };
        loop {
            self.budget.charge(1)?;
            self.stop.check()?;
            let mid = 0.5 * (lo + hi);
            if !(mid > lo && mid < hi) {
                break;
            }
            let Some((_, g)) = at(self, mid) else {
                return Ok(None);
            };
            if g != 0.0 && (g < 0.0) == (glo < 0.0) {
                (lo, glo) = (mid, g);
            } else {
                hi = mid;
            }
        }
        let s = 0.5 * (lo + hi);
        Ok(at(self, s).map(|(st, _)| (st, s)))
    }

    /// The exit of a step of `h` from `st` across an extent edge that a curve of
    /// [`Self::along`] holds there: the point of the curve where the surfaces touch
    /// ([`Self::stretch_touch`]) within `h` of the step's predicted exit, decided before the
    /// edge is solved. Where the rim is all intersection the solve on the edge fixes no
    /// point of it (PF1685) and its Newton system is singular there (PF3008: a rod moved
    /// `1e-12` across a thread's rim, every exit solve the walk tried on its way in failed
    /// and it stalled `1.9e-5` short of the touch). Taken only where the predicted exit lies
    /// within [`NEAR`] coincidences of the curve at its own parameters on both surfaces, as
    /// [`Self::along_node`] takes a solved exit, and the touch is ahead of `st` within the
    /// step's travel (twice `h`) and inside the extents. `None` otherwise: the step is solved
    /// as any other.
    fn along_exit(
        &mut self,
        st: &State,
        fr: &Frame,
        sign: f64,
        h: f64,
    ) -> Result<Option<(State, ExtentEdge)>, SsiError> {
        if self.along.is_empty() {
            return Ok(None);
        }
        let dir = fr.t * sign;
        let [va, vb] = fr.vel;
        let [ua, ub] = st.uv;
        let pred = [ua + va * (h * sign), ub + vb * (h * sign)];
        let touched =
            |k: usize, axis: usize, at: f64| self.touches(st, k, axis, at == self.side(k).lo(axis));
        let Some((k, axis, _, lam)) = self.first_edge(&st.uv, &pred, touched) else {
            return Ok(None);
        };
        if self.side(k).seam.get(axis).copied().unwrap_or(false) {
            return Ok(None);
        }
        let [pa, pb] = pred;
        let guess = [ua + (pa - ua) * lam, ub + (pb - ub) * lam];
        let Some(at) = guess.get(k).map(|&uv| self.side(k).s.point(uv)) else {
            return Ok(None);
        };
        for a in self.along {
            let f = match a
                .curve
                .invert_within(at, Some(&a.over), self.budget, self.stop)
            {
                Ok(f) => f.into_foot(),
                Err(CurveError::Exhausted(x)) => return Err(x.into()),
                Err(CurveError::Stopped) => return Err(SsiError::Stopped),
                Err(_) => continue,
            };
            if f.distance > NEAR * self.tol {
                continue;
            }
            let sheet = a
                .pcurves
                .iter()
                .zip(&guess)
                .enumerate()
                .all(|(j, (pc, uv))| {
                    let d = pc.point(f.at) - *uv;
                    d.x.abs() <= self.uv_tol(st, j, 0) && d.y.abs() <= self.uv_tol(st, j, 1)
                });
            if !sheet {
                continue;
            }
            let Some((t, _)) = self.stretch_touch(a, f.at, h)? else {
                continue;
            };
            let d = t.p - st.p;
            if d.length() <= 2.0 * h && d.dot(dir) > 0.0 && self.inside(&t.uv) {
                return Ok(Some((t, (k, axis))));
            }
        }
        Ok(None)
    }

    /// The arcs from node `n` along `d`.
    fn leave_node(&mut self, n: usize, d: Vec3) -> Result<Vec<Run>, SsiError> {
        let Some(node) = self.nodes.get(n) else {
            return Ok(Vec::new());
        };
        let (np, nuv) = (node.point, node.uv);
        let st = self.state(nuv).ok_or_else(|| stalled(np, 0.0))?;
        // The first step stops short of every other node, so the next one ahead is met
        // (`node_ahead`, within two steps), never stepped past.
        let mut h = self.nodes.iter().fold(self.hmax, |h, o| {
            let d = (o.point - np).length();
            if d > 0.0 { h.min(0.5 * d) } else { h }
        });
        let (q, sign) = loop {
            self.budget.charge(1)?;
            self.stop.check()?;
            if h < self.res {
                return Err(stalled(np, h));
            }
            let x0 = np + d * h;
            let [ja, jb] = st.j;
            let guess = match (ja.velocity(d), jb.velocity(d)) {
                (Some(va), Some(vb)) => {
                    let [ua, ub] = nuv;
                    [ua + va * h, ub + vb * h]
                }
                _ => return Err(stalled(np, h)),
            };
            if let Corr::Done(q) = self.correct(guess, Fix::Plane { x0, n: d })
                && let q = *q
                && let Some(fr) = frame(&q)
            {
                let travel = (q.p - np).length();
                let sign = if fr.t.dot(d) >= 0.0 { 1.0 } else { -1.0 };
                if travel >= 0.25 * h
                    && travel <= 2.0 * h
                    && (fr.t * sign).dot(d) >= COS_TURN
                    && h <= 2.0 * self.bound(&fr)
                {
                    let first = Hermite::new(np, d, q.p, fr.t * sign);
                    // The seeds the first step passes.
                    if let Some(on) = self.seeds_at_node(n, &first, &nuv, &q.uv) {
                        for i in on {
                            self.use_seed(i);
                        }
                        break (q, sign);
                    }
                }
            }
            h *= 0.5;
        };
        let start = self.node_vert(n, d).ok_or_else(|| stalled(np, h))?;
        self.walk(q, sign, Cut::Node(n), None, Some((start, h)))
    }

    /// The touch end ahead of `st` within two steps `h` along `dir`, and its distance.
    fn touch_ahead(&self, st: &State, dir: Vec3, h: f64) -> Option<(TouchEnd, f64)> {
        self.touch.iter().find_map(|t| {
            let d = t.point - st.p;
            let dist = d.length();
            (dist > 0.0 && dist <= 2.0 * h && d.dot(dir) >= 0.7 * dist).then_some((*t, dist))
        })
    }

    /// The seeds on the last span of an arc, from `st` along `d0` into touch end `t` at its
    /// vertex `end`, taken as used, as a step's are; one already used there is a second arc along
    /// the same curve, the march's stall. The seeds within the end's reach are the end's
    /// own (taken at the start).
    fn touch_seeds(
        &mut self,
        st: &State,
        d0: Vec3,
        t: &TouchEnd,
        end: &Vert,
    ) -> Result<(), SsiError> {
        let c = Hermite::new(st.p, d0, t.point, end.t);
        for (_, i) in self.seeds_near(&c, &st.uv, &end.uv) {
            let Some(s) = self.seeds.get(i) else { continue };
            if self.owns(t, s.point) || (s.point - st.p).length() <= NEAR * self.tol {
                continue;
            }
            if s.used {
                return Err(stalled(s.point, (t.point - st.p).length()));
            }
            self.use_seed(i);
        }
        Ok(())
    }

    /// Whether the point `p` (a seed's) is touch end `t`'s own: within its reach, or, at a
    /// crossing corner of both nets, inside the square about it of `p`'s distance (and the
    /// coincidence) over which the one-sided jets prove the nets within the resolution of
    /// each other ([`touch_end::covered`], row PF2546). No branch is resolved from the end
    /// there: every point of that square is within the resolution of both surfaces, as the
    /// survey's node judge reads a refusal there (row PF2542). The square is the whole of
    /// it about the end, not a strip toward `p`: along a branch's arm the nets stay within
    /// the resolution of each other far past where the branch is resolved across it.
    fn owns(&self, t: &TouchEnd, p: Point3) -> bool {
        let d = (t.point - p).length();
        if d <= NEAR * t.err {
            return true;
        }
        // perf: one corner certificate per seed and touch end at a crossing corner (an
        // is-corner knot check otherwise), and per seed beside a last span into one.
        let surfaces = [self.side(0).s, self.side(1).s];
        touch_end::covered(surfaces, t, t.point, d + self.tol, self.res)
    }

    /// The arms of touch end `t` ([`Self::arms`]'s entry): empty where it is no crossing
    /// corner.
    fn arms_of(&self, t: &TouchEnd) -> &[Arm] {
        self.touch
            .iter()
            .position(|o| o == t)
            .and_then(|i| self.arms.get(i))
            .map_or(&[], Vec::as_slice)
    }

    /// The point `p`, `dist` from touch end `t`, lies in a wedge about it proved clear of
    /// the curve ([`Clear`]) outside the radius the proof holds from, and the hairpin the
    /// wedge forces is not [`Hairpin::Open`]: a span from `p` to the end crosses the wedge
    /// where no curve point lies. A [`Hairpin::Sampled`] wedge marks the answer sampled.
    fn pinched(&mut self, t: &TouchEnd, p: Point3, dist: f64) -> bool {
        let hairpin = self
            .touch
            .iter()
            .position(|o| o == t)
            .and_then(|i| self.clear.get(i))
            .and_then(|w| {
                w.iter()
                    .find(|c| c.hairpin != Hairpin::Open && dist > c.within && c.holds(p - t.point))
                    .map(|c| c.hairpin)
            });
        // Owed::KnotRayStrand (ruled 12-10, fallback (c)): the walk goes on as the pin's
        // march does where a strand by a knot ray is not proved.
        self.sampled_hairpin |= hairpin == Some(Hairpin::Sampled);
        hairpin.is_some()
    }

    /// The reach of touch end `t`'s node bound ([`node_reach`]'s cap at its point).
    fn touch_cap(&self, t: &TouchEnd) -> f64 {
        node_reach(self.tol, t.point.max_dimension()).1
    }

    /// The touch end whose reach holds `st`: the walk has arrived.
    fn touch_within(&self, st: &State) -> Option<TouchEnd> {
        self.touch
            .iter()
            .find(|t| (t.point - st.p).length() <= t.err)
            .copied()
    }

    /// The last vertex of an arc that arrives at touch end `t` from `st` along about the unit
    /// `d`, and the state at it, whose node ([`NodeKind::Crossing`]: the branches through it
    /// are joined there) is made once the arc ends there. An end on a
    /// periodic seam is read on the seam's side nearer `st`, so the last span does not cross
    /// the period.
    fn touch_vert(&self, st: &State, t: &TouchEnd, d: Vec3) -> Option<(Vert, State)> {
        let mut uv = t.uv;
        for k in 0..2 {
            let sd = self.side(k);
            for axis in 0..2 {
                if !sd.seam.get(axis).copied().unwrap_or(false) {
                    continue;
                }
                let (lo, hi) = (sd.lo(axis), sd.hi(axis));
                let (x, from) = (coord(&uv, k, axis), coord(&st.uv, k, axis));
                let near = self.uv_tol(st, k, axis);
                let other = if (x - lo).abs() <= near {
                    hi
                } else if (hi - x).abs() <= near {
                    lo
                } else {
                    continue;
                };
                if (other - from).abs() < (x - from).abs() {
                    set_coord(&mut uv, k, axis, other);
                }
            }
        }
        // The arc ends at the node to the bit: the proved crossing node the touch end stands on
        // where there is one (it is the node [`Self::made_node`] answers, row PF2110), else the
        // end's own point (the state's evaluation lies a rounding apart).
        let p = self
            .nodes
            .iter()
            .map(|n| n.point)
            .find(|q| (*q - t.point).length() <= NEAR * self.tol)
            .unwrap_or(t.point);
        // At a crossing corner of both nets the curve arrives along the arm nearest `d`,
        // read from that arm's quadrants (row PF2546): the one-sided forms differ from
        // sector to sector, and one quadrant's null directions are no branch's in the others.
        let arm = self
            .arms_of(t)
            .iter()
            .max_by(|x, y| (-x.d).dot(d).total_cmp(&(-y.d).dot(d)));
        let mut at = match arm {
            Some(a) => self.state_from(uv, a.sides)?,
            None => self.state(uv)?,
        };
        at.p = p;
        // Elsewhere the curve arrives along the null direction nearest `d` (the branches
        // through a tangency cross along them, as at a node); a touch along a line has none.
        let d = match arm {
            Some(a) => -a.d,
            None => null_directions(&at)
                .and_then(|(dirs, _)| {
                    dirs.into_iter()
                        .filter(|w| w.dot(d) > 0.0)
                        .max_by(|x, y| x.dot(d).total_cmp(&y.dot(d)))
                })
                .unwrap_or(d),
        };
        let [ja, jb] = at.j;
        let v = Vert {
            p,
            uv,
            t: d,
            vel: [ja.velocity(d)?, jb.velocity(d)?],
            node: Some(t.err),
            arrive: None,
            sided: false,
            limited: None,
        };
        Some((v, at))
    }

    /// Whether a seed lies beside the last span of an arc from `st` along `d0` into touch end
    /// `t` at its vertex `end`: nearer it than a 64th of the chord but not on it, with the
    /// allowance a span into a node has ([`Self::seeds_at_node`], the end's `err` for the
    /// node's), and not the end's own or `st`'s own seed ([`Self::touch_seeds`]). The span is
    /// then off the curve by more than its bound allowed and would pass the seed, as a step's
    /// ([`Self::seed_beside`]): a shorter step meets it first (row PF1894). The step bound at
    /// `st` reads the curvature there alone; the span into a touch end is not a step the
    /// corrector checks, and near the tangency the curve turns faster than at `st`.
    fn touch_beside(&self, st: &State, d0: Vec3, t: &TouchEnd, end: &Vert) -> bool {
        let c = Hermite::new(st.p, d0, t.point, end.t);
        let r = NEAR * self.tol;
        let wide = (t.point - st.p).length() / 64.0;
        wide > r
            && self
                .seeds_within(&c, &st.uv, &end.uv, wide)
                .into_iter()
                .any(|(_, d, i)| {
                    self.seeds.get(i).is_some_and(|s| {
                        let x = (s.point - t.point).length();
                        let own = self.owns(t, s.point) || (s.point - st.p).length() <= r;
                        let off = t.err.min(t.err * t.err / x);
                        !own && d > r + off
                    })
                })
    }

    /// The node ahead of `st` within two steps `h` along `dir`, the slot it arrives by and
    /// its distance.
    fn node_ahead(&self, st: &State, dir: Vec3, h: f64) -> Option<(usize, usize, f64)> {
        for (n, node) in self.nodes.iter().enumerate() {
            let d = node.point - st.p;
            let dist = d.length();
            if dist > 0.0 && dist <= 2.0 * h && d.dot(dir) >= 0.7 * dist {
                let back = d * (-1.0 / dist);
                let slot = node
                    .slots
                    .iter()
                    .enumerate()
                    .fold((0, f64::NEG_INFINITY), |b, (i, (s, _))| {
                        let c = s.dot(back);
                        if c > b.1 { (i, c) } else { b }
                    })
                    .0;
                return Some((n, slot, dist));
            }
        }
        None
    }

    /// The march from `st` along `sign` times `n_A x n_B` until it ends (module docs), as
    /// runs cut at seams. `first` is a vertex before `st` (a node it left) with the step
    /// taken from it.
    fn walk(
        &mut self,
        mut st: State,
        sign: f64,
        start: Cut,
        start_seed: Option<usize>,
        first: Option<(Vert, f64)>,
    ) -> Result<Vec<Run>, SsiError> {
        let mut runs = Vec::new();
        let mut verts = Vec::new();
        let mut last_h = None;
        if let Some((v, h)) = first {
            verts.push(v);
            last_h = Some(h);
        }
        // A start on a crease reads the piece the curve heads into (row PF2261).
        st = self.headed(&st, sign);
        let fr0 = frame(&st).ok_or_else(|| stalled(st.p, last_h.unwrap_or(0.0)))?;
        verts.push(Self::vert(&st, &fr0, sign));
        let mut run_start = start;
        let mut steps = 0_usize;
        // The seam the walk was last moved across, until it takes a step inside.
        let mut crossed: Option<(usize, usize)> = None;
        // The rim seeds this walk's chords met inside the extents (row PF2811).
        let mut met: Vec<usize> = Vec::new();
        loop {
            if steps >= MAX_WALK_STEPS {
                return Err(stalled(st.p, last_h.unwrap_or(0.0)));
            }
            let fr = frame(&st).ok_or_else(|| stalled(st.p, last_h.unwrap_or(0.0)))?;
            let dir = fr.t * sign;
            let bound = self.bound(&fr);
            // perf: one bisection of plane solves (about 30) per hairpin, where the turn bound
            // is below the resolution (once in the scx-ssi, scx-boolean and scx-offset suites).
            // A turn tighter than a step at the resolution can follow (row PF2550): crossed in
            // two solved spans ([`Self::hairpin`]), decided from the curvature before any step.
            if bound < self.res
                && let Some((q, qfr, far, ffr)) =
                    self.hairpin(&st, &fr, sign, verts.iter().rev().nth(1))
            {
                for (a, fa, b, fb) in [(&st, &fr, &q, &qfr), (&q, &qfr, &far, &ffr)] {
                    for (_, i) in self.seeds_on(a, fa, b, fb, sign) {
                        let Some(s) = self.seeds.get(i) else { continue };
                        if s.used {
                            return Err(stalled(s.point, bound));
                        }
                        self.use_seed(i);
                    }
                }
                verts.push(Self::vert(&q, &qfr, sign));
                verts.push(Self::vert(&far, &ffr, sign));
                last_h = Some((far.p - q.p).length());
                st = far;
                steps += 2;
                continue;
            }
            let mut h = last_h.map_or(bound, |l: f64| bound.min(2.0 * l));
            // A touch end ahead: halfway first, then the arc ends on it (row PF1102), unless a
            // seed lies beside that last span: then halfway again, as to a node (PF1894).
            if let Some((t, dist)) = self.touch_ahead(&st, dir, h) {
                // A crossing-corner end is joined only from within its node bound's reach (row
                // PF2550): the pair of its arms the slope term pinches off turns back short of it.
                // perf: up to log2(dist / cap) more halvings per corner arrival (49 on the slot
                // pair).
                // Nor across a wedge about it proved clear of the curve (row PF2533): a strand
                // there turns back short of the end (a hairpin) or bends out of the wedge on
                // its way in, so the walk goes on.
                if dist > h
                    || (!self.arms_of(&t).is_empty() && dist > self.touch_cap(&t))
                    || self.pinched(&t, st.p, dist)
                {
                    h = 0.5 * dist;
                } else {
                    let d = (t.point - st.p) * (1.0 / dist);
                    let (v, at) = self
                        .touch_vert(&st, &t, d)
                        .ok_or_else(|| stalled(st.p, h))?;
                    if self.touch_beside(&st, dir, &t, &v) {
                        h = 0.5 * dist;
                    } else {
                        let n = self.made_node(&at, NodeKind::Crossing);
                        self.touch_seeds(&st, dir, &t, &v)?;
                        verts.push(v);
                        runs.push(Run {
                            verts,
                            start: run_start,
                            end: Cut::Node(n),
                        });
                        return Ok(runs);
                    }
                }
            }
            let ahead = self.node_ahead(&st, dir, h);
            if let Some((_, _, dist)) = ahead
                && dist > h
            {
                // Halfway first, so the span to the node is within a step's bound.
                h = 0.5 * dist;
            } else if let Some((n, slot, dist)) = ahead {
                if self
                    .nodes
                    .get(n)
                    .and_then(|r| r.slots.get(slot))
                    .is_none_or(|s| s.1)
                {
                    return Err(stalled(st.p, h));
                }
                // The slot points out of the node: the arc arrives along its reverse.
                let t = self
                    .nodes
                    .get(n)
                    .and_then(|r| r.slots.get(slot))
                    .map_or(dir, |s| -s.0);
                let nv = self.node_vert(n, t).ok_or_else(|| stalled(st.p, h))?;
                // The seeds the last span passes (a piece edge between the vertex and the
                // node), used as a step's are. One beside it is met by a shorter step first.
                let last = Hermite::new(st.p, dir, nv.p, nv.t);
                if let Some(on) = self.seeds_at_node(n, &last, &st.uv, &nv.uv) {
                    self.use_slot(n, slot);
                    for i in on {
                        self.use_seed(i);
                    }
                    verts.push(nv);
                    runs.push(Run {
                        verts,
                        start: run_start,
                        end: Cut::Node(n),
                    });
                    return Ok(runs);
                }
                h = 0.5 * dist;
            }
            // A crease ahead where the curve turns (the pin's `corner_at_stall`, #26561): the
            // step ends on the knot line, and the walk goes on from the same point read from
            // the piece beyond it, one branch with a corner there (`Vert::arrive`). Decided
            // from the geometry before the step, not after a failed one: no step can cross a
            // turn wider than `COS_TURN` allows, and the march stalled there before.
            // perf: a scan of the C0 knot lines per step on a NURBS side (scx-ssi tests/march
            // +0.03% instructions).
            let turned = self.corner(&st, &fr, sign, h);
            // One step: a point inside, or the point where the curve leaves an extent.
            let (next, exit) = if let Some((came, _)) = turned {
                self.budget.charge(1)?;
                self.stop.check()?;
                self.tries += 1;
                (came, None)
            } else {
                loop {
                    self.budget.charge(1)?;
                    self.stop.check()?;
                    self.tries += 1;
                    if self.tries > MAX_MARCH_TRIES {
                        return Err(stalled(st.p, h));
                    }
                    if h.partial_cmp(&self.res)
                        .is_none_or(core::cmp::Ordering::is_lt)
                    {
                        return Err(stalled(st.p, h));
                    }
                    if let Some((t, edge)) = self.along_exit(&st, &fr, sign, h)? {
                        break (t, Some(edge));
                    }
                    match self.step(&st, &fr, sign, h) {
                        Some(r) if !self.seed_beside(&st, &fr, &r.0, sign) => break r,
                        _ => h *= 0.5,
                    }
                }
            };
            // A step that lands within a touch end's reach has arrived: the arc ends on it,
            // with the tangent it arrives by (row PF1102). There the surfaces' normals agree,
            // so the point has no frame of its own.
            if let Some(t) = self.touch_within(&next) {
                let (v, at) = self
                    .touch_vert(&st, &t, fr.t * sign)
                    .ok_or_else(|| stalled(next.p, h))?;
                let n = self.made_node(&at, NodeKind::Crossing);
                self.touch_seeds(&st, fr.t * sign, &t, &v)?;
                verts.push(v);
                runs.push(Run {
                    verts,
                    start: run_start,
                    end: Cut::Node(n),
                });
                return Ok(runs);
            }
            let Some(nfr) = frame(&next) else {
                // A curve that runs into a stretch meets it where the normals agree (two curves
                // of the intersection meet): no tangent there, and the arc ends at the node.
                if exit.is_some()
                    && let Some((v, n)) = self.along_end(&next, fr.t * sign, h)?
                {
                    verts.push(v);
                    runs.push(Run {
                        verts,
                        start: run_start,
                        end: Cut::Node(n),
                    });
                    return Ok(runs);
                }
                return Err(stalled(next.p, h));
            };
            // The seeds on the span, in order.
            for (_, i) in self.seeds_on(&st, &fr, &next, &nfr, sign) {
                let Some(s) = self.seeds.get(i) else { continue };
                if s.used {
                    // The seed this chord starts at (met by the last chord, or the start).
                    if (s.point - st.p).length() <= NEAR * self.tol {
                        continue;
                    }
                    if Some(i) == start_seed && steps > 0 && start == Cut::Start {
                        // Closed: the branch repeats its first vertex.
                        runs.push(Run {
                            verts,
                            start: run_start,
                            end: Cut::Start,
                        });
                        return Ok(runs);
                    }
                    if exit.is_some() && s.rim.is_some() {
                        // The rim seed the exit is at, used by an arc that ended there: met
                        // again below.
                        continue;
                    }
                    return Err(stalled(s.point, h));
                }
                if exit.is_some() && s.rim.is_some() {
                    continue;
                }
                if s.rim.is_some() {
                    met.push(i);
                }
                self.use_seed(i);
            }
            match exit {
                None => {
                    verts.push(Self::vert(&next, &nfr, sign));
                    crossed = None;
                }
                Some((k, axis)) => {
                    let seam = self.side(k).seam.get(axis).copied().unwrap_or(false);
                    // Moved across a seam, the walk leaves by that seam again at once, short
                    // of the least step it takes inside: the tangent's uv velocity points out
                    // of the extent on both sides of the seam, as it does where the curve
                    // runs into a pole on it. The march stops there, as the pin's trace ends
                    // at a singular point, rather than hop from side to side.
                    if seam && crossed == Some((k, axis)) && (next.p - st.p).length() < 0.25 * h {
                        return Err(stalled(next.p, h));
                    }
                    if seam {
                        verts.push(Self::vert(&next, &nfr, sign));
                        let n = self.made_node(&next, NodeKind::Seam);
                        runs.push(Run {
                            verts: std::mem::take(&mut verts),
                            start: run_start,
                            end: Cut::Node(n),
                        });
                        run_start = Cut::Node(n);
                        let sd = self.side(k);
                        let x = coord(&next.uv, k, axis);
                        let other = if (x - sd.lo(axis)).abs() <= (sd.hi(axis) - x).abs() {
                            sd.hi(axis)
                        } else {
                            sd.lo(axis)
                        };
                        let mut uv = next.uv;
                        set_coord(&mut uv, k, axis, other);
                        // At a corner of both seams (a torus's) the curve may leave across
                        // the other seam at the same point: moved across both at once, so
                        // no run of no length lies between two seam nodes (row PF1165).
                        if let Some((o, x)) = self.corner_seam(&next, &nfr, sign, k, axis) {
                            set_coord(&mut uv, k, o, x);
                        }
                        let moved = self.state(uv).ok_or_else(|| stalled(next.p, h))?;
                        let mfr = frame(&moved).ok_or_else(|| stalled(next.p, h))?;
                        verts.push(Self::vert(&moved, &mfr, sign));
                        st = moved;
                        last_h = Some(h);
                        steps += 1;
                        crossed = Some((k, axis));
                        continue;
                    }
                    // The rim: the exit must be at a seed, or on a curve the answer holds there.
                    let (next, nfr, i) = if let Some(i) = self.seed_at(&next) {
                        (next, nfr, i)
                    } else {
                        if let Some((v, n)) = self.along_end(&next, nfr.t * sign, h)? {
                            verts.push(v);
                            runs.push(Run {
                                verts,
                                start: run_start,
                                end: Cut::Node(n),
                            });
                            return Ok(runs);
                        }
                        // An exit at a corner whose other rim the curve touches there: the
                        // survey's root on the touched rim is a tangent one, placed along it
                        // only to about the square root of the coincidence, so no seed need be
                        // at the corner. The arc ends at the corner itself (row PF1545).
                        if self.touched_corner(&next, k, axis) {
                            let rim =
                                self.rim_of(&next)
                                    .unwrap_or(if k == 0 { Rim::A } else { Rim::B });
                            verts.push(Self::vert(&next, &nfr, sign));
                            runs.push(Run {
                                verts,
                                start: run_start,
                                end: Cut::Rim(rim),
                            });
                            return Ok(runs);
                        }
                        // A shallow exit short of a corner (the pin's
                        // `short_of_shallow_crossing`): the arc ends at the corner seed.
                        let Some(i) = self.shallow_seed(&next, nfr.t, k, axis, h) else {
                            return Err(stalled(next.p, h));
                        };
                        let at = self.seeds.get(i).map(|s| s.uv);
                        let corner = at.and_then(|uv| self.state(uv));
                        let Some((c, cfr)) = corner.and_then(|c| frame(&c).map(|f| (c, f))) else {
                            return Err(stalled(next.p, h));
                        };
                        (c, cfr, i)
                    };
                    let Some(s) = self.seeds.get(i) else {
                        return Err(stalled(next.p, h));
                    };
                    // A rim seed a chord of this walk met while still inside the extents
                    // (the seed within `NEAR` coincidences of the chord, the step's end short
                    // of the rim) is this walk's own: the exit at it ends the arc there
                    // (row PF2811: a ridge mitre's ask stalled 3e-5 short of its corner seed).
                    if s.used && !met.contains(&i) {
                        return Err(stalled(s.point, h));
                    }
                    self.use_seed(i);
                    let rim = self
                        .rim_of(&next)
                        .unwrap_or(if k == 0 { Rim::A } else { Rim::B });
                    verts.push(Self::vert(&next, &nfr, sign));
                    runs.push(Run {
                        verts,
                        start: run_start,
                        end: Cut::Rim(rim),
                    });
                    return Ok(runs);
                }
            }
            st = turned.map_or(next, |(_, goes)| goes);
            last_h = Some(h);
            steps += 1;
        }
    }

    /// The crossing of a hairpin at `st` (row PF2550): where the curve turns faster than a
    /// step at the resolution can follow (its turn bound `THETA_MAX / kappa` is below it) and
    /// turns back within four radii of curvature, the curve's extreme along the way `e` the
    /// walk heads, and the point on its far strand level (along `e`) with the vertex `back`
    /// before `st`. The extreme is found by halving the level of a plane across `e` between
    /// `st` (a point of the curve on it) and four radii on (none): the farthest level whose
    /// plane the corrector solves on, from the last solution, to a thousandth of the
    /// resolution. The far point is solved on `back`'s level from `back`'s uv mirrored
    /// through the extreme's. Both are corrector points of the curve, as a step's are, and
    /// both spans are proved as any other (`certify`). `None` where the curve does not turn
    /// back within that reach, a solve fails, or the far point is `back`'s own strand.
    fn hairpin(
        &self,
        st: &State,
        fr: &Frame,
        sign: f64,
        back: Option<&Vert>,
    ) -> Option<(State, Frame, State, Frame)> {
        let back = back?;
        let e = fr.t * sign;
        let k = fr.kappa;
        if k <= 0.0 {
            return None;
        }
        let at = |c: f64, uv: [Point2; 2]| match self.correct(
            uv,
            Fix::Plane {
                x0: st.p + e * c,
                n: e,
            },
        ) {
            Corr::Done(q) => Some(*q),
            _ => None,
        };
        let mut hi = 4.0 / k;
        if at(hi, st.uv).is_some() {
            return None;
        }
        let (mut lo, mut q) = (0.0, None::<State>);
        let mut uv = st.uv;
        while hi - lo > 1e-3 * self.res {
            let mid = 0.5 * (lo + hi);
            match at(mid, uv) {
                Some(m) => {
                    uv = m.uv;
                    lo = mid;
                    q = Some(m);
                }
                None => hi = mid,
            }
        }
        let q = q?;
        let qfr = frame(&q)?;
        let level = (back.p - st.p).dot(e).min(-self.res);
        let [qa, qb] = q.uv;
        let [ba, bb] = back.uv;
        let mirror = [qa + (qa - ba), qb + (qb - bb)];
        let far = at(level, mirror)?;
        let ffr = frame(&far)?;
        let apart = (far.p - back.p).length() > self.res && (far.p - st.p).length() > self.res;
        (apart && (ffr.t * sign).dot(e) < 0.0 && (qfr.t * sign).dot(far.p - st.p) > 0.0)
            .then_some((q, qfr, far, ffr))
    }

    /// `st` read from the side of each surface's pieces the curve heads into, along `sign`
    /// times its tangent, where `st` lies on a crease ([`Self::creases_at`]): the first of the
    /// readings (the piece above before the one below, on each line in turn) whose tangent's uv
    /// velocity leaves each line into the piece it reads. Elsewhere, or where no reading
    /// does (the curve runs along the line), `st` as it is.
    fn headed(&self, st: &State, sign: f64) -> State {
        let on = self.creases_at(&st.uv);
        if on.is_empty() {
            return *st;
        }
        let [ua, ub] = st.uv;
        let base = [self.side(0).sides_at(ua), self.side(1).sides_at(ub)];
        let below = |pick: u32, bit: usize| (pick >> bit) & 1 == 1;
        for pick in 0..(1_u32 << on.len()) {
            let mut sides = base;
            for (bit, &(k, axis)) in on.iter().enumerate() {
                if let Some(s) = sides.get_mut(k).and_then(|s| s.get_mut(axis)) {
                    *s = if below(pick, bit) {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                }
            }
            let Some(cand) = self.state_from(st.uv, sides) else {
                continue;
            };
            let Some(fr) = frame(&cand) else { continue };
            let heads = on.iter().enumerate().all(|(bit, &(k, axis))| {
                let w = fr
                    .vel
                    .get(k)
                    .map_or(0.0, |v| if axis == 0 { v.x } else { v.y })
                    * sign;
                if below(pick, bit) { w < 0.0 } else { w > 0.0 }
            });
            if heads {
                return cand;
            }
        }
        *st
    }

    /// The point at `uv` with each surface read from the pieces `sides` names.
    fn state_from(&self, uv: [Point2; 2], sides: [[Approach; 2]; 2]) -> Option<State> {
        let [ua, ub] = uv;
        let [sa, sb] = sides;
        let ja = self.side(0).eval_from(ua, sa)?;
        let jb = self.side(1).eval_from(ub, sb)?;
        Some(State::new(uv, &[ja, jb]))
    }

    /// Surface `k`'s knot values on `axis` across which it may only be continuous (the
    /// multiplicity at least the degree), strictly inside its domain and its extent: the
    /// candidate creases. Empty for a side that is not NURBS.
    fn knot_lines(&self, k: usize, axis: usize) -> Vec<f64> {
        let sd = self.side(k);
        let Surface::Nurbs(n) = sd.s else {
            return Vec::new();
        };
        let kv = n.knot_vector(if axis == 0 {
            ParamAxis::U
        } else {
            ParamAxis::V
        });
        let d = kv.domain();
        let (lo, hi) = (sd.lo(axis).max(d.min()), sd.hi(axis).min(d.max()));
        kv.breakpoints()
            .filter(|&(at, mult)| mult >= kv.degree() && at > lo && at < hi)
            .map(|(at, _)| at)
            .collect()
    }

    /// The creases `uv` lies on, as (surface, axis): knot lines ([`Self::knot_lines`])
    /// across which the surface's first partials jump there ([`Self::jumps`]).
    fn creases_at(&self, uv: &[Point2; 2]) -> Vec<(usize, usize)> {
        let mut on = Vec::new();
        for k in 0..2 {
            for axis in 0..2 {
                let x = coord(uv, k, axis);
                if self.knot_lines(k, axis).contains(&x) && self.jumps(k, axis, *uv) {
                    on.push((k, axis));
                }
            }
        }
        on
    }

    /// The first crease the uv line from `a` to `b` reaches past `a` (up to `b`): surface,
    /// axis, the line's value and the fraction along the line.
    fn crease_between(&self, a: &[Point2; 2], b: &[Point2; 2]) -> Option<(usize, usize, f64, f64)> {
        let mut best: Option<(usize, usize, f64, f64)> = None;
        let [ua, ub] = *a;
        let [pa, pb] = *b;
        for k in 0..2 {
            for axis in 0..2 {
                let (x0, x1) = (coord(a, k, axis), coord(b, k, axis));
                if x1 == x0 {
                    continue;
                }
                for at in self.knot_lines(k, axis) {
                    let lam = (at - x0) / (x1 - x0);
                    if !(lam > 0.0 && lam <= 1.0) || best.is_some_and(|(.., l)| l <= lam) {
                        continue;
                    }
                    let mut uv = [ua + (pa - ua) * lam, ub + (pb - ub) * lam];
                    set_coord(&mut uv, k, axis, at);
                    if self.jumps(k, axis, uv) {
                        best = Some((k, axis, at, lam));
                    }
                }
            }
        }
        best
    }

    /// Where the step of `h` from `st` (frame `fr`, along `sign`) reaches a crease
    /// ([`Self::crease_between`]) at which the curve turns by more than a step may
    /// (`COS_TURN`), and goes on across it: the point on the line read from the piece `st` lies
    /// on, and the same point read from the pieces the curve heads into ([`Self::headed`]).
    /// The point is solved with the line's coordinate held, as an exit on an extent edge is.
    /// `None` where no crease lies within the step, the point does not solve within the
    /// step's reach, the curve turns no more than a step may (the step crosses as any other),
    /// or does not leave the line into the far piece.
    fn corner(&self, st: &State, fr: &Frame, sign: f64, h: f64) -> Option<(State, State)> {
        let [va, vb] = fr.vel;
        let [ua, ub] = st.uv;
        let pred = [ua + va * (h * sign), ub + vb * (h * sign)];
        let (k, axis, at, lam) = self.crease_between(&st.uv, &pred)?;
        let [pa, pb] = pred;
        let guess = [ua + (pa - ua) * lam, ub + (pb - ub) * lam];
        let Corr::Done(on) = self.correct(guess, Fix::Edge { k, axis, at }) else {
            return None;
        };
        let from = if coord(&st.uv, k, axis) < at {
            Approach::Below
        } else {
            Approach::Above
        };
        let [oa, ob] = on.uv;
        let mut sides = [self.side(0).sides_at(oa), self.side(1).sides_at(ob)];
        if let Some(s) = sides.get_mut(k).and_then(|s| s.get_mut(axis)) {
            *s = from;
        }
        let came = self.state_from(on.uv, sides)?;
        let cfr = frame(&came)?;
        let goes = self.headed(&on, sign);
        let gfr = frame(&goes)?;
        let w = gfr
            .vel
            .get(k)
            .map_or(0.0, |v| if axis == 0 { v.x } else { v.y })
            * sign;
        let across = if from == Approach::Below {
            w > 0.0
        } else {
            w < 0.0
        };
        let d = came.p - st.p;
        let ok = across
            && gfr.t.dot(cfr.t) < COS_TURN
            && d.length() <= 2.0 * h
            && d.dot(fr.t * sign) > 0.0
            && self.inside(&came.uv);
        ok.then_some((came, goes))
    }

    /// The corner seed an arc that leaves surface `k`'s extent across `axis` at `e`, with
    /// unit tangent `t`, at a shallow angle, stops short of (the pin's
    /// `short_of_shallow_crossing`, ported to the march's exit): an unused rim seed within
    /// the last step `h`, on the arc's line through `e` within [`NEAR`] coincidences, and
    /// along it no farther than the two tubes of radius `tol` about the arc and the rim
    /// meet, `gap sin(theta) <= 2 tol` for the angle `theta` between the arc and the rim.
    /// There the exit's place along the rim is only known to `tol / sin(theta)`, and the
    /// corner, where the other surface's rim crosses this one's, is where the arc ends.
    fn shallow_seed(&self, e: &State, t: Vec3, k: usize, axis: usize, h: f64) -> Option<usize> {
        let j = e.j.get(k)?;
        // the rim is the iso-line of `axis`: it runs along the other partial
        let rim = if axis == 0 { j.sv } else { j.su };
        let (rl, tl) = (rim.length(), t.length());
        if rl <= 0.0 || tl <= 0.0 {
            return None;
        }
        let sin = t.cross(rim).length() / (rl * tl);
        let mut best: Option<(f64, usize)> = None;
        for (i, s) in self.seeds.iter().enumerate() {
            if s.used || s.rim.is_none() {
                continue;
            }
            let d = s.point - e.p;
            let gap = d.length();
            if gap > h || gap * sin > 2.0 * self.tol {
                continue;
            }
            let along = d.dot(t) / tl;
            let off = (gap * gap - along * along).max(0.0).sqrt();
            if off > NEAR * self.tol {
                continue;
            }
            if best.is_none_or(|(b, j)| gap < b || (gap == b && i < j)) {
                best = Some((gap, i));
            }
        }
        best.map(|(_, i)| i)
    }

    /// The seed nearest the exit point `e`, within `NEAR` coincidences.
    fn seed_at(&self, e: &State) -> Option<usize> {
        let r = NEAR * self.tol;
        let from = self
            .by_x
            .partition_point(|&i| self.seeds.get(i).is_some_and(|s| s.point.x < e.p.x - r));
        let mut best: Option<(f64, usize)> = None;
        for &i in self.by_x.iter().skip(from) {
            let Some(s) = self.seeds.get(i) else { continue };
            if s.point.x > e.p.x + r {
                break;
            }
            let d = (s.point - e.p).length();
            if d <= r && best.is_none_or(|(b, j)| d < b || (d == b && i < j)) {
                best = Some((d, i));
            }
        }
        best.map(|(_, i)| i)
    }

    /// One step of length `h` from `st`: the next point, and the extent edge (surface, axis)
    /// when it is where the curve leaves; `None` to reject the step.
    fn step(
        &self,
        st: &State,
        fr: &Frame,
        sign: f64,
        h: f64,
    ) -> Option<(State, Option<(usize, usize)>)> {
        let dir = fr.t * sign;
        let [va, vb] = fr.vel;
        let [ua, ub] = st.uv;
        let pred = [ua + va * (h * sign), ub + vb * (h * sign)];
        let x0 = st.p + dir * h;
        // An edge the curve only touches ([`Self::touches`]) is no exit: where the curve runs
        // along it, the chord leaves while the curve turns back in (row PF1545).
        let touched =
            |k: usize, axis: usize, at: f64| self.touches(st, k, axis, at == self.side(k).lo(axis));
        let edge = match self.first_edge(&st.uv, &pred, touched) {
            Some((k, axis, at, lam)) => {
                let [pa, pb] = pred;
                let guess = [ua + (pa - ua) * lam, ub + (pb - ub) * lam];
                Some((k, axis, at, guess))
            }
            None => match self.correct(pred, Fix::Plane { x0, n: dir }) {
                Corr::Left { k, axis, at, .. } if touched(k, axis, at) => None,
                Corr::Done(q) => {
                    let q = *q;
                    let nfr = frame(&q)?;
                    let travel = (q.p - st.p).length();
                    let ok = travel >= 0.25 * h
                        && travel <= 2.0 * h
                        && (nfr.t * sign).dot(dir) >= COS_TURN;
                    if !ok {
                        return None;
                    }
                    // A point that lands on an edge, exactly or short of it by rounding, is
                    // where the curve leaves. Short of it there is no room for a next step.
                    if let Some(e) = self.on_bound(&q.uv) {
                        return Some((q, Some(e)));
                    }
                    return Some(self.short_of(&q, &nfr, sign).unwrap_or((q, None)));
                }
                Corr::Left { k, axis, at, uv } => Some((k, axis, at, uv)),
                Corr::Failed => None,
            },
        };
        let (k, axis, at, guess) = edge?;
        let Corr::Done(e) = self.correct(guess, Fix::Edge { k, axis, at }) else {
            return None;
        };
        let e = *e;
        let d = e.p - st.p;
        let travel = d.length();
        // Ahead; or, on a seam, where the step starts (a march from a point on it).
        let seam = self.side(k).seam.get(axis).copied().unwrap_or(false);
        let ahead = d.dot(dir) > 0.0 || (seam && travel <= self.res);
        let ok = travel <= 2.0 * h && ahead && self.inside(&e.uv);
        ok.then_some((e, Some((k, axis))))
    }

    /// Where `st`, on surface `k`'s seam across `axis`, is also on its other seam (within
    /// the coincidence in uv there, [`Self::uv_tol`]) and the curve along `sign` times
    /// `fr`'s tangent leaves the extent across it: that axis and the value on its far side.
    fn corner_seam(
        &self,
        st: &State,
        fr: &Frame,
        sign: f64,
        k: usize,
        axis: usize,
    ) -> Option<(usize, f64)> {
        let o = 1 - axis;
        let sd = self.side(k);
        if !sd.seam.get(o).copied().unwrap_or(false) {
            return None;
        }
        let x = coord(&st.uv, k, o);
        let v = fr.vel.get(k)?;
        let c = sign * if o == 0 { v.x } else { v.y };
        let near = self.uv_tol(st, k, o);
        if (x - sd.lo(o)).abs() <= near && c < 0.0 {
            Some((o, sd.hi(o)))
        } else if (sd.hi(o) - x).abs() <= near && c > 0.0 {
            Some((o, sd.lo(o)))
        } else {
            None
        }
    }

    /// The first extent edge `uv` is exactly on: surface, axis.
    fn on_bound(&self, uv: &[Point2; 2]) -> Option<(usize, usize)> {
        (0..2)
            .flat_map(|k| (0..2).map(move |axis| (k, axis)))
            .find(|&(k, axis)| {
                let sd = self.side(k);
                let x = coord(uv, k, axis);
                x == sd.lo(axis) || x == sd.hi(axis)
            })
    }

    /// Where the curve leaves, when `q` is within rounding of an extent edge its tangent `sign`
    /// times `fr`'s points out of: the point on that edge, and the edge.
    fn short_of(
        &self,
        q: &State,
        fr: &Frame,
        sign: f64,
    ) -> Option<(State, Option<(usize, usize)>)> {
        let [va, vb] = fr.vel;
        for (k, v) in [(0, va), (1, vb)] {
            for axis in 0..2 {
                let (sd, x) = (self.side(k), coord(&q.uv, k, axis));
                let out = sign * if axis == 0 { v.x } else { v.y };
                let at = if out > 0.0 { sd.hi(axis) } else { sd.lo(axis) };
                if out == 0.0 || (x - at).abs() > 16.0 * f64::EPSILON * (1.0 + at.abs()) {
                    continue;
                }
                if let Corr::Done(e) = self.correct(q.uv, Fix::Edge { k, axis, at })
                    && (e.p - q.p).length() <= self.tol
                    && self.inside(&e.uv)
                {
                    return Some((*e, Some((k, axis))));
                }
            }
        }
        None
    }

    /// Whether `uv` is within both extents.
    fn inside(&self, uv: &[Point2; 2]) -> bool {
        self.clamp(*uv) == *uv
    }

    /// The first extent edge the uv line from `a` to `b` crosses, of those `skip` (surface,
    /// axis, the edge's value) does not pass over: surface, axis, the edge's value and the
    /// fraction along the line.
    fn first_edge(
        &self,
        a: &[Point2; 2],
        b: &[Point2; 2],
        skip: impl Fn(usize, usize, f64) -> bool,
    ) -> Option<(usize, usize, f64, f64)> {
        let mut best: Option<(usize, usize, f64, f64)> = None;
        for k in 0..2 {
            let sd = self.side(k);
            for axis in 0..2 {
                let (x0, x1) = (coord(a, k, axis), coord(b, k, axis));
                let at = if x1 < sd.lo(axis) {
                    sd.lo(axis)
                } else if x1 > sd.hi(axis) {
                    sd.hi(axis)
                } else {
                    continue;
                };
                if skip(k, axis, at) {
                    continue;
                }
                let lam = if x1 == x0 {
                    0.0
                } else {
                    ((at - x0) / (x1 - x0)).clamp(0.0, 1.0)
                };
                if best.is_none_or(|(.., l)| lam < l) {
                    best = Some((k, axis, at, lam));
                }
            }
        }
        best
    }

    /// The first vertex `f` of a closed run again as its last, after `last`: where `f` lies
    /// on a periodic seam, on the seam's side nearer `last`, so the closing span does not
    /// cross the whole period in uv.
    fn closing(&self, last: Option<&Vert>, mut f: Vert) -> Vert {
        let Some(l) = last else { return f };
        for k in 0..2 {
            let sd = self.side(k);
            for axis in 0..2 {
                if !sd.seam.get(axis).copied().unwrap_or(false) {
                    continue;
                }
                let (lo, hi) = (sd.lo(axis), sd.hi(axis));
                let (x, from) = (coord(&f.uv, k, axis), coord(&l.uv, k, axis));
                let other = if x == lo {
                    hi
                } else if x == hi {
                    lo
                } else {
                    continue;
                };
                if (other - from).abs() < (x - from).abs() {
                    set_coord(&mut f.uv, k, axis, other);
                }
            }
        }
        f
    }

    /// One output branch of a run (module docs), `None` when it has no length.
    fn branch(
        &mut self,
        run: Run,
        crossing: usize,
        swap: bool,
    ) -> Result<Option<Branch>, SsiError> {
        let _ = crossing;
        let closed = run.start == Cut::Start && run.end == Cut::Start;
        let mut vs: Vec<Vert> = Vec::with_capacity(run.verts.len());
        for v in run.verts {
            // Points within the resolution are one point.
            if vs
                .last()
                .is_none_or(|l: &Vert| (v.p - l.p).length() > self.res)
            {
                vs.push(v);
            }
        }
        if closed && let (Some(&f), true) = (vs.first(), vs.len() > 2) {
            if vs.last().is_some_and(|l| (l.p - f.p).length() > self.res) {
                let f = self.closing(vs.last(), f);
                vs.push(f);
            } else {
                let f = self.closing(vs.get(vs.len() - 2), f);
                if let Some(l) = vs.last_mut() {
                    *l = f;
                }
            }
        }
        if vs.len() < 2 {
            return Ok(None);
        }
        let to_end = |c: Cut| match c {
            Cut::Rim(r) => End::Rim(r),
            Cut::Node(n) => End::Node(n),
            Cut::Start => End::Rim(Rim::Both),
        };
        let mut ends = [to_end(run.start), to_end(run.end)];
        // Along n_A x n_B at the middle chord.
        let m = (vs.len() - 1) / 2;
        if let (Some(a), Some(b)) = (vs.get(m), vs.get(m + 1))
            && let Some(st) = self.state(a.uv)
            && let Some(fr) = frame(&st)
            && (b.p - a.p).dot(fr.t) < 0.0
        {
            vs = vs.into_iter().rev().map(Vert::reversed).collect();
            ends.reverse();
        }
        let at = vs.first().map_or(Point3::new(0.0, 0.0, 0.0), |v| v.p);
        let (vs, certificate) = self.certify(vs, closed)?;
        assemble(&vs, ends, closed, certificate, swap, at).map(Some)
    }
}

/// The branch on the vertices `vs` (a closed one ends at its first vertex again): one knot
/// vector for the three curves, per span the cubic Hermite of its ends' points with their
/// tangents and uv velocities (module docs), the operands the other way round with `swap`.
/// `at` names the place where the curves cannot be built.
fn assemble(
    vs: &[Vert],
    mut ends: [End; 2],
    closed: bool,
    certificate: Certificate,
    swap: bool,
    at: Point3,
) -> Result<Branch, SsiError> {
    // One knot vector for the three curves: each span's parameter length, every inner
    // knot twice (C1), three times at a vertex where the curve turns (`Vert::arrive`),
    // the ends four times. A vertex with a double knot is implied by its neighbours and
    // is not a control point.
    let mut knots = vec![0.0; 4];
    let mut t = 0.0_f64;
    let mut p3: Vec<[f64; 3]> = Vec::with_capacity(2 * vs.len());
    let mut pc: [Vec<[f64; 2]>; 2] = [Vec::new(), Vec::new()];
    if let Some(f) = vs.first() {
        p3.push(f.p.to_array());
        for (k, c) in pc.iter_mut().enumerate() {
            if let Some(uv) = f.uv.get(k) {
                c.push(uv.to_array());
            }
        }
    }
    let last = vs.len().saturating_sub(2);
    for (i, w) in vs.windows(2).enumerate() {
        let [a, b] = w else { continue };
        let b_in = b.arriving();
        let d = span_length(a.p, a.t, b.p, b_in.t);
        t += d;
        let keep = i == last || b.arrive.is_some();
        if i < last {
            knots.extend(core::iter::repeat_n(t, if keep { 3 } else { 2 }));
        }
        let h = d / 3.0;
        p3.extend([(a.p + a.t * h).to_array(), (b.p - b_in.t * h).to_array()]);
        if keep {
            p3.push(b.p.to_array());
        }
        for (k, c) in pc.iter_mut().enumerate() {
            if let (Some(&ua), Some(&va), Some(&ub), Some(&vb)) =
                (a.uv.get(k), a.vel.get(k), b.uv.get(k), b_in.vel.get(k))
            {
                c.extend([(ua + va * h).to_array(), (ub - vb * h).to_array()]);
                if keep {
                    c.push(ub.to_array());
                }
            }
        }
    }
    let (mut p3, [mut pa, mut pb]) = (p3, pc);
    knots.extend([t; 4]);
    if swap {
        p3.reverse();
        pa.reverse();
        pb.reverse();
        core::mem::swap(&mut pa, &mut pb);
        knots = knots.iter().rev().map(|k| t - k).collect();
        ends.reverse();
        for e in &mut ends {
            if let End::Rim(r) = e {
                *r = match r {
                    Rim::A => Rim::B,
                    Rim::B => Rim::A,
                    Rim::Both => Rim::Both,
                };
            }
        }
    }
    let bad = |_| stalled(at, 0.0);
    let kv = KnotVector::new(3, knots).map_err(bad)?;
    let curve = NurbsCurve::new(kv.clone(), p3, None).map_err(bad)?;
    let ca = NurbsCurve::new(kv.clone(), pa, None).map_err(bad)?;
    let cb = NurbsCurve::new(kv, pb, None).map_err(bad)?;
    let certificate = if swap {
        let [a, b] = certificate.on_surface;
        Certificate {
            on_surface: [b, a],
            ..certificate
        }
    } else {
        certificate
    };
    let ends = match ends {
        _ if closed => Ends::Closed,
        [start, end] => Ends::Open { start, end },
    };
    Ok(Branch {
        curve: Arc::new(curve),
        pcurves: [Curve2::Nurbs(Arc::new(ca)), Curve2::Nurbs(Arc::new(cb))],
        ends,
        certificate,
    })
}

/// An extent edge: the surface (0 or 1) and the axis across it.
type ExtentEdge = (usize, usize);

/// Where an exit lands on a curve of `March::along` (`March::along_node`).
struct AlongNode {
    /// The node, made if new.
    node: usize,
    /// The exit's distance to the curve, or the touch's gap.
    off: f64,
    /// The node's state.
    at: State,
    /// At the point of the curve where the surfaces touch: the curve's unit tangent there.
    along: Option<Vec3>,
}

/// A vertex of a branch through traced points: the point, its uv on each surface, its unit
/// tangent and the uv velocities of that tangent (the tangent curve pass, `tangent`).
pub(super) type Through = (Point3, [Point2; 2], Vec3, [Vec2; 2]);

/// The branch on the points `pts` (a closed one ends at its first point again), assembled as
/// the march's are, with `ends` and `certificate` as given (in the order of the operands the
/// points are on; the other way round with `swap`).
pub(super) fn hermite_branch(
    pts: &[Through],
    ends: [End; 2],
    closed: bool,
    certificate: Certificate,
    swap: bool,
) -> Result<Branch, SsiError> {
    let vs: Vec<Vert> = pts
        .iter()
        .map(|&(p, uv, t, vel)| Vert {
            p,
            uv,
            t,
            vel,
            node: None,
            arrive: None,
            sided: false,
            limited: None,
        })
        .collect();
    let at = pts.first().map_or(Point3::new(0.0, 0.0, 0.0), |v| v.0);
    assemble(&vs, ends, closed, certificate, swap, at)
}
