// Written for solidcorex. Apache-2.0.
//! The sampled arm of the curve-surface search ([`Owed::CurveSurfaceSeeds`], row PF3756): where
//! a curve meets a NURBS surface, found as the pin's `Surface::global_curve_intersect` finds it
//! (`CsiGlobalSolver`: the curve's pieces against the surface's patches whose boxes meet,
//! `SmCSIGlobalSolver::LocalSolve` on each pair, then `GlobalCurveIntersectCombineSolutions`),
//! not by [`Search::run`]'s certified boxes. Nothing here is proved: a pair whose Newton solve
//! from the pin's guesses finds no root is taken to hold none, and a crossing or touch is read
//! from the curve's side of the surface at sampled points. The answer is the same shape as the
//! certified one ([`Search::answer`]), so the caller reads both alike.
//!
//! - **Pairs.** Each patch (a [`Job`]) halved until it is as flat as a leaf of the pin's surface
//!   tree ([`super::leaves`]), each leaf whose box, grown by `tol`, the curve may meet, against
//!   each piece of `t` [`Search::job_ranges`] gives its patch (a NURBS curve's Bézier pieces
//!   whose boxes meet the patch's, a conic's whole range), halved while it turns more than
//!   [`LEAF_TURN_DEG`] or is more than twice the leaf's size, a half whose box misses the
//!   leaf's dropped, and a pair whose boxes along their own shapes miss: the pin's leaf pairs of
//!   its curve and surface trees whose boxes meet.
//! - **Guesses** (`LocalSolve`): the leaf's middle and the piece's middle; where the piece's
//!   box is more than twice the leaf's (`bigger`) the curve's foot of the leaf's middle point
//!   first. The surface's point is then dropped to the curve's point by one tangent-plane step
//!   (`tangent_drop`). Where that leaves the patch, the pin's further guesses: for a bigger piece
//!   the curve's foot of the clamped point; else the piece's ends, then its middle and three more.
//! - **Sides** ([`Search::crossed`]): from its guesses the pin finds one crossing of a pair, and it
//!   may be the wrong one. A piece that dips through the surface and comes back has two; one that
//!   ends past the surface has its own, and its guesses may run to one beyond the piece. Where the
//!   curve is seen on the two sides of the surface and no root lies between, the crossing is
//!   closed in on between the two heights ([`Search::closed_in`]) and solved locally from there.
//! - **Local solve** (`Surface::local_curve_intersect`): Newton on `S(u, v) - C(t) = 0` by the
//!   pin's `LocalSolveNd`, its steps cut to the patch's clip and the piece and shortened where
//!   they do not close the gap, at most [`LOCAL_STEPS`] steps. The leaf is only where the solve
//!   starts: the pin holds it in the leaf and the leaf's piece of the curve, and so misses a
//!   crossing 6e-4 from a corner of four leaves (row PF8448); here it may end anywhere on the
//!   patch and on the piece the curve came to it with, so solves from several leaves may come to
//!   one root, which the combining takes as one. Where the curve is within
//!   [`TANGENT_PLANE_DEG`] of the tangent plane the closest pair from there (Newton on the
//!   squared gap's gradient in `(u, v, t)`) where it does better. A root farther than `tol` is none.
//! - **Ends** (`LocalSolve`'s span ends at a C0 joint or the interval's end): each end of the
//!   curve dropped to the surface from the patches whose boxes hold it, kept within `tol`.
//! - **Edge lines.** A root on a side line of the extent (no seam), away from the curve's
//!   ends, may be where the curve runs along the face's edge, which the pin reads by its
//!   boundary-iso coincidence check: such a call is answered by the certified search.
//! - **Reading** (the combining): roots within `tol` of each other are one where the curve is proved
//!   to stay by the surface between them, two where it is proved to leave it, and neither proved is
//!   left to the certified search. Two neighbours farther apart whose middle lies within `tol` of
//!   the surface are one run, on a closed curve across its start too, unless the curve is more than
//!   `tol` off the surface at another place between them ([`Search::roots_between`]): one it was seen
//!   at (a side of a crossing) keeps them two runs, as the crossings on both its sides were closed
//!   in on; one it was not, the middle of either half proved off the surface, has the call left to the
//!   certified search, as the seeds missed it. So has a place seen that may be off another part of
//!   the surface, and two runs parted by a place seen or proved, the curve on one side of the
//!   surface after the one and on the other before the next. A run of more than one root that reaches the curve's ends at both
//!   ends is an overlap, one that reaches one of them a touch at its nearest root; a lone root
//!   at the curve's end is a crossing there. Any other run is one place, its nearest root: a
//!   crossing where the curve's side of the surface differs either side of the run, a touch
//!   where it does not. The side before is read from the run's first root, the side after from
//!   its last: where the curve's slope against the surface on that side of the root takes it
//!   twice `tol` off, or at the middle to the neighbouring run (or the curve's end) where that
//!   is nearer, as for a touch, whose slope is none; at the next parameter where the step rounds
//!   away. Where a side is not established (no parameter between, no foot or normal, a distance
//!   no larger than its rounding, or than `tol` beside a run of more than one root), the call is
//!   left to the certified search.
//!
//! [`Owed::CurveSurfaceSeeds`]: scx_num::cert::Owed::CurveSurfaceSeeds

use core::cmp::Ordering;
use core::f64::consts::TAU;
use core::fmt;
use core::ops::Bound;
use std::collections::BTreeSet;
use std::sync::Arc;

use scx_algo::error::{EvalError, SolveError};
use scx_algo::local_solve_nd::{BoundaryHandler, LocalSolveNd};
use scx_algo::pseudo_box::{BoxBasis, PseudoBox};
use scx_curve::{Curve, CurveError};
use scx_num::budget::Budget;
use scx_num::cert::{Licence, Proofs};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQ};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{Halt, Job, Search, TOUCH_REL, a_turn_on, order};
use crate::gap::{CurveGapSamples, sampled_curve_curve_gap};
use crate::intersect::{Contact, CurveSurfaceHit};

/// The pin's most Newton steps of one local curve-surface solve (`cs_intersect_local_solve`,
/// `SmCSIntersectENFO`, "at most 20 steps").
const LOCAL_STEPS: u64 = 20;

/// The pin's angle, in degrees, within which the curve lies near the tangent plane and a
/// closest-pair solve may do better than Newton (`local_curve_intersect`,
/// `normal.is_perpendicular_to(pv1_1, 5.0)`).
const TANGENT_PLANE_DEG: f64 = 5.0;

/// The most a curve may climb against the surface, over its own speed, at a pair the pin takes
/// as midway between two shallow crossings (`saddle_crossing_seeds`, `1e-3`).
const SADDLE_SLOPE: f64 = 1e-3;

/// The most of the crossings' discriminant that climb may make up there (`0.01`).
const SADDLE_PART: f64 = 0.01;

/// The pin's curve-cache angular tolerance, in degrees: the most a leaf of the curve's tree
/// turns (`make_curve_cache`, `angle_tol_deg = 15.0`, "15 degrees might be ok").
const LEAF_TURN_DEG: f64 = 15.0;

/// How a curve stands off a surface at one parameter ([`Search::off`]).
#[derive(Debug, Clone, Copy)]
pub(super) struct Off {
    /// The parameter.
    pub(super) t: f64,
    /// The signed distance along the surface's normal at the foot.
    d: f64,
    /// How fast that distance grows with the parameter: the curve's direction along that normal,
    /// as the foot's own move is square to it.
    slope: f64,
    /// The foot.
    pub(super) foot: Point2,
}

/// Two parameters a value changes sign between, closed in on by the Illinois rule: the chord's
/// zero, the value at an end kept twice in a row halved.
#[derive(Debug, Clone, Copy)]
struct Closing {
    /// Each end's parameter, in order, and its value.
    ends: [[f64; 2]; 2],
    /// Whether the end moved last was the first.
    moved_first: Option<bool>,
}

impl Closing {
    fn new(lo: [f64; 2], hi: [f64; 2]) -> Self {
        Self {
            ends: [lo, hi],
            moved_first: None,
        }
    }

    /// The next parameter to read; `None` where no number lies between the ends. The chord's zero
    /// can round to an end though numbers lie between (values `-1e-20` and `1` at `1` and `2`):
    /// then the number next to that end. So the ends come nearer at every step, and an end that
    /// stays halves its value, which soon brings the zero off the other.
    fn zero(&self) -> Option<f64> {
        let [[lo, a], [hi, b]] = self.ends;
        let (first, last) = (lo.next_up(), hi.next_down());
        let m = lo + (hi - lo) * (a / (a - b));
        (first <= last && m.is_finite()).then(|| m.clamp(first, last))
    }

    /// Puts the end of `value`'s sign at `m`, and says whether that is the first.
    fn take(&mut self, m: f64, value: f64) -> bool {
        let [lo, hi] = &mut self.ends;
        let first = (value < 0.0) == (lo[1] < 0.0);
        let (end, other) = if first { (lo, hi) } else { (hi, lo) };
        *end = [m, value];
        if self.moved_first == Some(first) {
            other[1] *= 0.5;
        }
        self.moved_first = Some(first);
        first
    }
}

/// Parameters found so far, asked for one between two others.
#[derive(Debug, Default)]
struct Found(BTreeSet<InOrder>);

/// A number in the order of the numbers.
#[derive(Debug, Clone, Copy)]
pub(super) struct InOrder(pub(super) f64);

impl Ord for InOrder {
    fn cmp(&self, o: &Self) -> Ordering {
        self.0.total_cmp(&o.0)
    }
}

impl PartialOrd for InOrder {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

impl PartialEq for InOrder {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o).is_eq()
    }
}

impl Eq for InOrder {}

impl Found {
    fn add(&mut self, roots: &[Root]) {
        self.0.extend(roots.iter().map(|r| InOrder(r.t)));
    }

    /// Whether one lies between `lo` and `hi`, neither of them counted.
    fn between(&self, lo: f64, hi: f64) -> bool {
        self.0
            .range((Bound::Excluded(InOrder(lo)), Bound::Unbounded))
            .find(|p| p.0 > lo)
            .is_some_and(|p| p.0 < hi)
    }
}

/// How two roots next to each other along the curve lie ([`Search::between`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Between {
    /// They are one place: within `tol` of each other, the curve proved to stay by the surface.
    Same,
    /// The curve is not known to be off the surface between them.
    OneRun,
    /// The curve is more than `tol` off the surface half way between them.
    Apart,
    /// It is off it at a place between them that it was seen at, or, for two within `tol` of each
    /// other, by proof.
    Seen,
    /// Neither is shown: it was seen off the surface between them, but maybe off another part of
    /// it, or proved off it at a place it was not seen at; or two within `tol` of each other are
    /// proved neither one place nor two.
    Unsure,
}

/// A root the local solves found: the curve's parameter, the surface's, and the distance of
/// the two points.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Root {
    pub(crate) t: f64,
    pub(crate) uv: Point2,
    pub(crate) gap: f64,
}

/// Roots next to each other along the curve that are one place ([`Between::OneRun`]).
#[derive(Debug)]
struct Run {
    /// In the curve's order; one across a closed curve's start begins a turn back.
    roots: Vec<Root>,
    /// Whether what parts it from the run before is a place the curve is known to be off the
    /// surface at ([`Between::Seen`]); before a closed curve's first run comes its last.
    seen: bool,
}

/// The roots as [`Search::read_roots`] reads them.
#[derive(Debug)]
enum Reading {
    /// Every root is one of these hits.
    Hits(Vec<CurveSurfaceHit>),
    /// A run of roots lies on a side line of the extent, which its caller explains.
    SideRun,
    /// The curve's side of the surface is not established beside some root.
    Undecided,
}

/// The patch's clip and the piece of `t` a local solve stays in.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Cell {
    pub(crate) u: Ivl,
    pub(crate) v: Ivl,
    pub(crate) t: Ivl,
}

impl Cell {
    pub(crate) fn clamp(&self, uv: Point2) -> Point2 {
        Point2::new(
            uv.x.clamp(self.u.lo, self.u.hi),
            uv.y.clamp(self.v.lo, self.v.hi),
        )
    }

    pub(crate) fn holds(&self, uv: Point2) -> bool {
        self.u.lo <= uv.x && uv.x <= self.u.hi && self.v.lo <= uv.y && uv.y <= self.v.hi
    }

    pub(crate) fn mid(&self) -> Point2 {
        Point2::new(self.u.mid(), self.v.mid())
    }
}

/// The diagonal of a box.
fn diagonal(b: &Extent3d) -> f64 {
    b.size().length()
}

/// Whether a piece of the curve in the box `b` is more than twice as big as a part of the
/// surface in the box `with`; one without a box is not told so.
fn much_bigger(b: Option<Extent3d>, with: &Extent3d) -> bool {
    b.is_some_and(|b| diagonal(&b) > 2.0 * diagonal(with))
}

/// Why the equations of a local solve have no value at a point.
#[derive(Debug)]
enum NoValue {
    /// The search's work ran out: the solve ends.
    Halt(Halt),
    /// The surface has no point there: a failed evaluation.
    OffSurface,
}

impl fmt::Display for NoValue {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Halt(_) => "the search stopped",
            Self::OffSurface => "no surface point",
        })
    }
}

impl EvalError for NoValue {
    fn ends_solve(&self) -> bool {
        matches!(self, Self::Halt(_))
    }

    fn passes_through(&self) -> bool {
        self.ends_solve()
    }

    fn never_ignored(&self) -> bool {
        self.ends_solve()
    }
}

/// The pin's local curve-surface solve on one NURBS surface (`Surface::local_curve_intersect`,
/// floating point, nothing proved): shared by the curve search's sampled arm ([`Search::seeded`])
/// and the ray fire's ([`crate::nurbs_ray`], row PF3769), each charging its own steps.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Local<'a> {
    /// The surface.
    pub(crate) n: &'a NurbsSurface<3>,
    /// The curve.
    pub(crate) c: &'a Curve,
    /// The distance within which a pair is a root.
    pub(crate) tol: f64,
}

impl Local<'_> {
    /// `Surface::local_curve_intersect` in the cell from `(uv, t)`: Newton on `S - C`
    /// ([`Self::point_match`]), then where the curve lies near the tangent plane the closest
    /// pair where it is nearer; a root within `tol` or none; and where that pair stands
    /// midway between two shallow crossings, a root from one of them ([`Self::saddle_seeds`]).
    pub(crate) fn local_solve(
        &self,
        cell: &Cell,
        uv: Point2,
        t: f64,
        tick: &mut dyn FnMut() -> Result<(), Halt>,
    ) -> Result<Option<Root>, Halt> {
        let guess = (cell.clamp(uv), t.clamp(cell.t.lo, cell.t.hi));
        let met = self.point_match(cell, guess, tick)?;
        let (mut uv, mut t) = met.unwrap_or(guess);
        let mut gap = self.gap(uv, t);
        if self.near_tangent_plane(uv, t)
            && let Some(near) = self.closest_pair(cell, uv, t, tick)?
        {
            // Where Newton met nothing, a closest pair within `tol` is its next guess, and one
            // farther off is dropped: the solve goes on from where it began.
            let near_gap = self.gap(near.0, near.1);
            let better = match met {
                Some(_) => Some(near),
                None if near_gap < self.tol => {
                    Some(self.point_match(cell, near, tick)?.unwrap_or(near))
                }
                None => None,
            };
            if let Some(better) = better {
                let gap2 = self.gap(better.0, better.1);
                if gap2 < gap {
                    ((uv, t), gap) = (better, gap2);
                }
            }
            if gap >= self.tol {
                let foot = self.foot_at(cell, uv, t, tick)?;
                for seed in self.saddle_seeds(cell, foot, t).into_iter().flatten() {
                    if let Some(met) = self.point_match(cell, seed, tick)? {
                        let gap2 = self.gap(met.0, met.1);
                        if gap2 < self.tol {
                            ((uv, t), gap) = (met, gap2);
                            break;
                        }
                    }
                }
            }
        }
        Ok((gap < self.tol).then_some(Root { t, uv, gap }))
    }

    /// The pin's `cs_intersect_local_solve`: `S(u, v) - C(t) = 0` from `guess` by its
    /// [`LocalSolveNd`], held in the cell. A step that leaves the cell is cut to it, one that
    /// makes the gap no smaller is shortened and at last reversed: a plain clamped step sticks
    /// at the cell's end when the first one points past it. At a surface's pole a partial
    /// vanishes and the solve ends where it stands (the pin reads a higher derivative there).
    fn point_match(
        &self,
        cell: &Cell,
        guess: (Point2, f64),
        tick: &mut dyn FnMut() -> Result<(), Halt>,
    ) -> Result<Option<(Point2, f64)>, Halt> {
        let [Some(t), Some(u), Some(v)] =
            [cell.t, cell.u, cell.v].map(|i| Extent1d::new(i.lo, i.hi))
        else {
            return Ok(None);
        };
        let solver = LocalSolveNd {
            domain: [t, u, v].map(ParamDomain::Bounded),
            desired_accuracy: EFF_ZERO / 10.0,
            acceptable_accuracy: 4.0 * self.tol,
            max_iter: LOCAL_STEPS,
            boundary_handler: BoundaryHandler::TotalHits { max: 6 },
            step_cutting: true,
            ..LocalSolveNd::new()
        };
        let equations = |&[t, u, v]: &[f64; 3]| {
            tick().map_err(NoValue::Halt)?;
            let (s, su, sv) = self
                .surface_jet(Point2::new(u, v))
                .ok_or(NoValue::OffSurface)?;
            let c = self.c.jet::<1>(t, Approach::Above);
            let (f, ct) = (s - c.point.to_vec(), c.d[0]);
            Ok((
                [f.x, f.y, f.z],
                [
                    [-ct.x, su.x, sv.x],
                    [-ct.y, su.y, sv.y],
                    [-ct.z, su.z, sv.z],
                ],
            ))
        };
        match solver.solve(equations, [guess.1, guess.0.x, guess.0.y]) {
            Ok(r) => Ok(r.outcome.root().map(|[t, u, v]| (Point2::new(u, v), t))),
            Err(SolveError::Eval(NoValue::Halt(h))) => Err(h),
            // A system with no finite solution finds no root.
            Err(_) => Ok(None),
        }
    }

    /// The surface's point under the curve's at `t`, from `uv`, inside the cell: tangent-plane
    /// steps with `t` held. The saddle's reading needs a pair square to the surface, and
    /// [`Self::closest_pair`], which moves `t` too, has no step where the curve runs level.
    fn foot_at(
        &self,
        cell: &Cell,
        mut uv: Point2,
        t: f64,
        tick: &mut dyn FnMut() -> Result<(), Halt>,
    ) -> Result<Point2, Halt> {
        let p = self.c.point(t);
        for _ in 0..LOCAL_STEPS {
            tick()?;
            let next = cell.clamp(self.tangent_drop(uv, p));
            let step = (next.x - uv.x).abs().max((next.y - uv.y).abs());
            uv = next;
            if step.is_nan() || step <= EFF_ZERO {
                break;
            }
        }
        Ok(uv)
    }

    /// The pin's `saddle_crossing_seeds`: guesses at the two crossings either side of a pair
    /// where the curve, having dipped through the surface, runs level with it and bends back;
    /// Newton gets no direction there. The curve's height over the surface is taken to second
    /// order along the curve; none where it bends away (a closest approach), is not level, or
    /// the pair is not square to the surface. The nearer crossing first, each inside the cell.
    fn saddle_seeds(&self, cell: &Cell, uv: Point2, t: f64) -> [Option<(Point2, f64)>; 2] {
        self.saddle_roots(uv, t).map_or([None; 2], |(rate, dts)| {
            dts.map(|dt| {
                let at = Point2::new(uv.x + rate.x * dt, uv.y + rate.y * dt);
                let t = t + dt;
                (cell.t.lo <= t && t <= cell.t.hi && cell.holds(at)).then_some((at, t))
            })
        })
    }

    /// [`Self::saddle_seeds`]' crossings: the surface parameters' rate along the curve, and
    /// the two steps of `t`.
    fn saddle_roots(&self, uv: Point2, t: f64) -> Option<(Point2, [f64; 2])> {
        let c = self.c.jet::<2>(t, Approach::Above);
        let [c1, c2] = c.d;
        let j = self.n.jet::<2>(uv.to_array(), [Approach::Above; 2]).ok()?;
        let p = |i, k| j.get(i, k).map(|a: [f64; 3]| Vec3::new(a[0], a[1], a[2]));
        let (su, sv) = (p(1, 0)?, p(0, 1)?);
        let n = su.cross(sv).normalized()?;
        let (g_uu, g_uv, g_vv) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = g_uu * g_vv - g_uv * g_uv;
        if !(det.is_finite() && det > EFF_ZERO_SQ * (g_uu * g_vv).max(1.0)) {
            return None;
        }
        let (b_u, b_v) = (c1.dot(su), c1.dot(sv));
        let rate = Point2::new(
            (g_vv * b_u - g_uv * b_v) / det,
            (g_uu * b_v - g_uv * b_u) / det,
        );
        let off = c.point.to_vec() - p(0, 0)?;
        let h = off.dot(*n);
        let slope = c1.dot(*n);
        let bend = p(2, 0)? * (rate.x * rate.x)
            + p(1, 1)? * (2.0 * rate.x * rate.y)
            + p(0, 2)? * (rate.y * rate.y);
        let bend = (c2 - bend).dot(*n);
        let level = slope.abs() <= SADDLE_SLOPE * c1.length()
            && slope * slope < SADDLE_PART * (-2.0 * h * bend);
        if !(level && h * bend < 0.0 && (off - *n * h).length() <= self.tol) {
            return None;
        }
        let root = (slope * slope - 2.0 * h * bend).sqrt();
        let (a, b) = ((-slope - root) / bend, (-slope + root) / bend);
        Some((rate, if b.abs() < a.abs() { [b, a] } else { [a, b] }))
    }

    /// The closest pair of the curve's piece and the patch's clip near `(uv, t)` (the pin's
    /// `local_curve_solve` with `Minimize`): Newton on the gradient of half the squared gap
    /// in `(u, v, t)` together, its Gauss-Newton part where the full Hessian is not positive,
    /// clamped to the cell.
    fn closest_pair(
        &self,
        cell: &Cell,
        uv: Point2,
        t: f64,
        tick: &mut dyn FnMut() -> Result<(), Halt>,
    ) -> Result<Option<(Point2, f64)>, Halt> {
        let (mut uv, mut t) = (uv, t);
        for _ in 0..LOCAL_STEPS {
            tick()?;
            let Ok(j) = self.n.jet::<2>(uv.to_array(), [Approach::Above; 2]) else {
                return Ok(None);
            };
            let p = |i, k| j.get(i, k).map(|a: [f64; 3]| Vec3::new(a[0], a[1], a[2]));
            let (Some(s), Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) =
                (p(0, 0), p(1, 0), p(0, 1), p(2, 0), p(1, 1), p(0, 2))
            else {
                return Ok(None);
            };
            let c = self.c.jet::<2>(t, Approach::Above);
            let (ct, ctt) = (c.d[0], c.d[1]);
            let r = s - c.point.to_vec();
            let g = [r.dot(su), r.dot(sv), -r.dot(ct)];
            // J^T J, and with the second-order terms the full Hessian of |r|^2 / 2.
            let gn = [
                [su.dot(su), su.dot(sv), -su.dot(ct)],
                [su.dot(sv), sv.dot(sv), -sv.dot(ct)],
                [-su.dot(ct), -sv.dot(ct), ct.dot(ct)],
            ];
            let mut h = gn;
            h[0][0] += r.dot(suu);
            h[0][1] += r.dot(suv);
            h[1][0] += r.dot(suv);
            h[1][1] += r.dot(svv);
            h[2][2] -= r.dot(ctt);
            let Some(d) = solve_pd(h).or_else(|| solve_pd(gn)).map(|m| m(g)) else {
                return Ok(Some((uv, t)));
            };
            let next_uv = cell.clamp(Point2::new(uv.x - d[0], uv.y - d[1]));
            let next_t = (t - d[2]).clamp(cell.t.lo, cell.t.hi);
            let step = (next_uv.x - uv.x)
                .abs()
                .max((next_uv.y - uv.y).abs())
                .max((next_t - t).abs());
            (uv, t) = (next_uv, next_t);
            let scale = 1.0 + uv.x.abs().max(uv.y.abs()).max(t.abs());
            if step.is_nan() || step <= 4.0 * f64::EPSILON * scale {
                break;
            }
        }
        Ok(Some((uv, t)))
    }

    /// Whether the curve's tangent at `t` lies within [`TANGENT_PLANE_DEG`] of the surface's
    /// tangent plane at `uv`.
    fn near_tangent_plane(&self, uv: Point2, t: f64) -> bool {
        let Some((_, su, sv)) = self.surface_jet(uv) else {
            return false;
        };
        let Some(n) = su.cross(sv).normalized() else {
            return false;
        };
        let Some(d) = self.c.tangent_dir(t, Approach::Above) else {
            return false;
        };
        n.dot(*d).abs() <= fmath::sin(TANGENT_PLANE_DEG.to_radians())
    }

    /// The surface's point and first partials at `uv`.
    pub(crate) fn surface_jet(&self, uv: Point2) -> Option<(Vec3, Vec3, Vec3)> {
        let j = self.n.jet::<1>(uv.to_array(), [Approach::Above; 2]).ok()?;
        let p = |i, k| j.get(i, k).map(|a: [f64; 3]| Vec3::new(a[0], a[1], a[2]));
        Some((p(0, 0)?, p(1, 0)?, p(0, 1)?))
    }

    /// The surface's point at `uv`.
    pub(crate) fn surface_point(&self, uv: Point2) -> Option<Point3> {
        let s = self.n.point(uv.to_array(), [Approach::Above; 2]).ok()?;
        Some(Point3::new(s[0], s[1], s[2]))
    }

    /// The distance from the curve's point at `t` to the surface's at `uv`.
    pub(crate) fn gap(&self, uv: Point2, t: f64) -> f64 {
        self.surface_point(uv)
            .map_or(f64::INFINITY, |s| (s - self.c.point(t)).length())
    }

    /// The pin's `tangent_drop`: `p` dropped to the surface's tangent plane at `uv`, the
    /// parameters of the dropped point in that plane's frame (one Gauss-Newton step).
    pub(crate) fn tangent_drop(&self, uv: Point2, p: Point3) -> Point2 {
        let Some((s, su, sv)) = self.surface_jet(uv) else {
            return uv;
        };
        let r = p.to_vec() - s;
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let (g0, g1) = (r.dot(su), r.dot(sv));
        let det = a * c - b * b;
        if !(det.is_finite() && det != 0.0) {
            return uv;
        }
        let next = Point2::new(
            uv.x + (c * g0 - b * g1) / det,
            uv.y + (a * g1 - b * g0) / det,
        );
        if next.x.is_finite() && next.y.is_finite() {
            next
        } else {
            uv
        }
    }
}

impl Search<'_> {
    /// Every place the curve meets the surface, by the pin's seeds and Newton (module docs),
    /// under the arm's licence, with whether stretches of the curve's drop are among them
    /// (`Owed::CoincidentRange`, as [`Self::stretches`] owes); `None` where the curve's sides
    /// of the surface beside a root are not established, or where a run of roots on
    /// a side line of the extent, away from the curve's ends, is explained neither by a
    /// stretch along the side nor by the curve's drop, a call the certified search answers.
    /// The drop's meetings are asked under `proofs`. A touch whose run reaches a side of the
    /// extent is on that side ([`Self::touches_to_sides`]).
    pub(super) fn seeded(
        &self,
        licence: &Licence<'_>,
        proofs: Proofs,
        budget: &mut Budget,
    ) -> Result<Option<(Vec<CurveSurfaceHit>, bool)>, Halt> {
        let mut roots = Vec::new();
        // The roots' parameters, and the places the curve was seen off the surface at, on both
        // sides of a crossing.
        let (mut found, mut seen) = (Found::default(), Vec::new());
        let leaves = super::leaves::Leaves::of(self.n, self.hulls);
        for job in &self.patches.jobs {
            // A patch without a box cannot be left out: the certified search answers.
            let hull = self.hulls.get(job.hull);
            let Some(patch_box) = hull.and_then(super::super::hull::Hull::bbox) else {
                return Ok(None);
            };
            let Some(patch_box) = patch_box.expanded(self.tol) else {
                return Ok(None);
            };
            if !self.may_meet(&patch_box) {
                continue;
            }
            // The curve is met with the whole patch first: most patches of a surface are far
            // from it, and their leaves are never made.
            let mut near = Vec::new();
            for t in self.job_ranges(job) {
                let mut todo = vec![(t, self.piece_box(t))];
                while let Some((p, b)) = todo.pop() {
                    self.tick(budget)?;
                    if b.is_some_and(|b| b.intersect(patch_box).is_none()) {
                        continue;
                    }
                    if let Some(halves) = self.halved(p, b, &patch_box) {
                        todo.extend(halves);
                    } else {
                        near.push((p, b, t));
                    }
                }
            }
            if near.is_empty() {
                continue;
            }
            let Some(cut) = leaves.patch(self.n, self.hulls, job.hull, self.stop)? else {
                return Ok(None);
            };
            for leaf in cut {
                self.tick(budget)?;
                let Some(leaf_box) = leaf.bbox.expanded(self.tol) else {
                    continue;
                };
                let Some([u, v]) = self.leaf_clip(job, leaf.uv) else {
                    continue;
                };
                if !self.may_meet(&leaf_box) {
                    continue;
                }
                let mut todo: Vec<_> = near.iter().rev().copied().collect();
                while let Some((t, b, whole)) = todo.pop() {
                    self.tick(budget)?;
                    if b.is_some_and(|b| b.intersect(leaf_box).is_none()) {
                        continue;
                    }
                    if let Some(halves) = self.halved(t, b, &leaf_box) {
                        todo.extend(halves.map(|(h, b)| (h, b, whole)));
                        continue;
                    }
                    let bigger = much_bigger(b, &leaf_box);
                    // The pin's second test of a pair, its boxes each along its own shape: along
                    // the axes the boxes of a leaf and of a curve that passes it aslant meet far
                    // from any crossing.
                    if leaf.turned.is_some_and(|b| self.passes(t, &b)) {
                        continue;
                    }
                    let [pu, pv] = job.clip;
                    let room = Cell {
                        u: pu,
                        v: pv,
                        t: whole,
                    };
                    let cell = Cell { u, v, t };
                    let known = roots.len();
                    self.local_pair(&cell, &room, bigger, &mut roots, budget)?;
                    found.add(roots.get(known..).unwrap_or_default());
                    for [from, to] in self.crossed(t, cell.mid(), budget)?.into_iter().flatten() {
                        seen.extend([from, to]);
                        if let Some(root) = self.missed(from, to, &found, budget)? {
                            found.add(&[root]);
                            roots.push(root);
                        }
                    }
                }
            }
        }
        seen.sort_by(|a, b| a.t.total_cmp(&b.t));
        // A dip's lowest place is in both its parts, and a piece's end in the next piece.
        seen.dedup_by(|a, b| a.t == b.t && a.foot == b.foot);
        self.ends(&mut roots, budget)?;
        // A root on a side line of the extent, away from the curve's ends, may be where the
        // curve runs along the face's edge: the pin's boundary-iso step reads that (row
        // PF2834; `CsiGlobalSolver::local_solve_branch` at a side of continuity C0 or less,
        // `simple_coincidence_checker` of the curve against the side's iso curve).
        let mut sides: Vec<(usize, f64)> = Vec::new();
        for r in &roots {
            if !self.at_end(r.t) {
                for side in self.edge_lines_at(r.uv) {
                    if !sides.contains(&side) {
                        sides.push(side);
                    }
                }
            }
        }
        let mut along = Vec::new();
        for &(axis, at) in &sides {
            along.extend(self.along_side(licence, axis, at, budget)?);
        }
        // The roots a stretch along a side holds are that stretch.
        if !self.outside(&mut roots, &along, budget)? {
            return Ok(None);
        }
        let (mut hits, dropped) = match self.read_roots(roots.clone(), &seen, budget)? {
            Reading::Hits(hits) => (hits, false),
            // perf: such a call pays the seeds and then the certified search (PF6294).
            Reading::Undecided => return Ok(None),
            Reading::SideRun => {
                // A run of roots on a side line that no stretch along the side explains. The pin's
                // combining (`global_curve_intersect_combine_solutions`) reads a run of touching
                // roots at a coincident point as a coincidence, and replaces the solutions by the
                // curve's drop onto the surface (`drop_and_trim_curve`), keeping the other roots:
                // a profile circle along a spindle torus's seam meridian between its apexes (row
                // PF4388). The drop is [`Self::stretches`].
                let drop = self.stretches(proofs, budget)?;
                if drop.is_empty() {
                    return Ok(None);
                }
                if !self.outside(&mut roots, &drop, budget)? {
                    return Ok(None);
                }
                let Reading::Hits(hits) = self.read_roots(roots, &seen, budget)? else {
                    return Ok(None);
                };
                along.extend(drop);
                (hits, true)
            }
        };
        hits.extend(along.into_iter().map(|t| CurveSurfaceHit::Overlap { t }));
        // The points among them were told once by `read_roots`; an overlap is no point's copy.
        hits.sort_by(order);
        let hits = self.touches_to_sides(hits, &seen, budget)?;
        Ok(Some((hits, dropped)))
    }

    /// The part of `job`'s clip on a leaf over `uv` of its patch; a leaf on a side of the patch
    /// goes as far as the clip does, which may reach past the patch (`merge_slivers`). `None`
    /// where the clip only touches the leaf; a clip of no width, a search along one line of the
    /// surface, is on each leaf that holds it, on both sides of a split.
    fn leaf_clip(&self, job: &Job, uv: Extent2d) -> Option<[Ivl; 2]> {
        let whole = self.hulls.get(job.hull)?.uv();
        let part = |clip: Ivl, leaf: [f64; 2], whole: [f64; 2]| {
            let lo = if leaf[0] <= whole[0] {
                clip.lo
            } else {
                clip.lo.max(leaf[0])
            };
            let hi = if leaf[1] >= whole[1] {
                clip.hi
            } else {
                clip.hi.min(leaf[1])
            };
            (lo < hi || (lo == hi && clip.lo == clip.hi)).then(|| Ivl::new(lo, hi))
        };
        let [cu, cv] = job.clip;
        Some([
            part(cu, [uv.x_min(), uv.x_max()], [whole.x_min(), whole.x_max()])?,
            part(cv, [uv.y_min(), uv.y_max()], [whole.y_min(), whole.y_max()])?,
        ])
    }

    /// `roots` without those a stretch of `stretches` holds: inside it (on a closed curve,
    /// also a turn on, as [`Self::stretches`] joins one across the start), or not [`Gate::apart`](super::Gate::apart) from
    /// one of its ends with the curve by the face from there on to it ([`Self::one_visit`]).
    /// `false` where that is proved neither way: the certified search's to answer.
    fn outside(
        &self,
        roots: &mut Vec<Root>,
        stretches: &[Extent1d],
        budget: &mut Budget,
    ) -> Result<bool, Halt> {
        let gate = self.gate();
        let ends: Vec<_> = (stretches.iter())
            .map(|t| (t, [t.min(), t.max()].map(|e| gate.place(e))))
            .collect();
        let mut kept = Vec::with_capacity(roots.len());
        'roots: for r in roots.drain(..) {
            let here = gate.place(r.t);
            for (t, ends) in &ends {
                let holds = |at: Ivl| t.min() <= at.lo && at.hi <= t.max();
                if holds(Ivl::from(r.t)) || (self.closed && holds(a_turn_on(r.t))) {
                    continue 'roots;
                }
                for end in ends {
                    if gate.apart(end, &here, budget)? {
                        continue;
                    }
                    let e = end.t;
                    let near = [(self, r.uv.to_array())];
                    match self.one_visit([e.min(r.t), e.max(r.t)], &near, budget)? {
                        Some(true) => continue 'roots,
                        Some(false) => {}
                        None => return Ok(false),
                    }
                }
            }
            kept.push(r);
        }
        *roots = kept;
        Ok(true)
    }

    /// Whether `t` is at an end of an open curve's range (within the touch).
    fn at_end(&self, t: f64) -> bool {
        let (lo_end, hi_end) = (self.ce.min(), self.ce.max());
        let touch = TOUCH_REL * (lo_end.abs().max(hi_end.abs()) + 1.0);
        !self.closed && (t <= lo_end + touch || t >= hi_end - touch)
    }

    /// The stretch of the curve along the side of the extent where parameter `axis` is `at`,
    /// as the pin's `Curve::simple_coincidence_checker` finds one between the curve and the
    /// side's iso curve: each end of either curve dropped to the other by a local solve from
    /// its middle, the drops within `tol` kept in the curve's order, and where the first and
    /// last span both curves the sampled gap between them (`curve_max_distance_between` at
    /// the larger degree plus 3 points, [`sampled_curve_curve_gap`]) within `tol`. `None`
    /// where the drops give a point or none (the root on the side is then read with the
    /// others) or the curves part between them.
    fn along_side(
        &self,
        licence: &Licence<'_>,
        axis: usize,
        at: f64,
        budget: &mut Budget,
    ) -> Result<Option<Extent1d>, Halt> {
        let (dir, other) = if axis == 0 {
            (ParamAxis::U, self.clip[1])
        } else {
            (ParamAxis::V, self.clip[0])
        };
        let Ok(iso) = self.n.iso(dir, at) else {
            return Ok(None);
        };
        let iso = Curve::Nurbs(Arc::new(iso));
        let ce = Ivl::new(self.ce.min(), self.ce.max());
        let s = Ivl::new(other.lo, other.hi);
        let mut drops: Vec<(f64, f64)> = Vec::with_capacity(4);
        let drop = |on: &Curve, range: Ivl, p: Point3, budget: &mut Budget| {
            let t = newton_foot(on, p, range, range.mid(), &mut || self.tick(budget))?;
            Ok::<_, Halt>(((on.point(t) - p).length() < self.tol).then_some(t))
        };
        // The pin's order: the curve's start on the iso, the iso's start and end on the
        // curve, the curve's end on the iso.
        if let Some(u) = drop(&iso, s, self.c.point(ce.lo), budget)? {
            drops.push((ce.lo, u));
        }
        for end in [s.lo, s.hi] {
            if let Some(t) = drop(self.c, ce, iso.point(end), budget)? {
                drops.push((t, end));
            }
        }
        if let Some(u) = drop(&iso, s, self.c.point(ce.hi), budget)? {
            drops.push((ce.hi, u));
        }
        drops.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (Some(&first), Some(&last)) = (drops.first(), drops.last()) else {
            return Ok(None);
        };
        let (Some(t), Some(u)) = (
            Extent1d::new(first.0, last.0),
            Extent1d::new(first.1.min(last.1), first.1.max(last.1)),
        ) else {
            return Ok(None);
        };
        if drops.len() < 2 || t.length() < EFF_ZERO || u.length() < EFF_ZERO {
            return Ok(None);
        }
        let gap = sampled_curve_curve_gap(
            licence,
            (&iso, &u),
            (self.c, &t),
            CurveGapSamples::coincidence(&iso, self.c),
            Some(self.tol),
            budget,
            self.stop,
        )
        .map_err(|e| match e {
            CurveError::Exhausted(x) => Halt::Exhausted(x),
            CurveError::Stopped => Halt::Stopped,
            _ => Halt::Defect("a side's gap from the curve"),
        })?;
        Ok(gap.filter(|g| g.mm() <= self.tol).map(|_| t))
    }

    /// The halves of the curve's piece `t` in the box `b`, the later first, with their boxes,
    /// where it is halved to be paired with a part of the surface in the box `with`: the curve's
    /// tree as the pin's curve cache holds it, descended as its global solver does, a piece that
    /// turns more than a leaf may, or is much bigger than the part.
    fn halved(
        &self,
        t: Ivl,
        b: Option<Extent3d>,
        with: &Extent3d,
    ) -> Option<[(Ivl, Option<Extent3d>); 2]> {
        if !much_bigger(b, with) && self.turn_deg(t) <= LEAF_TURN_DEG {
            return None;
        }
        let [a, z] = super::halves(t)?;
        Some([z, a].map(|h| (h, self.span_box(h))))
    }

    /// The box of the curve over the piece `t`: a NURBS piece's control-hull box, else the
    /// curve's enclosure over it.
    fn piece_box(&self, t: Ivl) -> Option<Extent3d> {
        if let Curve::Nurbs(_) = self.c {
            return self
                .pieces
                .iter()
                .find(|(p, _)| p.lo == t.lo && p.hi == t.hi)
                .and_then(|(_, b)| *b);
        }
        self.span_box(t)
    }

    /// How far the curve turns over `t`, in degrees: the angles between its tangents at the
    /// ends and the middle, added (a 15-degree leaf's test, as the pin's tessellation reads
    /// a span's turn at its ends and middle).
    fn turn_deg(&self, t: Ivl) -> f64 {
        let d = |t: f64| self.c.jet::<1>(t, Approach::Above).d[0];
        let (a, m, b) = (d(t.lo), d(0.5 * (t.lo + t.hi)), d(t.hi));
        let angle = |x: Vec3, y: Vec3| {
            let (nx, ny) = (x.length(), y.length());
            if nx > 0.0 && ny > 0.0 {
                fmath::acos((x.dot(y) / (nx * ny)).clamp(-1.0, 1.0)).to_degrees()
            } else {
                0.0
            }
        };
        angle(a, m) + angle(m, b)
    }

    /// The box of the curve's enclosure over `t`.
    fn span_box(&self, t: Ivl) -> Option<Extent3d> {
        let p = self.c.point_over(t);
        Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)
    }

    /// Whether the curve over `t` stays farther than the tolerance from the leaf in the box
    /// `leaf`, told by a face plane of that box or of the piece's own, along its chord
    /// (`pseudo_box.are_disjoint` in `SmCSIGlobalSolver::LocalSolve`). `false` where not told.
    fn passes(&self, t: Ivl, leaf: &PseudoBox) -> bool {
        let own = || {
            let (points, rounding) = self.c.hull_points(t.lo, t.hi)?;
            let (first, last) = (*points.first()?, *points.last()?);
            let bow = *points.get(points.len() / 2)? - first;
            let [x, y, z] = (last - first).make_unit_ortho_vectors(Some(bow)).ok()?;
            PseudoBox::bounding(BoxBasis::new(*x, *y, *z)?, points)?.expanded(self.tol + rounding)
        };
        own().is_some_and(|b| b.are_disjoint(leaf))
    }

    /// `SmCSIGlobalSolver::LocalSolve` on one patch and one piece of the curve: the pin's
    /// guesses, each solved locally; each within `room`, the whole patch's clip and
    /// curve piece: a leaf is where a solve starts, not where it must end (row PF8448: a crossing
    /// 6e-4 from a corner of four leaves was met from none of them, held in its own).
    fn local_pair(
        &self,
        cell: &Cell,
        room: &Cell,
        bigger: bool,
        roots: &mut Vec<Root>,
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        let mid = cell.mid();
        let mut t = cell.t.mid();
        if bigger && let Some(p) = self.surface_point(mid) {
            t = self.curve_foot(p, cell.t, t, budget)?;
        }
        let mut uv = self.tangent_drop(mid, self.c.point(t));
        let mut guesses = vec![(uv, t)];
        if !cell.holds(uv) {
            if bigger {
                uv = cell.clamp(uv);
                if let Some(p) = self.surface_point(uv) {
                    let t2 = self.curve_foot(p, cell.t, cell.t.mid(), budget)?;
                    let uv2 = cell.clamp(self.tangent_drop(uv, self.c.point(t2)));
                    guesses.push((uv2, t2));
                }
            } else {
                t = cell.t.lo;
                uv = self.tangent_drop(mid, self.c.point(t));
                if !cell.holds(uv) {
                    t = cell.t.hi;
                    uv = self.tangent_drop(mid, self.c.point(t));
                    if !cell.holds(uv) {
                        t = cell.t.mid();
                        uv = cell.clamp(self.tangent_drop(mid, self.c.point(t)));
                        for f in [0.5, 0.0, 1.0] {
                            guesses.push((mid, cell.t.lo + f * (cell.t.hi - cell.t.lo)));
                        }
                    }
                }
            }
        }
        if let Some(first) = guesses.first_mut() {
            *first = (uv, t);
        }
        for (uv, t) in guesses {
            if let Some(r) = self.local_solve(room, uv, t, budget)? {
                roots.push(r);
            }
        }
        Ok(())
    }

    /// The local solve of the search's curve and surface ([`Local`]).
    pub(super) fn local(&self) -> Local<'_> {
        Local {
            n: self.n,
            c: self.c,
            tol: self.tol,
        }
    }

    /// [`Local::local_solve`], charged as the search's steps.
    fn local_solve(
        &self,
        cell: &Cell,
        uv: Point2,
        t: f64,
        budget: &mut Budget,
    ) -> Result<Option<Root>, Halt> {
        self.local()
            .local_solve(cell, uv, t, &mut || self.tick(budget))
    }

    /// [`Local::surface_point`].
    fn surface_point(&self, uv: Point2) -> Option<Point3> {
        self.local().surface_point(uv)
    }

    /// [`Local::gap`].
    fn gap(&self, uv: Point2, t: f64) -> f64 {
        self.local().gap(uv, t)
    }

    /// [`Local::tangent_drop`].
    fn tangent_drop(&self, uv: Point2, p: Point3) -> Point2 {
        self.local().tangent_drop(uv, p)
    }

    /// The parameter in `range` of the curve's point nearest `p`, by Gauss-Newton from `t`
    /// (the pin's `Curve::local_point_solve` with `Minimize`).
    fn curve_foot(&self, p: Point3, range: Ivl, t: f64, budget: &mut Budget) -> Result<f64, Halt> {
        newton_foot(self.c, p, range, t, &mut || self.tick(budget))
    }

    /// `LocalSolve`'s span ends: each end of the curve that is an end of its extent, dropped to
    /// the surface from the middle of each patch whose box holds its point; the nearest foot
    /// within `tol` is a root.
    fn ends(&self, roots: &mut Vec<Root>, budget: &mut Budget) -> Result<(), Halt> {
        if self.closed {
            return Ok(());
        }
        for t in [self.ce.min(), self.ce.max()] {
            if !(self.range.lo <= t && t <= self.range.hi) {
                continue;
            }
            roots.extend(self.nearest_foot(t, self.tol, budget)?);
        }
        Ok(())
    }

    /// The nearest foot of the curve's point at `t`, dropped from the middle of each patch whose box
    /// holds it, where it is nearer than `within`.
    pub(super) fn nearest_foot(
        &self,
        t: f64,
        within: f64,
        budget: &mut Budget,
    ) -> Result<Option<Root>, Halt> {
        let p = self.c.point(t);
        let mut best: Option<Root> = None;
        for job in &self.patches.jobs {
            let held = self
                .hulls
                .get(job.hull)
                .and_then(super::super::hull::Hull::bbox)
                .and_then(|b| b.expanded(self.tol))
                .is_some_and(|b| b.contains_point(p, 0.0));
            if !held {
                continue;
            }
            self.tick(budget)?;
            let start = Point2::new(job.clip[0].mid(), job.clip[1].mid());
            let Some(foot) = self.float_foot(t, start.to_array()) else {
                continue;
            };
            let uv = Point2::new(foot[0], foot[1]);
            let gap = self.gap(uv, t);
            if gap < within && best.is_none_or(|b| gap < b.gap) {
                best = Some(Root { t, uv, gap });
            }
        }
        Ok(best)
    }

    /// The curve's signed distance at `t` from the surface along its normal at the foot found
    /// from `uv`: `None` where no foot or normal is had, or the distance is no larger than the
    /// rounding of the two points it is between (a few ulps of their coordinates), whose sign
    /// says nothing.
    fn side_at(&self, t: f64, uv: Point2) -> Option<f64> {
        /// Ulps of the points' largest coordinate.
        const ROUNDING: f64 = 16.0 * f64::EPSILON;
        let foot = self.float_foot(t, uv.to_array())?;
        let (n, _) = self.float_normal(foot)?;
        let s = self.surface_point(Point2::new(foot[0], foot[1]))?;
        let p = self.c.point(t);
        let big = [p.x, p.y, p.z, s.x, s.y, s.z]
            .into_iter()
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        let d = (p - s).dot(n);
        (d.is_finite() && d.abs() > ROUNDING * big).then_some(d)
    }

    /// The parts of the piece `t` that the curve is seen to cross the surface in: at each part's two
    /// ends it is more than `tol` off the surface, on the two sides of it. Read where the distance
    /// falls from the piece's start. Where the piece's two ends are on the two sides, that is the
    /// piece. Where they are on one side and the distance falls from the end as well, the curve
    /// turns between them: the turn is closed in on by the slope's sign (the Illinois rule) until
    /// the curve is seen past the surface, which parts the piece in two, or what is left of it is
    /// too short to come there.
    ///
    /// None too where a foot lies on the extent's rim: there the curve may be past the surface's
    /// end, and the side says nothing.
    // perf: one foot a piece, a second where the distance falls from its start, more only where
    // it falls from its end as well.
    fn crossed(
        &self,
        t: Ivl,
        start: Point2,
        budget: &mut Budget,
    ) -> Result<[Option<[Off; 2]>; 2], Halt> {
        let clear = |o: Option<Off>| o.filter(|o| o.d.abs() > self.tol);
        let Some(a) = clear(self.off(t.lo, Approach::Above, start, budget)?) else {
            return Ok([None; 2]);
        };
        let up = a.d.signum();
        if up * a.slope >= 0.0 {
            return Ok([None; 2]);
        }
        let Some(b) = clear(self.off(t.hi, Approach::Below, start, budget)?) else {
            return Ok([None; 2]);
        };
        if up * b.d < 0.0 {
            return Ok([Some([a, b]), None]);
        }
        if up * b.slope <= 0.0 {
            return Ok([None; 2]);
        }
        let mut turn = Closing::new([a.t, up * a.slope], [b.t, up * b.slope]);
        let (mut foot, mut height) = (a.foot, (up * a.d).max(up * b.d));
        loop {
            // No place of the piece left is lower than the last height less the way to it.
            let Some(m) = turn
                .zero()
                .filter(|_| height - self.long(&turn) <= -self.tol)
            else {
                return Ok([None; 2]);
            };
            let Some(at) = self.off(m, Approach::Above, foot, budget)? else {
                return Ok([None; 2]);
            };
            (foot, height) = (at.foot, up * at.d);
            if height < -self.tol {
                return Ok([Some([a, at]), Some([at, b])]);
            }
            turn.take(m, up * at.slope);
        }
    }

    /// The crossing between two places of the curve on the two sides of the surface
    /// ([`Self::closed_in`]) where none of the roots `found` so far lies between them.
    fn missed(
        &self,
        from: Off,
        to: Off,
        found: &Found,
        budget: &mut Budget,
    ) -> Result<Option<Root>, Halt> {
        self.tick(budget)?;
        if found.between(from.t, to.t) {
            return Ok(None);
        }
        self.closed_in(from, to, budget)
    }

    /// The crossing between two places of the curve on the two sides of the surface, each more
    /// than `tol` off it: closed in on by the height's sign (the Illinois rule) to within `tol`,
    /// then solved locally from there, between the two. The pin's guesses may miss it, or come to
    /// another crossing. `None` where a foot lies on the extent's rim, and where the two
    /// heights are farther apart than the curve between them is long: the foot has gone from one
    /// part of the surface to another there, and nothing is crossed.
    fn closed_in(&self, from: Off, to: Off, budget: &mut Budget) -> Result<Option<Root>, Halt> {
        // The foot may stand on another patch than the pair's.
        let [u, v] = self.clip;
        let t = Ivl::new(from.t, to.t);
        let mut gap = Closing::new([from.t, from.d], [to.t, to.d]);
        let (mut heights, mut foot) = ([from.d, to.d], from.foot);
        loop {
            let apart = (heights[0] - heights[1]).abs();
            let Some(m) = gap.zero().filter(|_| apart - self.tol <= self.long(&gap)) else {
                return Ok(None);
            };
            let Some(at) = self.off(m, Approach::Above, foot, budget)? else {
                return Ok(None);
            };
            if at.d.abs() < self.tol {
                return self.local_solve(&Cell { u, v, t }, at.foot, m, budget);
            }
            foot = at.foot;
            let [before, after] = &mut heights;
            *(if gap.take(m, at.d) { before } else { after }) = at.d;
        }
    }

    /// The most the curve can go between the two parameters `c` holds: its box's diagonal.
    fn long(&self, c: &Closing) -> f64 {
        self.span_box(Ivl::new(c.ends[0][0], c.ends[1][0]))
            .map_or(f64::INFINITY, |b| diagonal(&b))
    }

    /// How the curve stands off the surface at `t`, its foot found from `uv`: `None` where the
    /// foot lies on the extent's rim. The slope is read on `side` of `t`.
    fn off(
        &self,
        t: f64,
        side: Approach,
        uv: Point2,
        budget: &mut Budget,
    ) -> Result<Option<Off>, Halt> {
        self.tick(budget)?;
        let [cu, cv] = self.clip;
        let inside = |[u, v]: &[f64; 2]| cu.lo < *u && *u < cu.hi && cv.lo < *v && *v < cv.hi;
        Ok((|| {
            let foot = self.float_foot(t, uv.to_array()).filter(inside)?;
            let (n, _) = self.float_normal(foot)?;
            let foot = Point2::new(foot[0], foot[1]);
            let j = self.c.jet::<1>(t, side);
            let (d, slope) = ((j.point - self.surface_point(foot)?).dot(n), j.d[0].dot(n));
            (d.is_finite() && slope.is_finite()).then_some(Off { t, d, slope, foot })
        })())
    }

    /// The parameter `side` of `r` its side of the surface is read at: where the curve's slope
    /// against the surface there takes it twice `tol` off, no farther than `limit` (its middle
    /// to the next run, or the curve's end); the next parameter where that step rounds away.
    /// `None` where no parameter lies between `r` and `limit`.
    fn beside(&self, r: &Root, side: Approach, limit: f64) -> Option<f64> {
        let slope = self
            .float_normal(r.uv.to_array())
            .map_or(0.0, |(n, _)| self.c.jet::<1>(r.t, side).d[0].dot(n));
        // Infinite where the curve runs along the tangent plane: then the limit.
        let off = 2.0 * self.tol / slope.abs();
        let off = if off.is_finite() { off } else { f64::INFINITY };
        match side {
            Approach::Below => {
                let t = (r.t - off).max(limit).min(r.t.next_down());
                (limit <= t).then_some(t)
            }
            Approach::Above => {
                let t = (r.t + off).min(limit).max(r.t.next_up());
                (t <= limit).then_some(t)
            }
        }
    }

    /// Whether `uv` lies within `tol` of a side line of the extent that is no seam
    /// ([`Search::past_side`]'s rule: across a side where the surface closes on itself the
    /// surface goes on): its point within `tol` of the point on that side at its other
    /// parameter.
    fn edge_lines_at(&self, uv: Point2) -> Vec<(usize, f64)> {
        let d = self.n.domain();
        let ends = [d.x_interval(), d.y_interval()];
        let Some(p) = self.surface_point(uv) else {
            return Vec::new();
        };
        let near = |q: Point2| {
            self.surface_point(q)
                .is_some_and(|q| (q - p).length() <= self.tol)
        };
        let mut lines = Vec::new();
        for (a, (c, e)) in self.clip.iter().zip(ends).enumerate() {
            let seam = self.joined.get(a).copied().flatten().is_some();
            let on = |x: f64| {
                let q = if a == 0 {
                    Point2::new(x, uv.y)
                } else {
                    Point2::new(uv.x, x)
                };
                near(q)
            };
            if !(seam && c.lo <= e.min()) && on(c.lo) {
                lines.push((a, c.lo));
            }
            if !(seam && c.hi >= e.max()) && on(c.hi) {
                lines.push((a, c.hi));
            }
        }
        lines
    }

    /// Joins a closed curve's last run to its first where they are one across its start, as
    /// [`Search::answer`] joins its runs there: the last run's roots, a turn back, before the
    /// first's, the start itself (read at both ends of the turn) once; where they are not, how the
    /// two lie ([`Self::joins`]). The joined run comes after what the last one came after, and is
    /// parted from it as that was, also where none of the last one's roots is kept. `first_raw` and
    /// `last_raw` are the roots nearest the start either side, whichever root stands for each.
    // perf: one foot more a closed curve whose roots are two runs or more, two more where they join
    fn join_across_start(
        &self,
        runs: &mut Vec<Run>,
        [first_raw, last_raw]: [&Root; 2],
        seen: &[Off],
        budget: &mut Budget,
    ) -> Result<Between, Halt> {
        let (Some(last), [head, .., tail]) = (runs.len().checked_sub(1), runs.as_slice()) else {
            return Ok(Between::OneRun);
        };
        let (Some(h), Some(l)) = (head.roots.first().copied(), tail.roots.last().copied()) else {
            return Ok(Between::OneRun);
        };
        let how = self.joins([&l, last_raw], [first_raw, &h], true, seen, budget)?;
        let same = match how {
            Between::Same => true,
            Between::OneRun => false,
            Between::Apart | Between::Seen | Between::Unsure => return Ok(how),
        };
        let tail = runs.remove(last);
        let mut merged: Vec<Root> = tail
            .roots
            .into_iter()
            .map(|r| Root { t: r.t - TAU, ..r })
            .collect();
        if let Some(head) = runs.first_mut() {
            if same {
                if l.gap < h.gap {
                    head.roots.remove(0);
                } else {
                    merged.pop();
                }
            }
            merged.append(&mut head.roots);
            head.roots = merged;
            head.seen = tail.seen;
        }
        Ok(how)
    }

    /// How the curve goes from the root `l` on to the next one, `r`: on a closed curve `across` its
    /// start, `l` the last and `r` the first of the turn. Two not proved farther than `tol` from each
    /// other in space ([`Gate::apart`](super::Gate::apart)) are one place or two by proof alone
    /// ([`Self::one_visit`]), whatever was `seen` between them.
    ///
    /// Two proved farther are of one run where no place asked between them is off the surface
    /// (samples, owed with the seeds, `Owed::CurveSurfaceSeeds`): the middle and the places of
    /// `seen` ([`Self::between`]), and the middle of either half. What a place off it says rests on
    /// whether the seeds knew it: at one of `seen` they closed in on the crossings either side of it,
    /// so it keeps the two apart; one they did not see may have crossings beside it that they
    /// missed. A way out that misses all of these is not seen.
    // perf: two more feet for two roots of one run
    fn roots_between(
        &self,
        l: &Root,
        r: &Root,
        across: bool,
        seen: &[Off],
        budget: &mut Budget,
    ) -> Result<Between, Halt> {
        /// The way between the two and its two halves.
        const HALVES: usize = 3;
        let near = [l.uv, r.uv].map(|uv| (self, uv.to_array()));
        if self.close(l, r, budget)? {
            // both ways round, each at its own number: no turn is taken off
            let at = if across { [r.t, l.t] } else { [l.t, r.t] };
            return Ok(match self.one_visit(at, &near, budget)? {
                Some(true) => Between::Same,
                Some(false) => Between::Seen,
                None => Between::Unsure,
            });
        }
        // Samples: a turn off by a rounding moves them by it.
        let from = if across { l.t - TAU } else { l.t };
        let how = self.between((from, l.uv), (r.t, r.uv), seen, budget)?;
        if how != Between::OneRun {
            return Ok(how);
        }
        let over = Ivl::new(from, r.t);
        Ok(match self.stays_between(over, &near, HALVES, budget)? {
            Some(false) => Between::Unsure,
            _ => Between::OneRun,
        })
    }

    /// Whether two roots are not proved farther than `tol` from each other in space.
    fn close(&self, l: &Root, r: &Root, budget: &mut Budget) -> Result<bool, Halt> {
        let gate = self.gate();
        Ok(!gate.apart(&gate.place(l.t), &gate.place(r.t), budget)?)
    }

    /// [`Self::roots_between`] of two groups of roots taken as one each, where they meet: the root `l`
    /// that stands for the first and its last one `last`, the second's first one `first` and the root
    /// `r` that stands for it. The way is asked from `last` on to `first`: one left out of a group for
    /// a nearer one still ends the way there, and the pair beside it is asked by proof where it is
    /// close, however far apart the two that stand are. `Same` is of those two: close, and one place.
    fn joins(
        &self,
        [l, last]: [&Root; 2],
        [first, r]: [&Root; 2],
        across: bool,
        seen: &[Off],
        budget: &mut Budget,
    ) -> Result<Between, Halt> {
        let way = self.roots_between(last, first, across, seen, budget)?;
        Ok(match way {
            Between::Same if !self.close(l, r, budget)? => Between::OneRun,
            // close, though the curve goes farther off between them: by proof
            Between::OneRun if self.close(l, r, budget)? => {
                self.roots_between(l, r, across, seen, budget)?
            }
            way => way,
        })
    }

    /// The pin's combining of the roots, read as the certified answer reads its runs (module
    /// docs). `seen`: places the curve is off the surface at, in order.
    fn read_roots(
        &self,
        mut roots: Vec<Root>,
        seen: &[Off],
        budget: &mut Budget,
    ) -> Result<Reading, Halt> {
        roots.retain(|r| r.t.is_finite() && r.uv.x.is_finite() && r.uv.y.is_finite());
        roots.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.gap.total_cmp(&b.gap)));
        // Roots the curve does not leave the surface between, within `tol` of each other in space, are
        // one, the nearer kept; neighbours with no place known off it between them are one run. One
        // answer for both, so that a way out proved between two (PF9667: two passages of a tightly
        // bent curve) is not lost to the middle's. Each root is asked with the one before it, also
        // where that one was left out for a nearer.
        let mut runs: Vec<Run> = Vec::new();
        let ends = roots.first().copied().zip(roots.last().copied());
        let mut raw: Option<Root> = None;
        for r in roots {
            let raw = raw.replace(r);
            let last = runs.last_mut().map(|run| &mut run.roots);
            let how = match (last.as_ref().and_then(|run| run.last()), &raw) {
                (Some(l), Some(raw)) => self.joins([l, raw], [&r, &r], false, seen, budget)?,
                _ => Between::Apart,
            };
            match (how, last) {
                (Between::Unsure, _) => return Ok(Reading::Undecided),
                (Between::Same, Some(run)) => {
                    if let Some(l) = run.last_mut().filter(|l| r.gap < l.gap) {
                        *l = r;
                    }
                }
                (Between::OneRun, Some(run)) => run.push(r),
                _ => runs.push(Run {
                    roots: vec![r],
                    seen: how == Between::Seen,
                }),
            }
        }
        if self.closed
            && let Some((first, last)) = &ends
        {
            match self.join_across_start(&mut runs, [first, last], seen, budget)? {
                Between::Unsure => return Ok(Reading::Undecided),
                Between::Seen => {
                    if let Some(head) = runs.first_mut() {
                        head.seen = true;
                    }
                }
                Between::Same | Between::OneRun | Between::Apart => {}
            }
        }
        let (lo_end, hi_end) = (self.ce.min(), self.ce.max());
        let touch = TOUCH_REL * (lo_end.abs().max(hi_end.abs()) + 1.0);
        let at_lo = |r: &Root| !self.closed && r.t <= lo_end + touch;
        let at_hi = |r: &Root| !self.closed && r.t >= hi_end - touch;
        let mut hits: Vec<CurveSurfaceHit> = Vec::new();
        // Whether the curve is above the surface before each run and after it, where read.
        let mut sides: Vec<Option<[bool; 2]>> = vec![None; runs.len()];
        for (i, Run { roots: run, .. }) in runs.iter().enumerate() {
            let (Some(first), Some(last)) = (run.first(), run.last()) else {
                continue;
            };
            let nearest = run
                .iter()
                .min_by(|a, b| a.gap.total_cmp(&b.gap))
                .unwrap_or(first);
            if run.len() > 1 {
                // A run on a side line of the extent that no stretch along the side explains
                // (`seeded`) is given to the certified search (its PF1793, PF2048 readings).
                if run
                    .iter()
                    .any(|r| !self.at_end(r.t) && !self.edge_lines_at(r.uv).is_empty())
                {
                    return Ok(Reading::SideRun);
                }
                let (lo, hi) = (at_lo(first), at_hi(last));
                if lo && hi {
                    if let Some(t) = Extent1d::new(first.t, last.t) {
                        hits.push(CurveSurfaceHit::Overlap { t });
                    }
                    continue;
                }
                if lo || hi {
                    hits.extend(self.point_hit(nearest.t, nearest.uv, Contact::Tangent));
                    continue;
                }
            }
            // The other roots of a run may be the same place found from the next cell, where a
            // solve stops at the cell's wall within `tol` of the surface (a shallow crossing
            // beside a wall), or the other side of a dip under `tol`.
            let r = nearest;
            if at_lo(r) || at_hi(r) {
                hits.extend(self.point_hit(r.t, r.uv, Contact::Crossing));
                continue;
            }
            // The curve's side of the surface before the run's first root and after its last:
            // where its slope there takes it off the surface, no farther than half way to the
            // neighbouring run or the curve's end. Half way alone may be far past the extent,
            // where the curve has come back to the side it left (a bore's rim across a thread's
            // flank, PF6294). A closed curve's first and last runs are neighbours across its
            // start, a lone run its own.
            let before = match i.checked_sub(1) {
                Some(j) => runs.get(j).and_then(|n| n.roots.last()).map(|n| n.t),
                None if self.closed => runs.last().and_then(|n| n.roots.last()).map(|n| n.t - TAU),
                None => None,
            }
            .map_or(lo_end, |t| 0.5 * (t + first.t));
            let after = match runs.get(i + 1) {
                Some(n) => n.roots.first().map(|n| n.t),
                None if self.closed => runs
                    .first()
                    .and_then(|n| n.roots.first())
                    .map(|n| n.t + TAU),
                None => None,
            }
            .map_or(hi_end, |t| 0.5 * (t + last.t));
            // Within `tol` of the surface the curve has not left a run of several roots.
            let least = if run.len() > 1 { self.tol } else { 0.0 };
            self.tick(budget)?;
            let read = |from: &Root, side, limit| {
                self.beside(from, side, limit)
                    .and_then(|t| self.side_at(t, from.uv))
                    .filter(|d| d.abs() > least)
            };
            let (Some(a), Some(b)) = (
                read(first, Approach::Below, before),
                read(last, Approach::Above, after),
            ) else {
                return Ok(Reading::Undecided);
            };
            if let Some(s) = sides.get_mut(i) {
                *s = Some([a > 0.0, b > 0.0]);
            }
            let contact = if (a > 0.0) == (b > 0.0) {
                Contact::Tangent
            } else {
                Contact::Crossing
            };
            // A run joined across a closed curve's start holds roots a turn back.
            let t = if self.closed && r.t < lo_end {
                r.t + TAU
            } else {
                r.t
            };
            // The roots of a touch are places within `tol` of it, where a solve stopped: the touch is where the
            // curve turns between its sides (PF12536: 1.7e-3 beside a bar's crest, where the bar's own line on
            // a plane ran along the crest itself). The run is one touch already, and these two places are off
            // it on either side: only which place of it is given changes, to one proved within the tolerance
            // of the surface and nearer it. Where none is, the root stands.
            // perf: per touch, up to `BISECTIONS` feet and a distance.
            if contact == Contact::Tangent
                && let (Some(lo), Some(hi)) = (
                    self.beside(first, Approach::Below, before),
                    self.beside(last, Approach::Above, after),
                )
                && let Some((at, uv)) = self.turn_in((lo, hi), r.uv.to_array(), budget)?
                && self.foot_within(uv.map(Ivl::from), at, self.tol).is_some()
                && self.gap(Point2::new(uv[0], uv[1]), at) < r.gap
            {
                let at = if self.closed && at < lo_end {
                    at + TAU
                } else {
                    at
                };
                hits.extend(self.point_hit(at, Point2::new(uv[0], uv[1]), contact));
                continue;
            }
            hits.extend(self.point_hit(t, r.uv, contact));
        }
        // Two runs a place known off the surface between them keeps apart, the curve on one side after the first and
        // on the other before the second: it crosses between them, and that root was not found.
        // perf: such a call pays the seeds and then the certified search (PF10311).
        let mut before = sides.last().copied().flatten();
        for (run, side) in runs.iter().zip(&sides) {
            if let (Some([_, left]), Some([come, _])) = (before, *side)
                && run.seen
                && left != come
            {
                return Ok(Reading::Undecided);
            }
            before = *side;
        }
        hits.sort_by(order);
        match self.dedup(hits, budget) {
            Ok(hits) => Ok(Reading::Hits(hits)),
            // two runs a tolerance apart in space, and nothing shows whether the curve left between
            // them: the certified search's to answer
            Err(Halt::Undecided(_)) => Ok(Reading::Undecided),
            Err(halt) => Err(halt),
        }
    }
}

/// The pin's `Curve::local_point_solve` with `Minimize`: Newton on the squared distance of
/// `c`'s point from `p` over `range` from `t`, at most [`LOCAL_STEPS`] steps, each charged by
/// `tick`.
fn newton_foot(
    c: &Curve,
    p: Point3,
    range: Ivl,
    t: f64,
    tick: &mut dyn FnMut() -> Result<(), Halt>,
) -> Result<f64, Halt> {
    let mut t = t.clamp(range.lo, range.hi);
    for _ in 0..LOCAL_STEPS {
        tick()?;
        let j = c.jet::<2>(t, Approach::Above);
        let r = j.point - p;
        let (d1, d2) = (j.d[0], j.d[1]);
        let g = r.dot(d1);
        let h = d1.dot(d1) + r.dot(d2);
        let h = if h > 0.0 { h } else { d1.dot(d1) };
        if !(h.is_finite() && h > 0.0) {
            break;
        }
        let next = (t - g / h).clamp(range.lo, range.hi);
        let step = (next - t).abs();
        t = next;
        if step.is_nan() || step <= 4.0 * f64::EPSILON * (1.0 + t.abs()) {
            break;
        }
    }
    Ok(t)
}

/// The solve of `h x = g` where the symmetric `h` is positive definite (its leading minors
/// positive), by Cramer's rule; `None` otherwise.
fn solve_pd(h: [[f64; 3]; 3]) -> Option<impl Fn([f64; 3]) -> [f64; 3]> {
    let m1 = h[0][0];
    let m2 = h[0][0] * h[1][1] - h[0][1] * h[1][0];
    let det3 = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det3(h);
    (m1 > 0.0 && m2 > 0.0 && d > 0.0 && d.is_finite()).then_some(move |g: [f64; 3]| {
        let col = |i: usize| {
            let mut m = h;
            for (row, gi) in m.iter_mut().zip(g) {
                if let Some(x) = row.get_mut(i) {
                    *x = gi;
                }
            }
            det3(m) / d
        };
        [col(0), col(1), col(2)]
    })
}

#[cfg(test)]
mod tests {
    use core::convert::Infallible;
    use core::f64::consts::{FRAC_1_SQRT_2, TAU};
    use std::sync::Arc;

    use scx_curve::{Circle, Curve};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{DecisionSite, Proofs};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::interval::Ivl;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::super::{Halt, Search, across_parts, with_stretches};
    use super::{Between, Cell, Closing, Found, Local, Off, Reading, Root};
    use crate::intersect::{
        Contact, CurveSurfaceHit, intersect_curve_ranged, intersect_curve_ranged_seeded,
    };
    use crate::surface::Surface;
    use crate::{SpindlePart, SurfaceError, TorusPart};

    /// A wavy bicubic sheet over `[0, 8]^2`, `z = 0.6 sin(x) cos(0.7 y)` at its control
    /// points, 8 spans each way.
    fn wavy() -> Surface {
        sheet(0.6)
    }

    /// [`wavy`] with its waves `amp` high (`0` a flat sheet in `z = 0`).
    fn sheet(amp: f64) -> Surface {
        let m = 8;
        let mut knots = vec![0.0; 4];
        knots.extend((1..m).map(f64::from));
        knots.extend([f64::from(m); 4]);
        let k = m as usize + 3;
        let mut points = Vec::with_capacity(k * k);
        for i in 0..k {
            for j in 0..k {
                let (x, y) = (
                    8.0 * i as f64 / (k - 1) as f64,
                    8.0 * j as f64 / (k - 1) as f64,
                );
                points.push([x, y, amp * fmath::sin(x) * fmath::cos(0.7 * y)]);
            }
        }
        let u = KnotVector::new(3, knots.clone()).unwrap();
        let v = KnotVector::new(3, knots).unwrap();
        Surface::from(NurbsSurface::new(u, v, Net::new(k, k, points).unwrap(), None).unwrap())
    }

    /// A cubic curve through the given control points on uniform knots.
    fn cubic(points: Vec<[f64; 3]>) -> (Curve, Extent1d) {
        let n = points.len();
        let ce = Extent1d::new(0.0, (n - 3) as f64).unwrap();
        let mut knots = vec![0.0; 4];
        knots.extend((1..n - 3).map(|i| i as f64));
        knots.extend([(n - 3) as f64; 4]);
        let k = KnotVector::new(3, knots).unwrap();
        (Curve::from(NurbsCurve::new(k, points, None).unwrap()), ce)
    }

    /// The seeded meetings of `c` with `s` (both arms' licences from forks under Sample), and
    /// whether ranges of the curve's drop are among them.
    fn seeded_ranged(
        (c, ce): &(Curve, Extent1d),
        s: &Surface,
        se: &Extent2d,
        res: Resolution,
    ) -> (Vec<CurveSurfaceHit>, bool) {
        asked((c, ce), s, se, res, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// [`seeded_ranged`] in the given budget and with the given stop.
    fn asked(
        (c, ce): (&Curve, &Extent1d),
        s: &Surface,
        se: &Extent2d,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<CurveSurfaceHit>, bool), SurfaceError> {
        let d = Proofs::Sample.fork_decision(
            DecisionSite::CoincidenceCheck,
            &mut (budget, stop),
            (),
            |_, ()| -> Result<_, Infallible> { unreachable!("Sample runs its arm") },
            |run, cc, ()| {
                let d = Proofs::Sample.fork_decision(
                    DecisionSite::CurveSurfaceSeeds,
                    run,
                    (),
                    |_, ()| -> Result<_, Infallible> { unreachable!("Sample runs its arm") },
                    |run, seeds, ()| {
                        let found = intersect_curve_ranged_seeded(
                            cc, seeds, c, ce, s, se, res, run.0, run.1,
                        );
                        let found = match found {
                            Ok(found) => found.map(Ok),
                            Err(e) => seeds.unproved(Err(e)),
                        };
                        Ok(found.map(|v| cc.unproved(v)))
                    },
                )?;
                assert!(d.is_sampled());
                Ok(d.settle_with(|_| {}))
            },
        );
        let d = d.unwrap_or_else(|e| match e {});
        d.settle_with(|_| {})
    }

    /// The seeded meetings of `c` with `s` ([`seeded_ranged`]), none of them a drop's range.
    fn seeded(
        c: &(Curve, Extent1d),
        s: &Surface,
        se: &Extent2d,
        res: Resolution,
    ) -> Vec<CurveSurfaceHit> {
        let (hits, ranged) = seeded_ranged(c, s, se, res);
        assert!(!ranged, "{hits:?}");
        hits
    }

    /// Row PF4388: a stadium's profile circle (radius 2.5) where its swept arc (radius 2) ends
    /// lies along the lemon of the spindle torus that arc sweeps, on the lemon's seam meridian
    /// from apex to apex. Under Sample the seeds' roots there run along the seam, and their run
    /// ends at the apexes, on the lemon's pole sides. No stretch along a side explains it, so
    /// the pin's combining replaces the roots by the curve's drop (`drop_and_trim_curve`): one
    /// overlap from apex to apex, owed as the drop's range. Before, the call went on to the
    /// certified search.
    #[test]
    fn a_circle_along_a_lemons_seam_meets_it_from_apex_to_apex() {
        let (major, minor) = (2.0, 2.5);
        let lemon = SpindlePart::new(
            &Frame::WORLD,
            Length::from_mm(major),
            Length::from_mm(minor),
            TorusPart::Lemon,
        )
        .unwrap();
        let s = Surface::Nurbs(Arc::new(lemon.to_nurbs().unwrap()));
        let over = lemon.over();
        let se = Extent2d::from_bounds(0.0, over.min().y, 0.5, over.max().y).unwrap();
        // The circle centred `major` across the axis, in the plane `y = 0`: the lemon's points
        // at `u = 0` are its arc past the axis.
        let frame = Frame::new(
            Point3::new(-major, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = Curve::Circle(Circle::new(frame, Length::from_mm(minor), Sense::Forward).unwrap());
        let ce = Extent1d::new(0.0, TAU).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let (hits, ranged) = seeded_ranged(&(c.clone(), ce), &s, &se, res);
        let apexes = [1.5, -1.5].map(|z| Point3::new(0.0, 0.0, z));
        let [CurveSurfaceHit::Overlap { t }] = hits.as_slice() else {
            panic!("one overlap wanted: {hits:?}");
        };
        assert!(ranged, "the drop's range is owed as such");
        for end in [t.min(), t.max()] {
            let p = c.point(end);
            assert!(
                apexes.iter().any(|a| (p - *a).length() <= 1e-6),
                "end {end} at {p:?}, not an apex"
            );
        }
    }

    /// Row PF7383: a spindle's seam goes into and out of a second spindle square to it, 40
    /// long and 10 across. The cell holds the way in, and the solve starts at the cell's end,
    /// midway between the two: the first Newton step points past that end, where a clamped
    /// step stays.
    #[test]
    fn a_solve_started_at_the_cells_end_comes_back_into_the_cell() {
        let (major, minor) = (37.5_f64, 42.5_f64);
        // its seam half way between x and y, so the arc stands over the middle of a patch
        let seam = Vec3::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0);
        let lemon = SpindlePart::new(
            &Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), seam).unwrap(),
            Length::from_mm(major),
            Length::from_mm(minor),
            TorusPart::Lemon,
        )
        .unwrap();
        let s = lemon.to_nurbs().unwrap();
        // the arc along x, in the plane that stands `turn` round x from y
        let turn = 30_f64.to_radians();
        let up = Vec3::new(0.0, fmath::cos(turn), fmath::sin(turn));
        let centre = Point3::new(0.0, 0.0, 0.0) - up * major;
        let frame = Frame::new(centre, up.cross(Vec3::new(1.0, 0.0, 0.0)), up).unwrap();
        let c = Curve::Circle(Circle::new(frame, Length::from_mm(minor), Sense::Forward).unwrap());
        let half = fmath::asin(20.0 / minor);
        let tol = 1e-5;
        let local = Local { n: &s, c: &c, tol };
        let v = lemon.over();
        let v = Ivl::new(v.min().y, v.max().y);
        for t in [Ivl::new(0.0, half), Ivl::new(-half, 0.0)] {
            let u = Ivl::new(0.0, 0.25);
            let cell = Cell { u, v, t };
            let start = local.tangent_drop(cell.mid(), c.point(0.0));
            let r = local
                .local_solve(&cell, start, 0.0, &mut || Ok(()))
                .unwrap()
                .unwrap_or_else(|| panic!("no root from {start:?} in {cell:?}"));
            assert!(r.gap < 1e-10 && r.t.abs() > 0.05, "{r:?}");
        }
    }

    /// Row PF7383, the step cutting alone: a curve through a flat sheet at the middle of an S,
    /// `z = 3.3 t - t^3` over `t` in [-1, 1], 31 degrees steep at its ends. From near either end
    /// a whole Newton step passes the other, and from there one passes the first: clamped steps
    /// go to and fro for good. Neither end is near the sheet's tangent plane, so no closest
    /// pair or saddle seed comes in.
    #[test]
    fn a_solve_whose_whole_steps_go_from_end_to_end_is_cut_to_the_root() {
        let s = sheet(0.0);
        let Surface::Nurbs(n) = &s else { panic!() };
        let (c, _) = over(3, &[-2.3, -2.1, 2.1, 2.3], 0.0, 1.0, 0.5);
        let local = Local {
            n,
            c: &c,
            tol: 1e-6,
        };
        let cell = Cell {
            u: Ivl::new(0.0, 8.0),
            v: Ivl::new(0.0, 8.0),
            t: Ivl::new(-1.0, 1.0),
        };
        // Not from the ends themselves: there the two gaps are one number, and no step is cut.
        for t in [-0.9, 0.9] {
            let start = local
                .foot_at(&cell, Point2::new(4.0, 4.0), t, &mut || Ok(()))
                .unwrap();
            let r = local
                .local_solve(&cell, start, t, &mut || Ok(()))
                .unwrap()
                .unwrap_or_else(|| panic!("no root from {t}"));
            assert!(r.gap < 1e-10 && r.t.abs() < 1e-10, "{r:?}");
        }
    }

    /// Row PF4589 (the pin's `local_curve_intersect_escapes_shallow_penetration_saddle`): a
    /// circle of 9 in the plane `x = -8` dips 0.002 past the crest of a cylinder of radius 7
    /// at `x = -7.998`, square to it. A solve started at the dip's middle, where the circle
    /// runs level with the wall, comes to one of the two crossings; with the circle 0.008
    /// short of the wall it finds none.
    #[test]
    fn a_solve_started_between_two_shallow_crossings_finds_one() {
        let (cx, cy) = (-14.998, -25.812);
        let frame = Frame::new(
            Point3::new(cx, cy, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        // a quarter with the crest in its middle
        let wall = crate::Cylinder::new(frame, Length::from_mm(7.0), Sense::Forward).unwrap();
        let over = Extent2d::from_bounds(-0.125 * TAU, 0.0, 0.125 * TAU, 51.0).unwrap();
        let s = wall.to_nurbs(&over).unwrap();
        for (x, meets) in [(-8.0, true), (-7.99, false)] {
            // the circle about y = -19.99, z = 25, its x towards -z
            let frame = Frame::new(
                Point3::new(x, -19.99, 25.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, -1.0),
            )
            .unwrap();
            let c =
                Curve::Circle(Circle::new(frame, Length::from_mm(9.0), Sense::Forward).unwrap());
            // where the circle runs level with the wall: `9 sin t = -5.822`
            let t = TAU - fmath::asin(5.822 / 9.0);
            let local = Local {
                n: &s,
                c: &c,
                tol: 1e-5,
            };
            let e = s.domain();
            let cell = Cell {
                u: Ivl::new(e.min().x, e.max().x),
                v: Ivl::new(e.min().y, e.max().y),
                t: Ivl::new(t - 0.3, t + 0.3),
            };
            let near = local.tangent_drop(cell.mid(), c.point(t));
            assert!(cell.holds(near) && local.gap(near, t) < 0.01, "{near:?}");
            let r = local.local_solve(&cell, near, t, &mut || Ok(())).unwrap();
            assert_eq!(r.is_some(), meets, "{x}: {r:?}");
            if let Some(r) = r {
                assert!(r.gap < 1e-10, "{r:?}");
            }
        }
    }

    /// Row PF8448: the seam of a spindle 20 long and 6 across, on an equal spindle whose axis
    /// leans a hair from its own through the same middle. Each stands off its axis by the height
    /// along it alone, so they meet where a point's two heights are equal or opposite: the seam
    /// crosses the other spindle near its middle and near a tip. Near the middle it is
    /// shallow, 2.5e-4 to the surface at the least lean here, and the crossing lies by a corner of four of the surface's leaves,
    /// and at some leans no solve held in its own leaf comes to it (nor does the pin's). Every
    /// crossing the certified search finds is found, once, on both, and no other. Each is a
    /// crossing: the seam stands hundreds of tolerances off on both sides of it. (The certified
    /// search calls the shallowest, 2.5e-4 to the surface, a touch.)
    #[test]
    fn a_seam_crosses_a_spindle_that_leans_a_hair_beside_a_corner_of_leaves() {
        let (major, minor) = (91.0 / 6.0, 109.0 / 6.0);
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let tol = res.zone().mm();
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let place = |tilt: f64, turn: f64| {
            let (st, ct) = fmath::sin_cos(turn.to_radians());
            let (sa, ca) = (tilt / 10.0, (1.0 - tilt * tilt / 100.0).sqrt());
            let axis = Vec3::new(sa * ct, sa * st, ca);
            (axis, Vec3::new(ca * ct, ca * st, -sa))
        };
        for tilt in [0.05, 0.1, 0.2, 0.3, 0.5, 1.0] {
            let (axis, out) = place(tilt, 0.0);
            let at = |r: f64, z: f64| (out * r + axis * z).to_array();
            let arc = vec![at(0.0, -10.0), at(600.0 / 91.0, 0.0), at(0.0, 10.0)];
            let arc = NurbsCurve::new(knots.clone(), arc, Some(vec![1.0, 91.0 / 109.0, 1.0]));
            let c = (Curve::from(arc.unwrap()), Extent1d::new(0.0, 1.0).unwrap());
            for turn in [20.0, 45.0, 77.0, 90.0, 135.0, 200.0, 315.0] {
                let (axis2, out2) = place(tilt, turn);
                let frame = Frame::new(Point3::ORIGIN, axis2, out2).unwrap();
                let lemon = SpindlePart::new(
                    &frame,
                    Length::from_mm(major),
                    Length::from_mm(minor),
                    TorusPart::Lemon,
                )
                .unwrap();
                let s = Surface::Nurbs(Arc::new(lemon.to_nurbs().unwrap()));
                let over = lemon.over();
                let points = |hits: &[CurveSurfaceHit]| -> Vec<(Point3, Contact)> {
                    let point = |h: &CurveSurfaceHit| match h {
                        CurveSurfaceHit::Point { point, contact, .. } => (*point, *contact),
                        CurveSurfaceHit::Overlap { .. } => panic!("{tilt} {turn}: {h:?}"),
                    };
                    hits.iter().map(point).collect()
                };
                let got = points(&seeded(&c, &s, &over, res));
                let mut units = Budget::unlimited();
                let want =
                    intersect_curve_ranged(&c.0, &c.1, &s, &over, res, &mut units, &Stop::new());
                let want = points(&want.unwrap().0);
                assert_eq!(
                    got.len(),
                    want.len(),
                    "{tilt} {turn}: {got:?} want {want:?}"
                );
                for ((g, gc), (w, _)) in got.iter().zip(&want) {
                    assert_eq!(*gc, Contact::Crossing, "{tilt} {turn}: {got:?}");
                    let (h, h2) = (g.to_vec().dot(axis), g.to_vec().dot(axis2));
                    let off = (h - h2).abs().min((h + h2).abs());
                    // the heights part by the lean over the seam's way
                    assert!(off <= 10.0 * tol, "{tilt} {turn}: {g:?} is off by {off}");
                    assert!(
                        (*g - *w).length() * tilt / 10.0 <= 10.0 * tol,
                        "{g:?} {w:?}"
                    );
                }
                let middle =
                    |(g, _): &&(Point3, Contact)| g.to_vec().dot(axis + axis2).abs() < 1e-3;
                assert_eq!(
                    got.iter().filter(middle).count(),
                    1,
                    "{tilt} {turn}: {got:?}"
                );
            }
        }
    }

    /// The one place `c` meets `n` over the box from `from` to `to`, by the seeds.
    fn one_meeting(
        c: &(Curve, Extent1d),
        n: NurbsSurface<3>,
        [from, to]: [[f64; 2]; 2],
    ) -> (Point3, Contact) {
        let over = Extent2d::from_bounds(from[0], from[1], to[0], to[1]).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let hits = seeded(c, &Surface::from(n), &over, res);
        let [CurveSurfaceHit::Point { point, contact, .. }] = hits.as_slice() else {
            panic!("one meeting wanted over {over:?}: {hits:?}");
        };
        (*point, *contact)
    }

    /// Review 1269G: a search over one line of a surface, a box of no width, has its seeds: a
    /// short arc square through a saddle's middle, its ends off the saddle's box, over the line
    /// through the middle in either direction.
    #[test]
    fn an_arc_meets_a_saddle_over_one_line_of_it() {
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let saddle = || {
            let at = |u: f64, v: f64| [u, v, (u - 0.5) * (v - 0.5) / 8.0];
            let net = vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)];
            NurbsSurface::new(line(), line(), Net::new(2, 2, net).unwrap(), None).unwrap()
        };
        // (1.5 - cos t, 0.5, sin t), and with x and y swapped
        for (axis, x, middle, over) in [
            (Vec3::Y, -Vec3::X, [1.5, 0.5], [[0.5, 0.0], [0.5, 1.0]]),
            (-Vec3::X, -Vec3::Y, [0.5, 1.5], [[0.0, 0.5], [1.0, 0.5]]),
        ] {
            let frame = Frame::new(Point3::new(middle[0], middle[1], 0.0), axis, x).unwrap();
            let c = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
            let c = (Curve::Circle(c), Extent1d::new(-0.1, 0.1).unwrap());
            assert!((c.0.point(0.1).z - fmath::sin(0.1)).abs() < 1e-12);
            let (p, contact) = one_meeting(&c, saddle(), over);
            assert!((p - Point3::new(0.5, 0.5, 0.0)).length() < 1e-5, "{p:?}");
            assert_eq!(contact, Contact::Crossing);
        }
    }

    /// As [`an_arc_meets_a_saddle_over_one_line_of_it`], over the line a quarter tube's leaves
    /// are split at: both leaves beside it hold it, and an arc through it is met once.
    #[test]
    fn an_arc_meets_a_tube_once_over_the_line_its_leaves_are_split_at() {
        let round = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let along = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let (rows, w) = ([[5.0, 0.0], [5.0, 5.0], [0.0, 5.0]], FRAC_1_SQRT_2);
        // out through the tube's wall at the middle of its round, bending down
        let h = FRAC_1_SQRT_2;
        let middle = Point3::new(5.0 * h, 5.0 * h, 2.0);
        let frame = Frame::new(middle - Vec3::Z, Vec3::new(-h, h, 0.0), Vec3::Z).unwrap();
        let c = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        let c = (Curve::Circle(c), Extent1d::new(-0.1, 0.1).unwrap());
        for swapped in [false, true] {
            let point = |i: usize, j: usize| [rows[i][0], rows[i][1], 6.0 * j as f64];
            let weight = |i: usize| if i == 1 { w } else { 1.0 };
            let (n, over) = if swapped {
                let ij = || (0..2).flat_map(|j| (0..3).map(move |i| (i, j)));
                let net = Net::new(2, 3, ij().map(|(i, j)| point(i, j)).collect()).unwrap();
                let ws = Net::new(2, 3, ij().map(|(i, _)| weight(i)).collect()).unwrap();
                let n = NurbsSurface::new(along(), round(), net, Some(ws)).unwrap();
                (n, [[0.0, 0.5], [1.0, 0.5]])
            } else {
                let ij = || (0..3).flat_map(|i| (0..2).map(move |j| (i, j)));
                let net = Net::new(3, 2, ij().map(|(i, j)| point(i, j)).collect()).unwrap();
                let ws = Net::new(3, 2, ij().map(|(i, _)| weight(i)).collect()).unwrap();
                let n = NurbsSurface::new(round(), along(), net, Some(ws)).unwrap();
                (n, [[0.5, 0.0], [0.5, 1.0]])
            };
            let (p, contact) = one_meeting(&c, n, over);
            assert!((p - middle).length() < 1e-5, "{p:?}");
            assert_eq!(contact, Contact::Crossing);
        }
    }

    /// Row PF3756: on a wavy sheet of 64 patches the pin's seeds and Newton
    /// (`Search::seeded`) find the meetings the certified search finds: crossings where a
    /// curve passes through the sheet, a touch where it rests on a crest, its end on the
    /// sheet as a crossing there, each at the same point to the tolerance. (Its units are
    /// not compared: a Newton step is charged a box step's units, so they bound work, not
    /// time; F24's instructions are the measure, research 88.)
    #[test]
    fn seeded_meetings_are_the_searched_ones() {
        let s = wavy();
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let tol = res.zone().mm();
        let stop = Stop::new();
        // the sheet's crest along its side y = 0 is near z = 0.6 sin(x); a curve
        // touching it from above is found from the surface itself
        let Surface::Nurbs(n) = &s else {
            unreachable!()
        };
        let crest = (0..=40_000)
            .map(|i| {
                let x = 0.5 + 2.0 * f64::from(i) / 40_000.0;
                let p = n.point([x, 0.0], [Approach::Above; 2]).unwrap();
                p[2]
            })
            .fold(f64::NEG_INFINITY, f64::max);
        let end = n.point([3.5, 6.25], [Approach::Above; 2]).unwrap();
        let curves = [
            // across the sheet, low and high in turn
            cubic(vec![
                [0.3, 0.5, 0.5],
                [2.0, 1.5, -1.0],
                [4.0, 3.0, 1.0],
                [6.0, 4.5, -1.0],
                [7.7, 7.5, 0.5],
            ]),
            // a straight run along y = 0 at the crest's height, touching it once
            cubic(vec![
                [0.5, 0.0, crest],
                [1.2, 0.0, crest],
                [1.8, 0.0, crest],
                [2.5, 0.0, crest],
            ]),
            // from above, ending on the sheet
            cubic(vec![
                [end[0] - 0.5, end[1] - 0.25, end[2] + 2.0],
                [end[0] - 0.3, end[1] - 0.15, end[2] + 1.5],
                [end[0] - 0.1, end[1] - 0.05, end[2] + 1.0],
                end,
            ]),
        ];
        for (i, cc) in curves.iter().enumerate() {
            let (c, ce) = cc;
            let (want, _) =
                intersect_curve_ranged(c, ce, &s, &se, res, &mut Budget::unlimited(), &stop)
                    .unwrap();
            let got = seeded(cc, &s, &se, res);
            assert!(!want.is_empty(), "{i}");
            assert_eq!(got.len(), want.len(), "{i}: {got:?} want {want:?}");
            for (g, w) in got.iter().zip(&want) {
                let (
                    CurveSurfaceHit::Point {
                        point: gp,
                        contact: gc,
                        ..
                    },
                    CurveSurfaceHit::Point {
                        point: wp,
                        contact: wc,
                        ..
                    },
                ) = (g, w)
                else {
                    panic!("{i}: {g:?} want {w:?}");
                };
                assert_eq!(gc, wc, "{i}: {g:?} want {w:?}");
                // a touch is placed anywhere along its stretch within the tolerance
                let near = if *wc == Contact::Tangent {
                    tol.sqrt()
                } else {
                    10.0 * tol
                };
                assert!((*gp - *wp).length() <= near, "{i}: {g:?} want {w:?}");
            }
        }
    }

    /// Row PF6294: a curve that passes down through a flat sheet once and, past the sheet's
    /// side, comes back up over its plane crosses it there: half way to the curve's end it is
    /// on the side it came from, which read the crossing as a touch.
    #[test]
    fn a_crossing_is_one_though_the_curve_comes_back_past_the_extent() {
        let s = sheet(0.0);
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let c = cubic(
            [
                (0.0, 1.0),
                (2.0, 0.5),
                (4.0, 0.03),
                (8.0, -0.5),
                (14.0, 0.5),
                (18.0, 3.0),
                (22.0, 8.0),
                (26.0, 12.0),
            ]
            .map(|(x, z)| [x, 4.0, z])
            .to_vec(),
        );
        let got = seeded(&c, &s, &se, res);
        let [CurveSurfaceHit::Point { point, contact, .. }] = got.as_slice() else {
            panic!("one crossing wanted: {got:?}");
        };
        assert_eq!(*contact, Contact::Crossing);
        assert!(point.z.abs() <= 1e-6 && point.x < 8.0, "{point:?}");
    }

    /// A spline of `degree` with one span, `z` over `[t0 - half, t0 + half]` above the flat
    /// sheet, `x` from `4 - run` to `4 + run`; for degree 1, a knot in the middle where three
    /// points are given.
    fn over(degree: usize, z: &[f64], t0: f64, half: f64, run: f64) -> (Curve, Extent1d) {
        let n = z.len();
        let points = z
            .iter()
            .enumerate()
            .map(|(i, &z)| {
                let k = 2.0 * i as f64 / (n - 1) as f64 - 1.0;
                [4.0 + run * k, 4.0, z]
            })
            .collect();
        let mut knots = vec![t0 - half; degree + 1];
        knots.extend(vec![t0; n - degree - 1]);
        knots.extend(vec![t0 + half; degree + 1]);
        let k = KnotVector::new(degree, knots).unwrap();
        let ce = Extent1d::new(t0 - half, t0 + half).unwrap();
        (Curve::from(NurbsCurve::new(k, points, None).unwrap()), ce)
    }

    /// The reading of the one root `t` of `c` with the flat sheet: `None` where undecided.
    fn lone(c: &(Curve, Extent1d), t: f64) -> Option<Contact> {
        reading(c, &[t]).map(|(_, contact)| contact)
    }

    /// The reading of the roots `ts` of `c` with the flat sheet, one place wanted: `None` where
    /// undecided.
    fn reading(c: &(Curve, Extent1d), ts: &[f64]) -> Option<(Point3, Contact)> {
        let places = places(c, ts)?;
        match places.as_slice() {
            [place] => Some(*place),
            _ => panic!("one point wanted: {places:?}"),
        }
    }

    /// The reading of the roots `ts` of `c` with the flat sheet, points alone wanted: `None`
    /// where undecided.
    fn places((c, ce): &(Curve, Extent1d), ts: &[f64]) -> Option<Vec<(Point3, Contact)>> {
        let s = sheet(0.0);
        let Surface::Nurbs(n) = &s else { panic!() };
        let hulls = s.hulls().unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let stop = Stop::new();
        let search = Search::new(c, ce, n, &hulls, clip, 1e-6, &stop).unwrap();
        let root = |&t: &f64| {
            let foot = search.float_foot(t, [4.0, 4.0]).unwrap();
            let uv = Point2::new(foot[0], foot[1]);
            let gap = search.gap(uv, t);
            assert!(gap <= 1e-6, "no root at {t}: {gap}");
            Root { t, uv, gap }
        };
        let roots = ts.iter().map(root).collect();
        match search
            .read_roots(roots, &[], &mut Budget::unlimited())
            .unwrap()
        {
            Reading::Hits(hits) => Some(
                hits.iter()
                    .map(|h| match h {
                        CurveSurfaceHit::Point {
                            t, point, contact, ..
                        } => {
                            assert!(ce.min() <= *t && *t <= ce.max(), "{h:?}");
                            (*point, *contact)
                        }
                        CurveSurfaceHit::Overlap { .. } => panic!("points wanted: {hits:?}"),
                    })
                    .collect(),
            ),
            Reading::Undecided => None,
            Reading::SideRun => panic!("no run"),
        }
    }

    /// Row PF6294: a steep crossing at a parameter so large that the step to twice the
    /// tolerance off (2e-11) is under half its ulp (1.2e-10 at 1e6): the sides are read at the
    /// next parameters, not twice at the root, wherever the origin is and whichever way the
    /// curve runs.
    #[test]
    fn a_steep_crossing_at_a_large_parameter_is_no_touch() {
        for t0 in [0.0, 1.0, 1e3, 1e6, -1e6, 1e6 + 0.5, 3e7] {
            for up in [1.0, -1.0] {
                let z = up * 1e5 / 64.0;
                let c = over(1, &[-z, z], t0, 1.0 / 64.0, 0.0);
                assert_eq!(lone(&c, t0), Some(Contact::Crossing), "{t0} {up}");
            }
        }
    }

    /// A touch whose root is a little off it, so the curve has a slope there: within the
    /// tolerance of the sheet, on one side of it all along.
    #[test]
    fn a_grazing_touch_read_from_beside_it_is_a_touch() {
        for up in [1.0, -1.0] {
            for t0 in [0.0, 1e3] {
                // z = up (t - t0)^2, its Bezier points over [t0 - 1/2, t0 + 1/2].
                let c = over(2, &[0.25 * up, -0.25 * up, 0.25 * up], t0, 0.5, 2.0);
                for off in [0.0, 1e-5, -1e-5, 5e-4, -5e-4, 9.9e-4, -9.9e-4] {
                    let got = lone(&c, t0 + off);
                    assert_eq!(got, Some(Contact::Tangent), "{up} {t0} {off}");
                }
            }
        }
    }

    /// A shallow crossing with a second root beside it, where the next cell's solve stopped at
    /// its wall within the tolerance of the sheet but farther than that from the crossing: the
    /// crossing, at its own place (a thread's flank across a bore's rim, row PF7383).
    #[test]
    fn a_crossing_with_a_root_beside_it_is_a_crossing() {
        for up in [1.0, -1.0] {
            let c = over(1, &[-0.1 * up, 0.1 * up], 0.0, 1.0, 2.0);
            for near in [8e-6, -8e-6] {
                let (p, contact) = reading(&c, &[0.0, near]).unwrap();
                assert_eq!(contact, Contact::Crossing, "{up} {near}");
                assert!((p.x - 4.0).abs() < 1e-9 && p.z.abs() < 1e-9, "{p:?}");
            }
        }
    }

    /// Two roots of a curve that stays on one side of the sheet but for less than the
    /// tolerance between them are one touch, whichever of them is the nearer. At the deepest
    /// dip a step from one root to twice the tolerance off, by the slope there, ends short of
    /// the other root, inside the dip.
    #[test]
    fn two_roots_of_a_dip_under_the_tolerance_are_a_touch() {
        for up in [1.0, -1.0] {
            for (dip, r) in [(0.0, 7e-4), (5e-7, 7e-4), (6.4e-7, 8e-4)] {
                let z = [0.25 - dip, -0.25 - dip, 0.25 - dip].map(|z| up * z);
                let c = over(2, &z, 0.0, 0.5, 2.0);
                for ts in [[-r, r], [-r, r + 1e-6], [-r - 1e-6, r]] {
                    let got = reading(&c, &ts).map(|(_, contact)| contact);
                    assert_eq!(got, Some(Contact::Tangent), "{up} {dip} {ts:?}");
                }
            }
        }
    }

    /// A run past which the curve goes no farther than the tolerance from the sheet before it
    /// ends has no side there, and nothing is claimed.
    #[test]
    fn a_run_whose_side_is_not_past_the_tolerance_is_undecided() {
        for up in [1.0, -1.0] {
            let after = over(1, &[-up, 0.0, up * 5e-7], 0.0, 1.0, 2.0);
            assert_eq!(reading(&after, &[0.0, 0.5]), None, "{up}");
            let before = over(1, &[up * 5e-7, 0.0, -up], 0.0, 1.0, 2.0);
            assert_eq!(reading(&before, &[-0.5, 0.0]), None, "{up}");
        }
    }

    /// A circle of radius 2 from `origin` along `x`, turning towards `y`, over `[0, TAU]`.
    fn circle(origin: Point3, x: Vec3, y: Vec3) -> (Curve, Extent1d) {
        let frame = Frame::new(origin, x.cross(y), x).unwrap();
        let c = Circle::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap();
        (Curve::from(c), Extent1d::new(0.0, TAU).unwrap())
    }

    /// Roots on both sides of a circle's start are one run across it: a shallow crossing there
    /// with a root beside it is one crossing, and a dip under the tolerance one touch. A circle
    /// lying in the sheet has no side past its run.
    #[test]
    fn a_run_goes_on_across_a_circles_start() {
        let mid = Point3::new(4.0, 4.0, 0.0);
        for up in [1.0, -1.0] {
            let tilted = Vec3::new(0.0, fmath::cos(0.1), up * fmath::sin(0.1));
            let c = circle(mid, Vec3::X, tilted);
            let half = 0.5 * TAU;
            for ts in [
                vec![0.0, half, TAU - 4e-6, TAU],
                vec![0.0, half, TAU - 4e-6],
                vec![0.0, 4e-6, half, TAU],
                vec![4e-6, half, TAU],
            ] {
                let got = places(&c, &ts).unwrap();
                assert_eq!(got.len(), 2, "{ts:?}: {got:?}");
                for (p, contact) in got {
                    assert_eq!(contact, Contact::Crossing, "{ts:?}");
                    assert!(p.z.abs() < 1e-9, "{ts:?}: {p:?}");
                }
            }
            // z = up (2 - 2 cos t - dip), its lowest place at the start
            let dip = 6.4e-7;
            let z = Vec3::new(0.0, 0.0, up);
            let c = circle(mid + z * (2.0 - dip), -z, Vec3::X);
            for ts in [[8e-4, TAU - 8e-4], [8.01e-4, TAU - 8e-4]] {
                let got = reading(&c, &ts).map(|(_, contact)| contact);
                assert_eq!(got, Some(Contact::Tangent), "{up} {ts:?}");
            }
        }
        let flat = circle(mid, Vec3::X, Vec3::new(0.0, 1.0, 0.0));
        let quarters = [0.0, 0.25, 0.5, 0.75, 1.0].map(|f| f * TAU);
        assert_eq!(places(&flat, &quarters), None);
    }

    /// A corner of the curve on the sheet, steep on one side and shallow on the other, both
    /// ways round: a touch where both sides are above, a crossing where they are not. With one
    /// side lying in the sheet no side is established there, and nothing is claimed.
    #[test]
    fn a_corner_on_the_sheet_is_read_by_the_slope_of_each_side() {
        for (steep, shallow) in [(1.0, 1e-3), (1e3, 1e-4)] {
            for up in [1.0, -1.0] {
                let z = |a: f64, b: f64| over(1, &[up * a, 0.0, up * b], 0.0, 1.0, 1.0);
                for (a, b) in [(steep, shallow), (shallow, steep)] {
                    assert_eq!(lone(&z(a, b), 0.0), Some(Contact::Tangent), "{up} {a} {b}");
                    assert_eq!(
                        lone(&z(a, -b), 0.0),
                        Some(Contact::Crossing),
                        "{up} {a} -{b}"
                    );
                }
                assert_eq!(lone(&z(steep, 0.0), 0.0), None, "{up} flat after");
                assert_eq!(lone(&z(0.0, steep), 0.0), None, "{up} flat before");
            }
        }
    }

    /// A circle that starts where it crosses the sheet: its sides there are read across its
    /// start.
    #[test]
    fn a_circle_crossing_at_its_start_crosses_twice() {
        let s = sheet(0.0);
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let frame = Frame::new(
            Point3::new(4.0, 4.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::X,
        )
        .unwrap();
        let c = Circle::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap();
        let ce = Extent1d::new(0.0, TAU).unwrap();
        let got = seeded(&(Curve::from(c), ce), &s, &se, res);
        assert_eq!(got.len(), 2, "{got:?}");
        for h in &got {
            assert!(
                matches!(
                    h,
                    CurveSurfaceHit::Point {
                        contact: Contact::Crossing,
                        ..
                    }
                ),
                "{got:?}"
            );
        }
    }

    /// Two crossings with a dip of 0.1 between them stay two, though past the sheet's side the curve
    /// comes back through its plane.
    #[test]
    fn two_crossings_stay_two_though_the_curve_comes_back_past_the_extent() {
        let s = sheet(0.0);
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let c = cubic(
            [
                (0.0, 1.0),
                (1.5, 0.4),
                (2.5, 0.1),
                (3.5, -0.2),
                (4.5, 0.1),
                (6.5, 0.5),
                (12.0, -0.5),
                (16.0, -1.0),
            ]
            .map(|(x, z)| [x, 4.0, z])
            .to_vec(),
        );
        let got = seeded(&c, &s, &se, res);
        let [
            CurveSurfaceHit::Point {
                t: t0,
                point: p0,
                contact: Contact::Crossing,
                ..
            },
            CurveSurfaceHit::Point {
                t: t1,
                point: p1,
                contact: Contact::Crossing,
                ..
            },
        ] = got.as_slice()
        else {
            panic!("two crossings wanted: {got:?}");
        };
        assert!((p1.x - p0.x) > 0.5, "{p0:?} {p1:?}");
        assert!(c.0.point(0.5 * (t0 + t1)).z < -1e-2, "{got:?}");
    }

    /// An arc that turns 8 degrees over a flat sheet of one patch, its lowest point `low` off it
    /// and `part` of the way along: every crossing within the arc, from either side, and none
    /// where it stops short.
    #[test]
    fn a_shallow_arc_that_dips_through_one_patch_crosses_twice() {
        const RADIUS: f64 = 50.0;
        const TURN: f64 = 0.14;
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 8.0, 8.0, 8.0]).unwrap();
        let points = (0..9)
            .map(|i| [f64::from(i / 3) * 4.0, f64::from(i % 3) * 4.0, 0.0])
            .collect();
        let net = Net::new(3, 3, points).unwrap();
        let s = Surface::from(NurbsSurface::new(k.clone(), k, net, None).unwrap());
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let lows = [-0.1, -0.02, -0.01, -1e-3, -1e-4, 1e-4, 0.01];
        for (up, part) in [1.0, -1.0]
            .into_iter()
            .flat_map(|up| [0.5, 0.2, 0.3, 0.8].map(|part| (up, part)))
        {
            // the arc's angle runs from its lowest point, toward `x`
            let ends = [-TURN * part, TURN * (1.0 - part)];
            let x0 = 0.6 - RADIUS * fmath::sin(ends[0]);
            for low in lows {
                let frame = Frame::new(
                    Point3::new(x0, 4.1, up * (RADIUS + low)),
                    Vec3::new(0.0, -up, 0.0),
                    Vec3::new(0.0, 0.0, -up),
                )
                .unwrap();
                let c = Circle::new(frame, Length::from_mm(RADIUS), Sense::Forward).unwrap();
                let ce = Extent1d::new(ends[0], ends[1]).unwrap();
                let got = seeded(&(Curve::from(c), ce), &s, &se, res);
                let mut at: Vec<f64> = got
                    .iter()
                    .map(|h| match h {
                        CurveSurfaceHit::Point {
                            t,
                            contact: Contact::Crossing,
                            ..
                        } => *t,
                        _ => panic!("{up} {part} {low}: {got:?}"),
                    })
                    .collect();
                at.sort_by(f64::total_cmp);
                let half = fmath::acos((RADIUS + low).min(RADIUS) / RADIUS);
                let want: Vec<f64> = [-half, half]
                    .into_iter()
                    .filter(|t| low < 0.0 && ends[0] < *t && *t < ends[1])
                    .collect();
                assert_eq!(at.len(), want.len(), "{up} {part} {low}: {got:?}");
                for (g, w) in at.iter().zip(&want) {
                    assert!((g - w).abs() < 1e-6, "{up} {part} {low}: {got:?}");
                }
            }
        }
    }

    /// Row PF10311: arcs that dip a hair through the wavy sheet off its leaves' middles. The pin's
    /// guesses find both crossings of each; solved on the two sides of the dip alone, one was lost.
    #[test]
    fn a_dip_through_a_wavy_sheet_keeps_both_its_crossings() {
        let s = wavy();
        let Surface::Nurbs(n) = &s else {
            unreachable!()
        };
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        for (v, big, low) in [3.7, 4.7, 5.7]
            .into_iter()
            .flat_map(|v| [30.0, 200.0].map(|big| (v, big)))
            .flat_map(|(v, big)| [1e-3, 1e-2].map(|low| (v, big, low)))
        {
            let j = n.jet::<1>([1.4, v], [Approach::Above; 2]).unwrap();
            let at = |i, k| {
                let q: [f64; 3] = j.get(i, k).unwrap();
                Vec3::new(q[0], q[1], q[2])
            };
            let (p, su) = (at(0, 0), at(1, 0));
            // from below the sheet, its lowest place `low` past it above `(1.4, v)`
            let up = *at(0, 1).cross(su).normalized().unwrap();
            let low_point = Point3::new(p.x, p.y, p.z) - up * low;
            let frame = Frame::new(low_point + up * big, su.cross(up), up * -1.0).unwrap();
            let c = Curve::from(Circle::new(frame, Length::from_mm(big), Sense::Forward).unwrap());
            let turn = 3.0 / big;
            let cc = (c, Extent1d::new(-0.3 * turn, 0.7 * turn).unwrap());
            let (want, _) = intersect_curve_ranged(
                &cc.0,
                &cc.1,
                &s,
                &se,
                res,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let got = seeded(&cc, &s, &se, res);
            assert_eq!(want.len(), 2, "{v} {big} {low}: {want:?}");
            assert_eq!(got.len(), 2, "{v} {big} {low}: {got:?} want {want:?}");
            for (g, w) in got.iter().zip(&want) {
                let (
                    CurveSurfaceHit::Point { point: g, .. },
                    CurveSurfaceHit::Point { point: w, .. },
                ) = (g, w)
                else {
                    panic!("{v} {big} {low}: {got:?} want {want:?}");
                };
                assert!((*g - *w).length() < 1e-6, "{v} {big} {low}: {got:?}");
            }
        }
    }

    /// A sheet of one patch over `[0, 8]^2`, `z = bent (i - 1) (j - 1)` at its nine poles.
    fn one_patch(bent: f64) -> Surface {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 8.0, 8.0, 8.0]).unwrap();
        let points = (0..9)
            .map(|i| (f64::from(i / 3), f64::from(i % 3)))
            .map(|(i, j)| [4.0 * i, 4.0 * j, bent * (i - 1.0) * (j - 1.0)])
            .collect();
        let net = Net::new(3, 3, points).unwrap();
        Surface::from(NurbsSurface::new(k.clone(), k, net, None).unwrap())
    }

    /// The cubic over [`one_patch`] through `z = 0` at `roots`, whose height half way between the
    /// first two is `-deep`.
    fn dip(roots: [f64; 3], deep: f64, back: bool) -> (Curve, Extent1d) {
        let [a, b, c] = roots;
        let m = 0.5 * (a + b);
        let k = -deep / ((m - a) * (m - b) * (m - c));
        // The Bezier heights of the product, by its power form.
        let (c0, c1, c2) = (-a * b * c, a * b + b * c + c * a, -(a + b + c));
        let z = [
            c0,
            c0 + c1 / 3.0,
            c0 + 2.0 * c1 / 3.0 + c2 / 3.0,
            c0 + c1 + c2 + 1.0,
        ];
        let mut points: Vec<[f64; 3]> = [1.0, 3.0, 5.0, 7.0]
            .into_iter()
            .zip(z)
            .map(|(x, z)| [x, 4.0, k * z])
            .collect();
        if back {
            points.reverse();
        }
        cubic(points)
    }

    /// Row PF10311: three crossings of which the seeds find the first and the last, half way
    /// between them within the resolution: the curve is above the sheet after the one and under it
    /// before the other, so the call goes to the certified search, which finds all three.
    #[test]
    fn two_crossings_the_same_way_are_not_the_whole_answer() {
        const T: f64 = 1e-5;
        let roots = [0.7148636510838845, 0.7321223941069919, 0.7554716403431012];
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(T)).unwrap();
        // 1.16 T half way between the first two, 2 T at the most between the others
        for back in [false, true] {
            let got = seeded(&dip(roots, 1.164 * T, back), &one_patch(0.0), &se, res);
            assert_eq!(got.len(), 3, "{back}: {got:?}");
            for (h, i) in got.iter().zip(0..3) {
                let want = if back { 1.0 - roots[2 - i] } else { roots[i] };
                assert!(
                    matches!(h, CurveSurfaceHit::Point { t, contact: Contact::Crossing, .. }
                        if (t - want).abs() < 1e-9),
                    "{back} {want}: {got:?}"
                );
            }
        }
    }

    /// Row PF10311: a curve that dips more than the resolution under a sheet and comes back crosses
    /// it twice, though half way between the crossings it is within the resolution: the place it
    /// was seen past the sheet at keeps them apart. Both ways along, over a flat and a bent sheet.
    /// A dip that stays within the resolution is one meeting.
    #[test]
    fn a_dip_past_the_tolerance_beside_its_middle_is_two_crossings() {
        const T: f64 = 1e-5;
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(T)).unwrap();
        for (bent, back) in [(0.0, false), (0.0, true), (1e-4, false), (1e-4, true)] {
            let s = one_patch(bent);
            let read = |deep: f64| {
                seeded(&dip([0.035, 0.09, -0.05], deep * T, back), &s, &se, res)
                    .into_iter()
                    .map(|h| match h {
                        CurveSurfaceHit::Point { t, contact, .. } => {
                            (if back { 1.0 - t } else { t }, contact)
                        }
                        CurveSurfaceHit::Overlap { .. } => panic!("{bent} {back} {deep}: {h:?}"),
                    })
                    .collect::<Vec<_>>()
            };
            for deep in [0.995, 1.01] {
                let mut got = read(deep);
                got.sort_by(|a, b| a.0.total_cmp(&b.0));
                assert_eq!(got.len(), 2, "{bent} {back} {deep}: {got:?}");
                for ((t, contact), want) in got.iter().zip([0.035, 0.09]) {
                    assert_eq!(*contact, Contact::Crossing, "{bent} {back} {deep}: {got:?}");
                    // `y = 4` is the bent sheet's flat line too
                    assert!((t - want).abs() < 1e-9, "{bent} {back} {deep}: {got:?}");
                }
            }
            let got = read(0.98);
            assert_eq!(got.len(), 1, "{bent} {back}: {got:?}");
            // The kind is not checked: it ought to be a Tangent (row PF10526), and is still read
            // from the one root the guesses find.
            assert!((got[0].0 - 0.09).abs() < 1e-9, "{bent} {back}: {got:?}");
        }
    }

    /// Row PF10311: a circle through the flat sheet at its start, asked how two places of it on
    /// either side of the start lie. A place it is off the sheet at between them keeps them apart,
    /// before the start or after it; one whose foot is on another part of the sheet leaves it
    /// open; one that is not between them says nothing.
    #[test]
    fn a_place_seen_off_the_sheet_keeps_two_apart_across_a_circles_start() {
        let s = one_patch(0.0);
        let Surface::Nurbs(n) = &s else {
            unreachable!()
        };
        let (c, ce) = circle(Point3::new(3.0, 4.0, 0.0), Vec3::X, Vec3::Z);
        let clip = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let (hulls, stop) = (s.hulls().unwrap(), Stop::new());
        let search = Search::new(&c, &ce, n, &hulls, clip, 1e-6, &stop).unwrap();
        let mut budget = Budget::unlimited();
        let off = |t: f64| {
            search
                .off(
                    t,
                    Approach::Above,
                    Point2::new(4.0, 4.0),
                    &mut Budget::unlimited(),
                )
                .unwrap()
                .unwrap()
        };
        let place = |t: f64| (t, off(t).foot);
        let mut ask = |seen: &[Off]| {
            search
                .between(place(-0.1), place(0.1), seen, &mut budget)
                .unwrap()
        };
        assert_eq!(ask(&[]), Between::OneRun);
        assert_eq!(ask(&[off(0.05)]), Between::Seen);
        assert_eq!(ask(&[off(TAU - 0.05)]), Between::Seen);
        assert_eq!(ask(&[off(0.2), off(TAU - 0.2)]), Between::OneRun);
        let away = |t: f64| Off {
            foot: Point2::new(1.0, 4.0),
            ..off(t)
        };
        assert_eq!(ask(&[away(0.05)]), Between::Unsure);
        assert_eq!(ask(&[away(0.03), off(0.05)]), Between::Seen);
        // the curve is on the sheet there: the place was off another part of it
        assert_eq!(ask(&[off(0.0)]), Between::Unsure);
    }

    /// Row PF10311: roots of a circle that crosses the bent sheet at each quarter of a turn, seen
    /// off it in the middle of each half of the second half turn. Without the root between those
    /// two places the reading is undecided, whether the start's root is given at one end of the turn
    /// or at both, and in whichever order the circle runs; with it there are four crossings.
    #[test]
    fn a_missing_root_before_a_circles_start_is_noticed_across_it() {
        let s = one_patch(0.01);
        let Surface::Nurbs(n) = &s else {
            unreachable!()
        };
        let clip = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let hulls = s.hulls().unwrap();
        for back in [false, true] {
            let y = Vec3::Y * if back { -1.0 } else { 1.0 };
            let (c, ce) = circle(Point3::new(4.0, 4.0, 0.0), Vec3::X, y);
            let stop = Stop::new();
            let search = Search::new(&c, &ce, n, &hulls, clip, 1e-5, &stop).unwrap();
            let off = |turn: f64| {
                let (at, start) = (turn * TAU, Point2::new(4.0, 4.0));
                let got = search.off(at, Approach::Above, start, &mut Budget::unlimited());
                got.unwrap().unwrap()
            };
            let read = |turns: &[f64], seen: [f64; 2]| {
                let root = |&turn: &f64| Root {
                    t: turn * TAU,
                    uv: off(turn).foot,
                    gap: 0.0,
                };
                let roots = turns.iter().map(root).collect();
                let seen = seen.map(off);
                match search
                    .read_roots(roots, &seen, &mut Budget::unlimited())
                    .unwrap()
                {
                    Reading::Hits(hits) => Some(hits),
                    Reading::Undecided => None,
                    Reading::SideRun => panic!("{turns:?}"),
                }
            };
            // the missing one before the start, then after it
            for (some, all, seen) in [
                ([0.25, 0.5], [0.25, 0.5, 0.75], [0.625, 0.875]),
                ([0.5, 0.75], [0.25, 0.5, 0.75], [0.125, 0.375]),
            ] {
                for ends in [&[0.0][..], &[1.0], &[0.0, 1.0]] {
                    let got = read(&[ends, &some].concat(), seen);
                    assert!(got.is_none(), "{back} {ends:?} {some:?}: {got:?}");
                    let got = read(&[ends, &all].concat(), seen).unwrap();
                    assert_eq!(got.len(), 4, "{back} {ends:?}: {got:?}");
                    for h in &got {
                        assert!(
                            matches!(
                                h,
                                CurveSurfaceHit::Point {
                                    contact: Contact::Crossing,
                                    ..
                                }
                            ),
                            "{back} {ends:?}: {got:?}"
                        );
                    }
                }
            }
        }
    }

    /// Row PF10311: the same circle searched whole, from starts on a crossing, beside one and
    /// between two, both ways round: it crosses at each quarter of a turn.
    #[test]
    fn a_circle_over_a_bent_sheet_crosses_at_each_quarter_wherever_it_starts() {
        let s = one_patch(0.01);
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        for (from, back) in [0.0, 1e-3, 0.4, 1.57]
            .into_iter()
            .flat_map(|from| [false, true].map(|back| (from, back)))
        {
            let (cos, sin) = (fmath::cos(from), fmath::sin(from));
            let y = Vec3::new(-sin, cos, 0.0) * if back { -1.0 } else { 1.0 };
            let c = circle(Point3::new(4.0, 4.0, 0.0), Vec3::new(cos, sin, 0.0), y);
            let got = seeded(&c, &s, &se, res);
            assert_eq!(got.len(), 4, "{from} {back}: {got:?}");
            for (x, y) in [(6.0, 4.0), (4.0, 6.0), (2.0, 4.0), (4.0, 2.0)] {
                let want = Point3::new(x, y, 0.0);
                assert!(
                    got.iter().any(|h| matches!(h, CurveSurfaceHit::Point { point, contact: Contact::Crossing, .. }
                        if (*point - want).length() < 1e-5)),
                    "{from} {back} {want:?}: {got:?}"
                );
            }
        }
    }

    /// Row PF10311: a line of 2,048 spans that goes through the sheet in each. All its crossings
    /// are found; the units grow no faster than the spans; a tight budget ends the call wherever
    /// it runs out.
    #[test]
    fn a_line_to_and_fro_through_a_sheet_is_searched_within_its_budget() {
        let s = one_patch(0.0);
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let ask = |(c, ce): &(Curve, Extent1d), limit: u64| {
            let mut budget = Budget::new(limit);
            let got = asked((c, ce), &s, &se, res, &mut budget, &Stop::new());
            (got.map(|(hits, _)| hits), budget.used())
        };
        let long = to_and_fro(2048);
        let (hits, whole) = ask(&long, u64::MAX);
        let hits = hits.unwrap();
        assert_eq!(hits.len(), 2048);
        for (i, h) in hits.iter().enumerate() {
            let CurveSurfaceHit::Point { t, contact, .. } = h else {
                panic!("{h:?}");
            };
            assert_eq!(*contact, Contact::Crossing, "{h:?}");
            assert!((t - (i as f64 + 0.5)).abs() < 1e-6, "{i}: {h:?}");
        }
        let (_, half) = ask(&to_and_fro(1024), u64::MAX);
        assert!(whole <= 2 * half + half / 10, "{half} {whole}");
        for limit in [
            1,
            whole / 8,
            whole / 4,
            whole / 2,
            whole - whole / 4,
            whole - 1,
        ] {
            let (got, _) = ask(&long, limit);
            assert!(matches!(got, Err(SurfaceError::Exhausted(_))), "{limit}");
        }
        assert!(ask(&long, whole).0.is_ok());
    }

    /// A line of `n` spans of one unit over [`one_patch`], through `z = 0` in the middle of each.
    fn to_and_fro(n: u32) -> (Curve, Extent1d) {
        let points = (0..=n)
            .map(|i| {
                let up = if i % 2 == 0 { 1e-4 } else { -1e-4 };
                [1.0 + 6.0 * f64::from(i) / f64::from(n), 4.0, up]
            })
            .collect();
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(f64::from));
        knots.push(f64::from(n));
        let k = KnotVector::new(1, knots).unwrap();
        let ce = Extent1d::new(0.0, f64::from(n)).unwrap();
        (Curve::from(NurbsCurve::new(k, points, None).unwrap()), ce)
    }

    /// Row PF10311: a stop or a budget that ends while the brackets of [`to_and_fro`] are held
    /// against the roots ends that step, whether a root lies between or not.
    #[test]
    fn a_bracket_held_against_the_roots_asks_the_budget_and_the_stop() {
        let s = one_patch(0.0);
        let Surface::Nurbs(n) = &s else {
            unreachable!()
        };
        let (c, ce) = to_and_fro(2048);
        let clip = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let (hulls, stop) = (s.hulls().unwrap(), Stop::new());
        let search = Search::new(&c, &ce, n, &hulls, clip, 1e-6, &stop).unwrap();
        let mut free = Budget::unlimited();
        let mid = Point2::new(4.0, 4.0);
        let mut off = |t: f64| {
            search
                .off(t, Approach::Above, mid, &mut free)
                .unwrap()
                .unwrap()
        };
        let mut found = Found::default();
        let mut known = 0;
        for i in 0..2048_u32 {
            let [from, to] = [0.0, 1.0].map(|x| off(f64::from(i) + x));
            if i == 1024 {
                stop.set();
            }
            let got = search.missed(from, to, &found, &mut Budget::unlimited());
            if i == 1024 {
                assert!(matches!(got, Err(Halt::Stopped)), "{got:?}");
                break;
            }
            let root = got.unwrap().unwrap();
            found.add(&[root]);
            known += 1;
            // now that one is known nothing more is looked for, at one step
            let mut budget = Budget::new(search.step_cost);
            let again = search.missed(from, to, &found, &mut budget);
            assert!(matches!(again, Ok(None)), "{again:?}");
            assert_eq!(budget.used(), search.step_cost);
            let short = search.missed(from, to, &found, &mut Budget::new(0));
            assert!(matches!(short, Err(Halt::Exhausted(_))), "{short:?}");
        }
        assert_eq!(known, 1024);
    }

    /// Row PF10311: the chord's zero rounds to an end though numbers lie between: the next number
    /// is read, and a value that never changes sign brings the ends together all the same.
    #[test]
    fn a_closing_ends_where_no_number_is_left_between() {
        for (tiny, big) in [(-1e-20, 1.0), (1e-20, -1.0), (-1.0, 1e-20), (1.0, -1e-20)] {
            for sign in [-1.0, 1.0] {
                let mut c = Closing::new([1.0, tiny], [2.0, big]);
                let mut steps = 0;
                while let Some(m) = c.zero() {
                    let [[lo, _], [hi, _]] = c.ends;
                    assert!(lo < m && m < hi, "{lo} {m} {hi}");
                    c.take(m, sign * 1e-20);
                    steps += 1;
                    assert!(steps < 2000, "{c:?}");
                }
                assert_eq!(c.ends[0][0].next_up(), c.ends[1][0], "{c:?}");
            }
        }
        let near = Closing::new([1.0, -1e-20], [2.0, 1.0]);
        assert_eq!(near.zero(), Some(1.0_f64.next_up()));
    }

    /// Row PF2834: a root on a side line of the extent is read by the pin's boundary-iso step
    /// (`along_side`), not handed to the certified search, and gives what that search gives:
    /// a curve through the wavy sheet at a point of its side `y = 0` (its middle off the
    /// sheet) crosses there; a bent line lying along the flat sheet's side `y = 0` from
    /// `x = 5` to its corner over the first fifteenth of its range, then rising off it, is
    /// that stretch (too short a stretch for the coincidence check's samples to read the
    /// curve as lying on the sheet).
    #[test]
    fn a_root_on_a_side_is_read_by_the_sides_iso() {
        let s = wavy();
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let tol = res.zone().mm();
        let stop = Stop::new();
        let Surface::Nurbs(n) = &s else {
            unreachable!()
        };
        let p = n.point([3.0, 0.0], [Approach::Above; 2]).unwrap();
        let through = cubic(
            (0..4)
                .map(|i| {
                    let f = f64::from(i) / 3.0 - 0.3;
                    [p[0], f, p[2] + 2.0 * f]
                })
                .collect(),
        );
        let bent = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 0.2, 1.6, 3.0, 3.0]).unwrap(),
            vec![
                [5.0, 0.0, 0.0],
                [8.0, 0.0, 0.0],
                [9.0, 0.0, 1.0],
                [20.0, 0.0, 10.0],
            ],
            None,
        )
        .unwrap();
        let along = (Curve::from(bent), Extent1d::new(0.0, 3.0).unwrap());
        let flat = sheet(0.0);
        for (i, (cc, s)) in [(through, &s), (along, &flat)].iter().enumerate() {
            let (c, ce) = cc;
            let (want, _) =
                intersect_curve_ranged(c, ce, s, &se, res, &mut Budget::unlimited(), &stop)
                    .unwrap();
            let got = seeded(cc, s, &se, res);
            assert_eq!(got.len(), 1, "{i}: {got:?} want {want:?}");
            assert_eq!(want.len(), 1, "{i}: {got:?} want {want:?}");
            match (&got[0], &want[0]) {
                (
                    CurveSurfaceHit::Point {
                        point: gp,
                        contact: gc,
                        ..
                    },
                    CurveSurfaceHit::Point {
                        point: wp,
                        contact: wc,
                        ..
                    },
                ) => {
                    assert_eq!(gc, wc, "{i}");
                    assert!((*gp - *wp).length() <= 10.0 * tol, "{i}: {gp:?} vs {wp:?}");
                }
                (CurveSurfaceHit::Overlap { t: g }, CurveSurfaceHit::Overlap { t: w }) => {
                    assert!((g.min() - w.min()).abs() <= 1e-6, "{i}: {g:?} vs {w:?}");
                    assert!((g.max() - w.max()).abs() <= 1e-6, "{i}: {g:?} vs {w:?}");
                }
                (g, w) => panic!("{i}: {g:?} want {w:?}"),
            }
        }
    }

    /// [`Search::roots_between`] of the places `ts` of a line of poles `(x, z)` in tolerances over the flat
    /// sheet, one a knot, from the knot `t0` in steps of `step`; and [`Search::one_visit`] of them.
    fn way(poles: &[[f64; 2]], t0: f64, step: f64, ts: [f64; 2]) -> (Between, Option<bool>) {
        way_seen(poles, t0, step, ts, &[])
    }

    /// [`way`] with the line's places at `seen` told as seen off the sheet.
    fn way_seen(
        poles: &[[f64; 2]],
        t0: f64,
        step: f64,
        ts: [f64; 2],
        seen: &[f64],
    ) -> (Between, Option<bool>) {
        let tol = 1e-6;
        let at = |i: usize| t0 + step * i as f64;
        let last = poles.len() - 1;
        let mut knots = vec![t0];
        knots.extend((0..=last).map(at));
        knots.push(at(last));
        let points = poles.iter().map(|[x, z]| [4.0 + x * tol, 4.0, z * tol]);
        let k = KnotVector::new(1, knots).unwrap();
        let c = Curve::from(NurbsCurve::new(k, points.collect(), None).unwrap());
        let ce = Extent1d::new(t0, at(last)).unwrap();
        let s = sheet(0.0);
        let Surface::Nurbs(n) = &s else { panic!() };
        let hulls = s.hulls().unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let stop = Stop::new();
        let search = Search::new(&c, &ce, n, &hulls, clip, tol, &stop).unwrap();
        let [l, r] = ts.map(|t| {
            let [u, v] = search.float_foot(t, [4.0, 4.0]).unwrap();
            let uv = Point2::new(u, v);
            Root {
                t,
                uv,
                gap: search.gap(uv, t),
            }
        });
        let mut budget = Budget::unlimited();
        let near = [l.uv, r.uv].map(|uv| (&search, uv.to_array()));
        let visit = search.one_visit(ts, &near, &mut budget).unwrap();
        let off = |&t: &f64| {
            let got = search.off(t, Approach::Above, l.uv, &mut Budget::unlimited());
            got.unwrap().unwrap()
        };
        let seen: Vec<_> = seen.iter().map(off).collect();
        let how = search.roots_between(&l, &r, false, &seen, &mut budget);
        (how.unwrap(), visit)
    }

    /// t2's review 1326Z (PF9667): a way out of four tolerances in the first quarter between two
    /// places, the middle back on the face. Two places within the tolerance are parted by it, at a
    /// parameter of 2^40 too, where it is a few steps long; two farther apart are left to the
    /// certified search, not one run by the middle alone. A way that stays by the face is one.
    #[test]
    fn a_way_out_beside_a_middle_on_the_face_is_not_joined_across() {
        let out = |x: f64| {
            [
                [0.0, 0.0],
                [0.1 * x, 4.0],
                [0.2 * x, 0.0],
                [0.6 * x, 0.0],
                [x, 0.0],
            ]
        };
        for t0 in [0.0, 1_099_511_627_776.0] {
            let step = 1.0 / 512.0;
            let ts = [t0, t0 + 4.0 * step];
            assert!(matches!(
                way(&out(0.5), t0, step, ts),
                (Between::Seen, Some(false))
            ));
            assert!(matches!(
                way(&out(5.0), t0, step, ts),
                (Between::Unsure, Some(false))
            ));
            let by = [[0.0, 0.0], [0.1, 0.5], [0.2, 0.0], [0.3, 0.2], [0.5, 0.0]];
            assert!(matches!(
                way(&by, t0, step, ts),
                (Between::Same, Some(true))
            ));
        }
    }

    /// Rows PF9667 and PF10311, one rule: a way out beside a middle on the face, five tolerances
    /// from root to root. At a place the seeds saw they closed in on the crossings either side of it,
    /// and the two are apart; one they did not see leaves the call to the certified search. Within
    /// the tolerance the proof alone says it, seen or not.
    #[test]
    fn a_way_out_the_seeds_saw_parts_two_and_one_they_missed_is_left_open() {
        let out = |x: f64| {
            [
                [0.0, 0.0],
                [0.1 * x, 4.0],
                [0.2 * x, 0.0],
                [0.6 * x, 0.0],
                [x, 0.0],
            ]
        };
        let ask = |x: f64, seen: &[f64]| way_seen(&out(x), 0.0, 1.0, [0.0, 4.0], seen).0;
        assert_eq!(ask(5.0, &[]), Between::Unsure);
        assert_eq!(ask(5.0, &[1.0]), Between::Seen);
        assert_eq!(ask(0.5, &[]), Between::Seen);
        assert_eq!(ask(0.5, &[1.0]), Between::Seen);
        // seen where the curve stays by the sheet: no way out within the tolerance, and farther
        // apart maybe off another part of it
        let by = |x: f64| [[0.0, 0.0], [0.2 * x, 0.5], [0.4 * x, 0.0], [x, 0.0]];
        let ask = |x: f64| way_seen(&by(x), 0.0, 1.0, [0.0, 3.0], &[1.0]).0;
        assert_eq!(ask(0.5), Between::Same);
        assert_eq!(ask(5.0), Between::Unsure);
    }

    /// The same two rows, a whole search: a cubic that goes through the flat sheet three times within
    /// half a tolerance along it, ten tolerances up and down between. All three are told, where each
    /// was one with the next by its place alone.
    #[test]
    fn three_crossings_within_the_tolerance_are_three() {
        let tol = 1e-5;
        let roots = [0.25, 0.5, 0.8];
        let (c, ce) = dip(roots, 10.0 * tol, false);
        let Curve::Nurbs(n) = &c else { unreachable!() };
        let k = KnotVector::new(3, n.knots().to_vec()).unwrap();
        let points = n.points().iter().map(|p| {
            // 6 along the sheet becomes half a tolerance
            [4.0 + (p[0] - 4.0) / 12.0 * tol, p[1], p[2]]
        });
        let c = Curve::from(NurbsCurve::new(k, points.collect(), None).unwrap());
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let res = Resolution::new(Length::from_mm(tol)).unwrap();
        let hits = seeded(&(c, ce), &one_patch(0.0), &se, res);
        let at: Vec<_> = (hits.iter())
            .filter_map(|h| match h {
                CurveSurfaceHit::Point { t, contact, .. } => {
                    (*contact == Contact::Crossing).then_some(*t)
                }
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .collect();
        assert_eq!((hits.len(), at.len()), (3, 3), "{hits:?}");
        for (t, root) in at.iter().zip(roots) {
            assert!((t - root).abs() < 1e-6, "{hits:?}");
        }
    }

    /// Where the way between two contacts goes no farther than the tolerance itself, neither is
    /// proved, and the two are undecided whichever run they are of.
    #[test]
    fn a_way_as_far_as_the_tolerance_is_undecided() {
        let up = [[0.0, 0.0], [0.25, 1.0], [0.5, 0.0]];
        let (between, visit) = way(&up, 0.0, 0.5, [0.0, 1.0]);
        assert!(matches!(between, Between::Unsure), "{between:?}");
        assert_eq!(visit, None);
    }

    /// An ellipse 0.5 tolerances wide standing six high through the flat sheet, its start at its top:
    /// the way across its start leaves the sheet as the other one does, and its two crossings stay
    /// two, though they are within the tolerance of each other.
    #[test]
    fn a_way_out_across_a_closed_curves_start_keeps_two_crossings() {
        let tol = 1e-6;
        let frame = Frame::new(
            Point3::new(4.0, 4.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let [a, b] = [3.0, 0.25].map(|x| Length::from_mm(x * tol));
        let c = Curve::Ellipse(scx_curve::Ellipse::new(frame, a, b, Sense::Forward).unwrap());
        let ce = Extent1d::new(0.0, TAU).unwrap();
        let se = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let got = places(&(c.clone(), ce), &[0.25 * TAU, 0.75 * TAU]).unwrap();
        assert!(
            matches!(got[..], [(_, Contact::Crossing), (_, Contact::Crossing)]),
            "{got:?}"
        );
        let res = Resolution::new(Length::from_mm(tol)).unwrap();
        assert_eq!(seeded(&(c, ce), &sheet(0.0), &se, res).len(), 2);
    }

    /// t2's review 1342C (PF9667): three roots 0.75 tolerances apart, the curve on the sheet up to the
    /// second (a tenth off it there) and four tolerances out for a moment after it, where neither the middle nor a quarter
    /// of the way from the first to the third falls. The second is left out for the first, and the
    /// way out beside it is found all the same: two contacts at the curve's ends, no overlap.
    #[test]
    fn a_way_out_beside_a_root_left_out_is_found() {
        let tol = 1e-6;
        let at = [0.0, 0.5, 0.55, 0.62, 0.69, 1.0];
        let mut knots = vec![0.0];
        knots.extend(at);
        knots.push(1.0);
        let points = [
            [0.0, 0.0],
            [0.75, 0.1],
            [0.8, 0.0],
            [0.9, 4.0],
            [1.0, 0.0],
            [1.5, 0.0],
        ]
        .map(|[x, z]| [4.0 + x * tol, 4.0, z * tol]);
        let k = KnotVector::new(1, knots).unwrap();
        let c = Curve::from(NurbsCurve::new(k, points.to_vec(), None).unwrap());
        let ce = Extent1d::new(0.0, 1.0).unwrap();
        let got = places(&(c, ce), &[0.0, 0.5, 1.0]).unwrap();
        let [(a, _), (b, _)] = got[..] else {
            panic!("{got:?}")
        };
        assert!(((b - a).length() - 1.5 * tol).abs() < 1e-3 * tol, "{got:?}");
    }

    /// A curve of degree 1 through `(4 + t / 524288, 4, z)` at each `(t, z)`: the places at 0 and at
    /// [`NEARLY`] lie a hair within 1e-6 of each other, the stored points a rounding farther.
    fn slow(at: &[(f64, f64)]) -> (Curve, Extent1d) {
        let (a, b) = (at[0].0, at[at.len() - 1].0);
        let mut knots = vec![a];
        knots.extend(at.iter().map(|&(t, _)| t));
        knots.push(b);
        let points = at.iter().map(|&(t, z)| [4.0 + t / 524_288.0, 4.0, z]);
        let k = KnotVector::new(1, knots).unwrap();
        let c = Curve::from(NurbsCurve::new(k, points.collect(), None).unwrap());
        let gap = (c.point(NEARLY) - c.point(0.0)).length();
        assert!(NEARLY / 524_288.0 < 1e-6 && 1e-6 < gap, "{gap:e}");
        (c, Extent1d::new(a, b).unwrap())
    }

    const NEARLY: f64 = 0.524_287_999_999_947_6;

    /// t2's review 1344O (PF9667): two roots a hair within the tolerance of each other, their stored
    /// points a rounding farther, and the curve four tolerances out for a moment between them, where
    /// no sample falls. Asked by proof, they are two contacts; by the samples they were one overlap.
    #[test]
    fn a_way_out_between_roots_a_rounding_past_the_tolerance_is_found() {
        let c = slow(&[
            (0.0, 0.0),
            (1.0 / 32.0, 0.0),
            (1.0 / 16.0, 4e-6),
            (3.0 / 32.0, 0.0),
            (1.0, 0.0),
        ])
        .0;
        let ce = Extent1d::new(0.0, NEARLY).unwrap();
        let got = places(&(c, ce), &[0.0, NEARLY]).unwrap();
        assert!(
            matches!(got[..], [(_, Contact::Crossing), (_, Contact::Crossing)]),
            "{got:?}"
        );
    }

    /// The same two places on a curve that stays on the sheet: a contact told at both is one, and a
    /// root at the second is of a stretch that ends at the first. Places two tolerances apart are
    /// proved apart.
    #[test]
    fn places_a_rounding_past_the_tolerance_are_one_where_the_curve_stays() {
        let (c, ce) = slow(&[-1.0, 0.0, 3.0 / 32.0, 1.0].map(|t| (t, 0.0)));
        let s = sheet(0.0);
        let Surface::Nurbs(n) = &s else { panic!() };
        let hulls = s.hulls().unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let stop = Stop::new();
        let search = Search::new(&c, &ce, n, &hulls, clip, 1e-6, &stop).unwrap();
        let apart = |a: f64, b: f64| {
            let gate = search.gate();
            let budget = &mut Budget::unlimited();
            gate.apart(&gate.place(a), &gate.place(b), budget).unwrap()
        };
        assert!(!apart(0.0, NEARLY) && apart(-NEARLY, NEARLY));
        let [first, second] = [0.0, NEARLY].map(|t| {
            let [u, v] = search.float_foot(t, [4.0, 4.0]).unwrap();
            let uv = Point2::new(u, v);
            let gap = search.gap(uv, t);
            Root { t, uv, gap }
        });
        let budget = &mut Budget::unlimited();
        let told = [first, second].map(|r| search.point_hit(r.t, r.uv, Contact::Crossing).unwrap());
        assert_eq!(search.dedup(told.to_vec(), budget).unwrap().len(), 1);
        let mut roots = vec![second];
        let stretch = Extent1d::new(-1.0, 0.0).unwrap();
        assert!(search.outside(&mut roots, &[stretch], budget).unwrap());
        assert!(roots.is_empty());
    }

    /// t2's review 1347A (PF9667): the curve through the sheet halfway along each of its `n` spans, each
    /// crossing about two tolerances from the next. Told apart, every place is enclosed once however
    /// many it is compared with, a unit each beside one for every pair compared, wherever hits are:
    /// in one search, with the stretches along a side (both arms), and across a seam's parts. With no
    /// budget left, or stopped, none of them tells anything.
    #[test]
    fn crossings_told_apart_are_enclosed_once_each_and_charged() {
        let s = sheet(0.0);
        let Surface::Nurbs(net) = &s else { panic!() };
        let hulls = s.hulls().unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        for n in [16_u32, 64, 256] {
            let z = |i| if i % 2 == 0 { 1e-3 } else { -1e-3 };
            let at: Vec<_> = (0..=n).map(|i| (f64::from(i), z(i))).collect();
            let (c, ce) = slow(&at);
            let halfway = || (0..n).map(|i| f64::from(i) + 0.5);
            let stretch = |t: f64| Extent1d::new(t, t + 0.125).unwrap();
            // four stretches past the crossings of interest, on the curve
            let along = [0.0, 1.0, 2.0, 3.0].map(stretch);
            let ask = |stop: &Stop, budget: &mut Budget| {
                let search = Search::new(&c, &ce, net, &hulls, clip, 1e-6, stop).unwrap();
                let root = |t: f64| {
                    let uv = Point2::new(4.0, 4.0);
                    Root { t, uv, gap: 0.0 }
                };
                let hits = || -> Vec<_> {
                    halfway()
                        .map(|t| {
                            search
                                .point_hit(t, Point2::new(4.0, 4.0), Contact::Crossing)
                                .unwrap()
                        })
                        .collect()
                };
                let mut used = Vec::new();
                let mut told = Vec::new();
                let mut from = budget.used();
                let mut note = |got: Result<usize, SurfaceError>, budget: &Budget| {
                    used.push(budget.used() - from);
                    from = budget.used();
                    told.push(got);
                };
                let got = search.dedup(hits(), budget);
                note(got.map(|h| h.len()).map_err(Into::into), budget);
                let mut roots: Vec<_> = halfway().map(root).collect();
                let got = search.outside(&mut roots, &along, budget);
                note(got.map(|_| roots.len()).map_err(Into::into), budget);
                let on = (&s, &**net);
                let got = with_stretches(&c, &ce, on, clip, &along, hits(), 1e-6, budget, stop);
                note(got.map(|h| h.len() - along.len()), budget);
                let parts = [clip, clip];
                let found = (hits().into_iter().enumerate())
                    .map(|(i, h)| (i % 2, h, Some(Point2::new(4.0, 4.0))))
                    .collect();
                let got = across_parts(
                    &c,
                    &ce,
                    on,
                    (&clip, &parts, [false; 2]),
                    found,
                    1e-6,
                    budget,
                    stop,
                );
                note(got.map(|h| h.len()), budget);
                (told, used)
            };
            let (told, used) = ask(&Stop::new(), &mut Budget::unlimited());
            assert!(
                told.iter().all(|t| matches!(t, Ok(k) if *k == n as usize)),
                "{told:?}"
            );
            let n = u64::from(n);
            let (pairs, ends) = (n * (n - 1) / 2, 8);
            let beside = n * ends + n + ends;
            // in one search the crossings are told apart along the curve's way, two tolerances from each
            // other: no pair is compared
            assert_eq!(used, [n, beside, beside, pairs + n]);
            let (told, _) = ask(&Stop::new(), &mut Budget::new(0));
            let spent = |t: &_| matches!(t, Err(SurfaceError::Exhausted(_)));
            assert!(told.iter().all(spent), "{told:?}");
            let stop = Stop::new();
            stop.set();
            let (told, _) = ask(&stop, &mut Budget::unlimited());
            let stopped = |t: &_| matches!(t, Err(SurfaceError::Stopped));
            assert!(told.iter().all(stopped), "{told:?}");
        }
    }

    /// t2's review 1342C (PF9667): a thin ellipse through a flat wall at two places 0.77 tolerances
    /// apart either side of its tip, the tip 3.5 tolerances off the wall. At home the way across the
    /// tip is proved out, as the long way is: two contacts. A turn from `2^44` on is rounded by more
    /// than the way across the tip, and `a + TAU` is the second place to the bit: undecided, never
    /// one.
    #[test]
    fn a_turn_rounded_onto_another_place_is_not_the_same_place() {
        let tol = 1e-5;
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let [long, short] = [100.0, 0.003].map(Length::from_mm);
        let c =
            Curve::Ellipse(scx_curve::Ellipse::new(frame, long, short, Sense::Forward).unwrap());
        // the wall through the ellipse's points at `a` and `b`, square to its plane
        let ask = |a: f64, b: f64| {
            let (p, q) = (c.point(a), c.point(b));
            let k = (p.x - q.x) / (p.y - q.y);
            let at = |y: f64, z: f64| [p.x + k * (y - p.y), y, z];
            let net = vec![at(-1.0, -1.0), at(-1.0, 1.0), at(1.0, -1.0), at(1.0, 1.0)];
            let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = Net::new(2, 2, net).unwrap();
            let s = Surface::from(NurbsSurface::new(line.clone(), line, net, None).unwrap());
            let Surface::Nurbs(n) = &s else { panic!() };
            let hulls = s.hulls().unwrap();
            let clip = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let ce = Extent1d::new(a, a + 7.0).unwrap();
            let stop = Stop::new();
            let search = Search::new(&c, &ce, n, &hulls, clip, tol, &stop).unwrap();
            assert!(search.closed);
            assert!((p - q).length() < 0.8 * tol, "{:?}", (p - q).length());
            let [l, h] = [b, a].map(|t| {
                let [u, v] = search.float_foot(t, [0.5, 0.5]).unwrap();
                let uv = Point2::new(u, v);
                let gap = search.gap(uv, t);
                assert!(gap < 1e-3 * tol, "{t}: {gap}");
                Root { t, uv, gap }
            });
            let mut budget = Budget::unlimited();
            let near = [l.uv, h.uv].map(|uv| (&search, uv.to_array()));
            let visit = search.one_visit([a, b], &near, &mut budget).unwrap();
            let across = search
                .roots_between(&l, &h, true, &[], &mut budget)
                .unwrap();
            (visit, across)
        };
        let far = 17_592_186_044_416.0 + 181.8125;
        assert!((far + TAU).total_cmp(&(far + 6.28125)).is_eq());
        assert!(matches!(ask(far, far + TAU), (None, Between::Unsure)));
        // the same two places at home, by their heights over the ellipse's long axis
        let [up, down] = [far, far + TAU].map(|t| fmath::asin(c.point(t).y / 0.003));
        assert!(up * down < 0.0, "{up} {down}");
        let (lo, hi) = (up.max(down), up.min(down) + TAU);
        assert!(matches!(ask(lo, hi), (Some(false), Between::Seen)));
    }

    /// The start of a closed curve on the sheet, told at both ends of its turn, is one place.
    #[test]
    fn a_start_told_a_turn_on_is_the_same_place() {
        let (c, ce) = circle(
            Point3::new(4.0, 4.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let s = sheet(0.0);
        let Surface::Nurbs(n) = &s else { panic!() };
        let hulls = s.hulls().unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 8.0, 8.0).unwrap();
        let stop = Stop::new();
        let search = Search::new(&c, &ce, n, &hulls, clip, 1e-6, &stop).unwrap();
        let near = [(&search, search.float_foot(0.0, [4.0, 4.0]).unwrap())];
        let mut budget = Budget::unlimited();
        assert_eq!(
            search.one_visit([0.0, TAU], &near, &mut budget).unwrap(),
            Some(true)
        );
    }
}
