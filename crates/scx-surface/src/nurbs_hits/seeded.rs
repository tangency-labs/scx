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
//! - **Reading** (the combining): roots within `tol` of each other are one; two neighbours along
//!   the curve whose middle lies within `tol` of the surface are one run, on a closed curve
//!   across its start too. A run of more than one root that reaches the curve's ends at both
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

use core::f64::consts::TAU;
use core::fmt;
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

use super::{Halt, Job, Search, TOUCH_REL, dedup, order};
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

/// A root the local solves found: the curve's parameter, the surface's, and the distance of
/// the two points.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Root {
    pub(crate) t: f64,
    pub(crate) uv: Point2,
    pub(crate) gap: f64,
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
    /// The drop's meetings are asked under `proofs`.
    pub(super) fn seeded(
        &self,
        licence: &Licence<'_>,
        proofs: Proofs,
        budget: &mut Budget,
    ) -> Result<Option<(Vec<CurveSurfaceHit>, bool)>, Halt> {
        let mut roots = Vec::new();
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
                    self.local_pair(&Cell { u, v, t }, &room, bigger, &mut roots, budget)?;
                }
            }
        }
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
        self.outside(&mut roots, &along);
        let (mut hits, dropped) = match self.read_roots(roots.clone(), budget)? {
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
                self.outside(&mut roots, &drop);
                let Reading::Hits(hits) = self.read_roots(roots, budget)? else {
                    return Ok(None);
                };
                along.extend(drop);
                (hits, true)
            }
        };
        hits.extend(along.into_iter().map(|t| CurveSurfaceHit::Overlap { t }));
        hits.sort_by(order);
        dedup(&mut hits, self.tol);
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
    /// also a turn on, as [`Self::stretches`] joins one across the start), or within `tol` of
    /// one of its ends.
    fn outside(&self, roots: &mut Vec<Root>, stretches: &[Extent1d]) {
        roots.retain(|r| {
            let p = self.c.point(r.t);
            let turns: &[f64] = if self.closed { &[0.0, TAU] } else { &[0.0] };
            !stretches.iter().any(|t: &Extent1d| {
                turns
                    .iter()
                    .any(|k| t.min() <= r.t + k && r.t + k <= t.max())
                    || [t.min(), t.max()]
                        .into_iter()
                        .any(|e| (self.c.point(e) - p).length() <= self.tol)
            })
        });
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
    fn local(&self) -> Local<'_> {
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
                if gap < self.tol && best.is_none_or(|b| gap < b.gap) {
                    best = Some(Root { t, uv, gap });
                }
            }
            roots.extend(best);
        }
        Ok(())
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
            let seam = self.seams.get(a).copied().flatten().is_some();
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
    /// first's, the start itself (read at both ends of the turn) once.
    // perf: one foot more a closed curve whose roots are two runs or more
    fn join_across_start(
        &self,
        runs: &mut Vec<Vec<Root>>,
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        let (Some(last), [head, .., tail]) = (runs.len().checked_sub(1), runs.as_slice()) else {
            return Ok(());
        };
        let (Some(h), Some(l)) = (head.first().copied(), tail.last().copied()) else {
            return Ok(());
        };
        let l = Root { t: l.t - TAU, ..l };
        let same = (self.c.point(l.t) - self.c.point(h.t)).length() <= self.tol;
        if !same && !self.one_run(l.t, l.uv, h.t, h.uv, budget)? {
            return Ok(());
        }
        let mut merged: Vec<Root> = runs
            .remove(last)
            .into_iter()
            .map(|r| Root { t: r.t - TAU, ..r })
            .collect();
        if let Some(head) = runs.first_mut() {
            if same {
                if l.gap < h.gap {
                    head.remove(0);
                } else {
                    merged.pop();
                }
            }
            merged.append(head);
            *head = merged;
        }
        Ok(())
    }

    /// The pin's combining of the roots, read as the certified answer reads its runs (module
    /// docs).
    fn read_roots(&self, mut roots: Vec<Root>, budget: &mut Budget) -> Result<Reading, Halt> {
        roots.retain(|r| r.t.is_finite() && r.uv.x.is_finite() && r.uv.y.is_finite());
        roots.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.gap.total_cmp(&b.gap)));
        // Roots within `tol` of each other in space are one, the nearer kept.
        let mut one: Vec<Root> = Vec::with_capacity(roots.len());
        for r in roots {
            let p = self.c.point(r.t);
            match one.last_mut() {
                Some(l) if (self.c.point(l.t) - p).length() <= self.tol => {
                    if r.gap < l.gap {
                        *l = r;
                    }
                }
                _ => one.push(r),
            }
        }
        // Neighbours whose middle lies within `tol` of the surface are one run.
        let mut runs: Vec<Vec<Root>> = Vec::new();
        for r in one {
            let joined = match runs.last().and_then(|run| run.last()) {
                Some(l) => self.one_run(l.t, l.uv, r.t, r.uv, budget)?,
                None => false,
            };
            match runs.last_mut() {
                Some(run) if joined => run.push(r),
                _ => runs.push(vec![r]),
            }
        }
        if self.closed {
            self.join_across_start(&mut runs, budget)?;
        }
        let (lo_end, hi_end) = (self.ce.min(), self.ce.max());
        let touch = TOUCH_REL * (lo_end.abs().max(hi_end.abs()) + 1.0);
        let at_lo = |r: &Root| !self.closed && r.t <= lo_end + touch;
        let at_hi = |r: &Root| !self.closed && r.t >= hi_end - touch;
        let mut hits = Vec::new();
        for (i, run) in runs.iter().enumerate() {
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
                Some(j) => runs.get(j).and_then(|n| n.last()).map(|n| n.t),
                None if self.closed => runs.last().and_then(|n| n.last()).map(|n| n.t - TAU),
                None => None,
            }
            .map_or(lo_end, |t| 0.5 * (t + first.t));
            let after = match runs.get(i + 1) {
                Some(n) => n.first().map(|n| n.t),
                None if self.closed => runs.first().and_then(|n| n.first()).map(|n| n.t + TAU),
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
            hits.extend(self.point_hit(t, r.uv, contact));
        }
        hits.sort_by(order);
        dedup(&mut hits, self.tol);
        Ok(Reading::Hits(hits))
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
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::super::Search;
    use super::{Cell, Local, Reading, Root};
    use crate::intersect::{
        Contact, CurveSurfaceHit, intersect_curve_ranged, intersect_curve_ranged_seeded,
    };
    use crate::surface::Surface;
    use crate::{SpindlePart, TorusPart};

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
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let d = Proofs::Sample.fork_decision(
            DecisionSite::CoincidenceCheck,
            &mut (&mut budget, &stop),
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
                        )
                        .unwrap();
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
                let p = n.point([x, 0.0], [scx_nurbs::Approach::Above; 2]).unwrap();
                p[2]
            })
            .fold(f64::NEG_INFINITY, f64::max);
        let end = n
            .point([3.5, 6.25], [scx_nurbs::Approach::Above; 2])
            .unwrap();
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
        match search.read_roots(roots, &mut Budget::unlimited()).unwrap() {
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
        let p = n
            .point([3.0, 0.0], [scx_nurbs::Approach::Above; 2])
            .unwrap();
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
}
