// Written for solidcorex. Apache-2.0.
//! How far a face rises along an axis inside a cylinder about it ([`face_rise`]), and where
//! material comes back above a point along a direction ([`material_reentry`]): the pin's
//! `face_rise` (row `LP3-B`), which a hole's entry reads to know how high a curved face
//! stands over its seat and whether the column re-enters the body.
//!
//! **The rise.** Over the disc of `radius` about the axis through `foot`, the greatest
//! height `(S - foot) . axis` of the face's points whose outward normal (out of the material,
//! from the regions) leans no more than `1e-6` against the axis. It is read in the pin's
//! order:
//!
//! 1. Newton feet: from the foot's own uv, five Newton steps toward each of 96 targets (four
//!    rings of 24) in the plane across the axis, every step's point considered.
//! 2. A 9 x 9 grid over the face's uv box, for a face that folds back into the column.
//! 3. A local refinement of the best uv: 16 rounds of the eight neighbours at a step from a
//!    twentieth of the box, halved each round. Then (not the pin's) a best on the rim is
//!    refined by golden section over the rim's angle, a Newton foot at each: the
//!    eight-neighbour steps stall where the rim cuts them aslant.
//! 4. On a NURBS or procedural face, its Bézier patches (clipped to the uv box), split by
//!    halves as far as ten times (2048 patches at most): a patch whose hull cannot stand
//!    above the best, or lies off the column, is dropped; one wholly in the column whose
//!    centre or a corner faces along the axis and which cannot be split further gives its
//!    hull's top.
//! 5. Where the best point lies off the face's trim, rays fired along the axis from the foot
//!    and from 32 points on two rings (a rim best refined by golden section), and a bisection
//!    from the foot's uv toward the best, keeping points on the face.
//!
//! A face whose uv box is not bounded is read by the rays alone.
//!
//! **Re-entry.** From the origin and 64 points on four rings inside `reach` of the axis, a
//! ray along the direction from a little behind the point: its face crossings in
//! `(0, top)` cut the column into gaps, and the middle of each gap wider than the separation
//! is classified. The first material after air gives that sample's re-entry height; the
//! least over the samples is the answer.
//!
//! **Basis.** Both are Sampled, owed [`Owed::ColumnRise`]: the heights are the best of the
//! points read, and the hull's top is an upper estimate kept only where the patch is fully
//! split. The certified hulls bound each patch, but no bound on the whole is claimed.
//!
//! **Differences from the pin.** A face with material on both sides or neither is refused
//! ([`NoMaterialSide`](BodyqRefusal::NoMaterialSide)), not read with every normal allowed; a
//! failing ray, foot or classification is an error, not a miss; a rise or re-entry of no
//! height is `None` (the pin's net path answered `Some(0)`). The outward normal comes from
//! the regions, so the caller passes no face normal.

use scx_brep::{Brep, EntityKind, Face, FaceId, FaceSide, UvSide};
use scx_curve::{Curve, Line};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{atan2, sin_cos};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{SurfaceJets, TurnedHit, Turns, intersect_curve, read_as};

use crate::classify::{PointClass, classify_point};
use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::geom::{ABOVE, coincidence, uv_rank};
use crate::pick::pick;
use crate::reach::{finite, finite_point, positive, unit3};
use crate::reads::face_contains;

/// A height along an axis, read by sampling.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rise {
    /// The height above the plane through the foot (or origin) across the axis, in mm.
    pub height: f64,
    /// Always [`Basis::Sampled`], owed [`Owed::ColumnRise`].
    pub basis: Basis,
}

impl Rise {
    const fn sampled(height: f64) -> Self {
        Self {
            height,
            basis: Basis::Sampled {
                owed: Owed::ColumnRise,
            },
        }
    }
}

/// The least `normal . axis` a point may have and still count: it faces along the axis.
const FRONT: f64 = -1e-6;
/// The deepest a Bézier patch is split.
const MAX_DEPTH: usize = 10;
/// The most patches visited.
const MAX_PATCHES: usize = 2048;

/// How far face `face` rises along `axis` above the plane through `foot` across it, inside
/// the cylinder of `radius` about the axis through `foot` (see the module): the greatest
/// height of its points there whose outward normal faces along the axis. `accuracy` is the
/// height the subdivision settles to (at least `1e-4`). `None` where no such point stands
/// above the plane.
///
/// # Errors
///
/// Refused for a face the body does not have, a point or axis that is not finite, an axis
/// of no length, a radius not above zero, an accuracy negative or not finite, or a face with
/// material on both sides or neither; the surface's errors where a foot or a ray cannot be
/// found; Exhausted or Cancelled.
#[expect(clippy::too_many_arguments, reason = "the column and the run's budget")]
pub fn face_rise(
    body: &Brep,
    face: FaceId,
    foot: Point3,
    axis: Vec3,
    radius: Length,
    accuracy: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rise>, BodyqError> {
    finite_point(foot)?;
    let n = unit3(axis)?;
    let r = positive(radius)?;
    let acc = finite(accuracy.mm())?;
    if acc < 0.0 {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let f = body
        .face(face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: scx_brep::Entity::Face(face),
        }))?;
    let sign = outward_sign(f)?;
    let col = Column::new(foot, n, r);
    let uv_box = f
        .uv_box()
        .ok_or(BodyqError::Defect(BodyqDefect::NoUvBox { face }))?;
    let height = if bounded(&uv_box) {
        let mut s = Search {
            body,
            face: f,
            col: &col,
            sign,
            uv_box,
            jets: f.surface().jets::<1>(),
            best: Best::default(),
        };
        s.run(acc.max(1e-4), budget, stop)?
    } else {
        ray_rise(body, f, &col, sign, budget, stop)?
    };
    Ok((height > 0.0).then(|| Rise::sampled(height)))
}

/// The least height along `direction` above `origin`, within `reach` of the line through
/// `origin` and below `top`, at which the body's material comes back after air (see the
/// module). `slack` is the gap a sample must clear: the rays start `10 slack` (at least
/// `1e-4`) behind each point and gaps closer than `2 slack` (or twice the body's
/// coincidence, or `1e-5`) are one. `None` where no sample re-enters.
///
/// # Errors
///
/// Refused for an origin or direction not finite, a direction of no length, a `reach` or
/// `top` not above zero, or a `slack` negative or not finite; the ray's and the
/// classification's errors; Exhausted or Cancelled.
#[expect(clippy::too_many_arguments, reason = "the column and the run's budget")]
pub fn material_reentry(
    body: &Brep,
    origin: Point3,
    direction: Vec3,
    reach: Length,
    top: Length,
    slack: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rise>, BodyqError> {
    finite_point(origin)?;
    let n = unit3(direction)?;
    let reach = positive(reach)?;
    let top = positive(top)?;
    let slack = finite(slack.mm())?;
    if slack < 0.0 {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let col = Column::new(origin, n, reach);
    let probe = (10.0 * slack).max(1e-4);
    let sep = (2.0 * slack).max(2.0 * coincidence(body, None)).max(1e-5);
    let mut samples = vec![origin];
    for ring in [0.25, 0.5, 0.75, 0.95] {
        for k in 0..16 {
            samples.push(col.at(k, 16, reach * ring));
        }
    }
    let mut least: Option<f64> = None;
    for p in samples {
        stop.check()?;
        let start = p - n * probe;
        let hits = pick(body, start, n, EntityKind::Face, Length::ZERO, budget, stop)?;
        let mut zs = vec![0.0];
        zs.extend(
            hits.iter()
                .map(|h| h.depth - probe)
                .filter(|&z| z > 0.0 && z < top),
        );
        zs.push(top);
        zs.sort_by(f64::total_cmp);
        let mut kept: Vec<f64> = Vec::with_capacity(zs.len());
        for z in zs {
            if kept.last().is_none_or(|&last| z - last > sep) {
                kept.push(z);
            }
        }
        let mut saw_air = false;
        for w in kept.windows(2) {
            let [za, zb] = *w else { continue };
            if zb - za <= sep {
                continue;
            }
            let PointClass::In(region) =
                classify_point(body, p + n * (0.5 * (za + zb)), budget, stop)?
            else {
                continue;
            };
            if !body.region(region).is_some_and(scx_brep::Region::is_solid) {
                saw_air = true;
            } else if saw_air {
                least = Some(least.map_or(za, |m| m.min(za)));
                break;
            }
        }
    }
    Ok(least.map(Rise::sampled))
}

/// `-1` where the face's front is the material (its natural normal points in), else `+1`.
fn outward_sign(f: Face<'_>) -> Result<f64, BodyqError> {
    let front = f.shell(FaceSide::Front).region().is_solid();
    if front == f.shell(FaceSide::Back).region().is_solid() {
        return Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide {
            face: f.id(),
        }));
    }
    Ok(if front { -1.0 } else { 1.0 })
}

fn bounded(b: &Extent2d) -> bool {
    let (lo, hi) = (b.min(), b.max());
    [lo.x, lo.y, hi.x, hi.y].iter().all(|c| c.is_finite()) && lo.x < hi.x && lo.y < hi.y
}

/// The column: its foot, unit axis, a frame across the axis, and its radius.
struct Column {
    foot: Point3,
    n: Vec3,
    x: Vec3,
    y: Vec3,
    r: f64,
    /// The radius squared, with the pin's `1e-6` to spare.
    r_sq: f64,
}

impl Column {
    fn new(foot: Point3, n: Vec3, r: f64) -> Self {
        let x = any_perp(n);
        Self {
            foot,
            n,
            x,
            y: n.cross(x),
            r,
            r_sq: r * r * (1.0 + 1e-6),
        }
    }

    /// The point at angle `k / of` of a turn and distance `rad` from the foot across the axis.
    fn at(&self, k: u32, of: u32, rad: f64) -> Point3 {
        self.at_angle(core::f64::consts::TAU * f64::from(k) / f64::from(of), rad)
    }

    fn at_angle(&self, ang: f64, rad: f64) -> Point3 {
        let (sa, ca) = sin_cos(ang);
        self.foot + (self.x * ca + self.y * sa) * rad
    }
}

/// A unit vector across `v` (unit), from the axis `v` is least along.
fn any_perp(v: Vec3) -> Vec3 {
    let (ax, ay, az) = (v.x.abs(), v.y.abs(), v.z.abs());
    let other = if ax <= ay && ax <= az {
        Vec3::new(1.0, 0.0, 0.0)
    } else if ay <= az {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    v.cross(other)
        .normalized()
        .map_or(Vec3::new(1.0, 0.0, 0.0), scx_num::math::UnitVec3::as_vec)
}

/// A surface point read against the column.
struct Read {
    q: Point3,
    qu: Vec3,
    qv: Vec3,
    /// The height along the axis.
    h: f64,
    /// The squared distance from the axis.
    d_sq: f64,
    /// The outward normal's component along the axis (`0` where there is no normal).
    sn: f64,
}

/// The best point found so far.
#[derive(Default)]
struct Best {
    h: f64,
    uv: Option<Point2>,
    q: Option<Point3>,
}

/// The sampled search of one face.
struct Search<'a> {
    body: &'a Brep,
    face: Face<'a>,
    col: &'a Column,
    sign: f64,
    uv_box: Extent2d,
    jets: SurfaceJets<'a, 1>,
    best: Best,
}

impl Search<'_> {
    fn clamp(&self, uv: Point2) -> Point2 {
        let (lo, hi) = (self.uv_box.min(), self.uv_box.max());
        Point2::new(uv.x.max(lo.x).min(hi.x), uv.y.max(lo.y).min(hi.y))
    }

    fn read(&mut self, uv: Point2) -> Option<Read> {
        let j = self.jets.jet(uv, ABOVE);
        let (q, qu, qv) = (j.point(), j.get(1, 0)?, j.get(0, 1)?);
        if !(q.is_finite() && qu.is_finite() && qv.is_finite()) {
            return None;
        }
        let q = Point3::new(q.x, q.y, q.z);
        let c = self.col;
        let dq = q - c.foot;
        let h = dq.dot(c.n);
        let d_sq = (dq.dot(dq) - h * h).max(0.0);
        let sn = (qu.cross(qv) * self.sign)
            .normalized()
            .map_or(0.0, |s| s.as_vec().dot(c.n));
        Some(Read {
            q,
            qu,
            qv,
            h,
            d_sq,
            sn,
        })
    }

    /// Reads `uv`, keeps it where it is in the column, faces along the axis and stands
    /// highest; its `sn`, or `None` where the surface cannot be read there.
    fn consider(&mut self, uv: Point2) -> Option<f64> {
        let r = self.read(uv)?;
        if r.d_sq <= self.col.r_sq && r.sn >= FRONT && r.h > self.best.h {
            self.best = Best {
                h: r.h,
                uv: Some(uv),
                q: Some(r.q),
            };
        }
        Some(r.sn)
    }

    fn run(&mut self, settle: f64, budget: &mut Budget, stop: &Stop) -> Result<f64, BodyqError> {
        let id = self.face.id();
        budget.charge(1)?;
        let start = self
            .face
            .surface()
            .invert(self.col.foot, None, Some(&self.uv_box), budget, stop)
            .map_err(|e| BodyqError::of_surface(e, id))?
            .into_foot()
            .at;
        let start = self.clamp(start);
        self.newton(start, budget, stop)?;
        self.grid();
        self.refine();
        self.rim(budget, stop)?;
        if let Some(patches) = self.face.surface().bezier_patches() {
            self.subdivide(&patches, settle, budget, stop)?;
        }
        self.trimmed(start, budget, stop)
    }

    /// Step 1: Newton feet toward the polar targets.
    fn newton(
        &mut self,
        start: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BodyqError> {
        let r = self.col.r;
        for ring in [0.25, 0.5, 0.75, 1.0] {
            for k in 0..24 {
                stop.check()?;
                budget.charge(1)?;
                let target = self.col.at(k, 24, r * ring) - self.col.foot;
                self.foot_toward(start, target);
            }
        }
        Ok(())
    }

    /// Five Newton steps from `start` toward the surface point over `target` (across the
    /// axis from the foot), every step's point considered; the last uv's height, or `None`
    /// where it is off the column or faces against the axis.
    fn foot_toward(&mut self, start: Point2, target: Vec3) -> Option<f64> {
        let (c_x, c_y, n, r) = (self.col.x, self.col.y, self.col.n, self.col.r);
        let mut uv = start;
        for _ in 0..5 {
            let Some(s) = self.read(uv) else { break };
            self.consider(uv);
            let err = target - ((s.q - self.col.foot) - n * s.h);
            if err.length() <= 1e-6 * r {
                break;
            }
            let au = s.qu - n * s.qu.dot(n);
            let av = s.qv - n * s.qv.dot(n);
            let (j00, j01, j10, j11) = (au.dot(c_x), av.dot(c_x), au.dot(c_y), av.dot(c_y));
            let det = j00 * j11 - j01 * j10;
            if det.abs() <= 1e-12 * au.length() * av.length() {
                break;
            }
            let (ex, ey) = (err.dot(c_x), err.dot(c_y));
            uv = self.clamp(Point2::new(
                uv.x + (j11 * ex - j01 * ey) / det,
                uv.y + (-j10 * ex + j00 * ey) / det,
            ));
        }
        let s = self.read(uv)?;
        self.consider(uv);
        (s.d_sq <= self.col.r_sq && s.sn >= FRONT).then_some(s.h)
    }

    /// Step 3b (not the pin's): a best on the rim, refined by golden section over the
    /// rim's angle, a Newton foot at each. The pin's eight-neighbour refinement stalls
    /// where the rim cuts the uv steps aslant (a cylinder's wall across its axis read
    /// 1.7e-3 low); the rim's best is a one-angle maximum, which the search finds.
    fn rim(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), BodyqError> {
        let (Some(uv), Some(q)) = (self.best.uv, self.best.q) else {
            return Ok(());
        };
        let c = self.col;
        let d = q - c.foot;
        let (dx, dy) = (d.dot(c.x), d.dot(c.y));
        if dx * dx + dy * dy < 0.81 * c.r * c.r {
            return Ok(());
        }
        let ang = atan2(dy, dx);
        let (col_x, col_y, r) = (c.x, c.y, c.r);
        let step = core::f64::consts::TAU / 24.0;
        golden_max(ang - step, ang + step, 30, |a| {
            stop.check()?;
            budget.charge(1)?;
            let (sa, ca) = sin_cos(a);
            Ok(self
                .foot_toward(uv, (col_x * ca + col_y * sa) * r)
                .unwrap_or(f64::NEG_INFINITY))
        })?;
        Ok(())
    }

    /// Step 2: the 9 x 9 grid.
    fn grid(&mut self) {
        let (lo, hi) = (self.uv_box.min(), self.uv_box.max());
        for iu in 0..=8 {
            let u = lo.x + (hi.x - lo.x) * f64::from(iu) / 8.0;
            for iv in 0..=8 {
                let v = lo.y + (hi.y - lo.y) * f64::from(iv) / 8.0;
                self.consider(Point2::new(u, v));
            }
        }
    }

    /// Step 3: the local refinement round the best uv.
    fn refine(&mut self) {
        let (lo, hi) = (self.uv_box.min(), self.uv_box.max());
        let (mut du, mut dv) = ((hi.x - lo.x) * 0.05, (hi.y - lo.y) * 0.05);
        for _ in 0..16 {
            let Some(c) = self.best.uv else { return };
            for (ou, ov) in [
                (du, 0.0),
                (-du, 0.0),
                (0.0, dv),
                (0.0, -dv),
                (du, dv),
                (-du, -dv),
                (du, -dv),
                (-du, dv),
            ] {
                let uv = self.clamp(Point2::new(c.x + ou, c.y + ov));
                self.consider(uv);
            }
            du *= 0.5;
            dv *= 0.5;
        }
    }

    /// Step 4: the Bézier subdivision.
    fn subdivide(
        &mut self,
        patches: &[scx_surface::BezierPatch],
        settle: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BodyqError> {
        let c = self.col;
        let (fx, fy, fh) = (
            c.foot.to_vec().dot(c.x),
            c.foot.to_vec().dot(c.y),
            c.foot.to_vec().dot(c.n),
        );
        let mut stack: Vec<(scx_surface::BezierPatch, usize)> = patches
            .iter()
            .filter_map(|p| p.clipped(&self.uv_box))
            .map(|p| (p, 0))
            .collect();
        let mut visited = 0_usize;
        while let Some((patch, depth)) = stack.pop() {
            visited += 1;
            if visited > MAX_PATCHES {
                break;
            }
            stop.check()?;
            budget.charge(1)?;
            let (Some(hull), Some(uv)) = (patch.hull(), patch.uv()) else {
                continue;
            };
            let (rx, ry, rh) = (
                hull.range_along(c.x),
                hull.range_along(c.y),
                hull.range_along(c.n),
            );
            let (min_x, max_x) = (rx.lo - fx, rx.hi - fx);
            let (min_y, max_y) = (ry.lo - fy, ry.hi - fy);
            let max_h = rh.hi - fh;
            if max_h <= self.best.h + 1e-9 {
                continue;
            }
            let near = |lo: f64, hi: f64| {
                if lo > 0.0 {
                    lo
                } else if hi < 0.0 {
                    hi
                } else {
                    0.0
                }
            };
            let (cx, cy) = (near(min_x, max_x), near(min_y, max_y));
            if cx * cx + cy * cy > c.r_sq {
                continue;
            }
            let (lo, hi) = (uv.min(), uv.max());
            let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
            let mut any_front = false;
            for at in [
                mid,
                lo,
                Point2::new(hi.x, lo.y),
                Point2::new(lo.x, hi.y),
                hi,
            ] {
                if self.consider(at).is_some_and(|sn| sn >= FRONT) {
                    any_front = true;
                }
            }
            let far_x = min_x.abs().max(max_x.abs());
            let far_y = min_y.abs().max(max_y.abs());
            let all_inside = far_x * far_x + far_y * far_y <= c.r_sq;
            if depth < MAX_DEPTH
                && max_h > self.best.h + settle
                && (any_front || !all_inside || depth < 4)
            {
                let along_u = (depth % 2 == 0 && hi.x > lo.x) || hi.y <= lo.y;
                let (a, b) = patch.halves(along_u);
                stack.push((a, depth + 1));
                stack.push((b, depth + 1));
            } else if all_inside && any_front && max_h > self.best.h {
                self.best.h = max_h;
            }
        }
        Ok(())
    }

    /// Step 5: where the best point is off the trim, the rays and a bisection toward it.
    fn trimmed(
        &mut self,
        start: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, BodyqError> {
        let (Some(uv), Some(q)) = (self.best.uv, self.best.q) else {
            return Ok(self.best.h);
        };
        if self.best.h <= 0.0 || self.on_face(uv, q, budget, stop)? {
            return Ok(self.best.h);
        }
        let mut best = ray_rise(self.body, self.face, self.col, self.sign, budget, stop)?;
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for _ in 0..8 {
            let mid = 0.5 * (lo + hi);
            let at = Point2::new(
                start.x + (uv.x - start.x) * mid,
                start.y + (uv.y - start.y) * mid,
            );
            let keep = match self.read(at) {
                Some(s) if s.d_sq <= self.col.r_sq && s.sn >= FRONT => {
                    self.on_face(at, s.q, budget, stop)?.then_some(s.h)
                }
                _ => None,
            };
            if let Some(h) = keep {
                lo = mid;
                best = best.max(h);
            } else {
                hi = mid;
            }
        }
        Ok(best)
    }

    /// Whether the surface point `q` at `uv` is on the face: by the trim where it can tell,
    /// else by the edges ([`face_contains`]).
    fn on_face(
        &self,
        uv: Point2,
        q: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BodyqError> {
        match self.face.contains_uv(uv) {
            Some(side) => Ok(side != UvSide::Outside),
            None => face_contains(self.body, self.face.id(), q, budget, stop),
        }
    }
}

/// The rise read by rays along the axis: from the foot and from 16 points on each of two
/// rings (half the radius and the rim), the farthest crossing of the face whose outward
/// normal faces along the axis (or has none); a best on the rim refined by golden section
/// over the sixteenth of a turn either side.
fn ray_rise(
    body: &Brep,
    f: Face<'_>,
    col: &Column,
    sign: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BodyqError> {
    let Some(bx) = body.bounding_box() else {
        return Ok(0.0);
    };
    let uv_box = f
        .uv_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: f.id() }))?;
    let zone = body.resolution().zone().mm();
    let turns = Turns::of(f.surface(), &uv_box).map_err(|e| BodyqError::of_surface(e, f.id()))?;
    let uv_box = *turns.window();
    let (target, _) = read_as(f.surface(), &uv_box, zone, Proofs::Prove, budget, stop)
        .map_err(|e| BodyqError::of_surface(e, f.id()))?;
    let ray_err = BodyqError::Defect(BodyqDefect::Ray);
    let fire = |origin: Point3, budget: &mut Budget| -> Result<f64, BodyqError> {
        stop.check()?;
        let len = bx.max_distance_to_point(origin) * 1.0625 + 1.0;
        let curve = Curve::Line(Line::new(origin, col.n).map_err(|_| ray_err)?);
        let ce = Extent1d::new(0.0, len).ok_or(ray_err)?;
        let found = intersect_curve(
            &curve,
            &ce,
            &target,
            &uv_box,
            body.resolution(),
            budget,
            stop,
        )
        .map_err(|e| BodyqError::of_surface(e, f.id()))?;
        let mut h = 0.0_f64;
        let found = turns
            .hits(found, body.resolution(), |uv| uv_rank(f, uv))
            .map_err(|e| BodyqError::of_surface(e, f.id()))?;
        for hit in found {
            if let TurnedHit::Point { t, uv, home, .. } = hit
                && t > 0.0
                && t.is_finite()
                && f.contains_uv(uv) != Some(UvSide::Outside)
                && f.surface()
                    .normal(home, ABOVE)
                    .is_none_or(|s| s.as_vec().dot(col.n) * sign >= FRONT)
            {
                h = h.max(t);
            }
        }
        Ok(h)
    };
    let mut best = fire(col.foot, budget)?;
    let (mut best_ang, mut on_rim) = (0.0, false);
    for ring in [0.5, 1.0] {
        for k in 0..16 {
            let ang = core::f64::consts::TAU * f64::from(k) / 16.0;
            let h = fire(col.at_angle(ang, col.r * ring), budget)?;
            if h > best {
                best = h;
                best_ang = ang;
                on_rim = ring == 1.0;
            }
        }
    }
    if on_rim && best > 0.0 {
        let step = core::f64::consts::TAU / 16.0;
        let refined = golden_max(best_ang - step, best_ang + step, 10, |ang| {
            fire(col.at_angle(ang, col.r), budget)
        })?;
        best = best.max(refined);
    }
    Ok(best)
}

/// The value of `f` at the end of a golden-section search for its greatest over `[a, b]`
/// in `iters` steps (the pin's, so the same places are read).
fn golden_max(
    mut a: f64,
    mut b: f64,
    iters: usize,
    mut f: impl FnMut(f64) -> Result<f64, BodyqError>,
) -> Result<f64, BodyqError> {
    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    if a > b {
        core::mem::swap(&mut a, &mut b);
    }
    if (b - a).abs() <= 1e-14 {
        return f(0.5 * (a + b));
    }
    let mut c = b - INV_PHI * (b - a);
    let mut d = a + INV_PHI * (b - a);
    let (mut fc, mut fd) = (f(c)?, f(d)?);
    for _ in 0..iters {
        if fc < fd {
            a = c;
            c = d;
            fc = fd;
            d = a + INV_PHI * (b - a);
            fd = f(d)?;
        } else {
            b = d;
            d = c;
            fd = fc;
            c = b - INV_PHI * (b - a);
            fc = f(c)?;
        }
    }
    f(0.5 * (a + b))
}
