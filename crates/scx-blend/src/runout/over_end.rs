// Written for solidcorex. Apache-2.0.
//! The pin's End refused where its rail passes over the end face it ends on
//! (`end.rs`'s `largest_ball_ending_on_end_face`, SolidCraft #19454).
//!
//! A run-out rail `k` on support `F` ends where it crosses the end face `E`'s surface. The
//! ball touching `F` there touches it on the curve `C` in which `E`'s surface crosses `F`'s,
//! which leaves the vertex along the blended edge's side. So the rail of a round of radius
//! `r` ends on `E` only where a ball touching `F` on `C`, and the other support `G`, has
//! radius `r`. Where `E` falls away under the round (a ridge between `G` and `E`, `E` the
//! shallower) those balls stay small: the largest of them over `C`, as far as `C` lies on
//! the face `F`, is the largest round whose rail still ends on `E`, and the End is refused
//! naming it less the fit margin.
//!
//! `C` is walked from the vertex in steps of a forty-eighth of the blended edge's length, at
//! most [`WALK_STEPS`], each point solved on both surfaces. The rail is judged only where
//! the walk comes to `C`'s end on `F`: `C` leaves `F` across its rim (the last point on `F`
//! found by bisection) or comes back onto `G`. Where that last point lies within the zone of
//! one of `F`'s edges, `C`'s end is the point where that edge's curve meets `E`'s surface,
//! the certified crossing nearest it (PF1210; the pin keeps the bisected point, up to the
//! zone off the rim, which names a fit up to a third of the zone large). Where the ball at a point is the
//! round's (its rail does end on `E`), the steps run out, or a solve fails inside `F`, the
//! walk has not seen all of `C` and nothing is judged. The largest ball walked is refined by
//! golden section over the two steps about it. Between the points walked the ball is not
//! enclosed: a larger one between them is not seen, which can only name a smaller size than
//! the largest that ends on `E`.
//!
//! **A `C` that closes on itself** (row PF9007): the small round a wider blend ends at, whose
//! whole circle lies on `F` and touches `G` at the vertex. It is known by the curve itself, the
//! closed form of the two surfaces' crossing over its whole period ([`Walk::closed`]), and walked
//! one period. `E` then stands round the space over `F` that the blend is in, so a rail that
//! misses it runs on to the face beyond and ends there: nothing is judged. Before, the walk went
//! round it again and again, and whether a step happened to land on `G` decided. A crossing with
//! no closed form (a net) is walked as before.
//!
//! A step that comes onto a plane `G` short of the period has come round only where the rest of the
//! conic, from there on to the vertex, stays on `G` ([`Walk::comes_back`], in closed form): `C`
//! touches a `G` its round rolls onto, so it lies on `G` within tolerance for a while before the
//! vertex. `G` is read untrimmed, and a circle that crosses it meets it again at another vertex, the
//! rest of the circle off it between the two: `C` ends there as at any other point of `G`. On a `G`
//! that is no plane nothing bounds the rest, so a step onto it short of the period ends `C` always.

use core::f64::consts::{PI, TAU};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UvSide, VertexId};
use scx_curve::{Curve, CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO;
use scx_num::trig::Trig;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection};
use scx_surface::blend::Section;
use scx_surface::{Closed, Plane, Surface};

use super::Missed;
use super::past_side::{HeldPair, Pair, fit_margin, foot_on};
use crate::Run;

/// The most steps of the walk along `C`, each a forty-eighth of the blended edge's length,
/// so twice that length (the pin's `END_FACE_WALK_STEPS`).
const WALK_STEPS: usize = 96;

/// The steps of the blended edge's length (the pin's polygon of sixteen chords) and of
/// its walk (the pin's forty-eighth).
const LENGTH_CHORDS: u32 = 16;
const WALK_PARTS: f64 = 48.0;

/// The most steps of each solve: a point on both surfaces, the bisection to `F`'s rim and
/// the golden section about the largest ball (the pin's `END_FACE_SOLVE_STEPS`).
const SOLVE_STEPS: usize = 60;

/// The ball at a point of `C` (the pin's `CrossingBall`).
enum AtC {
    /// Its radius, below the round's and the margin.
    Radius(f64),
    /// As large as the round and the margin, or larger: the round's rail reaches `C`.
    Reaches,
    /// The point lies on `G`: `C` is back on the blended edge.
    OnOtherFace,
    /// Not solved.
    Unknown,
}

/// Where a point of `F`'s surface lies against the face `F`, short of off it.
#[derive(Clone, Copy)]
enum OnF {
    /// Inside it.
    Inside,
    /// On its rim, within the zone of one of its edges.
    NearEdge,
    /// On its rim where its region cannot tell, no edge within the zone.
    Near,
}

/// A `C` that closes on itself, and the walk's place on it.
struct Lap {
    curve: Curve,
    /// The parameter the walk stands at.
    at: f64,
    /// How far round the walk has come, its sign the way it goes.
    round: f64,
}

/// The walk's surfaces, faces and tolerances.
struct Walk<'a> {
    body: &'a Brep,
    f: &'a Surface,
    e: &'a Surface,
    face: FaceId,
    /// The end face `E`.
    end: FaceId,
    pair: Pair<'a>,
    tol: f64,
    zone: f64,
}

impl Walk<'_> {
    /// The point of `C` nearest `guess` and `C`'s direction there: a Newton step onto both
    /// tangent planes each time (the pin's `on_both`).
    fn on_both(
        &self,
        guess: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point3, Vec3)>, Missed> {
        let mut p = guess;
        for _ in 0..SOLVE_STEPS {
            let (uf, a) = foot_on(self.f, p, budget, stop)?;
            let (ue, b) = foot_on(self.e, p, budget, stop)?;
            let (Some(nf), Some(ne)) = (
                self.f.normal(uf, [Approach::Above; 2]),
                self.e.normal(ue, [Approach::Above; 2]),
            ) else {
                return Ok(None);
            };
            let (nf, ne) = (Vec3::from(nf), Vec3::from(ne));
            if (a - p).length() <= self.tol && (b - p).length() <= self.tol {
                return Ok(Some((a, nf.cross(ne))));
            }
            let c = nf.dot(ne);
            let det = 1.0 - c * c;
            if det <= EFF_ZERO {
                return Ok(None);
            }
            let (to_f, to_e) = ((a - p).dot(nf), (b - p).dot(ne));
            p = p + nf * ((to_f - c * to_e) / det) + ne * ((to_e - c * to_f) / det);
        }
        Ok(None)
    }

    /// `C` through `start` where the closed form of `E`'s and `F`'s crossing is a whole circle or
    /// ellipse, with its parameter at `start`; `None` where it is another curve, has no closed
    /// form, or is cut by the surfaces' extents: `F`'s own box, and on `E` a whole period and the
    /// feet of that box's corners.
    fn closed(
        &self,
        start: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Curve, f64)>, Missed> {
        let Some(on_f) = self.body.face(self.face).and_then(scx_brep::Face::uv_box) else {
            return Ok(None);
        };
        let (x, y) = (on_f.x_interval(), on_f.y_interval());
        let mut feet = vec![foot_on(self.e, start, budget, stop)?.0];
        for u in [x.min(), x.max()] {
            for v in [y.min(), y.max()] {
                let corner = self.f.point(Point2::new(u, v));
                feet.push(foot_on(self.e, corner, budget, stop)?.0);
            }
        }
        let Some(on_e) = Extent2d::hull(feet) else {
            return Ok(None);
        };
        let whole = |period: Option<f64>, over: Extent1d| match period {
            Some(p) => Extent1d::new(over.mid() - 0.5 * p, over.mid() + 0.5 * p),
            None => Some(over),
        };
        let domain = self.e.domain();
        let (Some(u), Some(v)) = (
            whole(domain.u.period(), on_e.x_interval()),
            whole(domain.v.period(), on_e.y_interval()),
        ) else {
            return Ok(None);
        };
        let (Some(on_e), Some(on_f)) = (
            Extent2d::from_bounds(u.min(), v.min() - 1.0, u.max(), v.max() + 1.0),
            crate::geom::padded(&on_f),
        ) else {
            return Ok(None);
        };
        let res = self.body.resolution();
        let met = analytic::intersect(self.e, &on_e, self.f, &on_f, [Accuracy::ZERO; 2], res);
        let Closed::Solved(Intersection::Pieces { curves, .. }) = met else {
            return Ok(None);
        };
        for c in curves {
            // the stored span of a whole conic is its period, to the rounding of the ends
            if matches!(c.curve, Curve::Circle(_) | Curve::Ellipse(_))
                && c.span.length() >= TAU - 4.0 * TAU * f64::EPSILON
                && let Some(at) = self.along(&c.curve, start, budget, stop)?
            {
                return Ok(Some((c.curve, at)));
            }
        }
        Ok(None)
    }

    /// The parameter of `q` on the closed curve `c`, `None` where it is off it by more than the
    /// zone.
    fn along(
        &self,
        c: &Curve,
        q: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Missed> {
        match c.invert_within(q, None, budget, stop) {
            Ok(Inversion::Inside(foot)) => Ok((foot.distance <= self.zone).then_some(foot.at)),
            Err(CurveError::Exhausted(x)) => Err(Missed::Exhausted(x)),
            Err(CurveError::Stopped) => Err(Missed::Stopped),
            Ok(_) | Err(_) => Ok(None),
        }
    }

    /// Whether `p` lies within the zone of an edge of shape `shape`, its foot over the edge's
    /// own span only (an arc's circle runs on past it).
    fn near_edge(
        &self,
        shape: &EdgeShape,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Missed> {
        let EdgeShape::Curve { curve, interval } = shape else {
            return Ok(false);
        };
        match curve.invert_within(p, Some(interval), budget, stop) {
            Ok(Inversion::Inside(foot)) => {
                Ok(foot.distance <= self.zone && interval.contains_value(foot.at, 0.0))
            }
            Ok(_) => Ok(false),
            Err(CurveError::Exhausted(x)) => Err(Missed::Exhausted(x)),
            Err(CurveError::Stopped) => Err(Missed::Stopped),
            Err(_) => Err(Missed::Unread),
        }
    }

    /// Where a point of `F`'s surface lies against the face `F`: `None` off it.
    fn on_face(&self, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<Option<OnF>, Missed> {
        let Some(face) = self.body.face(self.face) else {
            return Ok(None);
        };
        for u in face.uses() {
            if self.near_edge(u.edge().shape(), p, budget, stop)? {
                return Ok(Some(OnF::NearEdge));
            }
        }
        let (uv, _) = foot_on(self.f, p, budget, stop)?;
        Ok(match crate::trace::side_on(face, uv, None) {
            Ok(UvSide::Inside) => Some(OnF::Inside),
            Ok(UvSide::Near) => Some(OnF::Near),
            Ok(UvSide::Outside) => None,
            Err(_) => return Err(Missed::Unread),
        })
    }

    /// `C`'s end on `F`'s rim from `q`, the last point of `C` on `F` found by bisection,
    /// within the zone of one of `F`'s edges (PF1210): the certified crossing of `E`'s surface
    /// with the curves of the edges of `F` within the zone of `q` (more than one at a
    /// vertex), nearest `q`. Such a crossing lies on `F`, which the edge bounds, and on `E`,
    /// so on `C`; it lies within the walk's step `step` of `q`, as `C` crosses the rim within
    /// the step that left `F`. A crossing not certified, or none there, is
    /// [`Missed::Unread`]: never `q` itself.
    fn on_rim(
        &self,
        q: Point3,
        step: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point3, Missed> {
        let (Some(face), Some(end)) = (self.body.face(self.face), self.body.face(self.end)) else {
            return Err(Missed::Unread);
        };
        let res = self.body.resolution();
        let mut nearest: Option<(f64, Point3)> = None;
        for u in face.uses() {
            let edge = u.edge();
            if !self.near_edge(edge.shape(), q, budget, stop)? {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            // `E`'s uv over the edge and `q`, as geom's `meets` lays it: a NURBS surface's
            // domain, else the face's box with the feet of the edge's ends, middle and `q`,
            // padded
            let on = if let Surface::Nurbs(n) = self.e {
                n.domain()
            } else {
                let mut feet = Vec::with_capacity(4);
                for p in [
                    curve.point(interval.min()),
                    curve.point(interval.mid()),
                    curve.point(interval.max()),
                    q,
                ] {
                    feet.push(foot_on(self.e, p, budget, stop)?.0);
                }
                Extent2d::hull(feet)
                    .map(|b| end.uv_box().map_or(b, |a| a.union(b)))
                    .and_then(|b| crate::geom::padded(&b))
                    .ok_or(Missed::Unread)?
            };
            let hits =
                match scx_surface::intersect_curve(curve, interval, self.e, &on, res, budget, stop)
                {
                    Ok(hits) => hits,
                    Err(scx_surface::SurfaceError::Exhausted(x)) => {
                        return Err(Missed::Exhausted(x));
                    }
                    Err(scx_surface::SurfaceError::Stopped) => return Err(Missed::Stopped),
                    Err(_) => return Err(Missed::Unread),
                };
            for h in hits {
                // an edge on `E` over a stretch (`Overlap`) is `C` along the rim: no one end
                if let scx_surface::CurveSurfaceHit::Point { point, .. } = h {
                    let d = (point - q).length();
                    if d <= step && nearest.is_none_or(|(n, _)| d < n) {
                        nearest = Some((d, point));
                    }
                }
            }
        }
        nearest.map(|(_, p)| p).ok_or(Missed::Unread)
    }

    /// The ball touching `F` at `p` and `G`, judged up to the round's and the margin.
    fn ball(&self, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<AtC, Missed> {
        Ok(match self.pair.ball(p, budget, stop)? {
            Some(b) if b.on_g => AtC::OnOtherFace,
            Some(b) if !b.within => AtC::Reaches,
            Some(b) => AtC::Radius(b.rho),
            None => AtC::Unknown,
        })
    }

    /// Moves `lap` on to `q`, the walk's next point: `false` where `q` is off the conic.
    fn go_on(
        &self,
        lap: &mut Lap,
        q: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Missed> {
        let Some(to) = self.along(&lap.curve, q, budget, stop)? else {
            return Ok(false);
        };
        let turn = to - lap.at;
        lap.round += turn - TAU * (turn / TAU).round();
        lap.at = to;
        Ok(true)
    }

    /// Whether the walk, on `G` where `lap` stands, is back at the vertex it left: the rest of the
    /// conic, on to the vertex, lies on `G` too. Asked of a plane `G` only, `false` for any other,
    /// as nothing bounds the rest there. How near the vertex that is hangs on how `C` meets `G`, so
    /// no distance is asked for: a circle that touches `G` is within a tolerance `tol` of it for
    /// `sqrt(2 r tol)` before the vertex. Another vertex on `G` has the rest of the conic off `G`
    /// somewhere between, which no fixed readings are sure to see (`q` is only within tolerance of
    /// `G`, so the farthest point is not half way).
    ///
    /// Decided by [`rest_on`], which says so only where it is sure.
    fn comes_back(&self, lap: &Lap) -> bool {
        matches!(self.pair.g, Surface::Plane(g)
            if rest_on(&lap.curve, lap.at, lap.round, g, self.pair.on_g_tol))
    }

    /// The points of `C` from `start`, the vertex, to its end on `F`, each with its ball's radius,
    /// `inward` the blended edge's way there: `None` where nothing is judged (module docs).
    fn to_end(
        &self,
        start: Point3,
        inward: Vec3,
        step: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<(Point3, f64)>>, Missed> {
        let Some((mut p, along)) = self.on_both(start, budget, stop)? else {
            return Ok(None);
        };
        let Some(mut d) = along.normalized().map(|u| *u) else {
            return Ok(None);
        };
        if d.dot(inward) < 0.0 {
            d = -d;
        }
        let mut walked = vec![(p, 0.0_f64)];
        let mut ended = false;
        let mut lap = self.closed(start, budget, stop)?.map(|(curve, at)| Lap {
            curve,
            at,
            round: 0.0,
        });
        // the step that left F, or that no point of C was solved at
        let mut left: Option<Point3> = None;
        for _ in 0..WALK_STEPS {
            let ahead = p + d * step;
            let Some((q, along)) = self.on_both(ahead, budget, stop)? else {
                left = Some(ahead);
                break;
            };
            if self.on_face(q, budget, stop)?.is_none() {
                left = Some(q);
                break;
            }
            if let Some(lap) = lap.as_mut()
                && (!self.go_on(lap, q, budget, stop)? || lap.round.abs() >= TAU)
            {
                return Ok(None);
            }
            match self.ball(q, budget, stop)? {
                AtC::Reaches | AtC::Unknown => return Ok(None),
                AtC::OnOtherFace => {
                    if let Some(lap) = &lap
                        && self.comes_back(lap)
                    {
                        return Ok(None);
                    }
                    ended = true;
                    break;
                }
                AtC::Radius(rho) => walked.push((q, rho)),
            }
            let Some(mut u) = along.normalized().map(|u| *u) else {
                return Ok(None);
            };
            if u.dot(d) < 0.0 {
                u = -u;
            }
            p = q;
            d = u;
        }
        // the last point of C on F before the step past it: C ends there only on F's rim
        if let Some(off) = left {
            let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
            let mut last = None;
            for _ in 0..SOLVE_STEPS {
                let mid = 0.5 * (lo + hi);
                let on = match self.on_both(p + (off - p) * mid, budget, stop)? {
                    Some((q, _)) => self.on_face(q, budget, stop)?.map(|on| (q, on)),
                    None => None,
                };
                if on.is_some() {
                    lo = mid;
                    last = on;
                } else {
                    hi = mid;
                }
            }
            // C's end within the zone of a rim edge: the edge's exact crossing with E (PF1210)
            let last = match last {
                Some((q, OnF::NearEdge)) => Some((
                    self.on_rim(q, (off - p).length(), budget, stop)?,
                    OnF::NearEdge,
                )),
                other => other,
            };
            match last {
                Some((q, on)) => match self.ball(q, budget, stop)? {
                    AtC::Reaches => return Ok(None),
                    AtC::Radius(rho) => {
                        walked.push((q, rho));
                        ended = !matches!(on, OnF::Inside);
                    }
                    AtC::OnOtherFace => {
                        if let Some(lap) = lap.as_mut()
                            && (!self.go_on(lap, q, budget, stop)? || self.comes_back(lap))
                        {
                            return Ok(None);
                        }
                        ended = true;
                    }
                    AtC::Unknown => {}
                },
                None => {
                    ended = matches!(
                        self.on_face(p, budget, stop)?,
                        Some(OnF::NearEdge | OnF::Near)
                    );
                }
            }
        }
        // a walk that ran out of steps, or stopped inside F, has not seen all of C
        Ok((ended && walked.len() >= 2).then_some(walked))
    }
}

/// Whether the rest of the conic `c`, from the parameter `at`, `round` of its period walked, on the
/// same way to where it began, stays within `tol` of the plane `g`. `false` for another curve, and
/// wherever rounding leaves it open.
///
/// About the rest's middle `m`, `s` from it, the conic's signed distance to the plane is
/// `D + A cos s + B sin s` over `[-h, h]`: farthest at its two ends, or at `D + |(A, B)|` and
/// `D - |(A, B)|` where the angle of `(A, B)`, or of `(-A, -B)`, falls in it. All of it is in
/// outward intervals from the stored radii, axes and origins, as the products in `A` and `B` can
/// cancel to far less than their own rounding. An extreme counts unless its angle surely lies
/// outside. (Angles from the middle, as an interval's angle is lost where it meets the cut at a
/// half turn, which the conic's own zero may put at the vertex.)
fn rest_on(c: &Curve, at: f64, round: f64, g: &Plane, tol: f64) -> bool {
    let (frame, rx, ry) = match c {
        Curve::Circle(c) => {
            let r = c.radius().mm();
            (c.frame(), r, r * c.sense().sign())
        }
        Curve::Ellipse(c) => (
            c.frame(),
            c.semi_x().mm(),
            c.semi_y().mm() * c.sense().sign(),
        ),
        _ => return false,
    };
    let ivl = |v: Vec3| v.map(Ivl::from);
    let n = ivl(g.frame().z().as_vec());
    let along_x = ivl(frame.x().as_vec()).dot(n) * Ivl::from(rx);
    let along_y = ivl(frame.y().as_vec()).dot(n) * Ivl::from(ry);
    let from_g = frame.origin().map(Ivl::from) - g.frame().origin().map(Ivl::from);
    let d = from_g.dot(n);

    let rest = (TAU - round.abs()).max(0.0).copysign(round);
    let half = 0.5 * rest.abs();
    // the rounding of `round`, a sum of up to `WALK_STEPS` turns, of `at` and of the middle
    let slack = 64.0 * f64::EPSILON * TAU;
    let half = Ivl::new((half - slack).max(0.0), half + slack);
    let (sin_m, cos_m) = Ivl::from(at + 0.5 * rest).sin_cos();
    let a = along_x * cos_m + along_y * sin_m;
    let b = along_y * cos_m - along_x * sin_m;
    let on = |off: Ivl| off.is_finite() && off.mag() <= tol;

    let (sin_h, cos_h) = half.sin_cos();
    let (even, odd) = (d + a * cos_h, b * sin_h);
    if !(on(even + odd) && on(even - odd)) {
        return false;
    }
    let far = (a.square() + b.square()).sqrt();
    let outside = |a: Ivl| least_angle(a, b) > half.hi;
    (outside(a) || on(d + far)) && (outside(-a) || on(d - far))
}

/// At most the size of the angle between `(a, b)` and the first axis, for every pair in the two
/// intervals: 0 where they leave it open.
fn least_angle(a: Ivl, b: Ivl) -> f64 {
    let b = Ivl::new(b.mig(), b.mag());
    let angle = if a.is_positive() || b.is_positive() {
        Ivl::atan2(b, a)
    } else if (-a).is_positive() {
        Ivl::new(PI.next_down(), PI.next_up()) - Ivl::atan2(b, -a)
    } else {
        return 0.0;
    };
    if angle.is_finite() { angle.lo } else { 0.0 }
}

/// Whether rail `k` of `run` leaves its support's face on the end face's surface `e` at the
/// run's end (`last` or first), within the body's approximation. The surface is read untrimmed,
/// so this does not show that the round ends on that face; it only withholds the size limit the
/// balls of the walk come to, which then says nothing of the round (row `PF7381`: beside a wall that holds both sides of a thin part, the ball nearest the
/// walk's point touches the other side, and named 1.13 for a round that ends at 2.42).
fn ends_on(
    body: &Brep,
    run: &Run,
    k: usize,
    e: &Surface,
    last: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Missed> {
    let end = usize::from(last);
    let (Some(ends), Some(rail), Some(s)) = (
        run.ends().get(k).copied(),
        run.rails().get(k).copied(),
        run.blend().supports().get(k),
    ) else {
        return Ok(false);
    };
    let (Some(crate::TraceEnd::Boundary { .. }), Some(&t)) = (ends.get(end), rail.get(end)) else {
        return Ok(false);
    };
    let p = s.surface().point(s.rail().point(t));
    let (_, q) = foot_on(e, p, budget, stop)?;
    Ok((p - q).length() <= body.resolution().approx().mm())
}

/// Whether the blend of `run` is read to take material away: its edge is convex at all 17 readings
/// along it ([`crate::plan::convex_along`]), at the size of the section at spine parameter `t`. An
/// edge that is not read, or changes, or is tangent at one of them, is not said to. Between the
/// readings nothing is shown; it only leaves a blend to be built and judged after.
///
/// # Errors
///
/// [`Missed::Exhausted`] and [`Missed::Stopped`].
pub(crate) fn takes_away(
    body: &Brep,
    run: &Run,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Missed> {
    let [a, b] = run
        .blend()
        .supports()
        .each_ref()
        .map(|s| s.surface().point(s.rail().point(t)));
    match crate::plan::convex_along(body, run.lead(), (a - b).length(), budget, stop) {
        Ok(convex) => Ok(convex),
        Err(crate::PlanError::Exhausted(x)) => Err(Missed::Exhausted(x)),
        Err(crate::PlanError::Stopped) => Err(Missed::Stopped),
        Err(_) => Ok(false),
    }
}

/// The pin's `largest_ball_ending_on_end_face` for rail `k` of `run`, which ran out at vertex
/// `v` (spine parameter `tv`) of blended edge `e` without crossing end face `f`'s surface:
/// the largest round whose rail still ends on `f`, less the fit margin (`margin_tol` the
/// blended edge's tolerance), where `f` falls away under the round (module docs). `None`
/// where nothing is judged: `f` a support, a section other than a round's or a
/// chamfer's, a ball's radii that differ, the walk not seeing all of `C`, or the round's rail reaching `C`.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)] // one judgement: the lookups, the walk, the two refinements
pub(crate) fn fit(
    body: &Brep,
    run: &Run,
    e: EdgeId,
    k: usize,
    f: FaceId,
    v: VertexId,
    tv: f64,
    margin_tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    budget.charge(1).map_err(Missed::Exhausted)?;
    let (Some(&support), Some(&g)) = (run.faces().get(k), run.faces().get(1 - k)) else {
        return Ok(None);
    };
    if f == support || f == g {
        return Ok(None);
    }
    let supports = run.blend().supports();
    let (Some(sf), Some(sg)) = (supports.get(k), supports.get(1 - k)) else {
        return Ok(None);
    };
    let (Some(edge), Some(vertex), Some(end)) = (body.edge(e), body.vertex(v), body.face(f)) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    if ends_on(
        body,
        run,
        k,
        end.surface(),
        tv > interval.mid(),
        budget,
        stop,
    )? {
        return Ok(None);
    }
    // the pin's constant offsets, one on both sides (below): a round, or an equal chamfer,
    // the chord of the same ball (row PF1990: the pin judges its chamfer solver's offsets as
    // a round's, and the ball's rail is the same whatever the section)
    if !matches!(run.blend().section(), Section::Circle | Section::Chord) {
        return Ok(None);
    }
    let Ok(st) = run
        .blend()
        .station_from(tv, supports.each_ref().map(|s| s.rail().point(tv)))
    else {
        return Ok(None);
    };
    // #2401: the walk can stop where the wall is divided smoothly. A foot
    // reaching that division's vertex on the end face already gives a ball of
    // the requested radius there, even if the march found no exit bracket.
    if let Some(walls) = crate::prismatic::sections(run.blend(), run.ruled())
        && let Some(foot) = st.feet().get(k)
    {
        let splits = match crate::prismatic::divisions(body, support, &walls, k, &st, budget, stop)
        {
            Ok(splits) => splits,
            Err(crate::TraceError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
            Err(crate::TraceError::Stopped) => return Err(Missed::Stopped),
            Err(_) => return Err(Missed::Unread),
        };
        let lift = |v: Vec3| Vec3::from_array(v.to_array().map(Ivl::from));
        for split in splits.iter().filter(|x| x.inward.is_some()) {
            let Some(upright) = body.edge(split.edge) else {
                continue;
            };
            for w in [upright.start(), upright.end()] {
                let gap =
                    (lift(foot.to_vec()) - lift(w.point().to_vec())).norm() + Ivl::from(st.bound());
                if gap.hi > body.resolution().zone().mm() {
                    continue;
                }
                for (i, u) in end.uses().enumerate() {
                    if i % 64 == 0 {
                        stop.check().map_err(|_| Missed::Stopped)?;
                        budget.charge(1).map_err(Missed::Exhausted)?;
                    }
                    if u.start().id() == w.id() {
                        return Ok(None);
                    }
                }
            }
        }
    }
    // a chamfer held from the edge is judged by its distance on `F`, whatever its offsets there
    // (row `PF1992`; the module docs of `past_side`)
    let held = HeldPair::of(run, k);
    let radius = if let Some(h) = held {
        h.asked
    } else {
        let [o0, o1] = st.offsets();
        let radius = st.radius();
        if radius <= 0.0 || (o0.abs() - o1.abs()).abs() > EFF_ZERO * (1.0 + radius) {
            return Ok(None);
        }
        radius
    };
    // the blended edge's length, a polygon of sixteen chords, and its way from the vertex
    let start = vertex.point();
    let (lo, hi) = (interval.min(), interval.max());
    let at = |i: u32| curve.point(lo + (hi - lo) * f64::from(i) / f64::from(LENGTH_CHORDS));
    let (first, last) = (at(0), at(LENGTH_CHORDS));
    let length: f64 = (1..=LENGTH_CHORDS)
        .map(|i| (at(i) - at(i - 1)).length())
        .sum();
    if length.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return Ok(None);
    }
    let from_start = (first - start).length() <= (last - start).length();
    let inward = curve.point(if from_start {
        lo + 1e-3 * (hi - lo)
    } else {
        hi - 1e-3 * (hi - lo)
    }) - start;
    let step = length / WALK_PARTS;
    let zone = body.resolution().zone().mm();
    let margin = fit_margin(held.is_some(), margin_tol, zone);
    let most_judged = radius + margin;
    let walk = Walk {
        body,
        f: sf.surface(),
        e: end.surface(),
        face: support,
        end: f,
        pair: Pair {
            f: sf.surface(),
            side: sf.side(),
            g: sg.surface(),
            held,
            radius: most_judged,
            on_g_tol: body
                .face(g)
                .and_then(scx_brep::Face::accuracy)
                .map_or(zone, |a| a.length().mm().max(zone)),
        },
        // the pin's 1e-3 of the body's tolerance
        tol: 1e-3 * zone,
        zone,
    };
    let Some(walked) = walk.to_end(start, inward, step, budget, stop)? else {
        return Ok(None);
    };
    let (mut at_i, mut most) = (0, 0.0_f64);
    for (i, &(_, rho)) in walked.iter().enumerate() {
        if rho > most {
            (at_i, most) = (i, rho);
        }
    }
    // an inner largest ball: golden section over the two chords about it
    if let (Some(&(before, _)), Some(&(here, _)), Some(&(after, _))) = (
        at_i.checked_sub(1).and_then(|i| walked.get(i)),
        walked.get(at_i),
        walked.get(at_i + 1),
    ) {
        let mut reaches = false;
        let mut rho_at = |x: f64, budget: &mut Budget| -> Result<Option<f64>, Missed> {
            let guess = if x < 0.0 {
                here + (before - here) * -x
            } else {
                here + (after - here) * x
            };
            let Some((q, _)) = walk.on_both(guess, budget, stop)? else {
                return Ok(None);
            };
            if walk.on_face(q, budget, stop)?.is_none() {
                return Ok(None);
            }
            Ok(match walk.ball(q, budget, stop)? {
                AtC::Reaches => {
                    reaches = true;
                    Some(most_judged)
                }
                AtC::Radius(rho) => Some(rho),
                AtC::OnOtherFace | AtC::Unknown => None,
            })
        };
        let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
        let (mut a, mut b) = (-1.0_f64, 1.0_f64);
        let mut c = b - gold * (b - a);
        let mut x = a + gold * (b - a);
        let (mut at_c, mut at_x) = (rho_at(c, budget)?, rho_at(x, budget)?);
        for _ in 0..SOLVE_STEPS {
            let (Some(rc), Some(rx)) = (at_c, at_x) else {
                break;
            };
            most = most.max(rc).max(rx);
            if rc >= rx {
                (b, x, at_x) = (x, c, at_c);
                c = b - gold * (b - a);
                at_c = rho_at(c, budget)?;
            } else {
                (a, c, at_c) = (c, x, at_x);
                x = a + gold * (b - a);
                at_x = rho_at(x, budget)?;
            }
        }
        if reaches {
            return Ok(None);
        }
    }
    if most >= most_judged {
        return Ok(None);
    }
    let fit = most - margin;
    Ok((fit > 0.0).then(|| held.map_or(fit, |h| h.named(fit))))
}

#[cfg(test)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_curve::Circle;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::UnitVec3;
    use scx_surface::Cylinder;
    use scx_surface::blend::Side;

    use super::*;

    fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let [x, y, z] = at;
        let frame = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&frame, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    }

    fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    /// The plane face square to `n` through `p`.
    fn flat(b: &Brep, n: UnitVec3, p: Point3) -> FaceId {
        let on = |s: &Surface| {
            matches!(s, Surface::Plane(q) if q.frame().z().as_vec().dot(n.into()).abs() > 0.999_999
                && (q.frame().origin() - p).dot(n.into()).abs() < 1e-9)
        };
        b.faces().find(|f| on(f.surface())).unwrap().id()
    }

    /// The walk from `start` on the crossing of the top face at `z = 0` with the cylinder `e`,
    /// beside the wall square to x through `start`.
    fn walked(
        body: &Brep,
        e: &Surface,
        start: Point3,
        step: f64,
        on_g_tol: f64,
    ) -> Option<Vec<(Point3, f64)>> {
        let face = flat(body, UnitVec3::Z, Point3::ORIGIN);
        let g = flat(body, UnitVec3::X, start);
        let zone = body.resolution().zone().mm();
        let f = body.face(face).unwrap().surface();
        let walk = Walk {
            body,
            f,
            e,
            face,
            end: g,
            pair: Pair {
                f,
                side: Side::Front,
                g: body.face(g).unwrap().surface(),
                held: None,
                radius: 2.0,
                on_g_tol,
            },
            tol: 1e-3 * zone,
            zone,
        };
        walk.to_end(start, Vec3::Y, step, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    }

    /// The unit cylinder and a block with its wall at `x` from `y = -5` to `length` past where the
    /// cylinder's circle crosses it, on a plate whose top is `z = 0`.
    fn post_and_wall(x: f64, y: f64, length: f64) -> (Brep, Surface) {
        let mm = Length::from_mm;
        let body = with_cx(|cx| {
            let plate = block([-10.0, -10.0, -2.0], [40.0, 40.0, 2.0], cx);
            let post = scx_make::cylinder(&Frame::WORLD, mm(1.0), mm(6.0), cx)
                .unwrap()
                .body;
            let wall = block([x, -5.0, 0.0], [8.0, y + length + 5.0, 6.0], cx);
            let boss = boolean(&post, &wall, BooleanOp::Union, cx).unwrap().body;
            boolean(&plate, &boss, BooleanOp::Union, cx).unwrap().body
        });
        let e = Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
        (body, Surface::Cylinder(e))
    }

    /// Row `PF9007`: the unit cylinder and a block with its wall at `x = 0.5`, on a plate. The
    /// circle leaves the wall's plane at `y = sqrt(3) / 2` and comes onto it again at
    /// `-sqrt(3) / 2`, two thirds round, another vertex: `C` ends there. The step is 15 degrees,
    /// so that the sixteenth lands on it, or a hair more or less, when the walk leaves the face
    /// beside it. The largest ball, half way, has radius 1.5.
    #[test]
    fn a_circle_that_meets_the_wall_at_another_vertex_ends_there() {
        let y = 0.75_f64.sqrt();
        let length = 48.0 * (2.0 - 3.0_f64.sqrt());
        for length in [length, length + 1e-3, length - 1e-3] {
            let (body, e) = post_and_wall(0.5, y, length);
            let start = Point3::new(0.5, y, 0.0);
            let zone = body.resolution().zone().mm();
            let points = walked(&body, &e, start, length / WALK_PARTS, zone).unwrap();
            assert!((15..=17).contains(&points.len()), "{}", points.len());
            let most = points.iter().fold(0.0_f64, |m, p| m.max(p.1));
            assert!((most - 1.5).abs() < 1e-6, "{length}: {most}");
            let last = points.last().unwrap().0;
            assert!((last - start).length() > 1.0, "{last:?}");
        }
    }

    /// Row `PF9007`: the wall cuts so little off the circle that its two vertices are 0.009 apart,
    /// and the circle stands 1.0125e-5 off the wall's plane between them, a hair over the 1e-5 it
    /// is on it within. The last step comes onto the wall at the other vertex or a little before
    /// it, where seven even readings of the rest see 9.92e-6 at most: `C` ends there all the same.
    #[test]
    fn a_circle_whose_two_vertices_nearly_touch_ends_at_the_other() {
        let a = 0.0045;
        let (x, y) = (fmath::cos(a), fmath::sin(a));
        let (body, e) = post_and_wall(x, y, 7.589_801_165_079_243);
        let start = Point3::new(x, y, 0.0);
        for short in [2.0 * a, 16.0 * a / 7.0, 2.4 * a] {
            let step = fmath::tan((TAU - short) / 40.0);
            let points = walked(&body, &e, start, step, 1e-5).unwrap();
            assert_eq!(points.len(), 40, "{short}");
            let most = points.iter().fold(0.0_f64, |m, p| m.max(p.1));
            assert!((most - 1.999_989_875).abs() < 1e-6, "{short}: {most}");
        }
    }

    /// Row `PF9007`: a circle that touches the wall's plane at the vertex and lies on the face
    /// whole comes round to where it left, and nothing is judged, wherever the steps land: on the
    /// vertex, past it, short of it but on the wall within its tolerance (3e-4 from the vertex,
    /// far more than the tolerance), or short of that.
    #[test]
    fn a_circle_that_comes_round_to_its_vertex_is_not_judged() {
        let r = 0.3;
        let body = with_cx(|cx| block([0.0, -2.0, -2.0], [4.0, 4.0, 2.0], cx));
        let at = Frame::new(Point3::new(r, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let e = Surface::Cylinder(Cylinder::new(at, Length::from_mm(r), Sense::Forward).unwrap());
        for short in [0.0, -1e-3, 1e-3, 1e-2] {
            let turn = (TAU - short) / 40.0;
            let step = r * fmath::tan(turn);
            let points = walked(&body, &e, Point3::ORIGIN, step, 1e-6);
            assert!(points.is_none(), "{short}: {points:?}");
        }
    }

    /// Row `PF9007`: the wall's plane stands nearly along the circle's axis x, so that the products
    /// in the distance's amplitude, as large as the radius, cancel to a hundredth or less, and with
    /// them went the rounding allowed for. The circle stands `off` at angle 0, a hair over the
    /// tolerance of 1e-5 (exact fractions of the stored numbers), and on the plane at both ends of
    /// the rest: it leaves the wall. Over a tolerance a thousandth larger it does not.
    #[test]
    fn a_rest_whose_distance_cancels_is_not_said_to_stay() {
        let v = Vec3::new;
        let rows = [
            (
                1_048_576.0,
                0.017_634_362_356_841_564,
                [0.600_000_008_08, 0.799_999_993_940_000_1],
                0.043_459_906_395_578_424,
            ),
            (
                1.0,
                0.000_316_915_408_836_124_54,
                [0.600_160_147_974_918_1, 0.799_879_863_968_786_5],
                0.317_400_423_227_891_5,
            ),
        ];
        let frame = Frame::from_axes(Point3::ORIGIN, v(0.8, -0.6, 0.0), v(0.6, 0.8, 0.0)).unwrap();
        for (r, x, [nx, ny], t) in rows {
            let circle =
                Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
            let at = Point3::new(x, 0.0, 0.0);
            let wall = Plane::new(Frame::from_axes(at, Vec3::Z, v(nx, ny, 0.0)).unwrap());
            for way in [1.0, -1.0] {
                let from = if way > 0.0 { TAU - t } else { t };
                let on = |tol| rest_on(&circle, from, way * (TAU - 2.0 * t), &wall, tol);
                assert!(!on(1e-5), "{r} {way}");
                assert!(on(1.001e-5), "{r} {way}");
            }
        }
    }

    /// Row `PF9007`: a circle that touches the wall is on it to the end wherever its own zero angle
    /// lies, the vertex at a half turn from it among them, walked either way.
    #[test]
    fn a_tangent_rest_stays_wherever_the_circle_starts() {
        let wall = Plane::new(Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap());
        let (r, short) = (0.3, 1e-3);
        for i in 0..16 {
            let zero = f64::from(i) * PI / 8.0;
            let x = Vec3::new(fmath::cos(zero), fmath::sin(zero), 0.0);
            let frame = Frame::new(Point3::new(r, 0.0, 0.0), Vec3::Z, x).unwrap();
            let circle =
                Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
            for way in [1.0, -1.0] {
                let at = PI - zero - way * short;
                let on = |tol| rest_on(&circle, at, way * (TAU - short), &wall, tol);
                // 1.5e-7 off at the hit
                assert!(on(1e-6) && !on(1e-7), "{i} {way}");
            }
        }
    }
}
