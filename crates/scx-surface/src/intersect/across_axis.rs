// Written for solidcorex. Apache-2.0.
//! A NURBS curve in a plane through a revolution's axis that runs across the axis, against
//! the revolution of a generator lying in one half-plane of the axis and reaching it at a
//! pole (row PF2641: a bent sweep's next stretch, whose section edge runs across the bend's
//! axis through the pole of both sides' walls).
//!
//! **The reduction.** Let `P` be the plane through the axis that holds the curve, `e` a unit
//! in it square to the axis. The generator lies in the half-plane of the axis along a unit
//! `g` square to it (every control point within the rounding of that half-plane, the weights
//! positive: the curve lies in its points' hull), so its point `G(v)` turned by `u` stands at
//! the azimuth of `g` turned by `u`. A point of the surface lies in `P` exactly where that
//! azimuth is `e`'s or `-e`'s, or where it is on the axis (on every turn). So the surface
//! meets `P` in the generator turned to `e` (at `u_0`) and to `-e` (at `u_1`), the two
//! *turned generators*, and nowhere else; on the face, in those of them whose `u` lies in the
//! face's `u`, and in the generator's axis points (its poles) whatever the turn.
//!
//! Within the tolerance: a curve point `Q` within `d` of a face point `X` has `X` turned into
//! `Q`'s half of `P` no farther from it (turning `X` toward `Q`'s azimuth only shortens
//! `|Q - X|`), and that turned point is on the turned generator. Where `Q`'s half lies in the
//! face's turn, the turned point is on the face; so the curve's answer there is its
//! [`Curve::meetings`] with that turned generator, at the tolerance. A half outside the
//! face's turn is answered by its meetings at the generator's axis points only, the face's
//! `u` clipped there as every closed form clips a hit to `se`.
//!
//! **The answer.** Each turned generator is the generator's NURBS with its control points
//! turned (a rigid map commutes with the rational basis), over the face's `v`. Each meeting
//! in a half the face turns through is the curve's: an overlap over its stretch, a point at
//! `(u_k, v)`; a point on the axis (the generator's point within the tolerance of it) where
//! the curve does not end is a touch ([`Contact::Tangent`]: the curve passes the pole from
//! the turned generator to its mirror, which see the surface on one side, as `meridian`
//! reads a ball's seam), any other point a [`Contact::Crossing`] where the two curves' unit
//! tangents part by more than the rounding, else a touch. Every overlap must be proved
//! ([`Curve::proved_along`], no owed proof), else [`SurfaceError::Undecided`], never a
//! partial answer; the meetings outside the overlaps are those [`Curve::meetings`] finds
//! (searched where the curves run together, as its other readers take them: `proved` is
//! `false` whenever there is an overlap).
//!
//! **Where it is taken.** Decided up front from the definitions: a revolution with a NURBS
//! (or conic) generator in one half-plane with positive weights and a pole, and a NURBS
//! curve with positive weights whose control points lie in a plane through the axis to the
//! rounding, on both sides of the axis (so it passes the axis, where the surface's net
//! collapses to its pole and its patch search cannot decide the band). Any other pair takes
//! the surface's net as before.

use std::sync::Arc;

use scx_curve::Curve;
use scx_curve::CurveError;
use scx_curve::Meeting;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::{Contact, CurveSurfaceHit};
use crate::error::SurfaceError;
use crate::procedural::{Definition, Procedural, Revolution};

/// The rounding of a coordinate of size `size`: the slack within which a point is on a
/// plane or half-plane through the stored axis.
fn rounding(size: f64) -> f64 {
    8.0 * f64::EPSILON * size
}

/// The pair, decided up front.
pub(super) struct AcrossAxis<'a> {
    curve: &'a Curve,
    revolution: &'a Revolution,
    /// The generator over its range, exactly.
    generator: NurbsCurve<3>,
    /// The generator's half-plane direction.
    g: Vec3,
    /// The curve's plane's direction square to the axis.
    e: Vec3,
}

/// The part of `w` square to the unit `a`.
fn radial(w: Vec3, a: Vec3) -> Vec3 {
    w - a * w.dot(a)
}

fn positive(weights: Option<&[f64]>) -> bool {
    weights.is_none_or(|w| w.iter().all(|&x| x > 0.0))
}

impl<'a> AcrossAxis<'a> {
    /// The pair when `c` and the procedural surface `q` take this route (module docs).
    pub(super) fn of(c: &'a Curve, q: &'a Procedural) -> Option<Self> {
        let (Curve::Nurbs(n), Definition::Revolution(revolution)) = (c, q.definition()) else {
            return None;
        };
        if !positive(n.weights()) || revolution.poles().is_empty() {
            return None;
        }
        let generator = revolution.generator_nurbs()?;
        let (a, o) = (revolution.axis().as_vec(), revolution.origin());
        let pts = |m: &NurbsCurve<3>| -> Vec<Point3> {
            m.points().iter().map(|&p| Point3::from_array(p)).collect()
        };
        let (gp, cp) = (pts(&generator), pts(n));
        let size = gp
            .iter()
            .chain(&cp)
            .map(|&p| (p - o).length())
            .fold(0.0, f64::max)
            + (o - Point3::ORIGIN).length();
        let slack = rounding(size);
        // The generator in one half-plane, along `g`.
        let g = revolution.half_plane(&generator, slack)?;
        // The curve in the plane through the axis along `e`, on both sides of the axis.
        let e = cp
            .iter()
            .map(|&p| radial(p - o, a))
            .max_by(|p, q| p.length().total_cmp(&q.length()))?
            .normalized()?
            .as_vec();
        let e_across = a.cross(e);
        if !cp
            .iter()
            .all(|&p| radial(p - o, a).dot(e_across).abs() <= slack)
        {
            return None;
        }
        let beyond = cp.iter().any(|&p| radial(p - o, a).dot(e) < -slack);
        if !beyond {
            return None;
        }
        Some(Self {
            curve: c,
            revolution,
            generator,
            g,
            e,
        })
    }

    /// Every place where the curve over `ce` meets the face over `se`, within `res.zone()`,
    /// sorted by `t` (module docs).
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Undecided`] where an overlap is not proved; [`SurfaceError::Exhausted`], [`SurfaceError::Stopped`].
    pub(super) fn hits(
        &self,
        ce: &Extent1d,
        se: &Extent2d,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let tol = res.zone().mm();
        let Some(ve) = se.y_interval().intersect(self.revolution.range()) else {
            return Ok(Vec::new());
        };
        let (a, o) = (self.revolution.axis().as_vec(), self.revolution.origin());
        let undecided = SurfaceError::Undecided { t: ce.mid() };
        let ue = se.x_interval();
        let mut hits: Vec<CurveSurfaceHit> = Vec::new();
        for e in [self.e, -self.e] {
            // The generator turned into `e`'s half; its `u` in the face's, else (`inside`
            // false) the face's first `u`, where the axis points it shares are placed.
            let turn = self.revolution.turn_to(self.g, e);
            let (u, inside) = match Revolution::turn_within(turn, ue) {
                Some(u) => (u, true),
                None => (ue.min(), false),
            };
            let turned = self
                .revolution
                .turned_curve(&self.generator, turn)
                .ok_or(undecided)?;
            let turned = Curve::Nurbs(Arc::new(turned));
            let met = self
                .curve
                .meetings(*ce, &turned, ve, tol, budget, stop)
                .map_err(|x| match x {
                    CurveError::Exhausted(x) => SurfaceError::Exhausted(x),
                    CurveError::Stopped => SurfaceError::Stopped,
                    _ => undecided,
                })?;
            // An overlap whose proof is owed is refused: this answer carries no claim.
            if met.owed.is_some() {
                return Err(undecided);
            }
            let on_axis = |v: f64| radial(turned.point(v) - o, a).length() <= tol;
            for meet in met.meets {
                match meet {
                    Meeting::Overlap {
                        over: [t, v],
                        reversed,
                        ..
                    } => {
                        if inside {
                            hits.push(CurveSurfaceHit::Overlap { t });
                            continue;
                        }
                        for (tt, vv) in [
                            (t.min(), if reversed { v.max() } else { v.min() }),
                            (t.max(), if reversed { v.min() } else { v.max() }),
                        ] {
                            if on_axis(vv) {
                                hits.push(self.touch(tt, u, vv));
                            }
                        }
                    }
                    Meeting::Point { t: [t, v], .. } => {
                        let axis = on_axis(v);
                        if !inside && !axis {
                            continue;
                        }
                        let end = t == ce.min() || t == ce.max();
                        let contact = if axis && !end {
                            Contact::Tangent
                        } else {
                            self.contact(&turned, t, v)
                        };
                        hits.push(CurveSurfaceHit::Point {
                            t,
                            uv: Point2::new(u, v),
                            point: self.curve.point(t),
                            contact,
                        });
                    }
                }
            }
        }
        // A point inside an overlap's stretch is the overlap's.
        let stretches: Vec<Extent1d> = hits
            .iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Overlap { t } => Some(*t),
                CurveSurfaceHit::Point { .. } => None,
            })
            .collect();
        hits.retain(|h| match h {
            CurveSurfaceHit::Point { t, .. } => {
                !stretches.iter().any(|s| s.contains_value(*t, 0.0))
            }
            CurveSurfaceHit::Overlap { .. } => true,
        });
        hits.sort_by(|p, q| p.order_t().total_cmp(&q.order_t()));
        hits.dedup_by(|q, p| match (p, q) {
            (CurveSurfaceHit::Point { point: x, .. }, CurveSurfaceHit::Point { point: y, .. }) => {
                (*x - *y).length() <= tol
            }
            _ => false,
        });
        Ok(hits)
    }

    /// A touch at the pole: the curve's `t`, the face's `(u, v)`.
    fn touch(&self, t: f64, u: f64, v: f64) -> CurveSurfaceHit {
        CurveSurfaceHit::Point {
            t,
            uv: Point2::new(u, v),
            point: self.curve.point(t),
            contact: Contact::Tangent,
        }
    }

    /// A crossing where the curve's and the turned generator's unit tangents part by more
    /// than the rounding, else a touch.
    fn contact(&self, turned: &Curve, t: f64, v: f64) -> Contact {
        let unit = |c: &Curve, at: f64| c.jet::<1>(at, Approach::Above).d[0].normalized();
        let (Some(x), Some(y)) = (unit(self.curve, t), unit(turned, v)) else {
            return Contact::Tangent;
        };
        if x.as_vec().cross(y.as_vec()).length() > rounding(1.0) {
            Contact::Crossing
        } else {
            Contact::Tangent
        }
    }
}
