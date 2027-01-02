// Written for solidcorex. Apache-2.0.
//! A neighbour that runs along the picked edge where the two meet (a round's arc, the other half
//! of an edge drawn in two): its end tangent lies along the edge, so carried on it never comes to
//! the moved edge. The pin's `topology::brep::trim_extend::ends`, its `ended`, `own_end` and
//! `rises`:
//!
//! - one that goes on along the edge, or leaves it to the face's side (a round), is kept, and the
//!   strip's side is an edge of its own, square to the picked edge at their corner
//!   ([`Grow::square_side`]);
//! - one that leaves it outward (an inside corner filled with a round) bounds the strip itself: it
//!   is cut back to where the moved edge meets it, as at an inner corner.
//!
//! Only where the tangent never comes to the moved edge: an edge that bends away from it, as the arc of
//! an arch between two sides tangent to it, still ends where its neighbours carried on meet it.
//!
//! "Along" is [`TANGENT_ANGLE`], the kernel's own limit for a smooth joint (the pin: half a degree,
//! its session's angle tolerance). Just past it a neighbour is followed as anywhere else: along its
//! own end tangent if that leads outward, which for so shallow an angle is out of the work box
//! ([`ExtendRefusal::NeverMeets`]), and cut back if the corner is an inner one.
//!
//! Which way a neighbour leaves is decided on its control points, not at samples ([`leaves`]): by
//! the side on which it first stands farther than the tolerance from what the picked edge runs on
//! along, its line or its circle.

use super::{
    Added, Brep, Curve, CurveError, EdgeId, EdgeShape, End, ExtendRefusal, ExtendUnsupported,
    Extent1d, FaceId, Frame, Grow, Leg, Line, LocalError, Moved, Point3, SQUARE, Sense, Surface,
    TANGENT_ANGLE, Vec3, VertexId, absent, slot,
};
use scx_curve::Circle;
use scx_num::budget::{Budget, Stop};
use scx_nurbs::Approach;
use scx_nurbs::bezier::{bezier_spans_paid, binomial, split};

/// How often a piece of a neighbour is halved before it is taken to stay within the tolerance: one
/// that only grazes it.
const HALVINGS: u32 = 48;

/// Where a neighbour goes that leaves the picked edge along it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Leaves {
    /// Out of the face: it bounds what the face grows by.
    Outward,
    /// To the face's side.
    Inward,
    /// Nowhere: it runs on with the edge to its other end.
    Along,
}

/// What a picked edge runs on along past its end `at`, with `out` the unit way it moves there.
struct Past {
    at: Point3,
    out: Vec3,
    /// The centre and radius of an arc hollow to the outside, which rises outward of its tangent
    /// itself. An arc that falls away from its tangent needs no circle: what rises from the
    /// tangent rises from it too.
    hollow: Option<(Point3, f64)>,
}

/// Points of a Bezier piece: a height times its weight, and the weight.
type Heights = Vec<[f64; 2]>;

impl Past {
    /// How far outward of the edge's own run each control point of a span stands. For an arc it is
    /// `(r^2 - d^2) / 2r` at the distance `d` from its centre, `r - d` to first order, a
    /// form of twice the span's degree; `None` for a degree past the binomials'.
    fn heights(&self, span: &[([f64; 3], f64)]) -> Option<Heights> {
        let from = |o: Point3| {
            span.iter()
                .map(move |&([x, y, z], w)| (Vec3::new(x, y, z) - (o - Point3::ORIGIN) * w, w))
        };
        let Some((centre, r)) = self.hollow else {
            return Some(from(self.at).map(|(q, w)| [q.dot(self.out), w]).collect());
        };
        let q: Vec<(Vec3, f64)> = from(centre).collect();
        let p = q.len().checked_sub(1)?;
        (0..=2 * p)
            .map(|k| {
                let whole = binomial(2 * p, k)?;
                let (mut h, mut w) = (0.0, 0.0);
                for i in k.saturating_sub(p)..=k.min(p) {
                    let (&(a, wa), &(b, wb)) = (q.get(i)?, q.get(k - i)?);
                    let share = binomial(p, i)? * binomial(p, k - i)? / whole;
                    h += share * (r * r * wa * wb - a.dot(b)) / (2.0 * r);
                    w += share * wa * wb;
                }
                Some([h, w])
            })
            .collect()
    }
}

/// The side on which `curve` over `over`, followed from its end at `past.at` (its greatest
/// parameter for `at_max`), first stands farther than `tol` from what the edge runs on along. Each
/// Bezier piece is told by its control points, the nearest first, and halved while they do not
/// tell; each one read is paid for first. `None` for a curve with no such form, or a weight not
/// above nought.
fn leaves(
    curve: &Curve,
    over: Extent1d,
    at_max: bool,
    past: &Past,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Leaves>, LocalError> {
    let mut pay = |points: usize| -> Result<(), LocalError> {
        stop.check().map_err(|_| LocalError::Stopped)?;
        budget
            .charge(points as u64)
            .map_err(CurveError::from)
            .map_err(LocalError::from)
    };
    if let Curve::Nurbs(n) = curve {
        pay(n.points().len())?;
    }
    let form = curve.nurbs_form(over)?.curve;
    let Some(mut spans) = bezier_spans_paid(&form, &mut pay)? else {
        return Ok(None);
    };
    // the nearest last, to be taken first, each running away from the corner
    if at_max {
        for span in &mut spans {
            span.reverse();
        }
    } else {
        spans.reverse();
    }
    let mut left: Vec<(Heights, u32)> = Vec::with_capacity(spans.len());
    for span in &spans {
        pay(span.len())?;
        let Some(heights) = past.heights(span) else {
            return Ok(None);
        };
        if !heights.iter().all(|[_, w]| *w > 0.0) {
            return Ok(None);
        }
        left.push((heights, HALVINGS));
    }
    let above = |[h, w]: &[f64; 2]| *h > tol * w;
    let below = |[h, w]: &[f64; 2]| *h < -tol * w;
    while let Some((piece, halvings)) = left.pop() {
        pay(piece.len())?;
        let ends = [piece.first(), piece.last()];
        let (up, down) = (piece.iter().any(above), piece.iter().any(below));
        if up && !down && ends.into_iter().flatten().any(above) {
            return Ok(Some(Leaves::Outward));
        }
        if down && !up && ends.into_iter().flatten().any(below) {
            return Ok(Some(Leaves::Inward));
        }
        if (up || down) && halvings > 0 {
            let (near, far) = split(&piece, 0.5).map_err(CurveError::from)?;
            left.push((far, halvings - 1));
            left.push((near, halvings - 1));
        }
    }
    Ok(Some(Leaves::Along))
}

impl Grow<'_, '_> {
    /// Whether edges `a` and `b` run along each other at their common end `v`, within
    /// [`TANGENT_ANGLE`].
    pub(super) fn tangent_at(&self, [a, b]: [EdgeId; 2], v: VertexId) -> Result<bool, LocalError> {
        let (a, b) = (self.carried(a, v)?.1, self.carried(b, v)?.1);
        let (Some(a), Some(b)) = (a.normalized(), b.normalized()) else {
            return Ok(false);
        };
        Ok(a.as_vec().cross(b.as_vec()).length() <= TANGENT_ANGLE)
    }

    /// Whether a neighbour carried on from `old` along `way`, along the picked edge, meets the moved
    /// edge `m` after all: one that bends away from its tangent, as an arc between two sides tangent
    /// to it. Of a mate's surface this is not asked: the strip's side is square first.
    pub(super) fn carried_meets(
        &mut self,
        m: &Moved,
        old: Point3,
        way: Vec3,
    ) -> Result<bool, LocalError> {
        if self.mating.is_some()
            || matches!(m.curve, Curve::Line(_))
            || !matches!(self.work.surface_of(m.face)?, Surface::Plane(_))
        {
            return Ok(false);
        }
        // perf: where it meets, the same intersection is made again for the corner
        let on = self.filter(m)?;
        let line = Line::new(old, way)?.into();
        Ok(self
            .first_hit(&line, old, way, &m.wall, on.as_ref())?
            .is_some())
    }

    /// Whether picked edge `e` bends away from its tangent at its end `v` to the face's side, `out`
    /// the way it moves there: a neighbour carried on along that tangent then comes to the moved edge.
    pub(super) fn bends_in(
        &mut self,
        e: EdgeId,
        v: VertexId,
        out: Vec3,
    ) -> Result<bool, LocalError> {
        let body = self.work.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(false);
        };
        let at = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        let past = Past {
            at,
            out,
            hollow: None,
        };
        let (tol, at_max) = (self.work.tol, edge.ends()[1] == v);
        let (budget, stop) = (&mut *self.work.budget, self.work.stop);
        let goes = leaves(curve, *interval, at_max, &past, tol, budget, stop)?;
        Ok(goes == Some(Leaves::Inward))
    }

    /// The unit direction out of `face` across its boundary edge `e` at the end `v`, square to it in
    /// the face's surface; `None` where either has no direction there.
    pub(super) fn out_at(
        &mut self,
        face: FaceId,
        e: EdgeId,
        v: VertexId,
    ) -> Result<Option<Vec3>, LocalError> {
        let body = self.work.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        let fin = edge.fins().find(|x| x.face == face);
        let sense = fin.ok_or_else(|| absent(e.into()))?.sense;
        let (t, side) = if edge.ends()[0] == v {
            (interval.min(), Approach::Above)
        } else {
            (interval.max(), Approach::Below)
        };
        let along = curve.jet::<1>(t, side).d[0] * sense.sign();
        let normal = self.normal_on(face, e, t, curve.point(t))?;
        Ok(normal
            .and_then(|n| along.cross(n).normalized())
            .map(scx_num::math::UnitVec3::as_vec))
    }

    /// Where neighbour `n`, which runs along picked edge `e` at their corner `v`, goes from there
    /// ([`Leaves`]), `out` the way the edge moves. `None` where that is not told: a neighbour
    /// outward of the tangent of an edge that is neither straight nor an arc, which may itself
    /// rise as far.
    pub(super) fn goes(
        &mut self,
        [e, n]: [EdgeId; 2],
        v: VertexId,
        out: Vec3,
    ) -> Result<Option<Leaves>, LocalError> {
        let body = self.work.body;
        let tol = self.work.tol;
        let shape = |x: EdgeId| -> Result<(&Curve, Extent1d, bool), LocalError> {
            let edge = body.edge(x).ok_or_else(|| absent(x.into()))?;
            match &edge.geometry().shape {
                EdgeShape::Curve { curve, interval } => Ok((curve, *interval, edge.ends()[1] == v)),
                EdgeShape::Collapsed => Err(ExtendUnsupported::Vertex(v).into()),
            }
        };
        let (picked, over, _) = shape(e)?;
        let at = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        // its poles are read for a line, and again for a circle
        if let Curve::Nurbs(net) = picked {
            self.work.stop.check().map_err(|_| LocalError::Stopped)?;
            let poles = 2 * net.points().len() as u64;
            self.work.budget.charge(poles).map_err(CurveError::from)?;
        }
        let straight = matches!(picked, Curve::Line(_)) || picked.line_within(over, tol).is_some();
        let ring = match picked {
            Curve::Circle(c) => Some((c.frame().origin(), c.radius().mm())),
            Curve::Nurbs(net) if !straight => {
                scx_surface::spline_circle(net, self.work.budget, self.work.stop)
                    .map(|s| (s.circle.frame().origin(), s.circle.radius().mm()))
            }
            _ => None,
        };
        // a stop or a spent budget reads as no circle there
        self.work.stop.check().map_err(|_| LocalError::Stopped)?;
        self.work.budget.charge(0).map_err(CurveError::from)?;
        let plain = straight || ring.is_some();
        let past = Past {
            at,
            out,
            hollow: ring.filter(|(centre, r)| (*centre - at).dot(out) > SQUARE * r),
        };
        let (curve, interval, at_max) = shape(n)?;
        let (budget, stop) = (&mut *self.work.budget, self.work.stop);
        let goes = leaves(curve, interval, at_max, &past, tol, budget, stop)?;
        Ok(goes.filter(|g| plain || *g != Leaves::Outward))
    }

    /// The strip's side beside a neighbour `n` that runs along picked edge `e` at their corner `v`:
    /// an edge from there square to `e`, to where it meets the moved edge `m`. On a plane it is
    /// straight, on a cylinder a ruling or a ring. `None` on any other surface, and where it does
    /// not meet `m`.
    pub(super) fn square_side(
        &mut self,
        [e, n]: [EdgeId; 2],
        v: VertexId,
        out: Vec3,
        m: &Moved,
    ) -> Result<Option<End>, LocalError> {
        let body: &Brep = self.work.body;
        let face = m.face;
        let old = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        let line = |way: Vec3| Ok::<Curve, LocalError>(Line::new(old, way)?.into());
        let (side, straight) = match self.work.surface_of(face)? {
            Surface::Plane(_) => (line(out)?, true),
            Surface::Cylinder(c) => {
                let axis = c.frame().z().as_vec();
                if out.cross(axis).length() <= SQUARE {
                    (line(out)?, true)
                } else if out.dot(axis).abs() <= SQUARE {
                    let base = c.frame().origin();
                    let centre = base + axis * (old - base).dot(axis);
                    let radial = old - centre;
                    let Some(frame) = Frame::new(centre, radial.cross(out), radial) else {
                        return Ok(None);
                    };
                    let ring = Circle::new(frame, c.radius(), Sense::Forward)?;
                    (ring.into(), false)
                } else {
                    return Ok(None);
                }
            }
            _ => return Ok(None),
        };
        let (to, legs) = if let (None, true, Curve::Nurbs(_)) = (&self.mating, straight, &m.curve) {
            // The moved edge is the offset over the edge's own interval: it ends there.
            let d = self.through.get(&e).copied().unwrap_or(self.d);
            let end = old + out * d;
            let met = m
                .curve
                .invert_within(end, None, self.work.budget, self.work.stop)?;
            let (at, off) = (met.foot().at, met.foot().distance);
            if off > self.work.tol {
                return Ok(None);
            }
            (m.curve.point(at), Vec::new())
        } else {
            let on = self.filter(m)?;
            let mate = self.mating.is_some();
            let hit = if mate {
                self.mate_hit(&side, old, out, &m.wall, on.as_ref())?
            } else {
                self.first_hit(&side, old, out, &m.wall, on.as_ref())?
            };
            let Some(hit) = hit else {
                // The mate trims the face back past the whole neighbour, which it did not cross.
                // Carried on, the neighbour would run back along the picked edge and leave a part
                // of it there.
                if mate {
                    return Err(ExtendRefusal::NeverMeets(n).into());
                }
                return Ok(None);
            };
            let legs = if straight {
                Vec::new()
            } else {
                let over = Extent1d::new(hit.t - hit.gone, hit.t).ok_or(ExtendRefusal::Wraps(e))?;
                vec![Leg {
                    end: hit.point,
                    curve: side,
                    over,
                    back: false,
                }]
            };
            (hit.point, legs)
        };
        self.squared.insert(face);
        Ok(Some(End::Adds(Added {
            at: v,
            to,
            edge: e,
            face,
            slot: slot(body, face, n, e, v)?,
            legs,
        })))
    }

    /// Where the corner `v` of two picked edges of one face goes that run along each other there:
    /// the distance square to both, where that is on both their walls. Their new curves only touch
    /// there, so no crossing tells it.
    pub(super) fn level_corner(
        &mut self,
        [a, b]: [(EdgeId, &Moved); 2],
        v: VertexId,
    ) -> Result<Option<Point3>, LocalError> {
        if self.mating.is_some() || a.1.face != b.1.face || !self.tangent_at([a.0, b.0], v)? {
            return Ok(None);
        }
        let old = self.work.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = old.point();
        let to = if let Some(turn) = a.1.turn {
            turn.rot.apply(old)
        } else {
            let Some(out) = self.out_at(a.1.face, a.0, v)? else {
                return Ok(None);
            };
            old + out * self.through.get(&a.0).copied().unwrap_or(self.d)
        };
        for m in [a.1, b.1] {
            let (_, off) = self.work.foot(&m.wall, to)?;
            if off > self.work.tol {
                return Ok(None);
            }
        }
        Ok(Some(to))
    }
}
