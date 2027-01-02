// Written for solidcorex. Apache-2.0.
//! Whether a body's solid holds the whole region of a neck collapsed into a line (PF6251): the
//! evidence by which a union that fills a crevice takes the record of the neck there away
//! ([`crate::rejoin`]). A missing edge says nothing by itself: the contact may have lost its
//! name, or the line a part of its length.

use scx_bodyq::{BodyqError, PointClass, classify_point, face_uv};
use scx_brep::op::Removed;
use scx_brep::{Brep, Edge, EdgeShape, Face, LinePiece, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::line::distance_to_segment;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::BooleanError;

/// The region a neck collapsed into a line filled: the lens two walls shared along `piece`.
pub(crate) struct Lens<'a> {
    /// The contact it was read at.
    piece: &'a LinePiece,
    /// How far from the piece's line any of it stands at most, over its whole run: its side on
    /// a wall, its depth, and twice how far a vertex or the contact may be off.
    width: f64,
    /// The resolution of the body asked.
    zone: f64,
}

impl<'a> Lens<'a> {
    /// The lens recorded as `r` at `piece`, asked of a body of resolution `zone`. The record's
    /// area bounds its side on a wall over its whole run, no shorter than the piece, and its
    /// bound over its area is no less than its depth, nor than the resolution it was read under:
    /// how far off a vertex or the contact may be. A body scaled since scales all three
    /// ([`scx_brep::Draft::transform`]), so the lens is the scaled one.
    pub(crate) fn of(r: &Removed, piece: &'a LinePiece, zone: f64) -> Self {
        let up = 1.0 + gamma(16);
        let depth = r.bound / r.area;
        Self {
            piece,
            width: (r.area / piece.length() + depth + 2.0 * depth.max(zone)) * up,
            zone,
        }
    }

    /// How far past an end of its piece the lens runs at most, where [`Lens::stops`] holds.
    fn run(&self) -> f64 {
        8.0 * self.width
    }

    /// The tube round `[low, high]` of the piece's line, which may lie past the piece's ends.
    fn tube(&self, low: f64, high: f64) -> Option<Tube> {
        let piece = LinePiece::new([self.piece.at(low), self.piece.at(high)])?;
        Some(Tube {
            dir: piece.dir(),
            length: piece.length(),
            piece,
            width: self.width,
            slack: 0.5 * self.zone,
        })
    }

    /// Whether the lens is proved to end within [`Lens::run`] of the piece at both its ends, by
    /// `body`, which left it out and still has the two walls.
    ///
    /// Proof. The lens lies between the two walls and is one piece about the contact, so it runs
    /// past a section square to the line only where both walls do, within its width of the
    /// line. At a run past each end every face is proved clear of a short tube of that width,
    /// but for the faces of one surface at most: one wall alone, whatever stopped the other (a
    /// cap, square or slanted, within the run). Two walls there leave it open: a contact split
    /// on one generator, a cap so slanted that the lens runs on under it, a third body.
    ///
    /// perf: a pass over the faces for each end, for a neck whose contact is proved filled.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] / [`BooleanError::Cancelled`].
    pub(crate) fn stops(
        &self,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let (run, w, length) = (self.run(), self.width, self.piece.length());
        for [low, high] in [[-run, w - run], [length + run - w, length + run]] {
            let Some(tube) = self.tube(low, high) else {
                return Ok(false);
            };
            let mut wall: Option<&Surface> = None;
            for f in body.faces() {
                stop.check()?;
                budget.charge(1)?;
                if clear_of_face(body, f, &tube, budget, stop)? {
                    continue;
                }
                if wall.is_some_and(|s| s != f.surface()) {
                    return Ok(false);
                }
                wall = Some(f.surface());
            }
        }
        Ok(true)
    }

    /// How much of the lens's run is not proved inside the solid of `body`, in mm along the
    /// line, taking it to end within [`Lens::run`] of its piece ([`Lens::stops`]): 0 where all
    /// of it is, the run and a little at an end some face of `body` meets (the filler's cap,
    /// flush with the neck's own), `None` where the piece between its ends is not proved.
    ///
    /// Proof. No face comes within the width of the piece between its ends, so all of that lies
    /// in one region, and its middle lies in a solid one. An end no face comes near lies in the
    /// same region. A face is clear by its box; by its plane or cylinder, past the part's ends
    /// or farther than the width from it all along; or, where its surface runs along the part
    /// (a wall the fill cut back), by its trim: no edge of the face comes within four widths of
    /// the part, so the strip of the surface along it is all on the face or all off it, and the
    /// middle's foot is off it. An edge is taken to stand off its curve by its own record.
    ///
    /// perf: a pass over the faces, the edges of those whose surface runs along the piece, and
    /// one point classified, per neck collapsed into a line taken apart.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] / [`BooleanError::Cancelled`].
    pub(crate) fn open(
        &self,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BooleanError> {
        // Twice the resolution inside each end: a flush cap stands past the core by its slack.
        let (run, inset, length) = (self.run(), 2.0 * self.zone, self.piece.length());
        if !(self.width.is_finite() && length > 4.0 * inset) {
            return Ok(None);
        }
        let tubes = [
            self.tube(inset, length - inset),
            self.tube(-run, inset),
            self.tube(length - inset, length + run),
        ];
        let [Some(core), Some(first), Some(last)] = tubes else {
            return Ok(None);
        };
        let mut met = [false; 2];
        for f in body.faces() {
            stop.check()?;
            budget.charge(1)?;
            if !clear_of_face(body, f, &core, budget, stop)? {
                return Ok(None);
            }
            for (met, end) in met.iter_mut().zip([&first, &last]) {
                *met = *met || !clear_of_face(body, f, end, budget, stop)?;
            }
        }
        let mid = core.piece.at(0.5 * core.length);
        let Some(PointClass::In(r)) = asked(classify_point(body, mid, budget, stop))? else {
            return Ok(None);
        };
        if !body.region(r).is_some_and(scx_brep::Region::is_solid) {
            return Ok(None);
        }
        let at_end = |met: bool| if met { run + inset } else { 0.0 };
        Ok(Some(met.into_iter().map(at_end).sum()))
    }
}

/// The piece of a line asked about, and the reach round it.
struct Tube {
    piece: LinePiece,
    dir: Vec3,
    length: f64,
    /// How far the lens stands from the line at most.
    width: f64,
    /// How far past the piece's ends a thing must stand to be past them: over the rounding of
    /// a height along the line.
    slack: f64,
}

impl Tube {
    /// Whether all between `low` and `high` along the line, give or take `off`, is past one of
    /// the piece's ends.
    fn past(&self, low: f64, high: f64, off: f64) -> bool {
        high <= -(self.slack + off) || low >= self.length + self.slack + off
    }

    /// Whether the box is past the piece's ends or farther than `near` from it.
    fn clear_of(&self, b: Option<Extent3d>, near: f64) -> bool {
        let [p, q] = self.piece.ends();
        let Some((b, own)) = b.zip(Extent3d::spanning(p, q).and_then(|x| x.expanded(near))) else {
            return false;
        };
        let [low, high] = b.span_along(p, self.dir);
        b.are_disjoint(&own, 0.0) || self.past(low, high, 0.0)
    }

    /// Whether all the plane `on` lies in stands farther than `near` from the piece.
    fn beside(&self, on: &Frame, near: f64) -> bool {
        let n = on.z().as_vec();
        let [a, b] = self.piece.ends().map(|p| {
            let v = p - on.origin();
            (n.dot(v), gamma(16) * v.length())
        });
        a.0 * b.0 > 0.0 && (a.0.abs() - a.1).min(b.0.abs() - b.1) > near
    }

    /// Whether the edge is proved past the piece's ends or farther than `near` from it.
    fn clear_of_edge(&self, e: Edge<'_>, near: f64) -> bool {
        // The boundary may stand off the edge's curve by its record.
        let off = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
        let near = near + off;
        if self.clear_of(e.bounding_box(), near) {
            return true;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let from = self.piece.ends()[0];
        match curve {
            Curve::Line(_) => {
                let ends = [interval.min(), interval.max()].map(|t| curve.point(t) - from);
                let [s, t] = ends.map(|v| v.dot(self.dir));
                if self.past(s.min(t), s.max(t), off) {
                    return true;
                }
                // The part between the piece's ends, seen along the line: a segment.
                let [p, q] = ends.map(|v| v - self.dir * v.dot(self.dir));
                let part = |x: f64| {
                    let x = x.clamp(0.0, self.length);
                    let w = if t == s { 0.0 } else { (x - s) / (t - s) };
                    p + (q - p) * w.clamp(0.0, 1.0)
                };
                let (p, q) = if t == s { (p, q) } else { (part(s), part(t)) };
                distance_to_segment(Point3::ORIGIN, p.to_point(), q.to_point()) > near
            }
            Curve::Ellipse(c) => self.beside(c.frame(), near),
            Curve::Circle(c) => {
                let z = c.frame().z().as_vec();
                let v = c.frame().origin() - from;
                let (r, tilt) = (c.radius().mm(), z.cross(self.dir).length());
                let at = v.dot(self.dir);
                let side = (v - self.dir * at).length();
                // A circle square to the line: at one height, or its rim off the line.
                self.beside(c.frame(), near)
                    || self.past(at - r * tilt, at + r * tilt, off)
                    || (r * tilt <= self.slack && (side - r).abs() > near + 2.0 * self.slack)
            }
            _ => false,
        }
    }
}

/// Whether `f` is proved clear of the tube ([`Lens::open`]).
fn clear_of_face(
    body: &Brep,
    f: Face<'_>,
    tube: &Tube,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let w = tube.width;
    if tube.clear_of(f.bounding_box(), w) {
        return Ok(true);
    }
    let [p, q] = tube.piece.ends();
    // How far the surface stands from the part's points, least and greatest, signed.
    let [least, most] = match f.surface() {
        Surface::Plane(plane) => {
            let (o, n) = (plane.frame().origin(), plane.frame().z().as_vec());
            let (a, b) = (n.dot(p - o), n.dot(q - o));
            let (cos, sin) = (n.dot(tube.dir), n.cross(tube.dir).length());
            // Where a plane across the line meets it, and how far along it runs over the width:
            // the more the nearer it is to parallel, with the readings' rounding.
            let off = gamma(16) * ((p - o).length() + (q - o).length() + w);
            let (at, run) = (-a / cos, (w * sin + off) / cos.abs());
            if (at + run).is_finite() && tube.past(at - run, at + run, 0.0) {
                return Ok(true);
            }
            [a.min(b) - off, a.max(b) + off]
        }
        Surface::Cylinder(c) => {
            let (o, z, r) = (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
            let [a, b] = [p, q].map(|x| {
                let v = x - o;
                v - z * v.dot(z)
            });
            // A rod no wider than the tube is no wall along it.
            if r <= 8.0 * w {
                return Ok(false);
            }
            let near = distance_to_segment(Point3::ORIGIN, a.to_point(), b.to_point());
            [near - r, a.length().max(b.length()) - r]
        }
        _ => return Ok(false),
    };
    if least > w || most < -w {
        return Ok(true);
    }
    if least < -2.0 * w || most > 2.0 * w {
        return Ok(false);
    }
    if !f.uses().all(|u| tube.clear_of_edge(u.edge(), 4.0 * w)) {
        return Ok(false);
    }
    let mid = tube.piece.at(0.5 * tube.length);
    let foot = asked(face_uv(body, f.id(), mid, budget, stop))?;
    Ok(foot.is_some_and(|x| x.side == Some(UvSide::Outside)))
}

/// A query's answer, `None` where it cannot say.
pub(crate) fn asked<T>(x: Result<T, BodyqError>) -> Result<Option<T>, BooleanError> {
    match x {
        Ok(x) => Ok(Some(x)),
        Err(BodyqError::Exhausted { limit }) => Err(BooleanError::Exhausted { limit }),
        Err(BodyqError::Cancelled) => Err(BooleanError::Cancelled),
        Err(_) => Ok(None),
    }
}

#[cfg(test)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made;

    use super::*;
    use crate::boolean::{BooleanOp, boolean};

    fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
        let doc = Document::default();
        boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn rod(x: f64, z: f64, h: f64) -> Brep {
        let on = Frame::new(
            Point3::new(x, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let [r, h] = [5.0, h].map(Length::from_mm);
        made::cylinder(&on, r, h, &Document::default())
            .unwrap()
            .body
    }

    fn stops(body: &Brep, piece: &LinePiece) -> bool {
        let zone = body.resolution().zone().mm();
        let lens = Lens::of(&body.removed()[0], piece, zone);
        lens.stops(body, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    }

    /// PF6251: two rods 5e-6 into each other, one from 0 to 20, the other past it at both ends:
    /// their neck ends with the shorter rod. A piece that stops short of an end does not, for
    /// both walls run on there, as past a split on one generator.
    #[test]
    fn a_neck_ends_only_where_a_wall_does() {
        let pair = run(
            &rod(0.0, 0.0, 20.0),
            &rod(10.0 - 5e-6, -10.0, 40.0),
            BooleanOp::Union,
        );
        let piece = pair.removed_on(0).unwrap();
        assert!((piece.length() - 20.0).abs() < 1e-9);
        assert!(stops(&pair, &piece));
        for [low, high] in [[0.0, 10.0], [10.0, 20.0], [5.0, 15.0]] {
            let part = LinePiece::new([piece.at(low), piece.at(high)]).unwrap();
            assert!(!stops(&pair, &part), "{low} to {high}");
        }
    }

    /// PF6251: a rod's cap slanted against the neck: the neck runs on under it by its width over
    /// the slope. At 45 degrees that is within the run allowed for; at 5 it is not, and nothing
    /// says where the neck ends.
    #[test]
    fn a_neck_under_a_cap_all_but_along_it_is_not_known_to_end() {
        for (deg, ends) in [(45.0_f64, true), (5.0, false)] {
            let (sin, cos) = scx_num::fmath::sin_cos(deg.to_radians());
            // The half space over the plane through (5, 0, 20), at that angle to the z axis.
            let on = Frame::new(
                Point3::new(5.0 - 200.0 * sin, -200.0, 20.0 + 200.0 * cos),
                Vec3::new(cos, 0.0, sin),
                Vec3::new(sin, 0.0, -cos),
            )
            .unwrap();
            let size = [400.0; 3].map(Length::from_mm);
            let over = made::block(&on, size, &Document::default()).unwrap().body;
            let slanted = run(&rod(0.0, 0.0, 40.0), &over, BooleanOp::Subtract);
            let pair = run(&slanted, &rod(10.0 - 5e-6, -10.0, 60.0), BooleanOp::Union);
            let piece = pair.removed_on(0).unwrap();
            assert_eq!(stops(&pair, &piece), ends, "{deg}");
        }
    }

    /// PF6251: a neck scaled with its body is as wide as it then stands. Two rods 5e-6 into each
    /// other, scaled: a block along the line, past both its ends, that covers the width the
    /// figures gave before the scale and not the lens (its half-chord is `s sqrt(r d)`) does not
    /// hold the neck; one past the lens does.
    #[test]
    fn a_scaled_neck_is_not_held_by_what_held_its_width_before() {
        let depth = 5e-6;
        let pair = run(
            &rod(0.0, 0.0, 20.0),
            &rod(10.0 - depth, 0.0, 20.0),
            BooleanOp::Union,
        );
        let doc = Document::default();
        for s in [2.0, 2000.0] {
            let up = scx_num::math::Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), s);
            let mut d = pair.edit();
            d.transform(&up.unwrap(), &doc).unwrap();
            let scaled = d.finish(&doc).unwrap().0;
            let piece = scaled.removed_on(0).unwrap();
            let zone = scaled.resolution().zone().mm();
            let chord = s * (5.0 * depth).sqrt();
            let filler = |half: f64| {
                let on = Frame::new(
                    Point3::new(2.0 * s, -half, -s),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                );
                let size = [6.0 * s, 2.0 * half, 22.0 * s].map(Length::from_mm);
                made::block(&on.unwrap(), size, &doc).unwrap().body
            };
            let open = |body: &Brep, half: f64| {
                Lens::of(&body.removed()[0], &piece, zone)
                    .open(&filler(half), &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
            };
            assert_eq!(open(&pair, 0.8 * chord), Some(0.0), "{s}: the old figures");
            assert_eq!(open(&scaled, 0.8 * chord), None, "{s}");
            assert_eq!(open(&scaled, 2.0 * s), Some(0.0), "{s}");
        }
    }
}
