// Written for solidcorex. Apache-2.0.
//! The flat faces a closure's new rail may eat into (row `PF11984`): a hole that widens or an
//! outline that shrinks, so that the rail may run into the face's other loops, or out over them (a
//! boss's chamfer run down past the sides of the plate it stands on).
//!
//! [`eats_flat`] marks such a face while the closure is planned, unless the new rail is shown to
//! leave it more than it had. The region a marked face bounds is read once the body is made
//! ([`bounds_region`]): the heal stands only where that is shown to be one, and an outline that
//! cannot be read is told from one whose loops cross ([`Bounds`]).

use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Drawn, PlanarError, Region};
use scx_surface::Surface;

use super::{Bound, Plan, exact, pay};
use crate::error::{LocalDefect, LocalError};
use crate::loops::{flat_net, paid_region_loops, plane_frame};
use crate::replace::{Work, absent};

/// What a flat face's loops are shown to be ([`bounds_region`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Bounds {
    /// They bound a region.
    Region,
    /// Two of them cross, or come within the resolution of each other, or one lies outside
    /// another.
    Crossed,
    /// Not decided: the face is no flat one, an edge is of a kind the reading does not take, or
    /// the plane's own check does not settle it.
    Unread,
}

/// What the loops of face `f` of `made`, a plane's or a flat net's, are shown to bound: its edges are
/// lines, conics and NURBS edges that are straight, quadratic, or polynomial of a degree a plane
/// segment holds ([`crate::loops::plane_region_loops`]: a recorded body's straight edges are often
/// such curves).
///
/// Paid on the deletion's grant before each loop, use and block of a spline, then for every piece
/// the region is made of; the stop is asked again when that is done.
///
/// # Errors
///
/// The stop and the budget.
pub(super) fn bounds_region(
    work: &mut Work<'_, '_>,
    made: &Brep,
    f: FaceId,
) -> Result<Bounds, LocalError> {
    let tol = made.resolution().xsect().mm();
    let Some(face) = made.face(f) else {
        return Ok(Bounds::Unread);
    };
    let read = paid_region_loops(face, tol, &mut |units| pay(work, units))?;
    let frame = plane_frame(face).copied();
    let frame = frame.or_else(|| flat_net(face.surface(), tol));
    let (Some(mut loops), Some(frame)) = (read.filter(|l| !l.is_empty()), frame) else {
        return Ok(Bounds::Unread);
    };
    // perf: the region finds its contacts in one call that has no stop of its own
    for lp in &loops {
        pay(work, lp.len())?;
    }
    let outer = loops.remove(0);
    judged(work, || {
        let drawn = Region::drawn(outer, loops, made.resolution())?;
        drawn
            .region()
            .stands_in(core::slice::from_ref(&frame), 0.0)?;
        Ok(drawn)
    })
}

/// What `region` says of the loops it was made of, the stop asked before it is taken: one set while
/// the region was made ends the deletion, whatever came of it.
pub(super) fn judged(
    work: &Work<'_, '_>,
    region: impl FnOnce() -> Result<Drawn, PlanarError>,
) -> Result<Bounds, LocalError> {
    let made = region();
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(match made {
        // A loop that passes a point twice is held in lobes: here it touches itself.
        Ok(d) if d.lobes().is_empty() && d.region().pinches().is_empty() => Bounds::Region,
        Ok(_)
        | Err(
            PlanarError::Crossing { .. }
            | PlanarError::Touching { .. }
            | PlanarError::HoleOutside { .. }
            | PlanarError::HoleInHole { .. },
        ) => Bounds::Crossed,
        Err(_) => Bounds::Unread,
    })
}

/// Marks the flat face of the rail `b`, `rest` for [`bounds_region`] ([`Plan::rings`]) unless the
/// new rail `curve` is shown to leave it more than it had ([`leaves_more`]).
///
/// The rail is one whole curve, in however many arcs: where a vertex cuts it says nothing of the
/// face.
pub(super) fn eats_flat(
    work: &mut Work<'_, '_>,
    (b, rest): (&Bound, &[Bound]),
    curve: &Curve,
    plan: &mut Plan,
) -> Result<(), LocalError> {
    let body = work.body;
    let face = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
    let flat = match face.surface() {
        Surface::Plane(plane) => plane.frame(),
        // A flat net's normal says nothing of its loops' sense here.
        s @ Surface::Nurbs(net) => {
            pay(work, net.points().points().len())?;
            if flat_net(s, work.tol).is_some() {
                plan.rings.insert(b.face);
            }
            return Ok(());
        }
        _ => return Ok(()),
    };
    let mut old: Option<(&Curve, Sense)> = None;
    for x in std::iter::once(b).chain(rest) {
        pay(work, 1)?;
        let rail = face
            .record()
            .loops
            .get(x.lp)
            .and_then(|l| l.uses.get(x.pos))
            .ok_or(LocalDefect::Boundary)?;
        let edge = body
            .edge(rail.edge)
            .ok_or_else(|| absent(rail.edge.into()))?;
        // One curve and one way round to the last bit: arcs of two that are only near each other
        // bound neither's disc. No other kind is shown clear, so no spline's record is compared.
        let one = match edge.shape() {
            EdgeShape::Curve {
                curve: curve @ (Curve::Circle(_) | Curve::Ellipse(_)),
                ..
            } => Some((curve, rail.sense)),
            _ => None,
        };
        if one.is_none() || old.is_some_and(|o| Some(o) != one) {
            plan.rings.insert(b.face);
            return Ok(());
        }
        old = one;
    }
    if let Curve::Nurbs(n) = curve {
        pay(work, n.points().len())?;
    }
    if !old.is_some_and(|o| leaves_more(flat, o, curve)) {
        plan.rings.insert(b.face);
    }
    Ok(())
}

/// Whether the rail `new`, in the place of the whole curve `old` that a face on the plane of `flat`
/// runs along in `sense`, is shown to leave the face more than it had: within the hole `old` closes,
/// or round the outline it is. It is the outline where it runs the way the plane's frame turns.
///
/// Shown for a circle or an ellipse in the place of another, and for a polynomial spline whose poles
/// lie in the hole; in intervals, so `false` is also said where rounding leaves it open.
fn leaves_more(flat: &Frame, (old, sense): (&Curve, Sense), new: &Curve) -> bool {
    let Some((old, turn)) = Oval::of(old, flat) else {
        return false;
    };
    let turn = turn * Ivl::from(sense.sign());
    let (outline, hole) = (turn.lo > 0.0, turn.hi < 0.0);
    match (new, Oval::of(new, flat)) {
        (_, Some((new, _))) => (outline && old.within(&new)) || (hole && new.within(&old)),
        (Curve::Nurbs(n), None) => {
            hole && !n.is_rational()
                && n.points()
                    .iter()
                    .all(|p| old.holds(seen(flat, Point3::new(p[0], p[1], p[2]))))
        }
        _ => false,
    }
}

/// A vector in the plane, in intervals.
type Flat = [Ivl; 2];

/// `p` in the coordinates of the plane frame `flat`.
fn seen(flat: &Frame, p: Point3) -> Flat {
    let o = flat.origin();
    let d = Vec3::new(
        Ivl::difference(p.x, o.x),
        Ivl::difference(p.y, o.y),
        Ivl::difference(p.z, o.z),
    );
    along(flat, d)
}

/// The part of `v` along each axis of the plane frame `flat`.
fn along(flat: &Frame, v: Vec3<Ivl>) -> Flat {
    [flat.x(), flat.y()].map(|axis| v.dot(exact(axis.as_vec())))
}

/// `sqrt(x^2 + y^2)`.
fn length([x, y]: Flat) -> Ivl {
    (x.square() + y.square()).sqrt()
}

/// A whole circle or ellipse seen in a plane's coordinates: the points `centre + cos t a + sin t b`.
#[derive(Clone, Copy, Debug)]
struct Oval {
    centre: Flat,
    a: Flat,
    b: Flat,
}

impl Oval {
    /// The oval `curve` is, seen in `flat`, with a number of the sign it turns by there. `None` for any
    /// other curve.
    fn of(curve: &Curve, flat: &Frame) -> Option<(Self, Ivl)> {
        let (f, sense, [a, b]) = match curve {
            Curve::Circle(c) => (c.frame(), c.sense(), [c.radius().mm(); 2]),
            Curve::Ellipse(c) => (c.frame(), c.sense(), [c.semi_x().mm(), c.semi_y().mm()]),
            _ => return None,
        };
        let axis = |v: Vec3, by: f64| along(flat, exact(v)).map(|x| x * Ivl::from(by));
        let oval = Self {
            centre: seen(flat, f.origin()),
            a: axis(f.x().as_vec(), a),
            b: axis(f.y().as_vec(), b),
        };
        Some((oval, oval.area() * Ivl::from(sense.sign())))
    }

    /// The signed area `a` and `b` span.
    fn area(&self) -> Ivl {
        self.a[0] * self.b[1] - self.a[1] * self.b[0]
    }

    /// `v` in units of `a` and `b`: the oval itself is the unit circle there.
    fn units(&self, [x, y]: Flat) -> Flat {
        let area = self.area();
        [
            (x * self.b[1] - y * self.b[0]) / area,
            (y * self.a[0] - x * self.a[1]) / area,
        ]
    }

    /// Whether the oval's disc is shown to hold the point `p`.
    fn holds(&self, p: Flat) -> bool {
        let d = [p[0] - self.centre[0], p[1] - self.centre[1]];
        length(self.units(d)).hi <= 1.0
    }

    /// Whether this one's disc is shown to lie within `o`'s: how far from `o`'s centre a point of it
    /// gets at the most, `o` itself one away, is the centres' distance and the greatest stretch of the
    /// map of the unit circle, `[p q; r s]`. The stretch is half the sum of two lengths, which keeps
    /// what is past 1 where the squares' own sum would round it off.
    fn within(&self, o: &Self) -> bool {
        let off = [self.centre[0] - o.centre[0], self.centre[1] - o.centre[1]];
        let ([p, r], [q, s]) = (o.units(self.a), o.units(self.b));
        let stretch = (length([p + s, r - q]) + length([p - s, r + q])) * Ivl::from(0.5);
        (length(o.units(off)) + stretch).hi <= 1.0
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_curve::{Circle, Ellipse};
    use scx_num::fmath;
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// A circle or an ellipse of semi-axes `a` and `b` about `(x, 0)` in a frame turned by `turn`,
    /// `out` from the origin.
    fn oval([a, b]: [f64; 2], x: f64, turn: f64, out: f64) -> Curve {
        let at = Point3::new(out + x, out, out);
        let away = Vec3::X * fmath::cos(turn) + Vec3::Y * fmath::sin(turn);
        let f = Frame::new(at, Vec3::Z, away).unwrap();
        let mm = Length::from_mm;
        if a == b {
            Curve::Circle(Circle::new(f, mm(a), Sense::Forward).unwrap())
        } else {
            Curve::Ellipse(Ellipse::new(f, mm(a), mm(b), Sense::Forward).unwrap())
        }
    }

    fn plane(out: f64) -> Frame {
        Frame::new(Point3::new(out, out, out), Vec3::Z, Vec3::X).unwrap()
    }

    /// `inner` is shown to lie in `outer`: as the new rail of the hole `outer`, and as the old outline
    /// under the new one `outer`, alike.
    fn inside(inner: &Curve, outer: &Curve, out: f64) -> bool {
        let hole = leaves_more(&plane(out), (outer, Sense::Reversed), inner);
        let outline = leaves_more(&plane(out), (inner, Sense::Forward), outer);
        assert_eq!(hole, outline, "{inner:?} {outer:?}");
        hole
    }

    /// An ellipse whose long tip is past the circle by far less than its size is never said to lie in
    /// it, however little that is; nor the circle in the ellipse, whose short tip is as far within.
    #[test]
    fn a_tip_past_the_rim_by_a_last_bit_is_never_within() {
        for turn in [0.0, 0.7] {
            for out in [0.0, 1e5] {
                for k in [5, 13, 15, 20, 30, 38] {
                    let (r, d) = (8192.0, fmath::powi(0.5, k));
                    let circle = oval([r, r], 0.0, turn, out);
                    let ellipse = oval([r + d, r - d], 0.0, turn, out);
                    assert!(!inside(&ellipse, &circle, out), "{turn} {out} {k}");
                    assert!(!inside(&circle, &ellipse, out), "{turn} {out} {k}");
                    // The same circle but off its middle.
                    let off = oval([r, r], d, turn, out);
                    assert!(!inside(&off, &circle, out) && !inside(&circle, &off, out));
                }
            }
        }
        // One curve is not shown to lie in itself: the flat is read.
        let c = oval([3.0, 2.0], 0.0, 0.3, 0.0);
        assert!(!inside(&c, &c, 0.0));
    }

    /// Rails that do leave more material are shown to, down to a gap a last bit cannot hide.
    #[test]
    fn a_rail_with_room_is_within() {
        for turn in [0.0, 0.7] {
            for out in [0.0, 1e5] {
                for d in [1e-3, 1.0] {
                    let circle = oval([10.0; 2], 0.0, 0.0, out);
                    let ellipse = oval([10.0 - d, 7.0], 0.0, turn, out);
                    assert!(inside(&ellipse, &circle, out), "{turn} {out} {d}");
                    assert!(!inside(&circle, &ellipse, out), "{turn} {out} {d}");
                    let long = oval([20.0, 10.0 + d], 0.0, turn, out);
                    assert!(inside(&circle, &long, out), "{turn} {out} {d}");
                    let off = oval([10.0 - 2.0 * d; 2], d, turn, out);
                    assert!(inside(&off, &circle, out), "{turn} {out} {d}");
                }
            }
        }
    }

    /// A spline is within a hole where its poles are, the rim's own points left open; an outline it
    /// takes the place of is always read, and so is one of weights.
    #[test]
    fn a_spline_is_within_the_hole_that_holds_its_poles() {
        let hole = oval([8192.0; 2], 0.0, 0.0, 0.0);
        let square = |r: f64, weights: Option<Vec<f64>>| {
            let at = [[r, 0.0], [0.0, r], [-r, 0.0], [0.0, -r], [r, 0.0]];
            let points = at.map(|[x, y]| [x, y, 0.0]).to_vec();
            let knots = vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0];
            let knots = KnotVector::new(1, knots).unwrap();
            Curve::Nurbs(NurbsCurve::new(knots, points, weights).unwrap().into())
        };
        let says = |new: &Curve, sense| leaves_more(&plane(0.0), (&hole, sense), new);
        assert!(says(&square(8191.0, None), Sense::Reversed));
        assert!(!says(&square(8191.0, None), Sense::Forward));
        let weights = vec![1.0, 2.0, 1.0, 2.0, 1.0];
        assert!(!says(&square(8191.0, Some(weights)), Sense::Reversed));
        for k in [5, 20, 38] {
            let r = 8192.0 + fmath::powi(0.5, k);
            assert!(!says(&square(r, None), Sense::Reversed), "{k}");
        }
    }
}
