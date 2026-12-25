// Written for solidcorex. Apache-2.0.
//! The apple and the lemon of one spindle torus ([`scx_surface::SpindlePart`]): the tube's
//! two closed parts, which meet only at the torus's two apexes on its axis. The pin builds
//! both as `Torus` and reads the pair as one torus whose tube ranges touch at their ends
//! (`coaxial`'s overlap of no width); here each is the procedural revolution of its arc
//! (scx-make's revolve, PF1067), so the pair is read from the two revolutions' circles.
//!
//! A plane through the axis of one part ([`plane`]) cuts it along meridians: the pin's
//! `Torus` gives the torus's two meridian circles there, and so does the part read as its
//! spindle torus (PF1529).
//!
//! A cylinder that carries one end meridian of a part straight on ([`end_cylinder`]: its axis
//! square to the meridian's plane through the circle's centre, of the tube's radius, ending
//! on the plane away from the part, as a straight leg on a bend) meets the part along that
//! meridian alone, tangent (PF1551).
//!
//! Two parts on one axis ([`coaxial_parts`]) meet in circles about it, where their tubes' circles
//! meet in the half-plane, as two tori do (PF8463).
//!
//! A ring torus of the tube's radius that carries one end meridian of a part on round a
//! parallel axis in that meridian's plane ([`end_torus`]: the next arc of a path after a bend
//! tighter than its section, or the arc before one) meets the part along that meridian alone,
//! tangent, by the same argument (PF3147).

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::{Closed, Definition, Plane, Surface};

use super::Contact::Transversal;
use super::clip::{Axes, Clip, Part, Raw, Shape, Side, Spindle};
use super::coaxial::{Depth, Form, Meet, Revolution, circles, line_circle};
use super::section::{Found, Order, clipped};
use super::{Contact, Intersection, IntersectionPoint};

/// The least sine of the angle between the apple's and the lemon's generators at an apex
/// (`2 h R / r^2`, `h` the apex's height): past it the two surfaces stand apart by more
/// than the tolerance everywhere further than twice the tolerance from the apexes, and the
/// apex stands for the touch.
const APART: f64 = 0.5;

/// `a` over `ae` and `b` over `be` when they are the apple and the lemon of one spindle
/// torus within `tol`: the apexes in both extents, each a `Tangent` point ([`Intersection::Empty`]
/// where neither is). `None` for any other pair, one torus's same part twice (a coincident
/// overlap), or apexes whose generators meet at too fine an angle ([`APART`]).
pub(super) fn parts(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let (ta, tb) = (Tube::of(a, ae, tol)?, Tube::of(b, be, tol)?);
    if ta.apple == tb.apple {
        return None;
    }
    let (big, small) = (ta.big, ta.small);
    let same = (ta.o - tb.o).length()
        + ta.z.cross(tb.z).length() * (big + small)
        + (tb.big - big).abs()
        + (tb.small - small).abs();
    if same > tol {
        return None;
    }
    let h = (small * small - big * big).sqrt();
    if 2.0 * h * big < APART * small * small {
        return None;
    }
    let reaches = |s: &Surface, e: &Extent2d, p: Point3| {
        let u = 0.5 * (e.x_min() + e.x_max());
        [e.y_min(), e.y_max()]
            .into_iter()
            .any(|v| (s.point(Point2::new(u, v)) - p).length() <= tol)
    };
    let points = [1.0, -1.0]
        .into_iter()
        .map(|side| ta.o + ta.z * (side * h))
        .filter(|&p| reaches(a, ae, p) && reaches(b, be, p))
        .map(|point| IntersectionPoint {
            point,
            contact: Contact::Tangent,
            narrow: false,
        })
        .collect();
    Some(Intersection::pieces(Vec::new(), points))
}

/// A procedural revolution of a circle that crosses its axis, read as a part of a spindle
/// torus within `tol` ([`scx_surface::Revolution::spindle_within`]: the circle's plane holds
/// the axis within it, as the pin's revolve snaps such a circle to its `Torus`).
struct Tube {
    /// The torus's frame ([`scx_surface::SpindleView::frame`]).
    frame: Frame,
    /// The torus's centre on the axis, level with the circle's centre, and the axis.
    o: Point3,
    z: Vec3,
    /// `R` and `r`, `0 < R < r`.
    big: f64,
    small: f64,
    /// How far the surface may stand from the torus ([`scx_surface::SpindleView::miss`]).
    miss: f64,
    /// Whether the extent's middle is on the apple: the part whose tube centre is on its
    /// side of the axis (else the lemon, whose tube centre is across it).
    apple: bool,
}

impl Tube {
    fn of(s: &Surface, e: &Extent2d, tol: f64) -> Option<Self> {
        let Surface::Procedural(p) = s else {
            return None;
        };
        let Definition::Revolution(r) = p.definition() else {
            return None;
        };
        let v = r.spindle_within(tol)?;
        let (big, small) = (v.major().mm(), v.minor().mm());
        let (o, z) = (v.frame().origin(), v.frame().z().as_vec());
        // The extent's middle, in its meridian half-plane: on the apple it is `r` from the
        // tube centre `R` out along the half-plane, on the lemon from the one `R` back; the
        // two hold together only on the axis (the apexes).
        let q = s.point(e.mid()) - o;
        let h = q.dot(z);
        let rho = (q - z * h).length();
        let (off_apple, off_lemon) = (
            (fmath::hypot(rho - big, h) - small).abs(),
            (fmath::hypot(rho + big, h) - small).abs(),
        );
        let apple = off_apple <= tol && off_lemon > tol;
        let lemon = off_lemon <= tol && off_apple > tol;
        (apple || lemon).then_some(Self {
            frame: *v.frame(),
            o,
            z,
            big,
            small,
            miss: v.miss().mm(),
            apple,
        })
    }
}

/// `s` over `se` cut by `plane` over `pe`, when `s` is one part of a spindle torus within
/// `tol` (a procedural revolution read as [`Tube`] reads it) and the plane holds the torus's
/// axis within `tol` over the tube's height: the torus's two meridian circles in the plane,
/// centred `R` either way from the axis along it and of radius `r`. Each circle is the
/// apple's on its centre's side of the axis and the lemon's across it; the part's arcs are
/// kept, clipped to both extents (the pin reads such a revolve as its `Torus`, whose plane
/// section through the axis is these meridians). The circles lie in the plane through the
/// torus's axis, within `tol` of `plane`.
///
/// `None` for any other surface, a generator reaching across the axis, or a plane leaning
/// off the axis.
pub(super) fn plane(
    s: &Surface,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Closed<Intersection>> {
    let tube = Tube::of(s, se, tol)?;
    let axes = Axes::new(&tube.frame, Sense::Forward);
    let n = *plane.frame().z();
    let [nx, ny, nz] = axes.local_vec(n);
    let lean = fmath::hypot(nx, ny);
    let d = n.dot(plane.frame().origin() - axes.o);
    // Through the axis: off it by `d` at the torus's centre and by `nz` per unit up it, over
    // the tube's half height `r` (the apexes are nearer the centre).
    if lean == 0.0 || d.abs() + nz.abs() * tube.small > tol {
        return None;
    }
    let part = part_over(s, se, &tube, tol)?;
    let flat = Part::plane(plane, pe);
    let clip = match order {
        Order::PlaneSecond => Clip::new(Part::spindle(part), flat, tol),
        Order::PlaneFirst => Clip::new(flat, Part::spindle(part), tol),
    };
    let mut found = Found::default();
    let along = axes.vec([-ny / lean, nx / lean, 0.0]);
    for side in [1.0, -1.0] {
        found.raws.push(meridian(&part, along * side, Transversal));
    }
    Some(apexes_once(clipped(&clip, found, tol), &part, tol))
}

/// `a` over `ae` against `b` over `be`, when one is a part of a spindle torus within `tol`
/// (a procedural revolution read as [`Tube`] reads it) and the other a cylinder carrying one
/// end meridian of the part's extent straight on (row PF1551, brep-bench's elbow tighter than
/// its tube): the cylinder's axis square to that meridian's plane through the meridian
/// circle's centre, its radius the tube's, and its extent ending on the plane on the side
/// away from the part. The two meet along that end meridian, tangent, and nowhere else.
///
/// The part turns at most half a turn about its axis from the end, so it lies on one side of
/// the end meridian's plane, touching it only along that meridian (a point `rho` from the
/// axis at an angle `phi` past the end stands `rho sin phi` off it). The cylinder's extent
/// lies on the other side, touching the plane only along its end circle, which is the
/// meridian circle. So the pair meets only where both touch the plane: the meridian arc, as
/// far as both extents reach. Both normals lie in the plane along it, square to the circle,
/// so the contact is tangent there. Decided up front from the shapes, before any solve.
///
/// `None` for any other pair, a part turning more than half a turn, or a cylinder reaching
/// across the plane or not up to it.
pub(super) fn end_cylinder(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (spindle_first, s, se, c, cs, ce) = match (a, b) {
        (Surface::Procedural(_), Surface::Cylinder(c)) => (true, a, ae, c, b, be),
        (Surface::Cylinder(c), Surface::Procedural(_)) => (false, b, be, c, a, ae),
        _ => return None,
    };
    let tube = Tube::of(s, se, tol)?;
    let part = part_over(s, se, &tube, tol)?;
    let [a0, a1] = part.u;
    if a1 - a0 > PI {
        return None;
    }
    let axes = part.axes;
    let (big, small) = (part.big, part.small);
    let z = c.frame().z().as_vec();
    let base = c.frame().origin();
    // The cylinder extent's heights along its axis, read at its middle `u` (a height side is
    // square to the axis).
    let um = 0.5 * (ce.x_min() + ce.x_max());
    let [h0, h1] = [ce.y_min(), ce.y_max()].map(|v| (cs.point(Point2::new(um, v)) - base).dot(z));
    let (lo, hi) = (h0.min(h1), h0.max(h1));
    for (alpha, toward) in [(a0, 1.0), (a1, -1.0)] {
        let (sn, cs_) = fmath::sin_cos(alpha);
        // The end meridian's half-plane and the way the part turns from it.
        let radial = axes.vec([cs_, sn, 0.0]);
        let inward = axes.vec([-sn, cs_, 0.0]) * toward;
        // The meridian circle's centre: `R` out along the half-plane on the apple, `R` back
        // across the axis on the lemon.
        let out = if part.lemon { -radial } else { radial };
        let m = axes.o + out * big;
        let w = m - base;
        let h = w.dot(z);
        let off = (w - z * h).length();
        // The cylinder's tilt off the plane's normal, carried over its reach from the plane.
        let tilt = z.cross(inward).length() * (small + (hi - lo));
        if tilt + off + (c.radius().mm() - small).abs() > tol {
            continue;
        }
        // Away from the part: the cylinder's extent starts on the plane and runs against
        // `inward`.
        let ends_on_plane = if z.dot(inward) < 0.0 {
            (lo - h).abs() <= tol
        } else {
            (hi - h).abs() <= tol
        };
        if !ends_on_plane {
            return None;
        }
        let cylinder = Part::of(cs, ce)?;
        let clip = if spindle_first {
            Clip::new(Part::spindle(part), cylinder, tol)
        } else {
            Clip::new(cylinder, Part::spindle(part), tol)
        };
        let mut found = Found::default();
        found.raws.push(meridian(&part, out, Contact::Tangent));
        return Some(apexes_once(clipped(&clip, found, tol), &part, tol));
    }
    None
}

/// `a` over `ae` against `b` over `be`, when one is a part of a spindle torus within `tol`
/// (a procedural revolution read as [`Tube`] reads it) and the other a ring torus carrying
/// one end meridian of the part's extent on (row PF3147, SolidCraft's motion sweep: the arc
/// after a bend tighter than its section): its axis parallel to the part's and in that
/// meridian's plane, its centre circle through the meridian circle's centre, its tube radius
/// the part's, and its extent starting on the plane on the side away from the part. The two
/// meet along that end meridian, tangent, and nowhere else.
///
/// As in [`end_cylinder`], the part turns less than half a turn from the end, so it lies on
/// one side of the meridian's plane, touching it only along that meridian. The ring torus
/// turns less than half a turn about its own axis, which lies in the plane, from the plane:
/// each of its points stands `rho sin phi` off the plane, `rho >= R - r > 0`, on the other
/// side, touching it only along its start meridian, which is the part's meridian circle. So
/// the pair meets only where both touch the plane: the meridian arc, as far as both extents
/// reach. Both normals lie in the plane along it, square to the circle, so the contact is
/// tangent there. Decided up front from the shapes, before any solve.
///
/// The lemon part of such a bend (the lens past the axis) turns the other way, onto the
/// torus's side of the plane, and the torus starts with the whole section there, lens and
/// all. Take the plane as `y = 0`, the section's centre at the origin, the bend's axis at
/// `x = d` (`d` the part's `R < r`) and the torus's at `x = c`, `|c| = R'`. A point of the part
/// stands `s` off the bend's axis at angle `phi` from the plane, `(d + s)^2 + z^2 <= r^2`, so
/// its distance from the torus's axis squared is `(R' ± d)^2 ± 2 (R' ± d) s cos phi + s^2`
/// (the sign by the side `c` is on). Between `(R' ± d) - s` and `(R' ± d) + s`, so off the
/// torus's centre circle by at most `d + s <= sqrt(r^2 - z^2)` in-plane, with equality only at
/// `phi = 0`: every point of the part off the plane is inside the torus's section, at a
/// positive angle about its axis below `atan2(y_max, R' - r)` (`y_max` the part's farthest
/// reach off the plane, `(r - d)` times the sine of its turn, capped at a quarter turn), so
/// strictly inside the torus once it turns past that. The surfaces meet only along the lens's
/// meridian (its apexes included), tangent as before. Checked from the shapes as well.
///
/// `None` for any other pair, a part or a torus turning half a turn or more, a torus off the
/// meridian, a horn or spindle torus, or one not starting on the plane or reaching across it.
pub(super) fn end_torus(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (spindle_first, s, se, t, ts, te) = match (a, b) {
        (Surface::Procedural(_), Surface::Torus(t)) => (true, a, ae, t, b, be),
        (Surface::Torus(t), Surface::Procedural(_)) => (false, b, be, t, a, ae),
        _ => return None,
    };
    let tube = Tube::of(s, se, tol)?;
    let part = part_over(s, se, &tube, tol)?;
    let [a0, a1] = part.u;
    if a1 - a0 >= PI {
        return None;
    }
    let axes = part.axes;
    let (big, small) = (part.big, part.small);
    let (tz, to) = (t.frame().z().as_vec(), t.frame().origin());
    let tbig = t.major().mm();
    // a ring torus of the tube's radius on a parallel axis: off it by at most `tol` over the
    // reach of both
    let reach = tbig + 2.0 * small + big;
    if (t.minor().mm() - small).abs() > tol
        || tbig <= small + tol
        || tz.cross(axes.z).length() * reach > tol
    {
        return None;
    }
    for (alpha, toward) in [(a0, 1.0), (a1, -1.0)] {
        let (sn, cs_) = fmath::sin_cos(alpha);
        // The end meridian's half-plane and the way the part turns from it.
        let radial = axes.vec([cs_, sn, 0.0]);
        let inward = axes.vec([-sn, cs_, 0.0]) * toward;
        let out = if part.lemon { -radial } else { radial };
        let m = axes.o + out * big;
        // the meridian circle's centre on the torus's centre circle, the torus's axis in the
        // meridian's plane
        let w = m - to;
        let h = w.dot(tz);
        let rho = (w - tz * h).length();
        if h.abs() > tol || (rho - tbig).abs() > tol || (to - m).dot(inward).abs() > tol {
            continue;
        }
        // away from the part, starting on the plane, less than half a turn; or, past the
        // axis, over the lens and on round far enough to hold it
        let away = super::bend::ring_starts_on(t, te, m, inward, -1.0, tol);
        let holds = part.lemon && super::bend::ring_starts_on(t, te, m, inward, 1.0, tol) && {
            let reach = (small - big)
                * if a1 - a0 >= FRAC_PI_2 {
                    1.0
                } else {
                    fmath::sin(a1 - a0)
                };
            let slack = tol / (tbig + small);
            super::bend::ring_turn(t, te) >= fmath::atan2(reach, tbig - small) + slack
        };
        if !(away || holds) {
            return None;
        }
        let torus = Part::of(ts, te)?;
        let clip = if spindle_first {
            Clip::new(Part::spindle(part), torus, tol)
        } else {
            Clip::new(torus, Part::spindle(part), tol)
        };
        let mut raw = meridian(&part, out, Contact::Tangent);
        super::bend::ring_tube_sides(t, te, m, &mut raw);
        let mut found = Found::default();
        found.raws.push(raw);
        return Some(apexes_once(clipped(&clip, found, tol), &part, tol));
    }
    None
}

/// `a` over `ae` against `b` over `be`, when one is a part of a spindle torus within `tol`
/// (a procedural revolution read as [`Tube`] reads it) and the other a cylinder on the
/// torus's axis (row PF1647, the pin's #15049: a cusp's arc swept round the axis of a
/// cylinder its line sweeps onto). Both are surfaces of revolution about one axis, so they
/// meet in circles about it where their meridians meet in the half-plane `(rho, h)`: the
/// cylinder's line `rho = r` and the part's circle about `(R, 0)` on the apple, `(-R, 0)` on
/// the lemon, of radius `r_t`, met as [`super::coaxial`] meets a line and a circle at the
/// coincidence tolerance (the pin's `revolved_contact_tol`: generators a hair less than
/// tangent touch at one point, the surfaces along one circle). The cylinder is on the axis
/// when moving it there moves no point of its extent by more than `tol` (its offset and tilt
/// over its reach, the snap's slack as in [`super::coaxial`]). Decided up front from the
/// shapes, before any solve.
///
/// `None` for any other pair, a cylinder off the axis, or a meeting between the tolerance
/// and the slack.
// perf: one meridian line-circle per procedural x cylinder pair `end_cylinder` declines
// (PF1647).
pub(super) fn coaxial_cylinder(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (spindle_first, s, se, cs, ce) = match (a, b) {
        (Surface::Procedural(_), Surface::Cylinder(_)) => (true, a, ae, b, be),
        (Surface::Cylinder(_), Surface::Procedural(_)) => (false, b, be, a, ae),
        _ => return None,
    };
    let tube = Tube::of(s, se, tol)?;
    let cylinder = Revolution::of(cs, ce)?;
    let Form::Cylinder { r } = cylinder.form else {
        return None;
    };
    let along = cylinder.axes.z.dot(tube.z);
    if along.abs() < 0.5 {
        return None;
    }
    // The cylinder's snap onto the torus's axis: its offset there and its tilt over its reach.
    let w = cylinder.axes.o - tube.o;
    let off = (w - tube.z * w.dot(tube.z)).length();
    let delta = off + (cylinder.axes.z - tube.z * along.signum()).length() * cylinder.reach;
    if delta > tol {
        return None;
    }
    let part = part_over(s, se, &tube, tol)?;
    let centre = if tube.apple { tube.big } else { -tube.big };
    let Meet::Points(found) = line_circle(
        Point2::new(r, 0.0),
        Vec2::new(0.0, 1.0),
        None,
        Point2::new(centre, 0.0),
        tube.small,
        true,
        tol,
        tol + delta,
    )?
    else {
        return None;
    };
    let raws = parallels(&part.axes, found, tol);
    let cylinder = Part::of(cs, ce)?;
    let clip = if spindle_first {
        Clip::new(Part::spindle(part), cylinder, tol)
    } else {
        Clip::new(cylinder, Part::spindle(part), tol)
    };
    Some(apexes_once(clipped(&clip, raws, tol), &part, tol))
}

/// The circles about `axes`' z through the meridians' meeting points `(rho, h)`: a point on the
/// axis within `tol` is an apex, a touch, which the parts' own clip keeps once.
fn parallels(axes: &Axes, met: Vec<(Point2, Contact)>, tol: f64) -> Found {
    let mut found = Found::default();
    for (q, contact) in met {
        let c = axes.o + axes.z * q.y;
        if q.x <= tol {
            found.touches.push(c);
            continue;
        }
        found.raws.push(Raw::new(
            Shape::Conic {
                c,
                a: axes.x * q.x,
                b: axes.y * q.x,
                circle: true,
            },
            contact,
        ));
    }
    found
}

/// `a` over `ae` against `b` over `be`, when each is a part of a spindle torus within `tol` (a
/// procedural revolution read as [`Tube`] reads it) and the two stand on one axis (row PF8463:
/// two equal spindles, one slid along the axis by a hair). Both are surfaces of revolution about
/// that axis, so they meet in circles about it where their tubes' circles meet in the half-plane
/// `(rho, h)`, the pin's reading of two `Torus`es on one axis: two circles centred `R` out on an
/// apple and `R` back on a lemon, met as [`super::coaxial`] meets two tori (the radical line, a
/// lens a touch only where it is proved thinner than the zone). `b` is on the axis when moving it
/// there moves no point of it by more than `tol`. Decided up front from the shapes.
///
/// The general method cannot settle such a pair: the walls stand within the slide of each other
/// over their whole length.
///
/// Every circle given is within `tol` of both surfaces, all told: its point's distance from the
/// two tubes' circles as computed, how far each surface may stand from its torus
/// ([`Tube::miss`]), and `b`'s move onto the axis.
///
/// `None` for any other pair, parts off one axis or meeting on it, one circle within `tol` (one
/// surface, which [`super::twin`] reads), a meeting between the tolerance and the slack, or one
/// not held to both surfaces within `tol`.
// perf: two generator readings and a meeting of two circles per pair of procedural revolutions
// that the routes before it decline (PF8463).
pub(super) fn coaxial_parts(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
    zone: f64,
) -> Option<Closed<Intersection>> {
    let (ta, tb) = (Tube::of(a, ae, tol)?, Tube::of(b, be, tol)?);
    let along = tb.z.dot(ta.z);
    if along.abs() < 0.5 {
        return None;
    }
    let w = tb.o - ta.o;
    let h = w.dot(ta.z);
    let delta = (w - ta.z * h).length()
        + (tb.z - ta.z * along.signum()).length() * (tb.big + 2.0 * tb.small);
    // What reading each wall spent already: past the tolerance not even "apart" is known.
    if ta.miss > tol || tb.miss + delta > tol {
        return None;
    }
    let centre = |t: &Tube| if t.apple { t.big } else { -t.big };
    let (ca, cb) = (Point2::new(centre(&ta), 0.0), Point2::new(centre(&tb), h));
    let moved = delta + ta.miss + tb.miss;
    let Meet::Points(mut met) = circles(
        ca,
        ta.small,
        cb,
        tb.small,
        tol,
        tol + moved,
        Depth::Zone {
            zone,
            moved,
            copies: 0.0,
        },
    )?
    else {
        return None;
    };
    if let [(p, Transversal), (q, Transversal)] = &mut met[..] {
        [*p, *q] = crossing(ca, ta.small, cb, tb.small);
    }
    // The half-plane ends at the axis: what the circles do across it is the tori's other parts'.
    met.retain(|(q, _)| q.x >= -tol);
    // Meeting on the axis: a pole both reach, whose point stands for the contact only where the
    // generators part there. The routes before this one decide that ([`parts`], `axis_touch`).
    if met.iter().any(|(q, _)| q.x <= tol) {
        return None;
    }
    // Each point against both walls, with what was spent reading them.
    let scale = ta.big + ta.small + tb.big + tb.small + h.abs();
    let held = |q: Point2, c: Point2, r: f64, spent: f64| {
        ((q - c).length() - r).abs() + gamma(8) * scale + spent <= tol
    };
    if !met
        .iter()
        .all(|&(q, _)| held(q, ca, ta.small, ta.miss) && held(q, cb, tb.small, tb.miss + delta))
    {
        return None;
    }
    let (pa, pb) = (part_over(a, ae, &ta, tol)?, part_over(b, be, &tb, tol)?);
    let found = parallels(&pa.axes, met, tol);
    let clip = Clip::new(Part::spindle(pa), Part::spindle(pb), tol);
    Some(clipped(&clip, found, tol))
}

/// The two points where circles that cross meet, in [`circles`]' order. The radii's difference
/// is taken first: `circles` adds them to the centres' distance `d` one after the other, which
/// rounds at the radius and moves the points off both circles by about `eps r^2 / d` (3.9e-5 for
/// radii 5000 standing 1.1e-5 apart).
fn crossing(c1: Point2, r1: f64, c2: Point2, r2: f64) -> [Point2; 2] {
    let v = c2 - c1;
    let d = v.length();
    let u = v / d;
    let (sum, apart) = (r1 + r2, r1 - r2);
    let foot = c1 + u * (0.5 * (d + apart * sum / d));
    let half = ((sum - d) * (sum + d) * (d - apart) * (d + apart)).sqrt() / (2.0 * d);
    let w = Vec2::new(-u.y, u.x) * half;
    [foot - w, foot + w]
}

/// `s` over `se` read as one part of `tube` ([`Spindle`]): the angle about the axis over the
/// extent's `u`, the tube angle over its `v`, and the surface's normal against the torus
/// formula's. `None` where the extent's `u` side reaches the axis at its middle `v`.
fn part_over(s: &Surface, se: &Extent2d, tube: &Tube, tol: f64) -> Option<Spindle> {
    let axes = Axes::new(&tube.frame, Sense::Forward);
    let mut part = Spindle {
        axes,
        big: tube.big,
        small: tube.small,
        lemon: !tube.apple,
        u: [0.0, 0.0],
        t: [0.0, 0.0],
        sign: 1.0,
    };
    // The angle about the axis over the extent's `u` (a turn at most; the azimuth grows with
    // `u`, right-handed about the axis), read at its middle `v` off the axis.
    let (u0, u1) = (se.x_min(), se.x_max());
    let (um, vm) = (0.5 * (u0 + u1), 0.5 * (se.y_min() + se.y_max()));
    let azimuth = |u: f64| {
        let [x, y, _] = axes.local(s.point(Point2::new(u, vm)));
        (fmath::hypot(x, y) > tol).then(|| fmath::atan2(y, x))
    };
    let a0 = azimuth(u0)?;
    let am = a0 + (azimuth(um)? - a0).rem_euclid(TAU);
    part.u = [a0, am + (azimuth(u1)? - am).rem_euclid(TAU)];
    // The tube angle over the extent's `v`, read at its middle `u` (monotone along the
    // generator, which lies on one part).
    let [t0, t1] = [se.y_min(), se.y_max()].map(|v| part.tube_angle(s.point(Point2::new(um, v))));
    part.t = [t0.min(t1), t0.max(t1)];
    // The surface's normal against the torus formula's, at the extent's middle.
    let mid = se.mid();
    let at = s.point(mid);
    let normal = s.normal(mid, [Approach::Above; 2])?;
    let formula = part.normal(at)?;
    if formula.dot(normal.as_vec()) < 0.0 {
        part.sign = -1.0;
    }
    Some(part)
}

/// The meridian circle centred `R` from the axis along `out`, of radius `r`, with the
/// part's tube-angle sides: lines through the centre at the extent's ends, the angle read
/// from the point's own radial direction (`out` on the apple, back across the axis on the
/// lemon).
fn meridian(part: &Spindle, out: Vec3, contact: Contact) -> Raw {
    let axes = &part.axes;
    let c = axes.o + out * part.big;
    let mut raw = Raw::new(
        Shape::Conic {
            c,
            a: out * part.small,
            b: axes.z * part.small,
            circle: true,
        },
        contact,
    );
    let radial = if part.lemon { -out } else { out };
    for psi in part.t {
        let (sn, cs) = fmath::sin_cos(psi);
        raw.sides.push(Side::through(axes.z * cs - radial * sn, c));
    }
    raw
}

/// The torus's apexes lie in every meridian: an apex is a kept arc's own end, else the pair
/// meets there alone, a touch as at a cone's apex (each circle gives it once; it is kept
/// once).
fn apexes_once(x: Closed<Intersection>, part: &Spindle, tol: f64) -> Closed<Intersection> {
    let (axes, big, small) = (&part.axes, part.big, part.small);
    let h = ((small - big) * (small + big)).sqrt();
    let apexes = [axes.o + axes.z * h, axes.o - axes.z * h];
    x.map(|x| match x {
        Intersection::Pieces { curves, points } => {
            let ends: Vec<Point3> = curves
                .iter()
                .flat_map(|c| [c.span.min(), c.span.max()].map(|t| c.curve.point(t)))
                .collect();
            let mut kept: Vec<IntersectionPoint> = Vec::with_capacity(points.len());
            for mut p in points {
                let near = |q: &Point3| q.distance(p.point) <= tol;
                if ends.iter().any(near) || kept.iter().any(|k| near(&k.point)) {
                    continue;
                }
                if apexes.iter().any(near) {
                    p.contact = Contact::Tangent;
                }
                kept.push(p);
            }
            Intersection::pieces(curves, kept)
        }
        other => other,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_curve::{Circle, Curve};
    use scx_num::extent1d::Extent1d;
    use scx_num::units::Length;
    use scx_surface::{Procedural, SpindlePart, TorusPart};

    use super::*;

    const TOL: f64 = 1e-5;

    /// The `part` of the spindle torus of `big` and `small` about the z axis (or, `down`, its
    /// opposite), its centre `h` up it, over the whole part.
    fn part(kind: TorusPart, [big, small]: [f64; 2], h: f64, down: bool) -> (Surface, Extent2d) {
        let z = if down { -Vec3::Z } else { Vec3::Z };
        let frame = Frame::new(Point3::new(0.0, 0.0, h), z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let p = SpindlePart::new(&frame, mm(big), mm(small), kind).unwrap();
        (Surface::Procedural(Arc::new(p.surface().clone())), p.over())
    }

    /// PF8463: parts of two spindle tori on one axis meet in the circles where their tubes cross
    /// on the axis's one side: `h^2 + (rho -+ R)^2 = r^2` on both, each point put into both here.
    #[test]
    fn parts_on_one_axis_meet_in_the_circles_their_tubes_cross_in() {
        let (apple, lemon) = (TorusPart::Apple, TorusPart::Lemon);
        // `R` and `r`, whose lemon reaches 3 from the axis and 10 along it
        let one = [91.0 / 6.0, 109.0 / 6.0];
        for (ka, kb, size, h, down, circles) in [
            (lemon, lemon, one, 1.1e-5, false, 1),
            (lemon, lemon, one, 1e-3, true, 1),
            (lemon, lemon, [3000.0, 5000.0], 1.1e-5, false, 1),
            (lemon, lemon, [3000.0, 5000.0], 1e-3, true, 1),
            (apple, apple, [3000.0, 5000.0], 1.1e-5, false, 1),
            (lemon, lemon, one, -2.5, false, 1),
            (lemon, lemon, one, 21.0, false, 0),
            (apple, apple, one, 1e-4, false, 1),
            (apple, lemon, [10.0, 15.0], 20.0, false, 1),
            (lemon, lemon, [3.4, 6.9], 0.0, true, 2),
        ] {
            let what = format!("{ka:?} {kb:?} {size:?} {h}");
            // the large ones against their own size, the rest against `one`
            let first = if size[0] > 1e3 { size } else { one };
            let (a, ae) = part(ka, first, 0.0, false);
            let (b, be) = part(kb, size, h, down);
            for (x, xe, y, ye) in [(&a, &ae, &b, &be), (&b, &be, &a, &ae)] {
                let got = coaxial_parts(x, xe, y, ye, TOL, TOL);
                let Some(Closed::Solved(got)) = got else {
                    panic!("{what}: {got:?}");
                };
                let curves = match &got {
                    Intersection::Pieces { curves, points } => {
                        assert!(points.is_empty(), "{what}: {points:?}");
                        &curves[..]
                    }
                    Intersection::Empty => &[],
                    _ => panic!("{what}: {got:?}"),
                };
                let around: f64 = curves.iter().map(|c| c.span.length()).sum();
                assert!(
                    (around - TAU * f64::from(circles)).abs() < 1e-9,
                    "{what}: {got:?}"
                );
                for c in curves {
                    let p = c.curve.point(c.span.min());
                    let rho = fmath::hypot(p.x, p.y);
                    for (kind, [big, small], h) in [(ka, first, 0.0), (kb, size, h)] {
                        let to = if kind == apple { big } else { -big };
                        let off = fmath::hypot(rho - to, p.z - h) - small;
                        assert!(off.abs() < 1e-9, "{what}: {p:?} is {off} off");
                    }
                }
            }
        }
        // one surface within the tolerance, and two axes, are not read here
        let (a, ae) = part(lemon, one, 0.0, false);
        let (b, be) = part(lemon, one, 5e-6, false);
        assert!(coaxial_parts(&a, &ae, &b, &be, TOL, TOL).is_none());
    }

    /// What was spent reading the walls counts against the tolerance (PF8463): the second one's
    /// axis moved onto the first's, and a circle whose plane passes the axis at `e`, which leans
    /// by `e / R` and so moves the wall by ten times `e` or more here.
    #[test]
    fn a_circle_is_given_only_where_both_walls_hold_it() {
        let one = [91.0 / 6.0, 109.0 / 6.0];
        let (a, ae) = part(TorusPart::Lemon, one, 0.0, false);
        for (aside, read) in [(0.0, true), (9e-6, true), (1.1e-5, false)] {
            let frame = Frame::new(Point3::new(aside, 0.0, 1e-3), Vec3::Z, Vec3::X).unwrap();
            let mm = Length::from_mm;
            let p = SpindlePart::new(&frame, mm(one[0]), mm(one[1]), TorusPart::Lemon).unwrap();
            let b = Surface::Procedural(Arc::new(p.surface().clone()));
            for got in [
                coaxial_parts(&a, &ae, &b, &p.over(), TOL, TOL),
                coaxial_parts(&b, &p.over(), &a, &ae, TOL, TOL),
            ] {
                assert_eq!(got.is_some(), read, "{aside}: {got:?}");
            }
        }
        // `R` 0.5 and `r` 5, an arc on the lemon, its plane past the axis by `e`
        let bent = |e: f64, h: f64| {
            let at = Frame::from_axes(Point3::new(0.5, e, h), Vec3::X, -Vec3::Y).unwrap();
            let c = Circle::new(at, Length::from_mm(5.0), Sense::Forward).unwrap();
            let arc = Extent1d::new(PI - 0.5, PI + 0.5).unwrap();
            let r = scx_surface::Revolution::new(&Curve::Circle(c), arc, Point3::ORIGIN, Vec3::Z)
                .unwrap();
            let v = r.range();
            let over = Extent2d::from_corners(Point2::new(0.0, v.min()), Point2::new(1.0, v.max()))
                .unwrap();
            let s = Procedural::new(r).unwrap();
            (Surface::Procedural(Arc::new(s)), over)
        };
        for (e, read) in [(0.0, true), (1e-7, true), (9e-6, false)] {
            let ((a, ae), (b, be)) = (bent(0.0, 0.0), bent(e, 1e-3));
            for got in [
                coaxial_parts(&a, &ae, &b, &be, TOL, TOL),
                coaxial_parts(&b, &be, &a, &ae, TOL, TOL),
            ] {
                assert_eq!(got.is_some(), read, "{e}: {got:?}");
            }
        }
    }

    /// PF8463: two apples of radius 4096 whose generators are rational quadratics of nearly half a
    /// turn, 8 apart. With the middle weight out by 4e-15 the walls stand 1.7e-5 off their tori at
    /// the meeting, 7168 from the axis, and the tori's circle is not given, nor where all the
    /// weights are scaled until their products underflow; with it right it is.
    #[test]
    fn a_circle_is_not_given_for_an_arc_that_leaves_its_own() {
        let (big, r, c) = (3072.0, 4096.0, 1.0 / 1_048_576.0);
        let end = r * f64::sqrt(1.0 - c * c);
        let wall = |w: f64, scale: f64, up: f64| {
            let poles = vec![
                [big + r * c, 0.0, up - end],
                [big + r / c, 0.0, up],
                [big + r * c, 0.0, up + end],
            ];
            let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let n = scx_nurbs::NurbsCurve::new(knots, poles, Some(vec![scale, w * scale, scale]))
                .unwrap();
            let arc = Extent1d::new(0.0, 1.0).unwrap();
            let g = Curve::Nurbs(Arc::new(n));
            let rev = scx_surface::Revolution::new(&g, arc, Point3::ORIGIN, Vec3::Z).unwrap();
            let s = Surface::Procedural(Arc::new(Procedural::new(rev).unwrap()));
            let over = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(1.0, 0.52));
            (s, over.unwrap())
        };
        let tiny = f64::from_bits((1023 - 536) << 52);
        for (w, scale, given) in [
            (c, 1.0, true),
            (c + 4e-15, 1.0, false),
            (c + 4e-15, tiny, false),
        ] {
            let ((a, ae), (b, be)) = (wall(w, scale, 0.0), wall(w, scale, 8.0));
            for got in [
                coaxial_parts(&a, &ae, &b, &be, TOL, TOL),
                coaxial_parts(&b, &be, &a, &ae, TOL, TOL),
            ] {
                assert_eq!(got.is_some(), given, "{w} by {scale}: {got:?}");
                if let Some(Closed::Solved(Intersection::Pieces { curves, .. })) = got {
                    assert!(!curves.is_empty(), "{w}: no circle");
                }
            }
        }
    }
}
