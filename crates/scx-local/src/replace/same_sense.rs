// Written for solidcorex. Apache-2.0.
//! Which of the places where a curve meets a surface is the corner moved (rows `PF12122`,
//! `PF12126`): the one the curve passes the surface at the way it did.
//!
//! A wall run on under a ball meets it in two circles, one where it goes in and one where it comes
//! out again. As the ball moves or grows, the corner between them goes along with it, and the way
//! the wall's line passes the ball there, `t . n` for the line's direction `t` and the ball's normal
//! `n`, changes only where the two touch. There the corner meets the other place and both end. So a
//! place passed the other way is never the corner moved, however near the old one it lies: past the
//! height of the ball's centre over its rim the other circle of a round pin is the nearer one, and
//! on a tapered wall it lies on the wall's old edge from the first step.
//!
//! Of an edge that has a new curve the same is read from the three faces that cross at the corner,
//! the sign of `(a x b) . n`, which needs no direction of the curve. Where two of them are one (a
//! seam) or touch, it is read along the face's own parameter line, which the move keeps.
//!
//! How square the two stand says nothing of how far apart the places are: on a ball of radius 1000 a
//! pin that meets it at a sine of 0.0009 has them 1.8 apart. So a closed form is asked, not an angle.
//! Along the curve, one stretch about the place has to hold one crossing of the form and no other: over
//! all of it the form's rate has one sign, and past its ends the curve is off the surface by more than
//! the place and the surface may be ([`crossing`]). Of two faces a common sign is asked, no more: over
//! all of a box about the place `(a x b) . t` has one sign, and the box is wide enough to hold some of
//! their section ([`hand`]). That says which way they cross at every point of the section in the box;
//! not in how many pieces it lies there, nor that the faces' trimmed parts reach it. Where either fails
//! nothing is told, whatever the angle.
//!
//! That the place is one of both, within what is recorded, is not proved here: it is the corner of the
//! body, or the intersector gave it. At the end of a curve the direction rests on that, as there is no
//! curve past it to be on the other side.
//!
//! On a net there is no such form. There the angle at the place tells, past [`SQUARE`]: a reading at
//! one point, which does not say how near the next place is. At a smooth joint its bend there is read
//! too, and says it by the circle that goes on with that bend ([`at_net`]): no proof either.
//!
//! **A smooth joint** (a half ball on a rod of its own radius, #1561, #2747). There the old corner is a
//! touch and tells no sense by itself. Where a kept wall's edge runs straight into a
//! surface that is replaced, the bend of that surface does: past the corner the edge leaves it to the
//! side it bends away from. So the ball grown takes the circle that the rod is run on to, and nothing
//! hangs over.
//!
//! A dome a little taller than half a ball has its rim on the lower of two circles. Where the two are
//! nearer each other than the resolution they are one, the dome is a half ball, and the rim goes to the
//! upper circle, whatever the wall is made of. Exactly the resolution apart they are two, and the corner
//! stays on its own. That is read from the stored line and surface, not from what the vertex records, and
//! on closed forms only where the two meet at two places about the corner at most ([`at_joint`]).
//!
//! An edge
//! that bends itself, or whose faces move too, tells nothing: a round that a wall is moved into ends
//! where it first meets the wall, not where it comes round to it again. A place that such an edge
//! passes the other way is no corner for another curve either that tells nothing there. Where the edge
//! has no place told to be the corner, such a curve gives none at all: a ball's seam goes all round it
//! and through the wall's far side too.
//!
//! Between places passed alike (a line through a ring) the choice is as before. Nothing is told where
//! the old corner was any other touch, and nothing in an inward shell, whose edges may have shrunk past
//! nothing. Where the old corner is told, a new place that is not does not win over another that lies
//! apart from it, nor on a section that was itself not told from another ([`Work::doubted`]): the
//! corner is refused ([`GapCause::NearTouch`]).
//!
//! The pin has the same rule (solidcore #39009): `n1 x n2 . n3` at a corner, `t . n3` at a seam.

use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, CurveError, Line};
use scx_num::domain::ParamDomain;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::{Contact, IntersectionCurve};
use scx_ssi::general::Implicit;
use scx_surface::{Sphere, Surface};

use super::{Crossing, GapCause, HitContact, SIDES, SQUARE, Work, absent, shared_corner};
use crate::error::LocalError;

/// The corner a curve is asked at: the vertex, the two faces of the curve's edge (one twice for a
/// seam) and the face it crosses, and the edge.
pub(super) type Corner = (VertexId, [FaceId; 3], EdgeId);

/// What a kept edge that ran smoothly into a replaced face at the vertex being placed leaves to the other
/// curves there that tell nothing themselves.
#[derive(Default)]
pub(crate) struct Barred {
    /// The places it passes the face at the other way than the corner.
    places: Vec<Point3>,
    /// Whether it has no place that is told to be the corner: then no such curve gives one.
    pub(super) all: bool,
}

impl Barred {
    /// Whether such a curve may not have the vertex at `p`, places within `tol` being one.
    pub(super) fn holds(&self, p: Point3, tol: f64) -> bool {
        self.all || self.places.iter().any(|q| p.distance(*q) <= tol)
    }
}

/// What gives the curve's direction at a place.
#[derive(Clone, Copy)]
enum Way {
    /// The curve is the old edge's own.
    Own,
    /// Its two faces' normals.
    Cross,
    /// The first face's own line, along `u` or along `v`.
    Line(bool),
}

/// The sign of `way . n`, `None` where the two are within [`SQUARE`] of square: a touch.
fn sign(way: Vec3, n: Vec3) -> Option<bool> {
    let sine = way.dot(n) / (way.length() * n.length());
    (sine.abs() > SQUARE).then_some(sine > 0.0)
}

fn normal(s: &Surface, at: Point2) -> Option<Vec3> {
    Some(s.normal(at, SIDES)?.as_vec())
}

fn line(s: &Surface, at: Point2, along_u: bool) -> Option<Vec3> {
    let j = s.jet::<1>(at, SIDES);
    if along_u { j.get(1, 0) } else { j.get(0, 1) }
}

/// A surface with a closed form about a place on it.
struct Formed {
    form: Implicit,
    /// Whether the form grows the way the surface's normal points.
    out: bool,
    /// How far off the place and the surface may be together, mm.
    pad: f64,
}

impl Formed {
    /// Of `s` about `p`, a point known to within `off` of it, its normal there `up`; `None` where it
    /// has no closed form, or none that tells its sides at `p`.
    fn of(s: &Surface, p: Point3, (up, off): (Vec3, f64)) -> Option<Self> {
        let form = Implicit::of(s)?;
        let shift = form.shift(form.reach(&Extent3d::from_corners(p, p)?));
        let size = p.max_dimension().max(1.0);
        let grown = one_sign(form.grad(p.to_vec().map(Ivl::from)).dot(up.map(Ivl::from)))?;
        Some(Self {
            form,
            out: grown,
            pad: 2.0 * (off + shift) + 8.0 * f64::EPSILON * size,
        })
    }

    /// The form's values over every point within the pad of `x`.
    fn about(&self, x: Vec3<Ivl>) -> Ivl {
        self.form.value(widened(x, self.pad))
    }
}

/// The sign all of `x` has; `None` where it holds 0 or is no number.
fn one_sign(x: Ivl) -> Option<bool> {
    if x.lo > 0.0 {
        Some(true)
    } else {
        (x.hi < 0.0).then_some(false)
    }
}

fn widened(x: Vec3<Ivl>, by: f64) -> Vec3<Ivl> {
    x.map(|c| c + Ivl::new(-by, by))
}

/// The ends of a curve's domain, infinite where it has none.
fn ends(c: &Curve) -> (f64, f64) {
    match c.domain() {
        ParamDomain::Bounded(d) => (d.min(), d.max()),
        ParamDomain::AtLeast { from, .. } => (from, f64::INFINITY),
        ParamDomain::AtMost { to, .. } => (f64::NEG_INFINITY, to),
        _ => (f64::NEG_INFINITY, f64::INFINITY),
    }
}

/// Whether `c` passes to the normal's side of a surface at its parameter `t`, a place of both.
///
/// Proved over a stretch `[t - s, t + s]` of the curve, held in its domain: the rate of the form
/// along it has one sign all over, so it holds one crossing at most, and at its ends the curve is off
/// the surface by more than the pad, on the two sides, so it holds that one. A curve that ends on the
/// surface has no far side there. That it does end on it is the caller's word (a corner of the body, or a
/// place the intersector gave), not proved here; then the one inner side and the rate say which way.
///
/// `s` is doubled from the pad on until the ends are told. A rate that changes sign, or may, does so
/// in every wider stretch too: then nothing is told, `None`.
fn crossing(
    on: &Formed,
    (c, t): (&Curve, f64),
    mut pay: impl FnMut(u64) -> Result<(), LocalError>,
) -> Result<Option<bool>, LocalError> {
    let speed = c.jet::<1>(t, Approach::Above).d[0].length();
    let (first, last) = ends(c);
    let mut s = on.pad / speed;
    while s.is_finite() && s > 0.0 {
        let (a, b) = ((t - s).max(first), (t + s).min(last));
        // perf: a spline's stretch is read a knot span at a time, and its two ends.
        pay(2 + c.spans_over(a, b) as u64)?;
        if a < b {
            let over = c.enclose_derivs_over::<1>(Ivl::new(a, b));
            let grad = on.form.grad(widened(over.point.to_vec(), on.pad));
            let Some(rises) = one_sign(grad.dot(over.d[0])) else {
                return Ok(None);
            };
            let side = |at: f64| one_sign(on.about(c.point_over(Ivl::from(at)).to_vec()));
            let (before, after) = (side(a) == Some(!rises), side(b) == Some(rises));
            if (before && (after || b == last)) || (after && a == first) {
                return Ok(Some(rises == on.out));
            }
        }
        if a == first && b == last {
            return Ok(None);
        }
        s *= 2.0;
    }
    Ok(None)
}

/// How a straight edge met a surface that bends along it, at the end where it ran into it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Joint {
    /// It touches it there: the two places it may meet it at are nearer each other than the resolution,
    /// or it is at neither. The side it goes to past that.
    Touch(bool),
    /// It passes it to this side, and the other place lies at least the resolution away.
    Past(bool),
}

/// The end of an edge that is asked for its [`Joint`].
#[derive(Clone, Copy)]
struct End {
    /// The surface's normal there.
    normal: Vec3,
    /// The side the edge is to go to past a touch.
    side: bool,
    /// Twice the resolution, mm.
    tol: f64,
    /// How far the vertex lies from the end of the line, mm.
    loose: f64,
    /// How far the vertex may be from the true corner, by its record and as measured, mm.
    off: f64,
}

/// A surface of degree two that meets `line` about its place `p` where `s` does: `s` itself, or for a ring
/// that the line runs in one plane with the axis of, the ball in its tube there. The line meets the tube's
/// circle in that plane at the ball's places; its other circle lies on the far side of the hole. `None` for
/// every other surface, and for a line across a ring, which may meet it at four places.
fn squared(s: &Surface, line: &Line, p: Point3) -> Option<Surface> {
    let ring = match s {
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => return Some(s.clone()),
        Surface::Torus(ring) => ring,
        _ => return None,
    };
    let (axis, o) = (ring.frame().z().as_vec(), ring.frame().origin());
    let (big, small) = (ring.major().mm(), ring.minor().mm());
    let v = p - o;
    let out = v - axis * v.dot(axis);
    let (far, way) = (out.length(), line.direction());
    let round = 64.0 * f64::EPSILON * p.max_dimension().max(o.max_dimension()).max(1.0);
    if big <= small || far <= round || way.dot(axis.cross(out)).abs() > round * way.length() {
        return None;
    }
    let middle = Frame::new(o + out * (big / far), axis, out)?;
    let ball = Sphere::new(middle, ring.minor(), Sense::Forward).ok()?;
    Some(Surface::Sphere(ball))
}

/// How `line` meets `s` at its parameter `t`, where an edge on it ends ([`Joint`]). `None` where neither is
/// certain, and where `s` is not of degree two along the line ([`squared`]).
///
/// Along a line the form of such a surface is `a (x^2 - u^2)` for the way `x` from the place nearest the
/// surface, mm: it meets it at `-u` and `u`. The rate at the end and the bend `2 a` give the end's own `x`,
/// and the form's value there gives `u`; that value is 0 to the rounding where the end is on the
/// surface, and then `u` is `|x|`: that the end is one of the two is the body's word, as in [`crossing`].
///
/// So the two are as far apart as the stored line and surface have them, and the limit is the
/// resolution, whatever the vertex records. A vertex apart from the line's end makes `x` as uncertain, no
/// more. Where the two places are apart, the end is at the one on its side of the middle, if it is at least
/// half the resolution from the middle: the other is a whole one farther. An end nearer the middle is at
/// neither, a touch, where the vertex is farther from both than it may be off, and else nothing is told.
///
/// An end that lies half the resolution from the middle to the rounding counts as apart.
fn at_joint(s: &Surface, (line, t): (&Line, f64), end: End) -> Option<Joint> {
    let c = Curve::Line(*line);
    let on = Formed::of(
        &squared(s, line, c.point(t))?,
        c.point(t),
        (end.normal, 0.0),
    )?;
    let speed = c.jet::<1>(t, Approach::Above).d[0].length();
    let rate = |t: f64| {
        let over = c.enclose_derivs_over::<1>(Ivl::from(t));
        on.form
            .grad(widened(over.point.to_vec(), on.pad))
            .dot(over.d[0])
    };
    // a mm on: the rate grows evenly
    let further = t + 1.0 / speed;
    let here = rate(t);
    let bend = (rate(further) - here) / (Ivl::from(further) - Ivl::from(t));
    one_sign(bend)?;
    let speed = Ivl::from(speed);
    let x = here / bend * speed;
    let value = on.about(c.point_over(Ivl::from(t)).to_vec());
    let square =
        one_sign(value).map(|_| x.square() - Ivl::from(2.0) * value / bend * speed.square());
    told_apart(
        (x, square),
        one_sign(here).map(|rises| rises == on.out),
        end,
    )
}

/// The same on a net, by the circle it bends by along the line at the end's foot `uv`: `u` and `x` as in
/// [`at_joint`], with the distance from the net for the form. A reading at one place and no proof, as every
/// angle on a net is here: it is off by the part `x` is of the radius, and by how the net's own bend
/// changes over the resolution.
fn at_net(s: &Surface, uv: Point2, (line, t): (&Line, f64), end: End) -> Option<Joint> {
    let (p, d) = (line.point(t), line.direction());
    let (d, n) = (d / d.length(), end.normal / end.normal.length());
    let bend = -s.normal_curvature(uv, SIDES, d)?.along;
    let rate = Ivl::from(d.dot(n)) + Ivl::new(-16.0, 16.0) * Ivl::from(f64::EPSILON);
    one_sign(Ivl::from(bend))?;
    let x = rate / Ivl::from(bend);
    let gap = (p - s.point(uv)).dot(n);
    let size = p.max_dimension().max(1.0);
    let square = (gap.abs() > 8.0 * f64::EPSILON * size)
        .then(|| x.square() - Ivl::from(2.0 * gap) / Ivl::from(bend));
    told_apart((x, square), one_sign(rate), end)
}

/// The [`Joint`] of an end that lies `x` from the place nearest the surface, whose two meeting places lie
/// the root of `square` from there; none is given where the end is one of them. `way` is the side the
/// line goes to at the end.
fn told_apart((x, square): (Ivl, Option<Ivl>), way: Option<bool>, end: End) -> Option<Joint> {
    let (near, far) = (x.mig() - end.loose, x.mag() + end.loose);
    let half = end.tol / 4.0;
    let touch = Some(Joint::Touch(end.side));
    let Some(u) = square else {
        return if far < half {
            touch
        } else {
            way.filter(|_| x.mag() - end.loose >= half).map(Joint::Past)
        };
    };
    // one place, or two and the end at neither: a touch, whichever of the two it is
    let clear = Ivl::from(u.lo.max(0.0)).sqrt().lo - far;
    if u.hi < half * half || (far < half && clear > end.off) {
        return touch;
    }
    way.filter(|_| u.lo >= half * half && near >= half)
        .map(Joint::Past)
}

/// The sign of `(a x b) . t` for the normals of two surfaces where they meet about the place `p` of
/// both, `t` the way their section runs there.
///
/// Proved over a box about `p`, of half width `r`, for the gradients `A` and `B` of the two forms and
/// their values `a`, `b` within the pads of `p`. From `p` a path goes straight down both values to a
/// point of the section, at a speed of at most `(|a| |B| + |b| |A|) / |A x B|` for a unit of time: where that
/// is no more than `r` all over the box, the path ends inside it. And `(A x B) . t` of one sign all over the box
/// says which way the two cross at every point of the section in it, that one too. It does not say that
/// the section there is one piece, nor that it lies within the faces' trims.
///
/// `r` is doubled from the pad on. A sign that changes, or may, does so in every wider box too: then
/// nothing is told, `None`.
fn hand(
    [a, b]: [&Formed; 2],
    (p, t): (Point3, Vec3<Ivl>),
    mut pay: impl FnMut(u64) -> Result<(), LocalError>,
) -> Result<Option<bool>, LocalError> {
    let p = p.to_vec().map(Ivl::from);
    let (at_a, at_b) = (a.about(p).mag(), b.about(p).mag());
    let long = Ivl::from(t.norm().hi);
    let mut r = a.pad.max(b.pad);
    while r.is_finite() && r > 0.0 {
        pay(1)?;
        let over = widened(p, r);
        let (up_a, up_b) = (a.form.grad(over), b.form.grad(over));
        let across = up_a.cross(up_b).dot(t);
        let Some(with) = one_sign(across) else {
            return Ok(None);
        };
        let far = Ivl::from(at_a) * Ivl::from(up_b.norm().hi)
            + Ivl::from(at_b) * Ivl::from(up_a.norm().hi);
        if (far * long).hi <= (Ivl::from(r) * Ivl::from(across.mig())).lo {
            return Ok(Some(with == (a.out == b.out)));
        }
        r *= 2.0;
    }
    Ok(None)
}

/// The direction of `c` at `t`, enclosed.
fn runs(c: &Curve, t: f64) -> Vec3<Ivl> {
    c.enclose_derivs_over::<1>(Ivl::from(t)).d[0]
}

fn mid(v: Vec3<Ivl>) -> Vec3 {
    v.map(Ivl::mid)
}

/// Whether a face keeps its parameter lines from `was` to `now`: one kind of surface on axes that
/// point one way, or nets over one domain.
fn keeps_lines(was: &Surface, now: &Surface) -> bool {
    let axes = match (was, now) {
        (Surface::Cylinder(a), Surface::Cylinder(b)) => Some((a.frame().z(), b.frame().z())),
        (Surface::Cone(a), Surface::Cone(b)) => Some((a.frame().z(), b.frame().z())),
        (Surface::Sphere(a), Surface::Sphere(b)) => Some((a.frame().z(), b.frame().z())),
        (Surface::Torus(a), Surface::Torus(b)) => Some((a.frame().z(), b.frame().z())),
        (Surface::Nurbs(_), Surface::Nurbs(_)) => return was.domain() == now.domain(),
        _ => None,
    };
    axes.is_some_and(|(a, b)| a.as_vec().dot(b.as_vec()) > 0.0)
}

/// A place on a surface: its foot, the normal there, and how far off the surface it may be.
#[derive(Clone, Copy)]
struct On {
    uv: Point2,
    normal: Vec3,
    off: f64,
}

/// The sign of `way . t` for two directions that run nearly along each other.
fn runs_with(way: Vec3, t: Vec3) -> Option<bool> {
    let cos = way.dot(t) / (way.length() * t.length());
    (cos.abs() > ALONG).then_some(cos > 0.0)
}

/// Of each hit of a curve whether it is passed as the old corner was, `None` for a touch and where that
/// is not told; and whether that was asked of closed forms.
type Read = (Vec<Option<bool>>, bool);

/// Which hits of a curve may be the corner moved ([`Work::passed_alike`]).
pub(super) struct Alike {
    /// Of each hit, whether it stays.
    pub(super) keep: Vec<bool>,
    /// Whether one of those is a crossing told alike: a touch gives way to it.
    pub(super) crossed: bool,
}

/// The box round some places. They are one place where it is no longer than the resolution from corner to
/// corner, so that no two of them are farther apart, in whatever order they come: near a common third
/// is not near each other. (Places in a row across the axes may count as apart a little earlier.)
#[derive(Default)]
struct Spread(Option<Extent3d>);

impl Spread {
    fn take(&mut self, p: Point3) {
        self.0 = Extent3d::hull(
            self.0
                .into_iter()
                .flat_map(|b| [b.min(), b.max()])
                .chain([p]),
        );
    }

    fn over(&self, tol: f64) -> bool {
        self.0.is_some_and(|b| b.size().length() > tol)
    }
}

/// Which of `hits` stay, by what is `told` of each: whether it is passed as the old corner at `old`
/// was, `None` for a touch and where that is not told. With it, whether one was left out, or all were,
/// because it is not told ([`Work::passed_alike`]). `formed`: closed forms were asked, so that a place
/// not told is a near touch; `doubted`: the curve itself was not told from another.
fn weigh(
    hits: &[Crossing],
    told: &[Option<bool>],
    (old, tol): (Point3, f64),
    (formed, doubted): (bool, bool),
    mut pay: impl FnMut() -> Result<(), LocalError>,
) -> Result<(Alike, bool), LocalError> {
    // The nearest place told alike and the nearest crossing not told, and how far all of them spread.
    let (mut own, mut other) = (f64::INFINITY, f64::INFINITY);
    let mut spread = Spread::default();
    for (&(_, p, contact), told) in hits.iter().zip(told) {
        pay()?;
        if contact == HitContact::Tangent || *told == Some(false) {
            continue;
        }
        let near = if told.is_some() { &mut own } else { &mut other };
        *near = near.min(p.distance(old));
        spread.take(p);
    }
    let near = formed && spread.over(tol) && other.is_finite();
    let none = near && other < own;
    let mut keep = Vec::with_capacity(hits.len());
    for ((.., contact), told) in hits.iter().zip(told) {
        pay()?;
        keep.push(match told {
            Some(alike) => *alike && !none,
            None if *contact == HitContact::Tangent => !none && !doubted,
            None => !near && !doubted,
        });
    }
    let alike = Alike {
        keep,
        crossed: own.is_finite() && !none,
    };
    let left_out = near || (doubted && own.is_infinite());
    Ok((alike, left_out))
}

impl<'a> Work<'a, '_> {
    /// Where the old corner `v` is on its face `f`; `None` where it has no foot or normal there.
    fn corner_on(&mut self, f: FaceId, v: VertexId) -> Result<Option<On>, LocalError> {
        let Some(uv) = self.uv_at_corner(f, v)? else {
            return Ok(None);
        };
        let body = self.body;
        let (Some(face), Some(vertex)) = (body.face(f), body.vertex(v)) else {
            return Ok(None);
        };
        let s = face.surface();
        let own = vertex.accuracy().map_or(0.0, |r| r.acc.length().mm());
        Ok(normal(s, uv).map(|normal| On {
            uv,
            normal,
            off: own.max(s.point(uv).distance(vertex.point())),
        }))
    }

    /// Where the new place `p` is on `s`.
    fn place_on(&mut self, s: &Surface, p: Point3) -> Result<Option<On>, LocalError> {
        let (uv, off) = self.foot(s, p)?;
        Ok(normal(s, uv).map(|normal| On { uv, normal, off }))
    }

    /// Pays for `n` steps, and asks whether to stop.
    pub(super) fn spend(&mut self, n: u64) -> Result<(), LocalError> {
        self.stop.check().map_err(|_| LocalError::Stopped)?;
        Ok(self.budget.charge(n).map_err(CurveError::Exhausted)?)
    }

    /// Whether `c` passes to the normal's side of `s` at its parameter `t`, where it is at `at`:
    /// proved where `s` has a closed form ([`crossing`]), on a net from the sine there.
    fn passes(
        &mut self,
        (c, t): (&Curve, f64),
        (s, at): (&Surface, On),
    ) -> Result<Option<bool>, LocalError> {
        if Implicit::of(s).is_none() {
            return Ok(sign(c.jet::<1>(t, Approach::Above).d[0], at.normal));
        }
        match Formed::of(s, c.point(t), (at.normal, at.off)) {
            Some(on) => crossing(&on, (c, t), |n| self.spend(n)),
            None => Ok(None),
        }
    }

    /// The sign of `(a x b) . t` for the normals of two surfaces at a place `p` of both, `t` the way
    /// their section runs there: proved where both have a closed form ([`hand`]), beside a net from
    /// the sine there.
    fn handed(
        &mut self,
        [(a, on_a), (b, on_b)]: [(&Surface, On); 2],
        (p, t): (Point3, Vec3<Ivl>),
    ) -> Result<Option<bool>, LocalError> {
        if [a, b].iter().any(|s| Implicit::of(s).is_none()) {
            let cross = on_a.normal.cross(on_b.normal);
            let square = SQUARE * on_a.normal.length() * on_b.normal.length();
            return Ok((cross.length() > square)
                .then(|| runs_with(cross, mid(t)))
                .flatten());
        }
        let on = |s: &Surface, on: On| Formed::of(s, p, (on.normal, on.off));
        match (on(a, on_a), on(b, on_b)) {
            (Some(a), Some(b)) => hand([&a, &b], (p, t), |n| self.spend(n)),
            _ => Ok(None),
        }
    }

    /// Which of the places `hits`, where `c` meets the face crossed at `corner`, may be the corner
    /// that was at `old`: those `c` passes the face at as it did there ([module](self)). `None` where
    /// nothing is told of the old corner. A touch is no other place: it stays, but gives way to a
    /// crossing told alike.
    ///
    /// Of places that lie apart one that is not told does not win: where it is nearer than those told
    /// alike none stays, and it stays beside none. Nor does it on a section in doubt
    /// ([`Work::doubted`]), a touch as little.
    ///
    /// # Errors
    ///
    /// Those of the feet, or where the budget runs out or the stop is set.
    pub(super) fn passed_alike(
        &mut self,
        c: &Curve,
        hits: &[Crossing],
        old: Point3,
        corner: Corner,
    ) -> Result<Option<Alike>, LocalError> {
        let (v, _, e) = corner;
        let read = self.told_alike(c, hits, old, corner)?;
        let doubted = self.doubted.contains(&e);
        let (told, formed) = match read {
            Some(told) => told,
            None if !doubted => return Ok(None),
            None => (vec![None; hits.len()], true),
        };
        let at = (old, self.tol);
        let (told, near) = weigh(hits, &told, at, (formed, doubted), || {
            shared_corner::pay(self.budget, self.stop)
        })?;
        if near {
            self.unplaced = Some(GapCause::NearTouch { vertex: v });
        }
        Ok(Some(told))
    }

    /// Of each of the places `hits` whether `c` passes the face crossed at `corner` as it did at
    /// `old`, `None` for a touch and where it is not told; and whether that was asked of closed forms.
    /// `None` where nothing is told of the old corner.
    fn told_alike(
        &mut self,
        c: &Curve,
        hits: &[Crossing],
        old: Point3,
        (v, [a, b, t], e): Corner,
    ) -> Result<Option<Read>, LocalError> {
        let body = self.body;
        let own = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
        let (Some(of_a), Some(of_b), Some(of_t)) = (own(a), own(b), own(t)) else {
            return Ok(None);
        };
        // A line meets a plane once: there is nothing to choose, unless the line itself was chosen.
        if self.inverts
            || (!self.doubted.contains(&e)
                && c.as_line().is_some()
                && matches!(self.surface_of(t)?, Surface::Plane(_)))
        {
            return Ok(None);
        }
        let changed = [a, b].iter().any(|f| self.new.contains_key(f));
        shared_corner::pay(self.budget, self.stop)?;
        let (Some(on_t), Some(on_a), Some(on_b), Some((was_on, from))) = (
            self.corner_on(t, v)?,
            self.corner_on(a, v)?,
            self.corner_on(b, v)?,
            self.old_end(e, v)?,
        ) else {
            return Ok(None);
        };
        // whether a joint tells, and not the crossing itself
        let mut joint = false;
        let (way, was) = if changed {
            let ran = runs(was_on, from);
            let crossed = if a == b {
                None
            } else {
                self.handed([(of_a, on_a), (of_b, on_b)], (old, ran))?
            };
            let (way, with) = if crossed.is_some() {
                (Way::Cross, crossed)
            } else if let Some(along_u) = self.runs_on_line(e, (v, of_a, on_a.uv))? {
                if self.new.contains_key(&a) && !keeps_lines(of_a, self.surface_of(a)?) {
                    return Ok(None);
                }
                let with = line(of_a, on_a.uv, along_u).and_then(|l| runs_with(l, mid(ran)));
                (Way::Line(along_u), with)
            } else {
                return Ok(None);
            };
            let Some(with) = with else { return Ok(None) };
            let passed = self.passes((was_on, from), (of_t, on_t))?;
            if passed.is_some() && self.touched(v)? {
                return Ok(None);
            }
            (way, passed.map(|passed| passed == with))
        } else {
            let met = if self.new.contains_key(&t) {
                self.past_joint((e, v), (of_t, on_t))?
            } else {
                None
            };
            let was = if let Some(Joint::Touch(side)) = met {
                joint = true;
                Some(side)
            } else {
                let foot = self.feet.invert(c, old, None, self.budget, self.stop)?;
                let passed = self.passes((c, foot.foot().at), (of_t, on_t))?;
                let past = met.map(|(Joint::Past(way) | Joint::Touch(way))| way);
                joint = passed.is_none() && past.is_some();
                passed.or(past)
            };
            (Way::Own, was)
        };
        let Some(was) = was else {
            return Ok(None);
        };
        let [new_a, new_b, new_t] = [
            self.surface_of(a)?,
            self.surface_of(b)?,
            self.surface_of(t)?,
        ]
        .map(Clone::clone);
        let formed = Implicit::of(&new_t).is_some();
        let mut told = Vec::with_capacity(hits.len());
        for &(u, p, contact) in hits {
            shared_corner::pay(self.budget, self.stop)?;
            if contact == HitContact::Tangent {
                told.push(None);
                continue;
            }
            let runs = runs(c, u);
            let with = match way {
                Way::Own => Some(true),
                Way::Cross => match (self.place_on(&new_a, p)?, self.place_on(&new_b, p)?) {
                    (Some(on_a), Some(on_b)) => {
                        self.handed([(&new_a, on_a), (&new_b, on_b)], (p, runs))?
                    }
                    _ => None,
                },
                Way::Line(along_u) => line(&new_a, self.foot(&new_a, p)?.0, along_u)
                    .and_then(|l| runs_with(l, mid(runs))),
            };
            let passed = match self.place_on(&new_t, p)? {
                Some(on) => self.passes((c, u), (&new_t, on))?,
                None => None,
            };
            told.push(
                with.zip(passed)
                    .map(|(with, passed)| (with == passed) == was),
            );
        }
        if joint {
            let other = told.iter().zip(hits).filter(|(t, _)| **t == Some(false));
            self.barred.places.extend(other.map(|(_, (_, p, _))| *p));
            self.barred.all |= !told.contains(&Some(true));
        }
        Ok(Some((told, formed)))
    }

    /// How the edge `e`, as its curve runs, met `s` at its end `v` (module docs, **A smooth joint**):
    /// `None` where [`at_joint`] or [`Self::bends_off`] tells nothing.
    fn past_joint(
        &mut self,
        (e, v): (EdgeId, VertexId),
        (s, at): (&Surface, On),
    ) -> Result<Option<Joint>, LocalError> {
        let (Some(side), Some((c, t))) = (self.bends_off((e, v), (s, at))?, self.old_end(e, v)?)
        else {
            return Ok(None);
        };
        // a straight edge kept as a spline goes on past its end
        let (Some(line), Some(vertex)) = (c.as_line(), self.body.vertex(v)) else {
            return Ok(None);
        };
        let place = vertex.point().distance(line.point(t));
        // perf: the line and the form are read at two places
        self.spend(4)?;
        let size = vertex.point().max_dimension().max(1.0);
        let end = End {
            normal: at.normal,
            side,
            tol: self.tol,
            loose: if place > 8.0 * f64::EPSILON * size {
                place
            } else {
                0.0
            },
            off: at.off,
        };
        Ok(if matches!(s, Surface::Nurbs(_)) {
            at_net(s, at.uv, (&line, t), end)
        } else {
            at_joint(s, (&line, t), end)
        })
    }

    /// Whether a kept edge at `v` touched a face there that is replaced ([`Joint::Touch`]). It alone says
    /// where the corner goes: what the other curves crossed there was thinner than the resolution.
    fn touched(&mut self, v: VertexId) -> Result<bool, LocalError> {
        let body = self.body;
        let vertex = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut moved: Vec<FaceId> = Vec::new();
        for e in vertex.edges() {
            shared_corner::pay(self.budget, self.stop)?;
            moved.extend(
                e.fins()
                    .map(|x| x.face)
                    .filter(|f| self.new.contains_key(f)),
            );
        }
        moved.sort_unstable();
        moved.dedup();
        for e in vertex.edges() {
            shared_corner::pay(self.budget, self.stop)?;
            if e.fins().any(|x| self.new.contains_key(&x.face)) {
                continue;
            }
            for &g in &moved {
                shared_corner::pay(self.budget, self.stop)?;
                let was = body.face(g).ok_or_else(|| absent(g.into()))?.surface();
                let Some(place) = self.corner_on(g, v)? else {
                    continue;
                };
                if let Some(Joint::Touch(_)) = self.past_joint((e.id(), v), (was, place))? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Which side of `s` the edge `e` goes to past its end `v`, as its curve runs, by the bend of `s`
    /// alone; `None` where `e` closes or bends there itself, or where `s` does not bend along it.
    fn bends_off(
        &self,
        (e, v): (EdgeId, VertexId),
        (s, at): (&Surface, On),
    ) -> Result<Option<bool>, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let [start, end] = edge.ends().map(|x| x == v);
        let Some((c, t)) = self.old_end(e, v)?.filter(|_| start != end) else {
            return Ok(None);
        };
        let [first, second] = c.jet::<2>(t, Approach::Above).d;
        let own = second.dot(at.normal) / (at.normal.length() * first.dot(first));
        let Some(bend) = s.normal_curvature(at.uv, SIDES, first) else {
            return Ok(None);
        };
        let straight = own.abs() <= SQUARE * bend.along.abs();
        Ok((straight && bend.along != 0.0).then_some(if bend.along < 0.0 { end } else { start }))
    }

    /// Whether the face `f`, which stays, has an edge between faces that stay which runs straight into
    /// the bend of `g`, replaced, at one of the ends `at` of the edge between the two.
    pub(super) fn runs_into(
        &mut self,
        f: FaceId,
        at: [VertexId; 2],
        g: FaceId,
    ) -> Result<bool, LocalError> {
        let body = self.body;
        if self.new.contains_key(&f) || !self.new.contains_key(&g) {
            return Ok(false);
        }
        let was = body.face(g).ok_or_else(|| absent(g.into()))?.surface();
        for v in at {
            let vertex = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            for e in vertex.edges() {
                shared_corner::pay(self.budget, self.stop)?;
                let on: Vec<FaceId> = e.fins().map(|x| x.face).collect();
                if !on.contains(&f) || on.iter().any(|x| self.new.contains_key(x)) {
                    continue;
                }
                let Some(place) = self.corner_on(g, v)? else {
                    break;
                };
                if self.bends_off((e.id(), v), (was, place))?.is_some() {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The old edge's curve and its parameter at the end `v`; `None` for a pole.
    fn old_end(&self, e: EdgeId, v: VertexId) -> Result<Option<(&'a Curve, f64)>, LocalError> {
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        let at = if edge.start().id() == v {
            interval.min()
        } else {
            interval.max()
        };
        Ok(Some((curve, at)))
    }

    /// Whether the edge `e` runs along the `u` lines of a face on `s` at its end `v`, which is at `at`
    /// there, or along its `v` lines; `None` where it runs along neither.
    fn runs_on_line(
        &self,
        e: EdgeId,
        (v, s, at): (VertexId, &Surface, Point2),
    ) -> Result<Option<bool>, LocalError> {
        let Some(ran) = self.leaves(e, v)? else {
            return Ok(None);
        };
        let slant = |along_u: bool| {
            line(s, at, along_u)
                .is_some_and(|l| l.cross(ran).length() <= SQUARE * l.length() * ran.length())
        };
        Ok(match (slant(true), slant(false)) {
            (true, false) => Some(true),
            (false, true) => Some(false),
            _ => None,
        })
    }

    /// The direction of the old edge `e` at its end `v`, as its curve runs; `None` for a pole.
    fn leaves(&self, e: EdgeId, v: VertexId) -> Result<Option<Vec3>, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let d = if edge.start().id() == v {
            curve.jet::<1>(interval.min(), Approach::Above).d[0]
        } else {
            curve.jet::<1>(interval.max(), Approach::Below).d[0]
        };
        Ok(Some(d))
    }

    /// Of the sections `ps` of the two new faces `fins` of the edge `e`, which had its end `v` at
    /// `old`, those along which the faces cross the way they did ([module](self)): the sign of
    /// `(a x b) . t`, `t` turned the way the old edge ran, read where each passes nearest `old`.
    /// `None` where that is all of them or none. A section may join both places in one piece, over
    /// where a wall runs on past its ends (half an elliptical pin's), and passes the old edge one way
    /// and then the other: so a piece only gives way to another, and which place of it is the corner
    /// is [`Self::passed_alike`]'s to say.
    ///
    /// Not told of a piece is no reason to drop it, nor to take it: a piece may run through a touch of
    /// the two faces nearest the old corner and cross them well where the corner is. Where such a one
    /// stays beside another apart from it, the edge is noted in [`Work::doubted`], and the corner
    /// has to be told on the piece taken.
    ///
    /// # Errors
    ///
    /// Those of the feet, or where the budget runs out or the stop is set.
    pub(super) fn crossed_alike(
        &mut self,
        ps: &[IntersectionCurve],
        fins: &[FaceId],
        (e, v, old): (EdgeId, VertexId, Point3),
    ) -> Result<Option<Vec<IntersectionCurve>>, LocalError> {
        let &[a, b] = fins else { return Ok(None) };
        if ps.len() < 2 || a == b || self.inverts {
            return Ok(None);
        }
        let body = self.body;
        let own = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
        let (Some(of_a), Some(of_b), Some(ran)) = (own(a), own(b), self.leaves(e, v)?) else {
            return Ok(None);
        };
        shared_corner::pay(self.budget, self.stop)?;
        let (Some(on_a), Some(on_b)) = (self.corner_on(a, v)?, self.corner_on(b, v)?) else {
            return Ok(None);
        };
        let old_run = ran.map(Ivl::from);
        let was = self.handed([(of_a, on_a), (of_b, on_b)], (old, old_run))?;
        let Some(was) = was else { return Ok(None) };
        if self.touched(v)? {
            return Ok(None);
        }
        let [new_a, new_b] = [self.surface_of(a)?, self.surface_of(b)?].map(Clone::clone);
        let formed = [&new_a, &new_b].iter().any(|s| Implicit::of(s).is_some());
        let mut kept = Vec::with_capacity(ps.len());
        // the nearest places of the pieces kept, and whether one of those was not told
        let (mut spread, mut unsure) = (Spread::default(), false);
        for piece in ps {
            shared_corner::pay(self.budget, self.stop)?;
            let inv = self
                .feet
                .invert(&piece.curve, old, None, self.budget, self.stop)?;
            let (at, p) = (inv.foot().at, inv.foot().point);
            let runs = runs(&piece.curve, at);
            // which way it runs along the old edge, where the two run nearly along each other
            let places = (self.place_on(&new_a, p)?, self.place_on(&new_b, p)?);
            let now = match (runs_with(mid(runs), ran), places) {
                (Some(with), (Some(on_a), Some(on_b))) => self
                    .handed([(&new_a, on_a), (&new_b, on_b)], (p, runs))?
                    .map(|now| now == with),
                _ => None,
            };
            if now.is_none_or(|now| now == was) {
                unsure |= now.is_none() && formed && piece.contact == Contact::Transversal;
                spread.take(p);
                kept.push(piece.clone());
            }
        }
        if unsure && spread.over(self.tol) {
            self.doubted.insert(e);
        }
        Ok((!kept.is_empty() && kept.len() < ps.len()).then_some(kept))
    }
}

/// Above this cosine a section runs along the old edge, one way or the other.
const ALONG: f64 = 0.5;

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Cylinder, Plane, Torus};

    use super::*;

    fn frame(o: Point3) -> Frame {
        Frame::new(o, Vec3::Z, Vec3::X).unwrap()
    }

    /// Far out the place is only as good as its last digits.
    const FAR: [f64; 5] = [0.0, 1e5, 536_870_912.0, 1_073_741_824.0, 4_294_967_296.0];

    /// Review 1402L: a cubic through a plane three times, at `-h`, 0 and `h`, up at 0 and down at both
    /// others. Two proved sides alone may hold all three crossings and say the opposite of the middle
    /// one. Moved out along the plane until its digits no longer part them, it is told right or not at all.
    #[test]
    fn a_curve_through_a_plane_three_times_is_not_told_the_wrong_way() {
        let (h, m) = (0.101_562_5, 1.0 / (4096.0 * 0.38));
        let told = FAR.map(|k| {
            let poles = [(-3.0, 24.0), (-1.0, -28.0), (1.0, 28.0), (3.0, -24.0)];
            let poles = poles.map(|(x, z)| [k, h * x, m * h * z]).to_vec();
            let a = 3.0 * h;
            let knots = KnotVector::new(3, vec![-a, -a, -a, -a, a, a, a, a]).unwrap();
            let c = Curve::from(NurbsCurve::new(knots, poles, None).unwrap());
            let plane = Surface::Plane(Plane::new(frame(Point3::ORIGIN)));
            [(0.0, true), (h, false), (-h, false)].map(|(t, up)| {
                let on = Formed::of(&plane, c.point(t), (Vec3::Z, 0.0)).unwrap();
                let told = crossing(&on, (&c, t), |_| Ok(())).unwrap();
                assert!(told.is_none_or(|told| told == up), "{k}, {t}: {told:?}");
                told
            })
        });
        for near in &told[..3] {
            assert_eq!(*near, [Some(true), Some(false), Some(false)]);
        }
        assert_eq!(told[4], [None; 3]);
    }

    /// A ball of radius 1000 and a pin that meets it at a sine of 0.0009, in two circles 1.8 apart and
    /// 0.0004 deep: at the upper one and at the lower one the pin's line comes out of the ball and goes
    /// into it, and ball and pin cross the one way and the other. With the place known less and less
    /// well, or the parts far out, each is told right or not at all.
    #[test]
    fn two_circles_near_a_touch_are_not_told_for_each_other() {
        let (big, s) = (1000.0, 0.0009_f64);
        let foot = big * (1.0 - s * s).sqrt();
        let mm = Length::from_mm;
        for k in FAR {
            let o = Point3::new(k, 0.0, 0.0);
            let ball = Surface::Sphere(Sphere::new(frame(o), mm(big), Sense::Forward).unwrap());
            let pin = Surface::Cylinder(Cylinder::new(frame(o), mm(foot), Sense::Forward).unwrap());
            for off in [0.0, 1e-7, 1e-5, 1e-4, 3e-4, 1e-3, 1.0] {
                for up in [true, false] {
                    let z = if up { big * s } else { -big * s };
                    let p = Point3::new(k + foot, 0.0, z);
                    let out = Vec3::new(foot, 0.0, z) / big;
                    let on = [(&ball, out), (&pin, Vec3::X)]
                        .map(|(s, n)| Formed::of(s, p, (n, off)).unwrap());
                    let line = Curve::Line(Line::new(p, Vec3::Z).unwrap());
                    let passes = crossing(&on[0], (&line, 0.0), |_| Ok(())).unwrap();
                    // z x x = y: the ball leans over the pin at the upper circle
                    let round = Vec3::Y.map(Ivl::from);
                    let crossed = hand([&on[0], &on[1]], (p, round), |_| Ok(())).unwrap();
                    for (told, what) in [(passes, "line"), (crossed, "faces")] {
                        assert!(
                            told.is_none_or(|told| told == up),
                            "{what} at {k}, {off}, {up}: {told:?}"
                        );
                        if k == 0.0 && off <= 1e-5 {
                            assert_eq!(told, Some(up), "{what} at {off}");
                        }
                        if off >= 1e-3 {
                            assert_eq!(told, None, "{what} at {off}");
                        }
                    }
                }
            }
        }
    }

    type Weighed = (Vec<f64>, bool, bool);

    fn weighed(hits: &[(f64, HitContact, Option<bool>)], how: (bool, bool)) -> Weighed {
        weighed_at(Point3::ORIGIN, hits, how)
    }

    fn weighed_at(
        old: Point3,
        hits: &[(f64, HitContact, Option<bool>)],
        how: (bool, bool),
    ) -> Weighed {
        let at = |x: f64| Point3::new(x, 0.0, 0.0);
        let told: Vec<_> = hits.iter().map(|h| h.2).collect();
        let hits: Vec<Crossing> = hits.iter().map(|h| (h.0, at(h.0), h.1)).collect();
        let (alike, near) = weigh(&hits, &told, (old, 1e-5), how, || Ok(())).unwrap();
        let kept = hits.iter().zip(&alike.keep).filter(|(_, keep)| **keep);
        (kept.map(|(h, _)| h.0).collect(), alike.crossed, near)
    }

    /// A dome on a rod, its ball's middle `under` over the rim (#1561): the circles are twice that apart.
    /// Nearer than the resolution they are one, a half ball's; from exactly 1e-5 on they are two. However
    /// the rod lies, and whether its edge ends at the rim or starts there.
    #[test]
    fn a_dome_hardly_taller_than_half_a_ball_is_half_a_ball() {
        let lies = [
            (Vec3::Z, Vec3::X),
            (Vec3::new(0.48, 0.64, 0.6), Vec3::new(0.6, 0.0, -0.48)),
            (Vec3::new(1.0, 1.0, 1.0), Vec3::new(1.0, -1.0, 0.0)),
            (Vec3::new(1.0, 1.0, 1.0), Vec3::new(1.0, 0.27, -1.27)),
        ];
        for (up, out) in lies {
            for (rod, z) in [(0.7, 2.1), (5.0, 60.0), (7.3, 21.9), (250.0, 750.0)] {
                let lie = Frame::new(Point3::new(12.3, 4.5, -6.7), up, out).unwrap();
                let (up, out) = (lie.z().as_vec(), lie.x().as_vec());
                let at = lie.origin() + out * rod + up * z;
                let met = |under: f64, starts: bool| {
                    let line = Line::new(at, if starts { -up } else { up }).unwrap();
                    let centre = Frame::new(lie.origin() + up * (z + under), up, out).unwrap();
                    let r = Length::from_mm((rod * rod + under * under).sqrt());
                    let ball = Surface::Sphere(Sphere::new(centre, r, Sense::Forward).unwrap());
                    // what the vertex records says nothing of the circles
                    let [exact, recorded] = [0.0, 1e-6].map(|off| {
                        let end = End {
                            off,
                            ..end(out, !starts)
                        };
                        at_joint(&ball, (&line, 0.0), end)
                    });
                    assert_eq!(exact, recorded);
                    exact
                };
                for starts in [false, true] {
                    let told = |under: f64, want: Joint| {
                        let got = met(under, starts);
                        assert_eq!(got, Some(want), "{up:?}, {rod}, {under}, {starts}");
                    };
                    for under in [-4.99e-6, 0.0, 1e-9, 1e-7, 1e-6, 4.99e-6] {
                        told(under, Joint::Touch(!starts));
                    }
                    for under in [5e-6, 5.01e-6, 9e-6, 1e-4, 0.4 * rod] {
                        told(under, Joint::Past(starts));
                    }
                    for under in [-5e-6, -5.01e-6, -0.4 * rod] {
                        told(under, Joint::Past(!starts));
                    }
                }
            }
        }
    }

    /// An end on a line whose vertex lies on it.
    fn end(normal: Vec3, side: bool) -> End {
        End {
            normal,
            side,
            tol: 2e-5,
            loose: 0.0,
            off: 0.0,
        }
    }

    /// The joint of a rod of radius 5 and a ball whose middle is `under` over the rim and whose radius is
    /// `grown` more than the rim asks, at a vertex `loose` from the line's end that may be `off`.
    fn rim(under: f64, grown: f64, [loose, off]: [f64; 2]) -> Option<Joint> {
        let r = Length::from_mm((25.0 + under * under).sqrt() + grown);
        let ball = Sphere::new(frame(Point3::new(0.0, 0.0, under)), r, Sense::Forward).unwrap();
        let line = Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::Z).unwrap();
        let end = End {
            loose,
            off,
            ..end(Vec3::X, true)
        };
        at_joint(&Surface::Sphere(ball), (&line, 0.0), end)
    }

    /// A rim that is not quite where line and ball meet. A ball 1e-9 too large meets the line 1e-4 to both
    /// sides of the middle, one as much too small never does.
    #[test]
    fn a_rim_off_its_ball_is_told_by_what_is_certain() {
        let (touch, past) = (Some(Joint::Touch(true)), Some(Joint::Past(false)));
        // at neither place, unless the vertex may be off by as much
        assert_eq!(rim(0.0, 1e-9, [0.0, 1e-9]), touch);
        assert_eq!(rim(0.0, 1e-9, [0.0, 1e-3]), None);
        assert_eq!(rim(0.0, -1e-9, [0.0, 1e-9]), touch);
        assert_eq!(rim(4e-6, -1e-9, [0.0, 1e-3]), touch);
        // the two places exactly the resolution apart, to the rounding, and the rim midway
        assert_eq!(rim(0.0, 2.5e-12, [0.0, 0.0]), touch);
        assert_eq!(rim(0.0, 2.5e-12, [0.0, 1e-5]), None);
        // on its side of the middle
        assert_eq!(rim(6e-6, 1e-9, [0.0, 1e-3]), past);
        assert_eq!(rim(1e-3, 1e-9, [0.0, 1e-9]), past);
        assert_eq!(rim(1e-3, -1e-9, [0.0, 1e-9]), past);
        // a vertex off along the line by 2e-6
        for (under, told) in [
            (0.0, touch),
            (2e-6, touch),
            (4e-6, None),
            (6e-6, None),
            (8e-6, past),
        ] {
            assert_eq!(rim(under, 0.0, [2e-6, 2e-6]), told, "{under}");
        }
    }

    /// A ring's tube is a circle to a line in one plane with its axis, and no more than that: along the
    /// axis it turns as a ball does, across it nothing is told.
    #[test]
    fn a_ring_tells_only_a_line_beside_its_axis() {
        let (big, small) = (Length::from_mm(3.0), Length::from_mm(2.0));
        for (under, told) in [
            (0.0, Joint::Touch(true)),
            (4.99e-6, Joint::Touch(true)),
            (5e-6, Joint::Past(false)),
            (0.5, Joint::Past(false)),
            (-5e-6, Joint::Past(true)),
        ] {
            let lie = frame(Point3::new(0.0, 0.0, under));
            let ring = Surface::Torus(Torus::new(lie, big, small, Sense::Forward).unwrap());
            // on the outside of the ring and in its hole
            for out in [1.0, -1.0] {
                let at = Point3::new(3.0 + out * (4.0 - under * under).sqrt(), 0.0, 0.0);
                let met = |way: Vec3| {
                    let line = Line::new(at, way).unwrap();
                    at_joint(&ring, (&line, 0.0), end(Vec3::X * out, true))
                };
                assert_eq!(met(Vec3::Z), Some(told), "{under}, {out}");
                for across in [Vec3::Y, Vec3::new(0.0, 0.6, 0.8)] {
                    assert_eq!(met(across), None, "{under}, {out}");
                }
            }
        }
    }

    /// Among places apart one not told is never the corner, and never hidden by one farther off.
    #[test]
    fn a_place_not_told_does_not_win() {
        use scx_surface::Contact::{Crossing as Cross, Tangent as Touch};
        let (alike, other) = (Some(true), Some(false));
        let formed = (true, false);
        // told alike beside a nearer touch and the other way's: the touch is said to give way
        let hits = [(1.0, Touch, None), (2.0, Cross, other), (3.0, Cross, alike)];
        assert_eq!(weighed(&hits, formed), (vec![1.0, 3.0], true, false));
        // farther off than the one told, and nearer
        let hits = [(1.0, Cross, alike), (2.0, Cross, None)];
        assert_eq!(weighed(&hits, formed), (vec![1.0], true, true));
        let hits = [(1.0, Cross, None), (2.0, Cross, alike), (3.0, Touch, None)];
        assert_eq!(weighed(&hits, formed), (vec![], false, true));
        // two not told; one alone; two at one place
        let hits = [(1.0, Cross, None), (2.0, Cross, None)];
        assert_eq!(weighed(&hits, formed), (vec![], false, true));
        assert_eq!(weighed(&hits[..1], formed), (vec![1.0], false, false));
        let hits = [(1.0, Cross, None), (1.000_001, Cross, None)];
        assert_eq!(weighed(&hits, formed).0, vec![1.0, 1.000_001]);
        // Review 1404R: near a common third is not near each other, whatever the order they come in.
        let three = |by: f64| [(0.0, Cross, None), (-by, Cross, None), (by, Cross, alike)];
        for order in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            let old = Point3::new(-7.5e-6, 0.0, 0.0);
            let far = weighed_at(old, &order.map(|i| three(7.5e-6)[i]), formed);
            assert_eq!(far, (vec![], false, true), "{order:?}");
            let (kept, crossed, near) = weighed_at(old, &order.map(|i| three(4e-6)[i]), formed);
            assert_eq!((kept.len(), crossed, near), (3, true, false), "{order:?}");
        }
        // on a section in doubt only one told alike
        let hits = [(1.0, Touch, None), (2.0, Cross, None)];
        assert_eq!(weighed(&hits, (true, true)), (vec![], false, true));
        let hits = [(1.0, Touch, None), (2.0, Cross, alike)];
        assert_eq!(weighed(&hits, (true, true)), (vec![2.0], true, false));
    }
}
