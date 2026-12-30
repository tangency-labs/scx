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
//! one point, which does not say how near the next place is.
//!
//! Between places passed alike (a line through a ring) the choice is as before. Nothing is told where
//! the old corner was a touch, and nothing in an inward shell, whose edges may have shrunk past
//! nothing. Where the old corner is told, a new place that is not does not win over another that lies
//! apart from it, nor on a section that was itself not told from another ([`Work::doubted`]): the
//! corner is refused ([`GapCause::NearTouch`]).
//!
//! The pin has the same rule (solidcore #39009): `n1 x n2 . n3` at a corner, `t . n3` at a seam.

use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::domain::ParamDomain;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::{Contact, IntersectionCurve};
use scx_ssi::general::Implicit;
use scx_surface::Surface;

use super::{Crossing, GapCause, HitContact, SIDES, SQUARE, Work, absent, shared_corner};
use crate::error::LocalError;

/// The corner a curve is asked at: the vertex, the two faces of the curve's edge (one twice for a
/// seam) and the face it crosses, and the edge.
pub(super) type Corner = (VertexId, [FaceId; 3], EdgeId);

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
    let (first, last) = match c.domain() {
        ParamDomain::Bounded(d) => (d.min(), d.max()),
        ParamDomain::AtLeast { from, .. } => (from, f64::INFINITY),
        ParamDomain::AtMost { to, .. } => (f64::NEG_INFINITY, to),
        _ => (f64::NEG_INFINITY, f64::INFINITY),
    };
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
    fn spend(&mut self, n: u64) -> Result<(), LocalError> {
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
        let doubted = self.doubted.contains(&e);
        let (told, formed) = match self.told_alike(c, hits, old, corner)? {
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
            (way, passed.map(|passed| passed == with))
        } else {
            let foot = self.feet.invert(c, old, None, self.budget, self.stop)?;
            let from = foot.foot().at;
            (Way::Own, self.passes((c, from), (of_t, on_t))?)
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
        Ok(Some((told, formed)))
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
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Cylinder, Plane, Sphere};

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
                    let line = Curve::Line(scx_curve::Line::new(p, Vec3::Z).unwrap());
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
