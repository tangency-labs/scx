// Written for solidcorex. Apache-2.0.
//! Whether all that a face can touch another with was its own before the move ([`Now::covered`]), read
//! from the edges of the face now and of the one it was: nothing is taken from places alone.
//!
//! On one surface, a face is what its edges bound. Where the stretches of edges that went and those that came stand
//! clear of what the touch can reach, the two faces are the same there. Where a stretch does not, on a flat face:
//! one that went may not lie in the face now (a gap closed), and one that came must lie in the face that was
//! (a piece cut away). What is not shown so is not covered.
//!
//! No stretch is passed over for being short: a loop of many short sides bounds a hole as well as one of a few long ones.
//! What rounding leaves at common ends is left out ([`Rounding`]), all of it together no wider than one place may be off.

use scx_brep::{Brep, Edge, EdgeShape, Face};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, round_down};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Held, crossing, exact, largest, length, on_face, step, way};
use crate::error::OffsetError;

/// The directions read at most.
const WAYS: usize = 24;

/// One use of an edge that bounds a face: an edge used twice by it bounds nothing of it.
pub(super) struct Side<'a> {
    pub(super) curve: &'a Curve,
    pub(super) over: [f64; 2],
    /// Whether the face runs along it the way its parameter grows.
    pub(super) forward: bool,
}

/// A stretch of an edge.
#[derive(Clone, Copy)]
pub(super) struct Stretch<'a> {
    pub(super) curve: &'a Curve,
    pub(super) over: [f64; 2],
}

impl Stretch<'_> {
    /// The two ends of a straight one.
    fn line(&self) -> Option<[Point3; 2]> {
        matches!(self.curve, Curve::Line(_)).then(|| self.over.map(|t| self.curve.point(t)))
    }

    /// The length of a straight one, from the line's stored direction and the parameters: two points of a line far from the
    /// origin round to one.
    fn length(&self) -> Option<Ivl> {
        let Curve::Line(line) = self.curve else {
            return None;
        };
        let [a, b] = self.over;
        Some(length(exact(line.direction())) * Ivl::difference(b, a))
    }

    /// Whether two of its points are shown to be further than `reach` apart.
    fn is_long(&self, reach: f64) -> bool {
        if let Some(l) = self.length() {
            return l.lo > reach;
        }
        let [a, b] = self.over;
        let [from, middle, end] =
            [a, 0.5 * (a + b), b].map(|t| self.curve.point_over(Ivl::from(t)));
        [middle, end]
            .into_iter()
            .any(|p| length(p - from).lo > reach)
    }

    /// No less than the distance between any two points of it.
    fn wide(&self) -> f64 {
        if let Some(l) = self.length() {
            return l.hi;
        }
        let [a, b] = self.over;
        let Some((hull, r)) = self.curve.hull_points(a, b) else {
            return f64::INFINITY;
        };
        let Some(&from) = hull.first() else {
            return f64::INFINITY;
        };
        let far = hull.iter().map(|&p| length(way(from, p, 2. * r)).hi);
        2. * far.fold(0., f64::max)
    }

    /// No less than its largest height along `n`.
    fn top(&self, n: Vec3) -> f64 {
        let [a, b] = self.over;
        let hull = self.curve.hull_points(a, b);
        let of = |p: Point3, r: f64| height(n, p, r).hi;
        hull.map_or(f64::INFINITY, |(all, r)| {
            (all.into_iter().map(|p| of(p, r))).fold(f64::NEG_INFINITY, f64::max)
        })
    }

    /// Whether the boxes of the two are shown to be further apart than `reach`.
    fn apart(&self, other: &Self, reach: f64) -> bool {
        [Vec3::X, Vec3::Y, Vec3::Z].into_iter().any(|n| {
            let clear = |a: &Self, b: &Self| a.top(n) + b.top(-n) < -reach;
            clear(self, other) || clear(other, self)
        })
    }
}

/// What may still be left out for rounding, as a width: the sum over all that is left out bounds it, so nothing that those pieces
/// close off together is wider. What is left is rounded down.
pub(super) struct Rounding(pub(super) f64);

impl Rounding {
    /// Whether a piece no wider than `wide` may be left out, and then it is counted.
    fn takes(&mut self, wide: f64) -> bool {
        let takes = wide <= self.0;
        if takes && wide > 0. {
            self.0 = round_down(self.0 - wide);
        }
        takes
    }
}

/// The height of `p`, known to `rounding` in each coordinate, along `n`.
fn height(n: Vec3, p: Point3, rounding: f64) -> Ivl {
    way(Point3::new(0., 0., 0.), p, rounding).dot(exact(n))
}

fn sides<'a>(face: Face<'a>) -> Vec<Side<'a>> {
    let twice = |e: Edge<'_>| e.fins().filter(|f| f.face == face.id()).count() > 1;
    let of = |u: scx_brep::Use<'a>| match u.edge().shape() {
        EdgeShape::Curve { curve, interval } if !twice(u.edge()) => Some(Side {
            curve,
            over: [interval.min(), interval.max()],
            forward: u.sense() == Sense::Forward,
        }),
        _ => None,
    };
    face.uses().filter_map(of).collect()
}

/// The part of `one` that `other` runs along the same way, the face on the same side: of one curve, or two lines within
/// `reach` of each other there.
fn shared(one: &Side<'_>, other: &Side<'_>, reach: f64) -> Option<[f64; 2]> {
    let [lo, hi] = one.over;
    if one.curve == other.curve {
        let both = [lo.max(other.over[0]), hi.min(other.over[1])];
        return (one.forward == other.forward && both[0] < both[1]).then_some(both);
    }
    let (Curve::Line(mine), Curve::Line(its)) = (one.curve, other.curve) else {
        return None;
    };
    // all from the first line's origin, enclosed: what is shared is shown to be
    let (u, v) = (exact(mine.direction()), exact(its.direction()));
    let from = way(mine.origin(), its.origin(), 0.);
    let along = u.dot(v);
    let same = if along.lo > 0. {
        true
    } else if along.hi < 0. {
        false
    } else {
        return None;
    };
    if same != (one.forward == other.forward) {
        return None;
    }
    let on = |t: f64| (from + v * Ivl::from(t)).dot(u) / u.dot(u);
    let [p, q] = other.over.map(on);
    let (first, last) = if same { (p, q) } else { (q, p) };
    let both = [lo.max(first.hi), hi.min(last.lo)];
    let run = Stretch {
        curve: one.curve,
        over: both,
    };
    if !(both[0] < both[1] && run.is_long(reach)) {
        return None;
    }
    let near = both.iter().all(|&t| {
        let to = u * Ivl::from(t) - from;
        let k = (to.dot(v) / v.dot(v)).mid();
        let k = k.clamp(other.over[0], other.over[1]);
        length(to - v * Ivl::from(k)).hi <= reach
    });
    near.then_some(both)
}

/// The stretches of `of` that no side of `by` shares, but for what `rounding` takes at the end of a shared one; and whether one
/// is shared.
pub(super) fn less<'a>(
    of: &[Side<'a>],
    by: &[Side<'_>],
    reach: f64,
    rounding: &mut Rounding,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Stretch<'a>>, bool), OffsetError> {
    let (mut left, mut any) = (Vec::new(), false);
    for one in of {
        let mut rest = vec![one.over];
        let mut met = false;
        for other in by {
            step(budget, stop, 1)?;
            let Some([a, b]) = shared(one, other, reach) else {
                continue;
            };
            let cut = |[lo, hi]: [f64; 2]| [[lo, hi.min(a)], [lo.max(b), hi]];
            rest = rest.into_iter().flat_map(cut).collect();
            rest.retain(|[lo, hi]| lo < hi);
            let run = Stretch {
                curve: one.curve,
                over: [a, b],
            };
            met = true;
            any |= run.is_long(4. * reach);
        }
        let of = |over| Stretch {
            curve: one.curve,
            over,
        };
        let rest = rest.into_iter().map(of);
        left.extend(rest.filter(|s| !(met && rounding.takes(s.wide()))));
    }
    Ok((left, any))
}

/// The points a net is drawn by, if all its weights are positive: their hull holds it.
fn drawn(s: &Surface) -> Option<Vec<Point3>> {
    let Surface::Nurbs(net) = s else {
        return None;
    };
    let good = net
        .weights()
        .is_none_or(|w| w.points().iter().all(|&w| w > 0.));
    let points = net.points().points().iter();
    good.then(|| points.map(|&p| Point3::from_array(p)).collect())
}

/// A point of `s` and its unit normal if it is flat, a net to a thousandth of `reach`: its edges then hold all of a face on it
/// in their hull.
fn level(s: &Surface, reach: f64) -> Option<(Point3, Vec3)> {
    if let Surface::Plane(p) = s {
        return Some((p.frame().origin(), p.frame().z().as_vec()));
    }
    let all = drawn(s)?;
    let &o = all.first()?;
    let far = |of: &dyn Fn(Vec3) -> f64| {
        let most = |a: Vec3, b: &Point3| if of(*b - o) > of(a) { *b - o } else { a };
        all.iter().fold(Vec3::ZERO, most)
    };
    let u = far(&Vec3::length);
    let n = u.cross(far(&|w| u.cross(w).length()));
    let l = n.length();
    let on = |&p: &Point3| (p - o).dot(n).abs() <= 1e-3 * reach * l;
    (l > 0. && all.iter().all(on)).then(|| (o, n * (1. / l)))
}

/// Whether the face `now` lies on the surface `was`: the same, or both flat and one plane to a few thousandths of `reach` over
/// the face (a side that a move makes longer is a net of its own).
fn same_place(now: Face<'_>, was: &Surface, reach: f64) -> bool {
    if now.surface() == was {
        return true;
    }
    let (Some((p, m)), Some((o, n))) = (level(now.surface(), reach), level(was, reach)) else {
        return false;
    };
    let Some(b) = now.bounding_box() else {
        return false;
    };
    let long = b.min().distance(b.max()) + p.distance(b.min());
    let off = way(o, p, 0.).dot(exact(n)).mag();
    off + m.cross(n).length() * long <= 1e-3 * reach
}

/// A face of the body a move made, and the face of another shell that it touches.
pub(super) struct Now<'a> {
    pub(super) made: &'a Brep,
    pub(super) face: Face<'a>,
    pub(super) other: Face<'a>,
    /// A place of the touch.
    pub(super) at: Point3,
    /// How far apart the two may be there.
    pub(super) allowed: f64,
}

impl Now<'_> {
    /// Whether every place where the face can touch the other is on `was`, the face of `body` it was, to within
    /// what is allowed.
    ///
    /// The touch lies in each half space that holds one of the two faces. A flat face, a cylinder's, a cone's or a ball's
    /// is in one piece within a half space, so where no edge that went or came enters one, the face there is
    /// all on `was` or none of it, and one place tells. A face of any kind is in one piece itself: where no edge
    /// that went enters it, and it kept a stretch of one, it is a part of `was`.
    pub(super) fn covered(
        &self,
        body: &Brep,
        was: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let (surface, reach) = (self.face.surface(), self.allowed);
        if !same_place(self.face, was.surface(), reach) {
            return Ok(false);
        }
        let (now, before) = (sides(self.face), sides(was));
        let mut rounding = Rounding(reach);
        let (came, kept) = less(&now, &before, reach, &mut rounding, budget, stop)?;
        let (gone, _) = less(&before, &now, reach, &mut rounding, budget, stop)?;
        if came.is_empty() && gone.is_empty() {
            return Ok(true);
        }
        let ways = self.ways();
        step(budget, stop, ways.len() * (now.len() + before.len()))?;
        // the lowest of the face, and of what the touch can reach
        let low = |f: Face<'_>, n: Vec3| lowest(f, n, reach);
        let lows: Vec<_> = (ways.iter())
            .map(|&n| {
                let own = low(self.face, n);
                (n, own, own.max(low(self.other, n) - reach))
            })
            .collect();
        let past = |s: &Stretch<'_>, (n, _, touch): &(Vec3, f64, f64)| s.top(*n) < touch - reach;
        let level = level(surface, reach);
        let flat = level.is_some();
        // Whether the surface leaves every plane across `n` at a slope, so that no more of the face than a strip along its
        // boundary is within a few times `reach` of the lowest. Elsewhere a stretch at that height may run through the face.
        let slopes = |n: Vec3| match (level, surface) {
            (Some((_, m)), _) => n.cross(m).length() > 0.5,
            (_, Surface::Cylinder(c)) => n.cross(c.frame().z().as_vec()).length() < 1e-6,
            _ => false,
        };
        let outside = |s: &Stretch<'_>| {
            let below = |(n, own, _): &(Vec3, f64, f64)| {
                let most = if slopes(*n) { own + reach } else { own - reach };
                s.top(*n) <= most
            };
            lows.iter().any(below)
        };
        // what went and does not enter the face now
        let mut open = Vec::new();
        for s in &gone {
            step(budget, stop, lows.len())?;
            if !(outside(s) || flat && self.clear_of(s, &now, &mut rounding, budget, stop)?) {
                open.push(*s);
            }
        }
        if kept && open.is_empty() {
            return Ok(true);
        }
        if !matches!(
            on_face(body, was.id(), self.at, reach, budget, stop)?,
            Held::On(_)
        ) {
            return Ok(false);
        }
        step(budget, stop, lows.len() * (gone.len() + came.len()))?;
        if flat {
            open.retain(|s| !lows.iter().any(|w| past(s, w)));
            if !open.is_empty() {
                return Ok(false);
            }
            for s in came.iter().filter(|s| !lows.iter().any(|w| past(s, w))) {
                if !within(s, body, (was, &before), reach, &mut rounding, budget, stop)? {
                    return Ok(false);
                }
            }
            return Ok(true);
        }
        let round = matches!(
            surface,
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
        );
        Ok(round && (lows.iter()).any(|w| gone.iter().chain(&came).all(|s| past(s, w))))
    }

    /// Whether the two can touch only within a few times what is allowed of one place: the boxes of the two along some three
    /// directions, near square to each other, overlap by no more.
    pub(super) fn is_spot(&self) -> bool {
        let reach = self.allowed;
        let low = |n: Vec3| lowest(self.face, n, reach).max(lowest(self.other, n, reach) - reach);
        let mut thin: Vec<Vec3> = Vec::new();
        for n in self.ways().into_iter().step_by(2) {
            if thin.iter().all(|m| m.dot(n).abs() < 0.5) && -low(-n) - low(n) <= 4. * reach {
                thin.push(n);
            }
        }
        matches!(thin[..], [a, b, c, ..] if a.cross(b).dot(c).abs() > 0.5)
    }

    /// The directions the half spaces are read along, both ways: the axes, those of flat faces and cylinders, and those
    /// of straight edges.
    fn ways(&self) -> Vec<Vec3> {
        let mut all = vec![Vec3::X, Vec3::Y, Vec3::Z];
        let mut add = |n: Vec3| {
            if 2 * all.len() < WAYS && all.iter().all(|a| a.cross(n).length() > 1e-6) {
                all.push(n);
            }
        };
        for f in [self.face, self.other] {
            match f.surface() {
                Surface::Plane(s) => add(s.frame().z().as_vec()),
                Surface::Cylinder(s) => add(s.frame().z().as_vec()),
                _ => {}
            }
            for s in sides(f) {
                if let Curve::Line(_) = s.curve {
                    let [a, b] = s.over.map(|t| s.curve.point(t));
                    let l = (b - a).length();
                    if l > 0. {
                        add((b - a) * (1. / l));
                    }
                }
            }
        }
        all.into_iter().flat_map(|n| [n, -n]).collect()
    }

    /// Whether the straight stretch `s` shows to lie nowhere in the flat face, whose sides are `now`.
    fn clear_of(
        &self,
        s: &Stretch<'_>,
        now: &[Side<'_>],
        rounding: &mut Rounding,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let Some(places) = places(s, now, self.allowed, rounding, budget, stop)? else {
            return Ok(false);
        };
        for p in places {
            if !matches!(
                on_face(self.made, self.face.id(), p, self.allowed, budget, stop)?,
                Held::Off
            ) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// No more than the lowest height of `f` along `n`.
fn lowest(f: Face<'_>, n: Vec3, reach: f64) -> f64 {
    let flat = level(f.surface(), reach).is_some();
    let hull = largest(f, flat, |p, r| -height(n, p, r)).map_or(f64::NEG_INFINITY, |far| -far);
    let corner = |b: scx_num::extent3d::Extent3d| {
        let of = |n: f64, lo: f64, hi: f64| if n < 0. { hi } else { lo };
        let (lo, hi) = (b.min(), b.max());
        let p = Point3::new(
            of(n.x, lo.x, hi.x),
            of(n.y, lo.y, hi.y),
            of(n.z, lo.z, hi.z),
        );
        height(n, p, 0.).lo
    };
    f.bounding_box().map_or(hull, |b| hull.max(corner(b)))
}

/// A place in each piece of the straight stretch `s` between the places where it meets one of `sides`, but for the pieces of
/// one that is cut which `rounding` takes; none where that is not known, a bent side near it.
pub(super) fn places(
    s: &Stretch<'_>,
    sides: &[Side<'_>],
    reach: f64,
    rounding: &mut Rounding,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Point3>>, OffsetError> {
    let Some([a, b]) = s.line() else {
        return Ok(None);
    };
    let u = b - a;
    let mut cuts = vec![0., 1.];
    for side in sides {
        step(budget, stop, 1)?;
        let side = Stretch {
            curve: side.curve,
            over: side.over,
        };
        let Some(r) = side.line() else {
            if side.apart(s, reach) {
                continue;
            }
            return Ok(None);
        };
        cuts.extend(crossing([a, b], r, reach));
        for p in r {
            let t = ((p - a).dot(u) / u.dot(u)).clamp(0., 1.);
            if (a + u * t).distance(p) <= reach {
                cuts.push(t);
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    let whole = Ivl::new(0., s.wide());
    let mut all = Vec::new();
    for (&s, &t) in cuts.iter().zip(cuts.iter().skip(1)) {
        let cut = s > 0. || t < 1.;
        if !(cut && rounding.takes((Ivl::difference(t, s) * whole).hi)) {
            all.push(a + u * (0.5 * (s + t)));
        }
    }
    Ok(Some(all))
}

/// Whether the straight stretch `s` is shown to lie in the flat face `was` of `body`, whose sides are `before`, along
/// none of them.
fn within(
    s: &Stretch<'_>,
    body: &Brep,
    (was, before): (Face<'_>, &[Side<'_>]),
    reach: f64,
    rounding: &mut Rounding,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let Some(places) = places(s, before, reach, rounding, budget, stop)? else {
        return Ok(false);
    };
    for p in places {
        if !matches!(
            on_face(body, was.id(), p, reach, budget, stop)?,
            Held::On(_)
        ) {
            return Ok(false);
        }
        for side in before {
            step(budget, stop, 1)?;
            // a bent one is clear of all of `s`
            if let Curve::Line(_) = side.curve {
                let [a, b] = side.over.map(|t| side.curve.point(t));
                let (u, l) = (b - a, (b - a).dot(b - a));
                let t = if l > 0. { (p - a).dot(u) / l } else { 0. };
                if (a + u * t.clamp(0., 1.)).distance(p) <= reach {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}
