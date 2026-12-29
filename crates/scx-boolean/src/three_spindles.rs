// Written for solidcorex. Apache-2.0.
//! Where the edge two spindles meet along crosses a third spindle (PF11523).
//!
//! Such an edge is a fitted curve, up to its recorded accuracy off the two walls' own section. Where
//! it runs shallow to the third wall, its crossing with that wall slides along it by that distance
//! over the sine of the angle: an edge `7e-7` mm off crossed a wall `1.4e-5` mm from the place where
//! the three walls meet. Two spindles joined with a copy of themselves turned about their common
//! centre have four walls through one point, at every turn, and each pair's edge crosses the other
//! two walls there. The crossings, each slid its own way, were one place at most turns, and at a turn
//! of 200 degrees three places `1.0e-5` to `1.6e-5` mm apart, the pieces between them running over
//! each other.
//!
//! The place itself is not shallow: it is where three tori meet, each known by its definition. So the
//! crossing is put there, at the edge's nearest point to it, under both proof modes alike and only
//! where each of these is proved; else it stays where it was found:
//!
//! - the three walls meet in a small box ([`common`]): Krawczyk's test, with what each wall may stand
//!   off its torus in the values, and each wall shown to run on past the box ([`Wall::covers`]), so it
//!   is the walls that meet and not their tori alone;
//! - the edge passes there within the reach, and the whole piece of it between the two places lies
//!   within the reach of the third wall ([`lies_along`]): it is one crossing, met farther on;
//! - no other crossing comes to that place or lies on the way ([`kept_apart`]), whatever became of
//!   that one.
//!
//! A wall here is the whole surface, its generator over its range; that the place is on the third face
//! is asked of its foot there. The foot on the edge owes what every point placed on a fitted edge by its foot does
//! ([`EdgeFoot::owed`](crate::geom::EdgeFoot)); it is handed on with the crossing.

use scx_algo::krawczyk::{inverse3, krawczyk_region};
use scx_brep::{Edge, Face};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Contact as HitContact, CurveSurfaceHit, Definition, Generator, SpindleTorus, Surface, TorusPart,
};

use crate::error::BooleanError;
use crate::geom::{Operands, Side, edge_foot_by_span};

/// The most Newton steps: from a place `1e-4` mm off, two reach rounding.
const STEPS: usize = 8;

/// The least determinant of the three unit normals a place is solved at: below it the walls'
/// rounding, some `1e-14` mm, would move the place by `1e-10` mm and more.
const LEAST: f64 = 1e-4;

/// The share of the reach the box proved to hold the place may be wide from its middle: the crossing
/// goes to the middle.
const SHARE: f64 = 1.0 / 16.0;

/// The most parts the piece between the two places is read in.
const PARTS: usize = 64;

/// The most knot spans one part of it is read over: a part over more is halved unread, so what is read
/// is bounded and a stop is asked between.
const SPANS: usize = 64;

/// A spindle's surface: its torus and how far round the torus's tube its generator is proved to run.
#[derive(Clone, Copy, Debug)]
struct Wall {
    torus: SpindleTorus,
    /// The sines of the tube's angle ([`rise`]) between which the wall has a point at every one, with
    /// room for what it may stand off the torus.
    from: f64,
    to: f64,
}

impl Wall {
    /// The wall of `s`; `None` where that is no lemon part of a spindle torus: a lemon's tube turns by
    /// less than half a turn from end to end, so a generator that starts at one angle and ends at
    /// another passes every angle between.
    ///
    /// Its poles are paid for before they are read.
    fn of(s: &Surface, budget: &mut Budget, stop: &Stop) -> Result<Option<Self>, BooleanError> {
        let Some(r) = revolved(s) else {
            return Ok(None);
        };
        let generator = r.generator();
        let poles = match &generator {
            Generator::Nurbs(n) => n.points().len(),
            _ => 0,
        };
        // three times: the circle recovered from them, the distance to it measured, the ends read
        pay(1 + 3 * poles, budget, stop)?;
        let range = r.range();
        let across = Extent1d::point(0.0);
        let Some(whole) = across.map(|u| Extent2d::from_intervals(u, range)) else {
            return Ok(None);
        };
        let Some(torus) = r
            .spindle_torus(&whole)
            .filter(|t| t.part == TorusPart::Lemon)
        else {
            return Ok(None);
        };
        let end = |v: f64| {
            let p = if let Generator::Nurbs(n) = &generator {
                Curve::Nurbs(n.clone()).point_over(Ivl::from(v))
            } else {
                let at = Extent2d::from_bounds(0.0, v, 0.0, v)?;
                let p = s.swept_jet_over(at)?.p;
                Point3::new(p.x, p.y, p.z)
            };
            rise(&torus, [p.x, p.y, p.z])
        };
        let (Some(a), Some(b)) = (end(range.min()), end(range.max())) else {
            return Ok(None);
        };
        // The rim about the wall's own axis, and the wall where its foot on the torus is at an end:
        // each within `within` of the torus's own there, so by an angle of twice that over the tube.
        let room = (Ivl::from(4.0 * torus.within) / Ivl::from(torus.minor)).hi;
        let (low, high) = if a.mid() <= b.mid() { (a, b) } else { (b, a) };
        let (from, to) = (round_up(low.hi + room), -round_up(room - high.lo));
        Ok((4.0 * torus.within < torus.minor && from < to).then_some(Self { torus, from, to }))
    }

    /// Whether the wall runs past every point of the box `p` on both sides: it then has a point on the
    /// normal of the torus through each, within `within` of the torus, and parts the points farther out
    /// than that from those farther in.
    fn covers(&self, p: [Ivl; 3]) -> bool {
        rise(&self.torus, p).is_some_and(|a| self.from < a.lo && a.hi < self.to)
    }
}

/// Charges `units`, `stop` asked first.
fn pay(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    stop.check()?;
    budget.charge(units as u64)?;
    Ok(())
}

/// How far `p` stands off the part of `t`, signed, and the unit normal there; `None` on its axis and
/// at its tube's centre.
fn off(t: &SpindleTorus, p: Point3) -> Option<(f64, Vec3)> {
    let axis = t.axis * (1.0 / t.axis.length());
    let d = p - t.origin;
    let h = d.dot(axis);
    let out = d - axis * h;
    let rho = out.length();
    let ring = match t.part {
        TorusPart::Apple => rho - t.major,
        TorusPart::Lemon => rho + t.major,
    };
    let tube = fmath::hypot(ring, h);
    if !(rho > 0.0 && tube > 0.0) {
        return None;
    }
    let n = out * (ring / (rho * tube)) + axis * (h / tube);
    Some((tube - t.minor, n))
}

/// [`off`] over every point of the box `p`, enclosed; `None` where the box is not clear of the axis
/// and of the tube's centre circle.
fn off_over(t: &SpindleTorus, p: [Ivl; 3]) -> Option<(Ivl, [Ivl; 3])> {
    let dot = |a: [Ivl; 3], b: [Ivl; 3]| {
        let ([ax, ay, az], [bx, by, bz]) = (a, b);
        ax * bx + ay * by + az * bz
    };
    let length = |a: [Ivl; 3]| {
        let [x, y, z] = a.map(Ivl::square);
        (x + y + z).sqrt()
    };
    let each = |f: &dyn Fn(usize) -> Option<Ivl>| Some([f(0)?, f(1)?, f(2)?]);
    let axis = [t.axis.x, t.axis.y, t.axis.z].map(Ivl::from);
    let unit = length(axis);
    let axis = axis.map(|x| x / unit);
    let from = [t.origin.x, t.origin.y, t.origin.z];
    let d = each(&|i| Some(*p.get(i)? - Ivl::from(*from.get(i)?)))?;
    let h = dot(d, axis);
    let out = each(&|i| Some(*d.get(i)? - *axis.get(i)? * h))?;
    let rho = length(out);
    let major = Ivl::from(t.major);
    let ring = match t.part {
        TorusPart::Apple => rho - major,
        TorusPart::Lemon => rho + major,
    };
    let tube = (ring.square() + h.square()).sqrt();
    if !(rho.lo > 0.0 && tube.lo > 0.0) {
        return None;
    }
    let (o, a) = (ring / (rho * tube), h / tube);
    let n = each(&|i| Some(*out.get(i)? * o + *axis.get(i)? * a))?;
    Some((tube - Ivl::from(t.minor), n))
}

/// The sine of the angle round the tube of the lemon `t` at which each point of `p` is seen from the
/// tube's centre, enclosed: -1 to 1 from one end of the axis to the other, and every point of the lemon
/// at its own height. The box may hold a point of the axis.
fn rise(t: &SpindleTorus, p: [Ivl; 3]) -> Option<Ivl> {
    let [x, y, z] = p;
    let d = [
        x - Ivl::from(t.origin.x),
        y - Ivl::from(t.origin.y),
        z - Ivl::from(t.origin.z),
    ];
    let axis = [t.axis.x, t.axis.y, t.axis.z].map(Ivl::from);
    let length = |a: [Ivl; 3]| {
        let [x, y, z] = a.map(Ivl::square);
        (x + y + z).sqrt()
    };
    let unit = length(axis);
    let [ax, ay, az] = axis.map(|x| x / unit);
    let [dx, dy, dz] = d;
    let h = dx * ax + dy * ay + dz * az;
    let ring = length([dx - ax * h, dy - ay * h, dz - az * h]) + Ivl::from(t.major);
    let tube = (ring.square() + h.square()).sqrt();
    (tube.lo > 0.0).then(|| h / tube)
}

/// The point Newton's steps from `p` come to for the three parts, a candidate only.
fn meet(tori: [&SpindleTorus; 3], p: Point3) -> Option<Point3> {
    // By the smallest: a large wall's own rounding ends its steps, never its size.
    let size = tori.iter().map(|t| t.minor).fold(f64::INFINITY, f64::min);
    let mut at = p;
    for _ in 0..STEPS {
        let [(da, a), (db, b), (dc, c)] = [off(tori[0], at)?, off(tori[1], at)?, off(tori[2], at)?];
        let det = a.dot(b.cross(c));
        if det.abs() < LEAST {
            return None;
        }
        let step = (b.cross(c) * da + c.cross(a) * db + a.cross(b) * dc) * (-1.0 / det);
        at += step;
        // NaN never settles, and the steps end.
        if step.length() <= 1e-13 * size {
            break;
        }
    }
    at.is_finite().then_some(at)
}

/// A place the three walls are proved to share and how far from it theirs may be, near the one
/// Newton's steps reach from `p`; `None` where they do not meet, or it is not settled.
///
/// Krawczyk's test on the signed distances from the three tori, each widened by twice what its wall may
/// stand off its torus. Where the wall covers the box ([`Wall::covers`]) it parts the shell of that
/// thickness about the torus from side to side, so some continuous function is nought on the wall alone
/// and nowhere farther than that from the torus's distance. With these three, `x - C F(x)` carries the
/// box into itself too, and its fixed point is on all three walls. A wall that ends short of the box, or
/// in it, proves nothing.
fn common(
    walls: [&Wall; 3],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, f64)>, BooleanError> {
    pay(STEPS, budget, stop)?;
    let tori = walls.map(|w| &w.torus);
    let Some(at) = meet(tori, p) else {
        return Ok(None);
    };
    let [Some((_, a)), Some((_, b)), Some((_, c))] = tori.map(|t| off(t, at)) else {
        return Ok(None);
    };
    if a.dot(b.cross(c)).abs() < LEAST {
        return Ok(None);
    }
    let columns = [
        Vec3::new(a.x, b.x, c.x),
        Vec3::new(a.y, b.y, c.y),
        Vec3::new(a.z, b.z, c.z),
    ];
    let Some(inverse) = inverse3(columns) else {
        return Ok(None);
    };
    let read = |x: [Ivl; 3]| {
        let [a, b, c] = tori.map(|t| off_over(t, x));
        Some([a?, b?, c?])
    };
    let value = |x: [Ivl; 3]| {
        let Some(on) = read(x) else {
            return Ok(None);
        };
        let [a, b, c] = tori.map(|t| Ivl::new(-2.0 * t.within, 2.0 * t.within));
        let [(da, _), (db, _), (dc, _)] = on;
        Ok(Some([da + a, db + b, dc + c]))
    };
    let jacobian = |x: [Ivl; 3]| {
        pay(1, budget, stop)?;
        Ok(read(x).map(|[(_, a), (_, b), (_, c)]| {
            let ([ax, ay, az], [bx, by, bz], [cx, cy, cz]) = (a, b, c);
            [[ax, bx, cx], [ay, by, cy], [az, bz, cz]]
        }))
    };
    let start = [at.x, at.y, at.z];
    let proved = krawczyk_region::<BooleanError, _, _, 3>(start, inverse, value, jacobian)?;
    // The whole box the test ran on: the fixed point is found over it.
    let proved = proved.filter(|r| walls.iter().all(|w| w.covers(r.region)));
    Ok(proved.map(|r| {
        let [x, y, z] = r.root;
        let mid = Point3::new(x.mid(), y.mid(), z.mid());
        let far = |i: Ivl, m: f64| (i - Ivl::from(m)).mag();
        let [x, y, z] = [far(x, mid.x), far(y, mid.y), far(z, mid.z)];
        (mid, round_up(round_up(x + y) + z))
    }))
}

/// How many knot spans of `curve` the run from `a` to `b` meets, two binary searches.
fn spans(curve: &Curve, a: f64, b: f64) -> usize {
    let Curve::Nurbs(n) = curve else {
        return 1;
    };
    let knots = n.knots();
    let first = knots.partition_point(|&k| k <= a);
    1 + knots.partition_point(|&k| k < b).saturating_sub(first)
}

/// Whether `curve` is proved within `reach` of `wall` all the way between its parameters `a` and `b`,
/// read in [`PARTS`] parts of [`SPANS`] knot spans at most, each paid for by its spans.
fn lies_along(
    curve: &Curve,
    (a, b): (f64, f64),
    wall: &Wall,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let mut open = vec![(a.min(b), a.max(b))];
    let mut read = 0;
    while let Some((a, b)) = open.pop() {
        if a >= b {
            continue;
        }
        read += 1;
        if read > PARTS {
            return Ok(false);
        }
        let count = spans(curve, a, b);
        let read_whole = count <= SPANS;
        pay(if read_whole { count } else { 1 }, budget, stop)?;
        let holds = read_whole && {
            let p = curve.enclose_over(a, b);
            let p = [p.x, p.y, p.z];
            off_over(&wall.torus, p)
                .is_some_and(|(d, _)| round_up(d.mag() + wall.torus.within) <= reach)
                && wall.covers(p)
        };
        if !holds {
            let m = 0.5 * (a + b);
            if !(a < m && m < b) {
                return Ok(false);
            }
            open.extend([(a, m), (m, b)]);
        }
    }
    Ok(true)
}

/// The crossings among `hits` inside `interval`, with their places in the list.
fn crossings(
    hits: &[CurveSurfaceHit],
    interval: &Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(usize, f64, Point3)>, BooleanError> {
    pay(hits.len(), budget, stop)?;
    let inside = |(i, h): (usize, &CurveSurfaceHit)| match *h {
        CurveSurfaceHit::Point {
            t,
            point,
            contact: HitContact::Crossing,
            ..
        } if t > interval.min() && t < interval.max() => Some((i, t, point)),
        _ => None,
    };
    Ok(hits.iter().enumerate().filter_map(inside).collect())
}

/// A crossing's new place.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Move {
    /// Which of the hits.
    hit: usize,
    /// Where it was found.
    from: f64,
    /// Where it goes, on the edge.
    to: f64,
    /// The edge's point there.
    point: Point3,
    /// What the foot owes.
    owed: Option<Owed>,
}

/// `moves` less each that would come within `reach` of another hit, pass one on the way or change
/// place with one: a hit that stays by where it is, one that would move by both its places. It is
/// asked of every pair alike, so the order of `hits` says nothing.
// perf: every move against every hit, paid before; an edge crosses a wall a few times.
fn kept_apart(
    moves: &[Move],
    hits: &[CurveSurfaceHit],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Move>, BooleanError> {
    let mut kept = Vec::with_capacity(moves.len());
    for m in moves {
        pay(hits.len() + moves.len(), budget, stop)?;
        let (low, high) = (m.from.min(m.to), m.from.max(m.to));
        let by_hits = hits.iter().enumerate().all(|(i, h)| {
            i == m.hit
                || match *h {
                    CurveSurfaceHit::Point { t, point, .. } => {
                        point.distance(m.point) > reach && !(low <= t && t <= high)
                    }
                    CurveSurfaceHit::Overlap { t } => t.max() < low || high < t.min(),
                }
        });
        let by_moves = moves.iter().all(|o| {
            o.hit == m.hit
                || (o.point.distance(m.point) > reach && (m.from < o.from) == (m.to < o.to))
        });
        if by_hits && by_moves {
            kept.push(*m);
        }
    }
    Ok(kept)
}

/// The revolution `s` is, by its definition.
fn revolved(s: &Surface) -> Option<&scx_surface::Revolution> {
    match s {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => Some(r),
            _ => None,
        },
        _ => None,
    }
}

/// `hits`, the crossings of the edge `ed` of `side`, over `interval` of `curve`, with `fc` over
/// `over`: each inside the edge put where the edge's two walls and `fc` meet, where all three are
/// lemon parts of spindle tori ([module docs](self)). `reach` is how far edge and face are one place. With
/// them the places in the list, in order, of the crossings put there whose foot on the edge owes a proof.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`]; as [`edge_foot_by_span`].
// perf: three reads of a kind for any NURBS edge. Between two spindles against a third, the three
// definitions, and for each crossing a few steps of a 3 x 3 solve, one Krawczyk test, a foot on the
// edge and on the wall, and the piece between read in a few parts.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
pub(crate) fn placed(
    ops: Operands<'_>,
    (side, ed): (Side, Edge<'_>),
    (curve, interval): (&Curve, &Extent1d),
    (fc, over): (Face<'_>, &Extent2d),
    mut hits: Vec<CurveSurfaceHit>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CurveSurfaceHit>, Vec<usize>), BooleanError> {
    let none = Vec::new();
    if !matches!(curve, Curve::Nurbs(_)) || revolved(fc.surface()).is_none() {
        return Ok((hits, none));
    }
    let mut walls = ed.fins().map(|fin| ops.of(side).face(fin.face));
    let (Some(Some(f)), Some(Some(g)), None) = (walls.next(), walls.next(), walls.next()) else {
        return Ok((hits, none));
    };
    if revolved(f.surface()).is_none() || revolved(g.surface()).is_none() {
        return Ok((hits, none));
    }
    let found = crossings(&hits, interval, budget, stop)?;
    if found.is_empty() {
        return Ok((hits, none));
    }
    let Some(c) = Wall::of(fc.surface(), budget, stop)? else {
        return Ok((hits, none));
    };
    let Some(a) = Wall::of(f.surface(), budget, stop)? else {
        return Ok((hits, none));
    };
    let Some(b) = Wall::of(g.surface(), budget, stop)? else {
        return Ok((hits, none));
    };
    let mut moves = Vec::new();
    for (hit, from, point) in found {
        let Some((at, wide)) = common([&a, &b, &c], point, budget, stop)? else {
            continue;
        };
        if wide > SHARE * reach {
            continue;
        }
        let Some(foot) = edge_foot_by_span(ed, side, at, reach, budget, stop)? else {
            continue;
        };
        let holds = foot.t > interval.min()
            && foot.t < interval.max()
            && round_up(foot.distance + wide) <= reach
            && lies_along(curve, (from, foot.t), &c, reach, budget, stop)?;
        if holds {
            moves.push(Move {
                hit,
                from,
                to: foot.t,
                point: curve.point(foot.t),
                owed: foot.owed,
            });
        }
    }
    let mut owing = none;
    for m in kept_apart(&moves, &hits, reach, budget, stop)? {
        let Some(CurveSurfaceHit::Point { t, uv, point, .. }) = hits.get_mut(m.hit) else {
            continue;
        };
        let foot = fc
            .surface()
            .invert(m.point, Some(*uv), Some(over), budget, stop)
            .map_err(|e| {
                BooleanError::of_surface(
                    e,
                    side.other().operand(),
                    fc.id(),
                    crate::error::NurbsSite::SurfaceFoot,
                )
            })?
            .into_foot();
        if foot.distance <= reach {
            (*t, *uv, *point) = (m.to, foot.at, m.point);
            if m.owed.is_some() {
                owing.push(m.hit);
            }
        }
    }
    Ok((hits, owing))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::UnitVec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Procedural, Revolution};

    fn lemon(origin: Point3, axis: Vec3, major: f64, minor: f64) -> SpindleTorus {
        SpindleTorus {
            origin,
            axis,
            major,
            minor,
            part: TorusPart::Lemon,
            within: 0.0,
        }
    }

    /// The spindle 20 mm long and 6 mm across about `axis` through the origin.
    fn spindle(axis: Vec3) -> SpindleTorus {
        lemon(Point3::ORIGIN, axis, 91.0 / 6.0, 109.0 / 6.0)
    }

    /// The whole lemon, from tip to tip.
    fn wall(torus: SpindleTorus) -> Wall {
        let to = (1.0 - (torus.major * torus.major) / (torus.minor * torus.minor)).sqrt();
        Wall {
            torus,
            from: -to,
            to,
        }
    }

    fn shared(t: &[SpindleTorus; 3], p: Point3) -> Option<(Point3, f64)> {
        let [a, b, c] = t.map(wall);
        common([&a, &b, &c], p, &mut Budget::new(1000), &Stop::new()).unwrap()
    }

    /// Three equal spindles on x, y and z meet on the diagonal, at the same distance along it from
    /// each axis: with `s` that distance over the reach and `R`, `r` the tori's radii, the reach `d`
    /// has `(d s + R)^2 + d^2 / 3 = r^2`.
    #[test]
    fn three_spindles_on_the_axes_meet_on_the_diagonal() {
        let mut tori = [Vec3::X, Vec3::Y, Vec3::Z].map(spindle);
        let s = (2.0_f64 / 3.0).sqrt() * (91.0 / 6.0);
        let d = ((s * s + 100.0).sqrt() - s) / 3f64.sqrt();
        let (on, near) = (
            Point3::new(d, d, d),
            Point3::new(d + 2e-5, d - 1e-5, d + 1e-5),
        );
        let (at, wide) = shared(&tori, near).unwrap();
        assert!(at.distance(on) <= wide && wide < 1e-11, "{at:?} {d} {wide}");
        // What a wall may stand off its torus widens the place, by about as much.
        tori[1].within = 1e-7;
        let (at, wide) = shared(&tori, near).unwrap();
        assert!(
            at.distance(on) <= wide && wide > 1e-7 && wide < 1e-6,
            "{wide}"
        );
    }

    /// Three through one common line of axes' plane touch at one place and have no crossing there.
    #[test]
    fn spindles_tangent_at_a_place_do_not_meet_in_a_point() {
        let tori = [Vec3::X, Vec3::Z, Vec3::new(1.0, 0.0, 1.0)].map(spindle);
        assert_eq!(shared(&tori, Point3::new(0.0, 3.0, 0.0)), None);
    }

    /// Every point of the first has `y >= 1e-6` and every point of the third `y <= 0`: they share
    /// none, though a step that the size of the second, `3e7`, would call the last ends `4e-6` mm from
    /// all three. With the first `2e-6` nearer they cross, whatever the second's size.
    #[test]
    fn a_near_miss_beside_a_huge_wall_is_no_place() {
        let walls = |y: f64, large: f64| {
            [
                lemon(Point3::new(0.0, y, 0.0004), Vec3::X, 2.0, 3.0),
                lemon(
                    Point3::new(-large, 0.0, 0.0),
                    Vec3::Z,
                    2.0 * large,
                    3.0 * large,
                ),
                lemon(Point3::new(0.0, -1.0, 0.0), Vec3::Z, 2.0, 3.0),
            ]
        };
        for large in [1e7, 1.0] {
            assert_eq!(
                shared(&walls(1.000_001, large), Point3::ORIGIN),
                None,
                "{large}"
            );
        }
        let (at, wide) = shared(&walls(0.999_999, 1.0), Point3::ORIGIN).unwrap();
        assert!((at.z + 0.000_912_435_3).abs() < 1e-9 + wide, "{at:?}");
        for t in walls(0.999_999, 1.0) {
            assert!(off(&t, at).unwrap().0.abs() < 1e-12);
        }
    }

    /// A curve along a spindle's widest line but for a bump a quarter of the way: its ends and its
    /// middle are on the wall, the piece is not.
    #[test]
    fn a_piece_that_leaves_the_wall_between_its_ends_does_not_lie_along_it() {
        let wall = wall(lemon(Point3::new(0.0, -1.0, 0.0), Vec3::Z, 2.0, 3.0));
        let bumped = |y: f64| {
            let points = (0_u8..5)
                .map(|i| [0.0, if i == 1 { y } else { 0.0 }, f64::from(i) * 2.5e-4])
                .collect();
            let knots = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
            Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
        };
        let lies = |c: &Curve, budget: u64| {
            lies_along(
                c,
                (0.0, 1.0),
                &wall,
                1e-5,
                &mut Budget::new(budget),
                &Stop::new(),
            )
        };
        assert!(lies(&bumped(0.0), 1000).unwrap());
        assert!(!lies(&bumped(2e-5), 1000).unwrap());
        assert!(matches!(
            lies(&bumped(2e-5), 3),
            Err(BooleanError::Exhausted { .. })
        ));
    }

    /// The lemon of radii 2 and 3 through the origin with its normal `n` there, about the axis along
    /// `k`, its generator from the parameter `low` (0 at the origin) to 0.05.
    fn turned(n: Vec3, k: Vec3, low: f64) -> Revolution {
        let foot = Point3::ORIGIN - n;
        let arc = Generator::Conic {
            origin: foot - n * 2.0,
            a: n * 3.0,
            b: k * 3.0,
        };
        let range = Extent1d::new(low, 0.05).unwrap();
        Revolution::from_generator(&arc, range, foot, UnitVec3::checked(k).unwrap()).unwrap()
    }

    fn surface(r: Revolution) -> Surface {
        Surface::Procedural(Procedural::new(r).unwrap().into())
    }

    fn walls_of(s: &Surface) -> Option<Wall> {
        Wall::of(s, &mut Budget::new(1000), &Stop::new()).unwrap()
    }

    /// Three walls whose tori meet at the origin. With the third's generator cut short a hair past it
    /// the walls are apart: every point of the second has `x <= 0`, every point of the third `x > 0`.
    #[test]
    fn walls_that_end_short_of_the_place_do_not_meet_there() {
        let (a, start) = (0.025_f64, Point3::new(1e-6, 0.0, 4e-5));
        let b = (1.0 - a * a).sqrt();
        let third = |low: f64| turned(Vec3::new(-b, 0.0, a), Vec3::new(a, 0.0, b), low);
        let first = walls_of(&surface(turned(Vec3::Y, Vec3::X, -0.05))).unwrap();
        let second = walls_of(&surface(turned(Vec3::X, Vec3::Z, -0.05))).unwrap();
        let line = {
            let knots = KnotVector::new(1, vec![-1e-4, -1e-4, 1e-4, 1e-4]).unwrap();
            let points = vec![[1e-6, 0.0, -1e-4], [1e-6, 0.0, 1e-4]];
            Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
        };
        for (low, meet) in [(-0.05, true), (2e-7, false), (1e-6, false)] {
            let third = walls_of(&surface(third(low))).unwrap();
            let (mut budget, stop) = (Budget::new(1000), Stop::new());
            let at = common([&first, &second, &third], start, &mut budget, &stop).unwrap();
            assert_eq!(at.is_some(), meet, "{low}: {at:?}");
            if let Some((at, wide)) = at {
                assert!(
                    at.distance(Point3::ORIGIN) <= wide && wide < 1e-10,
                    "{at:?} {wide}"
                );
            }
            // nor does the wall that ends on the way hold the piece of edge
            let lies = lies_along(&line, (4e-5, 0.0), &third, 1e-5, &mut budget, &stop);
            assert_eq!(lies.unwrap(), meet, "{low}");
        }
    }

    /// A generator stated as a net is the same wall as its arc, and one that leaves the circle at its
    /// last pole is none. Its poles are paid for before that is found out.
    #[test]
    fn a_generator_of_many_poles_is_paid_for() {
        let arc = turned(Vec3::X, Vec3::Z, -0.05);
        let net = arc.generator_nurbs().unwrap();
        let of = |n: NurbsCurve<3>| {
            let (range, foot, axis) = (n.domain(), arc.origin(), arc.axis());
            let n = Generator::Nurbs(n.into());
            surface(Revolution::from_generator(&n, range, foot, axis).unwrap())
        };
        let (one, other) = (
            walls_of(&surface(arc.clone())).unwrap(),
            walls_of(&of(net.clone())),
        );
        let other = other.unwrap();
        assert!((one.from - other.from).abs() < 1e-12 && (one.to - other.to).abs() < 1e-12);
        let mut points = net.points().to_vec();
        let count = points.len();
        points.last_mut().unwrap()[2] += 0.01;
        let weights = net.weights().map(<[f64]>::to_vec);
        let bent = of(NurbsCurve::new(net.knot_vector().clone(), points, weights).unwrap());
        let need = 1 + 3 * count as u64;
        let read = |b: u64, s: &Stop| Wall::of(&bent, &mut Budget::new(b), s);
        assert!(matches!(
            read(need - 1, &Stop::new()),
            Err(BooleanError::Exhausted { .. })
        ));
        assert!(read(need, &Stop::new()).unwrap().is_none());
        let stop = Stop::new();
        stop.set();
        assert!(matches!(read(need, &stop), Err(BooleanError::Cancelled)));
    }

    /// However many spans a run has, no more than [`PARTS`] times [`SPANS`] are read, each paid for.
    #[test]
    fn a_run_of_many_spans_is_read_in_bounded_parts() {
        let wall = wall(lemon(Point3::new(0.0, -1.0, 0.0), Vec3::Z, 2.0, 3.0));
        let line = |count: u32| {
            let at = |i: u32| f64::from(i) / f64::from(count);
            let points = (0..=count).map(|i| [0.0, 0.0, 1e-3 * at(i)]).collect();
            let knots: Vec<f64> = [0.0]
                .into_iter()
                .chain((0..=count).map(at))
                .chain([1.0])
                .collect();
            let weights = Some(vec![1.0; count as usize + 1]);
            let knots = KnotVector::new(1, knots).unwrap();
            Curve::Nurbs(NurbsCurve::new(knots, points, weights).unwrap().into())
        };
        let (short, long) = (line(1000), line(100_000));
        let lies =
            |c: &Curve, b: &mut Budget, s: &Stop| lies_along(c, (0.0, 1.0), &wall, 1e-5, b, s);
        let mut budget = Budget::unlimited();
        assert!(lies(&short, &mut budget, &Stop::new()).unwrap());
        assert!(budget.used() >= 1000, "{}", budget.used());
        let tight = lies(&short, &mut Budget::new(budget.used() - 1), &Stop::new());
        assert!(matches!(tight, Err(BooleanError::Exhausted { .. })));
        let mut budget = Budget::unlimited();
        assert!(!lies(&long, &mut budget, &Stop::new()).unwrap());
        assert!(budget.used() <= (PARTS * SPANS) as u64, "{}", budget.used());
        let stop = Stop::new();
        stop.set();
        let stopped = lies(&long, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(BooleanError::Cancelled)));
    }

    fn hit(t: f64) -> CurveSurfaceHit {
        CurveSurfaceHit::Point {
            t,
            uv: Point2::new(0.0, 0.0),
            point: Point3::new(t, 0.0, 0.0),
            contact: HitContact::Crossing,
        }
    }

    fn moved(hit: usize, from: f64, to: f64) -> Move {
        Move {
            hit,
            from,
            to,
            point: Point3::new(to, 0.0, 0.0),
            owed: None,
        }
    }

    fn kept(moves: &[Move], hits: &[CurveSurfaceHit]) -> Vec<f64> {
        let mut to: Vec<f64> = kept_apart(moves, hits, 0.1, &mut Budget::new(1000), &Stop::new())
            .unwrap()
            .iter()
            .map(|m| m.to)
            .collect();
        to.sort_by(f64::total_cmp);
        to
    }

    /// A crossing goes nowhere near one that stays, past it, or to the place another goes to, in
    /// either order of the two.
    #[test]
    fn a_crossing_never_comes_to_another() {
        for (moves, want) in [
            (vec![(1.0, 1.5)], vec![1.5]),
            // beside the one that stays at 2, and past it
            (vec![(1.0, 1.95)], vec![]),
            (vec![(1.0, 2.5)], vec![]),
            // two to one place, two past each other, two each their own way
            (vec![(1.0, 1.45), (2.0, 1.5)], vec![]),
            (vec![(1.0, 1.6), (2.0, 1.4)], vec![]),
            (vec![(1.0, 1.2), (2.0, 1.8)], vec![1.2, 1.8]),
        ] {
            for order in [[1.0, 2.0], [2.0, 1.0]] {
                let hits = order.map(hit);
                let at = |t: f64| usize::from(order[0] != t);
                let mut list: Vec<Move> = moves.iter().map(|&(a, b)| moved(at(a), a, b)).collect();
                assert_eq!(kept(&list, &hits), want, "{moves:?} {order:?}");
                list.reverse();
                assert_eq!(kept(&list, &hits), want, "{moves:?} {order:?} reversed");
            }
        }
    }

    /// The walks over the hits are paid for before they are made, a list with no crossing in it too,
    /// and a stop ends each.
    #[test]
    fn the_walks_are_paid_for() {
        let interval = Extent1d::new(0.0, 100.0).unwrap();
        let touches = vec![
            CurveSurfaceHit::Point {
                t: 1.0,
                uv: Point2::new(0.0, 0.0),
                point: Point3::ORIGIN,
                contact: HitContact::Tangent,
            };
            50
        ];
        let (short, enough) = (|| Budget::new(49), || Budget::new(50));
        let never = Stop::new();
        let walk = |b: &mut Budget, s: &Stop| crossings(&touches, &interval, b, s);
        assert!(matches!(
            walk(&mut short(), &never),
            Err(BooleanError::Exhausted { .. })
        ));
        assert_eq!(walk(&mut enough(), &never).unwrap(), vec![]);
        let pairs =
            |b: &mut Budget, s: &Stop| kept_apart(&[moved(0, 2.0, 3.0)], &touches, 0.1, b, s);
        assert!(matches!(
            pairs(&mut short(), &never),
            Err(BooleanError::Exhausted { .. })
        ));
        let tori = [Vec3::X, Vec3::Y, Vec3::Z].map(spindle);
        let walls = tori.map(wall);
        let [a, b, c] = &walls;
        let solve = |n: &mut Budget, s: &Stop| common([a, b, c], Point3::new(2.0, 2.0, 2.0), n, s);
        assert!(matches!(
            solve(&mut Budget::new(8), &never),
            Err(BooleanError::Exhausted { .. })
        ));
        let stopped = Stop::new();
        stopped.set();
        assert!(matches!(
            walk(&mut enough(), &stopped),
            Err(BooleanError::Cancelled)
        ));
        assert!(matches!(
            pairs(&mut Budget::new(1000), &stopped),
            Err(BooleanError::Cancelled)
        ));
        assert!(matches!(
            solve(&mut Budget::new(1000), &stopped),
            Err(BooleanError::Cancelled)
        ));
    }
}
