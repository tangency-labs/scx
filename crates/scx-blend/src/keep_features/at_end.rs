// Written for solidcorex. Apache-2.0.
//! A boss on the face a concave straight blend ends on (rows `PF10803`, `PF10804`): a post on a
//! floor, close to the corner of two walls whose upright edge is blended until the fill runs into it.
//!
//! The fill only adds material, so the post keeps its place and stands through the fill, the same set as
//! for a boss on a face the blend rolls on (the parent's docs): the blend of the body without the post,
//! with the post back on its foot. A post lower than the walls ends in the fill, which goes on over it.
//!
//! **Decided before the blend** ([`Fill::meets`]), in the section square to the edge. The fill lies
//! in the triangle of the edge and its two contacts; a round's lies outside its ball as well. The boss is
//! seen along the edge as an outline that holds its shadow: its extents along a number of ways. The part of
//! the triangle in that outline is convex, so its corner furthest from
//! the ball's centre tells a round's fill; the outline is drawn closer there until it tells, or a boss still
//! in doubt is taken as met. The outline may be too large (a boss that is hollow towards the fill), never too
//! small, its rounding allowed for ([`SLOP`]), and so is what the contacts may be off by ([`Fill::of`]). That
//! is an estimate on the safe side and no enclosure, and it only chooses the way: a boss in doubt is taken, for
//! one that only comes near the fill is taken off and put back, and the body is the same.
//!
//! Read between two planes, or nets proved planes (with promotion off a boss on a net is put back as it stands,
//! [`super::Column::alone`], row `PF10851`), for a blend of one size. Not read, and left to the blend as it is: a law's
//! size, a corner with a curved wall, a boss that touches a wall or reaches a ceiling (its foot
//! is no loop of its own, or its faces are not cut off), a hole, and every boss where a face the edges end on
//! has a loop too long to be read ([`super::LOOP_MOST`]), or too thin for its length ([`super::PARTS_MOST`]).

use super::{
    Along, BTreeMap, BTreeSet, Bend, BlendAsk, Brep, Character, Curve, Cx, EdgeShape, FaceId,
    Feature, Frame, InsertError, KeepError, Lines, Outer, Point3, Surface, TraceError, Vec2, Vec3,
    Walk, feature, footprint, loop_box,
};
use std::collections::btree_map::Entry;

use crate::Size;
use crate::retried::Retried;
use scx_brep::{EdgeId, Loop};
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_surface::blend::Section;

/// The ways a boss's outline is measured to begin with, besides the fill's own normals.
const WAYS: u32 = 16;

/// The least turn between two ways. It bounds the work and says nothing of how close the outline is, which
/// goes with the boss's size: where no closer way is left, the boss is taken as met.
const LEAST_TURN: f64 = 1e-4;

/// The rounding allowed for in a reach and in the section, as a share of the lengths they are made of: some 280
/// cuts of a polygon at two roundings each, and a dozen to make a reach, with room to spare.
const SLOP: f64 = 1024.0 * f64::EPSILON;

/// How often the outline is drawn closer.
const CLOSER: u32 = 128;

/// The fill of a concave straight blend in the section square to its edge, which is the origin.
struct Fill {
    /// The section's axes.
    axes: [Vec3; 2],
    /// The contacts on the two faces.
    feet: [Vec2; 2],
    /// A round's ball: its centre and its radius.
    ball: Option<(Vec2, f64)>,
    /// How far off a depth in it may be by rounding.
    doubt: f64,
}

impl Fill {
    /// The fill between two planes from the edge through `origin` along `dir` to the contacts `feet`, each
    /// within `off` of its exact place; `None` where the three lie on a line. The places are stored where the
    /// body lies, so far out they are off by more than the section's own size says.
    fn of(origin: Point3, dir: Vec3, feet: [Point3; 2], off: f64, round: bool) -> Option<Self> {
        let out = [origin, feet[0], feet[1]].map(|p| (p - Point3::new(0.0, 0.0, 0.0)).length());
        let stored = off + SLOP * out.into_iter().fold(0.0, f64::max);
        let across = |p: Point3| {
            let w = p - origin;
            w - dir * w.dot(dir)
        };
        let [a, b] = feet.map(across);
        let x = a / a.length();
        let axes = [x, dir.cross(x)];
        let [a, b] = [a, b].map(|v| Vec2::new(v.dot(axes[0]), v.dot(axes[1])));
        let turn = a.x * b.y - a.y * b.x;
        if !(turn.is_finite() && turn != 0.0) {
            return None;
        }
        // the ball rests on each plane at its contact: its centre `c` has `c . a = a . a`, `c . b = b . b`
        let (aa, bb) = (a.x * a.x + a.y * a.y, b.x * b.x + b.y * b.y);
        let c = Vec2::new((aa * b.y - bb * a.y) / turn, (bb * a.x - aa * b.x) / turn);
        let ball = round.then(|| (c, fmath::hypot(c.x - a.x, c.y - a.y)));
        // the lengths it is read from, and how much a narrow wedge makes of their rounding
        let span = feet.map(|p| (p - origin).length());
        let size = span[0].max(span[1]) + ball.map_or(0.0, |(c, r)| fmath::hypot(c.x, c.y) + r);
        let narrow = (aa * bb).sqrt() / turn.abs();
        let narrow = narrow.max(1.0);
        // the ball's centre is off by as much more as it stands further out than the contacts
        let further = ball.map_or(0.0, |(c, _)| fmath::hypot(c.x, c.y) / aa.min(bb).sqrt());
        let doubt = (SLOP * size + stored * (4.0 + further)) * narrow;
        Some(Self {
            axes,
            feet: [a, b],
            ball,
            doubt,
        })
    }

    /// Whether a boss whose furthest reach along a way square to the edge, from the edge, is at
    /// most `reach`'s comes into the fill by more than `zone`; `true` where that is in doubt.
    ///
    /// # Errors
    ///
    /// `reach`'s.
    fn meets(
        &self,
        mut reach: impl FnMut(Vec3) -> Result<f64, InsertError>,
        zone: f64,
    ) -> Result<bool, InsertError> {
        let [a, b] = self.feet;
        let unit = |x: f64, y: f64| {
            let l = fmath::hypot(x, y);
            Vec2::new(x / l, y / l)
        };
        let chord = unit(b.y - a.y, a.x - b.x);
        // away from the edge
        let far = chord.x * a.x + chord.y * a.y;
        let (chord, far) = if far < 0.0 {
            (Vec2::new(-chord.x, -chord.y), -far)
        } else {
            (chord, far)
        };
        let depth = |p: Vec2| match self.ball {
            Some((c, r)) => fmath::hypot(p.x - c.x, p.y - c.y) - r,
            None => far - chord.x * p.x - chord.y * p.y,
        };
        let own = [chord, unit(-a.y, a.x), unit(-b.y, b.x)];
        let turn = core::f64::consts::TAU;
        let mut turns: Vec<f64> = (own.into_iter())
            .map(|v| fmath::atan2(v.y, v.x))
            .flat_map(|t| [t.rem_euclid(turn), (t + 0.5 * turn).rem_euclid(turn)])
            .chain((0..WAYS).map(|i| turn * f64::from(i) / f64::from(WAYS)))
            .collect();
        turns.sort_unstable_by(f64::total_cmp);
        turns.dedup_by(|t, u| *t - *u < LEAST_TURN);
        let mut way = |t: f64| {
            let n = Vec2::new(fmath::cos(t), fmath::sin(t));
            let most = reach(self.axes[0] * n.x + self.axes[1] * n.y)?;
            Ok::<_, InsertError>((t, n, most))
        };
        let mut ways: Vec<(f64, Vec2, f64)> =
            turns.into_iter().map(&mut way).collect::<Result<_, _>>()?;
        let mut left = vec![Vec2::new(0.0, 0.0), a, b];
        for (_, n, most) in &ways {
            left = cut_back(&left, *n, *most);
        }
        // the outline is drawn closer round its corner deepest in the fill, until that is no corner in the
        // fill or none that a closer outline would cut off
        for _ in 0..CLOSER {
            let deepest = left
                .iter()
                .copied()
                .max_by(|p, q| depth(*p).total_cmp(&depth(*q)))
                .filter(|p| {
                    let clear = depth(*p) <= zone - self.doubt;
                    !clear
                });
            let Some(p) = deepest else {
                return Ok(false);
            };
            let slack = |(_, n, most): &(f64, Vec2, f64)| most - n.x * p.x - n.y * p.y;
            let tight = (ways.iter().enumerate())
                .min_by(|(_, v), (_, w)| slack(v).total_cmp(&slack(w)))
                .filter(|(_, w)| slack(w) <= zone);
            let Some((i, &(t, ..))) = tight else {
                return Ok(true);
            };
            let before = (i.checked_sub(1).and_then(|i| ways.get(i)))
                .or_else(|| ways.last())
                .map_or(t, |w| w.0);
            let after = ways.get(i + 1).or_else(|| ways.first()).map_or(t, |w| w.0);
            let gaps = [
                -0.5 * (t - before).rem_euclid(turn),
                0.5 * (after - t).rem_euclid(turn),
            ];
            let closer = gaps.into_iter().filter(|g| g.abs() > LEAST_TURN);
            let closer: Vec<_> = closer
                .map(|g| way((t + g).rem_euclid(turn)))
                .collect::<Result<_, _>>()?;
            if closer.is_empty() {
                return Ok(true);
            }
            for (_, n, most) in &closer {
                left = cut_back(&left, *n, *most);
            }
            ways.extend(closer);
            ways.sort_unstable_by(|v, w| v.0.total_cmp(&w.0));
        }
        Ok(true)
    }
}

/// The part of the convex polygon `points` no further along `n` than `most`.
fn cut_back(points: &[Vec2], n: Vec2, most: f64) -> Vec<Vec2> {
    let over = |p: Vec2| n.x * p.x + n.y * p.y - most;
    let mut left = Vec::with_capacity(points.len() + 1);
    let nexts = points.iter().cycle().skip(1);
    for (&p, &q) in points.iter().zip(nexts) {
        let (d, e) = (over(p), over(q));
        if d <= 0.0 {
            left.push(p);
        }
        if (d < 0.0 && e > 0.0) || (d > 0.0 && e < 0.0) {
            let t = d / (d - e);
            left.push(Vec2::new(p.x + (q.x - p.x) * t, p.y + (q.y - p.y) * t));
        }
    }
    left
}

/// How far a boss reaches: a plane, a cylinder and a cone lie in the hull of their edges, any other face in
/// its box. Read once, for every way it is measured along.
#[derive(Default)]
struct Reach {
    /// The ends of its lines, and the corners of its boxes.
    points: Vec<Point3>,
    /// Its circles and ellipses: the centre and the two half axes.
    rounds: Vec<(Point3, [Vec3; 2])>,
}

/// A boss, and its reach where that is told.
type Held = (Feature, Option<Reach>);

impl Reach {
    /// The reach of `faces`; `None` where a face or an edge has no box.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn of(body: &Brep, faces: &[FaceId], walk: &mut Walk<'_>) -> Result<Option<Self>, InsertError> {
        let mut read = Self::default();
        let mut told = BTreeSet::new();
        for &f in faces {
            walk.step()?;
            let Some(face) = body.face(f) else {
                return Ok(None);
            };
            let ruled = matches!(
                face.surface(),
                Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
            );
            if !ruled {
                let Some(b) = face.bounding_box() else {
                    return Ok(None);
                };
                read.points.extend(b.corners());
                continue;
            }
            for u in face.uses() {
                walk.step()?;
                let edge = u.edge();
                if !told.insert(edge.id()) {
                    continue;
                }
                read.points.extend([u.start().point(), u.end().point()]);
                let EdgeShape::Curve { curve, .. } = edge.shape() else {
                    continue;
                };
                if !read.takes(curve) {
                    let Some(b) = edge.bounding_box() else {
                        return Ok(None);
                    };
                    read.points.extend(b.corners());
                }
            }
        }
        Ok(Some(read))
    }

    /// Takes in all of `curve`, whose ends are taken already; `false` where it has to be boxed.
    fn takes(&mut self, curve: &Curve) -> bool {
        let (frame, x, y) = match curve {
            Curve::Line(_) => return true,
            Curve::Circle(c) => (c.frame(), c.radius(), c.radius()),
            Curve::Ellipse(e) => (e.frame(), e.semi_x(), e.semi_y()),
            _ => return false,
        };
        let axes = [
            Vec3::from(frame.x()) * x.mm(),
            Vec3::from(frame.y()) * y.mm(),
        ];
        self.rounds.push((frame.origin(), axes));
        true
    }

    /// The furthest it reaches along the unit `n` from `o`, or more, its own rounding allowed for.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn along(&self, o: Point3, n: Vec3, walk: &mut Walk<'_>) -> Result<f64, InsertError> {
        let mut most = f64::NEG_INFINITY;
        for &p in &self.points {
            walk.step()?;
            let w = p - o;
            most = most.max(w.dot(n) + SLOP * w.length());
        }
        for &(c, [x, y]) in &self.rounds {
            walk.step()?;
            let w = c - o;
            // both axes, and not what the normal leaves: near the normal that is lost to rounding
            let far = w.dot(n) + fmath::hypot(x.dot(n), y.dot(n));
            most = most.max(far + SLOP * (w.length() + x.length() + y.length()));
        }
        Ok(most)
    }
}

/// The concave straight edges of `asks` that end on each of `supports`: their fills stand on it, as those of
/// the edges that roll on it do.
///
/// # Errors
///
/// A spent budget and a stop, from reading an edge.
pub(super) fn ending_on(
    body: &Brep,
    asks: &[BlendAsk],
    supports: &BTreeSet<FaceId>,
    lines: &mut Lines,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeMap<FaceId, BTreeSet<EdgeId>>, InsertError> {
    let mut found: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
    if supports.is_empty() {
        return Ok(found);
    }
    for ask in asks {
        for &edge in &ask.edges {
            let mut on = ends(body, edge, lines, &mut Walk::new(budget, cx.stop))?;
            on.retain(|(f, _)| supports.contains(f));
            if on.is_empty() {
                continue;
            }
            let size = ask.size.scale().mm();
            let bend = crate::plan::character(body, edge, size, budget, cx.stop)
                .map_err(InsertError::Plan)?;
            if matches!(bend, Character::Sharp(Bend::Concave)) {
                for (f, _) in on {
                    found.entry(f).or_default().insert(edge);
                }
            }
        }
    }
    Ok(found)
}

/// The faces at the ends of a straight `edge` that are not beside it, each with that end.
///
/// # Errors
///
/// A spent budget and a stop.
fn ends(
    body: &Brep,
    edge: EdgeId,
    lines: &mut Lines,
    walk: &mut Walk<'_>,
) -> Result<Vec<(FaceId, Point3)>, InsertError> {
    let Some(e) = body.edge(edge) else {
        return Ok(Vec::new());
    };
    if lines.along(body, edge, walk)?.is_none() {
        return Ok(Vec::new());
    }
    let mut told: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
    let mut found: Vec<(FaceId, Point3)> = Vec::new();
    for v in e.ends().into_iter().filter_map(|v| body.vertex(v)) {
        for near in v.edges() {
            for f in near.fins().map(|x| x.face) {
                walk.step()?;
                if told.insert(f) {
                    found.push((f, v.point()));
                }
            }
        }
    }
    Ok(found)
}

/// The plane `f` is, or is proved to be; `None` for any other face.
///
/// # Errors
///
/// A spent budget and a stop.
pub(super) fn plane_of(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Surface>, InsertError> {
    let near = 1e-3 * body.resolution().zone().mm();
    let read = crate::flat::read_as(body, f, near, budget, cx.stop)
        .map_err(|h| InsertError::Plan(h.into()))?;
    Ok(read.filter(|s| matches!(s, Surface::Plane(_))))
}

/// The inner loops of `f`, which an asked edge ends on, that hold no asked edge, each with its place. The only
/// loop of a face is the one that edge ends on, and no boss's foot: it is not asked whether it is an outer one.
/// `None` where a loop is too long or too thin to be read ([`Outer::Unread`]): a boss may stand on it.
///
/// # Errors
///
/// A spent budget and a stop.
fn inner<'b>(
    body: &'b Brep,
    f: FaceId,
    asked: &BTreeSet<EdgeId>,
    walk: &mut Walk<'_>,
) -> Result<Option<Vec<(usize, Loop<'b>)>>, InsertError> {
    let mut found = Vec::new();
    let Some(face) = body.face(f) else {
        return Ok(Some(found));
    };
    if face.record().loops.len() < 2 {
        return Ok(Some(found));
    }
    for (at, (l, record)) in face.loops().zip(&face.record().loops).enumerate() {
        let mut free = true;
        for u in l.uses() {
            walk.step()?;
            free &= !asked.contains(&u.edge().id());
        }
        if !free {
            continue;
        }
        match walk.is_outer(record, face.surface())? {
            Outer::Read(Some(false)) => found.push((at, l)),
            Outer::Read(_) => {}
            Outer::Unread => return Ok(None),
        }
    }
    Ok(Some(found))
}

/// The bosses on the faces the concave straight edges of `asks` end on that the fill runs into (module
/// docs), each with its edge, and whether a contact read took a refusal as none. None at all where a loop of
/// such a face is too long or too thin to be read: the floor is not known to be clear but for the bosses found, so the
/// blend is left to take them as they are.
///
/// # Errors
///
/// A spent budget and a stop.
pub(super) fn standing(
    body: &Brep,
    asks: &[BlendAsk],
    asked: &BTreeSet<EdgeId>,
    lines: &mut Lines,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Retried<Vec<(EdgeId, Feature)>>, InsertError> {
    let zone = body.resolution().zone().mm();
    let mut found = Vec::new();
    let mut retried = None;
    // each face's loops, its plane and each loop's boss, read once for all the edges that end on it
    let mut loops: BTreeMap<FaceId, Vec<(usize, Loop<'_>)>> = BTreeMap::new();
    let mut planes: BTreeMap<FaceId, Option<Surface>> = BTreeMap::new();
    let mut read: BTreeMap<(FaceId, usize), Option<Held>> = BTreeMap::new();
    for ask in asks {
        if matches!(ask.size, Size::Law(_)) {
            continue;
        }
        for &edge in &ask.edges {
            let mut on = ends(body, edge, lines, &mut Walk::new(budget, cx.stop))?;
            for (f, _) in &on {
                if let Entry::Vacant(e) = loops.entry(*f) {
                    let mut walk = Walk::new(budget, cx.stop);
                    let Some(read) = inner(body, *f, asked, &mut walk)? else {
                        return Ok(Retried {
                            value: Vec::new(),
                            retried,
                        });
                    };
                    e.insert(read);
                }
            }
            on.retain(|(f, _)| loops.get(f).is_some_and(|l| !l.is_empty()));
            if on.is_empty() {
                continue;
            }
            let Some(e) = body.edge(edge) else { continue };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let sides: Vec<_> = e.fins().map(|f| f.face).collect();
            let &[fa, fb] = sides.as_slice() else {
                continue;
            };
            let (Some(sa), Some(sb)) = (
                plane_of(body, fa, budget, cx)?,
                plane_of(body, fb, budget, cx)?,
            ) else {
                continue;
            };
            let line = lines.along(body, edge, &mut Walk::new(budget, cx.stop))?;
            let along = Along::of(zone, (e.ends(), line), curve, *interval, [&sa, &sb]);
            let Some(Along::Line(dir)) = along else {
                continue;
            };
            let size = ask.size.scale().mm();
            let bend = crate::plan::character(body, edge, size, budget, cx.stop)
                .map_err(InsertError::Plan)?;
            if !matches!(bend, Character::Sharp(Bend::Concave)) {
                continue;
            }
            let contact = match crate::trace::contact(
                body,
                edge,
                &ask.size,
                ask.section,
                cx.doc.resolution().approx(),
                budget,
                cx.stop,
            ) {
                Ok(read) => {
                    retried = retried.or(read.retried);
                    read.value
                }
                Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(_) => return Err(InsertError::Stopped),
            };
            let Some(contact) = contact else { continue };
            let feet = contact.station.feet();
            let (Some(&p), Some(&q)) = (feet.first(), feet.get(1)) else {
                continue;
            };
            let origin = curve.point(interval.min());
            let round = ask.section == Section::Circle;
            // the edge and its planes are read as those where they lie this near them
            let off = contact.station.bound() + 2.0 * lines.near;
            let Some(fill) = Fill::of(origin, dir, [p, q], off, round) else {
                continue;
            };
            for (support, at) in on {
                let plane = match planes.entry(support) {
                    Entry::Occupied(e) => e.into_mut(),
                    Entry::Vacant(e) => e.insert(plane_of(body, support, budget, cx)?),
                };
                let Some(Surface::Plane(plane)) = plane else {
                    continue;
                };
                for &(which, l) in loops.get(&support).into_iter().flatten() {
                    Walk::new(budget, cx.stop).step()?;
                    let held = match read.entry((support, which)) {
                        Entry::Occupied(e) => e.into_mut(),
                        Entry::Vacant(e) => {
                            let on = (support, plane.frame());
                            let boss = boss(body, on, (which, l), at, asked, size, budget, cx)?;
                            let mut walk = Walk::new(budget, cx.stop);
                            let of = |b: Feature| {
                                let reach = Reach::of(body, &b.faces, &mut walk)?;
                                Ok::<_, InsertError>((b, reach))
                            };
                            e.insert(boss.map(of).transpose()?)
                        }
                    };
                    let near = match held {
                        None => false,
                        // a face without a box is taken to reach everywhere
                        Some((_, None)) => true,
                        Some((_, Some(reach))) => {
                            // each way anew, so that every one is charged and polled
                            let along = |n| reach.along(origin, n, &mut Walk::new(budget, cx.stop));
                            fill.meets(along, zone)?
                        }
                    };
                    if near {
                        found.extend(held.take().map(|(b, _)| (edge, b)));
                    }
                }
            }
        }
    }
    Ok(Retried {
        value: found,
        retried,
    })
}

/// The boss whose foot is loop `l`, at `which`, of `support` on the plane of the frame, its own frame at `at`;
/// `None` for a hole, and for one that is not read: the fill then takes it as it is.
///
/// # Errors
///
/// A spent budget and a stop.
#[allow(clippy::too_many_arguments)]
fn boss(
    body: &Brep,
    (support, plane): (FaceId, &Frame),
    (which, l): (usize, Loop<'_>),
    at: Point3,
    asked: &BTreeSet<EdgeId>,
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Feature>, InsertError> {
    let zone = body.resolution().zone().mm();
    let normal: Vec3 = plane.z().into();
    let mut walk = Walk::new(budget, cx.stop);
    for _ in l.uses() {
        walk.step()?;
    }
    let (Some(footbox), Some(frame)) = (loop_box(l), Frame::new(at, normal, plane.x().into()))
    else {
        return Ok(None);
    };
    let rim: Vec<_> = l.uses().map(|u| u.edge().id()).collect();
    let foot = (
        Some((normal, frame, footprint(l, &frame, normal, zone))),
        footbox,
    );
    let how = (size, true, false, false);
    match feature(
        body,
        support,
        (which, &rim, true),
        None,
        asked,
        foot,
        how,
        budget,
        cx,
    ) {
        Ok(f) => Ok(f.filter(|f| f.column.is_some())),
        // it may stand clear of the fill: no reason to refuse the blend
        Err(InsertError::Kept {
            cause: KeepError::BoreNotCarried { .. } | KeepError::SidesNotTold { .. },
            ..
        }) => Ok(None),
        Err(e) => Err(e),
    }
}

#[cfg(test)]
pub(super) mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::budget::Stop;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;

    /// A blend of 8 in the corner of two walls, its edge along z, and a round post r 6 as far from both.
    fn meets(gap: f64, round: bool) -> bool {
        let foot = |x: f64, y: f64| Point3::new(x, y, 3.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let feet = [foot(8.0, 0.0), foot(0.0, 8.0)];
        let fill = Fill::of(Point3::new(0.0, 0.0, 0.0), up, feet, 0.0, round).unwrap();
        let c = 6.0 + gap;
        fill.meets(|n| Ok(c * n.x + c * n.y + 6.0), 1e-6).unwrap()
    }

    #[test]
    fn a_post_is_told_from_the_fill_it_misses() {
        let root = core::f64::consts::SQRT_2;
        // the round touches the post at r = 6 + (2 + sqrt 2) gap
        let touch = 2.0 / (2.0 + root);
        assert!(meets(touch - 1e-5, true) && !meets(touch + 1e-6, true));
        // the chamfer stands 8 / sqrt 2 off the edge
        let touch = (8.0 / root + 6.0) / root - 6.0;
        assert!(meets(touch - 1e-5, false) && !meets(touch + 1e-6, false));
    }
    /// A circle seen along almost its own normal, `n` and `z` one double apart from square: its reach is what
    /// its axes say, and not nothing.
    #[test]
    fn a_circle_reaches_along_almost_its_normal() {
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 1e-8, 0.0));
        let o = Point3::new(0.0, 0.0, 0.0);
        let frame = Frame::new(o, z, Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let circle = scx_curve::Circle::new(
            frame,
            Length::from_mm(5000.0),
            scx_num::frame::Sense::Forward,
        )
        .unwrap();
        let mut reach = Reach::default();
        assert!(reach.takes(&Curve::Circle(circle)));
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let far = reach
            .along(o, x, &mut Walk::new(&mut budget, &stop))
            .unwrap();
        // sin of the angle between them, 1e-8, by the radius
        assert!((5e-5..5e-5 + 1e-8).contains(&far), "{far}");
    }

    /// What comes into the fill by the zone less a rounding is taken as met, and by less than that not, in a
    /// small section and in a large one.
    #[test]
    fn what_rounding_leaves_open_is_met() {
        for size in [8.0, 8.0e5] {
            let up = Vec3::new(0.0, 0.0, 1.0);
            let feet = [Point3::new(size, 0.0, 0.0), Point3::new(0.0, size, 0.0)];
            let fill = Fill::of(Point3::new(0.0, 0.0, 0.0), up, feet, 0.0, false).unwrap();
            // a half plane past the chord, `depth` over it, seen the one way that bounds it
            let root = core::f64::consts::FRAC_1_SQRT_2;
            let met = |depth: f64| {
                let near = size * root - depth;
                let reach = |n: Vec3| {
                    let faces = -(n.x + n.y) * root > 1.0 - 1e-12;
                    Ok(if faces { -near } else { 1e12 })
                };
                fill.meets(reach, 1e-6).unwrap()
            };
            assert!(met(1e-6 + fill.doubt), "{size}");
            assert!(met(1e-6 - 0.5 * fill.doubt), "{size}");
            assert!(!met(1e-6 - 4.0 * fill.doubt), "{size}");
        }
    }
    /// A square chamfer far out, 2^30 from the origin both ways, asked for with setbacks of 8 and 0.45 of a
    /// step of a double there: its feet are stored at 8. A square post's nearest corner stands 9.947e-6 in
    /// by the stored feet and 1.0023e-5 by the asked ones, past the zone of 1e-5: it is met. A post a
    /// thousandth short of the chamfer is told clear there.
    #[test]
    fn a_contact_stored_far_out_is_no_miss() {
        let out = 1_073_741_824.0;
        let step = 1.0 / 4_194_304.0;
        let foot = 8.0 + 0.45 * step;
        let feet = [
            Point3::new(out + foot, out, 0.0),
            Point3::new(out, out + foot, 0.0),
        ];
        assert!(feet[0].x - out == 8.0 && feet[1].y - out == 8.0);
        let (o, up) = (Point3::new(out, out, 0.0), Vec3::new(0.0, 0.0, 1.0));
        // what the contact says it is off by is the least a double there may be
        let fill = Fill::of(o, up, feet, 0.5 * step, false).unwrap();
        let met = |x: f64, y: f64| {
            let mut reach = Reach::default();
            for [a, b] in [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]] {
                reach
                    .points
                    .push(Point3::new(out + x + a, out + y + b, 0.0));
            }
            let (stop, mut budget) = (Stop::new(), Budget::unlimited());
            let mut walk = Walk::new(&mut budget, &stop);
            fill.meets(|n| reach.along(o, n, &mut walk), 1e-5).unwrap()
        };
        let (x, y) = (4.0, 4.0 - 59.0 * step);
        let root = core::f64::consts::SQRT_2;
        let depth = |foot: f64| (foot - x - y) / root;
        assert!(depth(8.0) < 1e-5 && depth(foot) > 1e-5);
        assert!(met(x, y));
        assert!(!met(4.001, 4.001));
    }

    /// `edge` of `body` on a curve of straight pieces by the same parameter, `n` poles, the last but one
    /// `off` its line.
    pub(in super::super) fn redrawn(body: &Brep, edge: EdgeId, n: u32, off: f64) -> Brep {
        let e = body.edge(edge).unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("no curve")
        };
        let (a, b) = (interval.min(), interval.max());
        let at = |i: u32| a + (b - a) * f64::from(i) / f64::from(n - 1);
        let mut knots = vec![a];
        knots.extend((0..n).map(at));
        knots.push(b);
        // square to an edge along an axis
        let way = |i: u32| if i + 2 == n { off } else { 0.0 };
        let dir = curve.point(b) - curve.point(a);
        let square = if dir.x.abs() > 0.5 * dir.length() {
            Vec3::new(0.0, 1.0, 0.0)
        } else {
            Vec3::new(1.0, 0.0, 0.0)
        };
        let poles = (0..n)
            .map(|i| curve.point(at(i)) + square * way(i))
            .map(|p| [p.x, p.y, p.z])
            .collect();
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let curve = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
        let mut draft = body.edit();
        draft.edge_mut(edge).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(std::sync::Arc::new(curve)),
            interval: *interval,
        };
        draft
            .finish(&scx_brep::Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// An edge on a curve of many poles, a line but for the last inner one: the miss is paid for up to there,
    /// and stopped or spent on the way. A second question takes the answer known.
    #[test]
    fn an_edge_almost_a_line_is_paid_for_to_its_last_pole() {
        use super::super::alone::tests::{at_every_unit, posts};
        let (body, top) = posts(1);
        let edge = body.face(top).unwrap().uses().next().unwrap().edge().id();
        let near = Lines::of(&body).near;
        for (off, line) in [(5.0 * near, false), (0.0, true)] {
            let body = redrawn(&body, edge, 1600, off);
            let whole = at_every_unit(&|w| ends(&body, edge, &mut Lines::of(&body), w).map(drop));
            assert!(whole >= 100, "{off}: {whole}");
            let stop = Stop::new();
            let mut budget = Budget::unlimited();
            let mut lines = Lines::of(&body);
            let found = ends(&body, edge, &mut lines, &mut Walk::new(&mut budget, &stop)).unwrap();
            assert_eq!(!found.is_empty(), line, "{off}");
            let once = budget.used();
            ends(&body, edge, &mut lines, &mut Walk::new(&mut budget, &stop)).unwrap();
            assert!(budget.used() - once <= 2, "{off}");
        }
    }

    /// The loops of a face with a post of many sides, and the post read off its foot: stopped or spent at
    /// any unit on the way.
    #[test]
    fn a_dense_foot_is_paid_for_as_it_is_found() {
        use super::super::{
            alone::tests::{at_every_unit, many_sided},
            flooded,
        };
        let (body, top) = many_sided(40);
        let asked = BTreeSet::new();
        // each use is walked, then paid for by itself where its loop is enclosed
        assert!(at_every_unit(&|w| inner(&body, top, &asked, w).map(drop)) >= 44);
        // the flood of its faces from its walls: each use, and both sides of each edge but the foot's
        let foot = body.face(top).unwrap().loops().nth(1).unwrap();
        let rims: BTreeSet<EdgeId> = foot.uses().map(|u| u.edge().id()).collect();
        let across = |e: &EdgeId| {
            body.edge(*e)
                .unwrap()
                .fins()
                .map(|f| f.face)
                .find(|f| *f != top)
        };
        let walls: BTreeSet<FaceId> = rims.iter().filter_map(across).collect();
        let read = |w: &mut Walk<'_>| {
            let (faces, leaks) = flooded(&body, (top, &walls, &rims), &asked, w)?.unwrap();
            assert!(!leaks && faces.len() == 41);
            Ok(())
        };
        assert!(at_every_unit(&read) >= (200 + 2 * 160) / 16);
    }

    /// The straight pcurve from `a` over `[0, 1]` to `a + way`, on `n` poles that go on by `way` each: only the
    /// first piece of it is used. With `chart`, of a plane's chart, the poles are its 3-D curve's.
    fn long_drawn(a: Point2, way: Vec2, n: u32, chart: bool) -> scx_brep::UseGeom {
        use std::sync::Arc;
        let mut knots = vec![0.0];
        knots.extend((0..n).map(f64::from));
        knots.push(f64::from(n - 1));
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let at = |i: u32| [a.x + way.x * f64::from(i), a.y + way.y * f64::from(i)];
        let interval = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let curve = if chart {
            let poles = (0..n).map(|i| [at(i)[0], at(i)[1], 0.0]).collect();
            let curve = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
            let forward = scx_num::frame::Sense::Forward;
            let plane = scx_curve::ChartKind::Plane;
            let chart = scx_curve::Chart::new(Frame::WORLD, forward, plane).unwrap();
            let curve = Curve::Nurbs(Arc::new(curve));
            let on = scx_curve::OnChart::new(curve, chart, interval, [a, a + way]).unwrap();
            scx_curve::Curve2::OnChart(Arc::new(on))
        } else {
            let curve = scx_nurbs::NurbsCurve::new(knots, (0..n).map(at).collect(), None).unwrap();
            scx_curve::Curve2::Nurbs(Arc::new(curve))
        };
        scx_brep::UseGeom::Pcurve { curve, interval }
    }

    /// A square hole's loop with one side on a curve of many poles, of which it takes the first piece: the
    /// poles are paid for before the loop is enclosed, stopped or spent at any unit on the way, and past the
    /// most a loop may come to it is not read, at no cost. The same loop on few poles is told a hole.
    #[test]
    fn a_dense_pcurve_is_paid_for_or_not_read() {
        use super::super::{LOOP_MOST, UNITS_PER_PART, alone::tests::at_every_unit};
        const PARTS: u64 = 2 * 16 * UNITS_PER_PART;
        let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let square = |n: u32, chart: bool| {
            let sides = [
                ([0.0, 0.0], [0.0, 1.0], n),
                ([0.0, 1.0], [1.0, 0.0], 2),
                ([1.0, 1.0], [0.0, -1.0], 2),
                ([1.0, 0.0], [-1.0, 0.0], 2),
            ];
            let uses = sides.map(|([x, y], [dx, dy], n)| {
                let geom = long_drawn(Point2::new(x, y), Vec2::new(dx, dy), n, chart);
                scx_brep::EdgeUse::new(EdgeId::from_raw(0), scx_num::frame::Sense::Forward, geom)
            });
            scx_brep::LoopRecord::new(uses.to_vec())
        };
        let hole = Outer::Read(Some(false));
        for chart in [false, true] {
            // four uses, and a unit for four poles, the short sides' six among them; then each side's four
            // parts, boxed and their area read once
            for (n, work) in [(10, 8), (2000, 506)] {
                let work = work + PARTS;
                let l = square(n, chart);
                let whole = at_every_unit(&|w| {
                    assert_eq!(w.is_outer(&l, &plane)?, hole);
                    Ok(())
                });
                assert_eq!(whole, work, "{n} {chart}");
            }
            let stop = Stop::new();
            for (n, read, paid) in [
                (16_362, hole, LOOP_MOST as u64 + PARTS),
                (16_363, Outer::Unread, 0),
                (200_000, Outer::Unread, 0),
            ] {
                let mut budget = Budget::unlimited();
                let mut walk = Walk::new(&mut budget, &stop);
                let told = walk.is_outer(&square(n, chart), &plane).unwrap();
                assert_eq!((told, budget.used()), (read, paid), "{n} {chart}");
            }
        }
    }

    /// A hole between a wave of `n` cubics, each 3 long and at a slope of 1 at most, and the same wave `gap`
    /// above it, all `size` times as large but for the gap.
    fn thin_strip(n: u32, size: f64, gap: f64) -> scx_brep::LoopRecord {
        use scx_num::frame::Sense;
        let drawn = |degree: usize, poles: Vec<[f64; 2]>, ends: usize| {
            let knots = [vec![0.0; ends], vec![1.0; ends]].concat();
            let knots = scx_nurbs::KnotVector::new(degree, knots).unwrap();
            let curve = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
            scx_brep::UseGeom::Pcurve {
                curve: scx_curve::Curve2::Nurbs(std::sync::Arc::new(curve)),
                interval: scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
            }
        };
        let piece = |i: u32, up: f64| {
            let x = 3.0 * f64::from(i);
            let p = [[x, 0.0], [x + 1.0, 1.0], [x + 2.0, -1.0], [x + 3.0, 0.0]];
            p.map(|[x, y]| [size * x, size * y + up]).to_vec()
        };
        let back = |mut p: Vec<[f64; 2]>| {
            p.reverse();
            p
        };
        let far = 3.0 * size * f64::from(n);
        // up the near end, along the upper wave, down the far end and back: clockwise
        let mut sides = vec![drawn(1, vec![[0.0, 0.0], [0.0, gap]], 2)];
        sides.extend((0..n).map(|i| drawn(3, piece(i, gap), 4)));
        sides.push(drawn(1, vec![[far, gap], [far, 0.0]], 2));
        sides.extend((0..n).rev().map(|i| drawn(3, back(piece(i, 0.0)), 4)));
        let uses = sides
            .into_iter()
            .zip(0..)
            .map(|(geom, i)| scx_brep::EdgeUse::new(EdgeId::from_raw(i), Sense::Forward, geom));
        scx_brep::LoopRecord::new(uses.collect())
    }

    /// A thin strip between two waves is cut again and again before the sign of its area shows, or does not:
    /// each part is paid for, so it is stopped or spent on the way, and is given up after a fixed number of
    /// them. The same waves well apart are told a hole at once.
    #[test]
    fn a_thin_loop_is_paid_for_as_it_is_cut() {
        use super::super::{PARTS_MOST, UNITS_PER_PART, alone::tests::at_every_unit, loop_work};
        let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let easy = thin_strip(3, 1.0, 1.0);
        let whole = at_every_unit(&|w| {
            assert_eq!(w.is_outer(&easy, &plane)?, Outer::Read(Some(false)));
            Ok(())
        });
        assert!(whole < 200 * UNITS_PER_PART, "{whole}");
        let free = Stop::new();
        // told in seconds, or not told at all
        for (n, size) in [(1000, 1.0), (10, 100.0), (1000, 100.0)] {
            let l = thin_strip(n, size, 2e-5);
            let first = loop_work(&l).unwrap() as u64;
            let most = first + UNITS_PER_PART * PARTS_MOST as u64;
            let mut budget = Budget::unlimited();
            let told = Walk::new(&mut budget, &free).is_outer(&l, &plane);
            assert_eq!(told.unwrap(), Outer::Unread, "{n} {size}");
            assert_eq!(budget.used(), most, "{n} {size}");
            for parts in [0, 1, 1000] {
                let stop = Stop::new();
                let mut budget = Budget::unlimited();
                let mut walk = Walk::new(&mut budget, &stop);
                walk.fuse = Some(first + parts);
                let told = walk.is_outer(&l, &plane);
                assert!(matches!(told, Err(InsertError::Stopped)), "{n} {size}");
                let spent = first + UNITS_PER_PART * parts;
                assert_eq!(budget.used(), spent, "{n} {size}");
                let mut budget = Budget::new(spent);
                let told = Walk::new(&mut budget, &free).is_outer(&l, &plane);
                assert!(matches!(told, Err(InsertError::Exhausted(_))), "{n} {size}");
            }
        }
    }

    /// A pcurve through a plane's chart far out, whose first part is read over 5000 knots that the shift's
    /// plain numbers leave out: past the most a loop may take, so it is not read, and only its poles are paid
    /// for. On few knots there it is paid for by part, and stopped or spent before one.
    #[test]
    fn a_part_read_over_too_many_spans_is_not_begun() {
        use super::super::{UNITS_PER_PART, loop_work};
        let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let far = 4_503_599_627_370_496.0;
        let forward = scx_num::frame::Sense::Forward;
        let of = |n: u32| {
            let inner = (0..n).map(|i| 1.01 + 0.23 * (f64::from(i) + 0.5) / f64::from(n));
            let mut knots = vec![0.0, 0.0];
            knots.extend(inner);
            knots.extend([2.0, 2.0]);
            let poles = knots[1..knots.len() - 1]
                .iter()
                .map(|&t| [t, 0.0, 0.0])
                .collect();
            let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
            let curve = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
            let chart = scx_curve::Chart::new(Frame::WORLD, forward, scx_curve::ChartKind::Plane);
            let over = |a, b| scx_num::extent1d::Extent1d::new(a, b).unwrap();
            let on = scx_curve::OnChart::new(
                Curve::Nurbs(std::sync::Arc::new(curve)),
                chart.unwrap(),
                over(0.0, 2.0),
                [Point2::new(0.0, 0.0), Point2::new(2.0, 0.0)],
            );
            let shift = scx_curve::ParamShift::try_affine(1.25 * far, 1.25).unwrap();
            let on = on.unwrap().reparametrized(shift).unwrap();
            let geom = scx_brep::UseGeom::Pcurve {
                curve: scx_curve::Curve2::OnChart(std::sync::Arc::new(on)),
                interval: over(far, far + 1.0),
            };
            scx_brep::LoopRecord::new(vec![scx_brep::EdgeUse::new(
                EdgeId::from_raw(0),
                forward,
                geom,
            )])
        };
        let (free, dense, some) = (Stop::new(), of(5000), of(1000));
        let mut budget = Budget::unlimited();
        let told = Walk::new(&mut budget, &free).is_outer(&dense, &plane);
        assert_eq!(told.unwrap(), Outer::Unread);
        // what comes before that part has no length
        let before = 20 * UNITS_PER_PART;
        let first = loop_work(&dense).unwrap() as u64;
        assert!((first..first + before).contains(&budget.used()));
        let first = loop_work(&some).unwrap() as u64;
        let mut budget = Budget::new(first + 1000 * UNITS_PER_PART);
        let told = Walk::new(&mut budget, &free).is_outer(&some, &plane);
        assert!(matches!(told, Err(InsertError::Exhausted(_))));
        assert!(budget.used() < first + 1010 * UNITS_PER_PART + before);
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let mut walk = Walk::new(&mut budget, &stop);
        walk.fuse = Some(first);
        let told = walk.is_outer(&some, &plane);
        assert!(matches!(told, Err(InsertError::Stopped)));
        assert_eq!(budget.used(), first);
    }

    /// A post in the corner of two walls, whose foot has one side on a pcurve of `n` poles: with few of them
    /// it is taken, and where they are too many to be read no post is, for the floor is not known to be clear.
    #[test]
    fn a_foot_too_long_to_read_leaves_the_blend_as_it_is() {
        use scx_boolean::{BooleanOp, boolean};
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut body: Option<Brep> = None;
        // the floor, the walls, the post by the corner and one clear of it
        for (o, size) in [
            ([-4.0, -4.0, -4.0], [34.0, 34.0, 4.0]),
            ([-4.0, -4.0, -4.0], [4.0, 34.0, 14.0]),
            ([-4.0, -4.0, -4.0], [34.0, 4.0, 14.0]),
            ([1.0, 1.0, -1.0], [4.0, 4.0, 15.0]),
            ([20.0, 20.0, -1.0], [4.0, 4.0, 15.0]),
        ] {
            let up = Vec3::new(0.0, 0.0, 1.0);
            let frame = Frame::new(Point3::new(o[0], o[1], o[2]), up, Vec3::new(1.0, 0.0, 0.0));
            let size = size.map(Length::from_mm);
            let part = scx_make::block(&frame.unwrap(), size, &mut plain.cx(&doc));
            let part = part.unwrap().body;
            body = Some(match body {
                None => part,
                Some(b) => {
                    let both = boolean(&b, &part, BooleanOp::Union, &mut plain.cx(&doc));
                    both.unwrap().body
                }
            });
        }
        let body = body.unwrap();
        let near = |p: Point3, q: Point3| (p - q).length() < 1e-9;
        let corner = [Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 10.0)];
        let edge = body.edges().find(|e| {
            let ends = e.ends().map(|v| body.vertex(v).unwrap().point());
            corner.iter().all(|c| ends.iter().any(|p| near(*p, *c)))
        });
        let edge = edge.unwrap().id();
        let floor = body.faces().find(|f| f.loops().count() == 3).unwrap().id();
        let foot = |x: f64| {
            let q = Point3::new(x, x, 0.0);
            let mut loops = body.face(floor).unwrap().loops();
            loops.position(|l| l.uses().any(|u| near(u.start().point(), q)))
        };
        // one side of a foot redrawn by the same parameter
        let drawn = |at: usize, n: u32| {
            let mut draft = body.edit();
            draft.edit_face(floor, |f| {
                let u = &mut f.loops[at].uses[0];
                let scx_brep::UseGeom::Pcurve { curve, interval } = &u.geom else {
                    panic!("no pcurve")
                };
                let (lo, len) = (interval.min(), interval.length());
                let (a, b) = (curve.point(lo), curve.point(interval.max()));
                let mut knots = vec![lo];
                knots.extend((0..n).map(|i| lo + len * f64::from(i)));
                knots.push(lo + len * f64::from(n - 1));
                let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
                let pole = |i: u32| a + (b - a) * f64::from(i);
                let poles = (0..n).map(|i| [pole(i).x, pole(i).y]).collect();
                let long = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
                u.geom = scx_brep::UseGeom::Pcurve {
                    curve: scx_curve::Curve2::Nurbs(std::sync::Arc::new(long)),
                    interval: *interval,
                };
            });
            draft.finish(&doc).map_err(|u| u.cause).unwrap().0
        };
        let asks = [BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(8.0)),
            section: Section::Circle,
        }];
        let asked = BTreeSet::from([edge]);
        let mut taken = |b: &Brep| {
            let mut budget = Budget::unlimited();
            let cx = plain.cx(&doc);
            let mut lines = Lines::of(b);
            let found = standing(b, &asks, &asked, &mut lines, &mut budget, &cx).unwrap();
            found.value.len()
        };
        let (by, clear) = (foot(1.0).unwrap(), foot(20.0).unwrap());
        assert_eq!(taken(&body), 1);
        for at in [by, clear] {
            assert_eq!(taken(&drawn(at, 10)), 1, "{at}");
            assert_eq!(taken(&drawn(at, 20_000)), 0, "{at}");
        }
    }

    /// The reads before the blend, too: the faces an edge ends on, their loops, and how far a boss reaches.
    #[test]
    fn a_read_ends_where_it_is_stopped_or_spent() {
        use super::super::alone::tests::{Read, faces, posts, stopped_or_spent};
        let (body, top) = posts(8);
        let boss: Vec<FaceId> = faces(&body, top, 3).into_iter().collect();
        let asked = BTreeSet::new();
        let stop = Stop::new();
        let reach = Reach::of(
            &body,
            &boss,
            &mut Walk::new(&mut Budget::unlimited(), &stop),
        );
        let reach = reach.unwrap().unwrap();
        // four edges run up from the slab's corners: one is walked over and over
        let edge = body
            .face(top)
            .unwrap()
            .loops()
            .next()
            .unwrap()
            .uses()
            .next()
            .unwrap();
        let edge = edge.edge().id();
        let (o, n) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let reads: [Read<'_>; 4] = [
            &|w| (0..8).try_for_each(|_| ends(&body, edge, &mut Lines::of(&body), w).map(drop)),
            &|w| inner(&body, top, &asked, w).map(drop),
            &|w| Reach::of(&body, &boss, w).map(drop),
            &|w| reach.along(o, n, w).map(drop),
        ];
        stopped_or_spent(&reads);
    }
}
