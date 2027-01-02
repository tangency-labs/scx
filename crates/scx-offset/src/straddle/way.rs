// Written for solidcorex. Apache-2.0.
//! The way between the hollow of an upright pin and that of the body it stands over an edge of
//! ([`super`], **The way through**).
//!
//! Seen along the pin's axis the wall beside the pin ends at two corner lines `L` and `R`, where the pin's
//! side leaves the wall's plane. The moved side and the moved wall do not meet, so what bounds the way at
//! each corner line is every point the wall's thickness away from it: a cylinder about the line,
//! tangent to the moved wall and to the moved side. Between the two cylinders the way is open. Along the axis
//! it ends at the moved faces across it, square or at a slant, which do meet the moved side and the moved
//! wall, as everywhere under [`Join::Extend`](crate::Join::Extend).
//!
//! **Why the wall is kept.** Let `K` be the region between the two lines: on the block's side of the
//! wall's plane the strip one wall deep over what the pin covers, on the pin's side the triangle from the
//! lines to the axis. About a point of `K` the half of a ball on the block's side lies in the block, where
//! nothing else is near ([`Way::clear`]), and the other half in the pin, unless the ball holds `L` or
//! `R`. So a point of `K` outside both cylinders has the wall all round across the axis, and along it by
//! the ends. Over a corner of two walls `K` has the corner of the moved walls in place of the straight line.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, NoItems};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, Entity, Face, FaceId, Origin, Use};
use scx_make::{Span as Height, block, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use super::{Boss, PLACES, Span, ends, ids, joined, largest, outward_plane, pay, pay_trims, size};
use crate::error::{OffsetDefect, OffsetError};
use crate::features::came_of;
use crate::join::{Offset, counted};
use crate::shell::operands_as;

/// Whether every round side of `boss` along its foot is a cylinder, and every face it stands on a plane,
/// one or more of them along its axis: the only shape a [`Way`] is read for.
pub(super) fn upright(
    body: &Brep,
    boss: &Boss,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let mut axis: Option<Vec3> = None;
    for &(p, _) in &boss.foot {
        pay(budget, stop, 1)?;
        match body.face(p).map(Face::surface) {
            Some(Surface::Plane(_)) => {}
            Some(Surface::Cylinder(c)) => axis = Some(c.frame().z().as_vec()),
            _ => return Ok(false),
        }
    }
    let Some(axis) = axis else { return Ok(false) };
    let mut along = false;
    for &a in boss.edges.keys() {
        pay(budget, stop, 1)?;
        let Some((_, n)) = body.face(a).and_then(outward_plane) else {
            return Ok(false);
        };
        along |= matches!(lies(n, axis, EFF_ZERO_RAD), Lies::Along);
    }
    Ok(along)
}

/// Whether the seam of a round side of `boss` lies within the resolution of a corner line of its foot. Taking such
/// a boss off grows its side with a second seam along the edge that is there, which the Boolean may not
/// order: the last digits decide. So a way is not made there, and the boss is declined by name.
pub(super) fn seam_on_corner(
    body: &Brep,
    boss: &Boss,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let zone = body.resolution().zone().mm();
    for e in boss.edges.values().flatten() {
        pay(budget, stop, 1)?;
        let Some(edge) = body.edge(*e) else { continue };
        for fin in edge.fins() {
            pay(budget, stop, 1)?;
            if !boss.faces.contains(&fin.face) {
                continue;
            }
            let Some(Surface::Cylinder(c)) = body.face(fin.face).map(Face::surface) else {
                continue;
            };
            let off = [edge.start(), edge.end()].map(|v| {
                let p = c.frame().to_local(v.point());
                fmath::hypot(p.x - c.radius().mm(), p.y)
            });
            // an edge across the axis ends at the seam wherever that cuts it
            if off.iter().all(|&d| d <= zone) && edge.start().id() != edge.end().id() {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// How a plane with the normal `n` lies to `axis`.
enum Lies {
    Along,
    /// Across it; whether the normal points up the axis.
    Across(bool),
    Slanted,
}

/// The [`Lies`] of a plane, along or across where it leans off that by no more than `lean`.
fn lies(n: Vec3, axis: Vec3, lean: f64) -> Lies {
    if n.dot(axis).abs() <= lean {
        Lies::Along
    } else if n.cross(axis).length() <= lean {
        Lies::Across(n.dot(axis) > 0.0)
    } else {
        Lies::Slanted
    }
}

/// A wall along the axis, seen along it.
struct Side {
    face: FaceId,
    /// Into the material, and how far that way from the axis the wall is.
    m: Vec2,
    c: f64,
}

/// A corner line, seen along the axis, and the edge of the foot on it.
struct Corner {
    at: Point2,
    edge: EdgeId,
}

/// The solid to unite with the two hollows, before it is made (module docs).
pub(super) struct Way {
    frame: Frame,
    outline: Vec<Segment>,
    /// The edge of the foot about which each segment runs.
    about: Vec<Option<EdgeId>>,
    span: [f64; 2],
    /// The moved faces that end it at a slant: a point of each, and its normal out of the material.
    cuts: Vec<(Point3, Vec3)>,
}

/// What the pin stands over, and the corner of the moved walls where there are two.
#[derive(Clone, Copy)]
enum Over {
    Wall,
    /// The corner of a pocket: what is open lies outside both walls.
    Pocket(Point2),
    /// The body's own corner: what is open lies outside either.
    Outer(Point2),
}

impl Over {
    const fn corner(self) -> Option<Point2> {
        match self {
            Self::Wall => None,
            Self::Pocket(k) | Self::Outer(k) => Some(k),
        }
    }
}

/// Where a way is read from.
pub(super) struct Site<'a> {
    pub(super) body: &'a Brep,
    pub(super) boss: &'a Boss,
    /// The boss by itself.
    pub(super) alone: &'a Brep,
    /// The body without it.
    pub(super) rest: &'a Brep,
    pub(super) opened: &'a BTreeSet<FaceId>,
    pub(super) wall: f64,
}

const ORIGIN: Point2 = Point2::new(0.0, 0.0);

/// The pin by itself: its frame, its radius and its ends, each with the face there.
type Pin = (Frame, f64, [(f64, FaceId); 2]);

impl Site<'_> {
    /// How far the face `f` moves in.
    fn moves(&self, f: FaceId) -> f64 {
        if self.opened.contains(&f) {
            0.0
        } else {
            self.wall
        }
    }

    /// The boss as one whole pin.
    fn pin(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<Pin>, OffsetError> {
        let zone = self.alone.resolution().zone().mm();
        let mut round: Option<(Frame, f64)> = None;
        let mut flats = Vec::new();
        for f in ids(self.alone.face_slots()).map(FaceId::from_raw) {
            pay(budget, stop, 1)?;
            let Some(face) = self.alone.face(f) else {
                continue;
            };
            match face.surface() {
                Surface::Cylinder(c) => {
                    let (at, r) = (*c.frame(), c.radius().mm());
                    match &round {
                        None => round = Some((at, r)),
                        Some((first, one)) => {
                            let off = first.to_local(at.origin());
                            let turned = first.z().as_vec().cross(at.z().as_vec()).length();
                            if fmath::hypot(off.x, off.y) > zone
                                || turned > EFF_ZERO_RAD
                                || r != *one
                            {
                                return Ok(None);
                            }
                        }
                    }
                }
                Surface::Plane(_) if flats.len() < 2 => match outward_plane(face) {
                    Some(plane) => flats.push((f, plane)),
                    None => return Ok(None),
                },
                _ => return Ok(None),
            }
        }
        let (Some((frame, r)), [a, b]) = (round, flats.as_slice()) else {
            return Ok(None);
        };
        let z = frame.z().as_vec();
        let end = |&(f, (o, n)): &(FaceId, (Point3, Vec3))| match lies(n, z, EFF_ZERO_RAD) {
            Lies::Across(up) => Some((up, (on_axis(&frame, o, n), f))),
            _ => None,
        };
        Ok(match (end(a), end(b)) {
            (Some((false, low)), Some((true, high))) | (Some((true, high)), Some((false, low))) => {
                Some((frame, r, [low, high]))
            }
            _ => None,
        })
    }

    /// The way, if the boss is a round pin upright to what it stands on and a hollow runs through beside it;
    /// `None` for any other shape, where the moved faces meet after all, or where
    /// something else is near.
    pub(super) fn way(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<Way>, OffsetError> {
        let (w, zone) = (self.wall, self.rest.resolution().zone().mm());
        let Some((pin, r, [low, high])) = self.pin(budget, stop)? else {
            return Ok(None);
        };
        let z = pin.z().as_vec();
        let mut span = [low.0 + self.moves(low.1), high.0 - self.moves(high.1)];
        // A wall that leans by no more than the resolution over the pin's length is read as upright, where it is
        // beside the middle of the pin: the axis' origin may be far from it.
        let lean = zone / (high.0 - low.0).max(2.0 * r);
        let middle = pin.origin() + z * ((low.0 + high.0) / 2.0);
        let (mut walls, mut across) = (Vec::new(), Vec::new());
        for &a in self.boss.edges.keys() {
            pay(budget, stop, 1)?;
            let Some((o, n)) = self.rest.face(a).and_then(outward_plane) else {
                return Ok(None);
            };
            match lies(n, z, lean) {
                Lies::Along if walls.len() < 2 && !self.opened.contains(&a) => {
                    walls.push((a, o, n));
                }
                Lies::Along => return Ok(None),
                Lies::Across(_) | Lies::Slanted => across.push((o, n, self.moves(a))),
            }
        }
        let Some(&(_, _, n)) = walls.first() else {
            return Ok(None);
        };
        let Some(frame) = Frame::new(pin.origin(), z, -n) else {
            return Ok(None);
        };
        if span[1] - span[0] < zone || r - w < zone {
            return Ok(None);
        }
        let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
        let mut sides = Vec::with_capacity(walls.len());
        for (face, o, n) in walls {
            let m = Vec2::new(-n.dot(x), -n.dot(y));
            let c = -n.dot(o - middle);
            sides.push(Side { face, m, c });
        }
        let Some([left, right]) = self.corners(&sides, &frame, budget, stop)? else {
            return Ok(None);
        };
        if (left.0.at - right.0.at).length() - 2.0 * w < zone {
            return Ok(None);
        }
        let Some(over) = between(&sides, [&left, &right], r, w, zone) else {
            return Ok(None);
        };
        let (mut outline, mut about) = (Vec::new(), Vec::new());
        // From the axis to the left cylinder, over the moved wall to the right one, and back.
        let ends = [&left, &right].map(|(corner, i)| {
            let inner = corner.at + (ORIGIN - corner.at) * (w / r);
            let m = sides.get(*i).map_or(Vec2::new(0.0, 0.0), |s| s.m);
            (inner, corner.at + m * w)
        });
        let [(a, b), (d, c)] = ends;
        let arc = |centre: Point2, start: Point2, end: Point2| {
            let (u, v) = (start - centre, end - centre);
            let sense = if u.x * v.y - u.y * v.x > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            }
        };
        let mut add = |s: Segment, e: Option<EdgeId>| {
            outline.push(s);
            about.push(e);
        };
        let line = |start, end| Segment::Line { start, end };
        add(line(ORIGIN, a), None);
        add(arc(left.0.at, a, b), Some(left.0.edge));
        let mut from = b;
        if let Some(k) = over.corner() {
            add(line(from, k), None);
            from = k;
        }
        add(line(from, c), None);
        add(arc(right.0.at, c, d), Some(right.0.edge));
        add(line(d, ORIGIN), None);
        let mut ring = vec![ORIGIN, a, b, c, d];
        ring.extend(over.corner());
        // Where the way is at its full width: the nearest of the ends over the whole outline.
        let mut whole = span;
        let mut cuts = Vec::new();
        for (o, n, by) in across {
            pay(budget, stop, ring.len())?;
            let Some([from, to]) = heights(&frame, &ring, o, n) else {
                return Ok(None);
            };
            let (up, shift) = (n.dot(z) > 0.0, by / n.dot(z).abs());
            // Square where it is nowhere over the outline the resolution off its height on the axis.
            let at = on_axis(&frame, o, n);
            let square = (to - at).max(at - from) < zone;
            let [from, to] = if square { [at, at] } else { [from, to] };
            // The pin goes through a slanted face beside the whole way, before and after the move.
            if !square && (from - shift <= low.0 || to + shift >= high.0) {
                return Ok(None);
            }
            if up {
                span[1] = span[1].min(to - shift);
                whole[1] = whole[1].min(from - shift);
            } else {
                span[0] = span[0].max(from + shift);
                whole[0] = whole[0].max(to + shift);
            }
            if !square {
                cuts.push((o - n * by, n));
            }
        }
        if whole[1] - whole[0] < zone {
            return Ok(None);
        }
        let way = Way {
            frame,
            outline,
            about,
            span,
            cuts,
        };
        Ok(way
            .clear(self, &sides, over, &ring, budget, stop)?
            .then_some(way))
    }

    /// The two corner lines, each with the place of its wall in `sides`: where the pin's side meets the walls.
    fn corners(
        &self,
        sides: &[Side],
        frame: &Frame,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[(Corner, usize); 2]>, OffsetError> {
        let zone = self.rest.resolution().zone().mm();
        let mut found: Vec<(Corner, usize)> = Vec::new();
        for (i, side) in sides.iter().enumerate() {
            for &e in self.boss.edges.get(&side.face).into_iter().flatten() {
                pay(budget, stop, 1)?;
                let Some(edge) = self.body.edge(e) else {
                    continue;
                };
                let round = edge.fins().any(|x| {
                    self.boss.faces.contains(&x.face)
                        && (self.body.face(x.face))
                            .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_)))
                });
                if !round {
                    continue;
                }
                let at = [edge.start(), edge.end()].map(|v| {
                    let p = frame.to_local(v.point());
                    Point2::new(p.x, p.y)
                });
                if (at[0] - at[1]).length() > zone {
                    return Ok(None);
                }
                let known = (found.iter()).any(|(c, j)| *j == i && (c.at - at[0]).length() <= zone);
                if !known {
                    found.push((Corner { at: at[0], edge: e }, i));
                }
                if found.len() > 2 {
                    return Ok(None);
                }
            }
        }
        let Ok([a, b]) = <[(Corner, usize); 2]>::try_from(found) else {
            return Ok(None);
        };
        Ok((sides.len() == 1 || a.1 != b.1).then_some([a, b]))
    }
}

/// What the outline runs over between the two cylinders: straight on where there is one wall, by
/// the corner of the moved walls where there are two. `None` where the pin's moved side reaches
/// the moved walls, or the corner is not between the two lines.
fn between(
    sides: &[Side],
    [left, right]: [&(Corner, usize); 2],
    r: f64,
    w: f64,
    zone: f64,
) -> Option<Over> {
    // A moved side that only touches the moved wall lies inside the way there.
    let apart = |s: &Side| r - w <= s.c + w + zone;
    let (one, two) = match sides {
        [s] => return apart(s).then_some(Over::Wall),
        [one, two] => (one, two),
        _ => return None,
    };
    let det = one.m.x * two.m.y - one.m.y * two.m.x;
    if det.abs() <= EFF_ZERO_RAD {
        return None;
    }
    let meet = |w: f64| {
        let (c, d) = (one.c + w, two.c + w);
        Point2::new(
            (c * two.m.y - d * one.m.y) / det,
            (one.m.x * d - two.m.x * c) / det,
        )
    };
    // The pin stands over the corner itself, so that what it covers is one piece.
    if (meet(0.0) - ORIGIN).length() > r - zone {
        return None;
    }
    // How far each line lies inside the other wall: both out of it over a pocket's corner, both well in over
    // the body's own.
    let past = [left, right].map(|(c, i)| {
        let other = if *i == 0 { two } else { one };
        other.m.dot(c.at - ORIGIN) - other.c
    });
    let inner = past.iter().all(|&p| p < 0.0) && apart(one) && apart(two);
    let outer = past.iter().all(|&p| p - w >= zone) && (apart(one) || apart(two));
    match (inner, outer) {
        (true, _) => Some(Over::Pocket(meet(w))),
        (_, true) => Some(Over::Outer(meet(w))),
        _ => None,
    }
}

impl Way {
    /// Whether nothing else of `site.rest` comes within the wall of the way: every face lies on the open side of the
    /// walls the pin stands over, or its box, along one of the way's own directions, a wall off, or the whole
    /// way lies a wall off its plane.
    fn clear(
        &self,
        site: &Site<'_>,
        sides: &[Side],
        over: Over,
        ring: &[Point2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let o = self.frame.origin();
        let (x, y) = (self.frame.x().as_vec(), self.frame.y().as_vec());
        let mut ways = vec![(self.frame.z().as_vec(), self.span)];
        let mut across: Vec<Vec2> = vec![Vec2::new(0.0, 1.0)];
        across.extend(sides.iter().map(|s| s.m));
        for u in across {
            // The arcs bulge into the way, so its corners hold it.
            let at = ring.iter().map(|&p| u.dot(p - ORIGIN));
            let span = at.fold([f64::INFINITY, f64::NEG_INFINITY], |s, a| {
                [s[0].min(a), s[1].max(a)]
            });
            ways.push((x * u.x + y * u.y, span));
        }
        for f in ids(site.rest.face_slots()).map(FaceId::from_raw) {
            pay(budget, stop, 1)?;
            let Some(face) = site.rest.face(f) else {
                continue;
            };
            if site.boss.edges.contains_key(&f) {
                continue;
            }
            let need = site.moves(f);
            let mut far = false;
            for &(u, [low, high]) in &ways {
                let Some(([a, b], off)) = along(face, u, o, budget, stop)? else {
                    return Ok(false);
                };
                if a - high >= need - off || low - b >= need - off {
                    far = true;
                    break;
                }
            }
            if let Some((at, n)) = outward_plane(face).filter(|_| !far) {
                // the corners of the way, over the plane
                pay(budget, stop, 2 * ring.len())?;
                let mut over = [f64::INFINITY, f64::NEG_INFINITY];
                for p in ring {
                    for h in self.span {
                        let p = o + x * p.x + y * p.y + self.frame.z().as_vec() * h;
                        let d = n.dot(p - at);
                        over = [over[0].min(d), over[1].max(d)];
                    }
                }
                let places = largest(o) + largest(at);
                let off = PLACES * (places + self.span[0].abs().max(self.span[1].abs()));
                far = over[0] >= need + off || -over[1] >= need + off;
            }
            if far {
                continue;
            }
            if need == 0.0 {
                return Ok(false);
            }
            let mut outside = 0;
            for s in sides {
                let u = x * s.m.x + y * s.m.y;
                let Some(([_, b], off)) = along(face, u, o, budget, stop)? else {
                    return Ok(false);
                };
                outside += usize::from(b <= s.c + off);
            }
            let open = match over {
                Over::Wall | Over::Outer(_) => outside > 0,
                Over::Pocket(_) => outside == sides.len(),
            };
            if !open {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// `made` with the way, and its cylinders as offsets of the foot's edges.
    pub(super) fn joined_to(
        &self,
        made: &Brep,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Done<Offset>>, OffsetError> {
        pay(budget, cx.stop, self.outline.len())?;
        let Ok(region) = Region::new(self.outline.clone(), Vec::new(), cx.doc.resolution()) else {
            return Ok(None);
        };
        let [low, high] = self.span.map(Length::from_mm);
        let made_way = |cx: &mut Cx<'_>| extrude(&region, &self.frame, Height::new(low, high), cx);
        let solid = match counted(budget, cx, made_way, |_| None::<&Report<Offset>>)? {
            Ok(solid) => solid,
            Err(e) => {
                return match e.kind() {
                    ErrorKind::Refused | ErrorKind::Unsupported => Ok(None),
                    kind => Err(OffsetError::of_spent(kind)
                        .unwrap_or(OffsetError::Defect(OffsetDefect::Geometry))),
                };
            }
        };
        let mut tubes: BTreeMap<FaceId, EdgeId> = (solid.faces.walls.iter().flatten())
            .zip(&self.about)
            .filter_map(|(&f, e)| Some((f, (*e)?)))
            .collect();
        let mut solid = solid.body;
        let mut told: Report<Offset> = Report::empty(0);
        for &(o, n) in &self.cuts {
            let Some(cut) = self.cut(&solid, o, n, budget, cx)? else {
                return Ok(None);
            };
            let mut kept = BTreeMap::new();
            for f in ids(cut.body.face_slots()).map(FaceId::from_raw) {
                pay(budget, cx.stop, 1)?;
                if cut.body.face(f).is_none() {
                    continue;
                }
                let mut of = came_of(&cut.changes, f);
                loop {
                    pay(budget, cx.stop, 1)?;
                    match of.next() {
                        Some(Origin::Face(x)) => {
                            if let Some(&e) = tubes.get(&x) {
                                kept.insert(f, e);
                            }
                        }
                        Some(_) => {}
                        None => break,
                    }
                }
            }
            (solid, tubes) = (cut.body, kept);
            told.extend(cut.report.kind());
        }
        let mut both = joined(made, &solid, BooleanOp::Union, budget, cx)?;
        both.changes = operands_as(both.changes, |x| {
            let tube = match x {
                Entity::Face(f) => tubes.get(&f),
                _ => None,
            };
            vec![tube.map_or(Origin::Free, |&e| Origin::Offset(Entity::Edge(e)))]
        });
        let mut both = both.kind();
        both.report.extend(told);
        Ok(Some(both))
    }

    /// `solid`, the way made as long as its slanted ends need, without what lies out of the plane through `o`
    /// with the normal `n`.
    fn cut(
        &self,
        solid: &Brep,
        o: Point3,
        n: Vec3,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Done<NoItems>>, OffsetError> {
        pay(budget, cx.stop, 1)?;
        // A box on the plane that holds all of the way's height over it and is as wide as it all round.
        let far = 2.0 * size(solid, budget, cx.stop)?;
        let z = self.frame.z().as_vec();
        let middle = self.frame.origin() + z * ((self.span[0] + self.span[1]) / 2.0);
        let on = middle - n * n.dot(middle - o);
        // A slanted face is not across the axis, so the two span a plane.
        let Some(at) = Frame::new(on, n, z) else {
            return Ok(None);
        };
        let corner = on - (at.x().as_vec() + at.y().as_vec()) * far;
        let Some(at) = Frame::new(corner, n, z) else {
            return Ok(None);
        };
        let sides = [2.0 * far, 2.0 * far, far].map(Length::from_mm);
        let made = |cx: &mut Cx<'_>| block(&at, sides, cx);
        match counted(budget, cx, made, |_| None::<&Report<Offset>>)? {
            Ok(past) => joined(solid, &past.body, BooleanOp::Subtract, budget, cx).map(Some),
            Err(e) => match e.kind() {
                ErrorKind::Refused | ErrorKind::Unsupported => Ok(None),
                kind => Err(OffsetError::of_spent(kind)
                    .unwrap_or(OffsetError::Defect(OffsetDefect::Geometry))),
            },
        }
    }
}

/// Where the plane through `o` with the normal `n`, which is not along the axis of `frame`, meets that
/// axis. `o` may lie anywhere on the plane: its own height says nothing where the plane leans.
fn on_axis(frame: &Frame, o: Point3, n: Vec3) -> f64 {
    n.dot(o - frame.origin()) / n.dot(frame.z().as_vec())
}

/// The lowest and the highest place along the axis of `frame` where the plane through `o` with the normal `n` is over
/// the corners `ring`.
fn heights(frame: &Frame, ring: &[Point2], o: Point3, n: Vec3) -> Option<[f64; 2]> {
    let (x, y, z) = (frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec());
    let up = n.dot(z);
    let at = n.dot(o - frame.origin());
    let span = ring
        .iter()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |s, p| {
            let h = (at - p.x * n.dot(x) - p.y * n.dot(y)) / up;
            [s[0].min(h), s[1].max(h)]
        });
    span.iter().all(|h| h.is_finite()).then_some(span)
}

/// The heights over `o` along `u` between which `face` lies, and what rounding may
/// put them off by: by its edges where it is ruled,
/// by its box otherwise. `None` where neither is read.
fn along(
    face: Face<'_>,
    u: Vec3,
    o: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([f64; 2], f64)>, OffsetError> {
    let ruled = matches!(
        face.surface(),
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
    );
    if ruled {
        let edges = face.uses().map(Use::edge);
        let span: Option<Span> = ends(edges, u, budget, stop)?;
        return Ok(span.map(|s| (s.about(o), s.off + PLACES * largest(o))));
    }
    pay_trims(face, |n| pay(budget, stop, n))?;
    Ok(face.bounding_box().map(|b| {
        let (half, middle) = ((b.max() - b.min()) * 0.5, b.min() - o);
        let reach = half.x * u.x.abs() + half.y * u.y.abs() + half.z * u.z.abs();
        let at = u.dot(middle + half);
        let off = PLACES * largest(b.min()).max(largest(b.max())).max(largest(o));
        ([at - reach, at + reach], off)
    }))
}
