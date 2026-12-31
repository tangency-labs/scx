// Written for solidcorex. Apache-2.0.
//! Where a concave chamfer lands past a side shorter than its setback.
//!
//! A chamfer's flat is the plane through its two feet, each its setback along its face from the
//! edge, the face carried on straight where it ends sooner. In the section square to the edge the
//! flat is a line through both feet, and what the chamfer adds lies between that line and the
//! body. Where a foot stands past a convex rim of its face, the body goes on over the faces past
//! the rim, and the line, run on from the foot, comes down on them or it does not:
//!
//! - it crosses the next face, carried on, before the foot: the fill ends there
//!   ([`super::line_fill_walls`]);
//! - it lands on that face, or on one past further rims, beyond the foot: the fill ends where it
//!   lands, its other sides the faces it stands on;
//! - it runs clear of them all, as beside a face that turns away as much as the flat does: there
//!   is no chamfer of that size, and it stays refused.
//!
//! The three go over into one another as the rim's angle does, and a rim of no angle leaves the
//! foot where it is. Every rim read runs along the whole edge, and every face past it is a plane
//! that holds the edge's direction, so the section is the same all along the edge.
//!
//! At an end the flat is cut on the end face's plane, and only where that face has an edge at each corner
//! of the section beside the body ([`ends_on`]): an end wall that bends away below a corner leaves the
//! plane behind, and the chamfer is refused. The corners alone are asked. It is no proof that the face
//! runs on between them: a recess there is for the checks of the end after this one.

use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Continued, FillWall, Round, near_segment, runs_along, unit};
use crate::InsertError;

/// One side of a fill past its face's rim, from the edge.
#[derive(Debug, Clone, Default)]
pub(super) struct Landing {
    /// The rims the side goes over, in turn from the edge, then the point the flat lands at;
    /// empty where the foot stands on its own face, or the flat does not land.
    pub(super) over: Vec<Vec3>,
    /// The faces past the rims, the one landed on last.
    pub(super) onto: Vec<FaceId>,
}

impl Landing {
    /// Where the flat lands.
    pub(super) fn end(&self) -> Option<Vec3> {
        self.over.last().copied()
    }
}

/// The landing of `r`'s side `k` (module docs), read from the faces and rims alone.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn landing(
    body: &Brep,
    r: &Round,
    k: usize,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Landing, InsertError> {
    let none = Landing::default();
    let chamfer = r.circle.is_none()
        && r.turned.is_none()
        && r.taper.is_none()
        && r.walls.iter().all(Option::is_none);
    let (Some(&foot), Some(&other), Some(&own)) =
        (r.feet.get(k), r.feet.get(1 - k), r.faces.get(k))
    else {
        return Ok(none);
    };
    let (Some(on), Some(along)) = (unit(foot), unit(foot - other)) else {
        return Ok(none);
    };
    if !chamfer {
        return Ok(none);
    }
    let Some((mut rim, mut at)) = far_rim(body, own, r.edge, r, tol, budget, stop)? else {
        return Ok(none);
    };
    if (foot - at).dot(on) <= tol {
        return Ok(none);
    }
    let mut out = Landing::default();
    // the faces come to, for the look whether one is come to again
    let mut been = BTreeSet::from([own]);
    been.extend(r.faces);
    let mut face = own;
    loop {
        budget.charge(1)?;
        stop.check()?;
        // the one face past the rim
        let mut past = body
            .edge(rim)
            .into_iter()
            .flat_map(scx_brep::Edge::fins)
            .map(|f| f.face)
            .filter(|&g| g != face);
        let (Some(g), None) = (past.next(), past.next()) else {
            return Ok(none);
        };
        if !been.insert(g) {
            return Ok(none);
        }
        let Some(Continued::Plane { normal, .. }) = Continued::of(body, g, r.dir) else {
            return Ok(none);
        };
        if normal.dot(r.dir).abs() > crate::fill_past_rim::SQUARE {
            return Ok(none);
        }
        let up = |q: Vec3| (q - at).dot(normal);
        // the face past the first rim, carried on, takes the foot or crosses the flat before it
        if out.over.is_empty() && (up(foot) <= 0.0 || up(other) <= tol) {
            return Ok(none);
        }
        out.over.push(at);
        out.onto.push(g);
        let next = far_rim(body, g, rim, r, tol, budget, stop)?;
        let falls = -along.dot(normal);
        if falls > crate::fill_past_rim::SQUARE {
            let land = foot + along * (up(foot) / falls);
            let way = next.map(|(_, q)| q - at);
            let before = way.is_none_or(|w| (land - at).dot(w) <= w.dot(w) + tol * w.length());
            // on the face's own side of its rim
            let from = (land - at).dot(way.unwrap_or(on));
            if before && from > 0.0 && (land - other).dot(along) > tol {
                // so near past the edge's own face the section has no side there that is told from
                // its others: the foot is as good as at the rim
                if out.over.len() == 1 && (land - at).length() <= 6.0 * tol {
                    return Ok(none);
                }
                // at the next rim, not a sliver short of it
                let end = next
                    .map(|(_, q)| q)
                    .filter(|q| (*q - land).length() <= tol)
                    .unwrap_or(land);
                if (end - at).length() > tol {
                    out.over.push(end);
                }
                return Ok(out);
            }
        }
        let Some((e, q)) = next else {
            return Ok(none);
        };
        (rim, at, face) = (e, q, g);
    }
}

/// Where `r`'s section, added and kept behind `walls`, ends beside the body: for each side the rims it
/// goes over and its last point there, which is where the flat lands, where the flat or the round's arc
/// crosses the wall that trims it, or the foot. `None` where one is not read: a wall that is no plane,
/// or a side with two.
fn beside(r: &Round, walls: &[FillWall]) -> Option<Vec<Vec3>> {
    let mut out = Vec::new();
    for (k, landed) in r.landed.iter().enumerate() {
        if landed.end().is_some() {
            out.extend(landed.over.iter().copied());
            continue;
        }
        let (foot, other) = (*r.feet.get(k)?, *r.feet.get(1 - k)?);
        let mut trim = None;
        for w in walls {
            let Continued::Plane { at, normal } = w.wall else {
                return None;
            };
            let base = (at - r.start).dot(normal);
            if foot.dot(normal) > base && trim.replace((normal, base)).is_some() {
                return None;
            }
        }
        let Some((normal, base)) = trim else {
            out.push(foot);
            continue;
        };
        out.push(foot * (base / foot.dot(normal)));
        let chord = other - foot;
        let across = |from: Vec3, way: Vec3| (base - from.dot(normal)) / way.dot(normal);
        out.push(match r.circle {
            None => foot + chord * across(foot, chord),
            // on the wall's line in the section, the crossing of the arc nearest the foot
            Some((centre, radius)) => {
                let line = unit(r.dir.cross(normal))?;
                let near = centre + normal * (base - centre.dot(normal));
                let half = radius * radius - (near - centre).dot(near - centre);
                if half < 0.0 {
                    return None;
                }
                let half = half.sqrt();
                let [a, b] = [near + line * half, near - line * half];
                if (a - foot).length() <= (b - foot).length() {
                    a
                } else {
                    b
                }
            }
        });
    }
    Some(out)
}

/// Whether the planar end face `g`, on the plane through `at` square to `n`, holds the corners of `r`'s
/// section beside the body, past a rim too: each point of [`beside`], carried along the edge onto the
/// plane, is on a straight edge of the face. What the face does between the corners is not read.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn ends_on(
    body: &Brep,
    (r, walls): (&Round, &[FillWall]),
    (g, at, n): (FaceId, Point3, Vec3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let (Some(face), Some(points)) = (body.face(g), beside(r, walls)) else {
        return Ok(false);
    };
    for p in points {
        let o = r.start + p;
        let q = o + r.dir * (n.dot(at - o) / n.dot(r.dir));
        let mut held = false;
        for u in face.uses() {
            budget.charge(1)?;
            stop.check()?;
            let edge = u.edge();
            let straight = matches!(
                edge.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            );
            held |= straight && near_segment(q, edge.start().point(), edge.end().point(), tol);
        }
        if !held {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The rim of the plane `face` across from its edge `from`, that runs along the whole of `r`'s
/// edge, and where it stands in the section from that edge; `None` where none does, or more
/// than one.
fn far_rim(
    body: &Brep,
    face: FaceId,
    from: EdgeId,
    r: &Round,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(EdgeId, Vec3)>, InsertError> {
    let Some(face) = body.face(face) else {
        return Ok(None);
    };
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Ok(None);
    }
    let mut found = None;
    for u in face.uses() {
        budget.charge(1)?;
        stop.check()?;
        let e = u.record().edge;
        if e == from {
            continue;
        }
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let straight = matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        let ends = [edge.start().point(), edge.end().point()].map(|p| {
            let w = p - r.start;
            w - r.dir * w.dot(r.dir)
        });
        if !straight
            || (ends[1] - ends[0]).length() > tol
            || runs_along(body, e, r, tol) != Some(true)
        {
            continue;
        }
        if found.replace((e, ends[0])).is_some() {
            return Ok(None);
        }
    }
    Ok(found)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::Document;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    use scx_testkit::bodies::made;

    use super::*;

    const LONG: f64 = 20.0;

    fn towards(degrees: f64) -> [f64; 2] {
        let (s, c) = fmath::sin_cos(degrees.to_radians());
        [c, s]
    }

    /// A corner along z between a floor to the left and a side 1.5 long at 65 degrees, which turns away
    /// over `n` flat pieces, 0.42 long together, into a long one at 58 degrees; and the chamfer of 2 in it.
    fn corner(n: u32) -> (Brep, Round) {
        let mut side = vec![[0.0, 0.0]];
        let mut go = |degrees: f64, long: f64| {
            let ([x, y], [c, s]) = (side[side.len() - 1], towards(degrees));
            side.push([x + long * c, y + long * s]);
        };
        go(65.0, 1.5);
        for i in 1..=n {
            go(60.0 - f64::from(i) / f64::from(n), 0.42 / f64::from(n));
        }
        go(58.0, 10.0);
        let [_, top] = side[side.len() - 1];
        let mut ring = vec![[-10.0, 0.0], [-10.0, -5.0], [30.0, -5.0], [30.0, top]];
        ring.extend(side.iter().rev());
        let at = |i: usize| {
            let [x, y] = ring[i % ring.len()];
            Point2::new(x, y)
        };
        let doc = Document::default();
        let lines = (0..ring.len()).map(|i| Segment::line(at(i), at(i + 1)));
        let region = Region::new(lines.collect(), vec![], doc.resolution()).unwrap();
        let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(LONG));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let through = |[x, y]: [f64; 2]| {
            let q = Point3::new(x, y, 0.5 * LONG);
            let on = |e: &scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-9
                }
                EdgeShape::Collapsed => false,
            };
            body.edges().find(on).unwrap().id()
        };
        let edge = through([0.0, 0.0]);
        let beside = |x: EdgeId| {
            let of = body.edge_faces(x);
            let mut both = body.edge_faces(edge).into_iter();
            both.find(|f| of.contains(f)).unwrap()
        };
        let faces = [beside(through([-10.0, 0.0])), beside(through(side[1]))];
        let [c, s] = towards(65.0);
        let ends = [
            body.edge(edge).unwrap().start().id(),
            body.edge(edge).unwrap().end().id(),
        ];
        let round = Round {
            chain: 0,
            edge,
            ask: 0,
            start: Point3::ORIGIN,
            dir: Vec3::Z,
            feet: [Vec3::X * -2.0, Vec3::new(2.0 * c, 2.0 * s, 0.0)],
            circle: None,
            equal_chamfer: Some(2.0),
            ends,
            faces,
            blend: None,
            turned: None,
            walls: [None; 2],
            taper: None,
            off: [false; 2],
            floors: [None; 2],
            note: None,
            arcs: Vec::new(),
            across: Vec::new(),
            beside: Vec::new(),
            landed: <[_; 2]>::default(),
        };
        (body, round)
    }

    /// The flat goes on over every small side to the long one. Each is come to once and costs its own
    /// edges and the step to it, so the work grows with their number and no faster; any shorter grant
    /// runs out by name, and a stop is a stop.
    #[test]
    fn a_side_in_many_pieces_is_walked_in_even_work() {
        for n in [8_u32, 64, 256] {
            let (body, r) = corner(n);
            let read = |budget: &mut Budget, stop: &Stop| landing(&body, &r, 1, 5e-6, budget, stop);
            let (mut free, go) = (Budget::unlimited(), Stop::new());
            let landed = read(&mut free, &go).unwrap();
            // the small sides and the long one, over the rim of each and down
            let pieces = n as usize + 1;
            assert_eq!([landed.onto.len(), landed.over.len()], [pieces, pieces + 1]);
            let once: BTreeSet<_> = landed.onto.iter().collect();
            assert_eq!(once.len(), pieces);
            // four edges of the first side, and of each past it, and one step to each of those
            let work = free.used();
            assert_eq!(work, 4 + 5 * pieces as u64, "{n}");
            for grant in 0..work {
                let short = read(&mut Budget::new(grant), &go);
                let spent = matches!(short, Err(InsertError::Exhausted(_)));
                assert!(spent, "{n}: {grant} of {work}");
            }
            let set = Stop::new();
            set.set();
            let stopped = read(&mut Budget::unlimited(), &set);
            assert!(matches!(stopped, Err(InsertError::Stopped)), "{n}");
        }
    }
}
