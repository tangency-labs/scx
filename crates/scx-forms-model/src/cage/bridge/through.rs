// Written for solidcorex. Apache-2.0.
//! Whether the faces of a bridge run through each other.
//!
//! A face between two strands, from one ring to the next, has four corners that seldom lie in one
//! plane. Its strands and its two ends are straight, and so is each way across it from strand to
//! strand at one height. Where these ways turn far, as at the waist of a twisted bridge, the row is
//! cut across, so that in no part a way turns by more than 60 degrees (or after [`DEEPEST`]
//! halvings). Each part of a face is then the four triangles round the middle of its corners.
//! Every two triangles are held against each other with exact signs. Two that share a corner or an
//! edge may meet there and nowhere else.
//!
//! The signs are exact for the triangles. The face between its straight ways is a little bent and
//! can differ from them by a small part of its own width.
//!
//! Triangles without area are passed over: their edges belong to others too.

use core::cmp::Ordering;
use core::ops::ControlFlow;
use std::collections::BTreeMap;

use scx_algo::box_tree::BoxTree;
use scx_num::extent3d::Extent3d;
use scx_num::predicates::{orient2d, orient3d};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::CageError;

/// A corner of a face: its name, the same wherever faces share it, and its place.
pub(super) type Corner = (usize, Point3);

type Triangle = [Corner; 3];

/// The ends of each face on one ring, in the same order on every ring.
type Level = Vec<[Corner; 2]>;

/// The most times a row is halved.
const DEEPEST: u32 = 12;

/// Whether any of the faces between `levels`, from each to the next, runs through another or
/// through itself. `names` is a number above all names of corners. `ask` hears of the work before
/// it is done, and its error ends the search.
pub(super) fn runs_through_itself<E: From<CageError>>(
    levels: &[Level],
    names: usize,
    mut ask: impl FnMut(usize) -> Result<(), E>,
) -> Result<bool, E> {
    let mut faces: Vec<[Corner; 4]> = Vec::new();
    let mut names = names;
    for (low, high) in levels.iter().zip(levels.iter().skip(1)) {
        // The parts of the row still to look at, the lowest last.
        let mut parts = vec![(low.clone(), high.clone(), DEEPEST)];
        while let Some((low, high, halvings)) = parts.pop() {
            ask(low.len())?;
            if halvings > 0 && low.iter().zip(&high).any(|(a, b)| turns_far(a, b)) {
                let middle = halfway(&low, &high, &mut names);
                parts.push((middle.clone(), high, halvings - 1));
                parts.push((low, middle, halvings - 1));
            } else {
                let ends = low.iter().zip(&high);
                faces.extend(ends.map(|(&[a, b], &[c, d])| [a, b, d, c]));
            }
        }
    }
    let mut fans: Vec<Vec<Triangle>> = Vec::new();
    let mut boxes: Vec<Extent3d> = Vec::new();
    for (face, name) in faces.iter().zip(names..) {
        ask(1)?;
        let fan = fan(face, name);
        for (i, one) in fan.iter().enumerate() {
            if fan.iter().skip(i + 1).any(|other| meet(one, other)) {
                return Ok(true);
            }
        }
        // (every corner is finite, so every face has a box)
        if let Some(bounds) = bounds(face) {
            fans.push(fan);
            boxes.push(bounds);
        }
    }
    ask(boxes.len())?;
    // Each two faces are held against each other as they are found, and none are kept.
    let own: Vec<usize> = (0..boxes.len()).collect();
    let ended = BoxTree::new(&boxes).visit_self_pairs_across(&own, 0.0, |pair| {
        if let Err(why) = ask(1) {
            return ControlFlow::Break(Err(why));
        }
        let pair = pair.and_then(|(a, b)| fans.get(a).zip(fans.get(b)));
        if pair.is_some_and(|(a, b)| a.iter().any(|one| b.iter().any(|other| meet(one, other)))) {
            return ControlFlow::Break(Ok(true));
        }
        ControlFlow::Continue(())
    });
    match ended {
        ControlFlow::Break(answer) => answer,
        ControlFlow::Continue(()) => Ok(false),
    }
}

/// Whether the way across a face turns by more than 60 degrees from `low` to `high`.
fn turns_far([a, b]: &[Corner; 2], [c, d]: &[Corner; 2]) -> bool {
    let (low, high) = (b.1 - a.1, d.1 - c.1);
    low.dot(high) < 0.5 * low.length() * high.length()
}

/// The level halfway between two. A corner gets one name for all faces that have it, from `names`
/// on.
fn halfway(low: &Level, high: &Level, names: &mut usize) -> Level {
    let mut named = BTreeMap::new();
    let mut between = |a: Corner, b: Corner| {
        let name = *named.entry((a.0, b.0)).or_insert_with(|| {
            *names += 1;
            *names - 1
        });
        (name, a.1.midpoint(b.1))
    };
    let ends = low.iter().zip(high);
    ends.map(|(&[a, b], &[c, d])| [between(a, c), between(b, d)])
        .collect()
}

fn bounds(face: &[Corner; 4]) -> Option<Extent3d> {
    let [first, rest @ ..] = face;
    let mut bounds = Extent3d::from_point(first.1)?;
    for corner in rest {
        bounds = bounds.union(Extent3d::from_point(corner.1)?);
    }
    Some(bounds)
}

/// The triangles from the middle of a face, named `name`, to its edges. A corner that follows
/// itself, where two strands share a point of an opening, counts once.
fn fan(face: &[Corner; 4], name: usize) -> Vec<Triangle> {
    let next = face.iter().cycle().skip(1);
    let edges: Vec<[Corner; 2]> = face
        .iter()
        .zip(next)
        .filter(|(a, b)| a.0 != b.0)
        .map(|(&a, &b)| [a, b])
        .collect();
    if let &[[a, _], [b, _], [c, _]] = edges.as_slice() {
        return [[a, b, c]].into_iter().filter(has_area).collect();
    }
    let mut middle = Vec3::ZERO;
    for [corner, _] in &edges {
        middle += corner.1.to_vec() / edges.len() as f64;
    }
    let middle = (name, middle.to_point());
    edges
        .into_iter()
        .map(|[a, b]| [middle, a, b])
        .filter(has_area)
        .collect()
}

/// The three views of space along an axis.
const VIEWS: [fn(Point3) -> Point2; 3] = [
    |p| Point2::new(p.x, p.y),
    |p| Point2::new(p.y, p.z),
    |p| Point2::new(p.z, p.x),
];

/// A view in which the triangle has an area, and so all of its plane is seen one to one.
fn view(&[a, b, c]: &Triangle) -> Option<fn(Point3) -> Point2> {
    VIEWS
        .into_iter()
        .find(|see| orient2d(see(a.1), see(b.1), see(c.1)).is_ne())
}

fn has_area(triangle: &Triangle) -> bool {
    view(triangle).is_some()
}

/// Whether the two triangles meet anywhere but in the corners or the edge they share.
fn meet(one: &Triangle, other: &Triangle) -> bool {
    let shared = |corner: &Corner, of: &Triangle| of.iter().any(|c| c.0 == corner.0);
    let own = |of: &Triangle, other: &Triangle| -> Vec<Point3> {
        of.iter()
            .filter(|&corner| !shared(corner, other))
            .map(|corner| corner.1)
            .collect()
    };
    match (own(one, other).as_slice(), own(other, one).as_slice()) {
        // An edge in common: they only meet elsewhere where one is folded onto the other.
        (&[p], &[q]) => {
            let [a, b, c] = one.map(|corner| corner.1);
            let edge: Vec<Point3> = one
                .iter()
                .filter(|&corner| shared(corner, other))
                .map(|corner| corner.1)
                .collect();
            let (&[from, to], Some(see)) = (edge.as_slice(), view(one)) else {
                return true;
            };
            let side = |r: Point3| orient2d(see(from), see(to), see(r));
            orient3d(a, b, c, q).is_eq() && side(p) == side(q)
        }
        // A corner in common: what they have elsewhere reaches the side across from it of one.
        (&[p, q], &[r, s]) => pierces(p, q, other) || pierces(r, s, one),
        (&[_, _, _], &[_, _, _]) => {
            let edges = |&[a, b, c]: &Triangle| [[a, b], [b, c], [c, a]];
            let through = |of: &Triangle, into: &Triangle| {
                edges(of).iter().any(|&[p, q]| pierces(p.1, q.1, into))
            };
            through(one, other) || through(other, one)
        }
        // The same three corners.
        _ => true,
    }
}

/// Whether the segment from `p` to `q` has a point of the triangle, its edges included.
fn pierces(p: Point3, q: Point3, triangle: &Triangle) -> bool {
    let [a, b, c] = triangle.map(|corner| corner.1);
    let (above, below) = (orient3d(a, b, c, p), orient3d(a, b, c, q));
    if above.is_eq() && below.is_eq() {
        return view(triangle).is_some_and(|see| lies_on(see(p), see(q), [a, b, c].map(see)));
    }
    if above == below {
        return false;
    }
    let turns = [[a, b], [b, c], [c, a]].map(|[from, to]| orient3d(p, q, from, to));
    one_way(turns)
}

/// Whether no two of these signs are opposite.
fn one_way(signs: [Ordering; 3]) -> bool {
    !(signs.contains(&Ordering::Less) && signs.contains(&Ordering::Greater))
}

/// [`pierces`] in the triangle's plane.
fn lies_on(p: Point2, q: Point2, [a, b, c]: [Point2; 3]) -> bool {
    let sides = [[a, b], [b, c], [c, a]];
    let inside = |r: Point2| one_way(sides.map(|[from, to]| orient2d(from, to, r)));
    inside(p) || inside(q) || sides.iter().any(|&[from, to]| touch([p, q], [from, to]))
}

/// Whether two segments of a plane have a point in common.
fn touch([p, q]: [Point2; 2], [r, s]: [Point2; 2]) -> bool {
    let (ends, others) = (
        [orient2d(p, q, r), orient2d(p, q, s)],
        [orient2d(r, s, p), orient2d(r, s, q)],
    );
    if [ends, others].concat().iter().all(|sign| sign.is_eq()) {
        // All on one line.
        let within = |a: f64, b: f64, c: f64, d: f64| a.min(b) <= c.max(d) && c.min(d) <= a.max(b);
        return within(p.x, q.x, r.x, s.x) && within(p.y, q.y, r.y, s.y);
    }
    let parted = |[a, b]: [Ordering; 2]| a == b && a.is_ne();
    !parted(ends) && !parted(others)
}

#[cfg(test)]
mod tests;
