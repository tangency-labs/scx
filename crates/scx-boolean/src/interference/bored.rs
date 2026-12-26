// Written for solidcorex. Apache-2.0.
//! How deep a pin is sunk in the wall of its own bore (issue 521).
//!
//! No plane parts a pin from the plate round its bore, so a push that parts their ranges along a direction moves the
//! pin all the way out of the plate, where a little one across the axes frees it in the bore. This finds such a push
//! and proves it.
//!
//! - *Above.* `b` moved by a vector `w` is searched against `a` again ([`contact`]). Where their interiors are proved
//!   disjoint and their boundaries at least `g > 0` apart, any push that differs from `w` by less than `g` leaves them
//!   so too: along the straight way between the two no point of `b`'s boundary moves by `g`, so the boundaries never
//!   meet. So a push of `|w| - g` along `w` frees `b`, and the depth is no more. The body searched is a copy whose
//!   numbers are rounded: what it may lie off the exact move is taken off `g` first (`drift`), and where that is not
//!   bounded the push proves nothing.
//! - *Below.* A point inside both bodies bounds the depth by the sum of its clearances from their boundaries
//!   ([`clearances`]). Where the bodies come free is where they were deepest, so the points tried are beside the nearest
//!   ones the search at the last push found, `b`'s taken back by it. Each is moved a hair into its own body
//!   ([`inward`]): what it loses to the other's boundary it gains from its own. A point the search found is on the
//!   boundary as stored, which at an edge may stand off its faces by what the edge records, with no material there. So
//!   it is moved further than that, and counts for nothing where it is not inside.
//!
//! The first push lays the pin's axis on the bore's at the middle of the stretch they share. The next are along the same
//! way, each to where the one before proved it free, a hair further out so that the search can prove a gap there. A pin
//! that leans too far to fit its bore is free at none of them, and nothing is proved.
//!
//! The two ends meet where the pin comes free of one place, along the push. One that comes free of two at once (off to
//! one side and leaning across it) is deeper than either place shows, and the lower end stays below by that.

mod drift;

use std::collections::BTreeSet;

use scx_bodyq::{
    ContactError, Foot, Interiors, contact, edge_distance, face_range_along, outward_normal_near,
};
use scx_brep::{Brep, Document, Edge, Entity, Face, FaceId, FaceSide, Vertex};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Bracket, Cylinder, Short, Surface};

use super::{clearances, query, recorded, stand_off};
use crate::error::BooleanError;
use crate::geom::Operands;

/// The most bores a push is tried from, the nearest axes first.
const BORES: usize = 4;

/// The most pushes tried from one bore. A pin off along the way it leans, or not leaning, is free at the second; one
/// that leans across the way it is off comes nearer to it with each.
const PUSHES: usize = 6;

/// The most units the pushes take in all. A short pin that leans, or one with a flat, keeps nearly one distance to the
/// bore along a whole rim, and the search for its gap can take millions of units; the depth was bracketed without it.
const UNITS: u64 = 1 << 16;

/// How far from along each other a pin's axis and a bore's may run: the cosine between them.
const ALONG: f64 = 0.9;

/// `depth`'s bracket for operands whose interiors overlap, narrowed where one is a pin in a bore of the other's
/// (module docs), to about `width` where that is reached. Where [`UNITS`] or the budget's rest does not do, or a query does not take
/// the bodies' geometry, what is proved stands: the depth was bracketed without it.
pub(super) fn narrowed(
    ops: Operands<'_>,
    doc: Document,
    ix: Extent3d,
    depth: Bracket,
    [coin, width]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, BooleanError> {
    let mut depth = depth;
    // perf: up to `UNITS` more than the first bracket took, for an overlap no plane parts
    let mut rest = Budget::new(budget.remaining().min(UNITS));
    let found = (|| {
        for way in ways(ops, ix, depth.upper(), coin, &mut rest, stop)? {
            if depth.width() <= width {
                break;
            }
            push_along(ops, doc, way, &mut depth, [coin, width], &mut rest, stop)?;
        }
        Ok(())
    })();
    budget.record(rest.used().min(rest.limit()));
    match found {
        Ok(()) | Err(BooleanError::Exhausted { .. } | BooleanError::Unsupported(_)) => Ok(depth),
        Err(e) => Err(e),
    }
}

/// The pushes of `b`, shorter than `under`, that each lay the axis of a pin on that of the bore of the other body it
/// is in, at the middle of the stretch they share: the shortest first, no two within `coin` of each other.
fn ways(
    ops: Operands<'_>,
    ix: Extent3d,
    under: f64,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec3>, BooleanError> {
    let round = |body: &'_ Brep| -> Vec<(FaceId, Cylinder, bool)> {
        let of = |f: Face<'_>| match f.surface() {
            Surface::Cylinder(c) => bore(f, c).map(|bore| (f.id(), *c, bore)),
            _ => None,
        };
        body.faces_meeting(ix).filter_map(of).collect()
    };
    let (of_a, of_b) = (round(ops.a), round(ops.b));
    let mut out: Vec<(f64, Vec3)> = Vec::new();
    for (fa, ca, bore_a) in &of_a {
        for (fb, cb, bore_b) in &of_b {
            stop.check()?;
            budget.charge(1)?;
            let (wide, thin) = if *bore_a { (ca, cb) } else { (cb, ca) };
            if bore_a == bore_b || wide.radius() <= thin.radius() {
                continue;
            }
            let (oa, da) = (ca.frame().origin(), ca.frame().z().as_vec());
            let (ob, db) = (cb.frame().origin(), cb.frame().z().as_vec());
            let cos = da.dot(db);
            let (Some(fa), Some(fb)) = (ops.a.face(*fa), ops.b.face(*fb)) else {
                continue;
            };
            if cos.abs() < ALONG {
                continue;
            }
            budget.charge(2)?;
            let ra = face_range_along(fa, da).map_err(query)?;
            let rb = face_range_along(fb, da).map_err(query)?;
            let shared = Ivl::new(ra.lo.max(rb.lo), ra.hi.min(rb.hi));
            if shared.lo >= shared.hi {
                continue;
            }
            // the two axes' points at the middle height
            let pa = oa + da * (shared.mid() - oa.to_vec().dot(da));
            let pb = ob + db * ((pa - ob).dot(da) / cos);
            let way = pa - pb;
            let long = way.length();
            if long > coin && long < under && long < wide.radius().mm() {
                out.push((long, way));
            }
        }
    }
    out.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut kept: Vec<Vec3> = Vec::new();
    for (_, way) in out {
        if kept.len() < BORES && kept.iter().all(|k| (*k - way).length() > coin) {
            kept.push(way);
        }
    }
    Ok(kept)
}

/// Whether the cylinder face `f` is a bore, its material outside: `None` where it does not part material from none.
fn bore(f: Face<'_>, c: &Cylinder) -> Option<bool> {
    let solid = |side| f.shell(side).region().is_solid();
    let (front, back) = (solid(FaceSide::Front), solid(FaceSide::Back));
    // the normal, on the front, runs away from the axis for a forward sense
    (front != back).then(|| front == (c.sense().sign() > 0.0))
}

/// Pushes `b` along `way`, first by all of it, and narrows `depth` by what each push proves (module docs).
fn push_along(
    ops: Operands<'_>,
    doc: Document,
    way: Vec3,
    depth: &mut Bracket,
    [coin, width]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let Some((mut by, u)) = way.length_and_unit() else {
        return Ok(());
    };
    let u = u.as_vec();
    for _ in 0..PUSHES {
        let push = u * by;
        let Some(moved) = moved(ops.b, push, doc, budget)? else {
            return Ok(());
        };
        // the search is of the copy as rounded: what that may lie off the exact move is taken off its gap
        let Some(off) = drift::drift(ops.b, &moved, push) else {
            return Ok(());
        };
        let near = match contact(ops.a, &moved, Aim::Width(0.5 * coin), budget, stop) {
            Ok(c) => c,
            Err(ContactError::Short { why, .. }) => {
                return match why {
                    Short::Exhausted(e) => Err(BooleanError::of_budget(e)),
                    Short::Stopped => Err(BooleanError::Cancelled),
                    _ => Ok(()),
                };
            }
            Err(ContactError::Query(e)) => return Err(query(e)),
        };
        let clear = (Ivl::from(near.closest.gap.lower()) - Ivl::from(off)).lo;
        if near.interiors != Interiors::Disjoint || clear.is_nan() || clear <= 0.0 {
            return Ok(());
        }
        let long = push.map(Ivl::from).norm();
        let freed = (long - Ivl::from(clear)).hi.max(0.0);
        let upper = freed.min(depth.upper());
        let mut lower = depth.lower();
        if let Some(w) = near.closest.witness {
            let back = Foot {
                point: w.b.point - push,
                ..w.b
            };
            for (body, foot) in [(ops.a, w.a), (ops.b, back)] {
                if let Some(p) = inward(body, foot, coin, budget, stop)?
                    && let Some(both) = clearances(ops, p, budget, stop)?
                {
                    // rounded down as `inscribed`'s clearances are
                    lower = lower.max(both - 2.0 * coin);
                }
            }
        }
        // (two bounds that cross prove nothing: the bracket stays as it was)
        let Some(met) = Bracket::new(lower, upper) else {
            return Ok(());
        };
        *depth = met;
        // a hair out of where this one is proved free: nearer than that no gap is proved
        let next = freed + 0.5 * coin;
        if depth.width() <= width || next >= by {
            return Ok(());
        }
        by = next;
    }
    Ok(())
}

/// `body` moved by `by`, a unit a face; `None` where a record of it cannot be moved.
fn moved(
    body: &Brep,
    by: Vec3,
    doc: Document,
    budget: &mut Budget,
) -> Result<Option<Brep>, BooleanError> {
    budget.charge(u64::try_from(body.faces().len()).unwrap_or(u64::MAX))?;
    let mut draft = body.edit();
    if draft.transform(&Affine::translation(by), &doc).is_err() {
        return Ok(None);
    }
    Ok(draft.finish(&doc).ok().map(|(b, _)| b))
}

/// A point a hair inside the material of `body` beside the point `at` of its boundary, along the mean of the inward
/// normals of the faces about it: by three times the coincidence and what an edge or a vertex records there, so that it
/// is past what a stored edge may stand off to that side and past the zone of the edge there. `None` where the normals
/// give no way in. Whether it is inside is the caller's to ask.
fn inward(
    body: &Brep,
    at: Foot,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BooleanError> {
    let mut off = 0.0_f64;
    let mut edges: Vec<Edge<'_>> = Vec::new();
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    match at.entity {
        Entity::Face(f) => {
            faces.insert(f);
            // (a point of a face's trim is beside the edge that stands off it)
            for u in body.face(f).into_iter().flat_map(Face::uses) {
                let (e, most) = (u.edge(), stand_off(u));
                if most > 0.0
                    && edge_distance(body, e.id(), at.point, budget, stop)
                        .map_err(query)?
                        .mm()
                        <= most + coin
                {
                    edges.push(e);
                }
            }
        }
        Entity::Edge(e) => edges.extend(body.edge(e)),
        Entity::Vertex(v) => {
            let v = body.vertex(v);
            edges.extend(v.into_iter().flat_map(Vertex::edges));
            off = recorded(v.and_then(Vertex::accuracy));
        }
        _ => {}
    }
    for u in edges.iter().flat_map(|e| e.uses()) {
        off = off.max(stand_off(u));
        faces.insert(u.face().id());
    }
    let solid = |f: Face<'_>, side| f.shell(side).region().is_solid();
    let mut out = Vec3::ZERO;
    for id in faces {
        let walls = |f| solid(f, FaceSide::Front) != solid(f, FaceSide::Back);
        if body.face(id).is_some_and(walls) {
            let n = outward_normal_near(body, id, at.point, budget, stop).map_err(query)?;
            out += n.unwrap_or(Vec3::ZERO);
        }
    }
    let step = 3.0 * (off + coin);
    Ok(out
        .length_and_unit()
        .map(|(_, n)| at.point - n.as_vec() * step))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

    /// A plate with 7 x 7 bores.
    #[allow(clippy::unwrap_used)]
    fn sieve(doc: Document) -> Brep {
        let p = Point2::new;
        let corners = [p(-1.0, -1.0), p(13.0, -1.0), p(13.0, 13.0), p(-1.0, 13.0)];
        let rect = corners
            .into_iter()
            .zip(corners.into_iter().cycle().skip(1))
            .map(|(a, b)| Segment::line(a, b))
            .collect();
        let hole = |i: u32| {
            let at = p(f64::from(i % 7) * 2.0, f64::from(i / 7) * 2.0);
            vec![Segment::circle(at, 0.5, Sense::Forward)]
        };
        let region = Region::new(rect, (0..49).map(hole).collect(), doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        extrude(&region, &Frame::WORLD, span, &doc).unwrap().body
    }

    /// Two plates of 49 bores each hold 2401 pairs and no pin: none is looked at once the caller has stopped, and the
    /// answer is that it did.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn a_stop_ends_the_search_for_pins_at_the_next_pair() {
        let doc = Document::default();
        let body = sieve(doc);
        let ops = Operands { a: &body, b: &body };
        let (ix, depth) = (
            body.bounding_box().unwrap(),
            Bracket::new(0.0, 1.0).unwrap(),
        );
        let run = |stop: &Stop| {
            let mut budget = Budget::unlimited();
            let got = narrowed(ops, doc, ix, depth, [1e-5, 3e-5], &mut budget, stop);
            (got, budget.used())
        };
        let stop = Stop::new();
        let (got, used) = run(&stop);
        assert_eq!((got.unwrap(), used), (depth, 49 * 49));
        stop.set();
        let (got, used) = run(&stop);
        assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
        assert_eq!(used, 0);
    }

    /// A pin of 4.9, 2.4 long, leaning by 0.0796 in a bore of 5 through 4: the search after the first push takes over
    /// 65,536 units to close on the gap. The pushes end there, and the bracket they were given stands.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn the_pushes_take_no_more_than_their_units() {
        use scx_testkit::bodies::made::cylinder;
        let doc = Document::default();
        let (p, mm) = (Point2::new, Length::from_mm);
        let corners = [
            p(-20.0, -20.0),
            p(20.0, -20.0),
            p(20.0, 20.0),
            p(-20.0, 20.0),
        ];
        let rect = corners
            .into_iter()
            .zip(corners.into_iter().cycle().skip(1))
            .map(|(a, b)| Segment::line(a, b))
            .collect();
        let hole = vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)];
        let region = Region::new(rect, vec![hole], doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(4.0));
        let plate = extrude(&region, &Frame::WORLD, span, &doc).unwrap().body;
        let axis = Vec3::new(-0.0782, 0.0153, 0.9968);
        let axis = axis.normalized().unwrap().as_vec();
        let middle = Point3::new(0.1827, 0.0022, 1.339);
        let at = Frame::new(middle - axis * 1.2, axis, Vec3::Y).unwrap();
        let pin = cylinder(&at, mm(4.9), mm(2.4), &doc).unwrap().body;
        let ops = Operands { a: &plate, b: &pin };
        let ix = plate
            .bounding_box()
            .unwrap()
            .intersect(pin.bounding_box().unwrap())
            .unwrap();
        let depth = Bracket::new(0.0, 9.0).unwrap();
        let mut budget = Budget::unlimited();
        let got = narrowed(ops, doc, ix, depth, [1e-5, 3e-5], &mut budget, &Stop::new()).unwrap();
        assert!(
            budget.used() > 0 && budget.used() <= UNITS,
            "{}",
            budget.used()
        );
        assert!(got.lower() >= 0.0 && got.upper() <= 9.0, "{got:?}");
    }
}
