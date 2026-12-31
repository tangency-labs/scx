// Written for solidcorex. Apache-2.0.
//! The operands with the records that reach over a gap between them drawn in to what their
//! geometry needs (PF8878, PF8879, PF8880): the pin's
//! `operand_tolerances::tighten_for_clearance`, run before any contact is made.
//!
//! A record allows an edge or a vertex to stand off where it is stored. A post sunk 8e-5 into a
//! plate, its corners recorded to 1e-4, has each upright cross the plate's top 8e-5 from its
//! lower end: within the corner's record, so stage 2 took the crossing for the corner, and the
//! post's bottom for lying on the plate, while the faces themselves are 8e-5 apart. The union came
//! out as two lumps one inside the other, the common part was refused and the pocket was lost.
//!
//! So where two faces are proved apart, farther than their own accuracies reach, and a record
//! of either body reaches over that gap, the records of both bodies are measured again ([`scx_brep::need`]) and written as what the stored geometry needs. A record
//! the geometry does need (a corner stored off its edges) stays that wide. Nothing moves; only
//! accuracies go down, and what a record owes stays on it ([`scx_brep::op::rewrite`]).
//!
//! Where a record so needed would still reach over a gap, both bodies are read as they came, the classes read are held to a point inside
//! each piece, and the operation is refused where they disagree ([`hold_classes`]).
//!
//! What is proved apart ([`apart`]): a plane face that lies whole beside another's plane, nowhere on
//! it and nowhere past the records' reach of it, and a cylinder face that lies so inside or round
//! another's cylinder, what their axes stand or lean apart counted ([`sleeve`]). A turned block
//! runs past that reach, and its corner within a loose corner's record meets it, as in the pin.
//! Heights over a plane are enclosures of both faces over what they cover ([`crate::clear::height`]).
//! A net counts as the cylinder it is read as, off by the reading's bound.
//!
//! Against the pin: it asks exactly parallel planes, and circular rims about one centre in one
//! plane, and sets every record of both bodies to a quarter of the smallest gap, then widens each
//! to what it needs, if both pass a check at that. Here each record is written as its own need.
//! Every record is drawn in, as there: one at the far end of a wall is read for the whole wall
//! where its box meets the other body's.

use std::sync::Arc;

use scx_bodyq::PointClass;
use scx_brep::need::{Unsettled, edge_need, reach, vertex_need};
use scx_brep::{Brep, Changes, Document, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::certified::gamma;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface};

use crate::classify::{Class, Classes};
use crate::error::{BooleanError, BooleanRefusal};
use crate::geom::{Operands, Side, recorded};
use crate::imprint::Imprint;
use crate::reading::Readings;

/// An operand with records drawn in, and what that changed of it.
pub(crate) type Drawn = (Brep, Changes);

/// The operands of one meet, those drawn in held here ([`drawn_in`]).
#[derive(Debug, Default)]
pub(crate) struct DrawnIn {
    pub(crate) a: Option<Drawn>,
    pub(crate) b: Option<Drawn>,
}

impl DrawnIn {
    /// `ops` with each operand drawn in standing for the one it was made from: its ids are the
    /// same.
    pub(crate) fn ops<'a>(&'a self, ops: Operands<'a>) -> Operands<'a> {
        Operands {
            a: self.a.as_ref().map_or(ops.a, |(a, _)| a),
            b: self.b.as_ref().map_or(ops.b, |(b, _)| b),
        }
    }

    /// The changes `step` that made `body` of these operands, as from operand 0 as it came.
    pub(crate) fn since(self, step: Changes, body: &Brep) -> Changes {
        match self.a {
            Some((_, drawn)) => drawn.then(step, body, |o| o),
            None => step,
        }
    }
}

/// The two operands, each drawn in where a record of it reaches over a proved gap to the other
/// (module docs); `None` for an operand left as it is.
///
/// perf: one pass over the records of both; past that only where one is wider than the zone: the
/// face pairs once more and a closed form for each; where a record reaches over a gap, a gap
/// search for each edge recorded past the zone, and the closed forms again.
///
/// # Errors
///
/// [`crate::pairs::face_pairs`]'s, [`Readings::of`]'s, [`BooleanError::Exhausted`] and
/// [`BooleanError::Cancelled`].
pub(crate) fn drawn_in(
    ops: Operands<'_>,
    doc: Document,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<DrawnIn, BooleanError> {
    let loose = |body| widest(body, Asked::ToDraw).is_some();
    if !loose(ops.a) && !loose(ops.b) {
        return Ok(DrawnIn::default());
    }
    let pairs = crate::pairs::face_pairs(ops, stop)?;
    let reached = |ops: Operands<'_>, asked, budget: &mut Budget| {
        reached_over(ops, &pairs, asked, promotes, budget, stop)
    };
    if reached(ops, Asked::ToDraw, budget)?.is_none() {
        return Ok(DrawnIn::default());
    }
    let drawn = DrawnIn {
        a: drawn(ops.a, doc, budget, stop)?,
        b: drawn(ops.b, doc, budget, stop)?,
    };
    // both or neither, as the pin: records only part drawn in, one of them still reaching over a
    // gap, are read as they came. Asked of the pairs as they came: drawn in, the faces' boxes may
    // part though a corner still reaches across.
    if reached(drawn.ops(ops), Asked::Left, budget)?.is_some() {
        return Ok(DrawnIn::default());
    }
    Ok(drawn)
}

/// What [`reached_over`] is asked for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Asked {
    /// A gap the records of the edges and vertices reach over along a whole face: they are then
    /// drawn in ([`drawn_in`]).
    ToDraw,
    /// A gap those records, drawn in, reach over anywhere: at a corner beside the other body, all
    /// round it is read with the corner, and records drawn in unevenly there leave a section with
    /// no end.
    Left,
    /// As [`Asked::ToDraw`], the pcurve bounds of the faces' uses counted too ([`hold_classes`]).
    ToHold,
}

/// The first two faces proved apart over whose gap an accuracy of either body reaches (module
/// docs): twice, for an entity may stand off its place by its record and is read within it again,
/// each time with the zone its neighbour holds of the way ([`vertex_need`]).
fn reached_over(
    ops: Operands<'_>,
    pairs: &[(FaceId, FaceId)],
    asked: Asked,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[FaceId; 2]>, BooleanError> {
    let [ra, rb] = [ops.a, ops.b].map(|body| widest(body, asked));
    if ra.is_none() && rb.is_none() {
        return Ok(None);
    }
    let zone = ops.a.resolution().zone().mm();
    let mut readings = Readings::promoting(promotes);
    for &(fa, fb) in pairs {
        stop.check()?;
        let (Some(a), Some(b)) = (ops.a.face(fa), ops.b.face(fb)) else {
            continue;
        };
        let Some([near, far]) = apart(ops, [a, b], &mut readings, budget, stop)? else {
            continue;
        };
        if near > ops.coincidence(a.accuracy(), b.accuracy())
            && (if asked == Asked::Left { near } else { far })
                <= 2.0 * (ops.coincidence(ra, rb) + zone)
        {
            return Ok(Some([fa, fb]));
        }
    }
    Ok(None)
}

/// Holds the classes of `m`'s pieces to a point inside each, where a record its geometry needs
/// still reaches over a proved gap once drawn in. The contacts read within that record can then
/// have taken the place where a wall crosses the other body for a corner or an edge beside it, and
/// with the crossing gone, a piece on both sides of the other body has one class: a post sunk under
/// a plate's top came out whole beside it, or was dropped as inside it. A piece whose inside point
/// is proved on the other side from its class is refused.
///
/// perf: nothing where no accuracy is past the zone; a closed form for each face pair where one is; a point
/// against the other body for each piece, only where such a gap is left.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] naming the two faces beside the gap; the point
/// reading's [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
pub(crate) fn hold_classes(
    ops: Operands<'_>,
    pairs: &[(FaceId, FaceId)],
    m: &Imprint,
    classes: &Classes,
    proofs: Proofs,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let Some(faces) = reached_over(ops, pairs, Asked::ToHold, promotes, budget, stop)? else {
        return Ok(());
    };
    let read = crate::classify::Reading::certified(proofs);
    for (&piece, &class) in &classes.class {
        if matches!(class, Class::On { .. }) {
            continue;
        }
        let Some(&(side, _)) = classes.owner.get(&piece) else {
            continue;
        };
        stop.check()?;
        let other = ops.of(side.other());
        // a point that cannot be had or placed proves nothing
        let Ok(q) = crate::classify::inside(ops, m, side, piece) else {
            continue;
        };
        match read.class(other, q, budget, stop) {
            Ok(PointClass::In(r)) if crate::classify::class_of(other, r) != class => {
                return Err(BooleanError::Refused(
                    BooleanRefusal::ThinnerThanResolution { faces },
                ));
            }
            Ok(_) => {}
            Err(e) => {
                let e = crate::classify::bodyq(e, side, piece);
                if matches!(e, BooleanError::Exhausted { .. } | BooleanError::Cancelled) {
                    return Err(e);
                }
            }
        }
    }
    Ok(())
}

/// The widest accuracy counted for `asked` of `body` past its zone.
fn widest(body: &Brep, asked: Asked) -> Option<Accuracy> {
    let zone = body.resolution().zone().mm();
    (body.edges().map(|e| recorded(e.accuracy())))
        .chain(body.vertices().map(|v| recorded(v.accuracy())))
        .chain(
            (asked == Asked::ToHold)
                .then(|| body.faces().map(Face::accuracy))
                .into_iter()
                .flatten(),
        )
        .flatten()
        .filter(|a| a.length().mm() > zone)
        .max_by(|a, b| a.length().mm().total_cmp(&b.length().mm()))
}

/// Bounds, in mm, of the distances one of the faces `a` and `b` is proved to keep from the other's
/// surface: under the least and over the most of all of it, what the two may be off the cylinders
/// they are read as counted in both; `None` where nothing is proved.
fn apart(
    ops: Operands<'_>,
    [a, b]: [Face<'_>; 2],
    readings: &mut Readings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, BooleanError> {
    let na = crate::clear::normal(ops, (Side::A, a.id()), readings, budget, stop)?;
    let nb = crate::clear::normal(ops, (Side::B, b.id()), readings, budget, stop)?;
    if let (Some(na), Some(nb)) = (na, nb) {
        // the heights enclose both faces as they are, so a net's reading is in them already
        let heights = |f, of, n: Vec3| {
            // the unit normal's own rounding
            const UNIT: f64 = 8.0 * f64::EPSILON;
            let off = crate::clear::height(f, n)? - crate::clear::height(of, n)?;
            // over the plane, or under it
            let [near, far] = if off.lo > 0.0 {
                [off.lo, off.hi]
            } else {
                [-off.hi, -off.lo]
            };
            (near > 0.0).then_some([near * (1.0 - UNIT), far * (1.0 + UNIT)])
        };
        // the one whose farthest place is the nearer: the smaller face over the larger one's plane
        return Ok(nearer([heights(a, b, nb), heights(b, a, na)]));
    }
    let Some((ca, off_a)) = cylinder(ops, Side::A, a, readings, budget, stop)? else {
        return Ok(None);
    };
    let Some((cb, off_b)) = cylinder(ops, Side::B, b, readings, budget, stop)? else {
        return Ok(None);
    };
    let off = off_a + off_b;
    Ok(nearer([sleeve(&ca, &cb, a, off), sleeve(&cb, &ca, b, off)]))
}

/// The one of two pairs of bounds whose farthest place is the nearer, of two as far the one whose
/// nearest is the farther: never the first given.
fn nearer(found: [Option<[f64; 2]>; 2]) -> Option<[f64; 2]> {
    let found = found.into_iter().flatten();
    found.min_by(|p, q| p[1].total_cmp(&q[1]).then(q[0].total_cmp(&p[0])))
}

/// The cylinder `face` lies in and how far off it the face may be, in mm: its own, or the one its
/// net is read as.
fn cylinder(
    ops: Operands<'_>,
    side: Side,
    face: Face<'_>,
    readings: &mut Readings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Cylinder, f64)>, BooleanError> {
    if let Surface::Cylinder(c) = face.surface() {
        return Ok(Some((*c, 0.0)));
    }
    let read = readings.of(ops, side, face, budget, stop)?;
    Ok(read.and_then(|r| match r.surface() {
        Surface::Cylinder(c) => Some((*c, r.gap)),
        _ => None,
    }))
}

/// Bounds of the distances the face `on` of the cylinder `a` keeps from the cylinder `b`, the two
/// within `off` of theirs together; `None` where they may meet.
///
/// A point of `a` is its axis point `c` and the radius `r u`, `u` a unit vector square to `a`'s
/// axis. Seen along `b`'s axis `c` stands at most `far` from it: that distance is convex along
/// `a`'s axis, so it is largest at an end of the stretch, which the corners of the face's box
/// bound. The radius keeps its length but for what of `u` lies along `b`'s axis, at most the sine
/// `s` between the axes: it is seen `r sqrt(1 - s^2)` long or longer, and that is over
/// `r (1 - s^2)`. So the point stands between `r (1 - s^2) - far` and `r + far` from `b`'s axis,
/// all round and all along: axes apart or leaning spread the gap, and are not taken for one axis.
fn sleeve(a: &Cylinder, b: &Cylinder, on: Face<'_>, off: f64) -> Option<[f64; 2]> {
    let (oa, za) = (a.frame().origin(), a.frame().z().as_vec());
    let (ob, zb) = (b.frame().origin(), b.frame().z().as_vec());
    let bx = on.bounding_box()?;
    let (l, h) = (bx.min(), bx.max());
    // from axis to axis: the foot of a corner is never placed in the world, where far out it rounds
    // by more than the gap
    let across = oa - ob;
    let (mut far, mut size) = (0.0_f64, 0.0_f64);
    for x in [l.x, h.x] {
        for y in [l.y, h.y] {
            for z in [l.z, h.z] {
                let corner = Point3::new(x, y, z);
                let foot = across + za * (corner - oa).dot(za);
                far = far.max(foot.cross(zb).length());
                size = size.max((corner - oa).length() + (corner - ob).length());
            }
        }
    }
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let slack = gamma(64) * (size + ra + rb) + off;
    let lost = ra * za.cross(zb).length_squared();
    // from `b`'s wall outward
    let (lo, hi) = (ra - lost - far - rb, ra + far - rb);
    let [near, far] = if lo > 0.0 { [lo, hi] } else { [-hi, -lo] };
    let near = near - slack;
    (near > 0.0).then_some([near, far + slack])
}

/// `body` with its records drawn in; `None` where none goes down, or where the body
/// does not finish with them: it is then left as it came, as the pin leaves an operand that fails
/// its check.
fn drawn(
    body: &Brep,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Drawn>, BooleanError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    // The edges first, their ends held by the vertices as recorded; then each vertex by what
    // its edges, drawn in, leave it.
    let mut draft = body.edit();
    let mut some = false;
    for e in body.edges() {
        let was = reach(e.accuracy(), res);
        if was <= zone {
            continue;
        }
        let need = match edge_need(e, res, zone, budget, stop) {
            Ok(need) => need,
            Err(Unsettled::Exhausted(x)) => return Err(x.into()),
            Err(Unsettled::Stopped) => return Err(BooleanError::Cancelled),
        };
        if let Some(need) = need.filter(|&n| n < was)
            && let Some(edge) = draft.edge_mut(e.id())
        {
            scx_brep::op::rewrite(&mut edge.accuracy, record(need, zone));
            some = true;
        }
    }
    let on_edges = if some {
        let Ok(done) = draft.finish(&doc) else {
            return Ok(None);
        };
        Some(done)
    } else {
        None
    };
    let now = on_edges.as_ref().map_or(body, |(b, _)| b);
    let mut draft = now.edit();
    let mut some = false;
    for v in now.vertices() {
        let was = reach(v.accuracy(), res);
        if was <= zone {
            continue;
        }
        if let Some(need) = vertex_need(now, v.id()).filter(|&n| n < was)
            && let Some(vertex) = draft.vertex_mut(v.id())
        {
            scx_brep::op::rewrite(&mut vertex.accuracy, record(need, zone));
            some = true;
        }
    }
    if !some {
        return Ok(on_edges);
    }
    let Ok((made, step)) = draft.finish(&doc) else {
        return Ok(on_edges);
    };
    let changes = match on_edges {
        Some((_, first)) => first.then(step, &made, |o| o),
        None => step,
    };
    Ok(Some((made, changes)))
}

/// The record of an accuracy of `need` mm: none within the zone, which every entity has.
pub(crate) fn record(need: f64, zone: f64) -> Option<Arc<Recorded>> {
    if need <= zone {
        return None;
    }
    let acc = Accuracy::new(Length::from_mm(need))?;
    Some(Arc::new(Recorded {
        acc,
        basis: Basis::Measured,
    }))
}

#[cfg(test)]
mod tests;
