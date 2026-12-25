// Written for solidcorex. Apache-2.0.
//! Crossings of two edges that can only be a corner both operands have (PF7886; the pin's
//! #36782, `ProtoTopologyManager::crossing_at_shared_corner`).
//!
//! **The case.** A vertex `v` of one operand is within coincidence of a vertex `w` of the
//! other. Straight edges `e` from `v` and `g` from `w` leave it at a shallow angle `θ`, and `w`
//! stands a gap off `e`: the two cross at that gap over `sin θ` from the corner, past the
//! coincidence for a small `θ` (2.2e-5 for a gap of 3.5e-6 at 9 degrees).
//!
//! **The proof.** Another edge `h` leaves `w`, and it and `e` run along each other: straight,
//! together at the corner, and the far end of the shorter one on the other, so within
//! coincidence all the way. They are one edge of the result. `g` and `h` are two lines through
//! `w`, which meet once, so `g` meets that one edge at the corner and nowhere else. A second
//! place would split `e` and `g` beside the corner and not `h`. The piece of `g` up to the
//! crossing runs from within coincidence of `e` onto it, so all of it lies on that edge: with the
//! crossing left out nothing is cut and nothing is gone.
//!
//! Without such an `h` the crossing stays: two edges that leave a corner at a shallow angle and
//! cross beyond it are one up to the crossing and two past it.

use scx_brep::{Edge, EdgeShape, VertexId};
use scx_num::tol::rounding_of_copies;

use crate::contact::{Contact, Member, On};
use crate::geom::{Operands, Side};

/// The member of `side`.
const fn of(c: &Contact, side: Side) -> Member {
    let [a, b] = c.members;
    match side {
        Side::A => a,
        Side::B => b,
    }
}

/// `contacts` without the crossings that are a corner both operands have (see the module).
pub(crate) fn without_corner_crossings(
    ops: Operands<'_>,
    mut contacts: Vec<Contact>,
) -> Vec<Contact> {
    // perf: a vertex pair is looked for only where two edges cross.
    let gone: Vec<bool> = contacts
        .iter()
        .map(|c| {
            Side::BOTH
                .into_iter()
                .any(|s| is_corner(ops, &contacts, c, s))
        })
        .collect();
    let mut gone = gone.into_iter();
    contacts.retain(|_| !gone.next().unwrap_or(false));
    contacts
}

/// Whether the crossing `c` of `side`'s edge `e` and the other side's `g` is a corner of both,
/// by an edge `h` of the other side that runs along `e` from it.
fn is_corner(ops: Operands<'_>, contacts: &[Contact], c: &Contact, side: Side) -> bool {
    let other = side.other();
    let (On::Edge { edge: e, .. }, On::Edge { edge: g, .. }) = (of(c, side).on, of(c, other).on)
    else {
        return false;
    };
    let (mine, theirs) = (ops.of(side), ops.of(other));
    let (Some(ee), Some(ge)) = (mine.edge(e), theirs.edge(g)) else {
        return false;
    };
    let tol = rounding_of_copies(ops.size()).mm();
    if c.tangent || !straight(ee, tol) || !straight(ge, tol) {
        return false;
    }
    let vertices = |k: &Contact| match (of(k, side).on, of(k, other).on) {
        (On::Vertex(v), On::Vertex(w)) => Some((v, w)),
        _ => None,
    };
    contacts.iter().filter_map(vertices).any(|(v, w)| {
        let Some(far_e) = far_end(ee, v).filter(|_| far_end(ge, w).is_some()) else {
            return false;
        };
        let Some(corner) = theirs.vertex(w) else {
            return false;
        };
        corner
            .edges()
            .filter(|h| h.id() != g && straight(*h, tol))
            .any(|h| {
                let Some(far_h) = far_end(h, w) else {
                    return false;
                };
                // how far along the two run together: to the end of one, on the other
                let together = contacts.iter().find_map(|k| {
                    let ends_on = match (of(k, side).on, of(k, other).on) {
                        (On::Vertex(p), On::Vertex(q)) => p == far_e && q == far_h,
                        (On::Edge { edge, .. }, On::Vertex(q)) => edge == e && q == far_h,
                        (On::Vertex(p), On::Edge { edge, .. }) => p == far_e && edge == h.id(),
                        _ => false,
                    };
                    ends_on.then(|| of(k, other).point.distance(corner.point()))
                });
                together.is_some_and(|l| of(c, other).point.distance(corner.point()) <= l)
            })
    })
}

/// Whether `e` is straight to `tol` over its whole length.
fn straight(e: Edge<'_>, tol: f64) -> bool {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => curve.line_within(*interval, tol).is_some(),
        EdgeShape::Collapsed => false,
    }
}

/// The end of `e` that is not `v`, where the other one is.
fn far_end(e: Edge<'_>, v: VertexId) -> Option<VertexId> {
    let [a, b] = e.ends();
    match (a == v, b == v) {
        (true, false) => Some(b),
        (false, true) => Some(a),
        _ => None,
    }
}
