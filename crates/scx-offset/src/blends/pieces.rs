// Written for solidcorex. Apache-2.0.
//! A stored round whose wall is in pieces, and one in pieces itself (issue 907).
//!
//! A round at the foot of a pipe cuts its wall in two where it just reaches the wall's far side, the
//! round of a rim: both pieces lie on one support and end at one point of the round's rail. Rolled any
//! larger the ball runs over the rim's round too, and the round is a face for each wall it runs over,
//! each going smoothly on into the next.
//!
//! Neither can come off and go back. The pieces of a wall have no edge to end on without the round, and
//! a run of rounds on several walls is no chain between two faces. They need not: moved alike with every
//! wall it rolls on, a ball's centre stays and its feet go along the normals, so each round stays on its
//! walls, and two that run smoothly on into each other still do. Where the walls have closed forms the
//! moved round is made on the moved walls themselves ([`crate::moved_round::rolled_again`]).

use std::collections::BTreeMap;

use scx_brep::{Brep, FaceId, UseGeom};
use scx_num::units::Length;
use scx_surface::blend::{Section, Size};
use scx_surface::{BlendSurface, Definition, Surface};

use super::{Carried, Route, Walls, normal_at};

/// The first wall on each support of the round `b`, a ball rolled on walls with closed forms, where a
/// support is in several faces and none of them lies on both. `None` for any other: one with a wall each
/// is read by it, and one with none on a support is not this body's round.
pub(super) fn walls(b: &BlendSurface, [one, two]: &Walls) -> Option<[FaceId; 2]> {
    let first = [*one.first_key_value()?.0, *two.first_key_value()?.0];
    let apart = one.keys().all(|g| !two.contains_key(g));
    (one.len() + two.len() > 2 && apart && closed(b)).then_some(first)
}

/// Whether `b` is a ball of one radius rolled on two walls with closed forms.
fn closed(b: &BlendSurface) -> bool {
    let blend = b.base().blend();
    blend.section() == Section::Circle
        && matches!(blend.size(), Size::Constant(_))
        && blend.supports().iter().all(|s| s.surface().is_analytic())
}

/// Whether the rounds `c` and `o`, both moved in place, run smoothly on into each other across every
/// edge they share, and so do still when moved: each is a ball rolled on walls with closed forms
/// ([`closed`]), they move by one distance, and at the ends and the middle of each edge they share their
/// normals part by no more than takes a point moved along both a hundredth of the zone apart. Moved, the
/// edge is held to both faces as every edge is.
pub(super) fn run_on(body: &Brep, c: &Carried, o: &Carried) -> bool {
    let (Route::Moved(d), Route::Moved(by)) = (c.route, o.route) else {
        return false;
    };
    let (Some(face), Some(next)) = (body.face(c.face), body.face(o.face)) else {
        return false;
    };
    let on_closed = |s: &Surface| match s {
        Surface::Procedural(p) => matches!(p.definition(), Definition::Blend(b) if closed(b)),
        _ => false,
    };
    d == by
        && on_closed(face.surface())
        && on_closed(next.surface())
        && face
            .uses()
            .filter(|u| u.edge().fins().any(|n| n.face == o.face))
            .all(|u| {
                next.uses()
                    .find(|v| v.edge().id() == u.edge().id())
                    .is_some_and(|v| smooth(body, [(face, u), (next, v)], d))
            })
}

/// Whether the two uses of one edge, each with its face, are along one direction of the normal, to a
/// hundredth of the zone at the end of a move by `d` ([`run_on`]).
fn smooth(body: &Brep, uses: [(scx_brep::Face<'_>, scx_brep::Use<'_>); 2], d: Length) -> bool {
    let within = 0.01 * body.resolution().zone().mm();
    [0.0, 0.5, 1.0].into_iter().all(|part| {
        let normals = uses.map(|(face, u)| match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                let at = curve.point(interval.min() + part * interval.length());
                normal_at(face, at)
            }
            UseGeom::Point(_) => None,
        });
        let [Some(m), Some(n)] = normals else {
            return false;
        };
        // two surfaces of one run may face either way
        m.cross(n).length() * d.mm().abs() <= within
    })
}

/// Whether every wall of `walls` is one `at` holds of.
pub(super) fn every(walls: &Walls, at: impl Fn(FaceId) -> bool) -> bool {
    walls.iter().flat_map(BTreeMap::keys).all(|&g| at(g))
}
