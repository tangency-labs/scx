// Written for solidcorex. Apache-2.0.
//! PT62: a chain of contacts joining two vertices of one operand farther apart than
//! coincidence is split at the vertices (the pin's `find_proto_vertex_holding`), each contact
//! going to the vertex it is or its nearest compatible one. Stage 3 alone, on contacts set by
//! hand on blocks, each answer worked by hand.

use scx_brep::{Brep, EdgeId, Entity, FaceId, Operand, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

use super::{cuboid, pt};
use crate::contact::{Contact, Member, On, Touched};
use crate::geom::{Operands, Side};
use crate::points::merge;
use crate::{BooleanError, BooleanRefusal};

fn vertex_at(body: &Brep, p: Point3) -> VertexId {
    body.vertices().find(|v| v.point() == p).unwrap().id()
}

/// The edge of `body` whose two ends are `p` and `q`, either way.
fn edge_between(body: &Brep, p: Point3, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| {
            let [s, t] = e.ends().map(|v| body.vertex(v).unwrap().point());
            (s == p && t == q) || (s == q && t == p)
        })
        .unwrap()
        .id()
}

/// The edge of `body` through `p` along z (its ends share `p`'s x and y).
fn edge_along_z(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .find(|e| {
            e.ends().iter().all(|&v| {
                let q = body.vertex(v).unwrap().point();
                q.x == p.x && q.y == p.y
            })
        })
        .unwrap()
        .id()
}

/// The face of `body` all of whose vertices pass `on`.
fn face_where(body: &Brep, on: impl Fn(Point3) -> bool) -> FaceId {
    body.faces()
        .find(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| on(u.start().point()))
        })
        .unwrap()
        .id()
}

fn contact(a: (On, Point3), b: (On, Point3), reach: f64) -> Contact {
    Contact {
        members: [
            Member {
                on: a.0,
                point: a.1,
            },
            Member {
                on: b.0,
                point: b.1,
            },
        ],
        reach,
        tangent: false,
        sampled: [None, None],
        banded: false,
        off_end: [false; 2],
        placed_by: None,
        closing: false,
        by_section: false,
    }
}

/// `a`'s vertical edge at x = y = 1 is 1.5 resolutions long; `b`'s vertical edge runs along
/// it. Contacts at its two ends and at its middle (an edge-edge crossing, within the reach of
/// both ends) join the ends into one component. Split, they are two points, one at each end
/// of the short edge, each anchored at `a`'s vertex: `b`'s edge is cut at both, 1.5
/// resolutions apart, farther than its coincidence. The pin's default merge combines the
/// three into one proto vertex at their mean, collapsing `a`'s short edge (docs/88
/// boolean-finish slice 2).
#[test]
fn a_chain_through_an_edge_splits_at_its_vertices() {
    let doc = scx_brep::Document::default();
    let r = doc.resolution().zone().mm();
    let a = cuboid([0.0; 3], [1.0, 1.0, 1.5 * r], doc);
    let b = cuboid([1.0, 1.0, -1.0], [2.0, 2.0, 1.0], doc);
    let (lo, mid, hi) = (
        pt([1.0, 1.0, 0.0]),
        pt([1.0, 1.0, 0.75 * r]),
        pt([1.0, 1.0, 1.5 * r]),
    );
    let (vb, vt) = (vertex_at(&a, lo), vertex_at(&a, hi));
    let short = edge_between(&a, lo, hi);
    let eb = edge_along_z(&b, lo);
    let on_b = |p: Point3| (On::Edge { edge: eb, t: p.z }, p);
    let contacts = [
        contact((On::Vertex(vb), lo), on_b(lo), r),
        contact(
            (
                On::Edge {
                    edge: short,
                    t: 0.75 * r,
                },
                mid,
            ),
            on_b(mid),
            r,
        ),
        contact((On::Vertex(vt), hi), on_b(hi), r),
    ];
    let ops = Operands { a: &a, b: &b };
    let points = merge(
        ops,
        &Touched::default(),
        &contacts,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .points;
    let mut seen: Vec<_> = points.iter().map(|p| (p.anchor, p.at)).collect();
    seen.sort_by(|p, q| p.1.z.total_cmp(&q.1.z));
    assert_eq!(
        seen,
        vec![(Some((Side::A, vb)), lo), (Some((Side::A, vt)), hi)]
    );
}

/// The chain of the first test with its middle contact taken from `a`'s face x = 1 (no
/// vertex or edge end of `a`) to `b`'s top face z = 1, a whole unit from both of `a`'s
/// vertices: the incidence test rules out every vertex of the chain, so no vertex can hold
/// the contact and the merge refuses it by name instead of guessing the nearest.
#[test]
fn a_chain_contact_no_vertex_can_hold_is_refused() {
    let doc = scx_brep::Document::default();
    let r = doc.resolution().zone().mm();
    let a = cuboid([0.0; 3], [1.0, 1.0, 1.5 * r], doc);
    let b = cuboid([1.0, 1.0, -1.0], [2.0, 2.0, 1.0], doc);
    let (lo, mid, hi) = (
        pt([1.0, 1.0, 0.0]),
        pt([1.0, 1.0, 0.75 * r]),
        pt([1.0, 1.0, 1.5 * r]),
    );
    let (vb, vt) = (vertex_at(&a, lo), vertex_at(&a, hi));
    let eb = edge_along_z(&b, lo);
    let side = face_where(&a, |p| p.x == 1.0);
    let top = face_where(&b, |p| p.z == 1.0);
    let on_b = |p: Point3| (On::Edge { edge: eb, t: p.z }, p);
    let uv = Point2::new(0.0, 0.0);
    let contacts = [
        contact((On::Vertex(vb), lo), on_b(lo), r),
        contact(
            (On::Face { face: side, uv }, mid),
            (On::Face { face: top, uv }, mid),
            r,
        ),
        contact((On::Vertex(vt), hi), on_b(hi), r),
    ];
    let ops = Operands { a: &a, b: &b };
    let e = merge(
        ops,
        &Touched::default(),
        &contacts,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_err();
    assert_eq!(
        e,
        BooleanError::Refused(BooleanRefusal::ChainContactUnplaced {
            operand: Operand::from_raw(1),
            at: Entity::Face(top),
        })
    );
}

/// Edge contacts along `a`'s and `b`'s shared vertical edge (x = y = 1, from z = -1 to 1),
/// at `steps` resolutions apart up to `span` resolutions: each within reach of the next, so
/// one component, and no vertex holds any of them.
fn edge_chain(span: f64, steps: usize) -> Result<Vec<crate::points::Point>, BooleanError> {
    let doc = scx_brep::Document::default();
    let r = doc.resolution().zone().mm();
    let a = cuboid([0.0, 0.0, -1.0], [1.0, 1.0, 1.0], doc);
    let b = cuboid([1.0, 1.0, -1.0], [2.0, 2.0, 1.0], doc);
    let (ea, eb) = (
        edge_along_z(&a, pt([1.0, 1.0, 0.0])),
        edge_along_z(&b, pt([1.0, 1.0, 0.0])),
    );
    #[expect(clippy::cast_precision_loss, reason = "a few steps")]
    let contacts: Vec<Contact> = (0..=steps)
        .map(|k| {
            let z = span * r * k as f64 / steps as f64;
            let p = pt([1.0, 1.0, z]);
            contact(
                (On::Edge { edge: ea, t: z }, p),
                (On::Edge { edge: eb, t: z }, p),
                r,
            )
        })
        .collect();
    merge(
        Operands { a: &a, b: &b },
        &Touched::default(),
        &contacts,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|m| m.points)
}

/// PF2789 (clause (f) of Brett's 12-10 sub-resolution ruling): a chain of edge-edge contacts
/// 0.75 resolutions apart spreading 3 resolutions along the shared edge is one component,
/// but no point lies within the resolution of all its places: refused by name, the two
/// contacts farthest apart (the chain's ends, each named by `a`'s edge) named, not merged into one point
/// at their mean. A chain spreading 1.5 resolutions, under twice the reach, is still one
/// point.
#[test]
fn an_edge_contact_chain_spread_past_twice_the_resolution_is_refused() {
    let e = edge_chain(3.0, 4).unwrap_err();
    let BooleanError::Refused(BooleanRefusal::SpreadPastCoincidence { at }) = e else {
        panic!("{e:?}");
    };
    let doc = scx_brep::Document::default();
    let a = cuboid([0.0, 0.0, -1.0], [1.0, 1.0, 1.0], doc);
    let ea = edge_along_z(&a, pt([1.0, 1.0, 0.0]));
    assert_eq!(
        at,
        [
            (Operand::from_raw(0), Entity::Edge(ea)),
            (Operand::from_raw(0), Entity::Edge(ea))
        ]
    );
    let points = edge_chain(1.5, 2).unwrap();
    assert_eq!(points.len(), 1);
}
