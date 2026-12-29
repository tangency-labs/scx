// Written for solidcorex. Apache-2.0.
//! `pick` (ray) and `pick_at` (points) over the whole of what they promise: a hit is of the kind
//! asked for and no other, none within the aperture is left out, the order is the documented one,
//! and what no face names (a wire, a lone vertex) is picked like the rest. Judged against a plain
//! scan over every vertex and edge of the body.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;

use crate::common;

use scx_bodyq::{
    BodyqError, BodyqRefusal, BodyqUnsupported, Picked, RayPicked, pick, pick_at, pick_first,
};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, EntityKind, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

const KINDS: [EntityKind; 3] = [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex];

/// More than any coincidence of these bodies: no judged distance is this near an aperture.
const CLEAR: f64 = 1e-4;

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Adds the wire from `a` to `b` to `d`, in a shell of its own.
fn add_wire(d: &mut Draft, a: Point3, b: Point3) -> EdgeId {
    let line = Curve::Line(Line::new(a, b - a).unwrap());
    let ends = [a, b].map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let e = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: line,
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            },
            ends,
        ))
        .unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.wires.push(e);
    d.add_shell(shell).unwrap();
    e
}

/// Adds a vertex at `p` to `d` that is of no edge, in a shell of its own.
fn add_lone(d: &mut Draft, p: Point3) -> VertexId {
    let v = d.add_vertex(VertexRecord::new(p)).unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.lone_vertices.push(v);
    d.add_shell(shell).unwrap();
    v
}

/// A body of a wire from (0, 0, 0) to (10, 0, 0) and a lone vertex at (5, 3, 0).
fn loose() -> (Brep, EdgeId, VertexId) {
    let mut d = Draft::new();
    let e = add_wire(&mut d, Point3::ORIGIN, Point3::new(10.0, 0.0, 0.0));
    let v = add_lone(&mut d, Point3::new(5.0, 3.0, 0.0));
    (finish(d), e, v)
}

/// `body` with a wire and two lone vertices beside it, one of them near the wire.
fn with_loose_parts(body: &Brep) -> Brep {
    let b = body.bounding_box().unwrap();
    let c = Point3::new(b.x_max() + 1.0, b.y_max() + 0.5, b.z_max() + 0.25);
    let mut d = body.edit();
    add_wire(&mut d, c, c + Vec3::new(2.0, 1.0, -1.5));
    add_lone(&mut d, c + Vec3::new(1.0, 0.7, -0.5));
    add_lone(&mut d, Point3::new(b.x_min() - 0.75, b.y_min(), b.z_max()));
    finish(d)
}

fn ray(b: &Brep, o: Point3, d: Vec3, want: EntityKind, a: f64) -> Vec<RayPicked> {
    let (mut w, stop) = (Budget::unlimited(), Stop::new());
    pick(b, o, d, want, Length::from_mm(a), &mut w, &stop).unwrap()
}

fn at(b: &Brep, p: Point3, want: EntityKind, a: f64) -> Vec<Picked> {
    let (mut w, stop) = (Budget::unlimited(), Stop::new());
    pick_at(b, &[p], want, Length::from_mm(a), &mut w, &stop)
        .unwrap()
        .remove(0)
}

/// Numbers in [0, 1) that are the same on every run.
struct Draws(u64);

impl Draws {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        #[allow(clippy::cast_precision_loss)]
        let unit = ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64;
        unit
    }

    /// A point of `body`'s box grown by `by`.
    fn near(&mut self, body: &Brep, by: f64) -> Point3 {
        let b = body.bounding_box().unwrap();
        let mut one = |lo: f64, hi: f64| lo - by + self.next() * (hi - lo + 2.0 * by);
        Point3::new(
            one(b.x_min(), b.x_max()),
            one(b.y_min(), b.y_max()),
            one(b.z_min(), b.z_max()),
        )
    }
}

/// The bodies judged: every primitive in every frame, alone and with loose parts, and a body of
/// loose parts only.
fn bodies() -> Vec<(String, Brep)> {
    let mut out = vec![("loose".to_owned(), loose().0)];
    for (name, body, _) in common::primitives() {
        out.push((format!("{name} and loose parts"), with_loose_parts(&body)));
        out.push((name, body));
    }
    out
}

/// Every vertex of `body` by `distance`, but for those too near `a` to judge: the ones within it.
fn within(body: &Brep, a: f64, distance: impl Fn(Point3) -> f64) -> Option<Vec<VertexId>> {
    let all: Vec<(VertexId, f64)> = body
        .vertices()
        .map(|v| (v.id(), distance(v.point())))
        .collect();
    let clear = all.iter().all(|(_, d)| (d - a).abs() > CLEAR);
    clear.then(|| all.iter().filter(|(_, d)| *d <= a).map(|v| v.0).collect())
}

fn sorted_ids(hits: impl Iterator<Item = Entity>) -> Vec<VertexId> {
    let mut ids: Vec<VertexId> = hits
        .map(|e| match e {
            Entity::Vertex(v) => v,
            other => panic!("asked for vertices, got {other:?}"),
        })
        .collect();
    ids.sort();
    ids
}

#[test]
fn a_ray_through_a_lone_vertex_picks_it_only_where_vertices_are_asked_for() {
    let (body, _, lone) = loose();
    let (o, d) = (Point3::new(5.0, 3.0, 4.0), Vec3::new(0.0, 0.0, -1.0));
    assert_eq!(ray(&body, o, d, EntityKind::Edge, 0.5), []);
    assert_eq!(ray(&body, o, d, EntityKind::Face, 0.5), []);
    let hits = ray(&body, o, d, EntityKind::Vertex, 0.5);
    assert_eq!(hits.len(), 1, "{hits:?}");
    assert_eq!(hits[0].entity, Entity::Vertex(lone));
    assert_eq!((hits[0].depth, hits[0].distance), (4.0, 0.0));
    assert_eq!(hits[0].at, Point3::new(5.0, 3.0, 0.0));
}

#[test]
fn a_wide_ray_over_a_wire_and_a_lone_vertex_keeps_the_kinds_apart() {
    let (body, wire, lone) = loose();
    // Down over the middle of the wire, 3 from the lone vertex and 5 from the wire's ends.
    let (o, d) = (Point3::new(5.0, 0.0, 4.0), Vec3::new(0.0, 0.0, -2.0));
    let hits = ray(&body, o, d, EntityKind::Edge, 3.5);
    let got: Vec<Entity> = hits.iter().map(|h| h.entity).collect();
    assert_eq!(got, [Entity::Edge(wire)]);
    let hits = ray(&body, o, d, EntityKind::Vertex, 3.5);
    let got: Vec<Entity> = hits.iter().map(|h| h.entity).collect();
    assert_eq!(got, [Entity::Vertex(lone)]);
    assert_eq!(ray(&body, o, d, EntityKind::Vertex, 5.5).len(), 3);
    assert_eq!(ray(&body, o, d, EntityKind::Vertex, 2.5), []);
}

#[test]
fn a_point_on_a_lone_vertex_picks_it_only_where_vertices_are_asked_for() {
    let (body, wire, lone) = loose();
    let p = Point3::new(5.0, 3.0, 0.0);
    assert_eq!(at(&body, p, EntityKind::Edge, 2.5), []);
    assert_eq!(at(&body, p, EntityKind::Face, 9.0), []);
    let got: Vec<Entity> = at(&body, p, EntityKind::Edge, 3.5)
        .iter()
        .map(|h| h.entity)
        .collect();
    assert_eq!(got, [Entity::Edge(wire)]);
    let hits = at(&body, p, EntityKind::Vertex, 0.0);
    assert_eq!(hits.len(), 1, "{hits:?}");
    assert_eq!(hits[0].entity, Entity::Vertex(lone));
    assert_eq!((hits[0].distance, hits[0].at), (0.0, p));
}

#[test]
fn every_hit_is_of_the_kind_asked_for_and_in_the_order_promised() {
    let mut draws = Draws(1);
    for (name, body) in bodies() {
        for _ in 0..12 {
            let (o, to) = (draws.near(&body, 3.0), draws.near(&body, 0.5));
            for want in KINDS {
                for a in [0.0, 0.3, 2.0, 50.0] {
                    let hits = ray(&body, o, to - o, want, a);
                    let far = |h: &RayPicked| h.distance > a + CLEAR;
                    assert!(
                        hits.iter()
                            .all(|h| h.entity.kind() == want && h.depth >= 0.0 && !far(h)),
                        "{name} {want:?} {a}: {hits:?}"
                    );
                    assert!(
                        hits.windows(2)
                            .all(|w| (w[0].depth, w[0].entity) <= (w[1].depth, w[1].entity)),
                        "{name} {want:?} {a}: {hits:?}"
                    );
                    let hits = at(&body, o, want, a);
                    assert!(
                        hits.iter().all(|h| h.entity.kind() == want
                            && h.distance <= a + CLEAR
                            && (h.at.distance(o) - h.distance).abs() < CLEAR),
                        "{name} {want:?} {a}: {hits:?}"
                    );
                    assert!(
                        hits.windows(2)
                            .all(|w| (w[0].distance, w[0].entity) < (w[1].distance, w[1].entity)),
                        "{name} {want:?} {a}: {hits:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn the_vertices_picked_are_those_a_scan_over_all_of_them_finds() {
    let mut draws = Draws(2);
    let (mut judged, mut found) = (0, 0);
    for (name, body) in bodies() {
        for _ in 0..40 {
            let (o, to) = (draws.near(&body, 3.0), draws.near(&body, 0.5));
            let d = (to - o) * (1.0 / (to - o).length());
            let a = 4.0 * draws.next();
            let off = |q: Point3| (q - o - d * (q - o).dot(d).max(0.0)).length();
            if let Some(want) = within(&body, a, off) {
                let hits = ray(&body, o, to - o, EntityKind::Vertex, a);
                let got = sorted_ids(hits.iter().map(|h| h.entity));
                assert_eq!(got, want, "{name}: ray from {o:?} to {to:?}, {a}");
                (judged, found) = (judged + 1, found + want.len());
            }
            if let Some(want) = within(&body, a, |q| q.distance(o)) {
                let hits = at(&body, o, EntityKind::Vertex, a);
                let got = sorted_ids(hits.iter().map(|h| h.entity));
                assert_eq!(got, want, "{name}: at {o:?}, {a}");
                (judged, found) = (judged + 1, found + want.len());
            }
        }
    }
    assert!(judged > 1000 && found > 1000, "{judged} {found}");
}

#[test]
fn an_edge_is_picked_by_a_ray_through_any_point_of_it() {
    let mut draws = Draws(3);
    for (name, body) in bodies() {
        for edge in body.edges() {
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            for f in [0.1, 0.37, 0.5, 0.82] {
                let q = curve.point(interval.min() + f * (interval.max() - interval.min()));
                let o = draws.near(&body, 3.0);
                let id = Entity::Edge(edge.id());
                let hits = ray(&body, o, q - o, EntityKind::Edge, 1e-3);
                let depth = q.distance(o);
                assert!(
                    hits.iter()
                        .any(|h| h.entity == id && (h.depth - depth).abs() < 0.5),
                    "{name}: {id:?} at {q:?} from {o:?}: {hits:?}"
                );
                let hits = at(&body, q, EntityKind::Edge, 1e-3);
                assert!(hits.iter().any(|h| h.entity == id), "{name}: {hits:?}");
            }
        }
    }
}

#[test]
fn loose_parts_change_no_pick_that_does_not_reach_them() {
    let mut draws = Draws(4);
    for (name, body, _) in common::primitives() {
        let more = with_loose_parts(&body);
        let old = |e: Entity| match e {
            Entity::Vertex(v) => body.vertex(v).is_some(),
            Entity::Edge(e) => body.edge(e).is_some(),
            _ => true,
        };
        for _ in 0..8 {
            let (o, to) = (draws.near(&body, 3.0), draws.near(&body, 0.5));
            for want in KINDS {
                let mut hits = ray(&more, o, to - o, want, 1.0);
                hits.retain(|h| old(h.entity));
                let alone = ray(&body, o, to - o, want, 1.0);
                let ids = |h: &[RayPicked]| h.iter().map(|h| h.entity).collect::<Vec<_>>();
                assert_eq!(ids(&hits), ids(&alone), "{name} {want:?}");
                let mut hits = at(&more, o, want, 1.0);
                hits.retain(|h| old(h.entity));
                assert_eq!(hits, at(&body, o, want, 1.0), "{name} {want:?}");
            }
        }
    }
}

#[test]
fn a_body_of_nothing_and_a_far_ray_pick_nothing() {
    let (loose, ..) = loose();
    for want in KINDS {
        let empty = finish(Draft::new());
        let x = Vec3::new(1.0, 0.0, 0.0);
        assert_eq!(ray(&empty, Point3::ORIGIN, x, want, 1.0), []);
        assert_eq!(at(&empty, Point3::ORIGIN, want, 1.0), []);
        // Beside the body, and pointing away from it.
        let far = Point3::new(0.0, 100.0, 0.0);
        assert_eq!(ray(&loose, far, x, want, 1.0), []);
        let up = Vec3::new(0.0, 0.0, 1.0);
        assert_eq!(ray(&loose, Point3::new(5.0, 3.0, 9.0), up, want, 1.0), []);
        assert_eq!(at(&loose, far, want, 1.0), []);
    }
}

#[test]
fn both_picks_refuse_the_same_requests_for_every_kind() {
    let (body, ..) = loose();
    let x = Vec3::new(1.0, 0.0, 0.0);
    let both = |o: Point3, want, a: f64| {
        let (mut w, stop) = (Budget::unlimited(), Stop::new());
        let a = Length::from_mm(a);
        [
            pick(&body, o, x, want, a, &mut w, &stop).map(|_| ()),
            pick_at(&body, &[o], want, a, &mut w, &stop).map(|_| ()),
        ]
    };
    for want in KINDS {
        for a in [-1e-9, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for r in both(Point3::ORIGIN, want, a) {
                assert_eq!(r, Err(BodyqError::Refused(BodyqRefusal::Tolerance)));
            }
        }
        for bad in [f64::NAN, f64::INFINITY] {
            for o in [
                Point3::new(bad, 0.0, 0.0),
                Point3::new(0.0, bad, 0.0),
                Point3::new(0.0, 0.0, bad),
            ] {
                for r in both(o, want, 1.0) {
                    assert_eq!(r, Err(BodyqError::Refused(BodyqRefusal::NotFinite)));
                }
            }
        }
    }
    for kind in [EntityKind::Region, EntityKind::Shell] {
        for r in both(Point3::ORIGIN, kind, 1.0) {
            let want = BodyqRefusal::NotPickable { kind };
            assert_eq!(r, Err(BodyqError::Refused(want)));
        }
    }
}

#[test]
fn a_stop_ends_both_picks_of_every_kind() {
    let body = common::unit_cube();
    let stop = Stop::new();
    stop.set();
    let (o, d) = (Point3::new(0.5, 0.5, -1.0), Vec3::new(0.0, 0.0, 1.0));
    let a = Length::from_mm(2.0);
    for want in KINDS {
        let mut w = Budget::unlimited();
        let r = pick(&body, o, d, want, a, &mut w, &stop);
        assert!(matches!(r, Err(BodyqError::Cancelled)), "{want:?} {r:?}");
        let r = pick_at(&body, &[o], want, a, &mut w, &stop);
        assert!(matches!(r, Err(BodyqError::Cancelled)), "{want:?} {r:?}");
    }
}

#[test]
fn picks_charge_the_same_work_each_time_and_fail_one_unit_short_of_it() {
    let body = with_loose_parts(&common::unit_cube());
    let (o, d) = (Point3::new(0.4, 0.3, -1.0), Vec3::new(0.1, 0.05, 1.0));
    let (a, stop) = (Length::from_mm(3.0), Stop::new());
    for want in KINDS {
        let by_ray = |w: &mut Budget| pick(&body, o, d, want, a, w, &stop).map(|h| h.len());
        let by_point = |w: &mut Budget| pick_at(&body, &[o], want, a, w, &stop).map(|h| h[0].len());
        for go in [&by_ray as &dyn Fn(&mut Budget) -> _, &by_point] {
            let mut w = Budget::unlimited();
            let all = go(&mut w);
            assert!(all.as_ref().is_ok_and(|n| *n > 0), "{want:?} {all:?}");
            let used = w.used();
            let mut exact = Budget::new(used);
            assert_eq!(go(&mut exact), all, "{want:?}");
            assert_eq!(exact.used(), used, "{want:?}");
            if used > 0 {
                let r = go(&mut Budget::new(used - 1));
                assert!(
                    matches!(r, Err(BodyqError::Exhausted { .. })),
                    "{want:?} {r:?}"
                );
            }
        }
    }
}

/// The made bodies, and each of them mirrored: the curved faces there have their frames' other
/// sense, by which a cone narrows the other way along its frame's z.
fn made_and_mirrored() -> Vec<(String, Brep)> {
    let doc = Document::default();
    let mut out = Vec::new();
    for (name, body, _) in common::primitives() {
        let mut d = body.edit();
        let square = Vec3::new(0.6, 0.0, 0.8);
        let mirror = Affine::reflection(Point3::new(1.0, 2.0, 3.0), square).unwrap();
        d.transform(&mirror, &doc).unwrap();
        out.push((format!("{name} mirrored"), finish(d)));
        out.push((name, body));
    }
    let cones = |sense: Sense| {
        let faces = out.iter().flat_map(|(_, b)| b.faces());
        faces
            .filter(|f| matches!(f.surface(), Surface::Cone(c) if c.sense() == sense))
            .count()
    };
    assert!(cones(Sense::Forward) > 0 && cones(Sense::Reversed) > 0);
    out
}

/// What a pick gave, or `None` where it says that it could not decide. Any other error is a fault.
#[track_caller]
fn decided<T>(r: Result<T, BodyqError>, what: &str) -> Option<T> {
    match r {
        Ok(hits) => Some(hits),
        Err(BodyqError::Unsupported(BodyqUnsupported::RayUndecided { .. })) => None,
        Err(e) => panic!("{what}: {e:?}"),
    }
}

/// The least of `hits`' distances for each entity.
fn least_by(hits: impl Iterator<Item = (Entity, f64)>) -> BTreeMap<Entity, f64> {
    let mut out = BTreeMap::new();
    for (e, d) in hits {
        let least = out.entry(e).or_insert(f64::INFINITY);
        *least = d.min(*least);
    }
    out
}

/// Every ray against `pick_at` of 300 points along it: a face or an edge is picked where one of
/// the points has it within the aperture, no farther than any point is and no farther than the
/// aperture. Half the rays start within the body's box and half beside it, so many start within
/// the aperture of something they leave. The bodies are mirrored too. On a cone or a torus `pick` may
/// give the shallower of two dips near each other (its module says so): those are counted, and few.
#[test]
fn each_hit_is_the_nearest_of_a_scan_along_the_ray_and_within_the_aperture() {
    let mut r = Draws(5);
    let (mut judged, mut from_start) = (0, 0);
    let (mut rays, mut undecided, mut round, mut shallower) = (0, 0, 0, 0);
    for (name, b) in made_and_mirrored() {
        for k in 0..60 {
            let a = 0.2 + 1.8 * r.next();
            let o = r.near(&b, f64::from(k % 2));
            let d = Vec3::new(r.next() - 0.5, r.next() - 0.5, r.next() - 0.5);
            let u = d.normalized().unwrap().as_vec();
            let long = b.bounding_box().unwrap().max_distance_to_point(o) + a;
            let along: Vec<Point3> = (0..300)
                .map(|k| o + u * (long * f64::from(k) / 299.0))
                .collect();
            // A place of the ray is at most half a step from a point of the scan.
            let slack = long / 598.0 + CLEAR;
            let rounded = |e: Entity| {
                let of = |f: scx_brep::Face<'_>| {
                    matches!(f.surface(), Surface::Cone(_) | Surface::Torus(_))
                };
                matches!(e, Entity::Face(f) if b.face(f).is_some_and(of))
            };
            for want in [EntityKind::Face, EntityKind::Edge] {
                let what = format!("{name} {want:?} aperture {a} from {o:?} along {u:?}");
                let (mut w, stop) = (Budget::unlimited(), Stop::new());
                let aperture = Length::from_mm(a);
                rays += 1;
                let hits = pick(&b, o, d, want, aperture, &mut w, &stop);
                let Some(hits) = decided(hits, &what) else {
                    undecided += 1;
                    continue;
                };
                for h in &hits {
                    assert!(h.distance <= a + CLEAR, "{what}: {h:?}");
                    // The place given is that far from the ray at the depth given, and nowhere
                    // on the ray is nearer to it.
                    let off = (o + u * h.depth).distance(h.at);
                    assert!((off - h.distance).abs() < CLEAR, "{what}: {h:?}");
                    let depth = (h.at - o).dot(u).max(0.0);
                    let nearer = (o + u * depth).distance(h.at) < h.distance - CLEAR;
                    assert!(!nearer || rounded(h.entity), "{what}: {h:?}");
                }
                from_start += hits
                    .iter()
                    .filter(|h| h.depth == 0.0 && h.distance > 0.0)
                    .count();
                let got = least_by(hits.iter().map(|h| (h.entity, h.distance)));
                let near = pick_at(&b, &along, want, aperture, &mut w, &stop).unwrap();
                let scan = least_by(near.iter().flatten().map(|p| (p.entity, p.distance)));
                for (e, least) in scan {
                    // A collapsed edge is its vertex's to pick.
                    let collapsed =
                        |e: scx_brep::Edge<'_>| !matches!(e.shape(), EdgeShape::Curve { .. });
                    if matches!(e, Entity::Edge(e) if b.edge(e).is_some_and(collapsed)) {
                        continue;
                    }
                    let rounded = rounded(e);
                    round += usize::from(rounded);
                    match got.get(&e) {
                        Some(d) if rounded && *d > least + CLEAR => shallower += 1,
                        Some(d) => assert!(*d <= least + CLEAR, "{what}: {e:?} {d} {least}"),
                        None => assert!(least > a - slack, "{what}: {e:?} missed at {least}"),
                    }
                    judged += 1;
                }
            }
        }
    }
    assert!(judged > 6000 && from_start > 2000, "{judged} {from_start}");
    // Each of these bodies is decided from everywhere. Two hits on the tori were the shallower dip
    // when this was written.
    assert_eq!((rays, undecided), (5040, 0));
    assert!(round > 900 && shallower <= 2, "{round} {shallower}");
}

/// `pick_first` is the first of `pick` where a ray starts beside a face and leaves it too.
#[test]
fn the_first_face_is_the_first_of_all_beside_the_start() {
    let mut r = Draws(11);
    let (mut rays, mut undecided) = (0, 0);
    for (name, b) in made_and_mirrored() {
        for _ in 0..40 {
            let (o, a) = (r.near(&b, 0.5), Length::from_mm(r.next()));
            let d = Vec3::new(r.next() - 0.5, r.next() - 0.5, r.next() - 0.5);
            let (mut w, stop) = (Budget::unlimited(), Stop::new());
            let all = pick(&b, o, d, EntityKind::Face, a, &mut w, &stop);
            rays += 1;
            let Some(all) = decided(all, &name) else {
                undecided += 1;
                continue;
            };
            let first = pick_first(&b, o, d, a, &mut w, &stop).unwrap();
            assert_eq!(first, all.first().copied(), "{name} from {o:?} along {d:?}");
        }
    }
    assert_eq!((rays, undecided), (1680, 0));
}

/// A wire behind the ray's start and to its side: 0.9 each way is 1.27 off, though it is in the
/// tube of radius 1 about the ray's line.
#[test]
fn a_wire_beside_the_start_is_picked_by_its_distance_and_not_by_the_tube() {
    let mut d = Draft::new();
    let y = Point3::new(0.0, 0.9, -0.9);
    let wire = add_wire(&mut d, y - Vec3::X * 5.0, y + Vec3::X * 5.0);
    let body = finish(d);
    let go = |a| ray(&body, Point3::ORIGIN, Vec3::Z, EntityKind::Edge, a);
    let off = 0.9 * 2.0_f64.sqrt();
    assert_eq!(go(1.0), []);
    assert_eq!(go(off - CLEAR), []);
    let hits = go(off + CLEAR);
    assert_eq!(hits.len(), 1, "{hits:?}");
    assert_eq!((hits[0].entity, hits[0].depth), (Entity::Edge(wire), 0.0));
    assert!((hits[0].distance - off).abs() < 1e-9);
}

/// A ray that starts over the middle of a flat face and leaves it: the start is its nearest
/// place, 0.25 off, and the edges are farther than 0.7. Turned round it crosses the face.
#[test]
fn a_ray_that_leaves_a_face_it_starts_beside_picks_it_at_its_start() {
    let (_, block, _) = common::primitives()
        .into_iter()
        .find(|p| p.0.contains("block"))
        .unwrap();
    let mut judged = 0;
    for f in block.faces() {
        let Surface::Plane(_) = f.surface() else {
            continue;
        };
        let ends = f.uses().flat_map(|u| u.edge().ends()).collect::<Vec<_>>();
        let sum = ends.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, v| {
            s + (block.vertex(*v).unwrap().point() - Point3::ORIGIN)
        });
        #[allow(clippy::cast_precision_loss)]
        let middle = Point3::ORIGIN + sum * (1.0 / ends.len() as f64);
        let b = block.bounding_box().unwrap();
        let centre = Point3::new(
            0.5 * (b.x_min() + b.x_max()),
            0.5 * (b.y_min() + b.y_max()),
            0.5 * (b.z_min() + b.z_max()),
        );
        let out = (middle - centre).normalized().unwrap().as_vec();
        let o = middle + out * 0.25;
        let hits = ray(&block, o, out, EntityKind::Face, 0.3);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!((hits[0].entity, hits[0].depth), (Entity::Face(f.id()), 0.0));
        assert!((hits[0].distance - 0.25).abs() < 1e-9 && hits[0].at.distance(middle) < 1e-9);
        assert_eq!(ray(&block, o, out, EntityKind::Face, 0.2), []);
        let back = ray(&block, o, -out, EntityKind::Face, 0.3);
        assert_eq!(
            (back[0].entity, back[0].distance),
            (Entity::Face(f.id()), 0.0)
        );
        assert!((back[0].depth - 0.25).abs() < 1e-9);
        judged += 1;
    }
    assert_eq!(judged, 6);
}
