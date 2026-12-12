// Written for solidcorex. Apache-2.0.
//! PF3018 batch B32: SolidCraft's body-query tests (`crates/kernel-solidcore/src/tests.rs` and
//! `src/surface_kind.rs` at 3ca17ff6e4) restated on scx's queries and held to closed forms:
//!
//! - a curve chain from one edge of a block's corner ([`curve_chain`]);
//! - edges within reach of a point, never missed ([`pick_at`] against the point-to-segment and
//!   point-to-circle distances of the edges the makers build);
//! - a ray's entry into the body's box, never beyond its first hit ([`Extent3d::ray_entry`]
//!   against [`pick`]);
//! - rays at a block and at overlapping blocks, each hit at its closed-form depth ([`pick`]);
//! - a cylinder's faces named by their surfaces ([`face_surface`]).
//!
//! SolidCraft's batch entry points (`fire_rays`, `fire_rays_at` over many bodies) and its
//! `edges_may_reach` cull are app-side wrappers over one ray or one point at one body; the
//! kernel half they stand on (each ray's or point's answer) is what is held here.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use scx_bodyq::{BodyqError, BodyqRefusal, RayPicked, curve_chain, face_surface, pick, pick_at};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// The block from `lo` to `hi`, square to the axes.
fn boxed(lo: Point3, hi: Point3) -> Brep {
    let at = Frame::new(lo, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap();
    block(
        &at,
        [mm(hi.x - lo.x), mm(hi.y - lo.y), mm(hi.z - lo.z)],
        &Document::default(),
    )
    .unwrap()
    .body
}

fn ray(body: &Brep, o: Point3, d: Vec3, want: EntityKind) -> Result<Vec<RayPicked>, BodyqError> {
    pick(
        body,
        o,
        d,
        want,
        mm(0.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The depth of the ray's nearest face hit, if any.
fn first_face(body: &Brep, o: Point3, d: Vec3) -> Option<f64> {
    ray(body, o, d, EntityKind::Face)
        .unwrap()
        .iter()
        .map(|h| h.depth)
        .reduce(f64::min)
}

/// SolidCraft's `a_curve_chain_by_edge_index_starts_from_that_edge`: each of the three edges
/// at the corner a 10 x 20 x 30 block's edges share (each a chain of its own: they meet
/// square) chains to itself alone; an edge the body does not hold is refused by name. (No
/// edge at all is an empty chain here, as scx's `curve_chain` answers it; SolidCraft refuses.)
#[test]
fn a_curve_chain_by_edge_starts_from_that_edge() {
    let b = boxed(p(0.0, 0.0, 0.0), p(10.0, 20.0, 30.0));
    let angle = 0.5_f64.to_radians();
    for mid in [p(5.0, 0.0, 0.0), p(0.0, 10.0, 0.0), p(0.0, 0.0, 15.0)] {
        let hits = pick_at(
            &b,
            &[mid],
            EntityKind::Edge,
            mm(0.0),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let [Entity::Edge(e)] = hits[0].iter().map(|h| h.entity).collect::<Vec<_>>()[..] else {
            panic!("one edge through {mid:?}: {hits:?}");
        };
        assert_eq!(curve_chain(&b, &[e], angle, &Stop::new()).unwrap(), vec![e]);
    }
    let gone = EdgeId::from_raw(u32::try_from(b.edges().count()).unwrap() + 7);
    assert!(matches!(
        curve_chain(&b, &[gone], angle, &Stop::new()),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { .. }))
    ));
    assert_eq!(curve_chain(&b, &[], angle, &Stop::new()).unwrap(), vec![]);
}

/// The distance from `q` to the segment from `a` to `b`.
fn to_segment(q: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let t = ((q - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
    (q - (a + ab * t)).length()
}

/// The distance from `q` to the circle of `r` about `c` square to the unit `n`.
fn to_circle(q: Point3, c: Point3, n: Vec3, r: f64) -> f64 {
    let w = q - c;
    let h = w.dot(n);
    let rho = (w - n * h).length();
    h.hypot(rho - r)
}

/// An edge of a body as built: a segment or a circle.
#[derive(Clone, Copy)]
enum Edge {
    Segment(Point3, Point3),
    Circle(Point3, Vec3, f64),
}

impl Edge {
    fn distance(self, q: Point3) -> f64 {
        match self {
            Self::Segment(a, b) => to_segment(q, a, b),
            Self::Circle(c, n, r) => to_circle(q, c, n, r),
        }
    }

    /// The point a fraction `f` along it.
    fn at(self, f: f64, x: Vec3, y: Vec3) -> Point3 {
        match self {
            Self::Segment(a, b) => a + (b - a) * f,
            Self::Circle(c, _, r) => {
                let t = f * core::f64::consts::TAU;
                c + x * (r * t.cos()) + y * (r * t.sin())
            }
        }
    }
}

/// SolidCraft's `edges_may_reach_never_rules_out_an_edge_within_reach` (#29324), restated on
/// [`pick_at`]'s edges within an aperture (its box-tree window is the cull SolidCraft's
/// `edges_may_reach` stands in front of): on a 10 x 3 x 1 block and six tilted cylinders,
/// points from on an edge to ten times the body's size off it, each picks an edge exactly
/// when the nearest edge (by the closed-form distance to the segments and rim circles the
/// makers build) is within the reach of a twentieth of the body's size, and the nearest edge
/// picked is at that distance. Points within 1e-4 of the reach are not judged (the aperture
/// is widened by the edge's coincidence). A point that is not finite is refused.
#[test]
fn edges_within_reach_of_a_point_are_never_missed() {
    let mut seed = 29324u64;
    let mut rnd = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let doc = Document::default();
    let (lo, hi) = (p(1.0, 2.0, 3.0), p(11.0, 5.0, 4.0));
    let mut bodies: Vec<(Brep, Vec<Edge>, [Vec3; 2])> = Vec::new();
    {
        let c = |i: u8| {
            p(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            )
        };
        let mut edges = Vec::new();
        for i in 0u8..8 {
            for bit in [1u8, 2, 4] {
                if i & bit == 0 {
                    edges.push(Edge::Segment(c(i), c(i | bit)));
                }
            }
        }
        bodies.push((boxed(lo, hi), edges, [Vec3::X, Vec3::Y]));
    }
    for k in 0..6 {
        let axis = v(rnd() - 0.5, rnd() - 0.5, 0.1 + rnd());
        let o = p(rnd() * 50.0, rnd() * 50.0, 0.0);
        let (r, h) = (1.0 + f64::from(k) * 4.0, 0.5 + rnd() * 20.0);
        let frame = Frame::new(o, axis, v(1.0, 0.0, 0.0)).unwrap();
        let body = cylinder(&frame, mm(r), mm(h), &doc).unwrap().body;
        let (x, y, z): (Vec3, Vec3, Vec3) = (*frame.x(), *frame.y(), *frame.z());
        let top = o + z * h;
        let edges = vec![
            Edge::Circle(o, z, r),
            Edge::Circle(top, z, r),
            Edge::Segment(o + x * r, top + x * r),
        ];
        bodies.push((body, edges, [x, y]));
    }
    let (mut ruled_out, mut checked) = (0, 0);
    for (body, edges, [x, y]) in &bodies {
        let size = body.bounding_box().unwrap().size().length();
        let reach = size * 0.05 + 1e-3;
        let mut points = Vec::new();
        for _ in 0..400 {
            let e = edges[(rnd() * edges.len() as f64) as usize];
            let off =
                v(rnd() - 0.5, rnd() - 0.5, rnd() - 0.5) * (size * 10f64.powf(rnd() * 3.0 - 2.0));
            points.push(e.at(rnd(), *x, *y) + off);
        }
        let picked = pick_at(
            body,
            &points,
            EntityKind::Edge,
            mm(reach),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        for (q, hits) in points.iter().zip(&picked) {
            let d = edges
                .iter()
                .map(|e| e.distance(*q))
                .fold(f64::INFINITY, f64::min);
            if (d - reach).abs() <= 1e-4 {
                continue;
            }
            checked += 1;
            if d < reach {
                let near = hits
                    .iter()
                    .map(|h| h.distance)
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    (near - d).abs() <= 1e-9 * size,
                    "{q:?}: the nearest edge is {d} away, picked at {near}"
                );
            } else {
                assert!(
                    hits.is_empty(),
                    "{q:?} is {d} from every edge, past {reach}: {hits:?}"
                );
                ruled_out += 1;
            }
        }
        assert_eq!(
            pick_at(
                body,
                &[p(f64::NAN, 0.0, 0.0)],
                EntityKind::Edge,
                mm(reach),
                &mut Budget::unlimited(),
                &Stop::new(),
            ),
            Err(BodyqError::Refused(BodyqRefusal::NotFinite))
        );
    }
    assert!(
        ruled_out > checked / 4,
        "{ruled_out} of {checked} ruled out"
    );
}

/// SolidCraft's `ray_bounds_entry_is_never_beyond_the_hit` (#24499): a ray's entry into a
/// 10 mm cube's padded box is never beyond its hit on the cube and within 1e-2 of it, 0 from
/// inside, and none where the ray misses the box (pointing away, or passing beside it).
#[test]
fn a_rays_entry_into_the_box_is_never_beyond_its_hit() {
    let solid = boxed(p(0.0, 0.0, 0.0), p(10.0, 10.0, 10.0));
    let bx = solid.bounding_box().unwrap();
    let zone = Document::default().resolution().zone().mm();
    let (o, d) = (p(5.0, 5.0, 50.0), v(0.0, 0.0, -4.0));
    let entry = bx.ray_entry(o, d, zone).unwrap();
    let hit = first_face(&solid, o, d).unwrap();
    assert!((hit - 40.0).abs() < 1e-9, "{hit}");
    assert!(entry <= hit && hit - entry < 1e-2, "{entry} {hit}");
    assert_eq!(bx.ray_entry(p(5.0, 5.0, 5.0), Vec3::X, zone), Some(0.0));
    assert_eq!(bx.ray_entry(o, Vec3::Z, zone), None);
    assert_eq!(
        bx.ray_entry(p(25.0, 5.0, 50.0), v(0.0, 0.0, -1.0), zone),
        None
    );
    assert!(first_face(&solid, p(25.0, 5.0, 50.0), v(0.0, 0.0, -1.0)).is_none());
}

/// SolidCraft's `rays_fired_together_at_a_body_answer_as_each_alone` (#24499), its kernel
/// half: rays at a 10 mm cube, each answered at its closed form, and the same answers asked in
/// the other order: a face hit at depth 10 (the direction's length does not count), the edges
/// on the top's and the bottom's rims at x = 10 (depths 10 and 20), a miss, a direction of no length refused by name, and a ray
/// from inside hitting the wall 5 away.
#[test]
fn rays_at_a_body_answer_each_at_its_closed_form_in_any_order() {
    let solid = boxed(p(0.0, 0.0, 0.0), p(10.0, 10.0, 10.0));
    let rays = [
        (p(3.0, 4.0, 20.0), v(0.0, 0.0, -2.0), EntityKind::Face),
        (p(10.0, 5.0, 20.0), v(0.0, 0.0, -1.0), EntityKind::Edge),
        (p(30.0, 5.0, 20.0), v(0.0, 0.0, -1.0), EntityKind::Face),
        (p(3.0, 4.0, 20.0), Vec3::ZERO, EntityKind::Face),
        (p(5.0, 5.0, 5.0), Vec3::X, EntityKind::Face),
    ];
    let forward: Vec<_> = rays.iter().map(|&(o, d, k)| ray(&solid, o, d, k)).collect();
    let mut backward: Vec<_> = rays
        .iter()
        .rev()
        .map(|&(o, d, k)| ray(&solid, o, d, k))
        .collect();
    backward.reverse();
    assert_eq!(forward, backward);
    let depths = |r: &Result<Vec<RayPicked>, BodyqError>| -> Vec<f64> {
        r.as_ref().unwrap().iter().map(|h| h.depth).collect()
    };
    let top = depths(&forward[0]);
    assert!((top[0] - 10.0).abs() < 1e-9, "{top:?}");
    let edge = forward[1].as_ref().unwrap();
    assert_eq!(
        edge.len(),
        2,
        "the top's and the bottom's rims at x = 10: {edge:?}"
    );
    for (h, z) in edge.iter().zip([10.0, 0.0]) {
        assert!(matches!(h.entity, Entity::Edge(_)), "{h:?}");
        assert!(
            (h.depth - (20.0 - z)).abs() < 1e-9 && h.distance < 1e-9,
            "{h:?}"
        );
        assert!(
            (h.at.x - 10.0).abs() < 1e-9 && (h.at.z - z).abs() < 1e-9,
            "{h:?}"
        );
    }
    assert_eq!(forward[2], Ok(vec![]));
    assert_eq!(
        forward[3],
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
    let inside = depths(&forward[4]);
    assert!((inside[0] - 5.0).abs() < 1e-9, "{inside:?}");
}

/// SolidCraft's `rays_at_many_bodies_give_the_brute_force_hits` (#24499), its kernel half: a
/// grid of vertical rays from above and below and one along x through five blocks that overlap
/// along the rays (two sharing a top face): each ray's first face hit on each block is at the
/// closed-form depth of the block's near face, or none where the ray passes beside it; the
/// nearest over the blocks (the lowest block at a tie, as SolidCraft's view takes it) is the
/// least of those. Straight down at (2.5, 2.5) the second and fourth blocks' shared top is
/// met by both at depth 70. (Firing the rays at the bodies together is SolidCraft's batch.)
#[test]
fn rays_at_overlapping_blocks_hit_each_at_its_closed_form() {
    let corners = [
        (p(0.0, 0.0, 0.0), p(10.0, 10.0, 10.0)),
        (p(0.0, 0.0, 20.0), p(10.0, 10.0, 30.0)),
        (p(5.0, 0.0, 15.0), p(15.0, 10.0, 25.0)),
        (p(0.0, 0.0, 5.0), p(10.0, 10.0, 30.0)),
        (p(40.0, 40.0, 0.0), p(50.0, 50.0, 10.0)),
    ];
    let bodies: Vec<Brep> = corners.iter().map(|&(lo, hi)| boxed(lo, hi)).collect();
    let mut rays = Vec::new();
    for x in [2.5, 7.5, 12.5, 45.0, 60.0] {
        for y in [2.5, 7.5, 45.0] {
            rays.push((p(x, y, 100.0), v(0.0, 0.0, -3.0)));
            rays.push((p(x, y, -100.0), v(0.0, 0.0, 1.0)));
        }
    }
    rays.push((p(-50.0, 5.0, 22.0), Vec3::X));
    // The slab entry of the ray into the box, if it crosses it (no ray here grazes one).
    let slab = |(lo, hi): (Point3, Point3), o: Point3, d: Vec3| -> Option<f64> {
        let d = d * (1.0 / d.length());
        let (mut t0, mut t1) = (0.0f64, f64::INFINITY);
        for (o, d, lo, hi) in [
            (o.x, d.x, lo.x, hi.x),
            (o.y, d.y, lo.y, hi.y),
            (o.z, d.z, lo.z, hi.z),
        ] {
            if d == 0.0 {
                if o <= lo || o >= hi {
                    return None;
                }
            } else {
                let (a, b) = ((lo - o) / d, (hi - o) / d);
                t0 = t0.max(a.min(b));
                t1 = t1.min(a.max(b));
            }
        }
        (t0 < t1).then_some(t0)
    };
    let mut met = 0;
    for (i, &(o, d)) in rays.iter().enumerate() {
        let mut nearest: Option<(usize, f64)> = None;
        for (b, body) in bodies.iter().enumerate() {
            let want = slab(corners[b], o, d);
            let got = first_face(body, o, d);
            match (want, got) {
                (Some(w), Some(g)) => assert!((w - g).abs() < 1e-9, "ray {i} body {b}: {g} vs {w}"),
                (None, None) => {}
                _ => panic!("ray {i} body {b}: {got:?} vs {want:?}"),
            }
            if let Some(g) = got {
                met += 1;
                if nearest.is_none_or(|(_, t)| g < t) {
                    nearest = Some((b, g));
                }
            }
        }
        if i == 0 {
            let (b, t) = nearest.unwrap();
            assert!(b == 1 && (t - 70.0).abs() < 1e-9, "{nearest:?}");
            assert!((first_face(&bodies[3], o, d).unwrap() - 70.0).abs() < 1e-9);
        }
    }
    assert!(met > rays.len(), "rays meet several blocks: {met}");
}

/// SolidCraft's `face_surface_kind_names_a_cylinders_faces` (#24340): a cylinder's faces are
/// one cylinder of its radius and two planes. A face past the body's is refused by name
/// (SolidCraft answers `Other`).
#[test]
fn a_cylinders_faces_are_one_cylinder_and_two_planes() {
    let cyl = cylinder(&Frame::WORLD, mm(5.0), mm(10.0), &Document::default())
        .unwrap()
        .body;
    let (mut planes, mut radii) = (0, Vec::new());
    for f in cyl.faces() {
        match face_surface(&cyl, f.id()).unwrap().surface() {
            Surface::Plane(_) => planes += 1,
            Surface::Cylinder(c) => radii.push(c.radius().mm()),
            other => panic!("{other:?}"),
        }
    }
    assert_eq!((planes, radii), (2, vec![5.0]));
    let past = FaceId::from_raw(u32::try_from(cyl.faces().count()).unwrap() + 7);
    assert!(matches!(
        face_surface(&cyl, past),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { .. }))
    ));
}
