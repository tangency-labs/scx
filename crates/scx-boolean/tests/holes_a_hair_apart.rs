// Written for solidcorex. Apache-2.0.
//! Two holes in one block, the lower one a hair smaller and a hair to the side: the shelf between
//! them is as thin as the zone or thinner over part of its turn, and the lower hole's circle can
//! stand out past the upper one's there. The mesh is held to the two circles.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_tess::{Mesh, TessSpec, face_id, tessellate};
use scx_testkit::bodies::made::{block, cylinder};

/// The block's sides and height, the shelf's height, and the upper hole's radius.
const SIDE: f64 = 14.0;
const HEIGHT: f64 = 9.0;
const SHELF: f64 = 4.0;
const UPPER: f64 = 3.0;
/// How much smaller the lower hole's radius is.
const LESS: f64 = 7e-5;
const ZONE: f64 = 1e-5;

fn cut(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A cylinder down from `top` by `depth`, its seam at the angle `seam`.
fn hole(r: f64, top: Point3, depth: f64, seam: f64) -> Brep {
    let x = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
    let f = Frame::new(top, Vec3::new(0.0, 0.0, -1.0), x).unwrap();
    let [r, depth] = [r, depth].map(Length::from_mm);
    cylinder(&f, r, depth, &Document::default()).unwrap().body
}

/// The block less both holes: the lower one's axis `off` to the side of the upper one's, at the
/// angle `way`.
fn holed(off: f64, way: f64, seam: f64) -> Brep {
    let f = Frame::new(
        Point3::new(-SIDE / 2.0, -SIDE / 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [SIDE, SIDE, HEIGHT].map(Length::from_mm);
    let b = block(&f, size, &Document::default()).unwrap().body;
    let up = hole(
        UPPER,
        Point3::new(0.0, 0.0, HEIGHT + 1.0),
        HEIGHT + 1.0 - SHELF,
        seam,
    );
    let to = Point3::new(off * fmath::cos(way), off * fmath::sin(way), SHELF + 0.05);
    cut(&cut(&b, &up), &hole(UPPER - LESS, to, SHELF + 1.0, seam))
}

/// Held to the solid by hand: the block less two cylinders. A circle's polygon of chord `c` is
/// inside it by at most `c`, so by at most `2 pi r c` in area, and a hole's mesh leaves that much
/// more of the solid. Every node is in its place to the zone.
fn check(b: &Brep, m: &Mesh, chord: f64, what: &str) {
    let at = |i: u32| m.positions[i as usize];
    // Closed: each side is run once each way, or as often one way as the other.
    let mut sides: BTreeMap<(u32, u32), i64> = BTreeMap::new();
    for t in &m.triangles {
        for (p, q) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *sides.entry((p.min(q), p.max(q))).or_default() += if p < q { 1 } else { -1 };
        }
    }
    assert!(sides.values().all(|n| *n == 0), "{what}: open");
    let (mut volume, mut walls, mut flats) = (0.0, 0.0, 0.0);
    for (t, f) in m.triangles.iter().zip(&m.face_of) {
        let [p, q, r] = t.map(at);
        let twice = (q - p).cross(r - p);
        volume += (p - Point3::ORIGIN).dot(twice) / 6.0;
        let face = b.face(face_id(*f)).unwrap();
        // Out of the solid: along a plane's normal, and into a hole.
        let mid = Point3::new((p.x + q.x + r.x) / 3.0, (p.y + q.y + r.y) / 3.0, 0.0);
        let out = if let Surface::Plane(plane) = face.surface() {
            flats += twice.length() / 2.0;
            let n = plane.frame().z().as_vec();
            // Nothing on the side the normal points to, or the solid.
            if face.shell(FaceSide::Front).region().is_solid() {
                -n
            } else {
                n
            }
        } else {
            walls += twice.length() / 2.0;
            Point3::ORIGIN - mid
        };
        assert!(
            twice.dot(out) > 0.0,
            "{what}: {f:?} has a triangle turned over, {p:?} {q:?} {r:?}"
        );
    }
    let lower = UPPER - LESS;
    let turn = |r: f64| 2.0 * PI * r;
    let area = |r: f64| PI * r * r;
    // Each hole's walls, floor and polygon, the shelf's height as built.
    let high = HEIGHT - SHELF;
    let solid = SIDE * SIDE * HEIGHT - area(UPPER) * high - area(lower) * SHELF;
    let more = chord * (turn(UPPER) * high + turn(lower) * SHELF);
    let near = 2.0 * ZONE * turn(UPPER) * HEIGHT;
    assert!(
        (solid - near..=solid + more + near).contains(&volume),
        "{what}: volume {volume}, by hand {solid} and up to {more} more"
    );
    let round = turn(UPPER) * high + turn(lower) * SHELF;
    assert!(
        (round * (1.0 - chord / lower) - near..=round + near).contains(&walls),
        "{what}: walls {walls}, by hand {round}"
    );
    // Top and bottom less a circle each, the four sides, and the shelf: the lower circle out of the upper one.
    let flat = 2.0 * SIDE * SIDE + 4.0 * SIDE * HEIGHT - 2.0 * area(lower);
    let more = 2.0 * chord * turn(UPPER);
    assert!(
        (flat - near..=flat + more + near).contains(&flats),
        "{what}: flats {flats}, by hand {flat} and up to {more} more"
    );
}

fn meshed(off: f64, way: f64, seam: f64) {
    let b = holed(off, way, seam);
    for chord in [0.004, 0.02] {
        let what = format!("{off:e} to the side at {way}, seam {seam}, chord {chord}");
        let spec = TessSpec::new(Length::from_mm(chord), b.resolution()).unwrap();
        let m = tessellate(&b, &spec, &mut Budget::unlimited(), &Stop::new());
        let m = m.unwrap_or_else(|e| panic!("{what}: {e}"));
        check(&b, &m, chord, &what);
    }
}

/// The lower circle stands out of the upper one by nine tenths of the zone, over 27 degrees
/// either side: the two edges run along each other there.
#[test]
fn two_edges_within_the_zone_of_each_other_have_one_run_of_nodes() {
    meshed(LESS + 0.9 * ZONE, 2.9, -0.6);
}

/// From a fifth of the zone past the upper circle to five times it, at four angles, the seams off
/// and on the run.
#[test]
fn a_shelf_of_no_width_over_part_of_its_turn_is_meshed_at_every_offset() {
    for past in [0.2, 0.5, 0.9, 1.0, 1.1, 2.0, 5.0] {
        for way in [0.0, 0.7, 2.9, 4.4] {
            meshed(LESS + past * ZONE, way, -0.6);
        }
        meshed(LESS + past * ZONE, 0.7, 0.7);
    }
}

/// A post on a block and a smaller one on it, a hair to the side: the shelf is the lower post's top,
/// with the solid behind it. The upper post stands out past it by up to five times the zone.
#[test]
fn a_post_a_hair_past_the_one_under_it_is_meshed() {
    let doc = Document::default();
    let join = |a: &Brep, b: &Brep| {
        boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let up = Vec3::new(0.0, 0.0, 1.0);
    let corner = Point3::new(-SIDE / 2.0, -SIDE / 2.0, 0.0);
    let f = Frame::new(corner, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let size = [SIDE, SIDE, HEIGHT].map(Length::from_mm);
    let b = block(&f, size, &doc).unwrap().body;
    let post = |r: f64, x: f64, z: f64| hole(r, Point3::new(x, 0.0, z), 5.0, 2.5);
    let less = 2e-5;
    let foot = HEIGHT + 3.0;
    for past in [0.5, 0.9, 2.0, 5.0] {
        let upper = post(UPPER - less, less + past * ZONE, HEIGHT + 8.0);
        let b = join(&join(&b, &post(UPPER, 0.0, HEIGHT + 4.0)), &upper);
        for chord in [0.004, 0.02] {
            let what = format!("{past} of the zone past, chord {chord}");
            let spec = TessSpec::new(Length::from_mm(chord), b.resolution()).unwrap();
            let m = tessellate(&b, &spec, &mut Budget::unlimited(), &Stop::new());
            let m = m.unwrap_or_else(|e| panic!("{what}: {e}"));
            let mut sides: BTreeMap<(u32, u32), i64> = BTreeMap::new();
            let mut volume = 0.0;
            for t in &m.triangles {
                for (p, q) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                    *sides.entry((p.min(q), p.max(q))).or_default() += if p < q { 1 } else { -1 };
                }
                let [p, q, r] = t.map(|i| m.positions[i as usize]);
                let twice = (q - p).cross(r - p);
                volume += (p - Point3::ORIGIN).dot(twice) / 6.0;
                // The posts' flats face up, but the upper one's foot where it stands out past the
                // lower one's top.
                let flat = [p, q, r].iter().all(|x| (x.z - p.z).abs() < 1e-9);
                let down = p.z < 1.0 || (p.z - foot).abs() < 1e-9;
                assert!(
                    !flat || (twice.z < 0.0) == down,
                    "{what}: {p:?} {q:?} {r:?}"
                );
            }
            assert!(sides.values().all(|n| *n == 0), "{what}: open");
            let low = UPPER - less;
            let posts = 4.0 * PI * (UPPER * UPPER + low * low);
            let solid = SIDE * SIDE * HEIGHT + posts;
            // Each circle's polygon is inside it by at most the chord.
            let within = 8.0 * 2.0 * PI * UPPER * chord + 1e-3;
            assert!(
                (solid - within..solid + 1e-3).contains(&volume),
                "{what}: volume {volume}, by hand {solid}"
            );
        }
    }
}
