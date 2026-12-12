// Written for solidcorex. Apache-2.0.
//! SolidCraft's boolean tests that read a body back from STEP (`crates/kernel-solidcore/src/
//! tests.rs`, PF3018 batch B10), restated over scx's boolean, writer and reader: each is held
//! to a closed form (a volume, a box, an exact count) and the full check.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_surface::Surface;

/// SolidCraft's primitive cylinders' seam angle from their frame's x axis.
const SEAM_ANGLE: f64 = 0.6131;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// SolidCraft's `box_solid(lo, hi)`.
fn box_solid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    run(|cx| scx_make::block(&f, size, cx).unwrap().body)
}

/// SolidCraft's upright `cylinder(base, Z, r, h)`, its seam [`SEAM_ANGLE`] from x.
fn upright(base: Point3, r: f64, h: f64) -> Brep {
    let x = Vec3::new(fmath::cos(SEAM_ANGLE), fmath::sin(SEAM_ANGLE), 0.0);
    let f = Frame::new(base, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
    run(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let body = run(|cx| boolean(a, b, o, cx)).unwrap().body;
    assert!(
        body.regions().any(scx_brep::Region::is_solid),
        "{o:?}: nothing left"
    );
    body
}

fn moved(b: &Brep, map: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(what: &str, b: &Brep) {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// `b` written to STEP and read back: the one body built.
fn step_round_trip(b: &Brep) -> Brep {
    let w = run(|cx| {
        write_bodies(
            "part",
            &[Body::new("body", b)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap();
    let ex = parse(&w.text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    imp.built[0].body.clone()
}

/// The least and greatest corner of `b`'s vertices.
fn corners(b: &Brep) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for v in b.vertices() {
        let p = v.point();
        for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            lo[i] = lo[i].min(c);
            hi[i] = hi[i].max(c);
        }
    }
    (lo, hi)
}

fn near(a: [f64; 3], b: [f64; 3]) -> bool {
    (0..3).all(|i| (a[i] - b[i]).abs() < 1e-9)
}

/// The planar faces of `b` lying in the plane z = `z`.
fn faces_at(b: &Brep, z: f64) -> usize {
    b.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.loops().flat_map(scx_brep::Loop::uses).all(|u| {
                    let e = u.edge();
                    (e.start().point().z - z).abs() < 1e-9 && (e.end().point().z - z).abs() < 1e-9
                })
        })
        .count()
}

/// The area of the convex polygon `poly` within the half plane `n . p <= d`
/// (Sutherland-Hodgman, one edge), returned as the clipped polygon.
fn clip(poly: &[[f64; 2]], n: [f64; 2], d: f64) -> Vec<[f64; 2]> {
    let inside = |p: [f64; 2]| n[0] * p[0] + n[1] * p[1] - d;
    let mut out = Vec::new();
    for i in 0..poly.len() {
        let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
        let (fa, fb) = (inside(a), inside(b));
        if fa <= 0.0 {
            out.push(a);
        }
        if (fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0) {
            let t = fa / (fa - fb);
            out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
        }
    }
    out
}

fn shoelace(p: &[[f64; 2]]) -> f64 {
    let n = p.len();
    0.5 * (0..n)
        .map(|i| p[i][0] * p[(i + 1) % n][1] - p[(i + 1) % n][0] * p[i][1])
        .sum::<f64>()
        .abs()
}

/// SolidCraft's `a_box_cut_round_a_small_hole_of_a_long_plate_keeps_the_hole`: a plate 3 m
/// long and 2 thick with ten holes of radius 1.8 along a diagonal, turned about x and moved,
/// read back from STEP; a box of 16 about each hole's centre (on the plate's bottom) cut
/// from it keeps the hole (SolidCraft's kernel once lost it, its rim a chord at the large
/// body's tolerance): a hole wall, both of the plate's faces in the box with two loops, sound,
/// and the volume of the box's square section within the plate's strip, times 16 along x, less
/// the hole's `pi 1.8^2 2`.
#[test]
fn a_box_cut_round_a_small_hole_of_a_long_plate_keeps_the_hole() {
    let r = 1.8;
    for tilt in [0.27, 0.7] {
        let mut p = box_solid([-1500.0, -150.0, 0.0], [1500.0, 150.0, 2.0]);
        let centres: Vec<[f64; 3]> = (0..10)
            .map(|i| {
                let i = f64::from(i);
                [-1259.3 + 271.3 * i, -120.0 + 27.7 * i, 0.0]
            })
            .collect();
        for c in &centres {
            let tool = upright(Point3::new(c[0], c[1], c[2] - 1.0), r, 4.0);
            p = op(&p, &tool, BooleanOp::Subtract);
        }
        let shift = Vec3::new(0.0, 300.0, 300.0);
        let turn =
            Affine::rotation(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), tilt).unwrap();
        let p = step_round_trip(&moved(&p, &(Affine::translation(shift) * turn)));
        let (s, c) = fmath::sin_cos(tilt);
        // The plate's strip in the box's (y, z) section about the centre: between the plane
        // through the centre with normal (-s, c) and that plane moved 2 along it.
        let square = [[-8.0, -8.0], [8.0, -8.0], [8.0, 8.0], [-8.0, 8.0]];
        let strip = clip(&clip(&square, [s, -c], 0.0), [-s, c], 2.0);
        let want = 16.0 * shoelace(&strip) - PI * r * r * 2.0;
        for q in &centres {
            let q = [
                q[0],
                q[1] * c - q[2] * s + 300.0,
                q[1] * s + q[2] * c + 300.0,
            ];
            let what = format!("tilt {tilt}, hole at {q:?}");
            let b = box_solid(q.map(|x| x - 8.0), q.map(|x| x + 8.0));
            let piece = op(&p, &b, BooleanOp::Intersect);
            let walls = piece
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .count();
            let holed = piece.faces().filter(|f| f.loops().count() == 2).count();
            assert!(
                walls >= 1 && holed == 2,
                "{what}: {walls} walls, {holed} faces with a hole"
            );
            let v = vol(&piece);
            assert!((v - want).abs() < 1e-7 * want, "{what}: {v} vs {want}");
            sound(&what, &piece);
        }
    }
}

/// SolidCraft's `connected_logo_join_preserves_exact_faces_at_edge_contact`: an upright
/// 10 x 20 x 10 block with blocks joined on top of it, the second touching the first only
/// along an edge, then a third filling the corner: each join exact in volume and box, its top
/// one face, sound; the logo reads back from STEP whole; and a joining block overlapping by
/// 0.1 instead of touching adds exactly its own volume.
#[test]
fn connected_logo_join_preserves_exact_faces_at_edge_contact() {
    let mut body = box_solid([0.0; 3], [10.0, 20.0, 10.0]);
    for (i, (lo, hi)) in [
        ([0.0, 0.0, 10.0], [10.0, 10.0, 20.0]),
        ([-10.0, 0.0, 10.0], [0.0, 10.0, 20.0]),
    ]
    .into_iter()
    .enumerate()
    {
        body = op(&body, &box_solid(lo, hi), BooleanOp::Union);
        sound(&format!("join {i}"), &body);
        let want = 3000.0 + 1000.0 * f64::from(u8::try_from(i).unwrap());
        assert!((vol(&body) - want).abs() < 1e-6, "join {i}: {}", vol(&body));
        let (a, b) = corners(&body);
        assert!(
            near(a, [if i == 0 { 0.0 } else { -10.0 }, 0.0, 0.0]),
            "join {i}: {a:?}"
        );
        assert!(near(b, [10.0, 20.0, 20.0]), "join {i}: {b:?}");
        assert_eq!(faces_at(&body, 20.0), 1, "join {i}: the top is one face");
    }
    let logo = op(
        &body,
        &box_solid([-10.0, 10.0, 10.0], [0.0, 20.0, 20.0]),
        BooleanOp::Union,
    );
    sound("logo", &logo);
    assert!((vol(&logo) - 5000.0).abs() < 1e-6, "{}", vol(&logo));
    let (a, b) = corners(&logo);
    assert!(
        near(a, [-10.0, 0.0, 0.0]) && near(b, [10.0, 20.0, 20.0]),
        "{a:?} {b:?}"
    );
    assert_eq!(faces_at(&logo, 20.0), 1);
    let back = step_round_trip(&logo);
    sound("read back", &back);
    assert!((vol(&back) - 5000.0).abs() < 1e-6, "{}", vol(&back));
    let joined = op(
        &body,
        &box_solid([-10.0, 10.0, 10.0], [0.1, 20.0, 20.0]),
        BooleanOp::Union,
    );
    sound("overlap", &joined);
    assert!((vol(&joined) - 5010.0).abs() < 1e-6, "{}", vol(&joined));
    let (a, b) = corners(&joined);
    assert!(
        near(a, [-10.0, 0.0, 0.0]) && near(b, [10.0, 20.0, 20.0]),
        "{a:?} {b:?}"
    );
}
