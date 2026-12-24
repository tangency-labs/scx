// Written for solidcorex. Apache-2.0.
//! A mesh block whose top holds a needle triangle no wider than the resolution (SolidCraft
//! #18259, row PF7346): the needle A B M, with M 3e-7 mm off the middle of the 10 mm side AB,
//! lies flat with the facet A M X1. The body made from the mesh is clean under the full check,
//! has the block's volume and takes a hole.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Outcome, PlainCx, Removal, Scratch, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_mesh::{
    Fit, MeshError, MeshRefusal, Reconstructed, Weld, faceted, mesh_boolean, reconstruct, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

/// The block's facets over its corners A B M X1 X2 (X2 2 mm lower than the top), then the four
/// bottom corners under A B X1 X2.
const FACETS: [[usize; 3]; 14] = [
    [0, 1, 2],
    [0, 2, 3],
    [2, 1, 4],
    [2, 4, 3],
    [1, 0, 5],
    [1, 5, 6],
    [4, 1, 6],
    [4, 6, 8],
    [3, 4, 8],
    [3, 8, 7],
    [0, 3, 7],
    [0, 7, 5],
    [5, 7, 8],
    [5, 8, 6],
];

/// The block, M `off` mm inside the top from the side AB, in `frame`.
fn corners(off: f64, frame: &Frame) -> [Point3; 9] {
    [
        [0.0, 0.0, 10.0],
        [10.0, 0.0, 10.0],
        [5.0, off, 10.0],
        [0.0, 10.0, 10.0],
        [10.0, 10.0, 8.0],
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
    ]
    .map(|p| at(frame, p))
}

fn at(f: &Frame, [x, y, z]: [f64; 3]) -> Point3 {
    f.origin() + f.x().as_vec() * x + f.y().as_vec() * y + f.z().as_vec() * z
}

fn level() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A frame square to no axis, away from the origin.
fn tilted() -> Frame {
    Frame::new(
        Point3::new(103.943512, 127.999123, 5.5),
        Vec3::new(0.2, -0.1, 1.0),
        Vec3::new(1.0, 0.25, -0.15),
    )
    .unwrap()
}

fn made(p: &[Point3; 9]) -> Reconstructed {
    let soup: Vec<[Point3; 3]> = FACETS.iter().map(|t| t.map(|i| p[i])).collect();
    let doc = Document::default();
    let mesh = weld(&soup, Weld::Exact, &doc).unwrap();
    let fit = Fit {
        deviation: Length::from_mm(0.05),
    };
    reconstruct(&mesh, fit, &mut PlainCx::new().cx(&doc)).unwrap()
}

fn clean(b: &Brep, what: &str) {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        r.is_clean() && r.class == Class::Solid,
        "{what}: {:?}",
        r.list
    );
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The top is 25 mm2 at 10 mm and 75 mm2 sloping from 10 to 8 mm with mean height 28/3:
/// 250 + 700 = 950 mm3. With M `off` mm in from the side, the volume under the top's facets is
/// 5 off * 10 (the needle) + 25 * 10 + 25 * 28/3 + (50 - 5 off) * 28/3 = 950 + 10/3 off, and the
/// body moves from it by no more than the body states, at most 50/3 off for the needle turned
/// over the front's 50 mm2. Grown from the front's turned half, the front's plane leaned to 2 off
/// at its far end and the body lost 100 off (at 5e-6, 949.99952 mm3).
#[test]
fn a_block_with_a_needle_facet_becomes_a_clean_solid_that_takes_a_hole() {
    for (name, frame) in [("level", level()), ("tilted", tilted())] {
        for off in [3e-7, 1e-6, 5e-6, 9e-6] {
            let what = format!("{name}, needle {off}");
            let m = made(&corners(off, &frame));
            clean(&m.body, &what);
            // the needle, half its width by 10 mm, is said to be gone
            let said = |w: &scx_brep::op::Warning| {
                w.kind
                    == WarningKind::FeatureRemoved {
                        how: Removal::Collapsed,
                    }
            };
            assert_eq!(m.warnings().iter().filter(|w| said(w)).count(), 1, "{what}");
            let [gone] = m.body.removed() else {
                panic!("{what}: {:?}", m.body.removed());
            };
            assert!(
                (gone.area / (5.0 * off) - 1.0).abs() < 1e-3,
                "{what}: {gone:?}"
            );
            assert!(gone.bound <= 50.0 * off, "{what}: {gone:?}");
            // the bottom, four sides, and the top's three facets in three planes: A M X1 level,
            // M B X2 leaning along y alone, M X2 X1 along both
            assert_eq!(m.body.faces().count(), 8, "{what}");
            let before = vol(&m.body);
            let given = 950.0 + 10.0 / 3.0 * off;
            assert!(
                (before - given).abs() <= gone.bound + 1e-9,
                "{what}: {before}, the mesh holds {given}, stated {gone:?}"
            );
            let doc = Document::default();
            let (mut plain, axis) = (
                PlainCx::new(),
                Frame::new(
                    at(&frame, [1.5, 3.0, 8.0]),
                    frame.z().as_vec(),
                    frame.x().as_vec(),
                )
                .unwrap(),
            );
            let cx = &mut plain.cx(&doc);
            let tool = scx_make::cylinder(&axis, Length::from_mm(0.5), Length::from_mm(4.0), cx)
                .unwrap()
                .body;
            let out = boolean(&m.body, &tool, BooleanOp::Subtract, cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            clean(&out, &what);
            let removed = before - vol(&out);
            assert!(
                (removed - 0.5 * PI).abs() < 1e-9 * 950.0,
                "{what}: removed {removed}"
            );
        }
    }
}

/// The block 1e8 mm out along X, where a share of its largest coordinate (3.55e-7) passes the
/// needle's 3e-7. Its needle has 1.5e-6 mm2 and turning it moves the volume by the tetrahedron
/// over half the front, 10 * 10 * 3e-7 / 6 = 5e-6 mm3: both are recorded, the warning says it,
/// and the uses beside the needle's corner carry its gap from the front.
#[test]
fn a_block_far_out_says_its_needle_is_gone_and_records_its_gap() {
    let frame = Frame::new(
        Point3::new(1e8, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let off = 3e-7;
    let m = made(&corners(off, &frame));
    clean(&m.body, "far");
    assert_eq!(m.warnings().len(), 1, "{:?}", m.warnings());
    says_the_needle(&m.body, "far");
    // the mesh holds 950 + 10/3 off; the body is within the tetrahedron of it, and the volume
    // read is within its own error of the body's
    let v = volume(
        &m.body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let miss = (v.value - (950.0 + 10.0 / 3.0 * off)).abs();
    println!("far block: off {miss:e}, error {:e}", v.error);
    assert!(
        miss <= m.body.removed()[0].bound + v.error && v.error < 1e-2,
        "{miss:e}: {v:?}"
    );
}

/// The block at the origin with a tetrahedron 1e8 mm away in the same mesh: the needle is
/// recorded as in the block alone.
#[test]
fn a_far_part_of_the_mesh_does_not_hide_the_needle() {
    let p = corners(3e-7, &level());
    let mut soup: Vec<[Point3; 3]> = FACETS.iter().map(|t| t.map(|i| p[i])).collect();
    let q = [
        [0.0; 3],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 10.0],
    ]
    .map(|[x, y, z]| Point3::new(1e8 + x, y, z));
    soup.extend([[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]].map(|t: [usize; 3]| t.map(|i| q[i])));
    let doc = Document::default();
    let mesh = weld(&soup, Weld::Exact, &doc).unwrap();
    let fit = Fit {
        deviation: Length::from_mm(0.05),
    };
    let f = faceted(&mesh, fit, &mut PlainCx::new().cx(&doc)).unwrap();
    says_the_needle(&f.made.body, "beside a far part");
    // the turned triangles are seeds last, and the faces keep the mesh's order
    let least = f.made.faces.faces.iter().map(|s| s.triangles.iter().min());
    assert!(least.is_sorted(), "{:?}", f.made.faces.faces);
}

/// A block 2^26 mm long, its far top front corner 2^-23 mm inside the front's plane y = 0. The
/// distance is exact, though 2^-48 of the corner's distance along the front (2^-22) is more: both
/// of the front's uses at the corner record it, and no other use has a gap. The strips there are
/// 4 mm2 at the top and 6e-7 mm2 on a lever of 2^26 at the end, so the volume read with them left
/// out could be 13 mm3 off for each; with them it is the whole block's.
#[test]
fn a_corner_just_off_a_long_front_keeps_its_gap() {
    let (long, off) = (67_108_864.0, 1.0 / 8_388_608.0);
    let p = [
        [0.0, 0.0, 0.0],
        [long, 0.0, 0.0],
        [long, 10.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 10.0],
        [long, off, 10.0],
        [long, 10.0, 10.0],
        [0.0, 10.0, 10.0],
    ]
    .map(Point3::from_array);
    let soup = [
        [0, 1, 4],
        [1, 5, 4],
        [0, 2, 1],
        [0, 3, 2],
        [7, 4, 6],
        [4, 5, 6],
        [2, 6, 1],
        [1, 6, 5],
        [2, 3, 7],
        [2, 7, 6],
        [3, 0, 4],
        [3, 4, 7],
    ]
    .map(|t: [usize; 3]| t.map(|i| p[i]));
    let doc = Document::default();
    let mesh = weld(&soup, Weld::Exact, &doc).unwrap();
    let fit = Fit {
        deviation: Length::from_mm(0.05),
    };
    let body = faceted(&mesh, fit, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .made
        .body;
    clean(&body, "long");
    assert_eq!(body.faces().count(), 6);
    let gaps: Vec<f64> = body
        .faces()
        .flat_map(scx_brep::Face::loops)
        .flat_map(scx_brep::Loop::uses)
        .filter_map(scx_brep::Use::bound)
        .map(|r| r.acc.length().mm())
        .collect();
    assert_eq!(gaps.len(), 2, "{gaps:?}");
    // the gap and the rounding of the lift back, 2^-48 of 2^26
    let most = 1.000_001 * (off + 1.0 / 4_194_304.0);
    assert!(gaps.iter().all(|&g| g >= off && g <= most), "{gaps:?}");
    let v = volume(
        &body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let miss = (v.value - 100.0 * long).abs();
    println!("long front: off {miss:e}, error {:e}", v.error);
    assert!(miss < 1e-3, "{miss:e}: {v:?}");
}

/// The needle of 3e-7 on the block's 10 mm side is recorded in full, and its corner's gap on the
/// uses of the front beside it.
fn says_the_needle(b: &Brep, what: &str) {
    let [gone] = b.removed() else {
        panic!("{what}: {:?}", b.removed());
    };
    assert!((gone.area / 1.5e-6 - 1.0).abs() < 1e-9, "{what}: {gone:?}");
    assert!((gone.bound / 5e-6 - 1.0).abs() < 1e-9, "{what}: {gone:?}");
    let gaps = b
        .faces()
        .flat_map(scx_brep::Face::loops)
        .flat_map(scx_brep::Loop::uses)
        .filter_map(scx_brep::Use::bound)
        .filter(|r| r.acc.length().mm() >= 3e-7)
        .count();
    assert!(gaps >= 2, "{what}: {gaps} uses record the gap");
}

/// A 10 mm cube's facets, its front top edge from (0, 0, 10) to (10, 0, 10) taken by `edge`
/// (the facets between the corners A = 4 and B = 5 there, the front's third corner 0 and the
/// top's 7).
fn cube(extra: &[Point3], edge: &[[usize; 3]]) -> Vec<[Point3; 3]> {
    let mut p: Vec<Point3> = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 10.0],
        [10.0, 0.0, 10.0],
        [10.0, 10.0, 10.0],
        [0.0, 10.0, 10.0],
    ]
    .map(Point3::from_array)
    .to_vec();
    p.extend(extra);
    let rest = [
        [0, 2, 1],
        [0, 3, 2],
        [5, 6, 7],
        [0, 1, 5],
        [1, 2, 6],
        [1, 6, 5],
        [2, 3, 7],
        [2, 7, 6],
        [3, 0, 4],
        [3, 4, 7],
    ];
    rest.iter().chain(edge).map(|t| t.map(|i| p[i])).collect()
}

fn made_of(soup: &[[Point3; 3]]) -> Reconstructed {
    let doc = Document::default();
    let mesh = weld(soup, Weld::Exact, &doc).unwrap();
    let fit = Fit {
        deviation: Length::from_mm(0.05),
    };
    reconstruct(&mesh, fit, &mut PlainCx::new().cx(&doc)).unwrap()
}

/// Two needles on one long side, one in the top and one in the front, both go.
#[test]
fn two_needles_on_one_side_both_go() {
    for (u, v) in [(4.0, 6.0), (6.0, 4.0), (5.0, 5.1)] {
        let what = format!("needles at {u} and {v}");
        let (top, front) = (Point3::new(u, 4e-7, 10.0), Point3::new(v, 0.0, 10.0 - 6e-7));
        // A B top needle, B A front needle; the top's facet A top B 7, the front's 0 B front A
        let edge = [
            [4, 5, 8],
            [5, 4, 9],
            [4, 8, 7],
            [8, 5, 7],
            [0, 5, 9],
            [0, 9, 4],
        ];
        let m = made_of(&cube(&[top, front], &edge));
        clean(&m.body, &what);
        let v = vol(&m.body);
        assert!((v - 1000.0).abs() <= 1e-4, "{what}: {v}");
        assert_eq!(m.body.removed().len(), 1, "{what}");
    }
}

/// A triangle of no width, its third corner on its long side, is where two sides meet one:
/// it goes, and nothing is said to be left out.
#[test]
fn a_triangle_of_no_width_goes_unsaid() {
    let edge = [[4, 5, 8], [4, 8, 7], [8, 5, 7], [0, 5, 4]];
    let m = made_of(&cube(&[Point3::new(3.0, 0.0, 10.0)], &edge));
    clean(&m.body, "no width");
    assert!((vol(&m.body) - 1000.0).abs() < 1e-9);
    assert!(m.body.removed().is_empty());
    assert!(m.warnings().is_empty());
}

/// A run of needles along one side, cut as a fan from its first end, and as a chain from each end
/// in turn: all go, the body is clean and has the cube's volume.
#[test]
fn a_fan_and_a_chain_of_needles_go() {
    let points: Vec<Point3> = (1..=5)
        .map(|i| Point3::new(1.7 * f64::from(i), 1e-6 * f64::from(1 + (i * 3) % 5), 10.0))
        .collect();
    let fan = [[4, 5, 12], [4, 12, 11], [4, 11, 10], [4, 10, 9], [4, 9, 8]];
    let chain = [[4, 5, 12], [4, 12, 8], [8, 12, 11], [8, 11, 9], [9, 11, 10]];
    for (what, needles) in [("fan", fan), ("chain", chain)] {
        let mut edge = needles.to_vec();
        edge.push([0, 5, 4]);
        edge.extend([4, 8, 9, 10, 11, 12, 5].windows(2).map(|w| [w[0], w[1], 7]));
        let m = made_of(&cube(&points, &edge));
        clean(&m.body, what);
        assert_eq!(m.body.faces().count(), 6, "{what}");
        let [gone] = m.body.removed() else {
            panic!("{what}: {:?}", m.body.removed());
        };
        let moved = (vol(&m.body) - 1000.0).abs();
        assert!(
            moved <= gone.bound + 1e-9,
            "{what}: {moved}, stated {gone:?}"
        );
    }
}

/// A needle 1.2e-5 mm high is over the resolution: it stays, and nothing is said to be gone.
#[test]
fn a_needle_over_the_resolution_stays() {
    let edge = [[4, 5, 8], [4, 8, 7], [8, 5, 7], [0, 5, 4]];
    let soup = cube(&[Point3::new(5.0, 1.2e-5, 10.0)], &edge);
    let m = made_of(&soup);
    assert!(m.body.removed().is_empty());
    assert!(m.warnings().is_empty());
    assert!((vol(&m.body) - 1000.0).abs() < 1e-9);
}

/// A closed mesh 3e-7 mm thick, every triangle a needle with its sides over 1 mm, is refused by
/// name by both conversions.
#[test]
fn a_mesh_of_needles_alone_is_refused_by_name() {
    let [a, b, c, d] = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [3.0, 3e-7, 0.0],
        [6.0, 0.0, 3e-7],
    ]
    .map(Point3::from_array);
    let doc = Document::default();
    let soup = [[a, c, b], [a, b, d], [b, c, d], [c, a, d]];
    let mesh = weld(&soup, Weld::Exact, &doc).unwrap();
    let fit = Fit {
        deviation: Length::from_mm(0.05),
    };
    let named = |e: MeshError| {
        matches!(
            e,
            MeshError::Refused(MeshRefusal::OnlyNeedles { triangles: 4 })
        )
    };
    assert!(named(
        reconstruct(&mesh, fit, &mut PlainCx::new().cx(&doc)).unwrap_err()
    ));
    assert!(named(
        faceted(&mesh, fit, &mut PlainCx::new().cx(&doc)).unwrap_err()
    ));
}

/// A mesh taken from a body in one step says once that its needle is gone.
#[test]
fn a_mesh_boolean_says_the_needle_is_gone() {
    let edge = [[4, 5, 8], [4, 8, 7], [8, 5, 7], [0, 5, 4]];
    let soup = cube(&[Point3::new(5.0, 3e-7, 10.0)], &edge);
    let doc = Document::default();
    let mesh = weld(&soup, Weld::Exact, &doc).unwrap();
    let fit = Fit {
        deviation: Length::from_mm(0.05),
    };
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let axis = Frame::new(
        Point3::new(5.0, 5.0, 5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let rod = scx_make::cylinder(&axis, Length::from_mm(1.0), Length::from_mm(9.0), cx)
        .unwrap()
        .body;
    let made = mesh_boolean(&rod, &mesh, BooleanOp::Subtract, fit, cx).unwrap();
    clean(&made.done.body, "rod less cube");
    assert!((vol(&made.done.body) - 4.0 * PI).abs() < 1e-5);
    let said = made
        .done
        .warnings()
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        .count();
    assert_eq!(said, 1);
}
