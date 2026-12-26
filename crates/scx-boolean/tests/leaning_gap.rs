// Written for solidcorex. Apache-2.0.
//! PF8382: two blocks either side of a leaning wall, a gap no wider than the resolution
//! between them. The gap is measured square to the wall; the rims stand farther apart along the
//! faces beside it, by up to `sqrt(2)` of the resolution where the strip of wall between them is
//! itself too thin to keep. The union closes the gap and names it, however far the rims are.
//! Past the resolution both blocks stay.
//!
//! The truth is the prisms' closed-form volume: each block's outline times its depth, and the
//! gap's `width * height * d`, `d` its width along the level faces. The face counts are
//! counted by hand and are the solidcore pin's.
#![allow(clippy::unwrap_used, clippy::panic)]
// The operands' geometry and the truth the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, block, cylinder, extrude};

use crate::x;

const H: f64 = 3.0;
const FAR: f64 = 40.0;

/// A prism along `y` over `ys` from its outline in `x` and `z`.
fn prism(outline: [[f64; 2]; 4], ys: [f64; 2]) -> Brep {
    let doc = Document::default();
    let p = outline.map(|[x, z]| Point2::new(x, z));
    let ends = p.iter().cycle().skip(1);
    let segs = (p.iter().zip(ends))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let on = Frame::new(
        Point3::new(0.0, ys[1], 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(ys[1] - ys[0]));
    extrude(&region, &on, span, &doc).unwrap().body
}

/// The block right of the wall `x = k z`, over `ys` and `zs`.
fn right(k: f64, ys: [f64; 2], zs: [f64; 2]) -> Brep {
    let [lo, hi] = zs;
    prism([[k * lo, lo], [FAR, lo], [FAR, hi], [k * hi, hi]], ys)
}

/// The block left of the wall `x = k z - d`, `d` read at the foot and at the height `H`.
fn left(k: f64, d: [f64; 2], ys: [f64; 2], zs: [f64; 2]) -> Brep {
    let [lo, hi] = zs;
    let wall = |z: f64| k * z - (d[0] + (d[1] - d[0]) * z / H);
    prism([[-FAR, lo], [wall(lo), lo], [wall(hi), hi], [-FAR, hi]], ys)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The union, with no fault under the Full check, and clean under the contract.
fn unite(a: &Brep, b: &Brep, what: &str) -> Done<NoItems> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, BooleanOp::Union, &mut cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let found = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    // Two blocks just past the resolution apart: whether their level faces, in one plane and a
    // hair apart, cross is left open, as it was before PF8382.
    if done.body.lumps().count() == 1 {
        assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
    }
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
    done
}

/// Both orders close the gap of volume `gap` into one solid of `faces` faces and `solid` in
/// volume, and record it.
fn closes(a: &Brep, b: &Brep, faces: usize, solid: f64, gap: f64, what: &str) {
    for (p, q) in [(a, b), (b, a)] {
        let done = unite(p, q, what);
        assert_eq!(done.body.lumps().count(), 1, "{what}: lumps");
        assert_eq!(done.body.faces().count(), faces, "{what}: faces");
        let off = volume(&done.body) - solid;
        assert!(
            off.abs() <= 1e-3 * gap,
            "{what}: off by {off:e}, gap {gap:e}"
        );
        x::removal_recorded(&done, gap * (1.0 - 1e-9), what);
    }
}

fn zone() -> f64 {
    Document::default().resolution().zone().mm()
}

/// How far apart along the level faces walls of slope `k` stand a gap `g` resolutions square.
fn level(k: f64, g: f64) -> f64 {
    g * zone() * (1.0 + k * k).sqrt()
}

const ALL: [f64; 2] = [0.0, 5.0];
const FULL: [f64; 2] = [0.0, H];

#[test]
fn a_leaning_gap_under_the_resolution_is_closed_and_one_past_it_stays() {
    // 45 and 11 degrees; at each, gaps whose rims are within the resolution too, then gaps
    // whose rims are not
    for (k, under) in [(1.0, [0.7, 0.72, 0.9, 1.0]), (0.2, [0.9, 0.98, 0.99, 1.0])] {
        let base = right(k, ALL, FULL);
        for g in under {
            let d = level(k, g);
            let plug = left(k, [d, d], ALL, FULL);
            let what = format!("slope {k} gap {g}");
            closes(&base, &plug, 6, 2.0 * FAR * H * 5.0, 5.0 * H * d, &what);
        }
        let d = level(k, 1.01);
        let plug = left(k, [d, d], ALL, FULL);
        for (p, q) in [(&base, &plug), (&plug, &base)] {
            let done = unite(p, q, "apart");
            assert_eq!(done.body.lumps().count(), 2, "slope {k}: lumps");
            assert_eq!(done.body.faces().count(), 12, "slope {k}: faces");
            assert_eq!(x::removed_named(&done), 0, "slope {k}: named");
        }
    }
}

#[test]
fn a_leaning_gap_between_walls_that_end_apart_is_closed_where_they_face() {
    // the left block's depth and height, then the faces of the solid: a corner of either block
    // stands on the other's rim between its ends
    for (name, ys, zs, faces) in [
        ("narrow", [1.0, 4.0], FULL, 10),
        ("shifted", [2.0, 7.0], FULL, 10),
        ("short", ALL, [1.0, 2.0], 10),
        ("a step", ALL, [0.0, 2.0], 8),
        ("a corner", [1.0, 7.0], [0.0, 2.0], 11),
    ] {
        for (k, g) in [(1.0, 0.9), (1.0, 0.99), (0.2, 0.99)] {
            let d = level(k, g);
            let (deep, high) = (ys[1] - ys[0], zs[1] - zs[0]);
            let gap = (ys[1].min(5.0) - ys[0]) * high * d;
            // each block's outline, a trapezium
            let mean = |[lo, hi]: [f64; 2]| k * f64::midpoint(lo, hi);
            let solid = (FAR - mean(FULL)) * H * 5.0 + (FAR + mean(zs) - d) * high * deep + gap;
            closes(
                &right(k, ALL, FULL),
                &left(k, [d, d], ys, zs),
                faces,
                solid,
                gap,
                &format!("{name}, slope {k} gap {g}"),
            );
        }
    }
}

#[test]
fn a_shoulder_wider_than_the_resolution_stays_beside_a_closed_gap() {
    // 72 degrees from upright: the gap is under the resolution, and the strip of each wall past
    // the other's rim is 2.7 of it wide: closed between them, both strips faces of the solid
    // (the level faces above and below each stay two)
    let k = 3.0;
    let d = level(k, 0.9);
    let gap = 5.0 * H * d;
    let solid = 2.0 * FAR * H * 5.0;
    closes(
        &right(k, ALL, FULL),
        &left(k, [d, d], ALL, FULL),
        10,
        solid,
        gap,
        "a shoulder",
    );
}

#[test]
fn a_gap_of_exactly_the_resolution_leaves_no_edge_off_its_face() {
    // one wall's rim is left on the other, a rounding past the resolution from it: recorded
    let doc = Document::default();
    for (name, k, ys, zs) in [
        ("short", 1.05, ALL, [1.0, 2.0]),
        ("shifted", 1.8, [2.0, 7.0], FULL),
        ("a corner", 1.8, [1.0, 7.0], [0.0, 2.0]),
        ("a step", -1.0, ALL, [0.0, 2.0]),
        // read a rounding short of the resolution, so stated on the use alone (PF8515)
        ("short", 1.005, ALL, [1.0, 2.0]),
        ("short", 10.0, ALL, [1.0, 2.0]),
        ("a step", 10.0, ALL, [0.0, 2.0]),
        ("a corner", 10.0, [1.0, 7.0], [0.0, 2.0]),
    ] {
        let d = level(k, 1.0);
        let (a, b) = (right(k, ALL, FULL), left(k, [d, d], ys, zs));
        for (p, q) in [(&a, &b), (&b, &a)] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(p, q, BooleanOp::Union, &mut cx).unwrap();
            assert_eq!(done.body.lumps().count(), 1, "{name}: lumps");
            let found = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{name}: {:?}", found.list);
            assert!(found.undecided.is_empty(), "{name}: {:?}", found.undecided);
        }
    }
}

/// PF8515: a round plug shorter than its hole, the gap between the walls exactly the resolution: the
/// plug's rims stay on the hole's wall, a rounding past the resolution from it, and record it.
#[test]
fn a_round_plug_the_resolution_smaller_than_its_hole_leaves_no_rim_open() {
    const SIDE: f64 = 10.0;
    let doc = Document::default();
    let mm = Length::from_mm;
    let post = |r: f64, z: f64, tall: f64| {
        let on = Frame::new(Point3::new(0.0, 0.1, z), Vec3::Z, Vec3::X).unwrap();
        cylinder(&on, mm(r), mm(tall), &doc).unwrap().body
    };
    let on = Frame::new(Point3::new(-SIDE, -SIDE, 0.0), Vec3::Z, Vec3::X).unwrap();
    let plate = block(&on, [2.0 * SIDE, 2.0 * SIDE, H].map(mm), &doc)
        .unwrap()
        .body;
    for r in [1.0, 5.0] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let holed = boolean(&plate, &post(r, 0.0, H), BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        // the plug clear of both ends of the hole, then flush with its foot
        for (z, tall, faces) in [(1.0, 1.0, 10), (0.0, 2.0, 8)] {
            let small = r - zone();
            let solid = 4.0 * SIDE * SIDE * H - PI * r * r * (H - tall);
            let gap = PI * (r * r - small * small) * tall;
            let what = format!("radius {r} from {z}");
            closes(&holed, &post(small, z, tall), faces, solid, gap, &what);
        }
    }
}

#[test]
fn a_leaning_gap_that_widens_under_the_resolution_is_closed() {
    // walls of unequal slope: 0.5 of the resolution at the foot, 0.95 at the top
    let d = [level(1.0, 0.5), level(1.0, 0.95)];
    closes(
        &right(1.0, ALL, FULL),
        &left(1.0, d, ALL, FULL),
        6,
        2.0 * FAR * H * 5.0,
        5.0 * H * f64::midpoint(d[0], d[1]),
        "a wedge",
    );
}

#[test]
fn a_far_lump_is_untouched_by_a_closed_gap() {
    let doc = Document::default();
    let at = Frame::new(Point3::new(0.0, 50.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let cube = block(&at, [2.0; 3].map(Length::from_mm), &doc)
        .unwrap()
        .body;
    let base = unite(&right(1.0, ALL, FULL), &cube, "two lumps").body;
    let d = level(1.0, 0.9);
    let done = unite(&base, &left(1.0, [d, d], ALL, FULL), "beside a lump");
    assert_eq!(done.body.lumps().count(), 2);
    assert_eq!(done.body.faces().count(), 12);
    let off = volume(&done.body) - (2.0 * FAR * H * 5.0 + 8.0);
    assert!(off.abs() <= 1e-3 * 5.0 * H * d, "off by {off:e}");
    x::removal_recorded(&done, 5.0 * H * d * (1.0 - 1e-9), "beside a lump");
}
