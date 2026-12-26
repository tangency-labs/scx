// Written for solidcorex. Apache-2.0.
//! PF8382: a cone in a conical hole of a block, a gap no wider than the resolution between the
//! walls. The gap is measured square to the walls, as between flat ones (`leaning_gap`); the rims
//! stand farther apart along the level faces, by up to `sqrt(2)` of the resolution where the strip
//! of wall between them is itself too thin to keep. The union closes the gap and names it; past
//! the resolution both bodies stay.
//!
//! The truth is closed-form: a frustum of radii `a`, `b` and height `h` is
//! `pi h (a^2 + a b + b^2) / 3`. The face counts are counted by hand.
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
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone};

use crate::x;

const FULL: [f64; 2] = [0.0, 1.0];
const R: f64 = 5.0;

/// The frustum about z between the heights `zs`, of radius `r + k z`, its seam turned by `turn`.
fn frustum(r: f64, k: f64, zs: [f64; 2], turn: f64) -> Brep {
    let at = Frame::new(
        Point3::new(0.0, 0.0, zs[0]),
        Vec3::Z,
        Vec3::new(turn.cos(), turn.sin(), 0.0),
    )
    .unwrap();
    let radii = zs.map(|z| Length::from_mm(r + k * z));
    let high = Length::from_mm(zs[1] - zs[0]);
    cone(&at, radii, high, &Document::default()).unwrap().body
}

fn frustum_volume(r: f64, k: f64, zs: [f64; 2]) -> f64 {
    let [a, b] = zs.map(|z| r + k * z);
    PI * (zs[1] - zs[0]) * (a * a + a * b + b * b) / 3.0
}

/// The block 40 x 40 x 1 at `at`.
fn slab(at: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    block(
        &at,
        [40.0, 40.0, 1.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The slab with the hole of radius `R + k z` through it.
fn holed(k: f64) -> Brep {
    let slab = slab([-20.0, -20.0, 0.0]);
    run(
        &slab,
        &frustum(R, k, FULL, 0.0),
        BooleanOp::Subtract,
        "the hole",
    )
    .body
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

/// `a op b`.
fn boolean_of(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> Done<NoItems> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{what}: {e:?}"))
}

/// `a op b`, clean under the contract, and with no fault under the Full check where the walls
/// ended as one. Two level faces in one plane a hair apart take that check most of a minute.
fn run(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> Done<NoItems> {
    let doc = Document::default();
    let done = boolean_of(a, b, op, what);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    if done.body.faces().count() <= 8 {
        let found = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    }
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
    done
}

/// How far apart along the level faces walls of slope `k` stand a gap `g` resolutions square.
fn level(k: f64, g: f64) -> f64 {
    g * Document::default().resolution().zone().mm() * (1.0 + k * k).sqrt()
}

/// Both orders close the gap of volume `gap` into one solid of `faces` faces and `solid` in
/// volume, named and recorded with a bound no smaller than it.
fn closes(a: &Brep, b: &Brep, faces: usize, solid: f64, gap: f64, what: &str) {
    for (p, q) in [(a, b), (b, a)] {
        let done = run(p, q, BooleanOp::Union, what);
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

/// The slab with the hole of slope `k` and the plug `d` smaller in radius over `zs`: closed, the
/// slab less what of the hole the plug leaves open.
fn plugged(k: f64, d: f64, zs: [f64; 2]) -> (f64, f64) {
    let left = frustum_volume(R, k, FULL) - frustum_volume(R, k, zs);
    let gap = frustum_volume(R, k, zs) - frustum_volume(R - d, k, zs);
    (1600.0 - left, gap)
}

#[test]
fn a_cone_gap_under_the_resolution_is_closed_and_one_past_it_stays() {
    // at 45 and 11 degrees, and narrowing upward: the first gap's rims are within the
    // resolution too, the second's not; the plug's seam in line with the hole's, and turned
    for (k, under) in [(1.0, [0.7, 0.9]), (0.2, [0.9, 0.99]), (-0.5, [0.8, 0.95])] {
        let base = holed(k);
        for (g, turn) in under.into_iter().flat_map(|g| [(g, 0.0), (g, 1.3)]) {
            let d = level(k, g);
            let (solid, gap) = plugged(k, d, FULL);
            let what = format!("slope {k} gap {g} turn {turn}");
            closes(&base, &frustum(R - d, k, FULL, turn), 6, solid, gap, &what);
        }
        let plug = frustum(R - level(k, 1.01), k, FULL, 0.0);
        for (p, q) in [(&base, &plug), (&plug, &base)] {
            let done = run(p, q, BooleanOp::Union, "apart");
            assert_eq!(done.body.lumps().count(), 2, "slope {k}: lumps");
            assert_eq!(done.body.faces().count(), 10, "slope {k}: faces");
            assert_eq!(x::removed_named(&done), 0, "slope {k}: named");
        }
    }
}

#[test]
fn a_cone_gap_beside_a_shorter_plug_is_closed_where_the_walls_face() {
    // a plug inside the hole's depth: both its flat ends and a strip of the hole's wall past
    // each; one from the foot halfway up: its top and one strip
    for (name, zs, faces) in [("short", [0.25, 0.75], 10), ("a step", [0.0, 0.5], 8)] {
        for (k, g) in [(1.0, 0.9), (0.2, 0.99)] {
            let d = level(k, g);
            let (solid, gap) = plugged(k, d, zs);
            let what = format!("{name}, slope {k} gap {g}");
            closes(
                &holed(k),
                &frustum(R - d, k, zs, 0.7),
                faces,
                solid,
                gap,
                &what,
            );
        }
    }
}

#[test]
fn a_cone_gap_that_widens_under_the_resolution_is_closed() {
    // walls of unequal slope: 0.5 of the resolution at the foot, 0.95 at the top
    let [foot, top] = [level(1.0, 0.5), level(1.0, 0.95)];
    let (r, k) = (R - foot, 1.0 - (top - foot));
    let gap = frustum_volume(R, 1.0, FULL) - frustum_volume(r, k, FULL);
    closes(
        &holed(1.0),
        &frustum(r, k, FULL, 0.0),
        6,
        1600.0,
        gap,
        "a wedge",
    );
}

#[test]
fn a_cone_shoulder_wider_than_the_resolution_stays_beside_a_closed_gap() {
    // 72 degrees from upright: the gap is under the resolution, and the strip of each wall past
    // the other's rim is 2.7 of it wide: both strips are faces of the solid, and the level
    // faces above and below each stay two
    let d = level(3.0, 0.9);
    let (_, gap) = plugged(3.0, d, FULL);
    let plug = frustum(R - d, 3.0, FULL, 0.0);
    closes(&holed(3.0), &plug, 10, 1600.0, gap, "a shoulder");
}

#[test]
fn a_far_lump_is_untouched_by_a_closed_cone_gap() {
    let base = run(
        &holed(1.0),
        &slab([-20.0, 50.0, 0.0]),
        BooleanOp::Union,
        "two lumps",
    )
    .body;
    let d = level(1.0, 0.9);
    let done = run(
        &base,
        &frustum(R - d, 1.0, FULL, 0.0),
        BooleanOp::Union,
        "beside a lump",
    );
    assert_eq!(done.body.lumps().count(), 2);
    assert_eq!(done.body.faces().count(), 12);
    let (solid, gap) = plugged(1.0, d, FULL);
    let off = volume(&done.body) - (solid + 1600.0);
    assert!(off.abs() <= 1e-3 * gap, "off by {off:e}");
    x::removal_recorded(&done, gap * (1.0 - 1e-9), "beside a lump");
}

#[test]
fn a_cone_wall_under_the_resolution_is_gone_and_its_cone_the_cut_one() {
    // a cone less one a gap inside it, and what the two share: at 45 degrees, and at 72 where
    // the strip of wall between the rims is past the resolution but both cones hold it
    for (k, g) in [(1.0, 0.9), (3.0, 0.5)] {
        let d = level(k, g);
        let gap = plugged(k, d, FULL).1;
        for turn in [0.0, 1.3] {
            let what = format!("slope {k} gap {g} turn {turn}");
            let (outer, inner) = (frustum(R, k, FULL, 0.0), frustum(R - d, k, FULL, turn));
            let wall = boolean_of(&outer, &inner, BooleanOp::Subtract, &what);
            x::gone(&wall, gap * (1.0 - 1e-9), &what);
            let none = boolean_of(&inner, &outer, BooleanOp::Subtract, &what);
            assert_eq!(none.body.faces().count(), 0, "{what}: inner less outer");
            for (p, q) in [(&outer, &inner), (&inner, &outer)] {
                let both = run(p, q, BooleanOp::Intersect, &what);
                assert_eq!(both.body.faces().count(), 3, "{what}: shared");
                let off = volume(&both.body) - frustum_volume(R - d, k, FULL);
                assert!(off.abs() <= gap * 1.001, "{what}: off by {off:e}");
            }
        }
    }
}
