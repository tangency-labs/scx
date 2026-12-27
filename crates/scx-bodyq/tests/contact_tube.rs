// Written for solidcorex. Apache-2.0.
//! Two linked rings, the tube of one through the hole of the other: every point of the nearest
//! set is as near as every other, along a whole circle. Cells close such a gap only once each is
//! as small as the circle's curvature allows, all the way round: a million units left the
//! bracket open at every gap asked here. A ring torus is the points at its minor radius from its
//! spine circle, so the gap is the least distance between the spines less the radii, which
//! closes in a few pairs once the spines' distance is worked out (`contact/tube.rs`). Each bracket is judged by the closed form, in four
//! frames and at two sizes.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{ContactError, Interiors, contact, faces_contact};
use scx_brep::{Brep, Document, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Short};
use scx_testkit::bodies::made::torus;

/// The rings' major radius and the first ring's minor radius, at size 1.
const MAJOR: f64 = 30.0;
const MINOR: f64 = 8.0;

/// The work a search may take here.
const WORK: u64 = 5_000;

/// The most a split of a circle is charged: 65,536 arcs, 64 a unit.
const SPLIT: u64 = 1_024;

/// The world frame and three turned and moved ones, the last far out.
fn frames(size: f64) -> [Frame; 4] {
    let f = |o: [f64; 3], z: Vec3, x: Vec3| {
        Frame::new(Point3::from(o.map(|c| c * size)), z, x).unwrap()
    };
    [
        Frame::WORLD,
        f([13.0, -7.0, 21.0], Vec3::X, Vec3::Y),
        f(
            [-40.0, 25.0, 8.0],
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(3.0, 0.0, -1.0),
        ),
        f(
            [1000.0, -2000.0, 500.0],
            Vec3::new(-0.3, 0.8, 0.45),
            Vec3::new(0.9, 0.2, 0.1),
        ),
    ]
}

fn ring(at: &Frame, major: f64, minor: f64) -> Brep {
    let mm = Length::from_mm;
    torus(at, mm(major), mm(minor), &Document::default())
        .unwrap()
        .body
}

/// A ring about `at`'s `z`, and one about its `y` through the first's tube at `x`, whose tube
/// passes through the first's hole `gap` from it: each point of the second's spine is the
/// first's major radius from the first's spine, so the gap is that less the two minor radii.
fn linked(at: &Frame, size: f64, gap: f64) -> (Brep, Brep) {
    let (major, minor) = (MAJOR * size, MINOR * size);
    let other = major - minor - gap;
    let o = at.origin() + at.x().as_vec() * major;
    let turned = Frame::new(o, at.y().as_vec(), at.x().as_vec()).unwrap();
    (ring(at, major, minor), ring(&turned, major, other))
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(Face::id).collect()
}

/// The aim: a millionth of a millimetre, and at size 1000 the resolution.
fn aim(size: f64) -> Aim {
    Aim::Width(if size > 1.0 { 1e-5 } else { 1e-6 })
}

/// The boundaries' gap to [`aim`], within [`WORK`] units; the bracket holds `want` to rounding.
/// Returns the units taken.
fn ask(a: &Brep, b: &Brep, want: f64, size: f64, what: &str) -> u64 {
    let mut spent = Budget::new(WORK);
    let aim = aim(size);
    let gap = faces_contact(a, &faces(a), b, &faces(b), aim, &mut spent, &Stop::new())
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .gap;
    // the far frame's coordinates are some millions of times the size
    let slack = 1e-9 * size;
    assert!(
        gap.lower() <= want + slack && want - slack <= gap.upper(),
        "{what}: {want} not in {gap:?}"
    );
    spent.used()
}

/// [`ask`] by [`contact`], which also proves the interiors apart. Returns the units taken.
fn apart(a: &Brep, b: &Brep, want: f64, size: f64, what: &str) -> u64 {
    let mut spent = Budget::new(WORK);
    let c = contact(a, b, aim(size), &mut spent, &Stop::new())
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let (gap, slack) = (c.closest.gap, 1e-9 * size);
    assert!(
        gap.lower() <= want + slack && want - slack <= gap.upper(),
        "{what}: {want} not in {gap:?}"
    );
    assert_eq!(c.interiors, Interiors::Disjoint, "{what}");
    spent.used()
}

/// Two linked rings come as near as their spines less their tubes, down to the resolution, at
/// size 1 and 1000 and in each frame.
#[test]
fn linked_rings_close_on_their_spines() {
    for size in [1.0_f64, 1000.0] {
        for gap in [14.0, 0.1, 1e-5] {
            for (i, at) in frames(size).iter().enumerate() {
                let (a, b) = linked(at, size, gap);
                let what = format!("size {size}, gap {gap}, frame {i}");
                let units = ask(&a, &b, gap, size, &what);
                assert!(units <= SPLIT + 10, "{what}: {units} units");
            }
        }
    }
}

/// The rings are proved apart as well, for gaps above the resolution (at it, the interiors
/// test has the work, not the boundaries' search).
#[test]
fn linked_rings_are_apart() {
    for size in [1.0_f64, 1000.0] {
        for gap in [14.0, 0.1] {
            for (i, at) in frames(size).iter().enumerate() {
                let what = format!("size {size}, gap {gap}, frame {i}");
                let (a, b) = linked(at, size, gap);
                let units = apart(&a, &b, gap, size, &what);
                assert!(units <= SPLIT + 100, "{what}: {units} units");
            }
        }
    }
}

/// A search cut short while its first pairs are still being queued has proved nothing: from 0, with no upper end and
/// no witness, whether the budget or the stop ends it.
#[test]
fn a_search_cut_in_its_first_split_has_proved_nothing() {
    let (a, b) = linked(&Frame::WORLD, 1.0, 14.0);
    let stopped = Stop::new();
    stopped.set();
    for (units, stop, by_stop) in [(3, Stop::new(), false), (WORK, stopped, true)] {
        let mut spent = Budget::new(units);
        let got = faces_contact(&a, &faces(&a), &b, &faces(&b), aim(1.0), &mut spent, &stop);
        let Err(ContactError::Short { reached, why }) = got else {
            panic!("{units}: {got:?}")
        };
        assert_eq!(reached.gap.lower(), 0.0);
        assert_eq!(reached.gap.upper(), f64::INFINITY);
        assert!(reached.witness.is_none());
        assert_eq!(matches!(why, Short::Stopped), by_stop, "{why:?}");
    }
}
