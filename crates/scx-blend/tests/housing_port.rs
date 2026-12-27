// Written for solidcorex. Apache-2.0.
//! A port through the front of an open housing (issue 704, `vented_housing` of pull request 723),
//! and its two upright outside edges rounded or chamfered up to the wall's thickness.
//!
//! The housing is 40 x 24 x 16, its walls and floor 2 thick, 5280 in all. The port is 12 wide and
//! 6 high from `sill` up and goes 6 deep from the front, so it takes `12 * 2` a height from the
//! wall alone and `12 * 6` from the floor below `z = 2`. Each edge then loses its corner's
//! section, `r^2 (1 - pi / 4)` or `d^2 / 2`, over the port's height.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Scope, check};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const WALL: f64 = 2.0;

#[derive(Clone, Copy, Debug)]
enum Finish {
    Round(f64),
    Chamfer(f64),
}

impl Finish {
    /// The area of the section an edge of a right angle loses.
    fn section(self) -> f64 {
        match self {
            Self::Round(r) => r * r * (1.0 - PI / 4.0),
            Self::Chamfer(d) => d * d / 2.0,
        }
    }
}

fn block([x, y, z]: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    made::block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

/// The housing with its port from `sill` up.
fn housing(sill: f64) -> Brep {
    let tray = cut(
        &block([0.0; 3], [40.0, 24.0, 16.0]),
        &block([WALL; 3], [36.0, 20.0, 20.0]),
    );
    cut(&tray, &block([14.0, -1.0, sill], [12.0, 7.0, 6.0]))
}

/// What the port leaves of the housing, and its height within it.
fn left(sill: f64) -> (f64, f64) {
    let height = (16.0 - sill).min(6.0);
    let below = (WALL - sill).max(0.0);
    let taken = 12.0 * (6.0 * below + WALL * (height - below));
    (5280.0 - taken, height)
}

/// The upright edges at the front, `x` of 14 and 26, with `z` in them.
fn uprights(b: &Brep, z: f64) -> Vec<EdgeId> {
    [14.0, 26.0]
        .map(|x| {
            let at = Point3::new(x, 0.0, z);
            let mut on = b.edges().filter(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve, interval }
                    if (curve.point(interval.mid()) - at).length() < 1e-9)
            });
            let edge = on.next().unwrap().id();
            assert!(on.next().is_none(), "two edges at {at:?}");
            edge
        })
        .to_vec()
}

fn finished(b: &Brep, edges: Vec<EdgeId>, finish: Finish) -> Result<Brep, InsertError> {
    let (size, section) = match finish {
        Finish::Round(r) => (Size::Radius(Length::from_mm(r)), Section::Circle),
        Finish::Chamfer(d) => (
            Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            Section::Chord,
        ),
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(b, &[ask], &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

fn vol(b: &Brep) -> f64 {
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

/// `b` is one solid, clean at Full, of volume `want` and with `counts` faces, edges, vertices.
fn is(b: &Brep, want: f64, counts: [usize; 3], what: &str) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = check(b, &mut cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}: {found:?}"
    );
    let got = vol(b);
    assert!((got - want).abs() < 1e-8, "{what}: {got}, want {want}");
    assert_eq!(b.lumps().count(), 1, "{what}");
    let has = [b.faces().len(), b.edges().count(), b.vertices().count()];
    assert_eq!(has, counts, "{what}");
}

/// The port as its sill comes up out of the floor and its head goes out through the rim.
#[test]
fn a_port_cuts_the_floor_the_wall_or_the_rim_of_a_housing() {
    for (sill, counts) in [
        // the floor loses a strip 4 further in than the wall
        (1.0, [16, 42, 28]),
        // the port's bottom and the floor are one face
        (2.0, [14, 36, 24]),
        // a window
        (5.0, [15, 36, 24]),
        // its head is level with the rim: nothing is left over it
        (10.0, [14, 36, 24]),
        // a notch, lower than the port
        (12.0, [14, 36, 24]),
    ] {
        is(
            &housing(sill),
            left(sill).0,
            counts,
            &format!("sill {sill}"),
        );
    }
}

/// Below the wall's thickness a flat strip is left beside each round or chamfer; at the wall's
/// thickness they end at its inner face and the strips are gone; past it there is no such round.
#[test]
fn a_port_s_edges_are_finished_up_to_the_wall_s_thickness() {
    for (sill, finish, counts) in [
        (1.0, Finish::Round(1.0), [18, 48, 32]),
        (5.0, Finish::Round(1.0), [17, 42, 28]),
        (5.0, Finish::Round(2.0), [15, 36, 24]),
        (12.0, Finish::Chamfer(1.0), [16, 42, 28]),
        (12.0, Finish::Round(2.0), [14, 36, 24]),
    ] {
        let what = format!("sill {sill}, {finish:?}");
        let b = housing(sill);
        let (volume, height) = left(sill);
        let done = finished(&b, uprights(&b, sill + height / 2.0), finish).expect(&what);
        let want = volume - 2.0 * height * finish.section();
        is(&done, want, counts, &what);
    }
    let b = housing(5.0);
    let past = finished(&b, uprights(&b, 8.0), Finish::Round(2.5));
    assert!(
        matches!(past, Err(InsertError::TooLarge { .. })),
        "{past:?}"
    );
}

/// A fault of ours (row `PF10427`): with the sill within the floor, both edges finished by exactly
/// the wall's thickness are refused as too large, though the bodies exist. So it is in the
/// housing and in an angle bracket, foot 10 x 2 and upright 2 x 10, 40 long, with the same port
/// from 1 to 7. The volumes here are the right ones: whoever cures it asserts them of the bodies.
#[test]
fn a_port_into_the_floor_finished_by_the_wall_s_thickness_is_refused_pf10427() {
    let bracket = cut(
        &cut(
            &block([0.0; 3], [40.0, 10.0, 10.0]),
            &block([-1.0, WALL, WALL], [42.0, 20.0, 20.0]),
        ),
        &block([14.0, -1.0, 1.0], [12.0, 7.0, 6.0]),
    );
    is(&bracket, 1248.0, [13, 36, 24], "the bracket");
    let housing = housing(1.0);
    for (b, finish, right) in [
        (&bracket, Finish::Round(WALL), 1_237.699_111_843),
        (&bracket, Finish::Chamfer(WALL), 1224.0),
        (&housing, Finish::Round(WALL), 5_077.699_111_843),
        (&housing, Finish::Chamfer(WALL), 5064.0),
    ] {
        let by_hand = vol(b) - 2.0 * 6.0 * finish.section();
        assert!((by_hand - right).abs() < 1e-8, "{by_hand}, {right}");
        match finished(b, uprights(b, 4.0), finish) {
            Err(InsertError::TooLarge { .. }) => {}
            Err(other) => panic!("{finish:?}: refused otherwise, {other}"),
            Ok(done) => panic!(
                "{finish:?} builds, volume {}: assert it is {right} and take PF10427 off",
                vol(&done)
            ),
        }
    }
}
