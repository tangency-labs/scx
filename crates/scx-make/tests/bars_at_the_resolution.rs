// Written for solidcorex. Apache-2.0.
//! Two bars laid across each other, the upper one sunk into the lower by the resolution and a little:
//! `contact`, the interference of two solids, the stitch of their loose skins and the Full check of the
//! two in one body answer alike (issue 3991). No corner of either bar is in the other.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::{Interiors, contact};
use scx_boolean::{
    BooleanError, BooleanOp, BooleanUnsupported, Interference, InterferenceUnsupported, boolean,
    interference,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, RegionId};
use scx_check::{Finding, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{SolidFault, StitchError, StitchRefusal, Want, stitch};
use scx_surface::Aim;

/// The resolution of the default document, in mm.
const ZONE: f64 = 1e-5;

fn doc() -> Document {
    Document::default()
}

fn boxed(o: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::from_array(o), Vec3::Z, Vec3::X).unwrap();
    scx_make::block(
        &f,
        size.map(Length::from_mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// `body` with no material in it: its skins, closed sheets.
fn emptied(body: &Brep) -> Brep {
    let within: Vec<RegionId> = body
        .regions()
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id)
        .collect();
    let mut d = body.edit();
    for r in within {
        d.region_mut(r).unwrap().solid = false;
    }
    d.finish(&doc()).unwrap().0
}

/// What each is to say of two bodies.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Told {
    /// They only touch.
    Touch,
    /// They are in each other.
    Within,
}

/// Asks all four of `a` and `b`, in both orders and both modes, and holds each to `told`.
fn ask(what: &str, a: &Brep, b: &Brep, planes: bool, told: Told) {
    for (x, y) in [(a, b), (b, a)] {
        let mut budget = Budget::new(5_000_000);
        let c = contact(x, y, Aim::Against(1e-9), &mut budget, &Stop::new());
        let insides = c.unwrap().interiors;
        match (told, planes) {
            (Told::Touch, _) => assert_eq!(insides, Interiors::Disjoint, "{what}"),
            (Told::Within, true) => assert_eq!(insides, Interiors::Overlap, "{what}"),
            // of nets the search may leave it open
            (Told::Within, false) => assert_ne!(insides, Interiors::Disjoint, "{what}"),
        }
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let (d, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let shared = interference(x, y, &mut cx);
            match (told, planes) {
                (Told::Touch, true) => {
                    assert!(
                        matches!(shared, Ok(Interference::Touch { .. })),
                        "{what}: {shared:?}"
                    );
                }
                // how two nets a hair apart lie on each other is not settled, on main too
                (Told::Touch, false) => {
                    assert!(unsettled(&shared), "{what}: {shared:?}");
                }
                (Told::Within, _) => {
                    assert!(
                        matches!(shared, Ok(Interference::Overlap { .. })),
                        "{what}: {shared:?}"
                    );
                }
            }
            let got = stitch(&[&emptied(x), &emptied(y)], Want::Solid, &mut cx);
            if told == Told::Within {
                let e = got.err().unwrap_or_else(|| panic!("{what}: stitched"));
                assert!(
                    matches!(
                        e,
                        StitchError::Refused(StitchRefusal::NotSolid {
                            why: SolidFault::Crossing,
                            ..
                        })
                    ),
                    "{what}: {e:?}"
                );
                continue;
            }
            let body = got.unwrap_or_else(|e| panic!("{what}: {e:?}")).done.body;
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2, "{what}");
            let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full);
            for f in found.unwrap().list {
                // two solids that touch in one body are told of, and so are two faces that lie on
                // each other, by how wide they do; none is told of for how deep one is in the other
                let deep = matches!(&f, Finding::FacesCross { depth, .. } if depth.lower() < 1.0);
                assert!(!deep, "{what}: {f:?}");
            }
        }
    }
}

fn unsettled(got: &Result<Interference, BooleanError>) -> bool {
    matches!(
        got,
        Err(BooleanError::Unsupported(BooleanUnsupported::Interference(
            InterferenceUnsupported::Unsettled { .. }
        )))
    )
}

/// Bars laid across each other, and a box standing inside the top of another, `foot` the height of the
/// upper one's underside and `z` that of the lower one's, 10 high. Every face in the overlap reaches
/// as far out as the two bodies do or nearly, so the Full check's reach is theirs.
fn pairs(z: f64, foot: f64) -> [(&'static str, [Brep; 2]); 2] {
    [
        (
            "bars",
            [
                boxed([0.0, -5.0, z], [20.0, 10.0, 10.0]),
                boxed([5.0, -10.0, foot], [10.0, 20.0, 10.0]),
            ],
        ),
        (
            "inside",
            [
                boxed([0.0, 0.0, z], [20.0, 20.0, 10.0]),
                boxed([5.0, 5.0, foot], [10.0; 3]),
            ],
        ),
    ]
}

/// Sunk by the resolution to within the rounding of their coordinates, two bodies only touch; sunk by
/// more, they are in each other, by however little: at the origin and 4 m out.
fn told_alike(z: f64) {
    let net = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let reach = rounding_of_copies(z + 20.0).mm();
    let past = |share: f64| ZONE + share * reach;
    let rows = [
        (0.5 * ZONE, Told::Touch, true),
        (0.99999 * ZONE, Told::Touch, true),
        (ZONE, Told::Touch, true),
        (past(0.4), Told::Touch, true),
        // a net's hull is rounded by more than the tenth left here
        (past(0.9), Told::Touch, false),
        (past(1.1), Told::Within, true),
        (1.00005 * ZONE, Told::Within, true),
        (1.000_099 * ZONE, Told::Within, true),
        (1.00011 * ZONE, Told::Within, true),
        (1.5 * ZONE, Told::Within, true),
        (2.0 * ZONE, Told::Within, true),
    ];
    for (sunk, told, nets) in rows {
        for (shape, [a, b]) in pairs(z, z + 10.0 - sunk) {
            let what = format!("{shape} {z} out, sunk {sunk:e}");
            ask(&format!("{what}, planes"), &a, &b, true, told);
            if nets {
                ask(&format!("{what}, first net"), &net(&a), &b, false, told);
                ask(&format!("{what}, second net"), &a, &net(&b), false, told);
                ask(&format!("{what}, nets"), &net(&a), &net(&b), false, told);
            }
        }
    }
}

#[test]
fn bars_at_the_resolution_are_told_alike() {
    told_alike(0.0);
}

#[test]
fn bars_at_the_resolution_are_told_alike_far_out() {
    told_alike(4000.0);
}

/// How far out the rest of a body reaches lends its faces nothing: with an arm 2 m long out of the
/// lower bar's end, bars sunk by the resolution touch, and by a ten millionth of it more do not,
/// though the rounding of the arm's own coordinates is greater than that.
#[test]
fn an_arm_far_out_lends_no_rounding() {
    let over = 1e-7 * ZONE;
    assert!(rounding_of_copies(20.0).mm() < over && over < rounding_of_copies(2000.0).mm());
    for (sunk, told) in [
        (ZONE, Interiors::Disjoint),
        (ZONE + over, Interiors::Overlap),
    ] {
        let [(_, [bar, upper]), _] = pairs(0.0, 10.0 - sunk);
        let arm = boxed([15.0, -1.0, 4.0], [1985.0, 2.0, 2.0]);
        let mut plain = PlainCx::new();
        let lower = boolean(&bar, &arm, BooleanOp::Union, &mut plain.cx(&doc()));
        let lower = lower.unwrap().body;
        for (x, y) in [(&lower, &upper), (&upper, &lower)] {
            let mut budget = Budget::new(5_000_000);
            let c = contact(x, y, Aim::Against(1e-9), &mut budget, &Stop::new());
            assert_eq!(c.unwrap().interiors, told, "sunk {sunk:e}");
        }
    }
}
