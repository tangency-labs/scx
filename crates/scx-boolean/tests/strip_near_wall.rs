// Written for solidcorex. Apache-2.0.
//! PF11324: a drafted block whose side stops a hair past a wall of the other body, that body with
//! another wall close behind. The side's strip past the wall was classified by a point 2e-3 mm off
//! it, beyond a second wall nearer than that. Volumes by hand.

#![allow(clippy::unwrap_used, clippy::panic, missing_docs)]

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

/// How far the drafted side stops past the wall.
const PAST: f64 = 5e-6;
/// The second wall's distances from the first: under the 2e-3 that was read, and one over it.
const WALLS: [f64; 6] = [2e-5, 5e-5, 1e-4, 1e-3, 1.9e-3, 3e-3];

/// The section `points` (x, then z), extruded over `y`.
fn prism(points: &[[f64; 2]], y: [f64; 2]) -> Brep {
    let doc = Document::default();
    let q = |&[x, z]: &[f64; 2]| Point2::new(x, z);
    let next = points.iter().cycle().skip(1);
    let sides = (points.iter().zip(next))
        .map(|(a, b)| Segment::line(q(a), q(b)))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(-y[1]), Length::from_mm(-y[0]));
    extrude(&region, &f, span, &doc).unwrap().body
}

/// The 6 mm block over z = 2 to 8 whose side at `foot` leans to `top` over the wall x = 0.
fn drafted(foot: f64, top: f64) -> Brep {
    let points = [[-5.0, 2.0], [foot, 2.0], [top, 8.0], [-5.0, 8.0]];
    prism(&points, [2.0, 8.0])
}

/// A plate `d` thick, its front the wall x = 0.
fn plate(d: f64) -> Brep {
    let points = [[-d, 0.0], [0.0, 0.0], [0.0, 10.0], [-d, 10.0]];
    prism(&points, [0.0, 10.0])
}

/// A block with a slot `d` wide from the wall x = 0 on, down to z = 1.
fn slotted(d: f64) -> Brep {
    let points = [
        [-6.0, 0.0],
        [5.0, 0.0],
        [5.0, 10.0],
        [d, 10.0],
        [d, 1.0],
        [0.0, 1.0],
        [0.0, 10.0],
        [-6.0, 10.0],
    ];
    prism(&points, [0.0, 10.0])
}

type Made = Result<(Brep, bool), BooleanError>;

/// `a op b`, and whether a feature was named as removed.
fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Made {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    let named =
        (done.report.warnings.iter()).any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }));
    Ok((done.body, named))
}

fn holds(body: &Brep, want: f64, at: &str) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{at}: {:?} {:?}",
        found.list,
        found.undecided
    );
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let got = scx_mass::volume(
        body,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (got - want).abs() <= 1e-8 + 1e-9 * want,
        "{at}: {got} for {want}"
    );
}

/// Every operation of `a` and `b`, of the volumes `va`, `vb` and `both` in common.
fn all(a: &Brep, b: &Brep, [va, vb, both]: [f64; 3], at: &str) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (name, x, y, op, want) in [
            ("a + b", a, b, BooleanOp::Union, va + vb - both),
            ("a - b", a, b, BooleanOp::Subtract, va - both),
            ("b - a", b, a, BooleanOp::Subtract, vb - both),
            ("a * b", a, b, BooleanOp::Intersect, both),
        ] {
            let at = format!("{at}, {name}, {proofs:?}");
            let (body, _) = run(x, y, op, proofs).unwrap_or_else(|e| panic!("{at}: {e:?}"));
            holds(&body, want, &at);
        }
    }
}

/// The block's side past the wall, a wedge `past` wide at its end, 6 mm along y, its foot 1 mm off.
fn wedge(past: f64) -> f64 {
    6.0 * 3.0 * past * past / (1.0 + past)
}

#[test]
fn a_block_drafted_into_a_plate_keeps_its_side_however_thin_the_plate() {
    for d in WALLS {
        let a = drafted(1.0, -PAST);
        let both = 36.0 * d - wedge(PAST);
        let va = 6.0 * (30.0 + 3.0 * (1.0 - PAST));
        all(
            &a,
            &plate(d),
            [va, 100.0 * d, both],
            &format!("plate {d:e}"),
        );
    }
}

#[test]
fn a_block_drafted_into_a_slot_keeps_its_side_however_narrow_the_slot() {
    for d in WALLS {
        let a = drafted(-1.0, PAST);
        let va = 6.0 * (30.0 + 3.0 * (PAST - 1.0));
        let vb = 10.0 * (110.0 - 9.0 * d);
        let b = slotted(d);
        all(&a, &b, [va, vb, va - wedge(PAST)], &format!("slot {d:e}"));
    }
}

/// The block less the slotted one is the wedge between the two walls alone: gone where it is thinner
/// than the resolution, and named; kept where it is not. One 1e-5 wide at its end, across the wall, is
/// thinner square to its own side.
#[test]
fn a_wedge_left_alone_goes_only_under_the_resolution_and_is_named() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for past in [PAST, 1e-5] {
            let a = drafted(-1.0, past);
            let (body, named) = run(&a, &slotted(1e-3), BooleanOp::Subtract, proofs).unwrap();
            assert_eq!(
                (body.faces().len(), named),
                (0, true),
                "{past:e} {proofs:?}"
            );
        }
        let a = drafted(-1.0, 1.5e-5);
        let (body, named) = run(&a, &slotted(1e-3), BooleanOp::Subtract, proofs).unwrap();
        assert!(!named, "{proofs:?}");
        holds(&body, wedge(1.5e-5), &format!("{proofs:?}"));
    }
}

/// A plate that cannot be established to be the resolution thick past the block's top edge (at 1.5e-5 less
/// 5e-6 it is that exactly, which rounding leaves open): the cut would leave it folded to an edge there,
/// front to back, or the block's two parts nearer than the plate is thick. Refused, naming the strip's two
/// faces.
#[test]
fn a_plate_that_would_be_folded_or_narrowed_at_the_strips_edge_is_refused() {
    let mut other = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for d in [1.1e-5, 1.5e-5] {
            let (a, b) = (drafted(1.0, -PAST), plate(d));
            // The same cut where the block stops the resolution past the wall.
            let far = drafted(1.0, -1e-5);
            for (name, x, y) in [("a - b", &a, &b), ("b - a", &b, &a), ("b - far", &b, &far)] {
                let got = run(x, y, BooleanOp::Subtract, proofs).map(|(b, _)| b.faces().len());
                if !matches!(
                    got,
                    Err(BooleanError::Refused(
                        BooleanRefusal::ThinnerThanResolution { .. }
                    ))
                ) {
                    other.push(format!("{name} {d:e} {proofs:?}: {got:?}"));
                }
            }
        }
    }
    assert!(other.is_empty(), "{other:#?}");
}

/// What the block and such a plate have in common ends at the edge between the block's leaning side
/// and the plate's back, which are no fold: built, front and back as they stand.
#[test]
fn the_common_part_of_a_plate_as_thin_at_the_strips_edge_is_built() {
    for past in [PAST, 1e-5] {
        for d in [1.1e-5, 1.5e-5, 2e-5] {
            let (a, b) = (drafted(1.0, -past), plate(d));
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let at = format!("{past:e}, plate {d:e}, {proofs:?}");
                let (body, _) = run(&a, &b, BooleanOp::Intersect, proofs)
                    .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                holds(&body, 36.0 * d - wedge(past), &at);
            }
        }
    }
}
