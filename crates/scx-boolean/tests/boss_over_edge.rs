// Written for solidcorex. Apache-2.0.
//! A boss over a block's edge by the contact tolerance (PF612, the pin's #22787): the boss
//! r 2.4, 4.8 high, its seam 0.6131 rad off +X, stands on the top of a 60 x 40 x 25 block
//! with its axis at x = 27.6 + `over`, so its foot circle passes the +X side's plane by
//! `over`. The one contact rule (`scx_num::tol::within_contact_tol`) reads an overhang of
//! exactly the tolerance (1e-5) as a touch: the foot touches the side at one vertex and no
//! face lies under the overhang. Past the tolerance, and while the sliver's arc stays within
//! the coincidence of the side's edge (the edges' reaches summed, 2e-5), the sliver is no face
//! at the document's resolution: the Boolean drops it as a lens and keeps the side's straight
//! edge, its accuracy raised to its certified gap from the boss's cylinder (PF2254), as the pin
//! keeps it (8 faces, 18 edges, its edge tolerance 2.002e-5 at 1.001e-5). Farther off, the
//! union is the exact sliver: the boss's underside past the side is a face of its own.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

fn turned(o: [f64; 3], turn: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap()
}

fn union_over(over: f64) -> Brep {
    union_done(over).body
}

fn union_done(over: f64) -> Done<NoItems> {
    let doc = Document::default();
    let b = block(
        &turned([-30.0, -20.0, 0.0], 0.0),
        [60.0, 40.0, 25.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let c = cylinder(
        &turned([27.6 + over, 0.0, 25.0], 0.6131),
        Length::from_mm(2.4),
        Length::from_mm(4.8),
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&b, &c, BooleanOp::Union, &mut cx).unwrap()
}

/// Holds `body` to the full check and the contract.
fn passes(body: &Brep, label: &str) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{label}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{label}: {:?}", found.undecided);
    scx_check::contract(body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{label}: contract {e:?}"));
}

/// The faces on a plane facing down at the block's top (z = 25): the boss's underside past
/// the side.
fn undersides(body: &Brep) -> usize {
    body.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                n.z < -0.5 && (p.frame().origin().z - 25.0).abs() < 1e-9
            }
            _ => false,
        })
        .count()
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_boss_over_the_edge_by_the_contact_tolerance_touches_it() {
    let body = union_over(1e-5);
    assert_eq!(undersides(&body), 0);
    assert_eq!(body.faces().count(), 8);
    let want = 60.0 * 40.0 * 25.0 + PI * 2.4 * 2.4 * 4.8;
    assert!((volume(&body) - want).abs() <= 1e-6, "{}", volume(&body));
}

/// Past the contact tolerance but within the coincidence the sliver is a lens: dropped, with
/// the side's straight edge kept between the foot's two crossings, its accuracy raised to its
/// gap from the cylinder (the sagitta `over`, to the gap search's width) and no more. The
/// body is the pin's (8 faces, 18 edges) and passes the full check.
#[test]
fn a_boss_over_the_edge_within_the_coincidence_drops_its_sliver() {
    let want = 60.0 * 40.0 * 25.0 + PI * 2.4 * 2.4 * 4.8;
    for over in [1.001e-5, 1.5e-5, 1.9e-5] {
        let done = union_done(over);
        let body = &done.body;
        assert_eq!(undersides(body), 0, "over {over:e}");
        assert_eq!(body.faces().count(), 8, "over {over:e}");
        assert_eq!(body.edges().count(), 18, "over {over:e}");
        let dropped: Vec<_> = done
            .report
            .warnings
            .iter()
            .filter_map(|w| match w.kind {
                WarningKind::LensDropped { kept, .. } => Some(kept),
                _ => None,
            })
            .collect();
        let [kept] = dropped.as_slice() else {
            panic!("over {over:e}: {:?}", done.report.warnings);
        };
        let raise = done
            .report
            .raised
            .iter()
            .find(|r| r.entity == Entity::Edge(*kept))
            .unwrap();
        let after = raise.after.length().mm();
        assert!(
            after >= over && after <= over * (1.0 + 1.0 / 64.0) + 1e-12,
            "over {over:e}: raised to {after:e}"
        );
        assert!((volume(body) - want).abs() <= 1e-6, "over {over:e}");
        passes(body, &format!("over {over:e}"));
    }
}

/// Past the coincidence the sliver is a face of the exact geometry and stays, clean under the
/// full check (the pin's 9 faces at 5e-5 and 1e-4).
#[test]
fn a_boss_over_the_edge_past_the_coincidence_keeps_its_sliver() {
    for over in [5e-5, 1e-4] {
        let done = union_done(over);
        assert_eq!(undersides(&done.body), 1, "over {over:e}");
        assert_eq!(done.body.faces().count(), 9, "over {over:e}");
        assert!(
            !done
                .report
                .warnings
                .iter()
                .any(|w| matches!(w.kind, WarningKind::LensDropped { .. })),
            "over {over:e}"
        );
        passes(&done.body, &format!("over {over:e}"));
    }
}

#[test]
fn every_overhang_within_the_contact_tolerance_touches() {
    for over in [1e-6, 5e-6, 9.9e-6, 9.999_999e-6] {
        let body = union_over(over);
        assert_eq!(undersides(&body), 0, "over {over:e}");
        assert_eq!(body.faces().count(), 8, "over {over:e}");
    }
}
