// Written for solidcorex. Apache-2.0.
//! A pocket whose tool's top edge lies a hair under the plate's top face (PF2740). A plate
//! `[0, 10]^2 x [0, 5]` less a prism along y over `y` in `[3, 7]`: a 4 x 4 x 3 block whose
//! top runs from `t0` under the plate's top at `x = 3` to `t1` under it at `x = 7` (its
//! bottom tilted alike, so it holds 48), or a ridge, a triangle `(3, 2) (7, 2) (5, 5 - t)`
//! (`8 (3 - t)`). Everything is judged against closed forms; nothing is read from the pin.
//!
//! - The top within the zone of the plate's top everywhere: a film thinner than the
//!   resolution over the pocket, no wall; built as the pocket opened to the top, `16 (3 +
//!   mean t)` lost.
//! - An edge under the top by less than the zone with the faces beside it parting from the
//!   top past the zone: the wall between the edge and the top is thinner than the resolution
//!   between the outside and the pocket. It was closed into an edge of four fins (a body
//!   touching itself where the exact one is a manifold wall); now refused
//!   `ThinnerThanResolution` (PF506, docs/12 `sub-resolution-wall-pinched-to-four-fins`).
//! - The edge on the top (a wall of nothing): the body touching itself along it, an edge of
//!   four fins in radial order (`BO31b`).
//! - Every edge past the zone: the closed pocket, a manifold.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

const PLATE: f64 = 500.0;

fn prism(profile: &[[f64; 2]], frame: &Frame, span: [f64; 2], doc: Document) -> Brep {
    let segs = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(span[0]), Length::from_mm(span[1]));
    extrude(&region, frame, span, &doc).unwrap().body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plate less the prism of `profile` (`x`, `z`) over `y` in `[3, 7]`, held to the
/// contract under `contacts`.
fn pocket(profile: &[[f64; 2]], contacts: Contacts) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let plate = prism(
        &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
        &Frame::WORLD,
        [0.0, 5.0],
        doc,
    );
    // The profile's x along x and y along z, swept along -y from y = 7.
    let side = Frame::new(
        Point3::new(0.0, 7.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tool = prism(profile, &side, [0.0, 4.0], doc);
    let mut px = PlainCx::new();
    let cx = &mut px.cx(&doc);
    let body = boolean(&plate, &tool, BooleanOp::Subtract, cx)?.body;
    scx_check::contract(&body, cx, contacts).unwrap_or_else(|e| panic!("contract {e:?}"));
    Ok(body)
}

fn block([t0, t1]: [f64; 2]) -> Vec<[f64; 2]> {
    vec![
        [3.0, 2.0 - t0],
        [7.0, 2.0 - t1],
        [7.0, 5.0 - t1],
        [3.0, 5.0 - t0],
    ]
}

fn ridge(t: f64) -> Vec<[f64; 2]> {
    vec![[3.0, 2.0], [7.0, 2.0], [5.0, 5.0 - t]]
}

fn lost(b: &Brep) -> f64 {
    PLATE - volume(b)
}

fn thinner(got: &Result<Brep, BooleanError>) -> bool {
    matches!(
        got,
        Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution { .. }
        ))
    )
}

#[test]
fn an_edge_a_hair_under_the_top_with_its_faces_parting_past_the_zone_is_refused() {
    for t in [[5e-6, 1.5e-5], [2e-6, 3e-5], [9e-6, 1.1e-5], [5e-6, 4e-3]] {
        let got = pocket(&block(t), Contacts::Refused);
        assert!(thinner(&got), "{t:?}: {:?}", got.map(|b| b.faces().count()));
    }
    for t in [5e-6, 1e-7] {
        let got = pocket(&ridge(t), Contacts::Refused);
        assert!(thinner(&got), "{t}: {:?}", got.map(|b| b.faces().count()));
    }
}

#[test]
fn a_top_within_the_zone_everywhere_is_built_as_the_pocket_opened() {
    for t in [[5e-6, 5e-6], [2e-6, 8e-6], [-5e-6, 5e-6], [0.0, 0.0]] {
        let got = pocket(&block(t), Contacts::Refused).unwrap_or_else(|e| panic!("{t:?}: {e:?}"));
        let want = 16.0 * (3.0 + 0.5 * (t[0] + t[1]));
        let lost = lost(&got);
        assert!(
            (lost - want).abs() < 1e-9 * want,
            "{t:?}: lost {lost} against {want}"
        );
        assert_eq!(got.faces().count(), 11, "{t:?}");
    }
}

#[test]
fn a_ridge_on_the_top_touches_it_and_past_the_zone_is_closed() {
    let got = pocket(&ridge(0.0), Contacts::Radial).unwrap();
    assert!((lost(&got) - 24.0).abs() < 1e-9 * 24.0, "{}", lost(&got));
    for t in [2e-5, 1e-3] {
        let got = pocket(&ridge(t), Contacts::Refused).unwrap_or_else(|e| panic!("{t}: {e:?}"));
        let want = 8.0 * (3.0 - t);
        assert!(
            (lost(&got) - want).abs() < 1e-9 * want,
            "{t}: {}",
            lost(&got)
        );
    }
    for t in [[1.5e-5, 1.5e-5], [1.5e-5, 4e-3]] {
        let got = pocket(&block(t), Contacts::Refused).unwrap_or_else(|e| panic!("{t:?}: {e:?}"));
        assert!(
            (lost(&got) - 48.0).abs() < 1e-9 * 48.0,
            "{t:?}: {}",
            lost(&got)
        );
        assert_eq!(got.faces().count(), 12, "{t:?}");
    }
}

/// Where the film excuse between a coincident pair (PF2684) and the pinched corner (PF2740)
/// could both read one lying edge: a top within the zone everywhere still builds as the
/// pocket opened, and a top whose faces part past the zone is still refused, whichever rule
/// reads the edge. The excuse reads only an edge beside a face coincident with the one it lies
/// in, and the pinched corner only one that is not, so neither waives what the other refuses.
#[test]
fn the_film_excuse_and_the_pinched_corner_agree_on_a_top_a_hair_under() {
    for t in [[1e-7, 1e-7], [5e-6, 5e-6], [2e-6, 8e-6]] {
        let got = pocket(&block(t), Contacts::Refused).unwrap_or_else(|e| panic!("{t:?}: {e:?}"));
        let want = 16.0 * (3.0 + 0.5 * (t[0] + t[1]));
        assert!(
            (lost(&got) - want).abs() < 1e-9 * want,
            "{t:?}: {}",
            lost(&got)
        );
        assert_eq!(got.faces().count(), 11, "{t:?}");
    }
    for t in [[5e-6, 1.5e-5], [1e-7, 2e-5]] {
        let got = pocket(&block(t), Contacts::Refused);
        assert!(thinner(&got), "{t:?}: {:?}", got.map(|b| b.faces().count()));
    }
}

/// The plate less the prism of `profile` over `y` in `span`, held to the contract (a
/// manifold), with the bound the result records on its volume for what it left out
/// (`PF2783`, [`Brep::removed`]; 0 for nothing).
fn cut(profile: &[[f64; 2]], span: [f64; 2]) -> Result<(Brep, f64), BooleanError> {
    let doc = Document::default();
    let plate = prism(
        &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
        &Frame::WORLD,
        [0.0, 5.0],
        doc,
    );
    let side = Frame::new(
        Point3::new(0.0, span[1], 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tool = prism(profile, &side, [0.0, span[1] - span[0]], doc);
    let mut px = PlainCx::new();
    let cx = &mut px.cx(&doc);
    let done = boolean(&plate, &tool, BooleanOp::Subtract, cx)?;
    scx_check::contract(&done.body, cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
    let bound = done.body.removed().iter().map(|r| r.bound).sum();
    Ok((done.body, bound))
}

/// A slot through the plate's bottom under `x` in `[3, 7]`, its top `t0` under the plate's
/// top at `x = 3` and `t1` at `x = 7`.
fn through([t0, t1]: [f64; 2]) -> Vec<[f64; 2]> {
    vec![[3.0, -1.0], [7.0, -1.0], [7.0, 5.0 - t1], [3.0, 5.0 - t0]]
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// The film over a slot through the plate is the only bridge between its two halves. The
/// tilted top is read as a strip with the plate's top (`PF2751`) and the film between them
/// dropped; that splits the body (2 solids where the exact one is 1). Refused
/// `ThinnerThanResolution` under the 12-10 ruling's (c); built in two since Brett's 12-12
/// ruling (b) (PF3319): the halves apart, each valid, the film proved under the zone by its
/// corners and recorded with a bound covering the volume it took (`4 x 10` times the mean
/// thickness). Open at one end, the slot leaves the plate one piece around it and the film a
/// skin of it: built, the film recorded (`PF2783`) with a bound covering the volume it took.
#[test]
fn a_tilted_film_that_alone_joins_two_halves_is_gone_the_halves_apart() {
    for t in [[2e-6, 8e-6], [8e-6, 2e-6], [5e-6, 5.5e-6]] {
        let (apart, bound) =
            cut(&through(t), [-1.0, 11.0]).unwrap_or_else(|e| panic!("{t:?}: {e:?}"));
        assert_eq!(solids(&apart), 2, "{t:?}");
        // 4 x 12 x 5 opened through the plate's 10; the exact body keeps the film.
        let exact = 200.0 - 40.0 * 0.5 * (t[0] + t[1]);
        assert!(
            bound > 0.0 && (lost(&apart) - exact).abs() <= bound,
            "{t:?}: lost {}, bound {bound}",
            lost(&apart)
        );
        let (open, bound) =
            cut(&through(t), [3.0, 11.0]).unwrap_or_else(|e| panic!("{t:?}: {e:?}"));
        assert_eq!(solids(&open), 1, "{t:?}");
        // 4 x 7 x 5 opened; the exact body keeps the film, 28 x the mean thickness.
        let exact = 140.0 - 28.0 * 0.5 * (t[0] + t[1]);
        assert!(
            bound > 0.0 && (lost(&open) - exact).abs() <= bound,
            "{t:?}: lost {}, bound {bound}",
            lost(&open)
        );
    }
}

/// Clause (e): nothing past the resolution is removed: a top under the plate's by more than
/// the resolution at its far end is not built opened. (A top reaching exactly the resolution
/// there, 9e-6 to 1e-5, is still read as a strip and dropped: the boundary is `PF2788`'s to
/// settle.)
#[test]
fn a_tilted_top_past_the_resolution_is_not_dropped() {
    for t in [[9e-6, 1.0001e-5], [2e-6, 1.2e-5], [1e-5, 1.5e-5]] {
        let got = cut(&block(t), [3.0, 7.0]);
        assert!(got.is_err(), "{t:?}: {:?}", got.map(|(b, r)| (lost(&b), r)));
    }
}
