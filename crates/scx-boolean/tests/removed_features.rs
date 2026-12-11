// Written for solidcorex. Apache-2.0.
//! Features thinner than the resolution that a Boolean leaves out are named and recorded
//! (PF2783; the 12-10 sub-resolution ruling (a), (d)): each face left out carries a
//! [`WarningKind::FeatureRemoved`] warning, and the result records the feature's area and the
//! bound `area x resolution` it puts on the volume ([`Brep::removed`]). Every volume is judged
//! against a closed form, never the pin.
//!
//! - Two blocks a hair apart, united: the gap between them is closed (`Closed`), the result
//!   one block; its volume stands off the exact two blocks' by the gap's volume, within the
//!   bound. Overlapping by a hair, or apart past the resolution, nothing is left out.
//! - A block less a smaller block whose top lies a hair under the block's top (`PF1647`): the
//!   film over the tool is opened (`Opened`), the pocket open at the top.
//! - A plate less a block whose top is tilted a hair under the plate's top, within the zone
//!   everywhere (`PF2740`'s film): opened too.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, block, extrude};

fn at(c: [f64; 3]) -> Frame {
    Frame::new(Point3::new(c[0], c[1], c[2]), Vec3::Z, Vec3::X).unwrap()
}

fn boxed(c: [f64; 3], size: [f64; 3]) -> Brep {
    block(&at(c), size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `a op b`, held to the contract.
fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Done<NoItems> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    done
}

/// The faces named left out, each with how.
fn named(done: &Done<NoItems>) -> Vec<Removal> {
    done.report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::FeatureRemoved { how } => Some(how),
            _ => None,
        })
        .collect()
}

/// The one feature recorded, of `how`, over an area within rounding of `area`; its bound
/// covers how far `volume` stands from `exact`.
fn one(done: &Done<NoItems>, how: Removal, area: f64, volume: f64, exact: f64, tag: &str) {
    let zone = Document::default().resolution().zone().mm();
    let [r] = done.body.removed() else {
        panic!("{tag}: removed {:?}", done.body.removed());
    };
    assert_eq!(r.how, how, "{tag}");
    assert!(
        r.area >= area && r.area <= area * (1.0 + 1e-9),
        "{tag}: area {} against {area}",
        r.area
    );
    assert!((r.bound - r.area * zone).abs() <= 1e-15 * r.bound, "{tag}");
    assert!(
        (volume - exact).abs() <= r.bound,
        "{tag}: volume {volume} against {exact}, bound {}",
        r.bound
    );
    let names = named(done);
    assert!(
        !names.is_empty() && names.iter().all(|&h| h == how),
        "{tag}: {names:?}"
    );
}

#[test]
fn blocks_a_hair_apart_united_close_the_gap_and_record_it() {
    for g in [1e-6, 5e-6] {
        let a = boxed([0.0; 3], [5.0; 3]);
        let b = boxed([5.0 + g, 0.0, 0.0], [5.0; 3]);
        let done = run(&a, &b, BooleanOp::Union);
        let v = volume(&done.body);
        assert_eq!(done.body.faces().count(), 6, "{g}");
        one(&done, Removal::Closed, 25.0, v, 250.0, &format!("gap {g}"));
        // Moved by 2 in y, the faces share a 5 x 3 patch.
        let c = boxed([5.0 + g, 2.0, 0.0], [5.0; 3]);
        let done = run(&a, &c, BooleanOp::Union);
        let v = volume(&done.body);
        one(
            &done,
            Removal::Closed,
            15.0,
            v,
            250.0,
            &format!("offset gap {g}"),
        );
    }
}

#[test]
fn blocks_overlapping_or_apart_past_the_resolution_leave_nothing_out() {
    for g in [-1e-6, 2e-5] {
        let a = boxed([0.0; 3], [5.0; 3]);
        let b = boxed([5.0 + g, 0.0, 0.0], [5.0; 3]);
        let done = run(&a, &b, BooleanOp::Union);
        assert!(
            done.body.removed().is_empty(),
            "{g}: {:?}",
            done.body.removed()
        );
        assert!(named(&done).is_empty(), "{g}");
    }
}

#[test]
fn a_tool_top_a_hair_under_the_blocks_opens_the_film_and_records_it() {
    let (outer, w, depth) = (10.0, 4.0, 5.0);
    let a = boxed([0.0; 3], [outer; 3]);
    for gap in [-2e-10, -1e-9, -5e-6] {
        let (lo, hi) = (outer - depth, outer + gap);
        let b = boxed([3.0, 3.0, lo], [w, w, hi - lo]);
        let done = run(&a, &b, BooleanOp::Subtract);
        let v = volume(&done.body);
        let exact = outer.powi(3) - w * w * (hi - lo);
        one(
            &done,
            Removal::Opened,
            w * w,
            v,
            exact,
            &format!("gap {gap}"),
        );
    }
    // A top a hair above crosses the block's: no film.
    let b = boxed([3.0, 3.0, outer - depth], [w, w, depth + 2e-10]);
    let done = run(&a, &b, BooleanOp::Subtract);
    assert!(done.body.removed().is_empty(), "{:?}", done.body.removed());
}

fn prism(profile: &[[f64; 2]], frame: &Frame, span: [f64; 2]) -> Brep {
    let doc = Document::default();
    let segs = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(span[0]), Length::from_mm(span[1]));
    extrude(&region, frame, span, &doc).unwrap().body
}

#[test]
fn a_tilted_top_within_the_zone_opens_the_film_and_records_it() {
    let plate = prism(
        &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
        &Frame::WORLD,
        [0.0, 5.0],
    );
    let side = Frame::new(
        Point3::new(0.0, 7.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for [t0, t1] in [[2e-6, 8e-6], [5e-6, 5e-6]] {
        let tool = prism(
            &[
                [3.0, 2.0 - t0],
                [7.0, 2.0 - t1],
                [7.0, 5.0 - t1],
                [3.0, 5.0 - t0],
            ],
            &side,
            [0.0, 4.0],
        );
        let done = run(&plate, &tool, BooleanOp::Subtract);
        let v = volume(&done.body);
        one(
            &done,
            Removal::Opened,
            16.0,
            v,
            500.0 - 48.0,
            &format!("{t0} {t1}"),
        );
    }
}

/// The records survive a save and reload (PF2820): the united blocks read back from their
/// binary and text records with the gap they closed, the same record to the bit.
#[test]
fn the_records_survive_a_save_and_reload() {
    let a = boxed([0.0; 3], [5.0; 3]);
    let b = boxed([5.0 + 1e-6, 0.0, 0.0], [5.0; 3]);
    let done = run(&a, &b, BooleanOp::Union);
    let [r] = done.body.removed() else {
        panic!("{:?}", done.body.removed());
    };
    assert_eq!(r.how, Removal::Closed);
    let (doc, limits) = (Document::default(), scx_record::Limits::default());
    let bytes = scx_record::encode(&done.body).unwrap();
    let back = scx_record::decode(&bytes, &doc, limits).unwrap();
    assert_eq!(back.removed(), done.body.removed());
    assert_eq!(scx_record::encode(&back).unwrap(), bytes);
    let text = scx_record::write_text(&done.body).unwrap();
    let back = scx_record::read_text(&text, &doc, limits).unwrap();
    assert_eq!(back.removed(), done.body.removed());
}

/// The body's mass report at 1e-12.
fn report(b: &Brep) -> Mass {
    mass(
        b,
        &MassSpec::new(RelAccuracy::new(1e-12).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The mass report carries the bound the removed features put on the volume (PF2791): the
/// sum of the recorded bounds, and it covers the volume's distance from the exact one.
#[test]
fn the_mass_report_carries_the_removed_volume_bound() {
    let zone = Document::default().resolution().zone().mm();
    // Two blocks a hair apart, united: the closed gap holds 25 x g.
    for g in [1e-6, 5e-6] {
        let a = boxed([0.0; 3], [5.0; 3]);
        let b = boxed([5.0 + g, 0.0, 0.0], [5.0; 3]);
        let done = run(&a, &b, BooleanOp::Union);
        let m = report(&done.body);
        let sum: f64 = done.body.removed().iter().map(|r| r.bound).sum();
        assert!(m.removed > 0.0, "{g}");
        assert!(
            (m.removed - sum).abs() <= 1e-15 * sum,
            "{g}: {} {sum}",
            m.removed
        );
        // The closed form: 25 g of volume stands between the blocks and the result.
        assert!(
            25.0 * g <= m.removed,
            "{g}: {} against {}",
            25.0 * g,
            m.removed
        );
        assert!((m.removed - 25.0 * zone).abs() <= 1e-12 * m.removed, "{g}");
        // The exact volume (250 + 25 g, or 250 where the gap is closed) is within it.
        let exact = 250.0 + 25.0 * g;
        assert!(
            (m.volume - exact).abs() <= m.error.volume + m.removed,
            "{g}: {} against {exact}",
            m.volume
        );
    }
    // A film opened: the pocket tool's top a hair under the block's top.
    let (outer, w, depth, gap) = (10.0, 4.0, 5.0, -1e-9);
    let a = boxed([0.0; 3], [outer; 3]);
    let (lo, hi) = (outer - depth, outer + gap);
    let b = boxed([3.0, 3.0, lo], [w, w, hi - lo]);
    let done = run(&a, &b, BooleanOp::Subtract);
    let m = report(&done.body);
    assert!(
        m.removed > 0.0 && m.removed <= w * w * zone * (1.0 + 1e-9),
        "{}",
        m.removed
    );
    let exact = outer.powi(3) - w * w * (hi - lo);
    assert!((m.volume - exact).abs() <= m.error.volume + m.removed);
    // Nothing left out: nothing reported.
    let b = boxed([5.0 + 2e-5, 0.0, 0.0], [5.0; 3]);
    let a = boxed([0.0; 3], [5.0; 3]);
    let done = run(&a, &b, BooleanOp::Union);
    assert_eq!(report(&done.body).removed, 0.0);
    assert_eq!(report(&a).removed, 0.0);
}
