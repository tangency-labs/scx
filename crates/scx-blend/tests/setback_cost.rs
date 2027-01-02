// Written for solidcorex. Apache-2.0.
//! What a corner of three rounds of different radii beside a curved wall costs, and how soon a
//! small budget and a stop end it.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)] // test

use core::f64::consts::FRAC_1_SQRT_2;

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 20.0;

/// A quarter of a disc of radius 20, 20 high, its corner at the origin.
fn quarter() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let (o, a, b) = (p(0.0, 0.0), p(R, 0.0), p(0.0, R));
    let segs = vec![
        Segment::line(o, a),
        Segment::arc(o, a, b, Sense::Forward),
        Segment::line(b, o),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(R));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The edge through `p`.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                (curve.point(t) - p).length() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// Rounds the straight top edge, the top arc and the upright between them at `radii`.
fn rounded(
    radii: [f64; 3],
    proofs: Proofs,
    limit: u64,
    stop: &Stop,
) -> (Result<Brep, InsertError>, u64) {
    let part = quarter();
    let at = [
        Point3::new(0.5 * R, 0.0, R),
        Point3::new(R * FRAC_1_SQRT_2, R * FRAC_1_SQRT_2, R),
        Point3::new(R, 0.0, 0.5 * R),
    ];
    let asks: Vec<BlendAsk> = at
        .iter()
        .zip(radii)
        .map(|(&p, r)| BlendAsk {
            edges: vec![edge_at(&part, p)],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        })
        .collect();
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs).with_budget(limit);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    match blend_with(&part, &asks, &BlendOptions::default(), &mut cx) {
        Ok(d) => (Ok(d.done.body), d.done.report.work),
        Err(e) => (Err(e), 0),
    }
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The volume of the part rounded at `radii`, its full check clean, and the work it took.
fn built(radii: [f64; 3], proofs: Proofs) -> (f64, u64) {
    let (body, work) = rounded(radii, proofs, u64::MAX, &Stop::new());
    let body = body.unwrap();
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Prove);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(report.is_clean(), "{radii:?}: {report:?}");
    (mass(&body), work)
}

/// A budget ends the corner as out of budget and as nothing else, and the exact grant builds it.
/// Of unequal radii the corner grows its setbacks until its fill is certified, by programmes of a
/// million rows each: what they read is paid for before it is read, so each of these limits ends
/// it at a small part of its work.
#[test]
fn a_budget_ends_the_corner_as_itself() {
    let run = |radii, limit: u64| rounded(radii, Proofs::Sample, limit, &Stop::new());
    let even = [1.0; 3];
    let (volume, work) = built(even, Proofs::Sample);
    assert!((volume - 6_267.747_355).abs() < 2.0e-6, "{volume}");
    assert!(run(even, work).0.is_ok());
    let uneven = [1.0, 2.0, 3.0];
    for (radii, limit) in [
        (even, work - 1),
        (even, work / 2),
        (even, 0),
        (uneven, 100_000),
        (uneven, 5_000),
        (uneven, 1_500),
        (uneven, 0),
    ] {
        let kind = run(radii, limit).0.unwrap_err().kind();
        assert_eq!(kind, ErrorKind::Exhausted, "{radii:?}: {limit}");
    }
}

/// Corners whose three radii differ are certified at the setbacks grown for them, and come out at
/// the volumes they had when each step of a programme read all of its rows, which took 80 to 100
/// seconds each.
#[test]
fn corners_of_unequal_radii_keep_their_volumes() {
    for (radii, want) in [
        ([1.0, 1.0, 4.0], 6_165.863_684),
        ([1.0, 2.0, 3.0], 6_200.300_220),
    ] {
        let (volume, work) = built(radii, Proofs::Sample);
        assert!((volume - want).abs() < 2.0e-6, "{radii:?}: {volume}");
        assert!(work < 1_500_000, "{radii:?}: {work}");
    }
}

/// A stop ends the corner as a stop: one set before it, and one set while its programmes run.
#[test]
fn a_stop_ends_the_corner_as_itself() {
    let radii = [1.0, 2.0, 3.0];
    let run = |stop: &Stop| rounded(radii, Proofs::Sample, u64::MAX, stop).0;
    let stop = Stop::new();
    stop.set();
    assert_eq!(run(&stop).unwrap_err().kind(), ErrorKind::Cancelled);
    let stop = Stop::new();
    let made = std::thread::scope(|s| {
        s.spawn(|| {
            std::thread::sleep(core::time::Duration::from_millis(200));
            stop.set();
        });
        run(&stop)
    });
    assert_eq!(made.unwrap_err().kind(), ErrorKind::Cancelled);
}
