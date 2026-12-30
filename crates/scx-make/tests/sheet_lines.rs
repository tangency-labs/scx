// Written for solidcorex. Apache-2.0.
//! `scx_make::sheet_with_lines` (issue #1378): a planar face with straight lines drawn on it, each
//! an edge the face uses twice, and what it is made for: a rib's sheet sewn to a plate's along such
//! a line.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::pedantic
)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope, check};
use scx_make::{MakeError, Refusal, sheet, sheet_with_lines};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{InnerLine, LinesFault, Region, Segment, outline_region};
use scx_stitch::{Want, stitch};

/// The places the parts are made at: the origin, and turned and 9,100 out.
fn places() -> [Frame; 2] {
    let far = Point3::new(5000.0, -3000.0, 7000.0);
    let (z, x) = (Vec3::new(1.0, 2.0, 2.0), Vec3::new(2.0, 1.0, -2.0));
    [
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        Frame::new(far, z, x).unwrap(),
    ]
}

fn points(of: &[(f64, f64)]) -> Vec<Point2> {
    of.iter().map(|&(x, y)| Point2::new(x, y)).collect()
}

/// The sheet of an outline and its holes at `place`.
fn drawn(place: &Frame, outer: &[(f64, f64)], holes: &[&[(f64, f64)]]) -> Brep {
    let doc = Document::default();
    let holes: Vec<_> = holes.iter().map(|h| points(h)).collect();
    let (region, lines) = outline_region(&points(outer), &holes, doc.resolution()).unwrap();
    let made = sheet_with_lines(&region, &lines, place, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(made.faces.faces.len(), 1);
    made.body
}

/// A rib `high` over the line of `place` from `from` to `to`.
fn rib(place: &Frame, from: (f64, f64), to: (f64, f64), high: f64) -> Brep {
    let doc = Document::default();
    let at = |(x, y): (f64, f64)| place.to_world(Point3::new(x, y, 0.0));
    let (a, b) = (at(from), at(to));
    let along = b - a;
    let up = Frame::new(a, along.cross(*place.z()), along).unwrap();
    let c = points(&[
        (0., 0.),
        (along.length(), 0.),
        (along.length(), high),
        (0., high),
    ]);
    let sides = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    sheet(&[region], &up, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn found(b: &Brep) -> Vec<Finding> {
    let doc = Document::default();
    check(b, &mut PlainCx::new().cx(&doc), Scope::Full)
        .unwrap()
        .list
}

fn measured(b: &Brep) -> f64 {
    let (accuracy, stop) = (RelAccuracy::new(1e-10).unwrap(), Stop::new());
    area(
        b,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value
}

/// `plate` and `ribs` sewn, in every order of the plate among them: one clean shell of a face each,
/// the area theirs, `threes` edges of three fins and none of another number but the rims.
fn joined(plate: &Brep, ribs: &[Brep], threes: usize, want: f64) {
    let doc = Document::default();
    for first in 0..=ribs.len() {
        let mut parts: Vec<&Brep> = ribs.iter().collect();
        parts.insert(first, plate);
        let sewn = stitch(&parts, Want::Sheets, &mut PlainCx::new().cx(&doc)).unwrap();
        let b = &sewn.done.body;
        assert_eq!((b.faces().len(), b.shells().len()), (parts.len(), 1));
        let fins: Vec<usize> = b.edges().map(|e| e.uses().count()).collect();
        assert_eq!(fins.iter().filter(|&&n| n == 3).count(), threes, "{fins:?}");
        assert!(fins.iter().all(|&n| n == 1 || n == 3), "{fins:?}");
        assert!(found(b).is_empty(), "{:?}", found(b));
        assert!((measured(b) - want).abs() < 1e-6, "{}", measured(b));
    }
}

/// The plate 100 by 60 with a notch from the side x = 0 closed onto the line y = 30: its face lies
/// on both sides of the line. A rib 21 high on it shares the edge.
#[test]
fn a_rib_from_the_side_of_a_plate_is_joined_along_a_closed_notch() {
    let outline = [
        (0., 0.),
        (100., 0.),
        (100., 60.),
        (0., 60.),
        (0., 30.),
        (50., 30.),
        (50., 30.),
        (0., 30.),
    ];
    for place in places() {
        let plate = drawn(&place, &outline, &[]);
        assert_eq!(plate.edges().len(), 6);
        assert!((measured(&plate) - 6000.0).abs() < 1e-6);
        // alone, the line divides nothing
        assert!(matches!(found(&plate)[..], [Finding::Slit { .. }]));
        joined(
            &plate,
            &[rib(&place, (0., 30.), (50., 30.), 21.)],
            1,
            7050.0,
        );
    }
}

/// Two ribs, one that stands wholly inside the plate and one with a bend from the side; and one
/// from the side to a hole, whose loop the line joins to the outer one.
#[test]
fn ribs_inside_a_plate_and_up_to_a_hole_are_joined_too() {
    let bent = [
        (0., 0.),
        (100., 0.),
        (100., 60.),
        (0., 60.),
        (0., 30.),
        (50., 30.),
        (50., 45.),
        (50., 45.),
        (50., 30.),
        (0., 30.),
    ];
    let alone: &[(f64, f64)] = &[(60., 10.), (90., 20.), (90., 20.), (60., 10.)];
    let hole: &[(f64, f64)] = &[(20., 20.), (20., 40.), (40., 40.), (40., 20.)];
    for place in places() {
        let plate = drawn(&place, &bent, &[alone]);
        let ribs = [
            rib(&place, (0., 30.), (50., 30.), 10.),
            rib(&place, (50., 30.), (50., 45.), 10.),
            rib(&place, (60., 10.), (90., 20.), 10.),
        ];
        // the two that meet at the bend share an upright besides
        let doc = Document::default();
        let parts: Vec<&Brep> = core::iter::once(&plate).chain(&ribs).collect();
        let sewn = stitch(&parts, Want::Sheets, &mut PlainCx::new().cx(&doc)).unwrap();
        let b = &sewn.done.body;
        assert_eq!((b.faces().len(), b.shells().len()), (4, 1));
        assert!(found(b).is_empty(), "{:?}", found(b));
        let want = 6000.0 + 10.0 * (50.0 + 15.0 + 1000.0_f64.sqrt());
        assert!((measured(b) - want).abs() < 1e-6);

        let (region, _) =
            outline_region(&points(&bent[..4]), &[points(hole)], doc.resolution()).unwrap();
        let line = InnerLine {
            ends: [Point2::new(0., 0.), Point2::new(20., 20.)],
            names: [0, 1],
            on_loop: [true; 2],
            spread: 0.0,
        };
        let cx = &mut PlainCx::new();
        let made = sheet_with_lines(&region, &[line], &place, &mut cx.cx(&doc)).unwrap();
        let face = made.body.faces().next().unwrap();
        assert_eq!(face.loops().len(), 1);
        joined(
            &made.body,
            &[rib(&place, (0., 0.), (20., 20.), 10.)],
            1,
            5600.0 + 10.0 * 800.0_f64.sqrt(),
        );
        let across = InnerLine {
            ends: [Point2::new(0., 0.), Point2::new(100., 60.)],
            ..line
        };
        let (whole, _) = outline_region(&points(&bent[..4]), &[], doc.resolution()).unwrap();
        for (region, lines, why) in [
            (&whole, vec![across], LinesFault::Cut { line: 0 }),
            (&region, vec![across], LinesFault::NotHeld),
        ] {
            let e = sheet_with_lines(region, &lines, &place, &mut cx.cx(&doc)).map(|_| ());
            assert_eq!(e, Err(MakeError::Refused(Refusal::Lines(why))));
        }
    }
}

/// With no lines it is [`sheet`]'s, records and all.
#[test]
fn with_no_lines_it_is_the_plain_sheet() {
    let doc = Document::default();
    let plate = points(&[(0., 0.), (100., 0.), (100., 60.), (0., 60.)]);
    let disc = Segment::circle(Point2::new(50., 30.), 10., scx_planar::Sense::Forward);
    let sides = (0..4)
        .map(|i| Segment::line(plate[i], plate[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, vec![vec![disc]], doc.resolution()).unwrap();
    for place in places() {
        let mut pc = PlainCx::new();
        let plain = sheet(core::slice::from_ref(&region), &place, &mut pc.cx(&doc)).unwrap();
        let lined = sheet_with_lines(&region, &[], &place, &mut pc.cx(&doc)).unwrap();
        let text = |b: &Brep| scx_record::write_text(b).unwrap();
        assert_eq!(text(&plain.body), text(&lined.body));
    }
}

/// Holding the lines against each other is paid for from the caller's budget: one too short ends it,
/// as such and as no refusal of the lines.
#[test]
fn a_short_budget_ends_the_sheet_by_name() {
    let doc = Document::default();
    let plate = points(&[(0., 0.), (100., 0.), (100., 60.), (0., 60.)]);
    let (region, _) = outline_region(&plate, &[], doc.resolution()).unwrap();
    let lines: Vec<_> = (1..=30)
        .map(|i| InnerLine {
            ends: [
                Point2::new(f64::from(i), 10.),
                Point2::new(f64::from(i), 20.),
            ],
            names: [2 * i as u32, 2 * i as u32 + 1],
            on_loop: [false; 2],
            spread: 0.,
        })
        .collect();
    let settings = Settings::default();
    // 30 lines on four sides, and the pairs of them
    for (grant, enough) in [(120 + 434, false), (120 + 435, true)] {
        let mut scratch = Scratch::new();
        let settings = settings.with_budget(grant);
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = sheet_with_lines(&region, &lines, &places()[0], &mut cx);
        match made {
            // what a caller that meters several calls is charged
            Ok(_) => assert!(enough && scratch.charged() >= grant),
            Err(e) => assert!(!enough && e.kind() == ErrorKind::Exhausted, "{e:?}"),
        }
    }
}
