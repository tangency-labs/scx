// Written for solidcorex. Apache-2.0.
//! A pin of ⌀9.8 in a bore of ⌀10 through a plate 10 thick, off centre and leaning: the pair a
//! tolerance study asks about most (issue 521). Two walls that nearly touch all along each other
//! are bounded by where their edges come, so the search ends after a few thousand units, where it
//! cut both walls into tens of thousands of pairs. Each bracket is judged by the closed form, in
//! four frames.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{Contact, Interiors, contact, faces_contact};
use scx_brep::{Brep, Document, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Surface};
use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};

/// The bore's radius, the pin's, and half the plate's thickness.
const BORE: f64 = 5.0;
const PIN: f64 = 4.9;
const HALF: f64 = 5.0;

/// The world frame and three turned and moved ones. The origin is the middle of the bore's end.
fn frames() -> [Frame; 4] {
    let f = |o: [f64; 3], z: Vec3, x: Vec3| Frame::new(Point3::from(o), z, x).unwrap();
    [
        Frame::WORLD,
        f([13.0, -7.0, 21.0], Vec3::X, Vec3::Y),
        f(
            [-40.0, 25.0, 8.0],
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(3.0, 0.0, -1.0),
        ),
        f(
            [250.0, 130.0, -90.0],
            Vec3::new(-0.3, 0.8, 0.45),
            Vec3::new(0.9, 0.2, 0.1),
        ),
    ]
}

/// The plate, 40 x 40 x 10, its bore about the frame's `z`.
fn plate(at: &Frame) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let c = 20.0;
    let corners = [p(-c, -c), p(c, -c), p(c, c), p(-c, c)];
    let rect = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let hole = vec![Segment::circle(p(0.0, 0.0), BORE, Sense::Forward)];
    let region = Region::new(rect, vec![hole], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(2.0 * HALF));
    extrude(&region, at, span, &doc).unwrap().body
}

/// The cosine and the sine of `degrees`.
fn lean(degrees: f64) -> (f64, f64) {
    let t = degrees.to_radians();
    (fmath::cos(t), fmath::sin(t))
}

/// The pin, 20 long, its middle in the plate's: moved by `across` along the frame's `x`, then
/// turned by `degrees` about its middle in the plane of `x` and the bore's axis.
fn pin(at: &Frame, across: f64, degrees: f64) -> Brep {
    let (x, z) = (at.x().as_vec(), at.z().as_vec());
    let (c, s) = lean(degrees);
    let axis = z * c + x * s;
    let side = x * c - z * s;
    let middle = at.origin() + x * across + z * HALF;
    let base = Frame::new(middle - axis * 10.0, axis, side).unwrap();
    let (r, h) = (Length::from_mm(PIN), Length::from_mm(20.0));
    cylinder(&base, r, h, &Document::default()).unwrap().body
}

/// The gap of a clear pin: the least distance of the bore's rims from the pin's axis, less its
/// radius. The rims' nearest points are in the plane the pin leans in.
fn exact(across: f64, degrees: f64) -> f64 {
    let (c, s) = lean(degrees);
    let ways = [(BORE, HALF), (BORE, -HALF), (-BORE, HALF), (-BORE, -HALF)];
    ways.map(|(x, z)| ((x - across) * c - z * s).abs() - PIN)
        .into_iter()
        .fold(f64::INFINITY, f64::min)
}

fn walls(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(Face::id)
        .collect()
}

/// The answer and the units it took; the bracket holds the closed form to rounding.
fn ask(at: &Frame, across: f64, degrees: f64, aim: Aim) -> (Contact, u64) {
    let (a, b) = (plate(at), pin(at, across, degrees));
    let mut spent = Budget::unlimited();
    let c = contact(&a, &b, aim, &mut spent, &Stop::new()).unwrap();
    let (gap, want) = (c.closest.gap, exact(across, degrees));
    assert!(
        gap.lower() <= want + 1e-12 && want - 1e-12 <= gap.upper(),
        "{across} mm, {degrees} degrees: {want} not in {gap:?}"
    );
    (c, spent.used())
}

/// The closed form agrees with the values the issue states.
#[test]
fn the_closed_form_gives_the_stated_gaps() {
    for (across, degrees, want) in [
        (0.0, 0.0, 0.1),
        (0.0, 0.25, 0.078_135_857),
        (0.0, 0.5, 0.056_176_938),
        (0.0, 1.0, 0.011_976_444),
        (0.0, 1.13, 0.000_422_906),
        (0.05, 0.25, 0.028_136_333),
    ] {
        assert!((exact(across, degrees) - want).abs() < 5e-10, "{degrees}");
    }
}

/// What a pin square to its plate took before a leaning one was bounded by its edges, in each frame: the walls part by
/// their own bounds. To a width, each takes 24 units more than that: each plane face's edges read once for its disc, and the
/// other body's trims once for each pair of faces (#655). Each takes 9 to 16 more since the walls, and the edges beside
/// them, are bounded whole, once for each two of them (`contact/wall.rs`). Neither grows with the search.
#[test]
fn a_straight_pin_takes_no_more_than_it_did() {
    let took = [
        (0.0, [501, 763, 120, 114], [90, 90, 81, 71]),
        (0.05, [560, 854, 2_686, 2_265], [95, 95, 84, 74]),
    ];
    for (across, wide, clear) in took {
        for ((at, wide), clear) in frames().iter().zip(wide).zip(clear) {
            let (c, units) = ask(at, across, 0.0, Aim::Width(1e-6));
            assert!(c.closest.gap.width() <= 1e-6, "{c:?}");
            assert!(units <= wide, "{across} mm: {units} over {wide}");
            let (c, units) = ask(at, across, 0.0, Aim::Against(0.0));
            assert_eq!(c.interiors, Interiors::Disjoint);
            assert!(units <= clear, "{across} mm: {units} over {clear}");
        }
    }
}

#[test]
fn a_leaning_pin_is_bracketed_to_a_nanometre_in_a_few_thousand_units() {
    for at in frames() {
        for (across, degrees, most) in [
            (0.0, 0.25, 5_000),
            (0.0, 0.5, 5_000),
            (0.0, 1.0, 5_000),
            (0.05, 0.25, 5_000),
            (0.0, 1.13, 20_000),
        ] {
            let (c, units) = ask(&at, across, degrees, Aim::Width(1e-6));
            assert!(c.closest.gap.width() <= 1e-6, "{degrees}: {c:?}");
            assert_eq!(c.interiors, Interiors::Disjoint, "{degrees}");
            assert!(units <= most, "{across} mm, {degrees} degrees: {units}");
        }
    }
}

/// 0.0004 mm of clearance is told from contact.
#[test]
fn a_pin_about_to_touch_is_proved_clear() {
    for at in frames() {
        let (c, units) = ask(&at, 0.0, 1.13, Aim::Against(0.0));
        assert!(c.closest.gap.lower() > 0.0, "{c:?}");
        assert_eq!(c.interiors, Interiors::Disjoint);
        assert!(units <= 20_000, "{units}");
    }
}

/// Past 1.134753 degrees the bore's rims cut into the pin.
#[test]
fn a_pin_leaning_too_far_overlaps() {
    for at in frames() {
        let (a, b) = (plate(&at), pin(&at, 0.0, 1.2));
        let aim = Aim::Width(1e-6);
        let c = contact(&a, &b, aim, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(c.interiors, Interiors::Overlap, "{c:?}");
    }
}

/// The walls alone, as a study that names its faces asks.
#[test]
fn the_walls_of_a_leaning_pin_alone_give_the_same_gap() {
    for at in frames() {
        for degrees in [0.25, 0.5, 1.0, 1.13] {
            let (a, b) = (plate(&at), pin(&at, 0.0, degrees));
            let (mut spent, stop) = (Budget::unlimited(), Stop::new());
            let (fa, fb) = (walls(&a), walls(&b));
            let g = faces_contact(&a, &fa, &b, &fb, Aim::Width(1e-6), &mut spent, &stop).unwrap();
            let want = exact(0.0, degrees);
            assert!(
                g.gap.lower() <= want + 1e-12 && want - 1e-12 <= g.gap.upper(),
                "{degrees}: {want} not in {g:?}"
            );
            assert!(spent.used() <= 5_000, "{degrees}: {}", spent.used());
        }
    }
}
