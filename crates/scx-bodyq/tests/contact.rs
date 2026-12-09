// Written for solidcorex. Apache-2.0. The first twelve tests port solidcore's
// `tests/contact_between_bodies.rs`; their expectations are the closed forms the pin's
// comments state, checked here against those forms, not against the pin's numbers.
//! `contact` and `faces_contact` (research 74 §2.3, §48) against closed forms: blocks,
//! spheres and cylinders whose gaps, witnesses and overlaps are known exactly.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_bodyq::{
    BodyqError, BodyqRefusal, Contact, ContactError, Interiors, contact, faces_contact,
};
use scx_brep::{Brep, Document, Entity};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Short};
use scx_testkit::bodies::made::{
    Region, Segment, Span, block, cone, countersink, cylinder, extrude, sphere,
};

/// The world point of `f`'s local `(x, y, z)`.
fn world(f: &Frame, x: f64, y: f64, z: f64) -> Point3 {
    f.origin() + f.x().as_vec() * x + f.y().as_vec() * y + f.z().as_vec() * z
}

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cube(o: [f64; 3], size: f64) -> Brep {
    block(&at(o[0], o[1], o[2]), [mm(size); 3], &doc())
        .unwrap()
        .body
}

fn ball(c: [f64; 3], r: f64) -> Brep {
    sphere(&at(c[0], c[1], c[2]), mm(r), &doc()).unwrap().body
}

/// A cylinder of `r` about the z axis through `(x, y)`, from `z` up `h`.
fn post(c: [f64; 3], r: f64, h: f64) -> Brep {
    cylinder(&at(c[0], c[1], c[2]), mm(r), mm(h), &doc())
        .unwrap()
        .body
}

/// A budget no test here comes near: a search that grows past it is a defect, and the
/// budget ends it before it fills memory.
fn budget() -> Budget {
    Budget::new(1_000_000)
}

fn run(a: &Brep, b: &Brep, aim: Aim) -> Contact {
    contact(a, b, aim, &mut budget(), &Stop::new()).unwrap()
}

/// The verdict at `tol`, the contact shown on failure.
fn verdict_is(a: &Brep, b: &Brep, tol: f64, want: bool) -> Contact {
    let c = run(a, b, Aim::Against(tol));
    assert!(c.closest.gap.lower() <= c.closest.gap.upper(), "{c:?}");
    assert_eq!(c.meets(tol), Some(want), "at {tol}: {c:?}");
    c
}

/// The bracket of the boundary gap, asserted to hold `exact` and to be 1e-6 wide.
fn holds(a: &Brep, b: &Brep, exact: f64) -> Contact {
    let c = run(a, b, Aim::Width(1e-6));
    let g = c.closest.gap;
    assert!(
        g.lower() <= exact && exact <= g.upper(),
        "{exact} not in {c:?}"
    );
    assert!(g.width() <= 1e-6, "{c:?}");
    let w = c.closest.witness.expect("a witness");
    assert!(
        w.a.point.distance(w.b.point) <= g.upper() * (1.0 + 1e-12) + 1e-15,
        "{c:?}"
    );
    c
}

#[test]
fn boxes_touching_on_a_face_meet_at_any_tolerance() {
    let (a, b) = (cube([0.0; 3], 1.0), cube([1.0, 0.0, 0.0], 1.0));
    let c = verdict_is(&a, &b, 1e-12, true);
    let w = c.closest.witness.unwrap();
    assert!(
        (w.a.point.x - 1.0).abs() <= 1e-12 && (w.b.point.x - 1.0).abs() <= 1e-12,
        "{c:?}"
    );
    // they share a face's area but no volume
    assert_eq!(c.interiors, Interiors::Disjoint, "{c:?}");
}

#[test]
fn boxes_apart_by_a_nanometre_meet_only_at_a_tolerance_past_it() {
    // the gap as the coordinates hold it
    let gap = (1.0 + 1e-9) - 1.0;
    let (a, b) = (cube([0.0; 3], 1.0), cube([1.0 + 1e-9, 0.0, 0.0], 1.0));
    verdict_is(&a, &b, 1e-8, true);
    verdict_is(&a, &b, 1e-10, false);
    holds(&a, &b, gap);
    // a width below the bounds' rounding is not reached: the search says so at once, with
    // the bracket it reached
    match contact(&a, &b, Aim::Width(1e-15), &mut budget(), &Stop::new()) {
        Err(ContactError::Short {
            reached,
            why: Short::Precision,
        }) => assert!(
            reached.gap.lower() <= gap && gap <= reached.gap.upper(),
            "{reached:?}"
        ),
        other => panic!("{other:?}"),
    }
}

#[test]
fn boxes_overlapping_in_a_face_meet() {
    let (a, b) = (cube([0.0; 3], 1.0), cube([1.0, 0.5, 0.5], 1.0));
    let c = verdict_is(&a, &b, 1e-12, true);
    assert_eq!(c.interiors, Interiors::Disjoint, "{c:?}");
}

#[test]
fn an_edge_resting_on_a_face_meets_it() {
    let a = cube([0.0; 3], 1.0);
    // a unit cube turned 45 degrees about the x axis, its lowest edge the line y = 0.5,
    // z = 1 on a's top face
    let h = FRAC_1_SQRT_2;
    let frame = Frame::new(
        Point3::new(0.0, 0.5, 1.0),
        Vec3::new(0.0, -h, h),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = block(&frame, [mm(1.0); 3], &doc()).unwrap().body;
    let c = verdict_is(&a, &b, 1e-12, true);
    let w = c.closest.witness.unwrap();
    assert!((w.a.point.z - 1.0).abs() <= 1e-9, "{c:?}");
    assert_eq!(c.interiors, Interiors::Disjoint, "{c:?}");
}

#[test]
fn interpenetrating_boxes_meet() {
    let (a, b) = (cube([0.0; 3], 1.0), cube([0.5; 3], 1.0));
    let c = verdict_is(&a, &b, 1e-12, true);
    assert_eq!(c.interiors, Interiors::Overlap, "{c:?}");
}

#[test]
fn a_box_inside_another_meets_it_and_their_walls_are_one_apart() {
    let (a, b) = (cube([0.0; 3], 3.0), cube([1.0; 3], 1.0));
    let c = verdict_is(&a, &b, 1e-3, true);
    assert_eq!(c.interiors, Interiors::Overlap, "{c:?}");
    verdict_is(&b, &a, 1e-3, true);
    holds(&a, &b, 1.0);
}

#[test]
fn boxes_far_apart_do_not_meet_and_their_gap_is_bracketed() {
    let (a, b) = (cube([0.0; 3], 1.0), cube([5.0, 0.0, 0.0], 1.0));
    let c = verdict_is(&a, &b, 0.1, false);
    assert_eq!(c.interiors, Interiors::Disjoint, "{c:?}");
    holds(&a, &b, 4.0);
}

#[test]
fn spheres_apart_are_their_centres_gap_less_their_radii() {
    let (a, b) = (ball([0.0; 3], 1.0), ball([3.0, 0.0, 0.0], 1.0));
    verdict_is(&a, &b, 0.5, false);
    verdict_is(&a, &b, 2.0, true);
    let c = holds(&a, &b, 1.0);
    // the witness is on the line of centres
    let w = c.closest.witness.unwrap();
    assert!(
        (w.a.point.x - 1.0).abs() <= 1e-3 && (w.b.point.x - 2.0).abs() <= 1e-3,
        "{c:?}"
    );
}

#[test]
fn crossing_spheres_meet_where_their_surfaces_cross() {
    let (a, b) = (ball([0.0; 3], 1.0), ball([1.5, 0.0, 0.0], 1.0));
    let c = verdict_is(&a, &b, 1e-9, true);
    // the witness is on the circle where they cross: x = 0.75, |p| = 1
    let w = c.closest.witness.unwrap();
    assert!((w.a.point.x - 0.75).abs() <= 1e-6, "{c:?}");
    assert!((w.a.point.to_vec().length() - 1.0).abs() <= 1e-9, "{c:?}");
    assert_eq!(c.interiors, Interiors::Overlap, "{c:?}");
}

#[test]
fn a_cylinder_crossing_a_box_face_meets_the_box() {
    let (a, b) = (cube([0.0; 3], 1.0), post([0.5, 0.5, 0.5], 0.3, 1.0));
    let c = verdict_is(&a, &b, 1e-9, true);
    assert_eq!(c.interiors, Interiors::Overlap, "{c:?}");
}

/// A cylinder touching a box side along a line meets it; moved 0.25 off, its bracket holds
/// 0.25 to 1e-6 and the verdicts either side of it are exact. (The pin's bracket stalled at
/// 0.2487 here, its cap pieces carrying a sliver of plane outside the disk; the cells here
/// that the cap's boundary proves outside it are dropped.)
#[test]
fn a_cylinder_against_a_box_side_meets_it_along_a_line() {
    let a = cube([0.0; 3], 1.0);
    let b = post([1.5, 0.5, 0.0], 0.5, 1.0);
    let c = verdict_is(&a, &b, 1e-9, true);
    assert_eq!(c.interiors, Interiors::Disjoint, "{c:?}");
    let far = post([1.75, 0.5, 0.0], 0.5, 1.0);
    verdict_is(&a, &far, 0.24, false);
    verdict_is(&a, &far, 0.26, true);
    holds(&a, &far, 0.25);
}

#[test]
fn a_peg_through_a_hole_it_clears_does_not_meet_the_plate() {
    // a 4 x 4 x 1 plate with a hole of radius 1 through its middle, and a peg of radius
    // 0.75 down the hole's axis: the peg clears the hole's wall by 0.25
    let p = Point2::new;
    let rect = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::line(p(4.0, 0.0), p(4.0, 4.0)),
        Segment::line(p(4.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ];
    let hole = vec![Segment::circle(p(2.0, 2.0), 1.0, Sense::Forward)];
    let region = Region::new(rect, vec![hole], doc().resolution()).unwrap();
    let plate = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(1.0)), &doc())
        .unwrap()
        .body;
    let peg = post([2.0, 2.0, -2.0], 0.75, 5.0);
    let c = verdict_is(&plate, &peg, 0.1, false);
    assert_eq!(c.interiors, Interiors::Disjoint, "{c:?}");
    holds(&plate, &peg, 0.25);
}

/// A sphere of radius 1 over a block's top face, both turned and moved by one frame: the
/// gap is the centre's height over the face less the radius, whatever the frame.
#[test]
fn a_sphere_over_a_face_is_its_height_less_its_radius_in_any_frame() {
    let frames = [
        Frame::WORLD,
        Frame::new(
            Point3::new(3.0, -2.0, 7.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(0.3, -1.0, 0.2),
        )
        .unwrap(),
    ];
    for f in frames {
        let base = block(&f, [mm(4.0), mm(4.0), mm(1.0)], &doc()).unwrap().body;
        let centre = world(&f, 2.0, 2.0, 2.5);
        let s = sphere(
            &Frame::new(centre, f.z().as_vec(), f.x().as_vec()).unwrap(),
            mm(1.0),
            &doc(),
        )
        .unwrap()
        .body;
        let c = holds(&base, &s, 0.5);
        assert_eq!(c.interiors, Interiors::Disjoint, "{c:?}");
        let w = c.closest.witness.unwrap();
        assert!(matches!(w.a.entity, Entity::Face(_)), "{c:?}");
        // the foot on the block is under the centre
        assert!(
            w.a.point.distance(world(&f, 2.0, 2.0, 1.0)) <= 2e-3,
            "{c:?}"
        );
        // touching when lowered by the gap
        let low = sphere(
            &Frame::new(world(&f, 2.0, 2.0, 2.0), f.z().as_vec(), f.x().as_vec()).unwrap(),
            mm(1.0),
            &doc(),
        )
        .unwrap()
        .body;
        let c = verdict_is(&base, &low, 1e-9, true);
        assert_eq!(c.interiors, Interiors::Disjoint, "{c:?}");
    }
}

/// Two blocks' chosen faces: the gap between those faces alone, their edges among them.
#[test]
fn chosen_faces_are_as_far_apart_as_their_planes() {
    let ma = block(&Frame::WORLD, [mm(1.0); 3], &doc()).unwrap();
    let mb = block(&at(3.0, 0.0, 0.0), [mm(1.0); 3], &doc()).unwrap();
    let (a, b) = (&ma.body, &mb.body);
    let [_, a_px, _, a_mx] = ma.faces.sides;
    let [_, b_px, _, b_mx] = mb.faces.sides;
    let gap = |fa, fb| {
        faces_contact(
            a,
            &[fa],
            b,
            &[fb],
            Aim::Width(1e-9),
            &mut budget(),
            &Stop::new(),
        )
        .unwrap()
    };
    let near = gap(a_px, b_mx);
    assert!(near.gap.lower() <= 2.0 && 2.0 <= near.gap.upper() && near.gap.width() <= 1e-9);
    let far = gap(a_mx, b_px);
    assert!(far.gap.lower() <= 4.0 && 4.0 <= far.gap.upper(), "{far:?}");
    // a's top face and b's -x face meet only at a's top edge's distance: from (1, y, 1) to
    // (3, y, z), 2
    let edge = gap(ma.faces.top, b_mx);
    assert!(
        edge.gap.lower() <= 2.0 && 2.0 <= edge.gap.upper(),
        "{edge:?}"
    );
}

#[test]
fn a_spent_budget_gives_the_bracket_reached() {
    let (a, b) = (ball([0.0; 3], 1.0), ball([3.0, 0.0, 0.0], 1.0));
    let mut budget = Budget::new(4);
    match contact(&a, &b, Aim::Width(1e-9), &mut budget, &Stop::new()) {
        Err(ContactError::Short {
            reached,
            why: Short::Exhausted(_),
        }) => {
            assert!(
                reached.gap.lower() <= 1.0 && 1.0 <= reached.gap.upper(),
                "{reached:?}"
            );
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn bad_aims_and_empty_lists_are_refused() {
    let (a, b) = (cube([0.0; 3], 1.0), cube([2.0, 0.0, 0.0], 1.0));
    for aim in [Aim::Width(0.0), Aim::Width(f64::NAN), Aim::Against(-1.0)] {
        assert_eq!(
            contact(&a, &b, aim, &mut budget(), &Stop::new()),
            Err(ContactError::Query(BodyqError::Refused(
                BodyqRefusal::Tolerance
            )))
        );
    }
    assert_eq!(
        faces_contact(
            &a,
            &[],
            &b,
            &[],
            Aim::Width(1.0),
            &mut budget(),
            &Stop::new()
        ),
        Err(ContactError::Query(BodyqError::Refused(
            BodyqRefusal::EmptyBody
        )))
    );
}

/// The same bodies and aim give the same answer and the same work, either way round up to
/// the swap.
#[test]
fn the_answer_and_its_work_are_the_same_each_time() {
    let (a, b) = (post([1.75, 0.5, 0.0], 0.5, 1.0), cube([0.0; 3], 1.0));
    let go = || {
        let mut budget = budget();
        let c = contact(&a, &b, Aim::Width(1e-6), &mut budget, &Stop::new()).unwrap();
        (c, budget.used())
    };
    assert_eq!(go(), go());
    let back = run(&b, &a, Aim::Width(1e-6));
    let (c, _) = go();
    assert!(back.closest.gap.lower() <= c.closest.gap.upper());
    assert!(c.closest.gap.lower() <= back.closest.gap.upper());
}

// The pin's three `Body::closest_faces` tests (`solidcore-ops` `measure.rs`), which BW9's map
// sends to `faces_contact` (research 74 §45.1).

/// Nested cylinders of radii 20 and 35 sharing an axis: their walls are 15 apart though the
/// solids overlap, the witness on each wall.
#[test]
fn nested_cylinder_walls_are_their_radii_apart() {
    let ma = cylinder(&Frame::WORLD, mm(20.0), mm(5.0), &doc()).unwrap();
    let mb = cylinder(&Frame::WORLD, mm(35.0), mm(5.0), &doc()).unwrap();
    for (a, fa, ra, b, fb, rb) in [
        (&ma.body, ma.faces.wall, 20.0, &mb.body, mb.faces.wall, 35.0),
        (&mb.body, mb.faces.wall, 35.0, &ma.body, ma.faces.wall, 20.0),
    ] {
        let c = faces_contact(
            a,
            &[fa],
            b,
            &[fb],
            Aim::Width(1e-9),
            &mut budget(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            c.gap.lower() <= 15.0 && 15.0 <= c.gap.upper() && c.gap.width() <= 1e-9,
            "{c:?}"
        );
        let w = c.witness.unwrap();
        for (p, r) in [(w.a.point, ra), (w.b.point, rb)] {
            assert!(
                ((p.x * p.x + p.y * p.y).sqrt() - r).abs() <= 1e-9
                    && (-1e-9..=5.0 + 1e-9).contains(&p.z),
                "{c:?}"
            );
        }
    }
}

/// Spheres of radii 5 and 8 centred 20 apart leave a gap of 7, at (3, 4, 0) and
/// (7.2, 9.6, 0): an interior minimum of both surfaces.
#[test]
fn sphere_faces_are_nearest_inside_their_surfaces() {
    let ma = sphere(&Frame::WORLD, mm(5.0), &doc()).unwrap();
    let mb = sphere(&at(12.0, 16.0, 0.0), mm(8.0), &doc()).unwrap();
    let c = faces_contact(
        &ma.body,
        &[ma.faces.face],
        &mb.body,
        &[mb.faces.face],
        Aim::Width(1e-9),
        &mut budget(),
        &Stop::new(),
    )
    .unwrap();
    assert!(
        c.gap.lower() <= 7.0 && 7.0 <= c.gap.upper() && c.gap.width() <= 1e-9,
        "{c:?}"
    );
    let w = c.witness.unwrap();
    assert!(
        w.a.point.distance(Point3::new(3.0, 4.0, 0.0)) <= 1e-4,
        "{c:?}"
    );
    assert!(
        w.b.point.distance(Point3::new(7.2, 9.6, 0.0)) <= 1e-4,
        "{c:?}"
    );
}

/// A unit block's top (z = 1) and another's bottom (z = 4), the second at (3, 4, 4): nearest at
/// the corners (1, 1, 1) and (3, 4, 4), sqrt(22) apart; a face against itself is 0 apart.
#[test]
fn chosen_faces_keep_their_trimmed_boundaries() {
    let ma = block(&Frame::WORLD, [mm(1.0); 3], &doc()).unwrap();
    let mb = block(&at(3.0, 4.0, 4.0), [mm(1.0); 3], &doc()).unwrap();
    let go = |b: &Brep, fb| {
        faces_contact(
            &ma.body,
            &[ma.faces.top],
            b,
            &[fb],
            Aim::Width(1e-9),
            &mut budget(),
            &Stop::new(),
        )
        .unwrap()
    };
    let c = go(&mb.body, mb.faces.bottom);
    let exact = 22.0_f64.sqrt();
    assert!(
        c.gap.lower() <= exact && exact <= c.gap.upper() && c.gap.width() <= 1e-9,
        "{c:?}"
    );
    let w = c.witness.unwrap();
    assert!(
        w.a.point.distance(Point3::new(1.0, 1.0, 1.0)) <= 1e-6,
        "{c:?}"
    );
    assert!(
        w.b.point.distance(Point3::new(3.0, 4.0, 4.0)) <= 1e-6,
        "{c:?}"
    );
    let own = go(&ma.body, ma.faces.top);
    assert!(own.gap.lower() <= 0.0 && own.gap.upper() <= 1e-9, "{own:?}");
}

/// The countersink of radii 1 and 2 over height 2 in a block of radius 4: its seat is the
/// cone `rho = 1 + z / 2`.
fn sink() -> Brep {
    countersink(&Frame::WORLD, [mm(1.0), mm(2.0)], mm(2.0), mm(4.0), &doc())
        .unwrap()
        .body
}

/// The bracket of `holds` within `units` of work: the profile bound closes a pair of parts
/// about one axis at once, where the nearest points form a whole circle.
fn holds_within(a: &Brep, b: &Brep, exact: f64, units: u64) {
    let mut spent = budget();
    let c = contact(a, b, Aim::Width(1e-6), &mut spent, &Stop::new()).unwrap();
    let g = c.closest.gap;
    assert!(
        g.lower() <= exact && exact <= g.upper() && g.width() <= 1e-6,
        "{exact} not in {c:?}"
    );
    assert!(spent.used() <= units, "{} units: {c:?}", spent.used());
    assert_eq!(c.interiors, Interiors::Disjoint, "{c:?}");
}

/// A frustum of the seat's radii raised 0.5 stands off the seat along every generator: the
/// walls are parallel, `0.5 sin(atan(1 / 2)) = 0.25 cos(atan(1 / 2))` apart.
#[test]
fn a_frustum_raised_off_its_countersink_is_its_walls_gap() {
    let frustum = cone(&at(0.0, 0.0, 0.5), [mm(1.0), mm(2.0)], mm(2.0), &doc())
        .unwrap()
        .body;
    let exact = 0.25 * 2.0 / 5.0_f64.sqrt();
    holds_within(&sink(), &frustum, exact, 1_500);
    holds_within(&frustum, &sink(), exact, 1_500);
}

/// A ball of radius 1 on the seat's axis at height 7/4 is nearest the seat along the circle
/// at height 1: `|1 + 7/8| / sqrt(5/4)` from the centre, less the radius.
#[test]
fn a_ball_over_a_countersink_is_its_centres_gap_to_the_seat_less_its_radius() {
    let exact = 1.875 / 1.25_f64.sqrt() - 1.0;
    holds_within(&sink(), &ball([0.0, 0.0, 1.75], 1.0), exact, 2_000);
}

/// A post of radius 1/2 standing in the hole from height 1 is nearest the seat along its
/// bottom rim, the point `(1/2, 1)` of the half-plane: `1 / sqrt(5/4)` from the seat's
/// generator.
#[test]
fn a_post_in_a_countersink_is_its_rims_gap_to_the_seat() {
    let exact = 1.0 / 1.25_f64.sqrt();
    holds_within(&sink(), &post([0.0, 0.0, 1.0], 0.5, 2.0), exact, 1_000);
}

/// Two holes side by side through one plate (radii 2 and 5, axes 25 apart, so 18 between
/// their walls along a whole line): their walls' gap is bracketed to rounding at once, from
/// the tubes about their axes, where boxes and ranges close only in second order as cells
/// shrink along that line (PF2393). A width of 1e-13 of the plate's size is met, and the
/// zone is met in a few units.
#[test]
fn two_holes_side_by_side_are_their_axes_gap_less_their_radii() {
    let p = Point2::new;
    let rect = vec![
        Segment::line(p(0.0, 0.0), p(50.0, 0.0)),
        Segment::line(p(50.0, 0.0), p(50.0, 30.0)),
        Segment::line(p(50.0, 30.0), p(0.0, 30.0)),
        Segment::line(p(0.0, 30.0), p(0.0, 0.0)),
    ];
    let holes = vec![
        vec![Segment::circle(p(10.0, 15.0), 2.0, Sense::Forward)],
        vec![Segment::circle(p(35.0, 15.0), 5.0, Sense::Forward)],
    ];
    let region = Region::new(rect, holes, doc().resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(3.5, -7.25, 11.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    let plate = extrude(&region, &frame, Span::new(mm(0.0), mm(8.0)), &doc())
        .unwrap()
        .body;
    let walls = |r: f64| -> Vec<_> {
        plate
            .faces()
            .filter(|f| {
                matches!(f.surface(), scx_surface::Surface::Cylinder(c) if c.radius().mm() == r)
            })
            .map(scx_brep::Face::id)
            .collect()
    };
    let (small, large) = (walls(2.0), walls(5.0));
    assert!(!small.is_empty() && !large.is_empty());
    let size = 58.9;
    for (width, most) in [
        (1e-13 * size, 20_000),
        (doc().resolution().zone().mm(), 1_000),
    ] {
        let mut spent = Budget::new(1_000_000);
        let near = faces_contact(
            &plate,
            &small,
            &plate,
            &large,
            Aim::Width(width),
            &mut spent,
            &Stop::new(),
        )
        .unwrap();
        assert!(
            near.gap.lower() <= 18.0 && 18.0 <= near.gap.upper() && near.gap.width() <= width,
            "{near:?}"
        );
        assert!(spent.used() < most, "{} units at {width}", spent.used());
    }
}

/// A hole of radius 3 through a plate 50 by 30, its axis 12, 38, 17 and 13 from the four
/// sides: the wall's gap to each side face is that distance less 3, along a whole line
/// (the axis is parallel to the side). It is bracketed at once from the tube about the
/// axis against the side's plane and the side's straight edges (PF2425), where the axial
/// bound has nothing (the plane is not square to the axis) or only the edge's chord, and
/// boxes and ranges close only in second order as cells shrink along that line; before, a
/// width of 1e-13 of the plate's size never ended. The plate is turned off the world axes,
/// so no box is exact along a side.
#[test]
fn a_hole_to_each_side_of_its_plate_is_its_axis_height_less_its_radius() {
    let p = Point2::new;
    let rect = vec![
        Segment::line(p(0.0, 0.0), p(50.0, 0.0)),
        Segment::line(p(50.0, 0.0), p(50.0, 30.0)),
        Segment::line(p(50.0, 30.0), p(0.0, 30.0)),
        Segment::line(p(0.0, 30.0), p(0.0, 0.0)),
    ];
    let holes = vec![vec![Segment::circle(p(12.0, 17.0), 3.0, Sense::Forward)]];
    let region = Region::new(rect, holes, doc().resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(-4.25, 9.5, 2.75),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(0.8, 0.0, 0.6),
    )
    .unwrap();
    let plate = extrude(&region, &frame, Span::new(mm(0.0), mm(6.0)), &doc())
        .unwrap()
        .body;
    let wall: Vec<_> = plate
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(wall.len(), 1);
    // the sides: planes whose normal is square to the extrusion
    let sides: Vec<_> = plate
        .faces()
        .filter(|f| {
            matches!(f.surface(), scx_surface::Surface::Plane(k)
                if k.frame().z().as_vec().dot(frame.z().as_vec()).abs() < 1e-12)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(sides.len(), 4);
    let size = 58.6;
    let mut found = Vec::new();
    for side in sides {
        for (width, most) in [
            (1e-13 * size, 1_000),
            (doc().resolution().zone().mm(), 1_000),
        ] {
            let mut spent = Budget::new(1_000_000);
            let near = faces_contact(
                &plate,
                &wall,
                &plate,
                &[side],
                Aim::Width(width),
                &mut spent,
                &Stop::new(),
            )
            .unwrap();
            let exact = [9.0, 35.0, 14.0, 10.0]
                .into_iter()
                .find(|g| near.gap.lower() <= *g && *g <= near.gap.upper());
            assert!(exact.is_some() && near.gap.width() <= width, "{near:?}");
            assert!(spent.used() < most, "{} units at {width}", spent.used());
            found.extend(exact);
        }
    }
    found.sort_by(f64::total_cmp);
    found.dedup();
    assert_eq!(found, [9.0, 10.0, 14.0, 35.0]);
}
