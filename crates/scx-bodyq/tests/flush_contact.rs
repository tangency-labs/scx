// Written for solidcorex. Apache-2.0. The first two tests port solidcore's
// `a_box_sitting_on_another_has_one_flush_contact` and
// `overlapping_boxes_have_no_flush_contact` (ops `contact.rs`); every expectation is the
// closed form (an overlap's area, a centre), not the pin's output: the pin compared a face's
// centroid with the other's plane and never asked whether the faces overlap
// (`bug:flush-contact-without-overlap`).
//! `flush_contact` (research 74 §6, §48b) against closed forms: coplanar blocks, a peg in a
//! hole of its radius, a ball in a seat of its radius, a frustum in a countersink, a torus in
//! a seat of its tube (§48c), and their near misses.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_bodyq::{BodyqError, Chart, FlushContact, FlushDoubt, flush_contact};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{
    Region, Segment, Span, block, bowl, cone, countersink, cylinder, extrude, sphere, torus,
    torus_seat,
};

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

/// A box of `size` from corner `o`.
fn boxed(o: [f64; 3], size: [f64; 3]) -> Brep {
    block(&at(o[0], o[1], o[2]), size.map(mm), &doc())
        .unwrap()
        .body
}

/// A cylinder of `r` about the vertical through `(x, y)`, from `z` up `h`.
fn post(c: [f64; 3], r: f64, h: f64) -> Brep {
    cylinder(&at(c[0], c[1], c[2]), mm(r), mm(h), &doc())
        .unwrap()
        .body
}

fn budget() -> Budget {
    Budget::new(1_000_000)
}

fn run(a: &Brep, b: &Brep) -> FlushContact {
    let f = flush_contact(a, b, &mut budget(), &Stop::new()).unwrap();
    assert!(f.unsettled.is_empty(), "{f:?}");
    f
}

/// The areas of the flush pairs, in order.
fn areas(f: &FlushContact) -> Vec<f64> {
    f.flush.iter().map(|x| x.area).collect()
}

fn near(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{got} is not {want}"
    );
}

/// One flush pair of `area`; its overlap's one region.
fn one(f: &FlushContact, area: f64) -> &Region {
    assert_eq!(f.flush.len(), 1, "{f:?}");
    let x = &f.flush[0];
    near(x.area, area);
    assert_eq!(x.overlap.len(), 1, "{f:?}");
    &x.overlap[0]
}

/// A 4 x 4 x 1 plate with a hole of radius 1 through its middle.
fn plate() -> Brep {
    let p = Point2::new;
    let rect = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::line(p(4.0, 0.0), p(4.0, 4.0)),
        Segment::line(p(4.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ];
    let hole = vec![Segment::circle(p(2.0, 2.0), 1.0, Sense::Forward)];
    let region = Region::new(rect, vec![hole], doc().resolution()).unwrap();
    extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(1.0)), &doc())
        .unwrap()
        .body
}

/// The pin's case: a 10 x 20 x 10 box on another's top. One pair, the whole 10 x 20 face,
/// its centre at `(5, 10, 10)`.
#[test]
fn a_box_sitting_on_another_is_flush_over_the_whole_face() {
    let (a, b) = (
        boxed([0.0; 3], [10.0, 20.0, 10.0]),
        boxed([0.0, 0.0, 10.0], [10.0, 20.0, 10.0]),
    );
    let f = run(&a, &b);
    let r = one(&f, 200.0);
    let Chart::Plane { frame } = f.flush[0].chart else {
        panic!("{f:?}");
    };
    let segs = r.outer().segments();
    let mut c = Point2::new(0.0, 0.0);
    for s in segs {
        c = Point2::new(c.x + s.start().x, c.y + s.start().y);
    }
    let n = segs.len() as f64;
    let mid = f.flush[0].chart.place(Point2::new(c.x / n, c.y / n));
    assert!(
        (mid - Point3::new(5.0, 10.0, 10.0)).length() < 1e-9,
        "{mid:?}"
    );
    assert!((frame.origin().z - 10.0).abs() < 1e-9);
}

/// The pin's other case: boxes that overlap in volume have no face on another turned over.
#[test]
fn overlapping_boxes_are_not_flush() {
    let (a, b) = (
        boxed([0.0; 3], [10.0; 3]),
        boxed([0.0, 0.0, 5.0], [10.0; 3]),
    );
    assert!(run(&a, &b).flush.is_empty());
    // tops and bottoms on one plane facing the same way overlap but are not turned over
    let c = boxed([5.0, 0.0, 0.0], [10.0; 3]);
    assert!(run(&a, &c).flush.is_empty());
}

/// Two plates 0.5 apart face each other but are not flush; nor are a box's top and another's
/// bottom on one plane but side by side (the pin's centroid test took those for flush).
#[test]
fn faces_apart_are_not_flush() {
    let a = boxed([0.0; 3], [10.0, 10.0, 1.0]);
    assert!(
        run(&a, &boxed([0.0, 0.0, 1.5], [10.0, 10.0, 1.0]))
            .flush
            .is_empty()
    );
    assert!(
        run(&a, &boxed([20.0, 0.0, 1.0], [10.0, 10.0, 1.0]))
            .flush
            .is_empty()
    );
}

/// Offset boxes: the overlap is the rectangle both faces cover, `6 x 7`; a small box on a
/// big one is flush over its own face; side by side, over the shared side's rectangle.
#[test]
fn offset_boxes_overlap_by_the_common_rectangle() {
    let a = boxed([0.0; 3], [10.0; 3]);
    one(&run(&a, &boxed([4.0, 3.0, 10.0], [10.0; 3])), 42.0);
    one(&run(&a, &boxed([2.0, 2.0, 10.0], [3.0; 3])), 9.0);
    one(&run(&a, &boxed([10.0, 5.0, 3.0], [10.0; 3])), 35.0);
    // touching along an edge only: no area, no pair
    assert!(
        run(&a, &boxed([10.0, 10.0, 0.0], [10.0; 3]))
            .flush
            .is_empty()
    );
}

/// Two posts of one radius stacked: their caps are flush over the disc `pi r^2`; their walls
/// (both convex) are not.
#[test]
fn stacked_posts_meet_over_a_disc() {
    let (a, b) = (post([0.0; 3], 2.0, 3.0), post([0.0, 0.0, 3.0], 2.0, 1.0));
    one(&run(&a, &b), PI * 4.0);
    // a narrower post on top: its own cap's disc
    one(&run(&a, &post([0.5, 0.0, 3.0], 1.0, 1.0)), PI);
}

/// A peg of the hole's radius down its axis: the walls are flush over `2 pi r` times the
/// common length; a peg that enters halfway, over half.
#[test]
fn a_peg_in_a_hole_of_its_radius_is_flush_over_the_common_length() {
    let p = plate();
    let f = run(&p, &post([2.0, 2.0, -2.0], 1.0, 5.0));
    one(&f, 2.0 * PI);
    assert!(matches!(f.flush[0].chart, Chart::Cylinder { .. }), "{f:?}");
    one(&run(&p, &post([2.0, 2.0, 0.5], 1.0, 3.0)), PI);
    // either way round
    one(&run(&post([2.0, 2.0, 0.5], 1.0, 3.0), &p), PI);
    // a peg a hair thinner is not flush
    assert!(
        run(&p, &post([2.0, 2.0, -2.0], 0.999, 5.0))
            .flush
            .is_empty()
    );
    // nor a peg off the axis
    assert!(
        run(&p, &post([2.001, 2.0, -2.0], 1.0, 5.0))
            .flush
            .is_empty()
    );
}

/// A ball in a bowl of its radius: flush over the seat's hemisphere, `2 pi r^2`; raised, or
/// smaller, not at all.
#[test]
fn a_ball_in_a_seat_of_its_radius_is_flush_over_the_hemisphere() {
    let seat = bowl(&Frame::WORLD, mm(5.0), mm(8.0), &doc()).unwrap();
    let ball = |z: f64, r: f64| sphere(&at(0.0, 0.0, z), mm(r), &doc()).unwrap().body;
    let f = run(&seat.body, &ball(0.0, 5.0));
    one(&f, 2.0 * PI * 25.0);
    assert_eq!(f.flush[0].a, seat.faces.seat);
    assert!(matches!(f.flush[0].chart, Chart::Sphere { .. }), "{f:?}");
    let back = run(&ball(0.0, 5.0), &seat.body);
    one(&back, 2.0 * PI * 25.0);
    assert!(run(&seat.body, &ball(1.0, 5.0)).flush.is_empty());
    assert!(run(&seat.body, &ball(0.0, 4.0)).flush.is_empty());
}

/// Two faces of each body on one plane: each pair is answered, in order of face ids.
#[test]
fn every_flush_pair_is_answered_in_order() {
    // an L of two boxes on a slab: both bottoms rest on the slab's top
    let slab = boxed([0.0; 3], [20.0, 20.0, 1.0]);
    let (l1, l2) = (
        boxed([0.0, 0.0, 1.0], [4.0, 10.0, 2.0]),
        boxed([10.0, 10.0, 1.0], [5.0, 5.0, 5.0]),
    );
    for (b, want) in [(l1, 40.0), (l2, 25.0)] {
        one(&run(&slab, &b), want);
    }
    let ids: Vec<(FaceId, FaceId)> = {
        let b = boxed([0.0, 0.0, 1.0], [20.0, 20.0, 1.0]);
        run(&slab, &b).flush.iter().map(|x| (x.a, x.b)).collect()
    };
    let mut sorted = ids.clone();
    sorted.sort_unstable();
    assert_eq!(ids, sorted);
    assert_eq!(
        areas(&run(&slab, &boxed([0.0, 0.0, 1.0], [20.0, 20.0, 1.0]))),
        vec![400.0]
    );
}

/// The same bodies give the same answer and the same work each time; a budget too small
/// ends the query.
#[test]
fn the_answer_and_its_work_are_the_same_each_time() {
    let (a, b) = (plate(), post([2.0, 2.0, -2.0], 1.0, 5.0));
    let go = || {
        let mut budget = budget();
        let f = flush_contact(&a, &b, &mut budget, &Stop::new()).unwrap();
        (areas(&f), budget.used())
    };
    assert_eq!(go(), go());
    assert!(matches!(
        flush_contact(&a, &b, &mut Budget::new(3), &Stop::new()),
        Err(BodyqError::Exhausted { .. })
    ));
}

/// A frustum in a countersink of its radii: flush over its wall, `pi (r0 + r1)` times the
/// slant; a frustum on the same cone over part of the hole, over its own wall; raised, or
/// of other radii, not at all.
#[test]
fn a_frustum_in_a_countersink_of_its_radii_is_flush_over_its_wall() {
    let sink = countersink(&Frame::WORLD, [mm(1.0), mm(2.0)], mm(2.0), mm(4.0), &doc()).unwrap();
    let frustum = |z: f64, radii: [f64; 2], h: f64| {
        cone(&at(0.0, 0.0, z), radii.map(mm), mm(h), &doc())
            .unwrap()
            .body
    };
    let whole = 3.0 * PI * 5.0_f64.sqrt();
    let f = run(&sink.body, &frustum(0.0, [1.0, 2.0], 2.0));
    one(&f, whole);
    assert_eq!(f.flush[0].a, sink.faces.seat);
    assert!(matches!(f.flush[0].chart, Chart::Cone { .. }), "{f:?}");
    one(&run(&frustum(0.0, [1.0, 2.0], 2.0), &sink.body), whole);
    // the top half of the hole: radii 1.5 to 2 over a height of 1
    one(
        &run(&sink.body, &frustum(1.0, [1.5, 2.0], 1.0)),
        3.5 * PI * 1.25_f64.sqrt(),
    );
    assert!(
        run(&sink.body, &frustum(0.5, [1.0, 2.0], 2.0))
            .flush
            .is_empty()
    );
    assert!(
        run(&sink.body, &frustum(0.0, [1.0, 1.9], 2.0))
            .flush
            .is_empty()
    );
}

/// Two cones stacked base to base meet over their caps' disc; the same cone twice is not
/// flush: both walls are convex, so they cannot both be boundary there.
#[test]
fn cones_meet_over_a_cap_and_not_wall_to_wall() {
    let frustum = |z: f64| {
        cone(&at(0.0, 0.0, z), [mm(2.0), mm(1.0)], mm(2.0), &doc())
            .unwrap()
            .body
    };
    let a = frustum(0.0);
    assert!(run(&a, &frustum(0.0)).flush.is_empty());
    // b sits on a's top cap
    let top = cone(&at(0.0, 0.0, 2.0), [mm(1.0), mm(0.5)], mm(1.0), &doc())
        .unwrap()
        .body;
    one(&run(&a, &top), PI);
}

/// A torus in a seat of its tube: flush over the lower half of the tube, `2 pi^2 R r`;
/// raised, or of a thinner tube, not at all.
#[test]
fn a_torus_in_a_seat_of_its_tube_is_flush_over_the_lower_half() {
    let seat = torus_seat(&Frame::WORLD, mm(4.0), [mm(1.0), mm(2.0)], &doc()).unwrap();
    let ring = |z: f64, r: f64| {
        torus(&at(0.0, 0.0, z), mm(4.0), mm(r), &doc())
            .unwrap()
            .body
    };
    let half = 2.0 * PI * PI * 4.0;
    let f = run(&seat.body, &ring(0.0, 1.0));
    one(&f, half);
    assert_eq!(f.flush[0].a, seat.faces.seat);
    assert!(matches!(f.flush[0].chart, Chart::Torus { .. }), "{f:?}");
    one(&run(&ring(0.0, 1.0), &seat.body), half);
    assert!(run(&seat.body, &ring(0.5, 1.0)).flush.is_empty());
    assert!(run(&seat.body, &ring(0.0, 0.9)).flush.is_empty());
}

/// Two tori of one tube on one axis, both convex, are not flush; nor is a torus turned so
/// its axis is tilted in the seat.
#[test]
fn tori_of_one_tube_both_convex_are_not_flush() {
    let ring = |frame: &Frame| torus(frame, mm(4.0), mm(1.0), &doc()).unwrap().body;
    assert!(
        run(&ring(&Frame::WORLD), &ring(&Frame::WORLD))
            .flush
            .is_empty()
    );
    let seat = torus_seat(&Frame::WORLD, mm(4.0), [mm(1.0), mm(2.0)], &doc()).unwrap();
    let tilted = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.01, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    assert!(run(&seat.body, &ring(&tilted)).flush.is_empty());
}

/// A face on a surface no chart takes is `Unsettled(Surface)`, not dropped: a box whose
/// bottom is given as its plane's NURBS image (the same points, in the same uv), set on
/// another box's top. Every pair it is reported for has that reason, the bottom on the top
/// among them, and nothing is flush.
#[test]
fn a_face_on_a_nurbs_surface_is_unsettled() {
    let below = block(&at(0.0, 0.0, 0.0), [mm(4.0), mm(4.0), mm(1.0)], &doc()).unwrap();
    let above = block(&at(0.0, 0.0, 1.0), [mm(4.0), mm(4.0), mm(1.0)], &doc()).unwrap();
    let bottom = above.faces.bottom;
    let face = above.body.face(bottom).unwrap();
    let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    let mut draft = above.body.edit();
    draft
        .edit_face(bottom, |r| r.surface = Surface::Nurbs(Arc::new(image)))
        .unwrap();
    let (above_body, _) = draft.finish(&doc()).unwrap();
    let f = flush_contact(&below.body, &above_body, &mut budget(), &Stop::new()).unwrap();
    assert!(f.flush.is_empty(), "{f:?}");
    assert!(
        f.unsettled.iter().all(|u| u.why == FlushDoubt::Surface),
        "{f:?}"
    );
    assert!(
        f.unsettled
            .iter()
            .any(|u| u.a == below.faces.top && u.b == bottom),
        "{f:?}"
    );
}

/// A wedge 5 high over `(0, 0)`, `(6, 0)`, `(0, 6)`, its slanted wall held as a NURBS surface.
fn net_wedge() -> Brep {
    let corners = [(0.0, 0.0), (6.0, 0.0), (0.0, 6.0)].map(|(x, y)| Point2::new(x, y));
    let outline = (0..3)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 3]))
        .collect();
    let region = Region::new(outline, Vec::new(), doc().resolution()).unwrap();
    let wedge = extrude(
        &region,
        &at(0.0, 0.0, 0.0),
        Span::new(mm(0.0), mm(5.0)),
        &doc(),
    )
    .unwrap()
    .body;
    let slant = wedge
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                z.x.abs() > 0.5 && z.y.abs() > 0.5
            }
            _ => false,
        })
        .unwrap();
    let image = slant.surface().to_nurbs(&slant.uv_box().unwrap()).unwrap();
    let slant = slant.id();
    let mut draft = wedge.edit();
    draft
        .edit_face(slant, |r| r.surface = Surface::Nurbs(Arc::new(image)))
        .unwrap();
    draft.finish(&doc()).unwrap().0
}

/// A wedge's slanted wall held as a NURBS surface, and a box whose upright edge stands before
/// it, inside the wall's box: apart from it the pair is not flush, though no closed form reads
/// the surface; with the edge on the wall it stays unsettled.
#[test]
fn a_nurbs_face_proved_apart_from_a_face_in_its_box_is_not_flush() {
    let wedge = net_wedge();
    // the wall is x + y = 6: the box's edge at (c, c) is (2 c - 6) / sqrt(2) before it
    for (c, apart) in [(3.05, true), (3.0, false)] {
        let post = boxed([c, c, 1.0], [2.0, 2.0, 3.0]);
        let f = flush_contact(&wedge, &post, &mut budget(), &Stop::new()).unwrap();
        assert!(f.flush.is_empty(), "{c}: {f:?}");
        assert_eq!(f.unsettled.is_empty(), apart, "{c}: {f:?}");
    }
}

/// The same wall and boxes that near it at one point, a corner turned toward it: on the wall or
/// nearer it than the coincidence the pair stays unsettled, past the coincidence it is not flush.
/// Under a budget too small for the search, or a set stop, the call ends with that, and never
/// with the pair left out.
#[test]
fn a_corner_near_a_nurbs_face_is_settled_only_past_the_coincidence() {
    let wedge = net_wedge();
    let coin = doc().resolution().zone().mm();
    let n = Vec3::new(1.0, 1.0, 0.0);
    let n = n * (1.0 / n.length());
    // the box's diagonal along the wall's normal, its nearest corner `gap` before the wall
    let turned = |gap: f64| {
        let foot = Point3::new(3.0, 3.0, 2.5) + n * gap;
        let up = Vec3::new(0.0, 0.0, 1.0);
        let side = n.cross(up);
        let s = 1.0 / 3.0_f64.sqrt();
        let (a, b) = (2.0 / 6.0_f64.sqrt(), 1.0 / 2.0_f64.sqrt());
        let z = n * s + side * a;
        let x = n * s - side * (0.5 * a) - up * b;
        let f = Frame::new(foot, z, x).unwrap();
        block(&f, [mm(1.0); 3], &doc()).unwrap().body
    };
    for (gap, clear) in [
        (0.0, false),
        (0.5 * coin, false),
        (3.0 * coin, true),
        (1e-3, true),
        (0.2, true),
    ] {
        let f = flush_contact(&wedge, &turned(gap), &mut budget(), &Stop::new()).unwrap();
        assert!(f.flush.is_empty(), "{gap}: {f:?}");
        assert_eq!(f.unsettled.is_empty(), clear, "{gap}: {f:?}");
    }
    let near = turned(1e-3);
    let mut spent = budget();
    flush_contact(&wedge, &near, &mut spent, &Stop::new()).unwrap();
    for limit in 0..spent.used() {
        let got = flush_contact(&wedge, &near, &mut Budget::new(limit), &Stop::new());
        assert_eq!(got.unwrap_err(), BodyqError::Exhausted { limit });
    }
    let stop = Stop::new();
    stop.set();
    let got = flush_contact(&wedge, &near, &mut budget(), &stop);
    assert_eq!(got.unwrap_err(), BodyqError::Cancelled);
}

/// Pin #33702 (`issue_33609_flush_contact_requires_face_overlap`): faces on one plane turned
/// over each other are flush only over a positive area. On a 10 mm cube's top: boxes 10 and
/// 100 to the side, one touching along an edge and one at a corner, a box standing in a
/// plate's hole and two squares turned 45 degrees 0.2 apart (their axis boxes overlap) have
/// none. Bars crossing over `[1, 3]^2` are flush over 4 though no centroid or vertex of either
/// face is in the other; a post of radius 2 at `x = 11` over the cube's edge `x = 10` is
/// flush over the circular segment `4 acos(1/2) - sqrt(3) = 4 pi / 3 - sqrt(3)`, and one at
/// `x = 12`, tangent to the edge, is not.
#[test]
fn faces_on_one_plane_are_flush_only_over_a_positive_area() {
    let a = boxed([0.0; 3], [10.0; 3]);
    for o in [
        [20.0, 0.0, 10.0],
        [100.0, 0.0, 10.0],
        [10.0, 0.0, 10.0],
        [10.0, 10.0, 10.0],
    ] {
        assert!(run(&a, &boxed(o, [10.0; 3])).flush.is_empty(), "{o:?}");
    }
    // a 1 x 1 box standing in the plate's hole of radius 1, on the plate's top plane
    assert!(
        run(&plate(), &boxed([1.5, 1.5, 1.0], [1.0; 3]))
            .flush
            .is_empty()
    );
    // squares 4 x 4 turned 45 degrees about z, [-2, 2]^2 and [2.2, 6.2] x [-2, 2] in the turn
    let (c, s) = (
        core::f64::consts::FRAC_1_SQRT_2,
        core::f64::consts::FRAC_1_SQRT_2,
    );
    let turned = |x: f64, y: f64, z: f64| {
        let f = Frame::new(
            Point3::new(c * x - s * y, s * x + c * y, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(c, s, 0.0),
        )
        .unwrap();
        block(&f, [4.0, 4.0, 10.0].map(mm), &doc()).unwrap().body
    };
    assert!(
        run(&turned(-2.0, -2.0, 0.0), &turned(2.2, -2.0, 10.0))
            .flush
            .is_empty()
    );
    // bars crossing: [0, 10] x [1, 3] under [1, 3] x [0, 10]
    one(
        &run(
            &boxed([0.0, 1.0, 0.0], [10.0, 2.0, 10.0]),
            &boxed([1.0, 0.0, 10.0], [2.0, 10.0, 10.0]),
        ),
        4.0,
    );
    one(
        &run(&a, &post([11.0, 5.0, 10.0], 2.0, 5.0)),
        4.0 * PI / 3.0 - 3.0_f64.sqrt(),
    );
    assert!(run(&a, &post([12.0, 5.0, 10.0], 2.0, 5.0)).flush.is_empty());
}
