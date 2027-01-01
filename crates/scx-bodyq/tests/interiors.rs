// Written for solidcorex. Apache-2.0. Ports solidcore's `query/planar_disjoint.rs` tests (a
// certified interior-disjointness proof for planar solids): the pin asked "is the pair proved
// disjoint?"; here the question is `contact`'s `interiors`, and every expectation is the
// geometry's own answer (a volume shared, or none), never the pin's verdict names.
//! `contact`'s `interiors` against bodies whose shared volume is known: tenons in slots, bars
//! that cross with no vertex inside the other, bodies that coincide, rings of one material
//! whose boundaries are apart, and penetrations of a few resolutions.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{BodyqError, ContactError, Interiors, contact, round_range_along};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Short, Surface};
use scx_testkit::bodies::made::{
    Region, Segment, Span, block, bored_cone, cone, countersink, cylinder, extrude,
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

/// The square ring about the origin in z from `z0` up `h`: outer half-side `outer`, hole
/// half-side `inner`.
fn ring(outer: f64, inner: f64, z0: f64, h: f64) -> Brep {
    let square = |s: f64| {
        let p = Point2::new;
        vec![
            Segment::line(p(-s, -s), p(s, -s)),
            Segment::line(p(s, -s), p(s, s)),
            Segment::line(p(s, s), p(-s, s)),
            Segment::line(p(-s, s), p(-s, -s)),
        ]
    };
    let region = Region::new(square(outer), vec![square(inner)], doc().resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(z0), mm(z0 + h)),
        &doc(),
    )
    .unwrap()
    .body
}

/// A 50 x 50 x 10 plate from `(-20, -20, 0)` with a 10 x 10 square hole through it at the
/// origin: the pin's slotted plate.
fn slotted_plate() -> Brep {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(-20.0, -20.0), p(30.0, -20.0)),
        Segment::line(p(30.0, -20.0), p(30.0, 30.0)),
        Segment::line(p(30.0, 30.0), p(-20.0, 30.0)),
        Segment::line(p(-20.0, 30.0), p(-20.0, -20.0)),
    ];
    let hole = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc())
        .unwrap()
        .body
}

fn interiors(a: &Brep, b: &Brep) -> Interiors {
    let mut budget = Budget::new(5_000_000);
    contact(a, b, Aim::Against(1e-9), &mut budget, &Stop::new())
        .unwrap()
        .interiors
}

/// Whether the answer is a wrong one: a verdict the geometry contradicts. `Undecided` is
/// never wrong.
fn not_disjoint(a: &Brep, b: &Brep, what: &str) {
    assert_ne!(interiors(a, b), Interiors::Disjoint, "{what}");
    assert_ne!(interiors(b, a), Interiors::Disjoint, "{what} (reversed)");
}

fn not_overlap(a: &Brep, b: &Brep, what: &str) {
    assert_ne!(interiors(a, b), Interiors::Overlap, "{what}");
    assert_ne!(interiors(b, a), Interiors::Overlap, "{what} (reversed)");
}

/// A tenon exactly the slot's size sits in the slot: every wall touches, no volume is
/// shared. Lifting it by 30 micrometres moves its vertices off the slot's, not its walls. The
/// answer is never an overlap.
#[test]
fn a_tenon_the_size_of_its_slot_is_never_called_overlapping() {
    let plate = slotted_plate();
    for lift in [0.0, 3e-5, 2.0] {
        let tenon = boxed([0.0, 0.0, lift], [10.0, 10.0, 10.0]);
        not_overlap(&plate, &tenon, &format!("lift {lift}"));
    }
}

/// The same pair, and the slab by which a tenon pushed into the wall by `depth` overlaps the
/// plate (`depth x 10 x 10`): never called disjoint, at every depth from half a millimetre to
/// a hundredth of a micrometre above the resolution.
#[test]
fn a_tenon_pushed_into_the_wall_is_never_called_disjoint() {
    let plate = slotted_plate();
    for depth in [0.5, 1e-2, 1e-3, 1e-4, 3e-5] {
        let tenon = boxed([-depth, 0.0, 0.0], [10.0, 10.0, 10.0]);
        not_disjoint(&plate, &tenon, &format!("depth {depth}"));
    }
}

/// Two boxes sunk into each other by half a micrometre share a slab thinner than the
/// document's coincidence: the interiors "touch at most" (the module's words), so the answer
/// is `Disjoint`. Pulled 0, 30 micrometres or 1 apart (and 30 micrometres off in z) they are
/// disjoint without doubt.
#[test]
fn a_pair_overlapping_by_less_than_the_coincidence_only_touches() {
    let a = boxed([0.0; 3], [10.0; 3]);
    let sunk = boxed([10.0 - 5e-7, 0.0, 0.0], [10.0; 3]);
    assert_eq!(interiors(&a, &sunk), Interiors::Disjoint);
    for gap in [0.0, 3e-5, 1.0] {
        let beside = boxed([10.0 + gap, 0.0, 3e-5], [10.0; 3]);
        assert_eq!(interiors(&a, &beside), Interiors::Disjoint, "gap {gap}");
        assert_eq!(interiors(&beside, &a), Interiors::Disjoint, "gap {gap}");
    }
}

/// Two bars cross in a plus: no vertex of either lies inside the other and no edge of one
/// pierces a face of the other, yet the volume where they cross is 4 x 4 x 5.
#[test]
fn bars_crossing_with_no_vertex_inside_the_other_overlap() {
    let a = boxed([-10.0, -2.0, 0.0], [20.0, 4.0, 5.0]);
    let b = boxed([-2.0, -10.0, -1.0], [4.0, 20.0, 7.0]);
    assert_eq!(interiors(&a, &b), Interiors::Overlap);
    // asked the other way round the answer is never a disjointness
    assert_ne!(interiors(&b, &a), Interiors::Disjoint);
}

/// A body against its own copy: every face is coincident with a face of the other, and the
/// whole volume is shared.
#[test]
fn a_body_against_its_copy_overlaps_it() {
    let a = boxed([0.0; 3], [10.0; 3]);
    assert_eq!(
        interiors(&a, &boxed([0.0; 3], [10.0; 3])),
        Interiors::Overlap
    );
}

/// Bodies set clear of each other, curved or ring-shaped: no volume is shared and none is
/// claimed. A cylinder on the far side of a box's wall; a wide ring about a narrow one.
#[test]
fn bodies_set_clear_of_each_other_are_disjoint() {
    let a = boxed([0.0; 3], [10.0; 3]);
    let clear = cylinder(&at(-3.0, 5.0, 0.0), mm(2.0), mm(10.0), &doc())
        .unwrap()
        .body;
    assert_eq!(interiors(&a, &clear), Interiors::Disjoint);
    let loose = ring(1.5, 0.5, 0.0, 5.0);
    let wide = ring(9.0, 6.0, 0.0, 5.0);
    assert_eq!(interiors(&wide, &loose), Interiors::Disjoint);
}

/// Overlaps scx cannot prove, and says so: a cylinder through a box's wall (a half cylinder
/// shared), two square rings of one axis whose boundaries are 1 apart yet whose walls share
/// the band from 2 to 3, and two bars that cross with their ends at different heights. None
/// is called disjoint.
#[test]
fn overlaps_it_cannot_prove_are_not_called_disjoint() {
    let a = boxed([0.0; 3], [10.0; 3]);
    let cyl = cylinder(&at(0.0, 5.0, 0.0), mm(2.0), mm(10.0), &doc())
        .unwrap()
        .body;
    not_disjoint(&a, &cyl, "a cylinder through a wall");
    not_disjoint(
        &ring(4.0, 2.0, 0.0, 5.0),
        &ring(3.0, 1.0, 0.0, 5.0),
        "rings with apart boundaries",
    );
    not_disjoint(
        &boxed([-10.0, -2.0, 0.0], [20.0, 4.0, 5.0]),
        &boxed([-2.0, -10.0, 1.0], [4.0, 20.0, 2.0]),
        "bars crossing inside each other's height",
    );
}

/// Limitation: the proof of an overlap by a shared point finds none where the faces of the two
/// bodies cross with no vertex inside either and no probe beside the nearest pair works, so the
/// answer is `Undecided` for each of the next four.
const NO_POINT: &str = "the overlap has a shared point";

/// A cylinder through a box's wall shares a half cylinder.
#[test]
#[ignore = "interiors answers Undecided where a shared point exists but no vertex of either body is in the other"]
fn a_cylinder_through_a_walls_overlap_is_proved() {
    let a = boxed([0.0; 3], [10.0; 3]);
    let cyl = cylinder(&at(0.0, 5.0, 0.0), mm(2.0), mm(10.0), &doc())
        .unwrap()
        .body;
    assert_eq!(interiors(&a, &cyl), Interiors::Overlap, "{NO_POINT}");
}

/// Two square rings of one axis share the band from 2 to 3.
#[test]
fn rings_sharing_a_wall_are_proved_to_overlap() {
    assert_eq!(
        interiors(&ring(4.0, 2.0, 0.0, 5.0), &ring(3.0, 1.0, 0.0, 5.0)),
        Interiors::Overlap
    );
}

/// Bars that cross, the second with its ends inside the first's height, either way round, and
/// the first pair of bars the other way round.
#[test]
fn crossing_bars_are_proved_to_overlap_either_way_round() {
    let bar = boxed([-10.0, -2.0, 0.0], [20.0, 4.0, 5.0]);
    let low = boxed([-2.0, -10.0, 1.0], [4.0, 20.0, 2.0]);
    assert_eq!(interiors(&bar, &low), Interiors::Overlap, "low");
    assert_eq!(interiors(&low, &bar), Interiors::Overlap, "low, reversed");
    let b = boxed([-2.0, -10.0, -1.0], [4.0, 20.0, 7.0]);
    assert_eq!(interiors(&b, &bar), Interiors::Overlap, "through, reversed");
}

/// A tenon sunk into a slot's wall by `depth` shares `depth x 10 x 10` with the plate.
#[test]
fn a_tenon_sunk_into_the_wall_is_proved_to_overlap() {
    let plate = slotted_plate();
    for depth in [0.5, 1e-2, 1e-3, 1e-4] {
        let tenon = boxed([-depth, 0.0, 0.0], [10.0, 10.0, 10.0]);
        assert_eq!(
            interiors(&plate, &tenon),
            Interiors::Overlap,
            "depth {depth}"
        );
    }
}

/// Limitation: a tenon exactly in its slot touches the plate on four walls and shares no
/// volume, but the plate is not convex, so no plane separates the two and the answer is
/// `Undecided`.
#[test]
fn a_tenon_the_size_of_its_slot_only_touches_the_plate() {
    let plate = slotted_plate();
    for lift in [0.0, 3e-5, 2.0] {
        let tenon = boxed([0.0, 0.0, lift], [10.0, 10.0, 10.0]);
        assert_eq!(
            interiors(&plate, &tenon),
            Interiors::Disjoint,
            "lift {lift}"
        );
    }
}

/// A 40 x 40 x 10 plate about the z axis with a bore of radius `r` through it.
fn bored_plate(r: f64) -> Brep {
    let p = Point2::new;
    let rect = vec![
        Segment::line(p(-20.0, -20.0), p(20.0, -20.0)),
        Segment::line(p(20.0, -20.0), p(20.0, 20.0)),
        Segment::line(p(20.0, 20.0), p(-20.0, 20.0)),
        Segment::line(p(-20.0, 20.0), p(-20.0, -20.0)),
    ];
    let hole = vec![Segment::circle(p(0.0, 0.0), r, Sense::Forward)];
    let region = Region::new(rect, vec![hole], doc().resolution()).unwrap();
    extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc())
        .unwrap()
        .body
}

/// A peg of radius `r` on the z axis from `z0` up `h`.
fn peg(r: f64, z0: f64, h: f64) -> Brep {
    cylinder(&at(0.0, 0.0, z0), mm(r), mm(h), &doc())
        .unwrap()
        .body
}

/// The pin's #23563: a peg seated flush in its bore shares no volume with the plate, and only
/// the bore's cylinder (the peg in `r <= 5`, the plate in `r >= 5`) proves it: no plane
/// separates them. Flush with the plate's faces, standing out of both, and sunk into it.
#[test]
fn a_peg_flush_in_its_bore_is_proved_apart_by_the_bores_cylinder() {
    let plate = bored_plate(5.0);
    for (z0, h) in [(0.0, 10.0), (-5.0, 20.0), (2.0, 3.0)] {
        let pin = peg(5.0, z0, h);
        assert_eq!(
            interiors(&plate, &pin),
            Interiors::Disjoint,
            "z0 {z0} h {h}"
        );
        assert_eq!(
            interiors(&pin, &plate),
            Interiors::Disjoint,
            "z0 {z0} h {h}, reversed"
        );
    }
}

/// A round plate (a ring) about the bore's axis: its outer wall is a cylinder too, proved
/// outside the bore's by its radius.
#[test]
fn a_peg_flush_in_a_rings_bore_is_proved_apart() {
    let p = Point2::new;
    let region = Region::new(
        vec![Segment::circle(p(0.0, 0.0), 12.0, Sense::Forward)],
        vec![vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)]],
        doc().resolution(),
    )
    .unwrap();
    let ring = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc())
        .unwrap()
        .body;
    assert_eq!(interiors(&ring, &peg(5.0, -1.0, 12.0)), Interiors::Disjoint);
}

/// A peg wider than its bore by a few resolutions shares a thin tube with the plate: never
/// called disjoint, either way round.
#[test]
fn a_peg_wider_than_its_bore_is_never_called_apart() {
    let plate = bored_plate(5.0);
    for over in [1e-2, 1e-3, 1e-4] {
        not_disjoint(&plate, &peg(5.0 + over, 0.0, 10.0), "a peg over its bore");
    }
}

/// The pin's `coaxial_dowel_pin_in_matching_bore_certifies_disjoint_and_rejects_interference`
/// (#23563): a 40 x 40 x 10 plate with a bore of radius 3 at the origin and a hole of radius 2
/// at x 12. A dowel of radius 3 through the bore is apart; one of radius 3.01, or 5e-4 off the
/// axis, shares a sliver with the plate and is never called apart. A dowel tangent to a side
/// plate's face is apart; one biting it by 1e-4 is never called apart.
#[test]
fn a_dowel_in_its_bore_is_apart_and_one_oversized_or_off_axis_is_not() {
    let p = Point2::new;
    let rect = vec![
        Segment::line(p(-20.0, -20.0), p(20.0, -20.0)),
        Segment::line(p(20.0, -20.0), p(20.0, 20.0)),
        Segment::line(p(20.0, 20.0), p(-20.0, 20.0)),
        Segment::line(p(-20.0, 20.0), p(-20.0, -20.0)),
    ];
    let holes = vec![
        vec![Segment::circle(p(0.0, 0.0), 3.0, Sense::Forward)],
        vec![Segment::circle(p(12.0, 0.0), 2.0, Sense::Forward)],
    ];
    let region = Region::new(rect, holes, doc().resolution()).unwrap();
    let plate = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc())
        .unwrap()
        .body;
    let dowel = |x: f64, r: f64, z0: f64, h: f64| {
        cylinder(&at(x, 0.0, z0), mm(r), mm(h), &doc())
            .unwrap()
            .body
    };
    assert_eq!(
        interiors(&plate, &dowel(0.0, 3.0, -5.0, 20.0)),
        Interiors::Disjoint
    );
    not_disjoint(&plate, &dowel(0.0, 3.01, -5.0, 20.0), "an oversized dowel");
    not_disjoint(
        &plate,
        &dowel(5e-4, 3.0, -5.0, 20.0),
        "a dowel off its axis",
    );
    let side = boxed([0.0, -20.0, 0.0], [10.0, 40.0, 10.0]);
    assert_eq!(
        interiors(&side, &dowel(13.0, 3.0, -2.0, 14.0)),
        Interiors::Disjoint
    );
    not_disjoint(
        &side,
        &dowel(13.0 - 1e-4, 3.0, -2.0, 14.0),
        "a dowel biting a side plate",
    );
}

/// A 100 x 100 x 12 plate from `(-40, -40, 0)` with an 18 x 18 window at the origin and two
/// bolt holes of radius 3 at `(-20, 9)` and `(38, 9)`, well clear of the window.
fn windowed_plate() -> Brep {
    let p = Point2::new;
    let square = |x0: f64, y0: f64, s: f64| {
        vec![
            Segment::line(p(x0, y0), p(x0 + s, y0)),
            Segment::line(p(x0 + s, y0), p(x0 + s, y0 + s)),
            Segment::line(p(x0 + s, y0 + s), p(x0, y0 + s)),
            Segment::line(p(x0, y0 + s), p(x0, y0)),
        ]
    };
    let holes = vec![
        square(0.0, 0.0, 18.0),
        vec![Segment::circle(p(-20.0, 9.0), 3.0, Sense::Forward)],
        vec![Segment::circle(p(38.0, 9.0), 3.0, Sense::Forward)],
    ];
    let region = Region::new(square(-40.0, -40.0, 100.0), holes, doc().resolution()).unwrap();
    extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(12.0)), &doc())
        .unwrap()
        .body
}

/// The pin's `flush_tenon_in_window_of_plate_with_bolt_holes_is_certified_disjoint`: the
/// plate's round holes are outside the overlap, so its planar proof leaves their loops out;
/// an 18 mm tenon flush in the window shares no volume, one pushed 0.05 into a wall does.
#[test]
fn a_tenon_flush_in_a_window_of_a_plate_with_bolt_holes_only_touches_it() {
    let plate = windowed_plate();
    let tenon = boxed([0.0, 0.0, 3e-5], [18.0, 18.0, 12.0]);
    assert_eq!(interiors(&plate, &tenon), Interiors::Disjoint);
    let pushed = boxed([-0.05, 0.0, 0.0], [18.0, 18.0, 12.0]);
    assert_eq!(interiors(&plate, &pushed), Interiors::Overlap);
}

/// A rod and a frustum standing on a cube, the seam on three sides, with the axes as written and at
/// an angle to the coordinates, near and 1000 mm out: they only touch, however they lie. By their
/// axis they reach from the cube's top up, where each coordinate taken by itself says that they
/// reach into it (issue 1059). Set a hundredth into the top they are never called apart.
#[test]
fn a_rod_standing_on_a_cube_at_an_angle_only_touches_it() {
    let tilted = (Vec3::new(0.3, -0.5, 0.8), Vec3::new(0.7, 0.6, 0.1));
    for (origin, (z, x)) in [
        ([0.0; 3], (Vec3::Z, Vec3::X)),
        ([0.0; 3], tilted),
        ([600.0, -640.0, 480.0], tilted),
    ] {
        let own = Frame::new(Point3::from_array(origin), z, x).unwrap();
        let place = |p: [f64; 3], x: [f64; 2]| {
            let dir = |d: [f64; 3]| {
                let (x, y, z): (Vec3, Vec3, Vec3) =
                    (own.x().into(), own.y().into(), own.z().into());
                x * d[0] + y * d[1] + z * d[2]
            };
            Frame::new(
                own.origin() + dir(p),
                own.z().into(),
                dir([x[0], x[1], 0.0]),
            )
            .unwrap()
        };
        let cube = block(&place([0.0; 3], [1.0, 0.0]), [mm(10.0); 3], &doc())
            .unwrap()
            .body;
        for seam in [[1.0, 0.0], [0.0, 1.0], [-0.6, 0.8]] {
            for (foot, touches) in [(10.0, true), (9.99, false)] {
                let f = place([5.0, 5.0, foot], seam);
                let rod = cylinder(&f, mm(2.0), mm(3.0), &doc()).unwrap().body;
                let frustum = cone(&f, [mm(2.0), mm(1.0)], mm(3.0), &doc()).unwrap().body;
                for body in [rod, frustum] {
                    if !touches {
                        not_disjoint(&cube, &body, "sunk");
                        continue;
                    }
                    assert_eq!(interiors(&cube, &body), Interiors::Disjoint);
                    assert_eq!(interiors(&body, &cube), Interiors::Disjoint);
                    let up: Vec3 = own.z().into();
                    let level = up.dot(own.origin().to_vec()) + foot;
                    let mut round = 0;
                    for face in body.faces() {
                        let Some(r) = round_range_along(face, up) else {
                            continue;
                        };
                        round += 1;
                        assert!((r.lo - level).abs() < 1e-9, "{r:?} from {level}");
                        assert!((r.hi - level - 3.0).abs() < 1e-9, "{r:?} from {level}");
                    }
                    assert_eq!(round, 1);
                }
            }
        }
    }
}

/// The range by the axis holds the face in every direction: points of a rod's and a frustum's wall
/// all round and at all heights lie in it, and of a bore's and a countersink's, whose heights run
/// down their frames' axes.
#[test]
fn the_range_of_a_round_face_by_its_axis_holds_the_face() {
    let f = Frame::new(
        Point3::new(3.0, -7.0, 11.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(0.7, 0.6, 0.1),
    )
    .unwrap();
    let rod = cylinder(&f, mm(2.0), mm(3.0), &doc()).unwrap().body;
    let frustum = cone(&f, [mm(2.0), mm(0.5)], mm(3.0), &doc()).unwrap().body;
    let bored = bored_cone(&f, mm(4.0), mm(1.0), mm(3.0), &doc()).unwrap();
    let sunk = countersink(&f, [mm(2.0), mm(1.0)], mm(3.0), mm(5.0), &doc());
    let sunk = sunk.unwrap().body;
    let mut turned = [0; 2];
    // a mirrored one keeps its frame, and its heights run the other way
    let mirrored = |b: &Brep| {
        let mirror = Affine::reflection(f.origin(), Vec3::new(1.0, 1.0, 2.0)).unwrap();
        let mut d = b.edit();
        d.transform(&mirror, &doc()).unwrap();
        d.finish(&doc()).unwrap().0
    };
    for (body, walls) in [
        (mirrored(&rod), 1),
        (mirrored(&frustum), 1),
        (rod, 1),
        (frustum, 1),
        (bored, 2),
        (sunk, 2),
    ] {
        for face in body.faces() {
            match face.surface() {
                Surface::Cylinder(c) if c.sense() == Sense::Reversed => turned[0] += 1,
                Surface::Cone(c) if c.sense() == Sense::Reversed => turned[1] += 1,
                _ => {}
            }
        }
        for d in [
            Vec3::X,
            Vec3::new(0.0, -2.0, 0.0),
            Vec3::new(0.4, 0.1, -0.7),
            f.x().into(),
            f.z().into(),
        ] {
            let mut read = 0;
            for face in body.faces() {
                let Some(r) = round_range_along(face, d) else {
                    continue;
                };
                let uv = face.uv_box().unwrap();
                for i in 0..=16 {
                    for j in 0..=4 {
                        let (s, t) = (f64::from(i) / 16.0, f64::from(j) / 4.0);
                        let (lo, hi) = (uv.min(), uv.max());
                        let at = Point2::new(lo.x + s * (hi.x - lo.x), lo.y + t * (hi.y - lo.y));
                        let z = d.dot(face.surface().point(at).to_vec());
                        assert!(r.lo <= z && z <= r.hi, "{z} in {r:?}");
                        read += 1;
                    }
                }
            }
            assert_eq!(read, 85 * walls);
        }
    }
    assert_eq!(turned, [2; 2]);
}

/// Two boxes of flat nets, one standing on the other inside its edges, are proved apart as two of
/// planes are, wherever the search for their nearest points ends: at up to the coincidence off or in,
/// and not when sunk by twice that (issue 3991).
#[test]
fn boxes_of_flat_nets_standing_on_each_other_are_disjoint() {
    let net = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let big = boxed([0.0; 3], [20.0, 20.0, 10.0]);
    for (off, apart) in [
        (0.0, true),
        (1e-5, true),
        (-1e-5, true),
        (-2e-5, false),
        (-1e-2, false),
    ] {
        for at in [[5.0, 5.0], [1.0, 9.0], [0.5, 0.5]] {
            let small = boxed([at[0], at[1], 10.0 + off], [10.0; 3]);
            for (a, b) in [
                (big.clone(), small.clone()),
                (net(&big), small.clone()),
                (big.clone(), net(&small)),
                (net(&big), net(&small)),
            ] {
                for (x, y) in [(&a, &b), (&b, &a)] {
                    if apart {
                        assert_eq!(interiors(x, y), Interiors::Disjoint, "{off} {at:?}");
                    } else {
                        not_disjoint(x, y, &format!("{off} {at:?}"));
                    }
                }
            }
        }
    }
}

/// Bars of flat nets laid across each other and sunk by the resolution: a search given just the work it
/// takes tells they are apart, one short of it says it ran out, and one told to stop says that.
#[test]
fn a_search_at_the_resolution_cut_short_is_no_answer() {
    let net = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let a = net(&boxed([0.0, -5.0, 0.0], [20.0, 10.0, 10.0]));
    let b = net(&boxed([5.0, -10.0, 10.0 - 1e-5], [10.0, 20.0, 10.0]));
    let ask = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let got = contact(&a, &b, Aim::Against(1e-9), &mut budget, stop);
        (got.map(|c| c.interiors), budget.used())
    };
    let ran_out = |e: &ContactError| {
        matches!(
            e,
            ContactError::Short {
                why: Short::Exhausted(_),
                ..
            } | ContactError::Query(BodyqError::Exhausted { .. })
        )
    };
    let (told, used) = ask(5_000_000, &Stop::new());
    assert_eq!(told.unwrap(), Interiors::Disjoint);
    assert_eq!(ask(used, &Stop::new()).0.unwrap(), Interiors::Disjoint);
    for short in 1..=used.min(60) {
        let got = ask(used - short, &Stop::new()).0.unwrap_err();
        assert!(ran_out(&got), "{short} short: {got:?}");
    }
    let stop = Stop::new();
    stop.set();
    let got = ask(5_000_000, &stop).0.unwrap_err();
    assert!(
        matches!(
            got,
            ContactError::Short {
                why: Short::Stopped,
                ..
            } | ContactError::Query(BodyqError::Cancelled)
        ),
        "{got:?}"
    );
}
