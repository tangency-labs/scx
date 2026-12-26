// Written for solidcorex. Apache-2.0.
//! The datum system against values worked out by hand: each kind of list with the motions it
//! leaves by name, the frame's origin and axes, the tolerance's edge and the refusals. The
//! counts against the exact rank of the equations are in `tests/datum_system_truth.rs`.

use super::*;
use crate::geom::datum::{plane_new, three_planes, unit_or_no_direction};
use scx_num::fmath;
use scx_num::tol::MODEL_SIZE_ESTIMATE;
use scx_num::{Length, Resolution};

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

const X: Vec3 = Vec3::X;
const Y: Vec3 = Vec3::Y;
const Z: Vec3 = Vec3::Z;

fn plane(at: Point3, normal: Vec3) -> DatumReference {
    DatumReference::Plane(plane_from_normal(at, normal).expect("a plane"))
}

fn axis(at: Point3, direction: Vec3) -> DatumReference {
    DatumReference::Axis(Line::new(at, direction).expect("an axis"))
}

fn point(x: f64, y: f64, z: f64) -> DatumReference {
    DatumReference::Point(p(x, y, z))
}

/// The plane z = 0, and the axis square to it through (10, 20, 0).
fn ground() -> DatumReference {
    plane(Point3::ORIGIN, Z)
}

fn hole() -> DatumReference {
    axis(p(10.0, 20.0, 0.0), Z)
}

fn tol() -> Tolerances {
    Tolerances::of_model(Resolution::DEFAULT, Length::from_mm(MODEL_SIZE_ESTIMATE))
}

fn system(references: &[DatumReference]) -> DatumSystem {
    datum_system(references, &tol()).expect("a datum system")
}

fn refusal(references: &[DatumReference]) -> DatumSystemError {
    datum_system(references, &tol()).expect_err("the list should be refused")
}

fn counts(system: &DatumSystem) -> Vec<usize> {
    system.taken.iter().map(|m| m.count()).collect()
}

/// Asserts what each reference takes, by count, and what is left, by name.
fn assert_takes(references: &[DatumReference], taken: &[usize], left: &[Motion]) {
    let s = system(references);
    assert_eq!(counts(&s), taken, "{references:?}");
    assert_eq!(s.left, Motions::of(left), "{references:?}");
}

fn assert_near(actual: Vec3, expected: Vec3, eps: f64) {
    assert!(
        (actual - expected).length() <= eps,
        "{actual:?} is not {expected:?} within {eps:e}"
    );
}

/// Asserts a frame's origin and its x and z axes.
fn assert_frame(references: &[DatumReference], origin: Point3, x: Vec3, z: Vec3) {
    let f = system(references).frame;
    assert_near(f.origin().to_vec(), origin.to_vec(), 1e-12);
    assert_near(*f.x(), x * (1.0 / x.length()), 1e-14);
    assert_near(*f.z(), z * (1.0 / z.length()), 1e-14);
}

/// How far `at` stands from the third axis of `system`.
fn offset(system: &DatumSystem, at: Point3) -> f64 {
    let local = system.frame.to_local(at);
    fmath::hypot(local.x, local.y)
}

/// Every row of the issue's table: the counts and the free motions, by name.
#[test]
fn the_table_of_lists() {
    use Motion::{Shift, Turn};
    let (wall, side) = (plane(Point3::ORIGIN, X), plane(Point3::ORIGIN, Y));
    assert_takes(&[ground(), wall, side], &[3, 2, 1], &[]);
    assert_takes(&[ground(), hole()], &[3, 2], &[Turn(Axis::Z)]);
    assert_takes(&[hole(), ground()], &[4, 1], &[Turn(Axis::Z)]);
    let second_hole = axis(p(60.0, 20.0, 0.0), Z);
    assert_takes(&[ground(), hole(), second_hole], &[3, 2, 1], &[]);
    let lying = axis(p(0.0, 7.0, 3.0), X);
    assert_takes(&[ground(), lying], &[3, 2], &[Shift(Axis::X)]);
    assert_takes(&[hole()], &[4], &[Shift(Axis::Z), Turn(Axis::Z)]);
    let three_turns = [Turn(Axis::X), Turn(Axis::Y), Turn(Axis::Z)];
    assert_takes(&[point(1.0, 2.0, 3.0)], &[3], &three_turns);
    assert_takes(&[point(1.0, 2.0, 3.0), hole()], &[3, 3], &[]);
}

/// The lists the table leaves out.
#[test]
fn the_lists_beside_the_table() {
    use Motion::{Shift, Turn};
    let (wall, turn) = (plane(Point3::ORIGIN, X), [Turn(Axis::Z)]);
    assert_takes(
        &[ground()],
        &[3],
        &[Shift(Axis::X), Shift(Axis::Y), Turn(Axis::Z)],
    );
    assert_takes(&[ground(), wall], &[3, 2], &[Shift(Axis::Y)]);
    assert_takes(&[ground(), point(1.0, 2.0, 3.0)], &[3, 2], &turn);
    // an axis at a slant to the plane, either first
    let slant = axis(p(0.0, 0.0, 5.0), v(0.0, 1.0, 1.0));
    assert_takes(&[ground(), slant], &[3, 3], &[]);
    assert_takes(&[slant, ground()], &[4, 2], &[]);
    // an axis and a plane along it
    assert_takes(&[hole(), wall], &[4, 1], &[Shift(Axis::Z)]);
    // two axes: parallel, crossing, missing each other
    let beside = axis(p(60.0, 20.0, 0.0), -Z);
    assert_takes(&[hole(), beside], &[4, 1], &[Shift(Axis::Z)]);
    assert_takes(&[hole(), axis(p(0.0, 20.0, 7.0), X)], &[4, 2], &[]);
    assert_takes(&[hole(), axis(p(0.0, 25.0, 7.0), X)], &[4, 2], &[]);
    // a point on the axis, and one off it, either first
    let on = point(10.0, 20.0, 33.0);
    assert_takes(&[hole(), on], &[4, 1], &turn);
    assert_takes(&[on, hole()], &[3, 2], &turn);
    assert_takes(&[hole(), point(11.0, 20.0, 33.0)], &[4, 2], &[]);
    // points
    let (a, b) = (point(1.0, 1.0, 1.0), point(4.0, 1.0, 1.0));
    assert_takes(&[a, b], &[3, 2], &turn);
    assert_takes(&[a, b, point(0.0, 5.0, 1.0)], &[3, 2, 1], &[]);
    // a point, then a plane that need not hold it, then what stops the turn
    assert_takes(&[a, ground()], &[3, 2], &turn);
    assert_takes(&[a, ground(), wall], &[3, 2, 1], &[]);
    // a shift left, stopped by each kind
    for last in [plane(p(0.0, 9.0, 0.0), Y), slant, a] {
        assert_takes(&[ground(), wall, last], &[3, 2, 1], &[]);
    }
}

/// The motions a reference takes are named, not only counted.
#[test]
fn what_each_reference_takes_by_name() {
    use Motion::{Shift, Turn};
    let s = system(&[ground(), hole(), axis(p(60.0, 20.0, 0.0), Z)]);
    let named = [
        Motions::of(&[Shift(Axis::Z), Turn(Axis::X), Turn(Axis::Y)]),
        Motions::of(&[Shift(Axis::X), Shift(Axis::Y)]),
        Motions::of(&[Turn(Axis::Z)]),
    ];
    assert_eq!(s.taken, named);
    assert_eq!(
        format!("{:?}", s.taken[0]),
        "{Shift(Z), Turn(X), Turn(Y)}",
        "a set shows its motions"
    );
}

/// A drawing's order matters: A is the plane z = 0, B a hole through (10, 20, 0) leaning 0.1°
/// from square toward +x. (10, 20, 100) lies on the third axis of A, B, and 100 sin 0.1° from
/// that of B, A.
#[test]
fn swapping_two_references_moves_the_third_axis() {
    let lean = 0.1_f64.to_radians();
    let leaning = axis(
        p(10.0, 20.0, 0.0),
        v(fmath::sin(lean), 0.0, fmath::cos(lean)),
    );
    let at = p(10.0, 20.0, 100.0);
    let ab = system(&[ground(), leaning]);
    let ba = system(&[leaning, ground()]);
    assert!(offset(&ab, at) <= 1e-12, "{}", offset(&ab, at));
    let truth = 100.0 * fmath::sin(lean);
    assert!((offset(&ba, at) - truth).abs() <= 1e-12);
    assert!((offset(&ba, at) - 0.174533).abs() <= 5e-7);
    // both are seated on the same point, and the leaning hole leaves nothing in either order
    for s in [&ab, &ba] {
        assert_near(s.frame.origin().to_vec(), v(10.0, 20.0, 0.0), 1e-12);
        assert_eq!(s.left, Motions::NONE);
    }
    assert_eq!((counts(&ab), counts(&ba)), (vec![3, 3], vec![4, 2]));
}

/// After the plane z = 0, a hole at (10, 20) and one at (60, 20): the origin on the first hole,
/// the first axis toward the second. A second hole that leans a little keeps that axis, however
/// it leans.
#[test]
fn two_holes_give_the_origin_and_the_first_axis() {
    let at = p(10.0, 20.0, 0.0);
    assert_frame(&[ground(), hole(), axis(p(60.0, 20.0, 0.0), Z)], at, X, Z);
    // given by a point below, and the other way round
    assert_frame(&[ground(), hole(), axis(p(60.0, 20.0, -9.0), -Z)], at, X, Z);
    let lean = fmath::sin(0.1_f64.to_radians());
    for d in [v(lean, 0.0, 1.0), v(0.0, lean, 1.0), v(-lean, lean, -1.0)] {
        assert_frame(&[ground(), hole(), axis(p(60.0, 20.0, 0.0), d)], at, X, Z);
    }
}

/// The frame's rule, list by list: z the first direction, x the next, the origin where they
/// meet.
#[test]
fn origins_and_axes() {
    let (wall, side) = (plane(p(3.0, 0.0, 0.0), X), plane(p(0.0, -4.0, 0.0), Y));
    assert_frame(&[ground(), wall, side], p(3.0, -4.0, 0.0), X, Z);
    assert_frame(&[side, ground(), wall], p(3.0, -4.0, 0.0), Z, Y);
    // a leaning second plane: x is its normal's part in the first
    let leaning = plane(p(3.0, 0.0, 0.0), v(2.0, 0.0, 1.0));
    assert_frame(&[ground(), leaning, side], p(3.0, -4.0, 0.0), X, Z);
    // the free shift keeps the origin by the first plane's own point
    let ground_at = plane(p(8.0, 9.0, 0.0), Z);
    assert_frame(&[ground_at, wall], p(3.0, 9.0, 0.0), X, Z);
    let lying = axis(p(-50.0, 7.0, 3.0), X);
    assert_frame(&[ground_at, lying], p(8.0, 7.0, 0.0), X, Z);
    assert_frame(&[ground_at, lying, wall], p(3.0, 7.0, 0.0), X, Z);
    // an axis first, its own point kept while it may shift
    let shaft = axis(p(1.0, 2.0, 30.0), Z);
    assert_frame(&[shaft, wall], p(1.0, 2.0, 30.0), X, Z);
    assert_frame(&[shaft, axis(p(1.0, 9.0, 0.0), Z)], p(1.0, 2.0, 30.0), Y, Z);
    assert_frame(&[shaft, wall, ground()], p(1.0, 2.0, 0.0), X, Z);
    assert_frame(&[shaft, point(1.0, 9.0, 5.0)], p(1.0, 2.0, 5.0), Y, Z);
    // two axes that cross, and two that miss each other by 6: on the first, nearest the second
    assert_frame(
        &[shaft, axis(p(5.0, 2.0, 7.0), -X)],
        p(1.0, 2.0, 7.0),
        -X,
        Z,
    );
    assert_frame(
        &[shaft, axis(p(5.0, 8.0, 7.0), -X)],
        p(1.0, 2.0, 7.0),
        -X,
        Z,
    );
    // a point first: the origin, whatever follows
    let at = p(1.0, 2.0, 3.0);
    let first = DatumReference::Point(at);
    assert_frame(&[first, axis(p(0.0, 9.0, 3.0), X)], at, Y, X);
    assert_frame(&[first, ground(), side], at, Y, Z);
    assert_frame(
        &[first, point(1.0, 2.0, 8.0), point(1.0, -7.0, 0.0)],
        at,
        -Y,
        Z,
    );
    // the turn stopped by a cross hole that meets the axis: its direction gives x
    let cross = axis(p(10.0, 20.0, 30.0), Y);
    assert_frame(&[ground(), hole(), cross], p(10.0, 20.0, 0.0), Y, Z);
    // an axis at 45° to z counts by its direction too, wherever it meets the plane z = 0
    for at in [p(10.0, 0.0, 20.0), p(50.0, 20.0, 0.0)] {
        let slant = axis(at, v(0.0, 1.0, 1.0));
        assert_frame(&[ground(), hole(), slant], p(10.0, 20.0, 0.0), Y, Z);
    }
    // while the turn is free, x is the plane's
    let turned = plane_new(p(0.0, 0.0, 0.0), Z, v(3.0, 4.0, 0.0)).expect("a plane");
    let turned = DatumReference::Plane(turned);
    let x = v(3.0, 4.0, 0.0);
    assert_frame(&[turned, hole()], p(10.0, 20.0, 0.0), x, Z);
    assert_frame(&[hole(), turned], p(10.0, 20.0, 0.0), x, Z);
    assert_frame(&[turned, point(1.0, 2.0, 3.0)], p(1.0, 2.0, 0.0), x, Z);
    assert_frame(&[point(1.0, 2.0, 3.0), turned], p(1.0, 2.0, 3.0), x, Z);
}

/// Three planes meet where [`three_planes`] says, in any order.
#[test]
fn three_planes_meet_at_the_datum_point() {
    let planes = [
        plane_from_normal(p(1.0, 0.0, 2.0), v(1.0, 2.0, 3.0)).expect("a plane"),
        plane_from_normal(p(0.0, 5.0, 0.0), v(-2.0, 1.0, 0.5)).expect("a plane"),
        plane_from_normal(p(0.0, 0.0, -4.0), v(0.3, -1.0, 2.0)).expect("a plane"),
    ];
    let [a, b, c] = &planes;
    let truth = three_planes(a, b, c, &tol()).expect("a point");
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let s = system(&order.map(|i| DatumReference::Plane(planes[i])));
        assert_near(s.frame.origin().to_vec(), truth.to_vec(), 1e-13);
        assert_near(*s.frame.z(), *planes[order[0]].z(), 1e-15);
    }
}

/// Two planes 5 apart: parallel, so the second is refused by its place; leaning by just under
/// the tolerance over the extent (5 between them and the model's 50) it still is, by just over
/// it is seated.
#[test]
fn a_second_parallel_plane_is_refused_to_the_tolerance() {
    let above = |lean: f64| [ground(), plane(p(0.0, 0.0, 5.0), v(lean, 0.0, 1.0))];
    let refused = DatumSystemError::TakesNothing { reference: 1 };
    assert_eq!(refusal(&above(0.0)), refused);
    let least = tol().linear.mm() / (5.0 + MODEL_SIZE_ESTIMATE);
    assert_eq!(refusal(&above(0.999 * least)), refused);
    let s = system(&above(1.001 * least));
    assert_eq!(counts(&s), [3, 2]);
    assert_eq!(s.left, Motions::of(&[Motion::Shift(Axis::Y)]));
    // facing the other way it is as parallel
    let facing = [ground(), plane(p(0.0, 0.0, 5.0), -Z)];
    assert_eq!(refusal(&facing), refused);
}

/// The same edge for the other tilts: an axis off square to a plane, an axis off lying along
/// it, and a third reference along the shift that is left.
#[test]
fn a_tilt_is_read_over_the_extent_at_every_step() {
    use Motion::{Shift, Turn};
    let least = tol().linear.mm() / (5.0 + MODEL_SIZE_ESTIMATE);
    let (inside, outside) = (0.999 * least, 1.001 * least);
    let up = |lean: f64| [ground(), axis(p(0.0, 0.0, 5.0), v(lean, 0.0, 1.0))];
    assert_takes(&up(inside), &[3, 2], &[Turn(Axis::Z)]);
    assert_takes(&up(outside), &[3, 3], &[]);
    let flat = |lean: f64| [ground(), axis(p(0.0, 0.0, 5.0), v(1.0, 0.0, lean))];
    assert_takes(&flat(inside), &[3, 2], &[Shift(Axis::X)]);
    assert_takes(&flat(outside), &[3, 3], &[]);
    // the extent of a third reference is that of all three given points
    let third = |lean: f64| {
        [
            ground(),
            plane(Point3::ORIGIN, X),
            plane(p(0.0, 0.0, 5.0), v(1.0, lean, 0.0)),
        ]
    };
    let refused = DatumSystemError::TakesNothing { reference: 2 };
    assert_eq!(refusal(&third(inside)), refused);
    assert_eq!(counts(&system(&third(outside))), [3, 2, 1]);
    // so a first plane given 300 away makes a smaller tilt count, as `three_planes` has it
    let far = plane_from_normal(p(300.0, 0.0, 0.0), Z).expect("a plane");
    let wall = plane_from_normal(Point3::ORIGIN, X).expect("a plane");
    for (lean, seated) in [(0.9, false), (1.1, true)] {
        let lean = lean * tol().linear.mm() / (fmath::hypot(300.0, 5.0) + MODEL_SIZE_ESTIMATE);
        let last = plane_from_normal(p(0.0, 0.0, 5.0), v(1.0, lean, 0.0)).expect("a plane");
        let list = [far, wall, last].map(DatumReference::Plane);
        assert_eq!(datum_system(&list, &tol()).is_ok(), seated);
        assert_eq!(three_planes(&far, &wall, &last, &tol()).is_ok(), seated);
    }
}

/// With an exact tolerance a tilt of 1e-13 is not parallel, and no construction after that
/// decision refuses it again: the references meet where they are given to.
#[test]
fn a_tilt_past_the_tolerance_is_not_refused_again() {
    let exact = Tolerances {
        linear: Length::ZERO,
        ..tol()
    };
    let (wall, lean) = (plane(Point3::ORIGIN, X), 1e-13);
    let (shaft, at) = (axis(Point3::ORIGIN, Z), p(0.0, 1.0, 0.0));
    for (list, taken, origin) in [
        // the shift that is left, stopped by a plane and by an axis almost along it
        (
            vec![ground(), wall, plane(at, v(1.0, lean, 0.0))],
            vec![3, 2, 1],
            at,
        ),
        (
            vec![ground(), wall, axis(at, v(lean, 1.0, 0.0))],
            vec![3, 2, 1],
            at,
        ),
        // a second plane almost parallel to the first, and two axes that cross at 1e-13
        (
            vec![ground(), plane(p(3.0, 0.0, 0.0), v(lean, 0.0, 1.0))],
            vec![3, 2],
            p(3.0, 0.0, 0.0),
        ),
        (
            vec![shaft, axis(p(0.0, 0.0, 7.0), v(lean, 0.0, 1.0))],
            vec![4, 2],
            p(0.0, 0.0, 7.0),
        ),
    ] {
        let s = datum_system(&list, &exact).expect("they meet");
        assert_eq!(counts(&s), taken, "{list:?}");
        assert_near(s.frame.origin().to_vec(), origin.to_vec(), 1e-12);
    }
}

/// Three slanted planes 1e12 from the world's origin meet as they do beside it. The shift is
/// along one of the world's axes, so the two other coordinates show the error.
#[test]
fn a_part_far_away_keeps_its_origin() {
    let system_at = |shift: Vec3| {
        let slanted = |at: Point3, normal: Vec3| plane(at + shift, normal);
        system(&[
            slanted(p(1.0, 0.0, 2.0), v(1.0, 2.0, 3.0)),
            slanted(p(0.0, 5.0, 0.0), v(-2.0, 1.0, 0.5)),
            slanted(p(0.0, 0.0, -4.0), v(0.3, -1.0, 2.0)),
        ])
    };
    let near = system_at(Vec3::ZERO);
    for along in [X, Y, Z] {
        let shift = along * 1e12;
        let far = system_at(shift);
        let off = far.frame.origin() - (near.frame.origin() + shift);
        let across = off - along * along.dot(off);
        assert!(across.length() <= 1e-12, "{off:?}");
        // 1.2e-4 is the step between two numbers at 1e12
        assert!(off.length() <= 1.3e-4, "{off:?}");
        assert_eq!((far.taken, far.left), (near.taken.clone(), near.left));
    }
}

/// Three given points whose box along the world's axes changes with a turn: the same tilt, just
/// inside and just outside the tolerance over the longest way between two of them, is decided the
/// same way however the list is turned.
#[test]
fn turning_the_list_does_not_change_a_decision() {
    let least = tol().linear.mm() / (fmath::hypot(50.0, 100.0) + MODEL_SIZE_ESTIMATE);
    for degrees in [0.0_f64, 10.0, 26.6, 45.0, 63.4, 90.0] {
        for about in [Z, v(1.0, 1.0, 0.0), v(1.0, -2.0, 3.0)] {
            let about = *unit_or_no_direction(about).expect("a direction");
            let turn = |a: Vec3| a.rotate_vec_about_axis(about, degrees.to_radians());
            let turned = |at: Vec3, normal: Vec3| plane(turn(at).to_point(), turn(normal));
            let list = |lean: f64| {
                [
                    turned(Vec3::ZERO, Z),
                    turned(v(100.0, 0.0, 0.0), X),
                    turned(v(50.0, 100.0, 0.0), v(1.0, lean, 0.0)),
                ]
            };
            let refused = DatumSystemError::TakesNothing { reference: 2 };
            assert_eq!(refusal(&list(0.999 * least)), refused, "{degrees}");
            assert_eq!(counts(&system(&list(1.001 * least))), [3, 2, 1]);
        }
    }
}

/// A third axis 27 degrees off z, past [`PLACE_COS`], that a coarse tolerance still takes as
/// parallel (11 sin 27° + 10.5 sin 27° = 9.8 of 10): it is set by its place, 11 along x, and
/// refused only where it has none. At 30 degrees it is not parallel and counts by its direction.
#[test]
fn a_third_axis_parallel_by_the_tolerance_goes_by_its_place() {
    let coarse = Tolerances {
        linear: Length::from_mm(10.0),
        reach: Length::from_mm(10.5),
    };
    let third = |x: f64, degrees: f64| {
        let lean = degrees.to_radians();
        let leaning = v(0.0, fmath::sin(lean), fmath::cos(lean));
        let last = axis(p(x, 0.0, 0.0), leaning);
        datum_system(&[ground(), axis(Point3::ORIGIN, Z), last], &coarse)
    };
    assert!(fmath::cos(27.0_f64.to_radians()) < PLACE_COS);
    let s = third(11.0, 27.0).expect("a place 11 from the axis");
    assert_eq!(counts(&s), [3, 2, 1]);
    assert_near(*s.frame.x(), X, 1e-15);
    let refused = DatumSystemError::TakesNothing { reference: 2 };
    assert_eq!(third(0.0, 27.0), Err(refused));
    let s = third(11.0, 30.0).expect("a direction");
    assert_near(*s.frame.x(), Y, 1e-15);
}

/// Two axes parallel by the tolerance, the second leaning by 4e-8, and a third reference that
/// takes the shift along them: x goes toward the second axis at the origin the list gives, not
/// where the first axis happens to be given.
#[test]
fn the_place_of_a_second_axis_is_read_at_the_final_origin() {
    let second = axis(p(1.0, 0.0, 0.0), v(0.0, 4e-8, 1.0));
    let lasts = [ground(), axis(p(0.0, 9.0, 0.0), X), point(7.0, 8.0, 0.0)];
    for last in lasts {
        for height in [0.0, 100.0, -60.0] {
            let list = [axis(p(0.0, 0.0, height), Z), second, last];
            let s = system(&list);
            assert_eq!(counts(&s), [4, 1, 1], "{list:?}");
            assert_near(s.frame.origin().to_vec(), Vec3::ZERO, 1e-13);
            assert_near(*s.frame.x(), X, 1e-15);
            let y = s.frame.to_local(p(50.0, 0.0, 0.0)).y;
            assert!(y.abs() <= 1e-13, "{list:?}: {y:e}");
        }
    }
}

/// A second axis that is apart from the first where the two are given and meets it at the origin
/// has no place there and counts by its direction, given above the origin or below. So does one
/// 0.3 of the tolerance away there; one that is still 0.8 of it away has a place.
#[test]
fn a_second_axis_that_meets_the_first_at_the_origin_counts_by_its_direction() {
    let lean = 1.9 * tol().linear.mm() / 100.0;
    for height in [100.0, -100.0] {
        let first = axis(p(0.0, 0.0, height), Z);
        let second = axis(p(0.0, lean * height, height), v(0.0, lean, 1.0));
        let s = system(&[first, second, ground()]);
        assert_eq!(counts(&s), [4, 1, 1]);
        assert_near(*s.frame.x(), Y, 1e-9);
    }
    for (share, x) in [(0.8, X), (0.3, Y)] {
        let off = share * tol().linear.mm();
        let second = axis(p(off, lean * 100.0, 100.0), v(0.0, lean, 1.0));
        let s = system(&[axis(p(0.0, 0.0, 100.0), Z), second, ground()]);
        assert_near(*s.frame.x(), x, 1e-9);
    }
}

/// A reference that takes nothing is refused by its place, whatever it is.
#[test]
fn a_reference_that_takes_nothing_is_named() {
    let (wall, side) = (plane(Point3::ORIGIN, X), plane(Point3::ORIGIN, Y));
    let first = point(1.0, 2.0, 3.0);
    let on = point(10.0, 20.0, 7.0);
    for (list, reference) in [
        (vec![hole(), hole()], 1),
        (vec![hole(), axis(p(10.0, 20.0, 40.0), -Z)], 1),
        (vec![first, first], 1),
        (vec![first, first, ground()], 1),
        (vec![ground(), hole(), ground()], 2),
        (vec![ground(), hole(), hole()], 2),
        (vec![ground(), hole(), on], 2),
        (vec![hole(), on, on], 2),
        (
            vec![ground(), wall, plane(Point3::ORIGIN, v(1.0, 0.0, 1.0))],
            2,
        ),
        (vec![ground(), wall, axis(first.given_point(), Y)], 2),
        // nothing was left for it to take
        (
            vec![ground(), axis(Point3::ORIGIN, v(0.0, 1.0, 1.0)), side],
            2,
        ),
        (vec![first, hole(), wall], 2),
    ] {
        let refused = DatumSystemError::TakesNothing { reference };
        assert_eq!(refusal(&list), refused, "{list:?}");
    }
    let refused = DatumSystemError::TakesNothing { reference: 1 };
    assert_eq!(refused.name(), "datum_system_takes_nothing");
    assert_eq!(refused.kind(), ErrorKind::Refused);
    assert_eq!(
        refused.to_string(),
        "the second reference fixes nothing the ones before it leave free"
    );
}

/// A position zone ⌀0.20 in the frame of a plane and two holes: an axis off its place by
/// (0.06, 0.08) is 0.10 away, on the edge; one off by (0.08, 0.08) is 0.1131 away, outside.
#[test]
fn a_position_zone_in_the_frame() {
    let s = system(&[ground(), hole(), axis(p(60.0, 20.0, 0.0), Z)]);
    let radius = 0.20 / 2.0;
    // the zone's middle, 30 along and 5 across from the first hole
    let off = |x: f64, y: f64, z: f64| {
        let local = s.frame.to_local(p(40.0 + x, 25.0 + y, z));
        fmath::hypot(local.x - 30.0, local.y - 5.0)
    };
    for z in [0.0, 10.0] {
        let edge = off(0.06, 0.08, z);
        assert!((edge - radius).abs() <= 1e-14, "{edge}");
        let outside = off(0.08, 0.08, z);
        assert!((outside - 0.08 * 2.0_f64.sqrt()).abs() <= 1e-14);
        assert!((outside - 0.1131).abs() <= 5e-5 && outside > radius);
    }
}

/// An empty list, four references, numbers that are not finite, directions of no length and
/// tolerances that decide nothing are each refused by name.
#[test]
fn hostile_input_is_refused_by_name() {
    assert_eq!(refusal(&[]), DatumSystemError::NoReferences);
    let four = [ground(), hole(), hole(), hole()];
    assert_eq!(
        refusal(&four),
        DatumSystemError::TooManyReferences { given: 4 }
    );
    let cause = DatumError::NotFinite;
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let nowhere = p(bad, 0.0, 0.0);
        let line = Line {
            origin: nowhere,
            direction: UnitVec3::Z,
        };
        for wrong in [DatumReference::Point(nowhere), DatumReference::Axis(line)] {
            for (list, reference) in [
                (vec![wrong], 0),
                (vec![wrong, ground()], 0),
                (vec![ground(), wrong], 1),
                (vec![ground(), hole(), wrong], 2),
            ] {
                let refused = DatumSystemError::Reference { reference, cause };
                assert_eq!(refusal(&list), refused);
                assert_eq!(refused.name(), "datum_not_finite");
            }
        }
        // a plane and an axis are built from finite numbers only
        assert_eq!(Line::new(Point3::ORIGIN, v(bad, 0.0, 1.0)), Err(cause));
        assert_eq!(plane_from_normal(nowhere, Z), Err(cause));
        for tol in [
            Tolerances {
                linear: Length::from_mm(bad),
                ..tol()
            },
            Tolerances {
                reach: Length::from_mm(bad),
                ..tol()
            },
        ] {
            let got = datum_system(&[ground()], &tol);
            assert_eq!(got, Err(DatumSystemError::Tolerance));
        }
    }
    // a direction of no length never becomes a reference
    let none = DatumError::NoDirection;
    assert_eq!(Line::new(Point3::ORIGIN, Vec3::ZERO), Err(none));
    assert_eq!(plane_from_normal(Point3::ORIGIN, Vec3::ZERO), Err(none));
    for (linear, reach) in [(-1e-5, 50.0), (1e-5, -50.0), (1e-5, 0.0), (0.0, 0.0)] {
        let tol = Tolerances {
            linear: Length::from_mm(linear),
            reach: Length::from_mm(reach),
        };
        let got = datum_system(&[ground(), hole()], &tol);
        assert_eq!(got, Err(DatumSystemError::Tolerance), "{linear} {reach}");
    }
}

/// A linear tolerance of 0 is one: only what is exactly parallel is parallel.
#[test]
fn an_exact_tolerance_decides_exactly() {
    let exact = Tolerances {
        linear: Length::ZERO,
        ..tol()
    };
    let list = [ground(), hole(), axis(p(60.0, 20.0, 0.0), Z)];
    assert_eq!(datum_system(&list, &exact), datum_system(&list, &tol()));
    let parallel = [ground(), plane(p(0.0, 0.0, 5.0), Z)];
    let refused = DatumSystemError::TakesNothing { reference: 1 };
    assert_eq!(datum_system(&parallel, &exact), Err(refused));
}

/// 2^40.
const POW_40: f64 = 1_099_511_627_776.0;

fn exact() -> Tolerances {
    Tolerances {
        linear: Length::ZERO,
        ..tol()
    }
}

/// The way between two points is theirs, not its rounded unit direction: with a linear tolerance
/// of 0 a third point on their line fixes nothing, near or far, and one that is off it by a last
/// place of one coordinate stops the turn, with x the way it is off.
#[test]
fn a_third_point_on_the_line_of_two_fixes_nothing_exactly() {
    let refused = DatumSystemError::TakesNothing { reference: 2 };
    let mut count = 0;
    for (a, b, c) in (0..512).map(|i| (i % 8, i / 8 % 8, i / 64)) {
        if (a, b, c) == (0, 0, 0) {
            continue;
        }
        let way = v(f64::from(a), f64::from(b), f64::from(c));
        let two = [point(0.0, 0.0, 0.0), DatumReference::Point(way.to_point())];
        for by in [2.0, 3.0, -5.0, 0.5, POW_40] {
            let on = way * by;
            let list = [two[0], two[1], DatumReference::Point(on.to_point())];
            assert_eq!(datum_system(&list, &exact()), Err(refused), "{way:?} {by}");
            assert_eq!(datum_system(&list, &tol()), Err(refused), "{way:?} {by}");
            count += 1;
        }
        // one last place up in x, y or z, where that is not along the way
        let on = way * 2.0;
        for (unit, at) in [(X, on.x), (Y, on.y), (Z, on.z)] {
            if at == 0.0 || way.cross(unit) == Vec3::ZERO {
                continue;
            }
            let off = on + unit * (at.next_up() - at);
            let list = [two[0], two[1], DatumReference::Point(off.to_point())];
            let got = datum_system(&list, &exact()).expect("a point off the line");
            assert_eq!(got.left, Motions::NONE, "{way:?} {unit:?}");
            assert_eq!(got.taken[2], Motions::of(&[Motion::Turn(Axis::Z)]));
            let square = unit * way.dot(way) - way * way.dot(unit);
            assert_near(*got.frame.x(), square / square.length(), 1e-14);
            assert_eq!(
                datum_system(&list, &tol()),
                Err(refused),
                "{way:?} {unit:?}"
            );
        }
    }
    assert_eq!(count, 511 * 5);
}

/// No direction is rounded there, so a third point far along the line of two is not lost.
#[test]
fn a_far_third_point_by_the_line_of_two_is_not_lost() {
    let far = v(1.0, 2.0, 6.0) * POW_40;
    let third = DatumReference::Point((far + v(2.0, -1.0, 0.0)).to_point());
    let list = [point(0.0, 0.0, 0.0), point(1.0, 2.0, 6.0), third];
    let got = system(&list);
    assert_eq!(got.left, Motions::NONE);
    assert_near(*got.frame.x(), v(2.0, -1.0, 0.0) / 5.0_f64.sqrt(), 1e-14);
}

/// An axis's direction counts to the bit as it is given, and is not made unit once more: with a
/// linear tolerance of 0 what is given on it, along it or square to it is.
#[test]
fn a_given_direction_is_taken_to_the_bit() {
    let takes_nothing = |reference| Err(DatumSystemError::TakesNothing { reference });
    let get = |list: &[DatumReference]| datum_system(list, &exact());
    let turn = Motions::of(&[Motion::Turn(Axis::Z)]);
    let mut remade = 0;
    for (a, b, c) in (0..512).map(|i| (i % 8, i / 8 % 8, i / 64)) {
        let Ok(line) = Line::new(Point3::ORIGIN, v(f64::from(a), f64::from(b), f64::from(c)))
        else {
            continue;
        };
        let d = line.direction;
        let (own, start) = (DatumReference::Axis(line), point(0.0, 0.0, 0.0));
        let on = (*d * 4.0).to_point();
        let along = Line {
            origin: on,
            direction: d,
        };
        let (on, along) = (DatumReference::Point(on), DatumReference::Axis(along));
        let square = plane_from_normal(Point3::ORIGIN, *d).expect("a plane");
        remade += usize::from(square.z() != d);

        assert_eq!(get(&[own, on]).expect("a system").left, turn, "{d:?}");
        assert_eq!(get(&[own, along]), takes_nothing(1), "{d:?}");
        assert_eq!(get(&[start, own]).expect("a system").left, turn, "{d:?}");
        assert_eq!(get(&[start, own, on]), takes_nothing(2), "{d:?}");
        assert_eq!(get(&[start, own, along]), takes_nothing(2), "{d:?}");
        assert_eq!(get(&[own, on, along]), takes_nothing(2), "{d:?}");
    }
    assert!(remade > 0, "no direction shows the difference");
}

/// The shift two planes leave runs along the line where they meet, exactly: a third plane with the
/// normal of either holds it, and fixes nothing with a linear tolerance of 0.
#[test]
fn a_third_plane_along_the_line_of_two_fixes_nothing_exactly() {
    let refused = DatumSystemError::TakesNothing { reference: 2 };
    let normals = (0..125)
        .map(|i| [i % 5, i / 5 % 5, i / 25].map(f64::from))
        .filter(|n| *n != [0.0; 3]);
    let first = plane(Point3::ORIGIN, v(1.0, 2.0, 6.0));
    let mut count = 0;
    for n in normals {
        let second = plane(p(1.0, 0.0, 0.0), Vec3::from_array(n));
        for third in [first, second] {
            let list = [first, second, third];
            assert_eq!(datum_system(&list, &exact()), Err(refused), "{n:?}");
            count += 1;
        }
    }
    assert_eq!(count, 124 * 2);
}

/// The nonzero triples of whole numbers from 0 to 8.
fn triples() -> impl Iterator<Item = Vec3> {
    (0..729)
        .skip(1)
        .map(|i| Vec3::from_array([i % 9, i / 9 % 9, i / 81].map(f64::from)))
}

/// Two points a given unit direction apart, and an axis or a plane with that direction: the same
/// numbers, so exactly parallel, though z is made unit once more for the frame. A parallel axis
/// off the line gives x by its place.
#[test]
fn a_direction_given_as_a_point_is_parallel_to_itself() {
    let refused = Err(DatumSystemError::TakesNothing { reference: 2 });
    for way in triples() {
        let line = Line::new(Point3::ORIGIN, way).expect("an axis");
        let d = line.direction;
        let two = [point(0.0, 0.0, 0.0), DatumReference::Point(d.to_point())];
        let get = |third| datum_system(&[two[0], two[1], third], &exact());
        assert_eq!(get(DatumReference::Axis(line)), refused, "{way:?}");

        let frame = plane_from_normal(Point3::ORIGIN, way).expect("a plane");
        let to = DatumReference::Point(frame.z().to_point());
        let list = [two[0], to, DatumReference::Plane(frame)];
        assert_eq!(datum_system(&list, &exact()), refused, "{way:?}");

        let side = way.any_perp();
        let beside = Line {
            origin: (*side * 5.0).to_point(),
            direction: d,
        };
        let got = get(DatumReference::Axis(beside)).expect("an axis off the line");
        assert_eq!(got.left, Motions::NONE, "{way:?}");
        assert_near(*got.frame.x(), *side, 1e-14);
    }
}

/// The unit direction of (1, 2, 6) is a rounding off the way to that point 2^40 times as far:
/// 3.877e-17, which is 2.7e-4 mm there. That is past the tolerance and no more than rounding, so
/// it is lost; taken as exact it stops the turn. The unit direction of (1, 2, 7) is not off.
#[test]
fn a_rounding_off_a_far_point_is_not_parallel() {
    let lost = DatumSystemError::Reference {
        reference: 2,
        cause: DatumError::PlaceLost,
    };
    let refused = DatumSystemError::TakesNothing { reference: 2 };
    for (way, is_parallel) in [(v(1.0, 2.0, 6.0), false), (v(1.0, 2.0, 7.0), true)] {
        let far = DatumReference::Point((way * POW_40).to_point());
        for third in [axis(Point3::ORIGIN, way), plane(Point3::ORIGIN, way)] {
            let list = [point(0.0, 0.0, 0.0), far, third];
            if is_parallel {
                assert_eq!(refusal(&list), refused);
                assert_eq!(datum_system(&list, &exact()), Err(refused));
                continue;
            }
            assert_eq!(refusal(&list), lost);
            let got = datum_system(&list, &exact()).expect("the turn is stopped");
            assert_eq!(got.left, Motions::NONE);
            assert_eq!(got.taken[2], Motions::of(&[Motion::Turn(Axis::Z)]));
            assert_near(got.frame.x().dot(way) * X, Vec3::ZERO, 1e-14);
        }
    }
}

/// With a linear tolerance of 0 a way counts however small or large it is, squares and all.
#[test]
fn a_way_of_any_size_counts_exactly() {
    for size in [1e-200, 1e200] {
        let list = [
            point(0.0, 0.0, 0.0),
            point(size, 0.0, 0.0),
            point(0.0, size, 0.0),
        ];
        let got = datum_system(&list, &exact()).expect("three points off one line");
        assert_eq!(got.left, Motions::NONE, "{size}");
        assert_near(*got.frame.z(), X, 1e-15);
        assert_near(*got.frame.x(), Y, 1e-15);
        let list = [list[0], list[1], axis(Point3::ORIGIN, X)];
        let refused = DatumSystemError::TakesNothing { reference: 2 };
        assert_eq!(datum_system(&list, &exact()), Err(refused), "{size}");
    }
}

/// Too small for its square in `f64`, and for the square of that by far.
const SMALL: f64 = 1e-200;

/// Lists with a linear tolerance of 0, and the x each gives where it leaves nothing.
fn assert_fixed(list: &[DatumReference], x: Vec3) {
    let got = datum_system(list, &exact()).expect("a datum system");
    assert_eq!(got.left, Motions::NONE, "{list:?}");
    assert_near(*got.frame.x(), x, 1e-15);
}

/// A plane and an axis whose cosine is 1e-400: 0 in `f64`, but the axis crosses the plane in one
/// point. Only a cosine of exactly 0 leaves the shift.
#[test]
fn a_cosine_too_small_for_f64_is_not_square() {
    let pair = |s: f64| {
        [
            plane(Point3::ORIGIN, v(1.0, s, 0.0)),
            axis(Point3::ORIGIN, v(0.0, s, 1.0)),
        ]
    };
    for s in [1e-150, SMALL, 1e-300] {
        let [a, b] = pair(s);
        assert_fixed(&[a, b], Z);
        assert_fixed(&[b, a], X);
        // the shift along the line of two planes, (s, -1, 0), against a third plane's normal
        let third = plane(Point3::ORIGIN, v(s, 0.0, 1.0));
        assert_fixed(&[a, plane(Point3::ORIGIN, Z), third], Z);
        // ordinary tolerances take all of them as square
        assert_eq!(system(&[a, b]).left, Motions::of(&[Motion::Shift(Axis::X)]));
        assert_eq!(system(&[b, a]).left, Motions::of(&[Motion::Shift(Axis::Z)]));
    }
    let [a, b] = pair(0.0);
    let left = |list: &[DatumReference]| datum_system(list, &exact()).expect("a system").left;
    assert_eq!(left(&[a, b]), Motions::of(&[Motion::Shift(Axis::X)]));
    assert_eq!(left(&[b, a]), Motions::of(&[Motion::Shift(Axis::Z)]));
}

/// Two directions whose sine is too small for `f64` are not parallel with a linear tolerance of 0,
/// in either order of the list.
#[test]
fn a_sine_too_small_for_f64_is_not_parallel() {
    let start = point(0.0, 0.0, 0.0);
    let far = point(1e200, SMALL, 0.0);
    for along in [axis(Point3::ORIGIN, X), plane(Point3::ORIGIN, X)] {
        assert_fixed(&[start, far, along], -Y);
        assert_fixed(&[start, along, far], Y);
        assert_fixed(&[along, start, far], Y);
    }
    // two axes and two planes that a sine of 1e-200 parts
    let (own, lean) = (v(1.0, 0.0, 0.0), v(1.0, SMALL, 0.0));
    assert_fixed(&[axis(Point3::ORIGIN, own), axis(Point3::ORIGIN, lean)], Y);
    assert_fixed(&[axis(Point3::ORIGIN, lean), axis(Point3::ORIGIN, own)], -Y);
    let planes = [plane(Point3::ORIGIN, own), plane(Point3::ORIGIN, lean)];
    let got = datum_system(&planes, &exact()).expect("two planes that meet");
    assert_eq!(got.left, Motions::of(&[Motion::Shift(Axis::Y)]));
    assert_near(*got.frame.x(), Y, 1e-15);
}

/// An offset too small for `f64` has a direction, and one over a negative divisor is not turned
/// round.
#[test]
fn an_offset_too_small_for_f64_gives_x() {
    let start = point(0.0, 0.0, 0.0);
    let (lean, near) = (point(1.0, SMALL, 0.0), point(SMALL, 0.0, 0.0));
    assert_fixed(&[start, lean, near], -Y);
    assert_fixed(&[start, near, lean], Y);
    for direction in [Z, -Z] {
        let third = axis(p(1.0, 0.0, 0.0), direction);
        assert_fixed(&[start, point(0.0, 0.0, 1.0), third], X);
        assert_fixed(&[start, axis(Point3::ORIGIN, Z), third], X);
        assert_fixed(&[start, third], X);
        assert_eq!(
            system(&[start, point(0.0, 0.0, 1.0), third]).frame.x(),
            UnitVec3::X
        );
    }
}

/// The distance to a point 1e200 away is in the range of `f64`, though its square is not: a tilt
/// of 1e-10 mm over it is within an ordinary tolerance, and one of 1 mm is only rounding.
#[test]
fn a_tilt_is_read_over_an_extent_whose_square_is_out_of_range() {
    let start = point(0.0, 0.0, 0.0);
    let refused = DatumSystemError::TakesNothing { reference: 2 };
    let lost = DatumSystemError::Reference {
        reference: 2,
        cause: DatumError::PlaceLost,
    };
    for along in [axis(Point3::ORIGIN, X), plane(Point3::ORIGIN, X)] {
        let near = point(1e200, 1e-10, 0.0);
        assert_eq!(refusal(&[start, near, along]), refused);
        assert_eq!(refusal(&[start, along, near]), refused);
        assert_eq!(refusal(&[along, start, near]), refused);
        assert_eq!(refusal(&[start, point(1e200, 1.0, 0.0), along]), lost);
    }
}

fn tolerances(linear: f64, reach: f64) -> Tolerances {
    Tolerances {
        linear: Length::from_mm(linear),
        reach: Length::from_mm(reach),
    }
}

/// A plane, and an axis nearly along it given `s` above it: over the extent of 3 s the lean is
/// 0.0135 s, past the tolerance of 0.01 s, so they meet at -s / 0.0045, for any s. Without the
/// distance between the two the lean would be 0.009 s, and within it.
#[test]
fn a_lean_over_a_distance_of_any_size_is_read_over_it() {
    for s in [
        1e-300, 1e-200, 1e-160, 1e-150, 1.0, 1e150, 1e160, 1e200, 1e300,
    ] {
        let lean = |to: f64| axis(p(0.0, 0.0, s), v(1.0, 0.0, to));
        let tol = tolerances(0.01 * s, 2.0 * s);
        let meet = -s / 0.0045;
        for (list, x) in [([ground(), lean(0.0045)], X), ([lean(0.0045), ground()], Z)] {
            let got = datum_system(&list, &tol).expect("a plane and an axis that meet");
            assert_eq!(got.left, Motions::NONE, "{s:e}");
            assert!((got.frame.origin().x / meet - 1.0).abs() < 1e-12, "{s:e}");
            assert_near(*got.frame.x(), x, 5e-3);
        }
        // 0.003 is 0.009 s over the whole extent
        for (list, shift) in [
            ([ground(), lean(0.003)], Axis::X),
            ([lean(0.003), ground()], Axis::Z),
        ] {
            let got = datum_system(&list, &tol).expect("an axis along a plane");
            assert_eq!(got.left, Motions::of(&[Motion::Shift(shift)]), "{s:e}");
        }
    }
}

/// The distance between the given points and the model's size may be past the range of `f64`
/// together, and an offset or the product of a tilt and the extent may be next to its least
/// number: the tolerance decides in either case.
#[test]
fn sizes_at_the_ends_of_the_range_are_compared_as_they_are() {
    // 0.05 over an extent of 2.5e308 is 1.25e307
    let list = [ground(), axis(p(0.0, 0.0, 1.25e308), v(1.0, 0.0, 0.05))];
    let left = |tol: Tolerances| datum_system(&list, &tol).map(|got| got.left);
    let along = Ok(Motions::of(&[Motion::Shift(Axis::X)]));
    assert_eq!(left(tolerances(1.3e307, 1.25e308)), along);
    assert_ne!(left(tolerances(1.2e307, 1.25e308)), along);

    // the least number is `least`: a point 3 and 4 of it off is 5 of it from the axis z
    let least = f64::from_bits(1);
    let list = [
        axis(Point3::ORIGIN, Z),
        point(3.0 * least, 4.0 * least, 0.0),
    ];
    for (linear, left) in [
        (4.0, Motions::NONE),
        (5.0, Motions::of(&[Motion::Turn(Axis::Z)])),
    ] {
        let got = datum_system(&list, &tolerances(linear * least, 1.0)).expect("a system");
        assert_eq!(got.left, left, "{linear}");
    }
    // a lean of 0.45 over an extent of 3 of it is 1.35 of it, and is not rounded to 1
    let list = [ground(), axis(Point3::ORIGIN, v(1.0, 0.0, 0.5))];
    let got = datum_system(&list, &tolerances(least, 2.0 * least)).expect("a system");
    assert_eq!(got.left, Motions::NONE);
}

/// How far the rounding of a plane's lean of 2^-k may move the plane under a far point, against
/// the tolerance, where that rounding is itself too small for `f64`: from k = 1024 on.
#[test]
fn the_rounding_of_a_small_lean_is_not_lost() {
    let lost = Err(DatumSystemError::Reference {
        reference: 0,
        cause: DatumError::PlaceLost,
    });
    let tol = tolerances(fmath::powi(2.0, -1002), 1.0);
    let get = |k: i32, far: i32| {
        let lean = f64::from_bits(1 << (1074 - k));
        let list = [
            plane(Point3::ORIGIN, v(lean, 0.0, 1.0)),
            point(fmath::powi(2.0, far), 0.0, 0.0),
        ];
        datum_system(&list, &tol).map(|got| got.left)
    };
    let turn = Ok(Motions::of(&[Motion::Turn(Axis::Z)]));
    for k in [1023, 1024, 1030] {
        // the lean's last digits, 2^-51 of it, are 2^-1001 there: twice the tolerance
        assert_eq!(get(k, k - 950), lost, "{k}");
    }
    // the least number as a lean may be off by half of itself, and not by 2^-51 of it
    assert_eq!(get(1074, 100), lost);
    assert_eq!(get(1074, 60), turn);
}
