// Written for solidcorex. Apache-2.0.
//! Every expected place is worked out by hand from the module text's step.

use super::*;
use crate::cage::{Primitive, build};
use crate::model::{Corner, Crease};
use scx_num::fmath;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn assert_close(found: Point3, wanted: Point3) {
    assert!(found.distance(wanted) < 1e-12, "{found:?} for {wanted:?}");
}

/// A flat sheet of 2 x 2 unit squares, its nine controls row by row from (0, 0), with the
/// middle one, 4, at `middle`.
fn sheet(middle: Point3) -> Cage {
    let mut points: Vec<Point3> = (0..9)
        .map(|i| p(f64::from(i % 3), f64::from(i / 3), 0.0))
        .collect();
    points[4] = middle;
    let faces = [0, 1, 3, 4].map(|i| vec![i, i + 1, i + 4, i + 3]).to_vec();
    Cage::new(points, faces)
}

/// The middle control's neighbours average to (1, 1, 0), so a full step halves the way there.
/// The faces around it together span the flat rim, whatever its own place: their normal is z.
#[test]
fn a_control_goes_to_its_neighbours_middle_and_evened_out_keeps_its_height() {
    let cage = sheet(p(1.2, 0.9, 0.6));
    let once = |how, strength| relax(&cage, &[4], how, strength, 1).unwrap()[4];
    assert_close(once(Relax::Smooth, 0.5), p(1.15, 0.925, 0.45));
    assert_close(once(Relax::Smooth, 1.0), p(1.1, 0.95, 0.3));
    assert_close(once(Relax::EvenOut, 0.5), p(1.15, 0.925, 0.6));
    assert_close(once(Relax::EvenOut, 1.0), p(1.1, 0.95, 0.6));
    assert_close(once(Relax::Smooth, 0.0), cage.points[4]);
    // Three full steps leave an eighth of the way.
    let thrice = relax(&cage, &[4], Relax::Smooth, 1.0, 3).unwrap();
    assert_close(thrice[4], p(1.025, 0.9875, 0.075));
    for i in (0..9).filter(|&i| i != 4) {
        assert_eq!(thrice[i], cage.points[i]);
    }
}

/// Control 1 lies on the rim between (0, 0, 0) and (2, 0, 0): it slides along x and keeps its
/// distance from that line. A corner of the sheet stays.
#[test]
fn a_rim_control_slides_along_the_rim_and_a_sheets_corner_stays() {
    let mut cage = sheet(p(1.0, 1.0, 0.0));
    cage.points[1] = p(1.4, -0.3, 0.2);
    for how in [Relax::Smooth, Relax::EvenOut] {
        let moved = relax(&cage, &[0, 1], how, 1.0, 1).unwrap();
        assert_close(moved[1], p(1.2, -0.3, 0.2));
        assert_eq!(moved[0], cage.points[0]);
    }
}

/// Creases through the middle control along x: with one it still goes toward the average of
/// all four, with two it slides between (0, 1, 0) and (2, 1, 0), with a third it stays.
#[test]
fn creases_corners_and_pins_hold_a_control() {
    let start = p(1.2, 0.9, 0.6);
    let crease = |edge| Crease {
        edge,
        sharpness: 0.5,
    };
    let middle = |cage: &Cage| relax(cage, &[4], Relax::Smooth, 1.0, 1).unwrap()[4];
    let mut cage = sheet(start);
    cage.creases = vec![crease([3, 4])];
    assert_close(middle(&cage), p(1.1, 0.95, 0.3));
    cage.creases.push(crease([5, 4]));
    assert_close(middle(&cage), p(1.1, 0.9, 0.6));
    cage.creases.push(crease([1, 4]));
    assert_eq!(middle(&cage), start);
    let mut cornered = sheet(start);
    cornered.corners = vec![Corner {
        vertex: 4,
        sharpness: 1.0,
    }];
    assert_eq!(middle(&cornered), start);
    let mut pinned = sheet(start);
    pinned.pins = vec![4];
    assert_eq!(middle(&pinned), start);
}

/// On a net without rims or creases a step is linear. A chessboard's average is its own
/// opposite, so it shrinks to 1 - strength of itself, on top of what the net does without it.
#[test]
fn a_chessboard_fades_as_the_module_text_says() {
    let torus = build(Primitive::Torus, [40.0; 3], [8, 6, 1], [20.0, 5.0], &[]).unwrap();
    let plain = Cage::from(torus);
    let mut sign = vec![0.0_f64; plain.points.len()];
    sign[0] = 1.0;
    // Neighbours take the opposite sign; as many rounds as there are controls reach them all.
    for _ in 0..plain.points.len() {
        for face in &plain.faces {
            for i in 0..4 {
                let (a, b) = (face[i], face[(i + 1) % 4]);
                if sign[a] != 0.0 {
                    sign[b] = -sign[a];
                } else if sign[b] != 0.0 {
                    sign[a] = -sign[b];
                }
            }
        }
    }
    assert!(sign.iter().all(|s| s.abs() == 1.0));
    let push = Vec3::new(0.3, -0.2, 0.5);
    let mut rough = plain.clone();
    for (point, sign) in rough.points.iter_mut().zip(&sign) {
        *point += push * *sign;
    }
    let all: Vec<usize> = (0..plain.points.len()).collect();
    for (strength, steps, left) in [(1.0, 1, 0.0), (0.5, 3, 0.125), (0.75, 1, 0.25)] {
        let a = relax(&plain, &all, Relax::Smooth, strength, steps).unwrap();
        let b = relax(&rough, &all, Relax::Smooth, strength, steps).unwrap();
        for ((a, b), sign) in a.iter().zip(&b).zip(&sign) {
            assert_close(*b, *a + push * (sign * left));
        }
    }
}

/// Four corners about the origin add up to nothing, so the three others average to -1/3 of the
/// fourth. A full step leaves 1 - (1 + 1/3)/2 = 1/3 of each corner, on its own side.
#[test]
fn a_full_step_does_not_turn_four_corners_inside_out() {
    let points = vec![
        p(1.0, 1.0, 1.0),
        p(1.0, -1.0, -1.0),
        p(-1.0, 1.0, -1.0),
        p(-1.0, -1.0, 1.0),
    ];
    let faces = vec![vec![0, 1, 2], vec![0, 3, 1], vec![0, 2, 3], vec![1, 3, 2]];
    let cage = Cage::new(points, faces);
    let once = relax(&cage, &[0, 1, 2, 3], Relax::Smooth, 1.0, 1).unwrap();
    for (&found, corner) in once.iter().zip(&cage.points) {
        assert_close(found, Point3::ORIGIN + corner.to_vec() / 3.0);
    }
}

/// A sheet turned by 40 degrees about x and moved gives the turned and moved answer.
#[test]
fn the_edit_turns_with_the_cage() {
    let (sin, cos) = (
        fmath::sin(40f64.to_radians()),
        fmath::cos(40f64.to_radians()),
    );
    let turn = |q: Point3| {
        p(
            q.x + 30.0,
            cos * q.y - sin * q.z + 10.0,
            sin * q.y + cos * q.z + 5.0,
        )
    };
    let mut cage = sheet(p(1.2, 0.9, 0.6));
    cage.points[1] = p(1.4, -0.3, 0.2);
    let mut turned = cage.clone();
    for point in &mut turned.points {
        *point = turn(*point);
    }
    let all: Vec<usize> = (0..9).collect();
    for how in [Relax::Smooth, Relax::EvenOut] {
        let straight = relax(&cage, &all, how, 0.7, 5).unwrap();
        let found = relax(&turned, &all, how, 0.7, 5).unwrap();
        for (&found, &straight) in found.iter().zip(&straight) {
            assert_close(found, turn(straight));
        }
    }
}

#[test]
fn input_no_smoothing_can_have_is_refused() {
    let cage = sheet(p(1.0, 1.0, 0.0));
    let refused = |cage: &Cage, chosen: &[usize], strength, steps| {
        relax(cage, chosen, Relax::EvenOut, strength, steps).is_err()
    };
    assert!(!refused(&cage, &[4, 4], 1.0, MAX_STEPS));
    assert!(refused(&cage, &[4], 1.0, MAX_STEPS + 1));
    for strength in [-0.1, 1.1, f64::NAN] {
        assert!(refused(&cage, &[4], strength, 1));
    }
    assert!(refused(&cage, &[9], 1.0, 1));
    let mut pinned = cage.clone();
    pinned.pins = vec![9];
    assert!(refused(&pinned, &[4], 1.0, 1));
    for z in [f64::NAN, 2.0 * COORDINATE_LIMIT] {
        assert!(refused(&sheet(p(1.0, 1.0, z)), &[4], 1.0, 1));
    }
}

/// Two squares of side 1000 on the same four corners, back to back and tilted: their areas add
/// up to nothing, so no corner has a normal and all stay. Far from the origin rounding leaves
/// 1e-8 or so of the sum, which must not become a normal.
#[test]
fn a_cage_folded_flat_has_no_normal_near_the_origin_or_far_from_it() {
    let faces = vec![vec![0, 1, 2, 3], vec![1, 0, 3, 2]];
    for away in [Vec3::ZERO, Vec3::new(70_000.1, 60_000.3, 10_000.7)] {
        let corners = [
            p(0.0, 0.0, 0.0),
            p(900.3, 0.0, 435.7),
            p(900.3, 999.9, 435.7),
            p(0.0, 1300.1, 0.0),
        ];
        let cage = Cage::new(corners.map(|q| q + away).to_vec(), faces.clone());
        let all = [0, 1, 2, 3];
        let even = relax(&cage, &all, Relax::EvenOut, 1.0, 3).unwrap();
        assert_eq!(even, cage.points);
        assert_ne!(
            relax(&cage, &all, Relax::Smooth, 1.0, 1).unwrap(),
            cage.points
        );
    }
}

/// With one face turned over the faces do not agree on a normal. Smoothing asks for none.
#[test]
fn evening_out_refuses_faces_that_are_not_wound_alike() {
    let mut cage = sheet(p(1.2, 0.9, 0.6));
    cage.faces[2].reverse();
    let why = relax(&cage, &[4], Relax::EvenOut, 1.0, 1).unwrap_err();
    assert!(why.to_string().contains("wound alike"), "{why}");
    let smooth = relax(&cage, &[4], Relax::Smooth, 1.0, 1).unwrap();
    assert_close(smooth[4], p(1.1, 0.95, 0.3));
}

/// The same cage mirrored in x, with its faces turned to keep their outside, and the same with
/// all faces turned over, give the mirrored and the same answer. The order in which the controls
/// are chosen, and how often, changes nothing.
#[test]
fn mirrored_turned_over_and_reordered_cages_give_the_same_edit() {
    let torus = build(Primitive::Torus, [40.0; 3], [2, 1, 1], [20.0, 5.0], &[]).unwrap();
    let mut cage = Cage::from(torus);
    for (i, point) in cage.points.iter_mut().enumerate() {
        let i = i as f64;
        *point += Vec3::new(
            fmath::sin(i),
            fmath::sin(2.3 * i + 1.0),
            fmath::sin(3.1 * i),
        );
    }
    cage.creases = vec![Crease {
        edge: [cage.faces[0][0], cage.faces[0][1]],
        sharpness: 2.0,
    }];
    let mut over = cage.clone();
    for face in &mut over.faces {
        face.reverse();
    }
    let flip = |q: Point3| p(-q.x, q.y, q.z);
    let mut mirrored = over.clone();
    for point in &mut mirrored.points {
        *point = flip(*point);
    }
    let all: Vec<usize> = (0..cage.points.len()).collect();
    let backwards: Vec<usize> = all.iter().rev().chain(&all).copied().collect();
    for how in [Relax::Smooth, Relax::EvenOut] {
        let edit = |cage, chosen| relax(cage, chosen, how, 0.8, 4).unwrap();
        let plain = edit(&cage, &all);
        assert_eq!(edit(&cage, &backwards), plain);
        let (over, mirrored) = (edit(&over, &all), edit(&mirrored, &all));
        for ((&plain, over), mirrored) in plain.iter().zip(over).zip(mirrored) {
            assert_close(over, plain);
            assert_close(mirrored, flip(plain));
        }
    }
}

/// The middle control lies on control 1, an edge of no length: the average is still (1, 1, 0).
/// Where the rim control's two neighbours lie on each other it has no way to slide.
#[test]
fn controls_that_lie_on_each_other_give_no_wrong_direction() {
    let cage = sheet(p(1.0, 0.0, 0.0));
    for how in [Relax::Smooth, Relax::EvenOut] {
        let moved = relax(&cage, &[4], how, 1.0, 1).unwrap()[4];
        assert_close(moved, p(1.0, 0.5, 0.0));
    }
    let mut closed = sheet(p(1.0, 1.0, 0.0));
    closed.points[2] = closed.points[0];
    let moved = relax(&closed, &[1], Relax::Smooth, 1.0, 1).unwrap();
    assert_eq!(moved, closed.points);
}

/// Control 1 lies on the budget's edge at x = 100,000 and slides 2 along y, 0.00002 outside.
#[test]
fn a_move_out_of_the_budget_is_refused() {
    let mut cage = sheet(p(0.0, 0.0, 0.0));
    for (i, point) in cage.points.iter_mut().enumerate() {
        let across = [-1.0, 0.0, 9.0][i % 3];
        *point = p(COORDINATE_LIMIT - 10.0 - (i / 3) as f64, across, 0.0);
    }
    cage.points[1] = p(COORDINATE_LIMIT, 0.0, 0.0);
    assert!(relax(&cage, &[1], Relax::Smooth, 0.0, 1).is_ok());
    let why = relax(&cage, &[1], Relax::Smooth, 1.0, 1).unwrap_err();
    assert!(why.to_string().contains("coordinate budget"), "{why}");
}

/// The caller hears of the work before it is done: reading the cage, then each step. It can end
/// the edit at any of them with its own error, and four times the cage is about four times the
/// work.
#[test]
fn the_work_is_told_before_it_is_done_and_a_stop_comes_out_as_itself() {
    #[derive(Debug, PartialEq)]
    enum Ended {
        Cage(CageError),
        Stopped(usize),
    }
    impl From<CageError> for Ended {
        fn from(cause: CageError) -> Self {
            Self::Cage(cause)
        }
    }
    let told = |around: usize, how: Relax, stop: usize| {
        let torus = build(
            Primitive::Torus,
            [40.0; 3],
            [around, 2, 1],
            [20.0, 5.0],
            &[],
        );
        let cage = Cage::from(torus.unwrap());
        let all: Vec<usize> = (0..cage.points.len()).collect();
        let mut work = Vec::new();
        let done = relax_watched(&cage, &all, how, 0.5, 5, |size| {
            if work.len() == stop {
                return Err(Ended::Stopped(stop));
            }
            work.push(size);
            Ok(())
        });
        (work, done)
    };
    // 32 controls and quads: 32 + 128 + 32 to read, then 5 a control and 4 a quad.
    let (work, done) = told(1, Relax::EvenOut, usize::MAX);
    assert!(done.is_ok());
    assert_eq!(work, [192, 288, 288, 288, 288, 288]);
    assert_eq!(told(1, Relax::Smooth, usize::MAX).0[1], 160);
    assert_eq!(told(4, Relax::EvenOut, usize::MAX).0[1], 4 * 288);
    for stop in 0..6 {
        let (work, done) = told(1, Relax::EvenOut, stop);
        assert_eq!((work.len(), done), (stop, Err(Ended::Stopped(stop))));
    }
}
