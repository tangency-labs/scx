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
