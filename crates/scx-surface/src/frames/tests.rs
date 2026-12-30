// Written for solidcorex. Apache-2.0.
//! Where a path's pieces start and end, against closed forms and the stations placed there.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::{Path, Piece, Stop, frames};

const CENTRE: Point3 = Point3::new(10.0, -20.0, 30.0);

/// About the z axis through [`CENTRE`], from 5 out along x, by `angle`; `up`: how far the start
/// stands above the centre.
fn arc(angle: f64, up: f64) -> Piece {
    Piece::Arc {
        centre: CENTRE,
        axis: UnitVec3::Z,
        start: CENTRE + Vec3::new(5.0, 0.0, up),
        angle,
    }
}

/// The same with the start in the centre's plane, rising `rise` per radian.
fn helix(angle: f64, rise: f64) -> Piece {
    Piece::Helix {
        centre: CENTRE,
        axis: UnitVec3::Z,
        start: CENTRE + Vec3::X * 5.0,
        angle,
        rise,
    }
}

fn near(p: Point3, q: Point3) -> bool {
    p.distance(q) < 1e-13 * 64.0
}

#[test]
fn a_line_starts_and_ends_where_it_says() {
    let (from, to) = (Point3::new(1.0, 2.0, 3.0), Point3::new(-4.0, 0.1, 7.0));
    let line = Piece::Line { from, to };
    assert_eq!([line.start(), line.end()], [from, to]);
}

/// An arc's start is as it is stated, off the centre's plane too, and its end the start turned
/// right-handed about the axis at the same height.
#[test]
fn an_arc_ends_where_its_start_is_turned_to() {
    for up in [0.0, 2.5] {
        let at = |x: f64, y: f64| CENTRE + Vec3::new(x, y, up);
        for (angle, end) in [
            (FRAC_PI_2, at(0.0, 5.0)),
            (PI, at(-5.0, 0.0)),
            (3.0 * FRAC_PI_2, at(0.0, -5.0)),
            (TAU, at(5.0, 0.0)),
        ] {
            let piece = arc(angle, up);
            assert_eq!(piece.start(), at(5.0, 0.0));
            assert!(near(piece.end(), end), "{angle}: {:?}", piece.end());
        }
    }
    // about an axis the other way round it turns the other way
    let back = Piece::Arc {
        centre: CENTRE,
        axis: -UnitVec3::Z,
        start: CENTRE + Vec3::X * 5.0,
        angle: FRAC_PI_2,
    };
    assert!(near(back.end(), CENTRE - Vec3::Y * 5.0));
}

/// A helix rises by its rate times its angle, turns and all, and falls by a negative one.
#[test]
fn a_helix_ends_as_far_along_its_axis_as_it_has_risen() {
    for (turns, rise) in [(0.25, 2.0), (1.25, 2.0), (3.25, -0.5)] {
        let angle = turns * TAU;
        let piece = helix(angle, rise);
        assert_eq!(piece.start(), CENTRE + Vec3::X * 5.0);
        let end = CENTRE + Vec3::new(0.0, 5.0, rise * angle);
        assert!(near(piece.end(), end), "{turns}: {:?}", piece.end());
    }
}

/// The stations at a path's two ends stand on its pieces' ends, within rounding.
#[test]
fn a_piece_ends_where_the_path_places_its_station() {
    let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
    let line = Piece::Line {
        from: CENTRE,
        to: CENTRE + Vec3::new(3.0, -4.0, 12.0),
    };
    // about an axis along none of the frame's, the start off the centre's plane
    let axis = Vec3::new(1.0, -2.0, 2.0).normalized().unwrap();
    let tilted = Piece::Arc {
        centre: CENTRE,
        axis,
        start: CENTRE + Vec3::new(2.0, 3.0, -1.0),
        angle: 4.0,
    };
    let coil = Piece::Helix {
        centre: CENTRE,
        axis,
        start: CENTRE + Vec3::new(2.0, 2.0, 1.0),
        angle: 9.0,
        rise: -0.4,
    };
    for piece in [line, arc(2.0, 1.0), helix(7.0, 0.3), tilted, coil] {
        let path = Path::new(&[piece], res).unwrap();
        let at = frames(&path, &[Stop::At(0.0), Stop::At(1.0)]).unwrap();
        assert!(near(at[0].at, piece.start()), "{piece:?}");
        assert!(near(at[1].at, piece.end()), "{piece:?}");
    }
}
