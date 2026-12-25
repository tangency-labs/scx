// Written for solidcorex. Apache-2.0.
//! A bent pipe wherever its path stands (PF7390).
//!
//! SolidCraft's bent path (#30355), its bends drawn through points rounded to 1e-3, built in
//! place and was refused turned 0.7 rad, or moved 1000 mm (`CornerJoin`, `Unresolved`): the bend and
//! the line beside it hold what makes them one pipe only to the rounding of their numbers, and
//! that rounding parts the curves they meet in by its root. Where a part stands decides
//! nothing about it: each pipe here is built at every place, with the volume, faces and clean
//! check of the one in place.
//!
//! The volumes are integrals made without the kernel: over the disc, the length of each point's
//! own path between the mitre planes, a run going straight on past the end of its arc.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The arc through three points.
fn through(start: Point3, mid: Point3, end: Point3) -> Piece {
    let (vb, vc) = (mid - start, end - start);
    let n = vb.cross(vc);
    let centre = start + (n.cross(vb) * vc.dot(vc) + vc.cross(n) * vb.dot(vb)) * (0.5 / n.dot(n));
    let axis = n.normalized().unwrap();
    let (u, v) = (start - centre, end - centre);
    Piece::Arc {
        centre,
        axis,
        start,
        angle: atan2(u.cross(v).dot(*axis), u.dot(v)),
    }
}

/// Where a part stands: turned by the angle about `(1, 2, 3)`, then moved.
type Place = (f64, [f64; 3]);

/// The last three are of forty drawn at random; the last bend's axis leans at each by more than
/// its places' rounding over the bend's radius.
const PLACES: [Place; 12] = [
    (0.0, [0.0; 3]),
    (0.7, [0.0; 3]),
    (0.7, [600.0, -640.0, 480.0]),
    (0.0, [600.0, -640.0, 480.0]),
    (0.0, [1000.0, 0.0, 0.0]),
    (1.3, [300.0, 200.0, 100.0]),
    (2.9, [-1000.0, 1000.0, 1000.0]),
    (0.0, [5000.0, -3000.0, 700.0]),
    (0.7, [7000.0, 100.0, -9000.0]),
    (5.9568, [40.56, -25.51, -45.49]),
    (0.0832, [-726.12, 199.86, 302.53]),
    (4.0908, [1237.19, 6024.02, -4562.24]),
];

fn placed((angle, [x, y, z]): Place, p: [f64; 3]) -> Point3 {
    let v = Vec3::new(p[0], p[1], p[2]);
    let k = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
    let c = k.cross(v);
    Point3::ORIGIN + v + c * sin(angle) + k.cross(c) * (1.0 - cos(angle)) + Vec3::new(x, y, z)
}

/// A bent path's points: a line, a bend, a line square to the bend's plane, a last bend that
/// leaves it at 43 degrees.
const LINE: [[f64; 3]; 2] = [[0.0; 3], [100.0, 0.0, 0.0]];
const BEND: [[f64; 3]; 3] = [
    [100.0, 0.0, 0.0],
    [135.355, 0.0, 14.645],
    [150.0, 0.0, 50.0],
];
const NEXT: [[f64; 3]; 2] = [[150.0, 0.0, 50.0], [150.0, 80.0, 50.0]];
const LAST: [[f64; 3]; 3] = [
    [150.0, 80.0, 50.0],
    [150.0, 95.355, 64.645],
    [150.0, 130.0, 100.0],
];

/// The volume and the number of faces of the disc of diameter `d` swept along the
/// points of `path` at `place`, its seam along `seam` in place; or what is wrong.
fn pipe(d: f64, path: &[&[[f64; 3]]], seam: Vec3, place: Place) -> Result<(f64, usize), String> {
    let doc = Document::default();
    let at = |p: [f64; 3]| placed(place, p);
    let pieces: Vec<Piece> = path
        .iter()
        .map(|p| match **p {
            [from, to] => Piece::Line {
                from: at(from),
                to: at(to),
            },
            [start, mid, end] => through(at(start), at(mid), at(end)),
            _ => panic!("two points or three"),
        })
        .collect();
    let (from, tangent) = match *pieces.first().unwrap() {
        Piece::Line { from, to } => (from, to - from),
        Piece::Arc {
            centre,
            axis,
            start,
            ..
        } => (start, axis.as_vec().cross(start - centre)),
        Piece::Helix { .. } => panic!("no helix here"),
    };
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    let side = at(seam.to_array()) - at([0.0; 3]);
    let plane = Frame::new(from, tangent, side).unwrap();
    let circle = Segment::circle(Point2::new(0.0, 0.0), d / 2.0, Sense::Forward);
    let disc = Region::new(vec![circle], vec![], doc.resolution()).unwrap();
    let framing = PathFrame::Shaped(Shape::PLAIN);
    let body = sweep(&disc, &plane, &path, &framing, &mut PlainCx::new().cx(&doc))
        .map_err(|e| format!("{e:?}"))?
        .body;
    let volume = mass(
        &body,
        &MassSpec::new(RelAccuracy::new(1e-9).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    let check = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Import).unwrap();
    if !check.list.is_empty() || check.class != Class::Solid {
        return Err(format!("{:?} {:?}", check.class, check.list));
    }
    Ok((volume, body.faces().count()))
}

/// Every place's pipe against the volume `want` and the faces of the one in place.
fn everywhere(path: &[&[[f64; 3]]], seam: Vec3, sizes: &[(f64, f64)]) {
    let mut failed = Vec::new();
    for &(d, want) in sizes {
        let mut faces = None;
        for place in PLACES {
            match pipe(d, path, seam, place) {
                Ok((v, n)) if (v - want).abs() <= 1e-9 * want && *faces.get_or_insert(n) == n => {}
                other => failed.push(format!("d = {d}, {place:?}: {other:?}, wants {want}")),
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Diameters and volumes.
const LINE_AND_BEND: [(f64, f64); 4] = [
    (33.8, 160_198.024_8),
    (40.0, 224_359.125_8),
    (47.6, 317_714.958_0),
    (62.0, 539_022.799_7),
];
const BEND_AND_LINE: [(f64, f64); 4] = [
    (33.8, 142_225.963_9),
    (40.0, 199_162.152_7),
    (47.6, 281_961.820_0),
    (62.0, 477_913.523_3),
];
const WHOLE: [(f64, f64); 4] = [
    (33.8, 295_410.711_1),
    (40.0, 413_698.562_8),
    (47.6, 585_765.707_8),
    (62.0, 993_330.791_5),
];

#[test]
fn a_line_and_its_bend_are_one_pipe_wherever_they_stand() {
    everywhere(&[&LINE, &BEND], Vec3::Y, &LINE_AND_BEND);
}

#[test]
fn a_bend_and_the_line_across_its_plane_are_one_pipe_wherever_they_stand() {
    everywhere(&[&BEND, &NEXT], Vec3::Y, &BEND_AND_LINE);
}

#[test]
fn solidcraft_s_path_builds_wherever_it_stands() {
    everywhere(&[&LINE, &BEND, &NEXT, &LAST], Vec3::Y, &WHOLE);
}
