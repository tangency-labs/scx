// Written for solidcorex. Apache-2.0.
//! A pipe whose end circle touches the next bend beside a corner of its mitre (PF7439).
//!
//! SolidCraft's bent path (#30355) ends in an arc that leaves the line before it at 43 degrees.
//! At the side points of that corner's mitre the line's end circle runs within reach of the
//! bend's torus for a stretch, and the solver places the one touch of that stretch 2.6e-5 mm
//! along the circle from the corner it belongs to. Cut there, the circle matched no piece of the
//! bend's own copy of it, and the sweep was refused (`CornerJoin`, `Nurbs`).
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
use scx_num::fmath::atan2;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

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

/// The line and the arc that leaves it at 43 degrees.
fn corner() -> [Piece; 2] {
    let next = p3(150.0, 80.0, 50.0);
    [
        Piece::Line {
            from: p3(150.0, 0.0, 50.0),
            to: next,
        },
        through(next, p3(150.0, 95.355, 64.645), p3(150.0, 130.0, 100.0)),
    ]
}

/// The whole path: a line and a bend before those two.
fn whole() -> Vec<Piece> {
    let (start, end) = (p3(100.0, 0.0, 0.0), p3(150.0, 0.0, 50.0));
    let mut out = vec![
        Piece::Line {
            from: Point3::ORIGIN,
            to: start,
        },
        through(start, p3(135.355, 0.0, 14.645), end),
    ];
    out.extend(corner());
    out
}

/// What is wrong with the disc of diameter `d`, its seam along `seam`, swept along `pieces`:
/// nothing where it is one clean solid of volume `want`.
fn wrong(d: f64, pieces: &[Piece], seam: Vec3, want: f64) -> Option<String> {
    let doc = Document::default();
    let Some(&Piece::Line { from, to }) = pieces.first() else {
        panic!("a line first");
    };
    let path = Path::new(pieces, doc.resolution()).unwrap();
    let plane = Frame::new(from, to - from, seam).unwrap();
    let circle = Segment::circle(Point2::new(0.0, 0.0), d / 2.0, Sense::Forward);
    let disc = Region::new(vec![circle], vec![], doc.resolution()).unwrap();
    let framing = PathFrame::Shaped(Shape::PLAIN);
    let mut cx = PlainCx::new();
    let body = match sweep(&disc, &plane, &path, &framing, &mut cx.cx(&doc)) {
        Ok(made) => made.body,
        Err(e) => return Some(format!("d = {d}, seam {seam:?}: {e:?}")),
    };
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
    let clean = check.list.is_empty() && check.class == Class::Solid;
    (!clean || (volume - want).abs() > 1e-9 * want).then(|| {
        format!(
            "d = {d}, seam {seam:?}: {volume}, wants {want}; {:?}",
            check.list
        )
    })
}

/// Diameters, and the volume of the last line and arc alone.
const CORNER: [(f64, f64); 7] = [
    (33.8, 135_239.341_7),
    (40.0, 189_403.668_9),
    (47.6, 268_213.413_0),
    (52.2, 322_556.898_1),
    (55.9, 369_902.991_5),
    (59.1, 413_464.450_1),
    (66.0, 515_642.486_6),
];

#[test]
fn a_pipe_s_corner_builds_where_its_rim_touches_the_next_bend() {
    let failed: Vec<_> = CORNER
        .iter()
        .flat_map(|&(d, want)| [Vec3::X, Vec3::Z].map(|seam| wrong(d, &corner(), seam, want)))
        .flatten()
        .collect();
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn solidcraft_s_path_builds_where_a_rim_touches_the_next_bend_beside_a_corner() {
    let failed: Vec<_> = [(52.2, 704_376.171_2), (55.9, 807_680.922_1)]
        .iter()
        .filter_map(|&(d, want)| wrong(d, &whole(), Vec3::Y, want))
        .collect();
    assert!(failed.is_empty(), "{failed:#?}");
}
