// Written for solidcorex. Apache-2.0.
//! A short piece of one operand's edge on a face of the other, beside the end of that face's
//! curved NURBS edge (row PF7587, `faceface`'s `boundary_beside`): the edge stands for the piece
//! only where the two run within the reach that holds at the piece. A wide vertex's record counts
//! in its own ball and nowhere else.

use scx_brep::iso_face::{box_loops, plane_sheet};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_testkit::bodies::made::block;

use super::{loosened, pt, run};
use crate::faceface::{Lying, face_face};
use crate::geom::{Operands, Side};

/// The record of the wide vertices.
const WIDE: f64 = 1e-4;

/// A flat face in `z = 0` over the curved edge from the origin to `(1.8 s, 0)` that dips `0.3 s`
/// under `y = 0` between them. Its sides go up from the edge's ends, the right one round to the
/// corner `(1, 0)`; the side across from the edge stays right of `x = 0.2`, box and all.
fn face(s: f64) -> Brep {
    let rows = [
        [[0.0, 0.0], [0.1, 0.5], [0.2, 1.0]],
        [[0.9 * s, -0.6 * s], [0.3, 0.6], [1.0, 1.0]],
        [[1.8 * s, 0.0], [0.5, 0.8], [1.0, 0.0]],
    ];
    let net = rows.iter().flatten().map(|&[x, y]| [x, y, 0.0]).collect();
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(kv(), kv(), Net::new(3, 3, net).unwrap(), None).unwrap();
    let loops = box_loops(&n.domain()).unwrap();
    let (mut budget, doc) = (Budget::unlimited(), Document::default());
    plane_sheet(&n, loops, &mut budget, doc).unwrap().unwrap().0
}

/// A block under `z = 0` that touches it along its own edge `y = 0`, `x` from -2 to 2.
fn ridge() -> Brep {
    let down = Vec3::new(0.0, -1.0, -1.0);
    let frame = Frame::new(pt([2.0, 0.0, 0.0]), down, Vec3::new(-1.0, 0.0, 0.0)).unwrap();
    let size = [4.0, 1.0, 1.0].map(Length::from_mm);
    block(&frame, size, &Document::default()).unwrap().body
}

/// What the piece of the ridge between the origin and `x = 1.8 s` was read as, for either order
/// of the operands: whether the curved edge stands for it.
fn stood_for(face: &Brep, s: f64) -> [bool; 2] {
    let ridge = ridge();
    [(face, &ridge, Side::B), (&ridge, face, Side::A)].map(|(a, b, side)| {
        let ops = Operands { a, b };
        let mut met = run(a, b).unwrap();
        let read = face_face(ops, &mut met, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let at = |l: &Lying| {
            let mut x = l.ends.map(|i| met.points[i].at.x);
            x.sort_by(f64::total_cmp);
            l.side == side && x[0].abs() < 0.1 * s && (x[1] - 1.8 * s).abs() < 0.1 * s
        };
        let pieces: Vec<&Lying> = read.lying.iter().filter(|l| at(l)).collect();
        let [piece] = pieces[..] else {
            panic!("{side:?}: {:?} {:?}", met.points, read.lying)
        };
        piece.along.is_some_and(|e| {
            let edge = ops.of(side.other()).edge(e).unwrap();
            let curved = matches!(
                edge.shape(),
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            );
            let short = edge.start().point().distance(edge.end().point()) < 2.0 * s;
            assert!(short && curved, "{e:?}");
            true
        })
    })
}

/// The origin records 1e-4, and the edge leaves the piece by 0.3 of that and more than the
/// resolution at `x = 1.35e-4`, outside the vertex's ball: a cut, whichever operand it is on.
#[test]
fn a_piece_leaving_a_wide_vertexs_ball_stays_a_cut() {
    let face = loosened(&face(WIDE), [0.0; 3], WIDE, Document::default());
    assert_eq!(stood_for(&face, WIDE), [false; 2]);
}

/// The corner `(1, 0)` records 1e-4 and the ridge passes it, far from the piece: no part of the
/// piece is in its ball, and the record says nothing of the piece.
#[test]
fn a_wide_vertex_far_along_the_edge_lends_a_piece_nothing() {
    let face = loosened(&face(WIDE), [1.0, 0.0, 0.0], WIDE, Document::default());
    assert_eq!(stood_for(&face, WIDE), [false; 2]);
}

/// The same face ten times smaller, its edge 3e-6 from the piece at most: within the resolution
/// all along, so the edge stands for it, with a wide vertex elsewhere or none.
#[test]
fn a_piece_within_the_resolution_of_the_edge_is_the_edge() {
    let exact = face(WIDE / 10.0);
    let wide = loosened(&exact, [1.0, 0.0, 0.0], WIDE, Document::default());
    for face in [&exact, &wide] {
        assert_eq!(stood_for(face, WIDE / 10.0), [true; 2]);
    }
}
