// Written for solidcorex. Apache-2.0.
//! A wall on a net closed round the z axis whose knots start so far out that the first and the period,
//! rounded, end a whole quarter of the turn before the last knot, or whose last less the period comes a
//! quarter after the first. A face over that quarter is cut there as on knots from 0 to 1.

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::asin;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_testkit::bodies::made::block;
use scx_testkit::bodies::{ROUNDED_LATE, ROUNDED_SHORT, quarter_arcs, round_net, round_sheet};

use super::{pt, run};
use crate::faceface::face_face;
use crate::geom::Operands;
use crate::{BooleanOp, boolean};

/// `[x, y]` turned by `quarter` quarters about the origin.
fn turned([x, y]: [f64; 2], quarter: usize) -> [f64; 2] {
    (0..quarter).fold([x, y], |[x, y], _| [-y, x])
}

/// The lengths of what `wall` and `tool` are cut in, end to end.
fn cuts(wall: &Brep, tool: &Brep) -> Vec<f64> {
    let mut met = run(wall, tool).unwrap();
    let ops = Operands { a: wall, b: tool };
    let got = face_face(ops, &mut met, &mut Budget::unlimited(), &Stop::new()).unwrap();
    got.sections
        .iter()
        .map(|s| s.curve.point(s.t.min()).distance(s.curve.point(s.t.max())))
        .collect()
}

/// A wall 6 high that is no cylinder, its net's last quarter bulged or its first, and a block whose
/// corner edge stands inside it: two of the block's sides cut that quarter in an upright line each,
/// whichever way the net runs, wherever it starts, and however far out its knots do.
#[test]
fn a_wall_is_cut_past_its_rounded_period() {
    let doc = Document::default();
    // the middle of the quarter and its bulge, the block's corner and its side from there, and the parts
    // of the net's turn that hold the quarter
    let last = ((7, 6.0), ([1.0, 3.0], [1.0, 0.0]), [[2, 4], [3, 4]]);
    let first = ((1, -6.0), ([-1.0, 3.0], [0.0, 1.0]), [[0, 2], [0, 1]]);
    for (quarter, (bulge, (corner, side), parts)) in
        (0..4).flat_map(|quarter| [(quarter, last), (quarter, first)])
    {
        let mut ring = quarter_arcs(5.0, 0);
        ring[bulge.0][0] = bulge.1;
        let rows = [2.0, 8.0].map(|z| {
            ring.map(|p| {
                let [x, y] = turned(p, quarter);
                [x, y, z]
            })
        });
        let [x, y] = turned(corner, quarter);
        let [along, up] = turned(side, quarter);
        let frame = Frame::new(pt([x, y, -5.0]), Vec3::Z, Vec3::new(along, up, 0.0)).unwrap();
        let tool = block(&frame, [20.0; 3].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        for axis in [ParamAxis::U, ParamAxis::V] {
            for corners in [[0.0, 0.25, 0.5, 0.75, 1.0], ROUNDED_SHORT, ROUNDED_LATE] {
                let net = round_net(axis, corners, &rows).unwrap();
                for part in parts {
                    let over = part.map(|k: usize| corners[k]);
                    let (wall, _) = round_sheet(&net, axis, over, &doc).unwrap();
                    let what = format!("{axis:?} {corners:?} from {quarter}, over {over:?}");
                    for got in [cuts(&wall, &tool), cuts(&tool, &wall)] {
                        assert_eq!(got.len(), 2, "{what}: {got:?}");
                        assert!(
                            got.iter().all(|l| (l - 6.0).abs() < 1e-4),
                            "{what}: {got:?}"
                        );
                    }
                }
            }
        }
    }
}

/// A cylinder's wall of radius 5 and height 10 less a block that goes through the middle of its last quarter:
/// 2 of it by 4, 8.0543 in area, are gone, however the net runs. On knots so far out the cut may still be
/// refused, but the wall may not come back whole.
#[test]
fn a_block_through_the_last_quarter_does_not_leave_the_wall_whole() {
    let doc = Document::default();
    let rows = [0.0, 10.0].map(|z| quarter_arcs(5.0, 0).map(|[x, y]| [x, y, z]));
    let out = Vec3::new(0.5_f64.sqrt(), 0.5_f64.sqrt(), 0.0);
    let corner = out * 4.0 - Vec3::Z.cross(out) + Vec3::Z * 3.0;
    let frame = Frame::new(pt(corner.to_array()), Vec3::Z, out).unwrap();
    let tool = block(&frame, [2.0, 2.0, 4.0].map(Length::from_mm), &doc)
        .unwrap()
        .body;
    let area = |b: &Brep| {
        let (accuracy, stop) = (RelAccuracy::new(1e-9).unwrap(), Stop::new());
        let (mut scratch, mut budget) = (Scratch::new(), Budget::new(50_000_000));
        scx_mass::area(b, accuracy, &mut scratch, &mut budget, &stop)
            .unwrap()
            .value
    };
    let gone = 4.0 * 10.0 * asin(0.2);
    for axis in [ParamAxis::U, ParamAxis::V] {
        for corners in [[0.0, 0.25, 0.5, 0.75, 1.0], ROUNDED_SHORT] {
            let net = round_net(axis, corners, &rows).unwrap();
            for part in [[2, 4], [3, 4]] {
                let over = part.map(|k: usize| corners[k]);
                let (wall, _) = round_sheet(&net, axis, over, &doc).unwrap();
                let what = format!("{axis:?} {corners:?}, over {over:?}");
                let whole = area(&wall);
                for (op, want) in [
                    (BooleanOp::Subtract, whole - gone),
                    (BooleanOp::Intersect, gone),
                ] {
                    match boolean(&wall, &tool, op, &mut PlainCx::new().cx(&doc)) {
                        Ok(made) => {
                            let got = area(&made.body);
                            assert!(
                                (got - want).abs() < 1e-4,
                                "{what} {op:?}: {got}, not {want}"
                            );
                        }
                        Err(e) => assert!(corners == ROUNDED_SHORT, "{what} {op:?}: {e:?}"),
                    }
                }
            }
        }
    }
}
