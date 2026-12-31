// Written for solidcorex. Apache-2.0.
//! Two bars of radius 13 and length 80 from one point, their far ends open and overlapping (issue
//! #905, row PF10834). Below about 18.5 degrees each end is two faces: a crescent, and a segment in
//! the V between the mouths.
//!
//! With every one of them open the shell is the joined bars less two bars of radius 13 less the
//! wall, from the wall to the ends. The volumes are that difference, integrated over slices square
//! to y, each the area of two rectangles joined, less that of two smaller ones.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::cylinder;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_num::vector3d::Vec3;
use scx_offset::{Join, OffsetError, OffsetUnsupported, ShellWhy, shell};
use scx_surface::Surface;

use crate::sc_b11::{frame, mm, p3, rel, sound, vol};

/// The joined bars `angle` degrees apart, with the faces in the planes of their far ends. A bar's
/// seam lies in the plane of the two, or square to it where `turned`.
fn bars(angle: f64, turned: [bool; 2]) -> (Brep, Vec<FaceId>) {
    bars_of([[13.0, 80.0]; 2], angle, turned)
}

/// [`bars`] of these radii and lengths.
fn bars_of(sizes: [[f64; 2]; 2], angle: f64, turned: [bool; 2]) -> (Brep, Vec<FaceId>) {
    let a = angle.to_radians();
    let ways = [[0.0, 0.0, 1.0], [sin(a), 0.0, cos(a)]];
    let across = [[1.0, 0.0, 0.0], [cos(a), 0.0, -sin(a)]];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let [one, two] = [0, 1].map(|i| {
        let seam = if turned[i] {
            [0.0, 1.0, 0.0]
        } else {
            across[i]
        };
        let f = frame([0.0; 3], ways[i], seam);
        cylinder(&f, mm(sizes[i][0]), mm(sizes[i][1]), &mut cx)
            .unwrap()
            .body
    });
    let body = boolean(&one, &two, BooleanOp::Union, &mut cx).unwrap().body;
    let ends = body.faces().filter(|f| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        ways.iter().zip(sizes).any(|(&[x, y, z], [_, long])| {
            let d = Vec3::new(x, y, z);
            let off = (p.frame().origin() - p3([0.0; 3])).dot(d) - long;
            p.frame().z().as_vec().cross(d).length() < 1e-9 && off.abs() < 1e-7
        })
    });
    let ends = ends.map(scx_brep::Face::id).collect();
    (body, ends)
}

fn shelled(body: &Brep, open: &[FaceId], wall: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    shell(body, open, mm(-wall), Join::Extend, &mut cx).map(|d| d.body)
}

#[test]
fn both_mouths_open_all_over_are_one_opening() {
    for (angle, wall, want) in [
        (12.7, 0.5, 4208.885856),
        (12.7, 2.0, 15877.811805),
        (12.7, 3.0, 22892.913969),
    ] {
        let (body, ends) = bars(angle, [false; 2]);
        assert_eq!(ends.len(), 4, "{angle}: two faces at each end");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{angle} degrees, wall {wall}, {proofs:?}");
            let made = shelled(&body, &ends, wall, proofs).unwrap();
            sound(&case, &made);
            assert!(rel(vol(&made), want) < 1e-9, "{case}: {}", vol(&made));
        }
    }
}

/// Row PF11015: bars of two lengths, their ends in planes apart. Past the shorter one's end plane
/// stands the longer one's wall, and the cavity goes under it, so the cavity's mouth on that plane
/// is no part of the open face. It came back with two loops that cross on one face, and the right
/// volume.
#[test]
fn a_mouth_that_runs_under_the_longer_bars_wall_is_cut_there() {
    for (angle, [r, long], want) in [
        (10.0, [13.0, 83.0], 15622.215629),
        (12.7, [13.0, 83.0], 16313.611872),
        (15.0, [13.0, 83.0], 16969.265036),
        (12.7, [13.0, 81.0], 16012.018977),
        (12.7, [13.0, 90.0], 17369.187003),
        (12.7, [10.0, 90.0], 15805.855500),
    ] {
        let (body, ends) = bars_of([[13.0, 80.0], [r, long]], angle, [false; 2]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{angle} degrees, {r} by {long}, {proofs:?}");
            let made =
                shelled(&body, &ends, 2.0, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made);
            assert!(rel(vol(&made), want) < 1e-9, "{case}: {}", vol(&made));
        }
    }
}

/// With the V's two faces closed a wall stands behind them, and the filling of the V must not grow
/// out under the open crescents: 16052.216 at wall 2, where 16133.826 came back.
#[test]
fn a_v_left_closed_narrows_no_mouth() {
    for (angle, turned) in [
        (12.7, [false; 2]),
        (13.0, [false; 2]),
        (12.7, [true; 2]),
        (12.7, [false, true]),
    ] {
        let (body, ends) = bars(angle, turned);
        let across = |f: FaceId| {
            let b = body.face(f).unwrap().bounding_box().unwrap();
            b.max().y - b.min().y
        };
        let mouths: Vec<FaceId> = ends.into_iter().filter(|&f| across(f) > 25.0).collect();
        assert_eq!(mouths.len(), 2);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for wall in [0.5, 2.0] {
                let made = shelled(&body, &mouths, wall, proofs);
                let Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                    ShellWhy::OpeningLost { face },
                ))) = made
                else {
                    panic!(
                        "{angle} degrees, {turned:?}, wall {wall}: {:?}",
                        made.map(|b| vol(&b))
                    );
                };
                assert!(mouths.contains(&face));
            }
        }
    }
}

/// With one bar's end closed beside the other's open one, the step between the two narrows to nothing at the V's
/// ends: the wall under the closed end passes the opening there, and the shell is refused by the step's name (row
/// `PF13047`). With the wall whole there the volumes would be 14852.49334, 16685.47588 and 17625.87922; it was built with
/// the open bar's cavity running on under the closed end, 14341.73251, 16560.98825 and 17606.70991.
#[test]
fn bars_with_one_end_open_and_the_other_closed_are_refused_for_the_step_between() {
    for angle in [5.0, 12.7, 16.0] {
        let (body, ends) = bars(angle, [false; 2]);
        let open: Vec<FaceId> = (ends.into_iter())
            .filter(|&f| {
                let face = body.face(f).unwrap();
                matches!(face.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-9)
            })
            .collect();
        assert_eq!(open.len(), 2, "{angle} degrees");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = shelled(&body, &open, 2.0, proofs);
            assert!(
                matches!(made, Err(OffsetError::FaceCloses { largest, .. }) if largest.mm() < 0.2),
                "{angle} degrees, one end closed, {proofs:?}: {:?}",
                made.map(|m| vol(&m))
            );
        }
    }
}

/// Three blocks 5 high whose inset has every corner of the body and yet would miss a stretch 1 by
/// 0.75 if it were read as the overlap of their sides: 132.265625 for 130.203125. Closed, it is that
/// shell or a refusal.
#[test]
fn a_stretch_left_out_between_right_corners_is_never_given() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let [first, rest @ ..] = [
        [2.0, 4.0, 5.0, 10.0],
        [1.0, 6.0, 8.0, 8.0],
        [0.0, 8.0, 3.0, 9.0],
    ]
    .map(|[x0, y0, x1, y1]: [f64; 4]| {
        let at = frame([x0, y0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let size = [x1 - x0, y1 - y0, 5.0].map(mm);
        scx_make::block(&at, size, &mut cx).unwrap().body
    });
    let body = rest.iter().fold(first, |a, b| {
        boolean(&a, b, BooleanOp::Union, &mut cx).unwrap().body
    });
    for proofs in [Proofs::Prove, Proofs::Sample] {
        match shelled(&body, &[], 1.125, proofs) {
            Ok(made) => {
                sound("the three blocks", &made);
                assert!(rel(vol(&made), 130.203_125) < 1e-9, "{}", vol(&made));
            }
            Err(e) => assert!(e.kind() == ErrorKind::Unsupported, "{e:?}"),
        }
    }
}
