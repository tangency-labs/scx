// Written for solidcorex. Apache-2.0.
//! A flat face that closes between others moved with it goes, its neighbours meeting over it (row
//! `PF10121`): prisms of plain sections, every wanted volume the area of the section's own
//! outline after the move, worked out by hand in the comments, times the depth.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::Motion;
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};
use scx_planar::{Region, Segment};

const DEPTH: f64 = 11.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

/// The section extruded [`DEPTH`] square to it, from a frame turned against every axis or from
/// the plain one.
fn prism(pts: &[[f64; 2]], turned: bool) -> (Brep, Frame) {
    let at = if turned {
        let z = Vec3::new(2.0, -3.0, 6.0) / 7.0;
        Frame::new(
            Point3::new(4.0, 1.0, -2.0),
            z,
            Vec3::new(3.0, 6.0, 2.0) / 7.0,
        )
    } else {
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X)
    }
    .unwrap();
    let next = pts.iter().cycle().skip(1);
    let sides = pts
        .iter()
        .zip(next)
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])));
    let region = Region::new(sides.collect(), vec![], Document::default().resolution()).unwrap();
    let made = with_cx(Proofs::Prove, |cx| {
        scx_make::extrude(&region, &at, Span::new(mm(0.0), mm(DEPTH)), cx)
    });
    (made.unwrap().body, at)
}

/// The side of the prism whose middle is `m` on the section.
fn side(b: &Brep, at: &Frame, m: [f64; 2]) -> FaceId {
    let p = at.origin()
        + at.x().as_vec() * m[0]
        + at.y().as_vec() * m[1]
        + at.z().as_vec() * (0.5 * DEPTH);
    let middle = |f: &scx_brep::Face<'_>| {
        let mut sum = Vec3::ZERO;
        for u in f.uses() {
            sum += u.start().point() - p;
        }
        sum.length() < 1e-6
    };
    b.faces().find(middle).unwrap().id()
}

/// `faces` moved out by `d` by both entries, in both orders and both proof modes: one volume, a
/// clean solid of as many faces as wanted, and each face of `gone` said to be used up after so far,
/// or to have ended short of its own plane having come so far.
fn moves(b: &Brep, faces: &[FaceId], d: f64, want: (f64, usize), gone: &[(FaceId, Gone)]) {
    let mut back = faces.to_vec();
    back.reverse();
    for ids in [faces.to_vec(), back] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for direct in [false, true] {
                let name = format!("by {d}, {ids:?}, {proofs:?}, direct {direct}");
                let (body, warnings) = with_cx(proofs, |cx| {
                    if direct {
                        direct::move_faces(b, &ids, Motion::Offset(mm(d)), cx)
                            .map(|m| (m.body, m.report.warnings))
                    } else {
                        let asks: Vec<_> = ids.iter().map(|&f| (f, mm(d))).collect();
                        offset_faces(b, &asks, Join::Extend, cx)
                            .map(|m| (m.body, m.report.warnings))
                    }
                })
                .unwrap_or_else(|e| panic!("{name}: {e}"));
                let checked =
                    with_cx(proofs, |cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
                assert!(
                    checked.is_clean() && checked.class == Class::Solid,
                    "{name}"
                );
                assert_eq!(body.faces().len(), want.1, "{name}");
                let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
                let rel = RelAccuracy::new(1e-12).unwrap();
                let v = volume(&body, rel, &mut s, &mut n, &Stop::new()).unwrap();
                assert!(
                    (v.value - want.0).abs() < 1e-8,
                    "{name}: {}",
                    v.value - want.0
                );
                let said: Vec<_> = warnings.iter().filter_map(lost).collect();
                assert_eq!(said.len(), gone.len(), "{name}: {warnings:?}");
                for &(f, how) in gone {
                    let ours = said.iter().find(|s| s.0 == f);
                    let is = ours.unwrap_or_else(|| panic!("{name}: {warnings:?}")).1;
                    let same = match (is, how) {
                        (Gone::UsedUp(a), Gone::UsedUp(b))
                        | (Gone::Short(Some(a)), Gone::Short(Some(b))) => (a - b).abs() < 1e-6,
                        (Gone::Short(None), Gone::Short(None)) => true,
                        _ => false,
                    };
                    assert!(same, "{name}: {is:?} for {how:?}");
                }
            }
        }
    }
}

/// How a face is said to be lost: used up after so far, or ended short having come so far, if
/// not carried back past where it began.
#[derive(Clone, Copy, Debug)]
enum Gone {
    UsedUp(f64),
    Short(Option<f64>),
}

fn lost(w: &Warning) -> Option<(FaceId, Gone)> {
    match (w.entity, &w.kind) {
        (Entity::Face(f), WarningKind::FaceUsedUp { after, .. }) => {
            Some((f, Gone::UsedUp(after.unwrap().mm())))
        }
        (_, WarningKind::EndedShort { lost, reached, .. }) => {
            Some((lost.unwrap(), Gone::Short(reached.map(|r| r.mm()))))
        }
        _ => None,
    }
}

/// Twice the area of a section, halved.
fn area(p: &[[f64; 2]]) -> f64 {
    let next = p.iter().cycle().skip(1);
    0.5 * p
        .iter()
        .zip(next)
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum::<f64>()
}

/// A step: the tread at 5, the riser from there to 8 at x 15, a slant falling 1 in 2 toward the
/// riser from (13, 9), the top at 9.
const STEP: [[f64; 2]; 7] = [
    [0.0, 0.0],
    [21.0, 0.0],
    [21.0, 5.0],
    [15.0, 5.0],
    [15.0, 8.0],
    [13.0, 9.0],
    [0.0, 9.0],
];

/// Tread and riser out by `d`: the riser at `15 + d` runs from `5 + d` to where the slant is there,
/// `8 - d / 2`, so it is `3 - 3 d / 2` high and gone at 2. Past that the tread meets the slant,
/// at `x = 31 - 2 (5 + d)`, `6 - 2 d` out from where the riser stood and so short of what was asked
/// of it.
#[test]
fn a_riser_used_up_between_its_tread_and_a_slant_goes() {
    for turned in [false, true] {
        let (b, at) = prism(&STEP, turned);
        let (tread, riser) = (side(&b, &at, [18.0, 5.0]), side(&b, &at, [15.0, 6.5]));
        for d in [1.0, 1.99, 2.0, 2.01, 2.4, 3.5] {
            let y = 5.0 + d;
            let (mut end, mut gone) = (STEP.to_vec(), vec![]);
            end[2][1] = y;
            if d < 2.0 {
                end[3] = [15.0 + d, y];
                end[4] = [15.0 + d, 8.0 - 0.5 * d];
            } else {
                end[3] = [31.0 - 2.0 * y, y];
                end.remove(4);
                gone.push((
                    riser,
                    if d > 2.0 {
                        Gone::Short((d < 3.0).then_some(6.0 - 2.0 * d))
                    } else {
                        Gone::UsedUp(2.0)
                    },
                ));
            }
            let want = (area(&end) * DEPTH, end.len() + 2);
            moves(&b, &[tread, riser], d, want, &gone);
        }
    }
}

/// Inward nothing closes: the riser grows.
#[test]
fn the_same_step_moved_in_keeps_its_riser() {
    let (b, at) = prism(&STEP, false);
    let (tread, riser) = (side(&b, &at, [18.0, 5.0]), side(&b, &at, [15.0, 6.5]));
    let mut end = STEP.to_vec();
    (end[2], end[3], end[4]) = ([21.0, 4.0], [14.0, 4.0], [14.0, 8.5]);
    moves(&b, &[tread, riser], -1.0, (area(&end) * DEPTH, 9), &[]);
}
