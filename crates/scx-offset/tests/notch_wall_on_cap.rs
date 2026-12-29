// Written for solidcorex. Apache-2.0.
//! Shells of blocks joined so that a notch's own wall and a piece of the body's outside, once the
//! notch is filled, lie in one plane (row `PF11361`). The notch's material has the two as one face.
//! Read as the outside alone it stayed where it was, and the notch's wall came out with nothing
//! behind it: 632 mm3 for 636, without a word.
//!
//! The truth is by hand, on the blocks' own grid. The least wall is measured from the shell's inner
//! corners to the space outside the body.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};

use crate::sc_b12::{block, mm, sound, union, vol};

/// Blocks by their corners `[lo, hi]`, on a grid of 4 in a cube of 16; the open planes (axis,
/// sense, place); the wall and the shell's volume.
struct Case {
    blocks: &'static [[[f64; 3]; 2]],
    open: &'static [(usize, f64, f64)],
    wall: f64,
    want: f64,
}

const CASES: [Case; 3] = [
    // 640 less the cavity 1 by 2 by 2 at the opening
    Case {
        blocks: &[
            [[12.0, 4.0, 8.0], [16.0, 16.0, 12.0]],
            [[8.0, 12.0, 0.0], [12.0, 16.0, 16.0]],
            [[8.0, 8.0, 12.0], [16.0, 16.0, 16.0]],
        ],
        open: &[(0, 1.0, 16.0)],
        wall: 3.0,
        want: 636.0,
    },
    Case {
        blocks: &[
            [[4.0, 12.0, 4.0], [16.0, 16.0, 12.0]],
            [[8.0, 8.0, 8.0], [16.0, 12.0, 16.0]],
            [[0.0, 12.0, 4.0], [16.0, 16.0, 8.0]],
            [[12.0, 4.0, 4.0], [16.0, 12.0, 16.0]],
        ],
        open: &[(1, 1.0, 16.0)],
        wall: 3.0,
        want: 948.0,
    },
    Case {
        blocks: &[
            [[12.0, 8.0, 4.0], [16.0, 16.0, 8.0]],
            [[0.0, 4.0, 0.0], [8.0, 16.0, 12.0]],
            [[8.0, 12.0, 4.0], [16.0, 16.0, 16.0]],
        ],
        open: &[(1, -1.0, 4.0), (1, 1.0, 16.0)],
        wall: 3.0,
        want: 1432.0,
    },
];

/// The least distance from `p` to the grid's cells outside the blocks, but for what lies before an
/// open plane.
fn to_outside(case: &Case, p: [f64; 3]) -> f64 {
    let mut least = f64::INFINITY;
    for i in 0..216 {
        let at = [i / 36, i / 6 % 6, i % 6].map(|c| 4.0 * f64::from(c) - 4.0);
        let within = |b: &[[f64; 3]; 2]| (0..3).all(|k| b[0][k] <= at[k] && at[k] < b[1][k]);
        let before = |&(k, sense, d): &(usize, f64, f64)| (at[k] + 2.0 - d) * sense > 0.0;
        if case.blocks.iter().any(within) || case.open.iter().any(before) {
            continue;
        }
        let off = |k: usize| (at[k] - p[k]).max(p[k] - at[k] - 4.0).max(0.0);
        least = least.min(Vec3::new(off(0), off(1), off(2)).length());
    }
    least
}

/// The blocks joined, the last first where `turned_round`, and set down by `place`, with the faces in the open planes.
fn body(case: &Case, place: &Affine, turned_round: bool) -> (Brep, Vec<FaceId>) {
    let one = |[lo, hi]: [[f64; 3]; 2]| block(lo, [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]]);
    let mut blocks = case.blocks.to_vec();
    if turned_round {
        blocks.reverse();
    }
    let mut all = one(blocks[0]);
    for &b in &blocks[1..] {
        all = union(&all, &one(b));
    }
    let on = |f: &scx_brep::Face<'_>| {
        let b = f.bounding_box().unwrap();
        (case.open.iter()).any(|&(k, _, d)| {
            [b.min(), b.max()]
                .iter()
                .all(|p| ([p.x, p.y, p.z][k] - d).abs() < 1e-3)
        })
    };
    let open = all.faces().filter(on).map(scx_brep::Face::id).collect();
    let mut draft = all.edit();
    draft.transform(place, &Document::default()).unwrap();
    (draft.finish(&Document::default()).unwrap().0, open)
}

#[test]
fn a_notchs_wall_in_one_plane_with_the_outside_keeps_its_thickness() {
    let axis = Vec3::new(0.3, -0.5, 0.8);
    let turned = Affine::rotation(Point3::new(3.0, -2.0, 7.0), axis, 0.7).unwrap();
    for (i, case) in CASES.iter().enumerate() {
        for (how, place) in [
            ("as drawn", Affine::IDENTITY),
            ("the last block first", Affine::IDENTITY),
            ("turned", turned),
        ] {
            let (body, open) = body(case, &place, how == "the last block first");
            assert!(!open.is_empty());
            let back = place.inverse().unwrap();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let name = format!("case {i} {how} {proofs:?}");
                let (doc, stop) = (Document::default(), Stop::new());
                let settings = Settings::new().with_proofs(proofs);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = shell(&body, &open, mm(-case.wall), Join::Extend, &mut cx);
                let made = made.unwrap_or_else(|e| panic!("{name}: {e:?}")).body;
                sound(&name, &made);
                let got = vol(&made);
                assert!((got - case.want).abs() < 1e-9 * case.want, "{name}: {got}");
                let inner = made.vertices().map(|v| {
                    let p = back.apply(v.point());
                    to_outside(case, [p.x, p.y, p.z])
                });
                let least = inner.filter(|&d| d > 1e-6).fold(f64::INFINITY, f64::min);
                assert!(
                    (least - case.wall).abs() < 1e-6,
                    "{name}: a wall of {least}"
                );
            }
        }
    }
}
