// Written for solidcorex. Apache-2.0.
//! A wall beside a rounded upright inside corner moves by either call, and the round keeps its radius and
//! follows it (#5054), under a flat top and under one that slopes along the wall.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::Stop;
use scx_num::fmath::{cos, sin};
use scx_offset::direct::move_faces;
use scx_offset::{Join, OffsetError, offset_faces};
use scx_surface::Surface;

use crate::sc_b12::{
    common, extrude_in, extrude_xy, face_at, fillet, frame, mm, polygon, sound, vol,
};

const ROUND: f64 = 2.0;

fn tan(a: f64) -> f64 {
    sin(a) / cos(a)
}

/// The part's front runs along x up to 20 and turns out by `turn` (radians) there; its top is at 50 there
/// and rises by `slope` along x.
#[derive(Clone, Copy, Debug)]
struct Part {
    turn: f64,
    slope: f64,
}

impl Part {
    /// The outline with the front moved out by `d`, the corner sharp.
    fn outline(self, d: f64) -> [[f64; 2]; 5] {
        let t = tan(self.turn);
        [
            [0.0, -d],
            [20.0 + d / t, -d],
            [50.0, -30.0 * t],
            [50.0, 40.0],
            [0.0, 40.0],
        ]
    }

    fn high(self, x: f64) -> f64 {
        50.0 + self.slope * (x - 20.0)
    }

    fn made(self) -> Brep {
        let whole = extrude_xy(polygon(&self.outline(0.0)), 0.0, 100.0);
        // under the top, seen along y
        let under = [
            [-10.0, -10.0],
            [60.0, -10.0],
            [60.0, self.high(60.0)],
            [-10.0, self.high(-10.0)],
        ];
        let along = frame([0.0, 100.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let under = extrude_in(&along, polygon(&under), Vec::new(), 0.0, 200.0);
        let whole = common(&whole, &under);
        fillet(&whole, &[[20.0, 0.0, 25.0]], ROUND)
    }

    /// The volume by hand with the front moved out by `d`: under the top over the sharp outline, and over what
    /// the round adds, the kite between the corner, its two tangent points and its centre less the sector.
    fn volume(self, d: f64) -> f64 {
        let over = |ring: &[[f64; 2]]| -> f64 {
            let [x0, y0] = ring[0];
            ring.windows(2)
                .skip(1)
                .map(|w| {
                    let ([x1, y1], [x2, y2]) = (w[0], w[1]);
                    let area = ((x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)) / 2.0;
                    area * self.high((x0 + x1 + x2) / 3.0)
                })
                .sum()
        };
        let outline = self.outline(d);
        let ([x, y], half) = (outline[1], self.turn / 2.0);
        let far = ROUND / cos(half);
        let centre = [x - sin(half) * far, y - cos(half) * far];
        let t = ROUND * tan(half);
        let on = [x + t * cos(self.turn), y - t * sin(self.turn)];
        let kite = over(&[[x, y], [x - t, y], centre, on]);
        let middle = centre[0] + sin(half) * 2.0 * ROUND * sin(half) / (3.0 * half);
        over(&outline) + kite.abs() - ROUND * ROUND * half * self.high(middle)
    }
}

/// The faces `picks` of `b` moved out by `d`, by the face offset and by the direct move.
fn moved(b: &Brep, picks: &[FaceId], d: f64, proofs: Proofs) -> [Result<Brep, OffsetError>; 2] {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks: Vec<_> = picks.iter().map(|&f| (f, mm(d))).collect();
    let offset = offset_faces(b, &asks, Join::Extend, &mut cx).map(|m| m.body);
    let direct = move_faces(b, picks, Motion::Offset(mm(d)), &mut cx).map(|m| m.body);
    [offset, direct]
}

#[test]
fn a_round_at_an_inside_corner_keeps_its_radius_beside_a_moved_wall() {
    for turn in [45.0_f64, 30.0] {
        for slope in [0.0, 0.2] {
            let part = Part {
                turn: turn.to_radians(),
                slope,
            };
            let b = part.made();
            assert!((vol(&b) - part.volume(0.0)).abs() < 1e-6, "{part:?}");
            let wall = face_at(&b, [10.0, 0.0, 25.0]);
            for (d, proofs) in [
                (-1.0, Proofs::Prove),
                (-1.0, Proofs::Sample),
                (1.0, Proofs::Prove),
                (1.0, Proofs::Sample),
            ] {
                for (m, how) in moved(&b, &[wall], d, proofs)
                    .into_iter()
                    .zip(["offset", "direct"])
                {
                    let what = format!("{part:?} by {d}, {proofs:?}, {how}");
                    let m = m.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    sound(&what, &m);
                    let (got, want) = (vol(&m), part.volume(d));
                    assert!((got - want).abs() < 1e-6, "{what}: {got}, by hand {want}");
                    let round = m.faces().find_map(|f| match f.surface() {
                        Surface::Cylinder(c) => Some(c.radius().mm()),
                        _ => None,
                    });
                    assert!(
                        round.is_some_and(|r| (r - ROUND).abs() < 1e-9),
                        "{what}: {round:?}"
                    );
                }
            }
        }
    }
}
