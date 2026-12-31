// Written for solidcorex. Apache-2.0.
//! The inner rim of a hollow part's open end, blended by more than the wall is thick, beside a bent wall
//! (row `PF12949`, issue #3668). The blend's edge on the flat end runs past the end's other rim, and the
//! wall ends lower there. It was refused from the wall's thickness on.
//!
//! The volumes are integrals over sections square to the rim, or to the curve of the ball's centres: both
//! lie in a plane, so a section's points at the distance `u` from the curve sweep `1 + k u` of its length.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::suboptimal_flops
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Overflow, RollWhy, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{block, cut, edges_at, frame, mm, p2, polygon, revolve_in, sound, vol, with_cx};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn meet(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Intersect, cx).unwrap().body)
}

/// `b` with the edges through `at` chamfered or rounded (`round`) by `d` in one call.
fn blended(
    b: &Brep,
    at: &[[f64; 3]],
    d: f64,
    round: bool,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let (size, section) = if round {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: edges_at(b, at),
        size,
        section,
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx)
}

/// What one call takes from `b` by a chamfer or a round (`round`) of `d` at the edges through `at`.
fn took(case: &str, b: &Brep, at: &[[f64; 3]], d: f64, round: bool, proofs: Proofs) -> f64 {
    let done = blended(b, at, d, round, proofs);
    let done = done.unwrap_or_else(|e| panic!("{case} {proofs:?}: {e:?}"));
    sound(case, &done.done.body);
    // of every picked edge nothing is left, and it has a face of its own
    for e in edges_at(b, at) {
        assert!(done.made.iter().any(|m| m.edge() == e), "{case} {proofs:?}");
        assert!(done.done.body.edge(e).is_none(), "{case} {proofs:?}");
    }
    vol(b) - vol(&done.done.body)
}

/// A quarter ring about z, `r` its inner and outer radius and `h` its height, its outer bottom edge
/// rounded by `round`, hollowed out to a wall of `w` through its end at x = 0.
fn ring(r: [f64; 2], h: f64, round: f64, w: f64) -> Brep {
    // a revolve is about its frame's y axis
    let up = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let turned = |r: [f64; 2], z: [f64; 2], a: f64| {
        let (foot, side) = (p2(r[1] - a, z[0]), p2(r[1], z[0] + a));
        let corners = [p2(r[1], z[1]), p2(r[0], z[1]), p2(r[0], z[0])];
        let mut outline = vec![
            Segment::arc(p2(r[1] - a, z[0] + a), foot, side, Sense::Forward),
            Segment::line(side, corners[0]),
        ];
        outline.extend([
            Segment::line(corners[0], corners[1]),
            Segment::line(corners[1], corners[2]),
            Segment::line(corners[2], foot),
        ]);
        revolve_in(&up, outline)
    };
    let far = 2.0 * r[1];
    let outer = meet(
        &turned(r, [-h, 0.0], round),
        &block([0.0, 0.0, -2.0 * h], [far, far, 3.0 * h]),
    );
    let hollow = meet(
        &turned([r[0] + w, r[1] - w], [w - h, -w], round - w),
        &block([-far, w, -2.0 * h], [2.0 * far, far, 3.0 * h]),
    );
    cut(&outer, &hollow)
}

/// A point on the hollow's rounded edge at the open end, and on the two lines beside it.
fn chain(r: [f64; 2], h: f64, round: f64, w: f64) -> [[f64; 3]; 3] {
    let k = (round - w) * FRAC_1_SQRT_2;
    [
        [0.0, r[1] - round + k, round - h - k],
        [0.0, r[1] - w, -0.5 * h],
        [0.0, 0.5 * (r[0] + r[1]), w - h],
    ]
}

/// The issue's ring, the rounded edge alone: the blend runs on past both of its ends.
#[test]
fn a_chamfer_of_the_arc_alone_wider_than_the_wall() {
    let b = ring([20.0, 160.0], 120.0, 16.0, 8.0);
    let at = &chain([20.0, 160.0], 120.0, 16.0, 8.0)[..1];
    for proofs in MODES {
        // at the wall's thickness and just under it as before, then past it
        for (d, truth) in [
            (7.9, 973.0550),
            (8.0, 1003.3594),
            (9.0, 1323.4475),
            (16.0, 4183.9335),
        ] {
            let got = took("the arc", &b, at, d, false, proofs);
            assert!((got - truth).abs() < 5e-3, "{d} {proofs:?}: {got}");
        }
    }
}

/// The same by a round. Under Prove the Boolean doesn't yet settle the torus against the round's sheet
/// along the line they touch on, and the call is refused.
#[test]
fn a_round_of_the_arc_alone_wider_than_the_wall() {
    let b = ring([20.0, 160.0], 120.0, 16.0, 8.0);
    let at = &chain([20.0, 160.0], 120.0, 16.0, 8.0)[..1];
    let got = took("the arc", &b, at, 9.0, true, Proofs::Sample);
    assert!((got - 462.4241).abs() < 5e-3, "{got}");
}

/// The rounded edge with the two lines it runs on into, as a tangent chain picks them; the last is
/// SolidCraft's part.
#[test]
fn a_chamfer_of_the_chain_wider_than_the_wall() {
    let cases = [
        ([20.0, 160.0], 120.0, 16.0, 8.0, 7.0, 5573.4377),
        ([20.0, 160.0], 120.0, 16.0, 8.0, 9.0, 9130.5635),
        ([20.0, 160.0], 120.0, 16.0, 8.0, 16.0, 22030.2726),
        ([25.0, 200.0], 150.0, 20.0, 10.0, 20.0, 43027.8760),
    ];
    for (r, h, round, w, d, truth) in cases {
        let b = ring(r, h, round, w);
        for proofs in MODES {
            let got = took("the chain", &b, &chain(r, h, round, w), d, false, proofs);
            assert!((got - truth).abs() < 5e-3, "{r:?} {d} {proofs:?}: {got}");
        }
    }
}

/// A quarter of a pipe bent about the line x = -`big`, z = 0, or a straight one that leans, below z = 0.
#[derive(Debug, Clone, Copy)]
enum Pipe {
    Bent { big: f64 },
    Leaning { by: f64 },
}

const HOLE: f64 = 12.0;
const WALL: f64 = 5.0;

impl Pipe {
    fn body(self) -> Brep {
        let below = block([-150.0, -150.0, -200.0], [300.0, 300.0, 200.0]);
        let tube = match self {
            Self::Bent { big } => {
                // its seams off the open ends
                let about = frame(
                    [-big, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [fmath::cos(0.6131f64), 0.0, fmath::sin(0.6131f64)],
                );
                let torus = |r: f64| {
                    with_cx(|cx| scx_make::torus(&about, mm(big), mm(r), cx).unwrap().body)
                };
                cut(&torus(HOLE + WALL), &torus(HOLE))
            }
            Self::Leaning { by } => {
                let axis = frame(
                    [0.0; 3],
                    [0.0, -1.0, 0.0],
                    [fmath::cos(by), 0.0, -fmath::sin(by)],
                );
                let post = |r: f64, z: [f64; 2]| {
                    revolve_in(
                        &axis,
                        polygon(&[[0.0, z[0]], [r, z[0]], [r, z[1]], [0.0, z[1]]]),
                    )
                };
                cut(
                    &post(HOLE + WALL, [-60.0, 40.0]),
                    &post(HOLE, [-52.0, 45.0]),
                )
            }
        };
        meet(&tube, &below)
    }

    /// How far (x, y, z) is from the hole's wall, negative in the hole.
    fn off(self, [x, y, z]: [f64; 3]) -> f64 {
        let across = match self {
            Self::Bent { big } => fmath::hypot(x + big, z) - big,
            Self::Leaning { by } => x * fmath::cos(by) - z * fmath::sin(by),
        };
        fmath::hypot(across, y) - HOLE
    }

    /// A point of the hole's rim, at the angle 1 about the pipe's middle.
    fn rim(self) -> [f64; 3] {
        let x = HOLE * fmath::cos(1f64);
        let lean = match self {
            Self::Bent { .. } => 1.0,
            Self::Leaning { by } => fmath::cos(by),
        };
        [x / lean, HOLE * fmath::sin(1f64), 0.0]
    }

    /// What a blend of `d` takes of the hole's rim.
    fn taken(self, d: f64, round: bool) -> f64 {
        self.taken_within(f64::INFINITY, d, round)
    }

    /// The same of what is nearer than `far_off` to the z axis alone.
    fn taken_within(self, far_off: f64, d: f64, round: bool) -> f64 {
        let (turns, rows) = (180, 400);
        // the curve the sections are square to, about the pipe's middle: the rim, or the ball's centres
        let (deep, clear) = if round { (d, d) } else { (0.0, 0.0) };
        let far = |a: f64| {
            root(0.0, 40.0, |m| {
                self.off([m * fmath::cos(a), m * fmath::sin(a), -deep]) - clear
            })
        };
        let step = 1e-3;
        let mut sum = 0.0;
        for i in 0..turns {
            let a = TAU * (f64::from(i) + 0.5) / f64::from(turns);
            let (q, p, m) = (far(a), far(a + step), far(a - step));
            let (d1, d2) = ((p - m) / (2.0 * step), (p - 2.0 * q + m) / (step * step));
            let ds = fmath::hypot(q, d1);
            let bend = (q * q + 2.0 * d1 * d1 - q * d2) / fmath::powi(ds, 3);
            let (sin, cos) = fmath::sin_cos(a);
            let c = [q * cos, q * sin];
            let n = [(d1 * sin + q * cos) / ds, -(d1 * cos - q * sin) / ds];
            // the wall in the section, `clear` of 0 the hole's and of the wall's thickness the pipe's
            let at = |v: f64, thick: f64| {
                root(-HOLE - d, 60.0, |u| {
                    self.off([c[0] + u * n[0], c[1] + u * n[1], -v]) - thick
                })
            };
            let foot = if round {
                let g = 1e-4;
                let rise = |z: f64| self.off([c[0], c[1], z - d]);
                [d + d * (rise(g) - rise(-g)) / (2.0 * g), 0.0]
            } else {
                // `d` along the wall's section
                let (h, mut run, mut v, mut u) = (d / 400.0, 0.0, 0.0, 0.0);
                loop {
                    let next = at(v + h, 0.0);
                    let s = fmath::hypot(h, next - u);
                    if run + s >= d {
                        let part = (d - run) / s;
                        break [v + part * h, u + part * (next - u)];
                    }
                    (run, v, u) = (run + s, v + h, next);
                }
            };
            for j in 0..rows {
                // a round's rows closer together at the top, where it is level
                let s = (f64::from(j) + 0.5) / f64::from(rows);
                let (v, dv) = if round { (s * s, 2.0 * s) } else { (s, 1.0) };
                let (v, dv) = (foot[0] * v, foot[0] * dv / f64::from(rows));
                let cut = if round {
                    -(d * d - (v - d) * (v - d)).max(0.0).sqrt()
                } else {
                    d + (foot[1] - d) * v / foot[0]
                };
                let edge = root(-HOLE - d, 60.0, |u| {
                    fmath::hypot(c[0] + u * n[0], c[1] + u * n[1]) - far_off
                });
                let (from, to) = (at(v, 0.0), cut.min(at(v, WALL)).min(edge));
                if to > from {
                    sum += ds * dv * ((to - from) + bend * (to * to - from * from) / 2.0);
                }
            }
        }
        sum * TAU / f64::from(turns)
    }
}

/// Where `f`, rising, is nought between `lo` and `hi`.
fn root(mut lo: f64, mut hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    for _ in 0..46 {
        let m = 0.5 * (lo + hi);
        if f(m) < 0.0 { lo = m } else { hi = m }
    }
    0.5 * (lo + hi)
}

/// A bent pipe's rim, under the wall's thickness, at it and past it.
#[test]
fn a_blend_of_a_bent_pipe_s_rim_wider_than_its_wall() {
    let pipe = Pipe::Bent { big: 40.0 };
    let b = pipe.body();
    for (d, round) in [
        (4.0, false),
        (5.0, false),
        (6.0, false),
        (11.0, false),
        (4.0, true),
        (6.0, true),
        (9.0, true),
    ] {
        let truth = pipe.taken(d, round);
        for proofs in MODES {
            let got = took("a bent pipe", &b, &[pipe.rim()], d, round, proofs);
            assert!(
                (got - truth).abs() < 5e-3,
                "{d} {round} {proofs:?}: {got}, not {truth}"
            );
        }
    }
}

/// Both its ends in one call take twice what one does.
#[test]
fn both_rims_of_a_bent_pipe_wider_than_its_wall() {
    let pipe = Pipe::Bent { big: 40.0 };
    let (b, [x, y, z]) = (pipe.body(), pipe.rim());
    let near_and_far = [[x, y, z], [-80.0 - x, y, z]];
    let far_and_near = [near_and_far[1], near_and_far[0]];
    let truth = 2.0 * pipe.taken(6.0, false);
    for proofs in MODES {
        for at in [near_and_far, far_and_near] {
            let got = took("both ends", &b, &at, 6.0, false, proofs);
            assert!((got - truth).abs() < 1e-2, "{proofs:?}: {got}, not {truth}");
        }
    }
}

/// A round where a straight pipe is cut off at a slant; a chamfer there was made before.
#[test]
fn a_blend_of_a_leaning_pipe_s_rim_wider_than_its_wall() {
    let pipe = Pipe::Leaning { by: PI / 9.0 };
    let b = pipe.body();
    for (d, round) in [(6.0, false), (4.0, true), (6.0, true), (8.0, true)] {
        let truth = pipe.taken(d, round);
        for proofs in MODES {
            let got = took("a leaning pipe", &b, &[pipe.rim()], d, round, proofs);
            assert!(
                (got - truth).abs() < 5e-3,
                "{d} {round} {proofs:?}: {got}, not {truth}"
            );
        }
    }
}

/// `b` with the box from `lo` to `hi` joined to it.
fn with_box(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    with_cx(|cx| {
        boolean(b, &block(lo, size), BooleanOp::Union, cx)
            .unwrap()
            .body
    })
}

/// A rib on the pipe's outside that lies flush with the open end is part of the end: the chamfer, which comes out
/// through the pipe's far side, runs on over it. One that ends short of the end, below the chamfer, is not
/// touched.
#[test]
fn a_rib_flush_with_the_open_end_is_part_of_it() {
    let pipe = Pipe::Bent { big: 40.0 };
    let plain = pipe.taken(9.0, false);
    let rib = |z: [f64; 2]| with_box(&pipe.body(), [-1.0, 16.0, z[0]], [1.0, 20.0, z[1]]);
    let (flush, below) = (rib([-7.0, 0.0]), rib([-12.0, -11.0]));
    for proofs in MODES {
        let at = &[pipe.rim()];
        let got = took("a flush rib", &flush, at, 9.0, false, proofs);
        // what the chamfer takes of the rib
        assert!(
            (got - plain - 14.956_472).abs() < 5e-3,
            "{proofs:?}: {got}, {plain} without"
        );
        let got = took("a rib below", &below, at, 9.0, false, proofs);
        assert!((got - plain).abs() < 5e-3, "{proofs:?}: {got}, not {plain}");
        // the rib whole, down to its last face
        let done = blended(&below, at, 9.0, false, proofs).unwrap().done.body;
        let corners = done.vertices().filter(|v| {
            let p = v.point();
            (p.x.abs() - 1.0).abs() < 1e-6 && p.y > 16.5 && p.z < -10.9 && p.z > -12.1
        });
        assert_eq!(corners.count(), 8, "{proofs:?}");
    }
}

/// A pocket sunk in the end beside the hollow is not the hollow: a chamfer of the hollow's rim that would cut the
/// pocket's walls is refused by that name, also where a slot opens the hollow at the side and the pocket is
/// the only other opening.
#[test]
fn a_pocket_in_the_open_end_is_not_cut() {
    let pipe = Pipe::Bent { big: 40.0 };
    let pocket = cut(&pipe.body(), &block([-0.5, 14.0, -3.0], [1.0, 1.0, 13.0]));
    let slotted = cut(&pocket, &block([-1.0, -30.0, -20.0], [2.0, 30.0, 30.0]));
    for proofs in MODES {
        let at = &[pipe.rim()];
        let e = blended(&pocket, at, 6.0, false, proofs).unwrap_err();
        let InsertError::Unrolled { overflow, why } = &e else {
            panic!("{proofs:?}: {e:?}");
        };
        assert!(matches!(**overflow, Overflow::Off { .. }), "{proofs:?}");
        let RollWhy::Blocked { face } = why else {
            panic!("{proofs:?}: {why:?}");
        };
        let b = pocket.face(*face).unwrap().bounding_box().unwrap();
        assert!(b.min().y > 13.9 && b.max().y < 15.1, "{proofs:?}: {b:?}");
        assert!(blended(&slotted, at, 6.0, false, proofs).is_err());
    }
}

/// A chamfer given by its width on the end and an angle runs down further where the wall bends away from it: 6
/// at 1.1 rad ends 11.8 below the end where the wall is straight, and 18.4 at the outside of the bend. The
/// block it is made on is 1.5 times the first deep, so it would end on the block's floor there: refused, not cut
/// short. At 5.1 it ends above the floor and is built.
#[test]
fn a_chamfer_that_would_end_on_the_blocks_floor_is_refused() {
    let pipe = Pipe::Bent { big: 40.0 };
    let b = pipe.body();
    let edges = edges_at(&b, &[pipe.rim()]);
    let rim = b.edge(edges[0]).unwrap();
    let along = rim.fins().map(|f| f.face).find(|f| {
        let flat = b.face(*f).unwrap().bounding_box().unwrap();
        flat.max().z - flat.min().z < 1e-3
    });
    for proofs in MODES {
        let by = |first: f64| {
            let size = Size::Chamfer(Chamfer::DistanceAngle {
                distance: mm(first),
                angle: 1.1,
                along: along.unwrap(),
            });
            let ask = BlendAsk {
                edges: edges.clone(),
                size,
                section: Section::Chord,
            };
            let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend(&b, &[ask], &mut cx)
        };
        sound("5.1 at 1.1", &by(5.1).unwrap().done.body);
        assert!(by(6.0).is_err(), "{proofs:?}");
    }
}

/// The end a ledge 4 wide inside a collar that rises 5 past it: a blend wider than the ledge ends at the collar,
/// which stays whole and is not cut away beneath, with proofs as by samples.
#[test]
fn a_collar_past_the_end_is_not_cut_away_beneath() {
    let pipe = Pipe::Bent { big: 40.0 };
    let circle = |r| crate::sc::circle([0.0, 0.0], r);
    let collar = crate::sc::extrude_xy(circle(25.0), vec![circle(16.0)], -7.0, 5.0);
    let b = crate::sc::union(&pipe.body(), &collar);
    for (d, round) in [(4.5, false), (6.0, false), (4.5, true)] {
        let truth = pipe.taken_within(16.0, d, round);
        for proofs in MODES {
            let got = took("a ledge", &b, &[pipe.rim()], d, round, proofs);
            assert!(
                (got - truth).abs() < 2e-2,
                "{d} {round} {proofs:?}: {got}, not {truth}"
            );
        }
    }
}

/// A loose box standing where the chamfer runs, clear of the pipe, is another solid: it stays as it is, and the
/// pipe loses what it loses without it.
#[test]
fn a_loose_box_in_the_way_stays_whole() {
    let pipe = Pipe::Bent { big: 40.0 };
    let b = with_box(&pipe.body(), [-1.0, 18.5, -1.5], [1.0, 19.5, -0.5]);
    for d in [6.0, 9.0] {
        let truth = pipe.taken(d, false);
        for proofs in MODES {
            let got = took("a loose box", &b, &[pipe.rim()], d, false, proofs);
            assert!(
                (got - truth).abs() < 5e-3,
                "{d} {proofs:?}: {got}, not {truth}"
            );
            let done = blended(&b, &[pipe.rim()], d, false, proofs)
                .unwrap()
                .done
                .body;
            assert_eq!(done.lumps().count(), 2, "{d} {proofs:?}");
            let corners = done.vertices().filter(|v| {
                let p = v.point();
                (p.x.abs() - 1.0).abs() < 1e-9
                    && ((p.y - 18.5).abs() < 1e-9 || (p.y - 19.5).abs() < 1e-9)
                    && ((p.z + 1.5).abs() < 1e-9 || (p.z + 0.5).abs() < 1e-9)
            });
            assert_eq!(corners.count(), 8, "{d} {proofs:?}");
        }
    }
}
