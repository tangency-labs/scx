// Written for solidcorex. Apache-2.0.
//! The flat end of a barrel moved out or in, once and again (solidcore's #37284, #38089): the wall is
//! an arc turned about the axis, its centre past the axis, and it carries on round its arc, or gets
//! shorter. A whole turn and part turns.
//!
//! **Truth.** The wall at height `z` is `c + sqrt(rho^2 - z^2)` from the axis, `rho` the arc's radius
//! and `c` (negative) its centre's place; the volume is half the turn times the integral of the
//! square.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_local::{GapCause, LocalError, LocalRefusal, Motion, ReplaceRefusal};
use scx_make::Turn;
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{asin, cos, powi, sin};
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Vec3;
use scx_offset::{Join, OffsetError, direct, offset_faces};
use scx_planar::{Region, Segment, Sense};
use scx_surface::{Extrusion, Procedural, Surface};

use crate::sc_b12::{
    cut, extrude_in, extrude_xy, face_at, frame, mm, p2, polygon, rel, sound, vol, with_cx,
};

/// The two operations that move an end, one in each proof mode.
const HOW: [(&str, Proofs); 2] = [("offset", Proofs::Prove), ("direct", Proofs::Sample)];

/// `b` with its face `f` moved out by `d`.
fn moved(b: &Brep, f: FaceId, d: f64, (how, proofs): (&str, Proofs)) -> Result<Brep, OffsetError> {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    if how == "offset" {
        offset_faces(b, &[(f, mm(d))], Join::Extend, &mut cx).map(|m| m.body)
    } else {
        direct::move_faces(b, &[f], Motion::Offset(mm(d)), &mut cx).map(|m| m.body)
    }
}

/// A barrel `end` in radius at its ends, `middle` half way, `half` its height, turned by `turn`.
#[derive(Clone, Copy, Debug)]
struct Barrel {
    end: f64,
    middle: f64,
    half: f64,
    turn: f64,
}

impl Barrel {
    /// The arc's radius and its centre's distance from the axis (negative past it).
    fn arc(&self) -> (f64, f64) {
        let bulge = self.middle - self.end;
        let rho = (bulge * bulge + self.half * self.half) / (2.0 * bulge);
        (rho, self.middle - rho)
    }

    fn made(&self) -> Brep {
        let (_, c) = self.arc();
        let (r, h) = (self.end, self.half);
        let segs = vec![
            Segment::line(p2(0.0, -h), p2(r, -h)),
            Segment::arc(p2(c, 0.0), p2(r, -h), p2(r, h), Sense::Forward),
            Segment::line(p2(r, h), p2(0.0, h)),
            Segment::line(p2(0.0, h), p2(0.0, -h)),
        ];
        let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let turn = if self.turn >= 2.0 * PI {
            Turn::Full
        } else {
            Turn::Partial {
                from: 0.0,
                to: self.turn,
            }
        };
        with_cx(|cx| {
            let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            scx_make::revolve(&region, &f, turn, cx).unwrap().body
        })
    }

    /// The volume with the top at `top`.
    fn volume(&self, top: f64) -> f64 {
        let (rho, c) = self.arc();
        let up_to = |z: f64| {
            let w = (rho * rho - z * z).sqrt();
            (c * c + rho * rho) * z - powi(z, 3) / 3.0 + c * (z * w + rho * rho * asin(z / rho))
        };
        self.turn / 2.0 * (up_to(top) - up_to(-self.half))
    }
}

#[test]
fn a_barrels_end_moved_stays_on_the_barrel() {
    stays([10.0, 12.0, 8.0]);
}

/// Its wall comes to within a mm of where it lies flat.
#[test]
fn a_round_barrels_end_moved_stays_on_the_barrel() {
    stays([6.0, 11.0, 9.0]);
}

#[test]
fn a_nearly_straight_barrels_end_moved_stays_on_the_barrel() {
    stays([20.0, 20.5, 5.0]);
}

fn stays([end, middle, half]: [f64; 3]) {
    let mut wrong = Vec::new();
    for turn in [2.0 * PI, PI, PI / 2.0, 2.8] {
        let b = Barrel {
            end,
            middle,
            half,
            turn,
        };
        let part = b.made();
        assert!(rel(vol(&part), b.volume(half)) < 1e-9, "{b:?}");
        for steps in [
            &[0.8][..],
            &[-1.0],
            &[0.05, 0.7],
            &[1.35],
            &[1.5, -2.5, 2.0],
        ] {
            for how in HOW {
                let (mut body, mut z) = (part.clone(), half);
                for d in steps {
                    let what = format!("{b:?} {steps:?} {how:?} at {z}");
                    let at = [0.3 * end * cos(turn / 2.0), 0.3 * end * sin(turn / 2.0), z];
                    match moved(&body, face_at(&body, at), *d, how) {
                        Err(e) => {
                            wrong.push(format!("{what}: {e:?}"));
                            break;
                        }
                        Ok(made) => body = made,
                    }
                    z += d;
                    sound(&what, &body);
                    if rel(vol(&body), b.volume(z)) > 1e-8 {
                        wrong.push(format!("{what}: {} not {}", vol(&body), b.volume(z)));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
}

/// The end of a barrel 20 high moved past where its wall comes to a point (at 16.248), and of a
/// rounder one past where its wall lies flat (at 10.6): nothing of the wall is there.
#[test]
fn a_barrels_end_moved_past_the_end_of_its_wall_is_refused() {
    for turn in [2.0 * PI, 2.8] {
        for (end, middle, half, reach, point) in [
            (10.0, 12.0, 8.0, 16.248_076_8, true),
            (6.0, 11.0, 9.0, 10.6, false),
        ] {
            let b = Barrel {
                end,
                middle,
                half,
                turn,
            };
            let part = b.made();
            let at = [
                0.3 * end * cos(turn / 2.0),
                0.3 * end * sin(turn / 2.0),
                half,
            ];
            let top = face_at(&part, at);
            for past in [0.01, 0.1, 3.0, 40.0] {
                for how in HOW {
                    let made = moved(&part, top, reach + past - half, how);
                    let e = made.map(|b| vol(&b)).unwrap_err();
                    let named = matches!(&e, OffsetError::Local(LocalError::Refused(
                    LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose { cause, .. })))
                    if match cause {
                        GapCause::FaceCloses { face } => point && *face == top,
                        GapCause::NoCurve { .. } => !point,
                        _ => false,
                    });
                    assert!(named, "{b:?} past {past} {how:?}: {e:?}");
                }
            }
        }
    }
}

/// The same rounder barrel moved to just short of where its wall lies flat: it is met there, over a stretch of the
/// arc of a few hundredths and less.
#[test]
fn a_barrels_end_moved_to_just_before_its_wall_lies_flat_is_right() {
    for turn in [2.0 * PI, 2.8] {
        let b = Barrel {
            end: 6.0,
            middle: 11.0,
            half: 9.0,
            turn,
        };
        let part = b.made();
        let at = [1.8 * cos(turn / 2.0), 1.8 * sin(turn / 2.0), 9.0];
        for short in [0.1, 0.01, 0.001] {
            for how in HOW {
                let what = format!("{b:?} short by {short}, {how:?}");
                let made = moved(&part, face_at(&part, at), 1.6 - short, how);
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                sound(&what, &made);
                let want = b.volume(10.6 - short);
                assert!(
                    rel(vol(&made), want) < 1e-8,
                    "{what}: {} for {want}",
                    vol(&made)
                );
            }
        }
    }
}

/// A cubic that goes on past its end by 0.189 and turns back there.
const TURNING: [[f64; 2]; 4] = [[10.0, -8.0], [11.0, 2.0], [9.5, 7.0], [9.0, 8.0]];

/// The prism over that cubic, its wall on the extrusion of the cubic and not on a net: the wall goes on as the cubic
/// itself up to where it turns back. Past that it is refused.
#[test]
fn a_wall_on_the_extrusion_of_a_spline_goes_on_as_the_spline() {
    let [a, b, c, e] = TURNING.map(|p| p2(p[0], p[1]));
    let l = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
    let segs = vec![
        l([0.0, -8.0], TURNING[0]),
        Segment::cubic(a, b, c, e),
        l(TURNING[3], [0.0, 8.0]),
        l([0.0, 8.0], [0.0, -8.0]),
    ];
    let part = extrude_xy(segs, 0.0, 20.0);
    let ends = [TURNING[0], TURNING[3]];
    let edge = part.edges().find(|e| {
        let at = [e.start().point(), e.end().point()];
        at.iter()
            .all(|p| p.z.abs() < 1e-9 && ends.iter().any(|q| (p.x - q[0]).abs() < 1e-9))
    });
    let edge = edge.unwrap();
    let walls = edge.fins().map(|x| x.face);
    let on = |f: &FaceId| matches!(part.face(*f).unwrap().surface(), Surface::Nurbs(_));
    let wall = walls.into_iter().find(on).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("no curve");
    };
    let up = Extent1d::new(0.0, 20.0).unwrap();
    let whole = Extrusion::new(curve, *interval, Vec3::Z, up).unwrap();
    let doc = Document::default();
    let mut draft = part.edit();
    draft
        .edit_face(wall, |r| {
            r.surface = Surface::Procedural(Arc::new(Procedural::new(whole).unwrap()));
        })
        .unwrap();
    let part = draft.finish(&doc).unwrap().0;

    // the cubic over t, and the area left of it up to where it is `d` past its end
    let at = |k: usize, t: f64| {
        let ([a, b, c, e], s) = (TURNING.map(|p| p[k]), 1.0 - t);
        s * s * s * a + 3.0 * s * s * t * b + 3.0 * s * t * t * c + t * t * t * e
    };
    let slope = |t: f64| {
        let ([a, b, c, e], s) = (TURNING.map(|p| p[1]), 1.0 - t);
        3.0 * (s * s * (b - a) + 2.0 * s * t * (c - b) + t * t * (e - c))
    };
    let want = |d: f64| {
        let (mut lo, mut hi) = (1.0, 1.127);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if at(1, mid) < 8.0 + d {
                lo = mid
            } else {
                hi = mid
            }
        }
        // Boole's rule is exact for the fifth degree
        let f = |k: f64| at(0, lo * k / 4.0) * slope(lo * k / 4.0);
        20.0 * lo / 90.0
            * (7.0 * f(0.0) + 32.0 * f(1.0) + 12.0 * f(2.0) + 32.0 * f(3.0) + 7.0 * f(4.0))
    };
    assert!((want(0.0) - 20.0 * 161.0).abs() < 1e-7, "{}", want(0.0));
    let top = [3.0, 8.0, 10.0];
    moves("on its definition", &part, top, &[0.05, 0.15, 0.188], &want);
    for by in [0.2, 0.5, 6.0] {
        for how in HOW {
            let e = moved(&part, face_at(&part, top), by, how)
                .map(|b| vol(&b))
                .unwrap_err();
            let named = matches!(
                &e,
                OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                    ReplaceRefusal::GapDoesNotClose {
                        cause: GapCause::NoCurve { .. },
                        ..
                    }
                )))
            );
            assert!(named, "by {by} {how:?}: {e:?}");
        }
    }
}

/// `part`'s face at `at` moved by each of `by`, both ways: the volume is `want` of the step, on a clean body.
fn moves(what: &str, part: &Brep, at: [f64; 3], by: &[f64], want: &dyn Fn(f64) -> f64) {
    assert!(rel(vol(part), want(0.0)) < 1e-9, "{what}");
    for &d in by {
        for how in HOW {
            let what = format!("{what} by {d}, {how:?}");
            let made = moved(part, face_at(part, at), d, how);
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert!(rel(vol(&made), want(d)) < 1e-9, "{what}: {}", vol(&made));
            sound(&what, &made);
        }
    }
}

/// An arch whose two ends both stand on the moved flat, turned: a ring under half an ellipse about (8, 0), 4 wide
/// and 5 high, cut off at a height of 1. Its section above `h` is `20 (acos(s) - s sqrt(1 - s^2))`, `s = h / 5`.
#[test]
fn both_ends_of_an_arch_stay_on_it() {
    let x = 4.0 * (1.0_f64 - 0.04).sqrt();
    let (a, b) = (p2(8.0 + x, 1.0), p2(8.0 - x, 1.0));
    let segs = vec![
        Segment::ellipse(
            p2(8.0, 0.0),
            Vec2::new(0.0, 5.0),
            0.8,
            [a, b],
            Sense::Forward,
        ),
        Segment::line(b, a),
    ];
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let part = with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::revolve(&region, &f, Turn::Full, cx).unwrap().body
    });
    let want = |d: f64| {
        let s = (1.0 - d) / 5.0;
        2.0 * PI * 8.0 * 20.0 * (PI / 2.0 - asin(s) - s * (1.0 - s * s).sqrt())
    };
    moves("arch", &part, [8.0, 0.0, 1.0], &[-0.5, 0.1, 0.5], &want);
}

/// The same walls not turned but extruded, and one with a leaned cap, are as they were. The arc runs on round
/// itself; a cubic, which has no shape of its own past its end, along its tangent there.
#[test]
fn the_ends_of_extruded_walls_are_as_before() {
    let l = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
    let wall = |side: Segment, x: f64| {
        let segs = vec![
            l([0.0, -8.0], [10.0, -8.0]),
            side,
            l([x, 8.0], [0.0, 8.0]),
            l([0.0, 8.0], [0.0, -8.0]),
        ];
        extrude_xy(segs, 0.0, 20.0)
    };
    // x = -5 + sqrt(289 - y^2)
    let arc = Segment::arc(p2(-5.0, 0.0), p2(10.0, -8.0), p2(10.0, 8.0), Sense::Forward);
    let up_to = |y: f64| -5.0 * y + (y * (289.0 - y * y).sqrt() + 289.0 * asin(y / 17.0)) / 2.0;
    let want = |d: f64| 20.0 * (up_to(8.0 + d) - up_to(-8.0));
    let by = [-1.0, -0.5, 0.5, 1.0];
    moves("arc", &wall(arc, 10.0), [3.0, 8.0, 10.0], &by, &want);

    // 177.05 by Green's theorem; the tangent at (9, 8) falls 3 in 4
    let cubic = Segment::cubic(p2(10.0, -8.0), p2(13.0, -3.0), p2(12.0, 4.0), p2(9.0, 8.0));
    let want = |d: f64| 20.0 * (177.05 + 9.0 * d - 0.375 * d * d);
    moves(
        "cubic",
        &wall(cubic, 9.0),
        [3.0, 8.0, 10.0],
        &[0.5, 1.0],
        &want,
    );

    // one that would bend back 0.19 past its end if it went on as the cubic it is; 161.0 by Green's theorem, the
    // tangent at (9, 8) falls 1 in 2
    let [a, b, c, e] = TURNING.map(|p| p2(p[0], p[1]));
    let want = |d: f64| 20.0 * (161.0 + 9.0 * d - 0.25 * d * d);
    moves(
        "turning cubic",
        &wall(Segment::cubic(a, b, c, e), 9.0),
        [3.0, 8.0, 10.0],
        &[0.1, 0.25, 2.0, 6.0],
        &want,
    );

    // an ellipse 10 by 8, 10 high on its axis under a cap that leans 3 in 4
    let (e, w, v) = (p2(5.0, 0.0), p2(-5.0, 0.0), Vec2::new(5.0, 0.0));
    let half = |ends| Segment::ellipse(p2(0.0, 0.0), v, 0.8, ends, Sense::Forward);
    let lean = frame([0.0, 0.0, 10.0], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0]);
    let square = [[-30.0, -30.0], [30.0, -30.0], [30.0, 30.0], [-30.0, 30.0]];
    let off = extrude_in(&lean, polygon(&square), vec![], 0.0, 40.0);
    let part = cut(
        &extrude_xy(vec![half([e, w]), half([w, e])], 0.0, 30.0),
        &off,
    );
    let want = |d: f64| 20.0 * PI * (10.0 + d / 0.8);
    moves(
        "leaned cap",
        &part,
        [0.0, 1.0, 9.25],
        &[-1.0, 0.3, 2.0],
        &want,
    );
}
