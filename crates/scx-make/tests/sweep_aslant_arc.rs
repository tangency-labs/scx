// Written for solidcorex. Apache-2.0.
//! A sweep whose path starts along an arc that the profile stands aslant to (PF14310), with a
//! sharp corner somewhere on its way.
//!
//! Truth, from no kernel code: a profile point that stands `d` to the left of the path and `s`
//! ahead of it goes along a line at `d` and about an arc's centre at the distance it has from
//! it. On each side of a corner it goes as far as it is no nearer the corner's other side; outside
//! the corner it goes straight on, or stops short, at the plane that halves it. The volume is what
//! the profile's strips at each `d` sweep on that way.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_4, FRAC_PI_6, PI};

use scx_make::{MakeError, Refusal, Unsupported};
use scx_num::fmath;

use crate::sweep_corner_beside_arc::{Bit, Go, MODES, Shape, built_leaning, sides};

/// The place a profile point is at on one side of the path, and what its strip sweeps by then.
struct Run<'a> {
    bits: &'a [Bit],
    total: f64,
    d: f64,
    s: f64,
    lean: f64,
}

impl Run<'_> {
    fn bit(&self, mut t: f64) -> (&Bit, f64) {
        for (i, b) in self.bits.iter().enumerate() {
            if t <= b.length || i + 1 == self.bits.len() {
                return (b, t);
            }
            t -= b.length;
        }
        panic!("no side is empty")
    }

    /// Where the point is once the path is at `t`; before and after the side, straight on.
    fn at(&self, t: f64) -> [f64; 2] {
        let (b, on) = self.bit(t);
        let held = on.clamp(0.0, b.length);
        let (p, way) = b.place(held, self.d);
        let (sin, cos) = fmath::sin_cos(way);
        let ahead = self.s + on - held;
        [p[0] + ahead * cos, p[1] + ahead * sin]
    }

    /// The area its strip, one wide in the profile, sweeps from `a` to `b`.
    fn swept(&self, a: f64, b: f64) -> f64 {
        let (sin, cos) = fmath::sin_cos(self.lean);
        let mut from = 0.0;
        let mut all = 0.0;
        let straight =
            (a.min(0.0) - b.min(0.0)).abs() + (a.max(self.total) - b.max(self.total)).abs();
        for bit in self.bits {
            let (lo, hi) = (a.max(from), b.min(from + bit.length));
            let rate = (1.0 - bit.bend * self.d) * cos - bit.bend * self.s * sin;
            all += rate * (hi - lo).max(0.0);
            from += bit.length;
        }
        all + straight * cos
    }
}

/// How much a strip of the profile `w` to the left, one wide, sweeps in all.
fn swept(path: &[(f64, Vec<Bit>, f64)], lean: f64, w: f64) -> f64 {
    let n = path.len();
    let (sin, cos) = fmath::sin_cos(lean);
    let mut all = 0.0;
    for (k, (before, bits, after)) in path.iter().enumerate() {
        let total: f64 = bits.iter().map(|b| b.length).sum();
        let run = Run {
            bits,
            total,
            d: w * cos,
            s: w * sin,
            lean,
        };
        let far = 6.0 * w.abs() + 1.0;
        // how far from the side's middle it goes, to its end or its start
        let goes = |turn: f64, from_end: bool| {
            if turn == 0.0 {
                return 0.5 * total;
            }
            let other = &path[if from_end {
                (k + 1) % n
            } else {
                (k + n - 1) % n
            }]
            .1;
            let (corner, way) = if from_end {
                let l = bits.last().unwrap();
                l.place(l.length, 0.0)
            } else {
                bits[0].place(0.0, 0.0)
            };
            // along the plane that halves the corner, to its inside, and across it, out of this side
            let half = way + if from_end { 0.5 * turn } else { -0.5 * turn };
            let (sh, ch) = fmath::sin_cos(half);
            let inward = [-sh * turn.signum(), ch * turn.signum()];
            let out = if from_end { [ch, sh] } else { [-ch, -sh] };
            let kept = |t: f64| {
                let q = run.at(if from_end {
                    0.5 * total + t
                } else {
                    0.5 * total - t
                });
                let v = [q[0] - corner[0], q[1] - corner[1]];
                if v[0] * inward[0] + v[1] * inward[1] <= 0.0 {
                    return v[0] * out[0] + v[1] * out[1] <= 0.0;
                }
                let near =
                    |side: &[Bit]| side.iter().map(|b| b.distance(q)).fold(f64::MAX, f64::min);
                near(bits) <= near(other)
            };
            let steps = 2000;
            let reach = 0.5 * total + far;
            let step = reach / f64::from(steps);
            let first = (1..=steps).find(|&i| !kept(step * f64::from(i))).unwrap();
            let (mut lo, mut hi) = (step * f64::from(first - 1), step * f64::from(first));
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if kept(mid) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            lo
        };
        let (a, b) = (goes(*before, false), goes(*after, true));
        all += run.swept(0.5 * total - a, 0.5 * total + b);
    }
    all
}

fn truth(path: &[Go], closed: bool, shape: Shape, lean: f64) -> f64 {
    let path = sides(path, closed);
    shape.volume(&|w| swept(&path, lean, w))
}

/// An arc of radius 20 and the chord that closes it, started with the arc.
fn segment(turn: f64) -> [Go; 4] {
    let c = Go::Corner(PI - 0.5 * turn);
    let chord = Go::Line(40.0 * fmath::sin(0.5 * turn));
    [Go::Arc(20.0, turn), c, chord, c]
}

/// The bar of the issue, 4 wide on the outside of a path that turns left.
const OUTSIDE: Shape = Shape::Bar(-4.0, 0.0, 3.0);

/// `path` under `shape` leaning by `lean` in both modes: nothing to find, and the truth's volume.
#[track_caller]
fn right(path: &[Go], closed: bool, shape: Shape, lean: f64) {
    let want = truth(path, closed, shape, lean);
    for proofs in MODES {
        let b = built_leaning(path, closed, shape, lean, proofs)
            .unwrap_or_else(|e| panic!("{proofs:?} {path:?} {shape:?} {lean}: {e}, truth {want}"));
        assert_eq!(b.found, "", "{proofs:?} {path:?} {shape:?} {lean}");
        let off = (b.volume - want).abs();
        assert!(
            off < 1e-8 * want,
            "{proofs:?} {path:?} {shape:?} {lean}: {} for {want}",
            b.volume
        );
    }
}

/// The issue's D, 30 degrees off square: the far end of the profile runs at `r^2 = 416 + 80 sqrt 3`
/// round the centre, and the strip beside the chord is `2 sqrt 3` wide. By hand
/// `3 ((4 pi / 3)(8 + 40 sqrt 3) + 120 + 8 sqrt 3)`, which the truth here gives too.
#[test]
fn a_bar_aslant_to_the_arc_a_d_starts_with_is_whole() {
    let r3 = 3f64.sqrt();
    let by_hand = 3.0 * (4.0 * FRAC_PI_3 * (8.0 + 40.0 * r3) + 120.0 + 8.0 * r3);
    let d = segment(4.0 * FRAC_PI_3);
    for lean in [-FRAC_PI_6, FRAC_PI_6] {
        let want = truth(&d, true, OUTSIDE, lean);
        assert!(
            (want - by_hand).abs() < 1e-7 * by_hand,
            "{want} for {by_hand}"
        );
        right(&d, true, OUTSIDE, lean);
    }
    // drawn from behind: the same bar on a plane that faces back along the path
    for proofs in MODES {
        let back = Shape::Bar(0.0, 4.0, 3.0);
        let b = built_leaning(&d, true, back, PI - FRAC_PI_6, proofs).unwrap();
        assert_eq!(b.found, "", "{proofs:?}");
        assert!(
            (b.volume - by_hand).abs() < 1e-8 * by_hand,
            "{proofs:?}: {}",
            b.volume
        );
    }
}

/// Arcs under, at and over a half turn, from either of their corners, and turning the other way.
#[test]
fn a_leaning_bar_round_a_circular_segment_is_whole() {
    for turn in [FRAC_PI_2, PI, 5.0 * FRAC_PI_3] {
        let [arc, c, chord, _] = segment(turn);
        for lean in [-FRAC_PI_6, 0.1, FRAC_PI_4] {
            right(&[arc, c, chord, c], true, OUTSIDE, lean);
        }
        right(&[chord, c, arc, c], true, OUTSIDE, -FRAC_PI_6);
    }
    let (arc, c) = (Go::Arc(20.0, -4.0 * FRAC_PI_3), Go::Corner(-FRAC_PI_3));
    let mirrored = [arc, c, Go::Line(20.0 * 3f64.sqrt()), c];
    right(&mirrored, true, Shape::Bar(0.0, 4.0, 3.0), FRAC_PI_6);
}

/// Open paths: a corner between an arc and a line, either first, and between two arcs.
#[test]
fn a_leaning_bar_past_an_arc_s_corner_on_an_open_path_is_whole() {
    let (arc, c, line) = (Go::Arc(20.0, 1.2), Go::Corner(1.0), Go::Line(30.0));
    for lean in [-FRAC_PI_4, -0.1, FRAC_PI_6] {
        right(&[arc, c, line], false, OUTSIDE, lean);
        right(&[line, c, arc], false, OUTSIDE, lean);
        right(&[arc, c, Go::Arc(15.0, -1.0)], false, OUTSIDE, lean);
    }
}

/// A profile that stands clear of the path, one with a hole and sloping sides, and a pipe.
#[test]
fn any_leaning_profile_outside_the_corners_is_whole() {
    let holed = Shape::Poly(
        &[[-6.0, 0.0], [0.0, 0.0], [-1.0, 4.0], [-5.0, 4.0]],
        &[&[[-4.0, 1.0], [-4.0, 3.0], [-2.0, 3.0], [-2.0, 1.0]]],
    );
    let open = [Go::Arc(20.0, 1.2), Go::Corner(1.0), Go::Line(30.0)];
    for lean in [-FRAC_PI_6, 0.1] {
        for shape in [Shape::Bar(-5.0, -2.0, 3.0), holed] {
            right(&segment(4.0 * FRAC_PI_3), true, shape, lean);
            right(&open, false, shape, lean);
        }
        // round the D the Boolean does not decide every leaning pipe's cut
        right(&open, false, Shape::Tube(-3.0, 2.0, 1.0), lean);
    }
}

/// Inside a corner beside an arc a leaning point is not as far from the path on the arc as on the
/// line: refused by name, the corner told, and square it builds as before.
#[test]
fn a_leaning_profile_inside_an_arc_s_corner_is_refused_by_name() {
    let (arc, c, line) = (Go::Arc(20.0, 1.2), Go::Corner(1.0), Go::Line(30.0));
    for shape in [Shape::Bar(0.0, 4.0, 3.0), Shape::Bar(-2.0, 2.0, 3.0)] {
        for proofs in MODES {
            for (path, closed) in [
                (&segment(4.0 * FRAC_PI_3)[..], true),
                (&[arc, c, line], false),
            ] {
                let made = built_leaning(path, closed, shape, FRAC_PI_6, proofs);
                let named = matches!(
                    made,
                    Err(MakeError::Unsupported(Unsupported::CornerCurved { .. }))
                );
                assert!(named, "{proofs:?} {path:?}: {:?}", made.map(|b| b.volume));
                let b = built_leaning(path, closed, shape, 0.0, proofs).unwrap();
                assert_eq!(b.found, "", "{proofs:?} {path:?}");
            }
        }
    }
}

/// What of a profile stands inside an arc's corner counts from the resolution on, measured in the
/// profile's own plane whatever its lean: the cut crosses its edge that far from its end.
#[test]
fn a_leaning_profile_the_resolution_inside_an_arc_s_corner_is_inside() {
    let (arc, c, line) = (Go::Arc(20.0, 1.0), Go::Corner(1.0), Go::Line(30.0));
    for path in [[arc, c, line], [line, c, arc]] {
        for lean in [-0.8, -0.5, 0.1, 0.5, 0.8] {
            for under in [9e-6, 9.99e-6, 9.999_99e-6] {
                right(&path, false, Shape::Bar(-4.0, under, 3.0), lean);
            }
            for inside in [1e-5, 1.1e-5, 1e-5 / fmath::cos(lean)] {
                for proofs in MODES {
                    let bar = Shape::Bar(-4.0, inside, 3.0);
                    let made = built_leaning(&path, false, bar, lean, proofs);
                    let named = matches!(
                        made,
                        Err(MakeError::Unsupported(Unsupported::CornerCurved {
                            corner: 0
                        }))
                    );
                    let made = made.map(|b| b.volume);
                    assert!(named, "{proofs:?} {path:?} {lean} {inside}: {made:?}");
                }
            }
        }
    }
}

/// A profile whose plane holds the path's direction at the start sweeps nothing there.
#[test]
fn a_profile_along_the_arc_s_start_is_refused_by_name() {
    for path in [&segment(4.0 * FRAC_PI_3)[..], &segment(FRAC_PI_2)] {
        for proofs in MODES {
            let made = built_leaning(path, true, OUTSIDE, FRAC_PI_2, proofs);
            let named = matches!(made, Err(MakeError::Refused(Refusal::Placement { .. })));
            assert!(named, "{proofs:?} {path:?}: {:?}", made.map(|b| b.volume));
        }
    }
}
