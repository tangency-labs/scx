// Written for solidcorex. Apache-2.0.
//! A plane through a sphere's centre whose side stops just short of the equator's far point, or
//! starts just before it: the arc left out, or kept, is far longer than it is deep. The answer
//! ends at both true crossings of that side and does not bridge what lies between them (the
//! pin's #35118, its cases and the same at a ball of 100).
//!
//! **Truth.** A side at `r - s` meets the circle at `+-h`, `h^2 = s (2 r - s)`; the arc past it
//! is `2 r asin(h / r)` long.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic
)]

mod common;

use common::*;
use core::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_nurbs::Approach;
use scx_ssi::Answer;
use scx_ssi::analytic::Intersection;
use scx_surface::Surface;

fn net(s: &Side) -> Surface {
    Surface::Nurbs(Arc::new(s.surface.to_nurbs(&s.extent).unwrap()))
}

/// Which side of the plane is the near one: across the net's seam, or a quarter turn on.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Cut {
    Seam,
    Quarter,
}

/// The pieces of the answer as points `(towards the side, along it, off the plane)`.
struct Found {
    pieces: Vec<Vec<[f64; 3]>>,
    touches: usize,
}

fn found(x: (&Surface, &Side), y: (&Surface, &Side), cut: Cut, res: f64) -> Found {
    let res = Resolution::new(Length::from_mm(res)).unwrap();
    let acc = [Accuracy::ZERO; 2];
    let zone = coincident(res, acc[0], acc[1]);
    let got = scx_ssi::intersect(
        x.0,
        &x.1.extent,
        y.0,
        &y.1.extent,
        acc,
        res,
        zone,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let place = |q: [f64; 3]| match cut {
        Cut::Seam => q,
        Cut::Quarter => [q[1], q[0], q[2]],
    };
    let sampled = |at: &dyn Fn(f64) -> [f64; 3]| -> Vec<[f64; 3]> {
        (0..=1024)
            .map(|i| place(at(f64::from(i) / 1024.0)))
            .collect()
    };
    match got {
        Answer::Closed(Intersection::Pieces { curves, points }) => Found {
            pieces: curves
                .iter()
                .map(|c| {
                    let (lo, hi) = (c.span.min(), c.span.max());
                    sampled(&|t| varr(c.curve.point(lo + t * (hi - lo)).to_vec()))
                })
                .collect(),
            touches: points.len(),
        },
        Answer::Traced(t) => Found {
            pieces: t
                .branches
                .iter()
                .map(|b| {
                    let d = b.curve.domain();
                    sampled(&|t| {
                        b.curve
                            .point(d.min() + t * (d.max() - d.min()), Approach::Above)
                            .unwrap()
                    })
                })
                .collect(),
            touches: t.touches.len(),
        },
        Answer::Closed(o) => panic!("{o:?}"),
    }
}

/// The sphere of radius `r` and the plane rectangle whose side stops `s` short of its far point
/// (`keep` false) or starts there, in every mix of exact surface and net, both orders.
fn every_form(r: f64, s: f64, keep_far: bool, cut: Cut, res: f64, judge: &dyn Fn(&str, &Found)) {
    let ball = sphere(world(), r, Sense::Forward, TURN, [-FRAC_PI_2, FRAC_PI_2]);
    let (all, side) = ([-2.0 * r, 2.0 * r], r - s);
    let part = if keep_far {
        [side, 2.0 * r]
    } else {
        [-2.0 * r, side]
    };
    let floor = match cut {
        Cut::Seam => plane_side(world(), part, all),
        Cut::Quarter => plane_side(world(), all, part),
    };
    let (ball_net, floor_net) = (net(&ball), net(&floor));
    for (form, f, b) in [
        ("exact", &floor.surface, &ball.surface),
        ("net plane", &floor_net, &ball.surface),
        ("net ball", &floor.surface, &ball_net),
        ("nets", &floor_net, &ball_net),
    ] {
        let name = format!("r {r} s {s:e} far {keep_far} {cut:?} res {res:e} {form}");
        judge(&name, &found((f, &floor), (b, &ball), cut, res));
        judge(
            &format!("{name}, ball first"),
            &found((b, &ball), (f, &floor), cut, res),
        );
    }
}

fn length(p: &[[f64; 3]]) -> f64 {
    p.windows(2)
        .map(|w| fmath::hypot(w[1][0] - w[0][0], w[1][1] - w[0][1]))
        .sum()
}

/// The answer runs over the arc kept, on both surfaces, and stops at both true crossings.
fn ends_at_both(name: &str, got: &Found, r: f64, s: f64, keep_far: bool, tol: f64) {
    let h = (s * (2.0 * r - s)).sqrt();
    let past = 2.0 * r * fmath::asin(h / r);
    let want = if keep_far { past } else { TAU * r - past };
    // The inscribed polygon is shorter than the arc by a millionth of it at most.
    let len: f64 = got.pieces.iter().map(|p| length(p)).sum();
    assert!(
        (len - want).abs() <= 2.0 * tol + 1e-5 * want,
        "{name}: {len} long for {want}"
    );
    for q in got.pieces.iter().flatten() {
        assert!(
            (fmath::hypot(q[0], q[1]) - r).abs() <= tol && q[2].abs() <= tol,
            "{name}: {q:?} is off"
        );
        // Nothing between the crossings on the wrong side.
        let over = if keep_far {
            r - s - q[0]
        } else {
            q[0] - (r - s)
        };
        assert!(over <= tol, "{name}: {q:?} is past the side");
        assert!(
            keep_far || q[0] < 0.5 * r || q[1].abs() >= h - tol,
            "{name}: {q:?} bridges the gap"
        );
    }
    for sign in [-1.0, 1.0] {
        let near = got.pieces.iter().any(|p| {
            [p[0], p[p.len() - 1]].iter().any(|q| {
                (q[0] - (r - s)).abs() <= tol && (q[1] - sign * h).abs() <= tol.min(0.35 * h)
            })
        });
        assert!(near, "{name}: no end at {}", sign * h);
    }
}

/// A ball of 100 at the kernel's resolution. A gap no deeper than the resolution closes in the
/// closed form, whose clip keeps what lies within it: the whole circle, once.
#[test]
fn a_side_a_hair_short_of_the_equators_far_point_cuts_it_at_both_crossings() {
    let (r, res) = (100.0, 1e-5);
    for s in [1e-9, 1e-7, 1e-6, 9e-6, 3e-5, 1e-3] {
        for cut in [Cut::Seam, Cut::Quarter] {
            every_form(r, s, false, cut, res, &|name, got| {
                if name.contains("exact") && s <= res {
                    assert_eq!(got.pieces.len(), 1, "{name}");
                    assert!((length(&got.pieces[0]) - TAU * r).abs() < 2e-3, "{name}");
                } else {
                    ends_at_both(name, got, r, s, false, res);
                }
            });
        }
    }
}

/// The arc past the side alone, the other way round.
#[test]
fn a_side_a_hair_before_the_equators_far_point_keeps_the_arc_past_it() {
    let (r, res) = (100.0, 1e-5);
    for s in [1e-9, 1e-7, 1e-6, 9e-6, 3e-5, 1e-3] {
        for cut in [Cut::Seam, Cut::Quarter] {
            every_form(r, s, true, cut, res, &|name, got| {
                ends_at_both(name, got, r, s, true, res);
            });
        }
    }
}

/// The pin's own three, a unit ball asked finely: half the circle, a gap `2^-40` deep (2.7e-6
/// long), and an arc `2^-50` deep (8.4e-8 long), which may be told as a touch.
#[test]
fn a_unit_balls_equator_ends_as_the_pins_cases_ask() {
    let res = 1e-9;
    for cut in [Cut::Seam, Cut::Quarter] {
        every_form(1.0, 1.0, false, cut, res, &|name, got| {
            ends_at_both(name, got, 1.0, 1.0, false, 2.0 * res);
        });
        let s = fmath::powi(2.0, -40);
        every_form(1.0, s, false, cut, res, &|name, got| {
            if name.contains("exact") {
                assert_eq!(got.pieces.len(), 1, "{name}");
            } else {
                ends_at_both(name, got, 1.0, s, false, 2.0 * res);
            }
        });
        // Along so shallow an arc a place 1e-8 on is within 1e-15 of both surfaces, so its ends are
        // asked to 35 % of its half length, as the pin's test asks them of the exact pair. A net's own
        // points round by a few units in the last place, as much as the arc is deep: its ends are
        // asked to lie within 16 units of both surfaces.
        let s = fmath::powi(2.0, -50);
        let h = (s * (2.0 - s)).sqrt();
        every_form(1.0, s, true, cut, res, &|name, got| {
            if got.pieces.is_empty() {
                assert_eq!(got.touches, 1, "{name}");
                return;
            }
            let along = || got.pieces.iter().flatten().map(|q| q[1]);
            let (low, high) = (along().fold(h, f64::min), along().fold(-h, f64::max));
            for end in [-low, high] {
                let off = (0.5 * end * end - s).abs();
                let held = if name.contains("nets") {
                    end > 0.0 && off <= 16.0 * f64::EPSILON
                } else {
                    (end - h).abs() <= 0.35 * h
                };
                assert!(held, "{name}: {end:e} for {h:e}");
            }
            let near = |q: &[f64; 3]| (q[0] - 1.0).abs() <= res;
            assert!(
                got.pieces.iter().flatten().all(near),
                "{name}: the far side"
            );
        });
    }
}

/// A resolution of 1e-9 on a ball of 100, both nets: the most work this family asks. It ends.
#[test]
fn two_nets_asked_finely_at_a_large_ball_end_too() {
    let (r, s, res) = (100.0, 1e-6, 1e-9);
    every_form(r, s, false, Cut::Seam, res, &|name, got| {
        if !name.contains("exact") {
            ends_at_both(name, got, r, s, false, 1e-7);
        }
    });
}
