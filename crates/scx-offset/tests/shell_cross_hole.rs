// Written for solidcorex. Apache-2.0.
//! Shells of a round bar with a hole across it, the hole's moved wall touching the bar's moved side
//! or coming out of it (row `PF14087`). The bar stands on z = 0 about the z axis; a hole runs along x,
//! its axis in a plane of constant y.
//!
//! Every volume wanted is the integral over y of what is left on the lines along x ([`left`]), from the
//! sizes alone.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Finding, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin, sin_cos, tan};
use scx_offset::{Join, OffsetError, shell};
use scx_surface::Surface;

use crate::sc_b11::{cut, cylinder, face_at, fillet, frame, mm, union, vol, with_cx};

/// A hole: its radius, its axis's y, the axis's height at x = 0, and how far it leans, in degrees.
#[derive(Clone, Copy, Debug)]
struct Hole(f64, f64, f64, f64);

/// Which of the ends the shell is open at: the top where y is under every hole or between two, the
/// top past the outermost holes, and the bottom.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Open {
    large: bool,
    small: bool,
    bottom: bool,
}

const LARGE: Open = Open {
    large: true,
    small: false,
    bottom: false,
};
const SMALL: Open = Open {
    large: false,
    small: true,
    ..LARGE
};
const BOTH: Open = Open {
    small: true,
    ..LARGE
};
const CLOSED: Open = Open {
    large: false,
    ..LARGE
};
const ENDS: Open = Open {
    bottom: true,
    ..LARGE
};

/// The bar: radius and height.
const BAR: [f64; 2] = [20.0, 30.0];
/// The hole of the row: radius 4, 12 off the axis, cutting the top.
const HOLE: Hole = Hole(4.0, 12.0, 28.0, 0.0);

/// The volume of `x^2 + y^2 < r^2` above `low` and under `top(y)`, outside every hole. Along x the heights the
/// holes cut at are straight lines, so what is left is summed between their crossings; along y it is
/// integrated between the places in `at`, in an angle that takes the square roots at their ends.
fn left(r: f64, low: f64, top: impl Fn(f64) -> f64, holes: &[Hole], at: &[f64]) -> f64 {
    let on_line = |y: f64| {
        let (half, top) = ((r * r - y * y).max(0.0).sqrt(), top(y));
        let bands: Vec<(f64, f64, f64)> = (holes.iter())
            .filter(|h| (y - h.1).abs() < h.0)
            .map(|&Hole(b, c, z, lean)| {
                let (s, c) = ((b * b - (y - c) * (y - c)).sqrt(), cos(lean.to_radians()));
                (z, tan(lean.to_radians()), s / c)
            })
            .collect();
        let mut xs = vec![-half, half];
        for &(z, t, q) in bands.iter().filter(|b| b.1 != 0.0) {
            for h in [low, top] {
                xs.extend([(h - z - q) / t, (h - z + q) / t].map(|x| x.clamp(-half, half)));
            }
        }
        xs.sort_by(f64::total_cmp);
        let free = |x: f64| {
            let mut spans: Vec<[f64; 2]> = (bands.iter())
                .map(|&(z, t, q)| [z + t * x - q, z + t * x + q].map(|h| h.clamp(low, top)))
                .collect();
            spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
            let (sum, reached) = (spans.iter()).fold((0.0, low), |(sum, reached), &[lo, hi]| {
                (sum + (lo - reached).max(0.0), hi.max(reached))
            });
            sum + top - reached
        };
        (xs.windows(2))
            .map(|w| (w[1] - w[0]) * free(0.5 * (w[0] + w[1])))
            .sum::<f64>()
    };
    let mut at: Vec<f64> = (at.iter().copied().chain([-r, r]))
        .filter(|y| y.abs() <= r)
        .collect();
    at.sort_by(f64::total_cmp);
    (at.windows(2))
        .filter(|w| w[1] - w[0] > 1e-12)
        .map(|w| {
            let (mid, half) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
            let (n, step) = (600, PI / 600.0);
            let f = |i: i32| {
                let (s, c) = sin_cos(f64::from(i) * step - FRAC_PI_2);
                on_line(mid + half * s) * half * c
            };
            let inner: f64 = (1..n)
                .map(|i| f(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
                .sum();
            (f(0) + inner + f(n)) * step / 3.0
        })
        .sum()
}

/// The bar with `holes` less its hollow by a wall `t`, each hole dividing the top.
fn wanted(holes: &[Hole], t: f64, open: Open) -> f64 {
    let [r, h] = BAR;
    let grown: Vec<Hole> = (holes.iter())
        .map(|&Hole(b, y, z, a)| Hole(b + t, y, z, a))
        .collect();
    // where a hole starts, ends or has its axis, and where it meets a height
    let places = |holes: &[Hole]| -> Vec<f64> {
        let mut at = Vec::new();
        for &Hole(b, y, z, a) in holes {
            at.extend([y - b, y, y + b]);
            for level in [0.0, t, h - t, h] {
                for x in [-r, t - r, 0.0, r - t, r] {
                    let d = (level - z - x * tan(a.to_radians())) * cos(a.to_radians());
                    let s = (b * b - d * d).max(0.0).sqrt();
                    at.extend([y - s, y + s]);
                }
            }
        }
        // two of one size over each other meet beside their axes
        if let [Hole(b, y, z, _), Hole(_, _, w, _)] = holes {
            let s = (b * b - 0.25 * (z - w) * (z - w)).max(0.0).sqrt();
            at.extend([y - s, y + s]);
        }
        at
    };
    let past = |y: f64| match holes {
        [Hole(_, a, ..), rest @ ..] if rest.iter().all(|h| h.1 == *a) => y > *a,
        _ => holes.iter().all(|h| y.abs() > h.1.abs()),
    };
    let top = |y: f64| {
        let opened = if past(y) { open.small } else { open.large };
        if opened { h } else { h - t }
    };
    let low = if open.bottom { 0.0 } else { t };
    left(r, 0.0, |_| h, holes, &places(holes)) - left(r - t, low, top, &grown, &places(&grown))
}

fn tool(Hole(b, y, z, lean): Hole) -> Brep {
    let (s, c) = sin_cos(lean.to_radians());
    cylinder([-60.0 * c, y, z - 60.0 * s], [c, 0.0, s], b, 120.0)
}

fn bar(holes: &[Hole]) -> Brep {
    let whole = cylinder([0.0; 3], [0.0, 0.0, 1.0], BAR[0], BAR[1]);
    holes.iter().fold(whole, |b, &h| cut(&b, &tool(h)))
}

/// The faces of `b` that `open` names.
fn picks(b: &Brep, holes: &[Hole], open: Open) -> Vec<FaceId> {
    let [r, h] = BAR;
    let mut at = Vec::new();
    if open.large {
        at.push([0.0, if holes.len() > 1 { 0.0 } else { 0.5 - r }, h]);
    }
    if open.small {
        at.push([0.0, r - 0.01, h]);
        if holes.len() > 1 {
            at.push([0.0, 0.01 - r, h]);
        }
    }
    if open.bottom {
        at.push([0.0; 3]);
    }
    at.into_iter().map(|q| face_at(b, q)).collect()
}

/// The shell, and at how many points it says that it touches itself.
fn made(b: &Brep, open: &[FaceId], t: f64, proofs: Proofs) -> Result<(Brep, usize), OffsetError> {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    shell(b, open, mm(-t), Join::Extend, cx).map(|done| {
        let pinched = |w: &&_| matches!(w, WarningKind::Pinched { .. });
        let kinds: Vec<_> = done.report.warnings.iter().map(|w| w.kind).collect();
        (done.body, kinds.iter().filter(pinched).count())
    })
}

/// `b` is a solid of the volume `want`, its full check finding nothing but `touches` points at which it touches itself.
fn holds(case: &str, (b, said): &(Brep, usize), want: f64, touches: usize) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{case}: {report:?}");
    assert!(report.undecided.is_empty(), "{case}: {report:?}");
    if touches == 0 {
        assert!(report.is_clean(), "{case}: {report:?}");
    } else {
        let all = &report.list;
        let touch = |f: &Finding| matches!(f, Finding::VertexNotManifold { pieces: 2, .. });
        assert!(
            all.len() == touches && all.iter().all(touch),
            "{case}: {report:?}"
        );
    }
    assert_eq!(*said, touches, "{case}: the warnings");
    let v = vol(b);
    assert!((v - want).abs() < 1e-5, "{case}: {v} for {want}");
}

fn both_modes(case: &str, b: &Brep, open: &[FaceId], t: f64, want: f64, touches: usize) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let case = format!("{case}, wall {t}, {proofs:?}");
        let got = made(b, open, t, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        holds(&case, &got, want, touches);
    }
}

fn shells(holes: &[Hole], t: f64, open: Open, touches: usize) {
    let b = bar(holes);
    let case = format!("{holes:?} {open:?}");
    both_modes(
        &case,
        &b,
        &picks(&b, holes, open),
        t,
        wanted(holes, t, open),
        touches,
    );
}

/// The integral against figures worked out apart from it: a bar without a hole's reach, and the row's own.
#[test]
fn the_integral_holds_for_a_plain_cup_and_the_case_by_hand() {
    let cup = left(20.0, 0.0, |_| 30.0, &[], &[]) - left(18.0, 2.0, |_| 30.0, &[], &[]);
    assert!(
        (cup - PI * (400.0 * 30.0 - 324.0 * 28.0)).abs() < 1e-7,
        "{cup}"
    );
    let own = wanted(&[HOLE], 2.0, LARGE);
    assert!((own - 9_943.203_636).abs() < 1e-5, "{own}");
}

/// The hole's moved wall touches the moved side at a wall of 2, and comes out of it past that. The
/// small piece of the top stays closed.
#[test]
fn a_hole_cutting_the_top_whose_moved_wall_reaches_the_moved_side() {
    for t in [1.9, 2.0, 2.1, 3.0] {
        shells(&[HOLE], t, LARGE, 0);
    }
}

/// Lower, the touch lies under the small piece's moved plane: what is hollow over the hole touches the rest in
/// one point, and the shell says so.
#[test]
fn a_hollow_over_the_hole_that_touches_the_rest_in_one_point() {
    for z in [26.1, 27.0] {
        shells(&[Hole(4.0, 12.0, z, 0.0)], 2.0, LARGE, 1);
    }
    // past the touch the two run into each other no more
    shells(&[Hole(4.0, 12.0, 27.0, 0.0)], 2.5, LARGE, 0);
}

/// Open at both pieces this came out 2869 too heavy and without a word.
#[test]
fn every_choice_of_open_ends() {
    for (open, touches) in [(BOTH, 1), (SMALL, 1), (CLOSED, 0), (ENDS, 0)] {
        shells(&[HOLE], 2.0, open, touches);
        shells(&[HOLE], 2.5, open, 0);
    }
}

#[test]
fn leaning_holes_and_two_holes() {
    for lean in [2.0, -3.0] {
        shells(&[Hole(4.0, 12.0, 28.0, lean)], 2.5, LARGE, 0);
    }
    let pair = |lean| [12.0, -12.0].map(|y| Hole(4.0, y, 28.0, lean));
    shells(&pair(0.0), 2.0, LARGE, 0);
    shells(&pair(2.0), 2.5, LARGE, 0);
    // one over the other, whose moved walls meet each other too
    // and the lower one the side, in one point
    shells(&[HOLE, Hole(4.0, 12.0, 17.0, 0.0)], 2.0, LARGE, 1);
    shells(&[HOLE, Hole(4.0, 12.0, 17.0, 0.0)], 2.3, LARGE, 0);
}

/// Under the top, in from one side and out at the other.
#[test]
fn a_hole_through_the_side_alone() {
    let at = Hole(4.0, 14.0, 15.0, 0.0);
    let b = bar(&[at]);
    let [r, h] = BAR;
    let top = face_at(&b, [0.0, 0.0, h]);
    for t in [2.0, 2.5] {
        let places = |b: f64| [14.0 - b, 14.0, 14.0 + b];
        let hollow = left(
            r - t,
            t,
            |_| h,
            &[Hole(4.0 + t, 14.0, 15.0, 0.0)],
            &places(4.0 + t),
        );
        let want = left(r, 0.0, |_| h, &[at], &places(4.0)) - hollow;
        both_modes("side alone", &b, &[top], t, want, 0);
    }
}

/// Wherever the seams of the two cylinders lie, whichever way the hole is drilled, and on spline copies.
#[test]
fn seams_directions_and_spline_copies() {
    let want = wanted(&[HOLE], 2.0, LARGE);
    for (turn, seam, back) in [
        (0.613, 1.226, false),
        (FRAC_PI_2, 0.0, true),
        (PI, FRAC_PI_2, false),
        (1.9, 0.613, true),
    ] {
        let side = frame([0.0; 3], [0.0, 0.0, 1.0], [cos(turn), sin(turn), 0.0]);
        let along = if back { -1.0 } else { 1.0 };
        let hole = frame(
            [-60.0 * along, 12.0, 28.0],
            [along, 0.0, 0.0],
            [0.0, cos(seam), sin(seam)],
        );
        let [r, h] = BAR;
        let (side, hole) = with_cx(|cx| {
            let side = scx_make::cylinder(&side, mm(r), mm(h), cx).unwrap().body;
            let hole = scx_make::cylinder(&hole, mm(4.0), mm(120.0), cx).unwrap();
            (side, hole.body)
        });
        let b = cut(&side, &hole);
        let case = format!("seams at {turn} and {seam}, {back}");
        both_modes(&case, &b, &picks(&b, &[HOLE], LARGE), 2.0, want, 0);
    }
    let side = [Hole(4.0, 12.0, 15.0, 0.0)];
    // the seam of the hole toward the axis, clear of the side's turn
    let hole = frame([-60.0, 12.0, 15.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
    let hole = with_cx(|cx| scx_make::cylinder(&hole, mm(4.0), mm(120.0), cx).unwrap());
    let b = copied(&cut(&bar(&[]), &hole.body));
    let whole = Open {
        small: true,
        ..LARGE
    };
    let want = wanted(&side, 2.0, whole);
    // the two moved walls touch in one point
    both_modes("copy", &b, &[face_at(&b, [0.0, 0.0, 30.0])], 2.0, want, 1);
}

/// On a spline copy each piece of a divided top is read off its own net, a rounding from the other. The
/// deletion of the hole joins exact planes alone, so it is refused, and the shell with it.
#[test]
fn a_spline_copy_with_a_divided_top_is_refused() {
    let b = copied(&bar(&[HOLE]));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let e = made(&b, &picks(&b, &[HOLE], LARGE), 2.0, proofs).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Refused, "{e:?}");
    }
}

/// `body` with every face on the exact spline copy of its surface.
fn copied(body: &Brep) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let mut d = body.edit();
    for f in body.faces() {
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for f in body.faces() {
        d.write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A pin under the bottom thinner than the wall, and a rounded bottom rim the wall uses up: the
/// hollow is the same as without them.
#[test]
fn beside_a_thin_pin_and_a_round_the_wall_uses_up() {
    let b = bar(&[HOLE]);
    let want = wanted(&[HOLE], 2.0, LARGE);
    let pin = cylinder([0.0, 0.0, -5.0], [0.0, 0.0, 1.0], 1.0, 8.0);
    let with = union(&b, &pin);
    let open = picks(&with, &[HOLE], LARGE);
    both_modes("pin", &with, &open, 2.0, want + 5.0 * PI, 0);
    let with = fillet(&b, &[[12.0, 16.0, 0.0]], 1.0);
    // the square corner less the quarter disc, each turned about the axis (Pappus)
    let gone = 2.0 * PI * (19.5 - 0.25 * PI * (19.0 + 4.0 / (3.0 * PI)));
    let open = picks(&with, &[HOLE], LARGE);
    both_modes("round", &with, &open, 2.0, want - gone, 0);
}

/// The hole's moved wall just touches the moved floor along a line: no hollow of full walls is a solid there.
#[test]
fn a_moved_hole_that_touches_the_moved_floor_along_a_line_is_refused() {
    let b = bar(&[Hole(4.0, 12.0, 10.0, 0.0)]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let e = made(&b, &[], 3.0, proofs).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Unsupported, "{e:?}");
    }
}

/// With too little work granted it ends out of it, stopped it ends stopped.
#[test]
fn a_cross_hole_short_of_work_or_stopped_says_so() {
    let b = bar(&[HOLE]);
    let open = picks(&b, &[HOLE], LARGE);
    let d = Document::default();
    let run = |settings: &Settings, stop: &Stop| {
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&d, settings, &mut scratch, stop, &NoTrace);
        shell(&b, &open, mm(-2.0), Join::Extend, cx).map(|d| d.report.work)
    };
    let work = run(&Settings::new(), &Stop::new()).unwrap();
    // A step that deletes or moves faces may need more granted than it tells it used.
    let grant = |k: u64| run(&Settings::new().with_budget(k), &Stop::new());
    assert!(grant(4 * work).is_ok());
    assert_eq!(grant(work - 1).unwrap_err().kind(), ErrorKind::Exhausted);
    for k in (0..63).map(|k| 1_u64 << k).take_while(|&k| k < work) {
        assert_eq!(grant(k).unwrap_err().kind(), ErrorKind::Exhausted, "{k}");
    }
    let stop = Stop::new();
    stop.set();
    let e = run(&Settings::new(), &stop).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
}
