// Written for solidcorex. Apache-2.0.
//! Fitting a free-form piece with lines and arcs (`scx_planar::fit_piece`), judged against
//! closed forms and against dense independent measurement: the circle's arc fits back as one
//! arc, a conic quarter fits within its aim, a Bézier with an inflection is cut at it, the
//! pieces are tangent-continuous, and the proved bound is never below the deviation measured
//! on thousands of points of the curve and of the pieces. The pin's fitter (`fit_loop`, a
//! mesh-node circle or polygon fit) has no free-form counterpart; its truths (a circle fits
//! back as a circle, a straight run is one side) are the first two tests.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Bezier, FitError, FitOptions, Seg2, fit_path, fit_piece};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn res(mm: f64) -> Resolution {
    Resolution::new(Length::from_mm(mm)).unwrap()
}

fn opts(aim: f64) -> FitOptions {
    FitOptions::new(res(aim))
}

/// The curve's homogeneous controls.
fn controls(seg: &Seg2) -> Vec<[f64; 3]> {
    match seg {
        Seg2::Conic { a, apex, b, w } => vec![
            [a.x, a.y, 1.0],
            [apex.x * w, apex.y * w, *w],
            [b.x, b.y, 1.0],
        ],
        Seg2::Cubic { p0, p1, p2, p3 } => {
            [p0, p1, p2, p3].iter().map(|q| [q.x, q.y, 1.0]).collect()
        }
        Seg2::Bezier(b) => b.controls().iter().map(|q| [q.x, q.y, 1.0]).collect(),
        _ => panic!(),
    }
}

fn curve_at(seg: &Seg2, t: f64) -> Point2 {
    let mut row = controls(seg);
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|q| {
                [
                    q[0][0] * (1.0 - t) + q[1][0] * t,
                    q[0][1] * (1.0 - t) + q[1][1] * t,
                    q[0][2] * (1.0 - t) + q[1][2] * t,
                ]
            })
            .collect();
    }
    p(row[0][0] / row[0][2], row[0][1] / row[0][2])
}

/// The distance from `q` to one line or arc piece.
fn dist_to_piece(q: Point2, piece: &Seg2) -> f64 {
    match *piece {
        Seg2::Line { a, b } => {
            let (dx, dy) = (b.x - a.x, b.y - a.y);
            let t = (((q.x - a.x) * dx + (q.y - a.y) * dy) / (dx * dx + dy * dy)).clamp(0.0, 1.0);
            fmath::hypot(q.x - a.x - t * dx, q.y - a.y - t * dy)
        }
        Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } => {
            // The angle of q about the centre, relative to the start, in the arc's sense.
            let ang = fmath::atan2(q.y - centre.y, q.x - centre.x);
            let mut rel = (ang - start).rem_euclid(2.0 * PI);
            if sweep < 0.0 {
                rel = (2.0 * PI - rel).rem_euclid(2.0 * PI);
            }
            let ends = [start, start + sweep].map(|a| {
                let (s, c) = fmath::sin_cos(a);
                fmath::hypot(q.x - (centre.x + radius * c), q.y - (centre.y + radius * s))
            });
            if rel <= sweep.abs() {
                (fmath::hypot(q.x - centre.x, q.y - centre.y) - radius).abs()
            } else {
                ends[0].min(ends[1])
            }
        }
        _ => panic!(),
    }
}

fn dist_to_pieces(q: Point2, pieces: &[Seg2]) -> f64 {
    pieces
        .iter()
        .map(|s| dist_to_piece(q, s))
        .fold(f64::INFINITY, f64::min)
}

fn piece_point(piece: &Seg2, f: f64) -> Point2 {
    match *piece {
        Seg2::Line { a, b } => p(a.x + (b.x - a.x) * f, a.y + (b.y - a.y) * f),
        Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } => {
            let (s, c) = fmath::sin_cos(start + sweep * f);
            p(centre.x + radius * c, centre.y + radius * s)
        }
        _ => panic!(),
    }
}

/// The measured two-sided deviation: the curve's points against the pieces, and the pieces'
/// points against the curve (the nearest sample of a polyline refined by a golden-section
/// search on the curve itself).
fn measured(seg: &Seg2, pieces: &[Seg2]) -> (f64, f64) {
    let n = 600;
    let mut forward = 0.0_f64;
    for i in 0..=n {
        forward = forward.max(dist_to_pieces(
            curve_at(seg, f64::from(i) / f64::from(n)),
            pieces,
        ));
    }
    let m = 2000;
    let poly: Vec<Point2> = (0..=m)
        .map(|i| curve_at(seg, f64::from(i) / f64::from(m)))
        .collect();
    let dist = |q: Point2, t: f64| {
        let c = curve_at(seg, t.clamp(0.0, 1.0));
        fmath::hypot(q.x - c.x, q.y - c.y)
    };
    let mut backward = 0.0_f64;
    for piece in pieces {
        for k in 0..=12 {
            let q = piece_point(piece, f64::from(k) / 12.0);
            // The distance from `q` to the curve: refine from every local minimum of the
            // sampled distance, so a nearer strand of a curve that comes back is not missed.
            let ds: Vec<f64> = poly
                .iter()
                .map(|c| fmath::hypot(q.x - c.x, q.y - c.y))
                .collect();
            let mut best = f64::INFINITY;
            for i in 0..ds.len() {
                let left = if i > 0 { ds[i - 1] } else { f64::INFINITY };
                let right = ds.get(i + 1).copied().unwrap_or(f64::INFINITY);
                if ds[i] > left || ds[i] > right {
                    continue;
                }
                let (mut lo, mut hi) = (
                    (i as f64 - 1.0) / f64::from(m),
                    (i as f64 + 1.0) / f64::from(m),
                );
                for _ in 0..60 {
                    let (a, b) = (lo + (hi - lo) * 0.382, lo + (hi - lo) * 0.618);
                    if dist(q, a) < dist(q, b) {
                        hi = b;
                    } else {
                        lo = a;
                    }
                }
                best = best.min(dist(q, 0.5 * (lo + hi))).min(ds[i]);
            }
            backward = backward.max(best);
        }
    }
    (forward, backward)
}

fn start_tangent(piece: &Seg2) -> (f64, f64) {
    match *piece {
        Seg2::Line { a, b } => {
            let l = fmath::hypot(b.x - a.x, b.y - a.y);
            ((b.x - a.x) / l, (b.y - a.y) / l)
        }
        Seg2::Arc { start, sweep, .. } => {
            let (s, c) = fmath::sin_cos(start);
            if sweep > 0.0 { (-s, c) } else { (s, -c) }
        }
        _ => panic!(),
    }
}

fn end_tangent(piece: &Seg2) -> (f64, f64) {
    match *piece {
        Seg2::Line { .. } => start_tangent(piece),
        Seg2::Arc { start, sweep, .. } => {
            let (s, c) = fmath::sin_cos(start + sweep);
            if sweep > 0.0 { (-s, c) } else { (s, -c) }
        }
        _ => panic!(),
    }
}

fn quarter_circle(r: f64) -> Seg2 {
    Seg2::Conic {
        a: p(r, 0.0),
        apex: p(r, r),
        b: p(0.0, r),
        w: FRAC_1_SQRT_2,
    }
}

#[test]
fn a_circles_arc_fits_back_as_one_arc() {
    for (r, c) in [(1.0, p(0.0, 0.0)), (7.5, p(3.0, -2.0)), (1e-2, p(0.0, 0.0))] {
        let q = Seg2::Conic {
            a: p(c.x + r, c.y),
            apex: p(c.x + r, c.y + r),
            b: p(c.x, c.y + r),
            w: FRAC_1_SQRT_2,
        };
        let f = fit_piece(&q, &opts(1e-6 * r)).unwrap();
        assert_eq!(f.pieces.len(), 1, "{:?}", f.pieces);
        let Seg2::Arc {
            centre,
            radius,
            sweep,
            ..
        } = f.pieces[0]
        else {
            panic!()
        };
        assert!(
            (centre.x - c.x).abs() < 1e-12 * r && (centre.y - c.y).abs() < 1e-12 * r,
            "{centre:?}"
        );
        assert!((radius - r).abs() < 1e-12 * r);
        assert!((sweep - FRAC_PI_2).abs() < 1e-12);
        assert!(f.bound <= 1e-6 * r && f.tangent_gap < 1e-9);
        assert!(f.cuts.is_empty() && f.inflections == 0);
    }
    // A straight Bézier is one line.
    let line = Seg2::Bezier(
        Bezier::new(&[
            p(0.0, 0.0),
            p(1.0, 1.0),
            p(2.0, 2.0),
            p(3.0, 3.0),
            p(4.0, 4.0),
        ])
        .unwrap(),
    );
    let f = fit_piece(&line, &opts(1e-9)).unwrap();
    assert_eq!(
        f.pieces,
        [Seg2::Line {
            a: p(0.0, 0.0),
            b: p(4.0, 4.0)
        }]
    );
}

#[test]
fn a_conic_quarter_fits_within_its_aim_with_the_pieces_the_method_proves() {
    // The ellipse quarter of semi-axes 5 and 2 (weight 1/sqrt 2 on the corner), and a hyperbola
    // and a parabola for kinds.
    let ellipse = Seg2::Conic {
        a: p(5.0, 0.0),
        apex: p(5.0, 2.0),
        b: p(0.0, 2.0),
        w: FRAC_1_SQRT_2,
    };
    let parabola = Seg2::Conic {
        a: p(0.0, 0.0),
        apex: p(2.0, 4.0),
        b: p(4.0, 0.0),
        w: 1.0,
    };
    let hyperbola = Seg2::Conic {
        a: p(0.0, -2.0),
        apex: p(4.0, 0.0),
        b: p(0.0, 2.0),
        w: 2.0,
    };
    for seg in [ellipse, parabola, hyperbola] {
        let mut previous = 0;
        for aim in [1e-1, 1e-2, 1e-3, 1e-4, 1e-6] {
            let f = fit_piece(&seg, &opts(aim)).unwrap();
            assert!(f.bound <= aim, "{seg:?} aim {aim}: bound {}", f.bound);
            assert!(
                f.pieces.len() >= previous,
                "finer aims never need fewer pieces"
            );
            previous = f.pieces.len();
            let (fwd, bwd) = measured(&seg, &f.pieces);
            assert!(
                fwd <= f.bound,
                "measured {fwd} over the proved bound {}",
                f.bound
            );
            assert!(bwd <= f.bound + 1e-9, "backward {bwd} over {}", f.bound);
        }
    }
    // The ends are the curve's, and the pieces are G1 and meet.
    let f = fit_piece(&ellipse, &opts(1e-6)).unwrap();
    let (first, last) = (
        piece_point(&f.pieces[0], 0.0),
        piece_point(f.pieces.last().unwrap(), 1.0),
    );
    assert!((first.x - 5.0).abs() < 1e-12 && first.y.abs() < 1e-12);
    assert!(last.x.abs() < 1e-12 && (last.y - 2.0).abs() < 1e-12);
    for w in f.pieces.windows(2) {
        let (e, s) = (piece_point(&w[0], 1.0), piece_point(&w[1], 0.0));
        assert!(fmath::hypot(e.x - s.x, e.y - s.y) < 1e-12, "{w:?}");
        let (te, ts) = (end_tangent(&w[0]), start_tangent(&w[1]));
        assert!((te.0 * ts.1 - te.1 * ts.0).abs() < 1e-9 && te.0 * ts.0 + te.1 * ts.1 > 0.0);
    }
}

#[test]
fn a_bezier_with_an_inflection_is_cut_at_it() {
    // The symmetric S: its curvature changes sign at t = 1/2, the point (1.5, 0).
    let s = Seg2::Cubic {
        p0: p(0.0, 0.0),
        p1: p(1.0, 2.0),
        p2: p(2.0, -2.0),
        p3: p(3.0, 0.0),
    };
    let f = fit_piece(&s, &opts(1e-5)).unwrap();
    assert_eq!(f.inflections, 1);
    assert!(
        f.cuts.iter().any(|t| (t - 0.5).abs() < 1e-12),
        "{:?}",
        f.cuts
    );
    // Arcs before the cut turn one way and after it the other.
    let sense = |piece: &Seg2| match piece {
        Seg2::Arc { sweep, .. } => sweep.signum(),
        _ => 0.0,
    };
    let (before, after): (Vec<&Seg2>, Vec<&Seg2>) =
        f.pieces.iter().partition(|q| piece_point(q, 0.5).x < 1.5);
    assert!(!before.is_empty() && !after.is_empty());
    assert!(
        before
            .iter()
            .all(|q| sense(q) == sense(before[0]) && sense(q) != 0.0)
    );
    assert!(after.iter().all(|q| sense(q) == -sense(before[0])));
    // A piece ends exactly at the inflection point.
    assert!(f.pieces.iter().any(|q| {
        let e = piece_point(q, 1.0);
        fmath::hypot(e.x - 1.5, e.y) < 1e-9
    }));
    let (fwd, bwd) = measured(&s, &f.pieces);
    assert!(
        fwd <= f.bound && bwd <= f.bound + 1e-9,
        "{fwd} {bwd} {}",
        f.bound
    );
    // A convex cubic has none, and a degree-5 Bézier with two inflections has two.
    let c = Seg2::Cubic {
        p0: p(0.0, 0.0),
        p1: p(1.0, 3.0),
        p2: p(3.0, 3.0),
        p3: p(4.0, 0.0),
    };
    assert_eq!(fit_piece(&c, &opts(1e-4)).unwrap().inflections, 0);
    let w = Seg2::Bezier(
        Bezier::new(&[
            p(0.0, 0.0),
            p(1.0, 3.0),
            p(2.0, -3.0),
            p(3.0, 3.0),
            p(4.0, -3.0),
            p(5.0, 0.0),
        ])
        .unwrap(),
    );
    let f = fit_piece(&w, &opts(1e-4)).unwrap();
    assert!(f.inflections >= 2, "{}", f.inflections);
    let (fwd, bwd) = measured(&w, &f.pieces);
    assert!(
        fwd <= f.bound && bwd <= f.bound + 1e-9,
        "{fwd} {bwd} {}",
        f.bound
    );
}

#[test]
fn the_bound_is_proved_on_random_curves_and_never_below_the_measured_deviation() {
    let mut rng = scx_base::hash::Rng::new(0xF17);
    for case in 0..8 {
        let n = 3 + (rng.next_u64() % 5) as usize;
        let pts: Vec<Point2> = (0..n)
            .map(|_| p(rng.next_signed_unit() * 10.0, rng.next_signed_unit() * 10.0))
            .collect();
        let seg = if n == 3 {
            Seg2::Cubic {
                p0: pts[0],
                p1: pts[1],
                p2: pts[2],
                p3: p(pts[2].x + 1.0, pts[2].y - 1.0),
            }
        } else {
            Seg2::Bezier(Bezier::new(&pts).unwrap())
        };
        let aim = [1e-2, 1e-3, 1e-4][case % 3];
        let Ok(f) = fit_piece(&seg, &opts(aim)) else {
            continue;
        };
        assert!(f.bound <= aim);
        let (fwd, bwd) = measured(&seg, &f.pieces);
        assert!(
            fwd <= f.bound,
            "case {case}: forward {fwd} > bound {}",
            f.bound
        );
        assert!(
            bwd <= f.bound + 1e-9,
            "case {case}: backward {bwd} > bound {}",
            f.bound
        );
        for w in f.pieces.windows(2) {
            let (e, s) = (piece_point(&w[0], 1.0), piece_point(&w[1], 0.0));
            assert!(fmath::hypot(e.x - s.x, e.y - s.y) < 1e-9, "case {case}");
        }
    }
}

#[test]
fn refusals_are_typed() {
    let line = Seg2::Line {
        a: p(0.0, 0.0),
        b: p(1.0, 0.0),
    };
    assert_eq!(
        fit_piece(&line, &opts(1e-3)).unwrap_err(),
        FitError::NotFreeForm
    );
    let neg = Seg2::Conic {
        a: p(0.0, 0.0),
        apex: p(1.0, 1.0),
        b: p(2.0, 0.0),
        w: -1.0,
    };
    assert_eq!(fit_piece(&neg, &opts(1e-3)).unwrap_err(), FitError::Weight);
    let nan = Seg2::Cubic {
        p0: p(f64::NAN, 0.0),
        p1: p(1.0, 1.0),
        p2: p(2.0, 1.0),
        p3: p(3.0, 0.0),
    };
    assert_eq!(
        fit_piece(&nan, &opts(1e-3)).unwrap_err(),
        FitError::NotFinite
    );
    let dot = Seg2::Cubic {
        p0: p(1.0, 1.0),
        p1: p(1.0, 1.0),
        p2: p(1.0, 1.0),
        p3: p(1.0, 1.0),
    };
    assert!(matches!(
        fit_piece(&dot, &opts(1e-3)).unwrap_err(),
        FitError::Singular { .. }
    ));
    let s = Seg2::Cubic {
        p0: p(0.0, 0.0),
        p1: p(1.0, 2.0),
        p2: p(2.0, -2.0),
        p3: p(3.0, 0.0),
    };
    let e = fit_piece(
        &s,
        &FitOptions {
            max_pieces: 2,
            ..opts(1e-6)
        },
    )
    .unwrap_err();
    assert_eq!(
        (e, e.kind()),
        (FitError::Budget, scx_num::error::ErrorKind::Exhausted)
    );
    let e = fit_piece(
        &s,
        &FitOptions {
            max_work: 3,
            ..opts(1e-6)
        },
    )
    .unwrap_err();
    assert_eq!(e, FitError::Budget);
    let e = fit_piece(&s, &opts(1e-300)).unwrap_err();
    assert!(
        matches!(e, FitError::AimUnreachable { .. } | FitError::Budget),
        "{e:?}"
    );
    assert_eq!(FitError::Budget.name(), "fit_budget");
}

#[test]
fn a_path_passes_lines_and_arcs_through_and_names_the_source_piece() {
    let arc = Seg2::Arc {
        centre: p(0.0, 0.0),
        radius: 1.0,
        start: 0.0,
        sweep: 1.0,
    };
    let line = Seg2::Line {
        a: p(0.0, 0.0),
        b: p(1.0, 0.0),
    };
    let q = quarter_circle(2.0);
    let f = fit_path(&[line, q, arc], &opts(1e-6)).unwrap();
    assert_eq!(
        f.pieces.iter().map(|(i, _)| *i).collect::<Vec<_>>(),
        [0, 1, 2]
    );
    assert_eq!(f.pieces[0].1, line);
    assert_eq!(f.pieces[2].1, arc);
    assert!(f.bound > 0.0 && f.bound <= 1e-6);
    let bad = Seg2::Conic {
        a: p(0.0, 0.0),
        apex: p(1.0, 1.0),
        b: p(2.0, 0.0),
        w: -1.0,
    };
    assert_eq!(
        fit_path(&[line, bad], &opts(1e-6)).unwrap_err(),
        (1, FitError::Weight)
    );
}
