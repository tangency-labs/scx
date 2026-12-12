// Written for solidcorex. Apache-2.0.
//! SolidCraft `arcs_option_writes_only_lines_and_tangent_arcs_within_a_thousandth`
//! (`crates/engine/src/cmd/sheet_dxf_tests.rs`), its kernel part: the ellipse about (40, 30)
//! of semi-axes 15 and 8, fitted with lines and arcs within a thousandth ([`fit_path`], the
//! fitter the app's DXF `curves: arcs` writes from). Only lines and arcs, far fewer than the
//! 336 chords of 0.001 mm; every point of every arc within 1e-3 of the ellipse (to first order,
//! `|f| / |grad f|`); each joint tangent; the loop's area the ellipse's within its perimeter
//! times 1e-3. Writing the DXF and reading it back are the app's.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{FitOptions, Seg2, fit_path};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The start and end of a piece, and its unit tangents there.
fn ends(s: &Seg2) -> ([Point2; 2], [[f64; 2]; 2]) {
    match *s {
        Seg2::Line { a, b } => {
            let (dx, dy) = (b.x - a.x, b.y - a.y);
            let l = dx.hypot(dy);
            ([a, b], [[dx / l, dy / l]; 2])
        }
        Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } => {
            let at = |t: f64| p(centre.x + radius * t.cos(), centre.y + radius * t.sin());
            let tan = |t: f64| [-t.sin() * sweep.signum(), t.cos() * sweep.signum()];
            (
                [at(start), at(start + sweep)],
                [tan(start), tan(start + sweep)],
            )
        }
        _ => panic!("not a line or an arc: {s:?}"),
    }
}

#[test]
fn arcs_option_writes_only_lines_and_tangent_arcs_within_a_thousandth() {
    let (cx, cy, a, b) = (40.0, 30.0, 15.0, 8.0);
    // The four quarters as conics, each apex the box corner (weight 1/sqrt 2).
    let corner = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)];
    let ellipse: Vec<Seg2> = (0..4)
        .map(|i| {
            let (s, e) = (corner[i], corner[(i + 1) % 4]);
            Seg2::Conic {
                a: p(cx + a * s.0, cy + b * s.1),
                apex: p(cx + a * (s.0 + e.0), cy + b * (s.1 + e.1)),
                b: p(cx + a * e.0, cy + b * e.1),
                w: FRAC_1_SQRT_2,
            }
        })
        .collect();
    let aim = Resolution::new(Length::from_mm(1e-3)).unwrap();
    let fitted = fit_path(&ellipse, &FitOptions::new(aim)).unwrap();
    let pieces: Vec<Seg2> = fitted.pieces.iter().map(|(_, s)| *s).collect();
    let arcs = pieces
        .iter()
        .filter(|s| matches!(s, Seg2::Arc { .. }))
        .count();
    assert!(
        pieces
            .iter()
            .all(|s| matches!(s, Seg2::Line { .. } | Seg2::Arc { .. })),
        "{pieces:?}"
    );
    assert!((8..100).contains(&arcs), "{arcs} arcs");
    let off = |q: Point2| {
        let (x, y) = (q.x - cx, q.y - cy);
        let f = (x / a).powi(2) + (y / b).powi(2) - 1.0;
        f.abs() / (2.0 * x / (a * a)).hypot(2.0 * y / (b * b))
    };
    let mut area = 0.0;
    for (i, s) in pieces.iter().enumerate() {
        if let Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } = *s
        {
            for k in 0..=20 {
                let t = start + sweep * f64::from(k) / 20.0;
                let q = p(centre.x + radius * t.cos(), centre.y + radius * t.sin());
                assert!(off(q) <= 1e-3 + 1e-6, "arc {i}: {} off at {q:?}", off(q));
            }
            let ([u, w], _) = ends(s);
            area += 0.5 * (centre.x * (w.y - u.y) - centre.y * (w.x - u.x))
                + 0.5 * radius * radius * sweep;
        } else {
            let ([u, w], _) = ends(s);
            area += 0.5 * (u.x * w.y - w.x * u.y);
        }
        // Each joint: the next piece starts here, tangent to this one.
        let next = &pieces[(i + 1) % pieces.len()];
        let ((here, t0), (there, t1)) = (ends(s), ends(next));
        assert!(
            here[1].distance(there[0]) < 1e-6,
            "joint {i}: {here:?} {there:?}"
        );
        let cross = t0[1][0] * t1[0][1] - t0[1][1] * t1[0][0];
        let dot = t0[1][0] * t1[0][0] + t0[1][1] * t1[0][1];
        assert!(
            cross.abs() < 1e-6 && dot > 0.0,
            "joint {i} is not tangent: {cross}"
        );
    }
    // The perimeter is under 2 pi 15.
    let want = PI * a * b;
    assert!(
        (area - want).abs() < TAU * a * 1e-3,
        "area {area} vs {want}"
    );
}
