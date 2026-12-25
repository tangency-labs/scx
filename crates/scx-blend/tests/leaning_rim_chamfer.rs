// Written for solidcorex. Apache-2.0.
//! A rod cut by one leaning plane, its whole elliptic rim chamfered (row PF6269, the case lab's
//! `groove_tip_in_sphere` with `host cylinder`, `cut plane`): the wedge between the plane and
//! the rod changes all the way round the rim, so one pair of offsets measured at its narrowest
//! wedge kept the asked setback only there (removing 0.854 for 2.980608 at 45 degrees). Under
//! the held law (row PF1992, the setbacks held at every station) it is held from the edge at
//! every distance wherever a face bends in the section, read at the link's quarters as well as
//! its middle: with the seam at the rim's lowest point the middle is its top, where the rod is
//! straight in the section, and the setbacks law there removed the pin's 2.964564.
//!
//! Truth: the D59 sections (the foot `s` along the plane, the foot `s` of arc along the rod's
//! section in the plane square to the rim, the chord between them) swept round the whole rim,
//! by the normal-plane sweep of the case lab's `tests/data/chamfer_wrap/wrap_truth.py`
//! (`NOCLIP=1 wrap_truth.py cylinder 8 HALF 0.3`, half its two-wall sum, Richardson in the
//! sweep's counts to 1e-9). At half 0 the rim is a circle and the sweep gives Pappus's
//! `s^2 / 2 * 2 pi (R - s / 3)`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::{Brep, EdgeShape};
use scx_num::fmath;
use scx_surface::Surface;

use crate::sc::{chamfer, cut, frame, mm, sound, vol, with_cx};

const R: f64 = 10.0;
const Z_A: f64 = 8.0;
const S: f64 = 0.3;

/// The rod of radius `R` along x from -40 to 40, its seam on `seam` (square to x).
fn rod(seam: [f64; 3]) -> Brep {
    let f = frame([-40.0, 0.0, 0.0], [1.0, 0.0, 0.0], seam);
    with_cx(|cx| scx_make::cylinder(&f, mm(R), mm(80.0), cx).unwrap().body)
}

/// The rod less the half-space left of the plane through `(0, 0, Z_A)` leaning `half` degrees
/// from square to the rod (`x <= (z - Z_A) tan(half)`), and the plane's rim on it.
fn cut_rod(seam: [f64; 3], half: f64) -> (Brep, Vec<scx_brep::EdgeId>) {
    let (s, c) = fmath::sin_cos(half.to_radians());
    let xa = [c, 0.0, -s];
    let za = [s, 0.0, c];
    let o = [
        -100.0 * xa[0] - 50.0 * za[0],
        -20.0,
        Z_A - 100.0 * xa[2] - 50.0 * za[2],
    ];
    let f = frame(o, za, xa);
    let tool = with_cx(|cx| {
        scx_make::block(&f, [mm(100.0), mm(40.0), mm(100.0)], cx)
            .unwrap()
            .body
    });
    let body = cut(&rod(seam), &tool);
    // the rim: the edges of a plane face this side of the far end (x 40)
    let rim = body
        .edges()
        .filter(|e| {
            e.fins()
                .any(|fi| matches!(body.face(fi.face).unwrap().surface(), Surface::Plane(_)))
                && match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        curve.point(interval.min() + 0.5 * interval.length()).x < 20.0
                    }
                    EdgeShape::Collapsed => false,
                }
        })
        .map(scx_brep::Edge::id)
        .collect();
    (body, rim)
}

/// The D59 truth for `half` (module docs).
fn truth(half: f64) -> f64 {
    match half {
        0.0 => S * S / 2.0 * 2.0 * PI * (R - S / 3.0),
        5.0 => 2.799_285_813,
        45.0 => 2.980_607_940,
        _ => unreachable!(),
    }
}

/// How far scx's chamfer may be from the truth: each rail lies within the zone (1e-5) of its
/// exact curve, which moves the section's triangle (legs `s`) by at most `s * zone = 3e-6` of
/// area, along a rim no longer than `2 pi R sqrt(2) = 89` at 45 degrees: `2.7e-4`. (Measured:
/// 2.4e-5 to 2.8e-5 more removed at half 5 to 45; the narrowest-wedge offsets removed 0.43 to
/// 2.13 less.)
const TOL: f64 = 2.7e-4;

#[test]
fn a_rod_cut_by_a_leaning_plane_has_its_whole_rim_chamfered_at_the_size_asked() {
    // the seam at the rim's lowest point (where the wedge is narrowest at 45 degrees) and on
    // the rod's side: the lab's two seams
    for seam in [[0.0, 0.0, -1.0], [0.0, 1.0, 0.0]] {
        for half in [0.0, 5.0, 45.0] {
            let (body, rim) = cut_rod(seam, half);
            assert_eq!(rim.len(), 1, "seam {seam:?} half {half}: one rim edge");
            let x0 = -Z_A * fmath::tan(half.to_radians());
            let whole = PI * R * R * (40.0 - x0);
            assert!((vol(&body) - whole).abs() < 1e-9 * whole);
            let out = chamfer(&body, &rim, S).unwrap();
            sound(&format!("seam {seam:?} half {half}"), &out);
            let removed = whole - vol(&out);
            let want = truth(half);
            assert!(
                (removed - want).abs() < TOL,
                "seam {seam:?} half {half}: removed {removed}, D59 {want}"
            );
        }
    }
}

/// The same rim at the sizes and leans a slit rod's walls ask (row `PF7095` builds a closing
/// groove's bevels from it): a wall leaning 5 degrees, square to the rod and turned 15 degrees
/// about the vertical, which on a round rod is one lean of `acos(cos 5 cos 15)`. The truth is
/// the D59 sections' own integral along the rim (64 and 128 stations agree to 1e-9), not a
/// recorded answer; each miss is bounded as [`TOL`] is, by the size, the zone and the rim.
#[test]
fn a_leaning_rims_chamfer_holds_a_large_size_and_a_turned_wall() {
    let turned = fmath::acos(fmath::cos(5.0_f64.to_radians()) * fmath::cos(15.0_f64.to_radians()))
        .to_degrees();
    for (half, size, want) in [
        (5.0, 1.5, 67.164_526_405),
        (turned, 0.3, 2.802_327_400),
        (turned, 1.5, 67.330_252_453),
    ] {
        let (body, rim) = cut_rod([0.0, 1.0, 0.0], half);
        assert_eq!(rim.len(), 1, "half {half}: one rim edge");
        let whole = vol(&body);
        let out = chamfer(&body, &rim, size).unwrap();
        sound(&format!("half {half} size {size}"), &out);
        let removed = whole - vol(&out);
        // the rim is an ellipse no longer than a circle of its long half-axis
        let longest = 2.0 * PI * R / fmath::cos(half.to_radians());
        let tol = size * 1e-5 * longest;
        assert!(
            (removed - want).abs() < tol,
            "half {half} size {size}: removed {removed}, D59 {want}, allowed {tol}"
        );
    }
}
