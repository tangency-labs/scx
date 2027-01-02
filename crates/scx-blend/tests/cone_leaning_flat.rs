// Written for solidcorex. Apache-2.0.
//! #2399, the cone with a leaning flat. A frustum, radius 18 to 4 over 32, is cut by a flat that
//! leans with it, and one of the two long edges between them is rounded. The two close on each
//! other above the top, so the ball turns back where it reaches the middle plane: its centre is
//! highest at z = 34.43 - 2.495 r, where it touches both walls at z = 34.43 - 2.094 r. Above
//! r = 1.1595 that is below the top, and there is no round to end on it. Such a round is refused
//! naming the size whose rail still ends on the top's edge, whether its run is read from the
//! edge's middle or, where the ball there is past the turn, from the middle of its centre's way.
//!
//! Volumes in mm³ from the issue.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{GeomError, InsertError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Settings;
use scx_brep::{Brep, Edge, EdgeId};
use scx_check::{Class, Scope};
use scx_make::{block, cone};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::b5::{close_abs, frame, mirror, mm, moved, p3, round_ask, vol, with_settings};

/// The size whose rail still ends on the top's edge, on the issue's body.
const FITS: f64 = 1.150_048_908;

/// The frustum with the flat from x = 12.12456 at the bottom to x = `top` at the top, its cone's
/// seam at the angle `seam` about the axis, and the long edge of the cut at y < 0.
fn cut(top: f64, seam: f64) -> (Brep, EdgeId) {
    let (bottom, high) = (12.12456, 32.0);
    let b = with_settings(&Settings::new().with_proofs(Proofs::Prove), |cx| {
        let (sin, cos) = fmath::sin_cos(seam);
        let axis = frame(p3(0.0, 0.0, 0.0), Vec3::Z, Vec3::new(cos, sin, 0.0));
        let whole = cone(&axis, [mm(18.0), mm(4.0)], mm(high), cx).unwrap().body;
        let long = fmath::hypot(bottom - top, high);
        let n = Vec3::new(high / long, 0.0, (bottom - top) / long);
        let along = Vec3::new(n.z, 0.0, -n.x);
        let corner = p3(0.5 * (bottom + top), -100.0, 0.5 * high) - along * 100.0;
        let beyond = block(
            &frame(corner, n, along),
            [mm(200.0), mm(200.0), mm(60.0)],
            cx,
        )
        .unwrap()
        .body;
        boolean(&whole, &beyond, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let long = b.edges().filter(|e| {
        let [p, q] = e.ends().map(|v| b.vertex(v).unwrap().point());
        p.y < 0.0 && q.y < 0.0 && (p.z - q.z).abs() > 31.0
    });
    let long: Vec<_> = long.map(Edge::id).collect();
    let [edge] = long[..] else {
        panic!("one long edge at y < 0: {long:?}");
    };
    (b, edge)
}

/// The body as it stands, mirrored, turned, and with the cone's seam on the edge and in the flat's
/// middle: the edge keeps its id where the body is moved.
fn copies(top: f64) -> Vec<(String, Brep, EdgeId)> {
    let (b, e) = cut(top, 0.4);
    let axis = Vec3::new(0.3, -0.5, 0.81);
    let turn = Affine::rotation(Point3::ORIGIN, axis, 0.7123).unwrap();
    let mut all = vec![
        ("mirrored".into(), moved(&b, &mirror(1)), e),
        ("turned".into(), moved(&b, &turn), e),
        ("as it stands".into(), b, e),
    ];
    for seam in [-1.4, 0.0, core::f64::consts::PI] {
        let (b, e) = cut(top, seam);
        all.push((format!("seam at {seam}"), b, e));
    }
    all
}

/// The size a round of `radius` is refused with, `None` where it names none.
fn named(b: &Brep, e: EdgeId, radius: f64, proofs: Proofs) -> Result<Option<f64>, String> {
    let settings = Settings::new().with_proofs(proofs);
    let asks = [round_ask(vec![e], radius)];
    match with_settings(&settings, |cx| blend(b, &asks, cx)) {
        Ok(_) => Err("it builds".into()),
        Err(
            InsertError::TooLarge { fits, .. }
            | InsertError::Geom {
                cause: GeomError::PastSideEdge { fits, .. },
                ..
            },
        ) => Ok(Some(fits)),
        Err(_) => Ok(None),
    }
}

/// 1.5, 1.9 and 1.95 name the size the ones beside them name.
#[test]
fn a_ball_that_turns_back_before_the_top_is_refused_with_the_size_that_fits() {
    for (what, b, e) in &copies(-1.8744) {
        for radius in [1.2, 1.25, 1.4, 1.5, 1.7, 1.8, 1.9, 1.95, 2.2] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("r {radius}, {what}, {proofs:?}");
                let fits = named(b, *e, radius, proofs)
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .unwrap_or_else(|| panic!("{what}: no size named"));
                close_abs(fits, FITS, 1e-8, &what);
            }
        }
    }
}

fn check(b: &Brep, e: EdgeId, radius: f64, expected: f64, what: &str) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("r {radius}, {what}, {proofs:?}");
        let settings = Settings::new().with_proofs(proofs);
        let asks = [round_ask(vec![e], radius)];
        let result = with_settings(&settings, |cx| blend(b, &asks, cx))
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .done
            .body;
        let found =
            with_settings(&settings, |cx| scx_check::check(&result, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{what}: {found:?}");
        assert_eq!(found.class, Class::Solid, "{what}");
        close_abs(vol(&result), expected, 0.00015, &what);
    }
}

/// The size named builds, and so do the ones below it and 1.16, where the ball still reaches the
/// top.
#[test]
fn a_ball_that_reaches_the_top_is_built() {
    let (b, e) = cut(-1.8744, 0.4);
    check(&b, e, 1.0, 11_266.199_670, "the issue's");
    check(&b, e, 1.1, 11_265.281_845, "the issue's");
    check(&b, e, 1.15, 11_264.765_848, "the issue's");
    // between the two beside it, by their slope of -10.82 a mm
    check(&b, e, FITS, 11_264.765_319, "the size named");
    check(&b, e, 1.16, 11_264.657_657, "the issue's");
}

/// With the flat ending at x = 0 or 2 at the top the ball of 1.95 reaches it.
#[test]
fn a_flat_that_ends_farther_out_takes_the_ball() {
    for (top, expected) in [(0.0, 11_722.576_515), (2.0, 12_187.489_727)] {
        for (what, b, e) in &copies(top) {
            check(b, *e, 1.95, expected, &format!("top {top}, {what}"));
        }
    }
}
