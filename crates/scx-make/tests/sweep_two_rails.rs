// Written for solidcorex. Apache-2.0.
//! `sweep_two_rails` (research 75 `MK10b`), judged against closed forms: a line between two
//! parallel line rails sweeps a planar strip exactly; diverging line rails scale a cubic
//! profile in closed form (by the chord with `Scale`, only across with `Stretch`); a curved
//! pair is certified within the tolerance with stations added; a closed profile, or one off
//! the rails' starts, is refused.
//!
//! Ported from the pin's `tests/sweep_two_rails.rs`; each case is checked here against the
//! closed form, not against the pin.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::Document;
use scx_make::loft::{LoftError, LoftRefusal, RailSheet, sweep_two_rails};
use scx_make::{Made, MakeError, RailFit};
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;

/// A document of resolution 1e-7, so the pin's 1e-6 tolerances are above it.
fn fine() -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(1e-7)).unwrap())
}

/// The Bezier curve on `points`.
fn bezier(points: Vec<[f64; 3]>) -> NurbsCurve<3> {
    let d = points.len() - 1;
    let mut knots = vec![0.0; d + 1];
    knots.extend(vec![1.0; d + 1]);
    NurbsCurve::new(KnotVector::new(d, knots).unwrap(), points, None).unwrap()
}

/// The bump across x from 0 to 10 rising to z = 1.5: the cubic on (0, 0, 0), (3, 0, 2),
/// (7, 0, 2), (10, 0, 0).
const BUMP: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [3.0, 0.0, 2.0],
    [7.0, 0.0, 2.0],
    [10.0, 0.0, 0.0],
];

/// The bump at the cubic's parameter `u`, its x scaled by `kx`, its z by `kz`, at y = `y`.
fn bump_at(u: f64, kx: f64, kz: f64, y: f64) -> [f64; 3] {
    let b = [
        fmath::powi(1.0 - u, 3),
        3.0 * u * (1.0 - u) * (1.0 - u),
        3.0 * u * u * (1.0 - u),
        fmath::powi(u, 3),
    ];
    let mut q = [0.0, y, 0.0];
    for (w, c) in b.iter().zip(BUMP) {
        q[0] += w * c[0] * kx;
        q[2] += w * c[2] * kz;
    }
    q
}

fn swept(
    profile: &NurbsCurve<3>,
    rails: &[NurbsCurve<3>; 2],
    fit: RailFit,
    tolerance: f64,
) -> Result<Made<RailSheet>, LoftError> {
    match sweep_two_rails(
        profile,
        rails,
        fit,
        Accuracy::new(Length::from_mm(tolerance)).unwrap(),
        &mut PlainCx::new().cx(&fine()),
    ) {
        Ok(m) => Ok(m),
        Err(MakeError::Loft(e)) => Err(e),
        Err(other) => panic!("not a loft error: {other:?}"),
    }
}

fn sheet(m: &Made<RailSheet>) -> Arc<NurbsSurface<3>> {
    let Surface::Nurbs(s) = m.body.face(m.faces.face).unwrap().surface() else {
        panic!("not a NURBS sheet");
    };
    s.clone()
}

/// Every span's bound, each proved.
fn bounds(m: &Made<RailSheet>) -> Vec<f64> {
    m.faces
        .certificate
        .spans
        .iter()
        .map(|s| match s.bound {
            SpanBound::Bounded(b) => b.mm(),
            SpanBound::Unbounded => panic!("unbounded span {:?}", s.wires),
        })
        .collect()
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3)
        .map(|k| (a[k] - b[k]) * (a[k] - b[k]))
        .sum::<f64>()
        .sqrt()
}

fn line_rails(far_x: f64) -> [NurbsCurve<3>; 2] {
    [
        bezier(vec![[0.0, 0.0, 0.0], [0.0, 20.0, 0.0]]),
        bezier(vec![[10.0, 0.0, 0.0], [far_x, 20.0, 0.0]]),
    ]
}

#[test]
fn a_line_between_parallel_line_rails_sweeps_a_planar_strip_exactly() {
    let rails = line_rails(10.0);
    // The profile either way round: run so its start is on the first rail.
    for profile in [
        bezier(vec![[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]),
        bezier(vec![[10.0, 0.0, 0.0], [0.0, 0.0, 0.0]]),
    ] {
        let m = swept(&profile, &rails, RailFit::Scale, 1e-6).unwrap();
        let b = bounds(&m);
        assert_eq!(b.len(), 2);
        assert!(b.iter().all(|&b| b <= 1e-9), "{b:?}");
        assert_eq!(m.faces.certificate.spans[0].nodes[0].uv.x, 0.0);
        let s = sheet(&m);
        for i in 0..=10 {
            for j in 0..=10 {
                let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
                let p = s.point([u, v], [Approach::Above; 2]).unwrap();
                assert!(distance(p, [10.0 * u, 20.0 * v, 0.0]) <= 1e-9, "{p:?}");
            }
        }
    }
}

#[test]
fn diverging_line_rails_scale_the_profile_in_closed_form() {
    // The chord grows from 10 to 20: at the far end the bump is twice as wide, and with Scale
    // twice as high, with Stretch as high as it was.
    let rails = line_rails(20.0);
    for (fit, kz) in [(RailFit::Scale, 2.0), (RailFit::Stretch, 1.0)] {
        let m = swept(&bezier(BUMP.to_vec()), &rails, fit, 1e-6).unwrap();
        let b = bounds(&m);
        assert!(b.iter().all(|&b| b <= 1e-6), "{fit:?}: {b:?}");
        let s = sheet(&m);
        for i in 0..=10 {
            let u = f64::from(i) / 10.0;
            let p = s.point([u, 1.0], [Approach::Above; 2]).unwrap();
            let want = bump_at(u, 2.0, kz, 20.0);
            assert!(distance(p, want) <= 1e-9, "{fit:?} {u}: {p:?} vs {want:?}");
        }
    }
}

#[test]
fn a_curved_pair_keeps_the_profile_on_the_rails_within_the_bound() {
    let rails = [
        bezier(vec![
            [0.0, 0.0, 0.0],
            [0.0, 7.0, 1.0],
            [-1.0, 14.0, -1.0],
            [0.0, 20.0, 0.0],
        ]),
        bezier(vec![
            [10.0, 0.0, 0.0],
            [12.0, 7.0, 0.0],
            [13.0, 14.0, 1.0],
            [12.0, 20.0, 0.0],
        ]),
    ];
    let tol = 1e-3;
    let m = swept(&bezier(BUMP.to_vec()), &rails, RailFit::Scale, tol).unwrap();
    let cert = &m.faces.certificate;
    assert!(cert.wires >= 3, "{}", cert.wires);
    let b = bounds(&m);
    assert_eq!(b.len(), 2 * (cert.wires - 1));
    assert!(b.iter().all(|&b| b <= tol), "{b:?}");
    // The far ends of the rails are corners of the sheet.
    let s = sheet(&m);
    let far = |u: f64| s.point([u, 1.0], [Approach::Above; 2]).unwrap();
    assert!(distance(far(0.0), [0.0, 20.0, 0.0]) <= 1e-9);
    assert!(distance(far(1.0), [12.0, 20.0, 0.0]) <= 1e-9);
}

/// The polyline through `points`, on chord-free parameters `0, 1, 2, ...`.
fn polyline(points: Vec<[f64; 3]>) -> NurbsCurve<3> {
    let n = points.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
}

/// A rail along `y` from `(x, 0, 0)` to `(x, 20, 0)` zigzagging `0.2` either side in `x`,
/// with 400 teeth: more kinks than the wire cap has spans, so no skin through the stations
/// holds it within a micron.
fn zigzag(x: f64) -> NurbsCurve<3> {
    let teeth = 400;
    let points = (0..=2 * teeth)
        .map(|i| {
            let side = match i {
                0 => 0.0,
                i if i == 2 * teeth => 0.0,
                i if i % 2 == 1 => 0.2,
                _ => -0.2,
            };
            [x + side, 20.0 * f64::from(i) / f64::from(2 * teeth), 0.0]
        })
        .collect();
    polyline(points)
}

/// PF1775: a rail the skin cannot be held to within the tolerance by [`MAX_WIRES`] wires is
/// refused by name, the pin's `RailPastStationCap` (the tolerance asked, the bound reached
/// and the wires), never built off it with its accuracy raised.
///
/// [`MAX_WIRES`]: scx_make::loft::MAX_WIRES
#[test]
fn a_rail_not_held_by_the_wire_cap_is_refused() {
    let rails = [
        bezier(vec![[0.0, 0.0, 0.0], [0.0, 20.0, 0.0]]),
        zigzag(10.0),
    ];
    let tol = 1e-3;
    match swept(&bezier(BUMP.to_vec()), &rails, RailFit::Scale, tol) {
        Err(LoftError::Refused(LoftRefusal::RailPastStationCap {
            asked,
            reached,
            wires,
            ..
        })) => {
            assert_eq!(asked, tol);
            assert!(reached > tol, "{reached}");
            assert_eq!(wires, scx_make::loft::MAX_WIRES);
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
}

#[test]
fn a_closed_profile_or_one_off_the_rails_is_refused() {
    let rails = line_rails(10.0);
    let square = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
            [0.0, 0.0, 10.0],
            [0.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let e = swept(&square, &rails, RailFit::Scale, 1e-6).unwrap_err();
    assert_eq!(e, LoftError::Refused(LoftRefusal::ProfileClosed));
    assert_eq!(e.name(), "birail_profile_closed");
    let off = bezier(vec![[0.0, 0.0, 0.0], [9.0, 0.0, 0.0]]);
    let e = swept(&off, &rails, RailFit::Scale, 1e-6).unwrap_err();
    assert_eq!(e, LoftError::Refused(LoftRefusal::ProfileOffRails));
    let opposite = [
        rails[0].clone(),
        bezier(vec![[10.0, 0.0, 0.0], [10.0, -20.0, 0.0]]),
    ];
    let line = bezier(vec![[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]);
    let e = swept(&line, &opposite, RailFit::Scale, 1e-6).unwrap_err();
    assert_eq!(e, LoftError::Refused(LoftRefusal::RailsOpposite));
}
