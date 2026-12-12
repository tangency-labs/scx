// Written for solidcorex. Apache-2.0.
//! SolidCraft's multi-section blend tests (`crates/kernel-solidcore/src/loft_blend_tests.rs`
//! at 3ca17ff6e4, row `PF3018` batch B5), restated on [`section_blend`]. SolidCraft read the
//! run's derivatives off its face with five-point differences; here they are the surface's own
//! (its jet), so the bounds are SolidCraft's or tighter. Each truth is the blend's definition
//! (`scx_make::blend`'s docs): the ends hold their frames' tangent, curvature and change of
//! curvature at the chord's speed, interior sections the neighbours' differences.
//! (`three_sections_join_at_c2_on_bezier_spans` in the crate's own tests covers the interior
//! joint of SolidCraft's `three_sections_run_through_every_station`; its ends are here.)

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_make::{Blended, EndOrder, SectionFrame, section_blend};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

type Arr = [f64; 3];

fn v3(a: Arr) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn arr(v: Vec3) -> Arr {
    [v.x, v.y, v.z]
}

fn sub(a: Arr, b: Arr) -> Arr {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: Arr, s: f64) -> Arr {
    a.map(|c| c * s)
}

fn dot(a: Arr, b: Arr) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn len(a: Arr) -> f64 {
    dot(a, a).sqrt()
}

fn dist(a: Arr, b: Arr) -> f64 {
    len(sub(a, b))
}

/// The point and the run's first three derivatives at `(u, v)`, read from `side` along `u`.
fn run(b: &Blended, u: f64, v: f64, side: Approach) -> [Arr; 4] {
    let jet = b.surface.jet::<3>([u, v], [side, Approach::Below]).unwrap();
    [0, 1, 2, 3].map(|i| jet.get(i, 0).unwrap())
}

/// The unit tangent, the curvature vector and the arclength derivative of the curvature
/// vector of a curve from its first three derivatives (SolidCraft's `curve_shape`).
fn curve_shape(d1: Arr, d2: Arr, d3: Arr) -> (Arr, Arr, Arr) {
    let sigma = len(d1);
    let t = scale(d1, 1.0 / sigma);
    let tp = sub(
        scale(d2, 1.0 / sigma),
        scale(d1, dot(d1, d2) / fmath::powi(sigma, 3)),
    );
    let nn = sub(d2, scale(t, dot(d2, t)));
    let np = sub(
        sub(sub(d3, scale(t, dot(d3, t))), scale(tp, dot(d2, t))),
        scale(t, dot(d2, tp)),
    );
    let kappa = sub(scale(np, sigma * sigma), scale(nn, 2.0 * dot(d1, d2)));
    (
        t,
        scale(nn, 1.0 / (sigma * sigma)),
        scale(kappa, 1.0 / fmath::powi(sigma, 5)),
    )
}

/// The angle between two vectors, in degrees.
fn angle_deg(a: Arr, b: Arr) -> f64 {
    fmath::acos((dot(a, b) / (len(a) * len(b))).clamp(-1.0, 1.0)).to_degrees()
}

fn frame(p: Arr, leave: Arr, bend: Arr, change: Arr) -> SectionFrame {
    SectionFrame {
        p: Point3::new(p[0], p[1], p[2]),
        leave: v3(leave),
        bend: v3(bend),
        bend_change: v3(change),
    }
}

/// A circle of radius `r` at height `z` about the z axis, sampled at `n` stations at even
/// angles; each frame leaves along `leave`, bends by `bend` of its outward radial direction,
/// and changes its curvature by `change`.
fn circle_section(
    r: f64,
    z: f64,
    n: usize,
    leave: Arr,
    bend: impl Fn(Arr) -> Arr,
    change: Arr,
) -> Vec<SectionFrame> {
    (0..n)
        .map(|s| {
            let a = TAU * s as f64 / n as f64;
            let p = [r * fmath::cos(a), r * fmath::sin(a), z];
            frame(p, leave, bend([p[0] / r, p[1] / r, 0.0]), change)
        })
        .collect()
}

/// `count` straight cross-sections along x, 10 apart in z: every frame leaves along +z but the
/// last section's, which leave back into the blend along −z.
fn line_sections(count: usize, n: usize, bend: Arr, change: Arr) -> Vec<Vec<SectionFrame>> {
    (0..count)
        .map(|i| {
            let leave = if i + 1 == count {
                [0.0, 0.0, -1.0]
            } else {
                [0.0, 0.0, 1.0]
            };
            (0..n)
                .map(|s| {
                    let p = [10.0 * s as f64 / (n - 1) as f64, 0.0, 10.0 * i as f64];
                    frame(p, leave, bend, change)
                })
                .collect()
        })
        .collect()
}

/// Three circles of different sizes at three heights, the middle one smaller. The first is the
/// equator of a sphere of its own radius (the support bends inwards by 1/10 along the run); the
/// last section's frames leave back into the blend.
fn three_circles(n: usize) -> Vec<Vec<SectionFrame>> {
    vec![
        circle_section(
            10.0,
            0.0,
            n,
            [0.0, 0.0, 1.0],
            |r| scale(r, -0.1),
            [0.0, 0.0, -0.01],
        ),
        circle_section(8.0, 10.0, n, [0.0, 0.0, 1.0], |_| [0.0; 3], [0.0; 3]),
        circle_section(12.0, 20.0, n, [0.0, 0.0, -1.0], |_| [0.0; 3], [0.0; 3]),
    ]
}

/// A point at arclength `s` round the rounded rectangle of half-width `a`, half-height `b`
/// and corner radius `r` (counter-clockwise from the right edge's lower end).
fn rounded_rect_at(a: f64, b: f64, r: f64, s: f64) -> Arr {
    let (sa, sb) = ((a - r).max(0.0), (b - r).max(0.0));
    let q = FRAC_PI_2;
    let segs = [
        2.0 * sb,
        q * r,
        2.0 * sa,
        q * r,
        2.0 * sb,
        q * r,
        2.0 * sa,
        q * r,
    ];
    let (mut left, mut k) = (s, 0);
    while k + 1 < segs.len() && left > segs[k] {
        left -= segs[k];
        k += 1;
    }
    let f = if segs[k] > 0.0 { left / segs[k] } else { 0.0 };
    let arc = |cx: f64, cy: f64, from: f64| {
        let ang = from + q * f;
        [cx + r * fmath::cos(ang), cy + r * fmath::sin(ang), 0.0]
    };
    match k {
        0 => [a, -sb + 2.0 * sb * f, 0.0],
        1 => arc(sa, sb, 0.0),
        2 => [sa - 2.0 * sa * f, b, 0.0],
        3 => arc(-sa, sb, q),
        4 => [-a, sb - 2.0 * sb * f, 0.0],
        5 => arc(-sa, -sb, PI),
        6 => [-sa + 2.0 * sa * f, -b, 0.0],
        _ => arc(sa, -sb, 3.0 * q),
    }
}

/// A rounded rectangle at height `z`, sampled at `n` even arclength steps.
fn rounded_rect_section(a: f64, b: f64, r: f64, z: f64, n: usize) -> Vec<SectionFrame> {
    let total = 4.0 * ((a - r).max(0.0) + (b - r).max(0.0)) + TAU * r;
    (0..n)
        .map(|s| {
            let p = rounded_rect_at(a, b, r, total * s as f64 / n as f64);
            frame([p[0], p[1], z], [0.0, 0.0, 1.0], [0.0; 3], [0.0; 3])
        })
        .collect()
}

/// Every station of every section is on the face.
fn assert_runs_through(b: &Blended, sections: &[Vec<SectionFrame>]) {
    let (k_n, s_n) = (sections.len(), sections[0].len());
    for (k, section) in sections.iter().enumerate() {
        for (s, f) in section.iter().enumerate() {
            let (u, v) = (k as f64 / (k_n - 1) as f64, s as f64 / (s_n - 1) as f64);
            let p = b.surface.point([u, v], [Approach::Below; 2]).unwrap();
            assert!(
                dist(p, arr(f.p.to_vec())) < 1e-9,
                "section {k} station {s}: {p:?} vs {:?}",
                f.p
            );
        }
    }
}

/// `loft_blend_tests.rs::three_sections_run_through_every_station`, its ends. The face leaves
/// the first section along +z with the sphere's curvature, 1/10 inwards, and arrives at the
/// last along its far leave, flat.
#[test]
fn three_sections_run_through_every_station() {
    let n = 9;
    let sections = three_circles(n);
    let b = section_blend(&sections, [EndOrder::G2; 2], [0.0, 0.0]).unwrap();
    assert_runs_through(&b, &sections);
    for s in [0usize, 4, 8] {
        let v = s as f64 / (n - 1) as f64;
        let angle = TAU * s as f64 / n as f64;
        let radial = [fmath::cos(angle), fmath::sin(angle), 0.0];
        let [_, d1, d2, d3] = run(&b, 0.0, v, Approach::Above);
        let (t, bend, _) = curve_shape(d1, d2, d3);
        assert!(
            angle_deg(t, [0.0, 0.0, 1.0]) < 0.01,
            "the face leaves along +z: {t:?}"
        );
        assert!(
            dist(bend, scale(radial, -0.1)) < 1e-9,
            "it leaves the sphere with its curvature: {bend:?}"
        );
        let [_, d1, d2, d3] = run(&b, 1.0, v, Approach::Below);
        let (t, bend, _) = curve_shape(d1, d2, d3);
        assert!(
            angle_deg(t, [0.0, 0.0, 1.0]) < 0.01,
            "and arrives against the far leave: {t:?}"
        );
        assert!(
            len(bend) < 1e-9,
            "the last section's support is flat: {bend:?}"
        );
    }
}

/// `loft_blend_tests.rs::the_ends_hold_the_shape_their_frames_ask_for`. On three straight
/// sections: G1 holds the tangent; G2 the tangent and the support's curvature at both ends,
/// leaving the change of curvature free (moving the frames' own value does not move the face);
/// G3 holds the change of curvature as well, and follows it.
#[test]
fn the_ends_hold_the_shape_their_frames_ask_for() {
    let stations = 7;
    let bend = [0.0, 0.2, 0.0];
    let change = [0.0, 0.5, 0.0];
    let sections = line_sections(3, stations, bend, change);
    let ends = [(0.0, 0.0), (0.5, 5.0), (1.0, 10.0)];
    let g1 = section_blend(&sections, [EndOrder::G1; 2], [0.0, 0.0]).unwrap();
    for (v, x) in ends {
        let [p, d1, d2, d3] = run(&g1, 0.0, v, Approach::Above);
        let (t, _, _) = curve_shape(d1, d2, d3);
        assert!(
            dist(p, [x, 0.0, 0.0]) < 1e-9,
            "the face starts on the first section: {p:?}"
        );
        assert!(
            angle_deg(t, [0.0, 0.0, 1.0]) < 0.01,
            "a G1 blend leaves along leave: {t:?}"
        );
    }
    let g2 = section_blend(&sections, [EndOrder::G2; 2], [0.0, 0.0]).unwrap();
    for (v, x) in ends {
        let [p, d1, d2, d3] = run(&g2, 0.0, v, Approach::Above);
        let (t, k, _) = curve_shape(d1, d2, d3);
        assert!(dist(p, [x, 0.0, 0.0]) < 1e-9);
        assert!(
            angle_deg(t, [0.0, 0.0, 1.0]) < 0.01,
            "a G2 blend leaves along leave: {t:?}"
        );
        assert!(
            dist(k, bend) / len(bend) < 1e-9,
            "a G2 blend holds the support's curvature: {k:?}"
        );
        let [p, d1, d2, d3] = run(&g2, 1.0, v, Approach::Below);
        let (t, k, _) = curve_shape(d1, d2, d3);
        assert!(
            dist(p, [x, 0.0, 20.0]) < 1e-9,
            "the face ends on the last section: {p:?}"
        );
        assert!(
            angle_deg(t, [0.0, 0.0, 1.0]) < 0.01,
            "it arrives against the far leave: {t:?}"
        );
        assert!(
            dist(k, bend) / len(bend) < 1e-9,
            "the far end holds the curvature too: {k:?}"
        );
    }
    let first_change = |b: &Blended| {
        let [_, d1, d2, d3] = run(b, 0.0, 0.5, Approach::Above);
        curve_shape(d1, d2, d3).2
    };
    let free = first_change(&g2);
    let moved = line_sections(3, stations, bend, [0.0, 1.5, 0.0]);
    let g2_moved = section_blend(&moved, [EndOrder::G2; 2], [0.0, 0.0]).unwrap();
    assert!(
        dist(first_change(&g2_moved), free) < 1e-9,
        "a G2 blend does not read the frame's change"
    );
    let g3 = section_blend(&sections, [EndOrder::G3; 2], [0.0, 0.0]).unwrap();
    for (v, x) in ends {
        let [_, d1, d2, d3] = run(&g3, 0.0, v, Approach::Above);
        let (t, k, c) = curve_shape(d1, d2, d3);
        assert!(angle_deg(t, [0.0, 0.0, 1.0]) < 0.01);
        assert!(
            dist(k, bend) / len(bend) < 1e-9,
            "a G3 blend still holds the curvature: {k:?}"
        );
        assert!(
            (c[1] - change[1]).abs() < 1e-9,
            "a G3 blend holds the change of curvature: {c:?}"
        );
        let [p, d1, d2, d3] = run(&g3, 1.0, v, Approach::Below);
        // Read back along the run the far frame leaves by, the change turns round with the
        // tangent: arclength runs the other way.
        let (t, k, c) = curve_shape(scale(d1, -1.0), d2, scale(d3, -1.0));
        assert!(angle_deg(t, [0.0, 0.0, -1.0]) < 0.01);
        assert!(dist(k, bend) / len(bend) < 1e-9);
        assert!(
            (c[1] - change[1]).abs() < 1e-9,
            "and the far end holds it too: {c:?}"
        );
        assert!(dist(p, [x, 0.0, 20.0]) < 1e-9);
    }
    let g3_moved = section_blend(&moved, [EndOrder::G3; 2], [0.0, 0.0]).unwrap();
    assert!(
        (first_change(&g3_moved)[1] - free[1]).abs() > 0.5,
        "a G3 blend follows the frame's change"
    );
}

/// The interior joint at `u = 0.5` of a three-section blend holds, from both sides, the
/// neighbours' secant as its tangent and their second difference as its curvature.
fn joint_holds_the_differences(b: &Blended, sections: &[Vec<SectionFrame>], s: usize, tol: f64) {
    let n = sections[0].len();
    let v = s as f64 / (n - 1) as f64;
    let p = |k: usize| arr(sections[k][s].p.to_vec());
    let secant = sub(p(2), p(0));
    let second = scale(sub(p(2), sub(scale(p(1), 2.0), p(0))), 4.0);
    for side in [Approach::Below, Approach::Above] {
        let [_, d1, d2, _] = run(b, 0.5, v, side);
        assert!(
            dist(d1, secant) < tol * (1.0 + len(secant)),
            "station {s}: the tangent is the secant: {d1:?} vs {secant:?}"
        );
        assert!(
            dist(d2, second) < tol * (1.0 + len(second)),
            "station {s}: the curvature is the second difference: {d2:?} vs {second:?}"
        );
    }
}

/// `loft_blend_tests.rs::a_shape_that_is_not_a_scaled_copy_still_runs_through`. A circle, a
/// rounded rectangle and a smaller circle, G1 ends: the face runs through every station, and
/// the interior joint is still smooth to C² and holds the neighbours' own estimates.
#[test]
fn a_shape_that_is_not_a_scaled_copy_still_runs_through() {
    let n = 17;
    let sections = vec![
        circle_section(10.0, 0.0, n, [0.0, 0.0, 1.0], |_| [0.0; 3], [0.0; 3]),
        rounded_rect_section(9.0, 7.0, 2.5, 10.0, n),
        circle_section(8.0, 20.0, n, [0.0, 0.0, -1.0], |_| [0.0; 3], [0.0; 3]),
    ];
    let b = section_blend(&sections, [EndOrder::G1; 2], [0.0, 0.0]).unwrap();
    assert_runs_through(&b, &sections);
    for s in [0usize, 4, 8, 12, 16] {
        joint_holds_the_differences(&b, &sections, s, 1e-9);
    }
}

/// The quintic Hermite curve on `[0, 1]` from `p0` with derivatives `d0`, `a0` to `p1` with
/// `d1`, `a1`, at `t`.
fn hermite5(p0: Arr, d0: Arr, a0: Arr, p1: Arr, d1: Arr, a1: Arr, t: f64) -> Arr {
    let (t2, t3, t4, t5) = (
        t * t,
        fmath::powi(t, 3),
        fmath::powi(t, 4),
        fmath::powi(t, 5),
    );
    let h = [
        1.0 - 10.0 * t3 + 15.0 * t4 - 6.0 * t5,
        t - 6.0 * t3 + 8.0 * t4 - 3.0 * t5,
        0.5 * t2 - 1.5 * t3 + 1.5 * t4 - 0.5 * t5,
        0.5 * t3 - t4 + 0.5 * t5,
        -4.0 * t3 + 7.0 * t4 - 3.0 * t5,
        10.0 * t3 - 15.0 * t4 + 6.0 * t5,
    ];
    let terms = [p0, d0, a0, a1, d1, p1];
    let mut out = [0.0; 3];
    for (w, x) in h.iter().zip(terms) {
        for c in 0..3 {
            out[c] += w * x[c];
        }
    }
    out
}

/// `loft_blend_tests.rs::a_two_section_blend_is_the_bridge`. Two parallel circular cylinders of
/// radius 10, 20 apart in y, leaving towards each other and bending up towards their axes. Two
/// sections at G2 are the bridge between them: at each station the quintic Hermite from one
/// frame to the other at the chord's speed, 20/3 (SolidCraft compared its bridge, the same
/// face with its parameters swapped). The change of curvature is ignored at G2.
#[test]
fn a_two_section_blend_is_the_bridge() {
    let (count, r) = (9, 10.0);
    let (mut a, mut b) = (Vec::new(), Vec::new());
    for i in 0..count {
        let y = 10.0 * f64::from(i) / f64::from(count - 1);
        a.push(frame(
            [0.0, y, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0 / r],
            [0.0, -1.0 / (r * r), 0.0],
        ));
        b.push(frame(
            [0.0, y + 20.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0 / r],
            [0.0, 1.0 / (r * r), 0.0],
        ));
    }
    let made = section_blend(&[a.clone(), b.clone()], [EndOrder::G2; 2], [0.0, 0.0]).unwrap();
    let speed = 20.0 / 3.0;
    for (s, (fa, fb)) in a.iter().zip(&b).enumerate() {
        let v = s as f64 / f64::from(count - 1);
        let (p0, p1) = (arr(fa.p.to_vec()), arr(fb.p.to_vec()));
        let d = [0.0, speed, 0.0];
        let acc = [0.0, 0.0, speed * speed / r];
        for t in [0.0, 0.1, 0.25, 0.3, 0.5, 0.7, 0.75, 1.0] {
            let got = made.surface.point([t, v], [Approach::Below; 2]).unwrap();
            let want = hermite5(p0, d, acc, p1, d, acc, t);
            assert!(
                dist(got, want) < 1e-9,
                "run {t} station {s}: {got:?} vs {want:?}"
            );
        }
    }
}

/// `loft_blend_tests.rs::crown_shapes_the_middle_without_moving_the_joints`. Crowns of −0.5,
/// 0, 1 and 2 on the three circles: the interior joint holds the sections' own estimates
/// whatever the crown (they do not depend on it), and halfway up the first span a fuller crown
/// moves the face one way.
#[test]
fn crown_shapes_the_middle_without_moving_the_joints() {
    let n = 9;
    let sections = three_circles(n);
    let mut heights = Vec::new();
    for crown in [-0.5, 0.0, 1.0, 2.0] {
        let b = section_blend(&sections, [EndOrder::G2; 2], [crown, crown]).unwrap();
        assert_runs_through(&b, &sections);
        for s in [0usize, 4, 8] {
            joint_holds_the_differences(&b, &sections, s, 1e-9);
        }
        heights.push(b.surface.point([0.25, 0.5], [Approach::Below; 2]).unwrap()[2]);
    }
    let steps: Vec<f64> = heights.windows(2).map(|w| w[1] - w[0]).collect();
    assert!(
        steps
            .iter()
            .all(|d| d.abs() > 1e-6 && d.signum() == steps[0].signum()),
        "a fuller crown moves the middle one way: {heights:?}"
    );
}
