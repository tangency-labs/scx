// Written for solidcorex. Apache-2.0.
//! Truths of the blend (task MK12): closed forms, never the pin's output.

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::certificate::SpanBound;

use super::{
    BlendError, BlendRefusal, Blended, EndOrder, HeldStations, SectionFrame, section_blend,
    section_blend_closed, section_blend_held,
};

type Arr = [f64; 3];

fn frame(p: Arr) -> SectionFrame {
    SectionFrame::at(Point3::new(p[0], p[1], p[2]))
}

fn v3(a: Arr) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn close(a: Arr, b: Arr, tol: f64) -> bool {
    let d =
        (fmath::powi(a[0] - b[0], 2) + fmath::powi(a[1] - b[1], 2) + fmath::powi(a[2] - b[2], 2))
            .sqrt();
    let n = (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]).sqrt();
    d <= tol * (1.0 + n)
}

fn at(b: &Blended, u: f64, v: f64) -> Arr {
    b.surface.point([u, v], [Approach::Below; 2]).unwrap()
}

/// `S^(i, j)` at `(u, v)`.
fn partial<const N: usize>(b: &Blended, u: f64, v: f64, i: usize, j: usize) -> Arr {
    let jet = b.surface.jet::<N>([u, v], [Approach::Below; 2]).unwrap();
    jet.get(i, j).unwrap()
}

const G0: [EndOrder; 2] = [EndOrder::G0, EndOrder::G0];

/// Two sections held at G0 are the ruled surface between them: `(1 - u) A(v) + u B(v)`, A and B
/// the lines through their stations (the pin's `section_blend.rs:47`).
#[test]
fn two_sections_at_g0_are_the_ruled_surface() {
    let a = [[0.0, 0.0, 0.0], [4.0, 0.0, 1.0]];
    let b = [[0.0, 3.0, 2.0], [4.0, 5.0, 0.0]];
    let sections = vec![a.map(frame).to_vec(), b.map(frame).to_vec()];
    let blend = section_blend(&sections, G0, [0.0, 0.0]).unwrap();
    assert_eq!(blend.surface.degree(scx_nurbs_surface::ParamAxis::U), 1);
    for i in 0..=5 {
        for j in 0..=5 {
            let (u, v) = (f64::from(i) / 5.0, f64::from(j) / 5.0);
            let line = |s: &[Arr; 2], v: f64| [0, 1, 2].map(|k| s[0][k] * (1.0 - v) + s[1][k] * v);
            let (av, bv) = (line(&a, v), line(&b, v));
            let want = [0, 1, 2].map(|k| av[k] * (1.0 - u) + bv[k] * u);
            let got = at(&blend, u, v);
            assert!(close(got, want, 1e-12), "({u}, {v}): {got:?} vs {want:?}");
        }
    }
    assert!(blend.through < 1e-11, "{}", blend.through);
}

/// Five sections of five stations each of the parabolic cylinder `(2 v, t, t^2)` at
/// `t = 0, 1/4, .., 1`, `v = 0, 1/4, .., 1`, the ends' frames the cylinder's own derivatives at
/// G2 (the crown chosen so the definition's speed is the parameter's): the surface is the
/// cylinder, between the stations as well as on them (the pin's `section_blend.rs:132`).
#[test]
fn a_quadratic_s_sections_and_frames_blend_to_the_quadratic() {
    let run = 5;
    let step = 1.0 / f64::from(run - 1);
    let point = |t: f64, v: f64| [2.0 * v, t, t * t];
    let d1 = |t: f64| [0.0, 1.0, 2.0 * t];
    let d2 = [0.0, 0.0, 2.0];
    let mut sections = Vec::new();
    let mut crown = [0.0; 2];
    for i in 0..run {
        let t = f64::from(i) * step;
        let mut section = Vec::new();
        for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let mut f = frame(point(t, v));
            if i == 0 || i == run - 1 {
                let (other, sign) = if i == 0 {
                    (point(step, v), 1.0)
                } else {
                    (point(1.0 - step, v), -1.0)
                };
                let speed = (1.0 + 4.0 * t * t).sqrt();
                let chord = {
                    let p = point(t, v);
                    (fmath::powi(p[1] - other[1], 2) + fmath::powi(p[2] - other[2], 2)).sqrt()
                };
                crown[usize::from(i != 0)] = speed * 3.0 * step / chord - 1.0;
                let d = d1(t);
                f.leave = v3([
                    d[0] * sign / speed,
                    d[1] * sign / speed,
                    d[2] * sign / speed,
                ]);
                f.bend = v3(d2.map(|x| x / (speed * speed)));
            }
            section.push(f);
        }
        sections.push(section);
    }
    let blend = section_blend(&sections, [EndOrder::G2, EndOrder::G2], crown).unwrap();
    for i in 0..=8 {
        for j in 0..=8 {
            let (t, v) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
            let got = at(&blend, t, v);
            assert!(close(got, point(t, v), 1e-12), "({t}, {v}): {got:?}");
        }
    }
    // the end derivatives are the cylinder's, at the stations and between them
    for v in [0.0, 0.3, 0.5, 1.0] {
        for t in [0.0, 1.0] {
            let got = partial::<2>(&blend, t, v, 1, 0);
            assert!(close(got, d1(t), 1e-10), "{got:?}");
            let got = partial::<2>(&blend, t, v, 2, 0);
            assert!(close(got, d2, 1e-9), "{got:?}");
        }
    }
}

/// The helix `(r cos a, r sin a, h a)` at `a`: its point, unit tangent, curvature vector and the
/// arc-length derivative of its curvature vector (`h = 0`: a circle).
fn helix(r: f64, h: f64, a: f64) -> (Arr, Arr, Arr, Arr) {
    let c = (r * r + h * h).sqrt();
    let (sin, cos) = (fmath::sin(a), fmath::cos(a));
    (
        [r * cos, r * sin, h * a],
        [-r * sin / c, r * cos / c, h / c],
        [-r * cos / (c * c), -r * sin / (c * c), 0.0],
        [r * sin / (c * c * c), -r * cos / (c * c * c), 0.0],
    )
}

fn square_to(v: Arr, t: Arr) -> Arr {
    let d = v[0] * t[0] + v[1] * t[1] + v[2] * t[2];
    [v[0] - t[0] * d, v[1] - t[1] * d, v[2] - t[2] * d]
}

/// G3 at both ends, the frames a circle's and a helix's (whose curvature vector turns with its
/// torsion, so `bend_change` has a part square to the tangent), five stations on helices of
/// growing radius from `a = 0.3` to `a = 1.5`. At every station the surface leaves with
/// `d_u = t s`, `d_uu = kappa s^2` and the part of `d_uuu` square to `t` equal to
/// `s^3 dkappa/ds`'s, the helix's own derivatives at the constant speed `s` of the definition;
/// the last section's frames point back (the pin's `g3_ends_hold_...`).
#[test]
fn g3_ends_hold_a_circle_s_and_a_helix_s_frames() {
    let (a0, a1) = (0.3, 1.5);
    let crown = [0.2, -0.1];
    let neg = |v: Arr| v.map(|x| -x);
    for (h, circle) in [(0.0, true), (0.6, false)] {
        let radius = |j: u32| 1.0 + 0.25 * f64::from(j);
        let build = |a: f64, last: bool, j: u32| {
            let (p, t, kappa, dk) = helix(radius(j), h, a);
            let mut f = frame(p);
            f.leave = v3(if last { neg(t) } else { t });
            f.bend = v3(kappa);
            let dk = if circle { [0.0; 3] } else { dk };
            f.bend_change = v3(if last { neg(dk) } else { dk });
            f
        };
        let first: Vec<_> = (0..5).map(|j| build(a0, false, j)).collect();
        let last: Vec<_> = (0..5).map(|j| build(a1, true, j)).collect();
        let blend = section_blend(
            &[first.clone(), last.clone()],
            [EndOrder::G3, EndOrder::G3],
            crown,
        )
        .unwrap();
        for j in 0..5u32 {
            let v = f64::from(j) / 4.0;
            let (p, q) = (first[j as usize].p, last[j as usize].p);
            let chord =
                (fmath::powi(p.x - q.x, 2) + fmath::powi(p.y - q.y, 2) + fmath::powi(p.z - q.z, 2))
                    .sqrt();
            for (u, a, end) in [(0.0, a0, 0usize), (1.0, a1, 1)] {
                let (_, t, kappa, dk) = helix(radius(j), h, a);
                let speed = chord / 3.0 * (1.0 + crown[end]);
                let want = [
                    t.map(|x| x * speed),
                    kappa.map(|x| x * speed * speed),
                    square_to(dk, t).map(|x| x * fmath::powi(speed, 3)),
                ];
                let scale = speed.max(fmath::powi(speed, 3));
                for (o, w) in want.into_iter().enumerate() {
                    let d = partial::<3>(&blend, u, v, o + 1, 0);
                    let got = if o == 2 { square_to(d, t) } else { d };
                    let miss = (fmath::powi(got[0] - w[0], 2)
                        + fmath::powi(got[1] - w[1], 2)
                        + fmath::powi(got[2] - w[2], 2))
                    .sqrt();
                    assert!(
                        miss <= 1e-9 * (scale + 1.0),
                        "h {h}, station {j}, u {u}, order {}: {got:?} vs {w:?}",
                        o + 1
                    );
                }
            }
        }
    }
}

/// G1 leaves along `leave` at the speed the definition gives, and arrives against its `leave`;
/// with three sections the chord is to the neighbour and the interval is 1/2.
#[test]
fn g1_ends_leave_at_the_definition_s_speed() {
    let lift = [0.0, 0.0, 1.0];
    let back = [0.0, 1.0, -1.0];
    let dist = |a: Arr, b: Arr| {
        (fmath::powi(a[0] - b[0], 2) + fmath::powi(a[1] - b[1], 2) + fmath::powi(a[2] - b[2], 2))
            .sqrt()
    };
    let make = |y: f64, z: f64, leave: Arr| -> Vec<SectionFrame> {
        [0.0, 2.0]
            .iter()
            .map(|&x| {
                let mut f = frame([x, y, z]);
                f.leave = v3(leave);
                f
            })
            .collect()
    };
    let (a, b) = (make(0.0, 0.0, lift), make(3.0, 1.0, back));
    let mid = make(1.5, 0.3, [0.0; 3]);
    let crown = [0.5, -0.25];
    let ends = [EndOrder::G1; 2];
    let blend = section_blend(&[a, b.clone()], ends, crown).unwrap();
    let unit_back = back.map(|x| x / 2.0_f64.sqrt());
    for (j, v) in [0.0, 1.0].into_iter().enumerate() {
        let x = [0.0, 2.0][j];
        let chord = dist([x, 0.0, 0.0], [x, 3.0, 1.0]);
        let d0 = partial::<1>(&blend, 0.0, v, 1, 0);
        let want0 = lift.map(|c| c * chord / 3.0 * (1.0 + crown[0]));
        assert!(close(d0, want0, 1e-12), "{d0:?} vs {want0:?}");
        let d1 = partial::<1>(&blend, 1.0, v, 1, 0);
        let want1 = unit_back.map(|c| -c * chord / 3.0 * (1.0 + crown[1]));
        assert!(close(d1, want1, 1e-12), "{d1:?} vs {want1:?}");
    }
    let a = make(0.0, 0.0, lift);
    let blend = section_blend(&[a, mid, b], ends, crown).unwrap();
    for (j, v) in [0.0, 1.0].into_iter().enumerate() {
        let x = [0.0, 2.0][j];
        let d0 = partial::<1>(&blend, 0.0, v, 1, 0);
        let want0 = lift.map(|c| c * dist([x, 0.0, 0.0], [x, 1.5, 0.3]) / 3.0 * 1.5 * 2.0);
        assert!(close(d0, want0, 1e-12), "{d0:?} vs {want0:?}");
        let d1 = partial::<1>(&blend, 1.0, v, 1, 0);
        let want1 = unit_back.map(|c| -c * dist([x, 3.0, 1.0], [x, 1.5, 0.3]) / 3.0 * 0.75 * 2.0);
        assert!(close(d1, want1, 1e-12), "{d1:?} vs {want1:?}");
    }
}

fn refusal<T: core::fmt::Debug>(r: Result<T, BlendError>) -> BlendRefusal {
    match r {
        Err(BlendError::Refused(r)) => r,
        other => panic!("not a refusal: {other:?}"),
    }
}

/// The refusals, typed, and each bound accepted at its limit; the names are unique.
#[test]
fn malformed_blends_are_refused() {
    let line = |y: f64| vec![frame([0.0, y, 0.0]), frame([1.0, y, 0.0])];
    let stations = |y: f64, n: u32| -> Vec<SectionFrame> {
        (0..n).map(|j| frame([f64::from(j), y, 0.0])).collect()
    };
    let flat = [0.0, 0.0];
    assert!(matches!(
        refusal(section_blend(&[line(0.0)], G0, flat)),
        BlendRefusal::Sections { count: 1 }
    ));
    assert!(matches!(
        refusal(section_blend(
            &[stations(0.0, 1), stations(1.0, 1)],
            G0,
            flat
        )),
        BlendRefusal::Stations { count: 1 }
    ));
    assert!(matches!(
        refusal(section_blend(&[line(0.0), stations(1.0, 3)], G0, flat)),
        BlendRefusal::Uneven {
            section: 1,
            count: 3,
            expected: 2
        }
    ));
    for (c, ok) in [
        (-0.9, true),
        (-0.900_000_1, false),
        (3.0, true),
        (3.000_000_1, false),
    ] {
        let r = section_blend(&[line(0.0), line(1.0)], G0, [c, 0.0]);
        if ok {
            assert!(r.is_ok(), "crown {c}");
        } else {
            assert!(matches!(refusal(r), BlendRefusal::Crown { end: 0, .. }));
        }
    }
    assert!(matches!(
        refusal(section_blend(&[line(0.0), line(1.0)], G0, [f64::NAN, 0.0])),
        BlendRefusal::Crown { .. }
    ));
    let mut bad = line(1.0);
    bad[1].p = Point3::new(1.0, f64::INFINITY, 0.0);
    assert!(matches!(
        refusal(section_blend(&[line(0.0), bad], G0, flat)),
        BlendRefusal::NotFinite {
            section: 1,
            station: 1
        }
    ));
    // sections that meet at a station
    let mut meet = line(1.0);
    meet[1].p = Point3::new(1.0, 0.0, 0.0);
    assert!(matches!(
        refusal(section_blend(&[line(0.0), meet], G0, flat)),
        BlendRefusal::Meet {
            section: 0,
            station: 1
        }
    ));
    // a G1 end with no direction, but a G0 end ignores the frame
    let g1 = [EndOrder::G1, EndOrder::G0];
    assert!(matches!(
        refusal(section_blend(&[line(0.0), line(1.0)], g1, flat)),
        BlendRefusal::NoDirection { end: 0, station: 0 }
    ));
    // a G3 end whose tangent leaves no room for the change of curvature is the same refusal
    let kinds = [
        BlendError::Refused(BlendRefusal::Sections { count: 0 }),
        BlendError::Refused(BlendRefusal::Stations { count: 0 }),
        BlendError::Refused(BlendRefusal::Uneven {
            section: 0,
            count: 0,
            expected: 0,
        }),
        BlendError::Refused(BlendRefusal::Crown { end: 0, value: 0.0 }),
        BlendError::Refused(BlendRefusal::NotFinite {
            section: 0,
            station: 0,
        }),
        BlendError::Refused(BlendRefusal::NoDirection { end: 0, station: 0 }),
        BlendError::Refused(BlendRefusal::Meet {
            section: 0,
            station: 0,
        }),
        BlendError::Refused(BlendRefusal::Derivative { end: 0, station: 0 }),
        BlendError::Refused(BlendRefusal::NotClosed { section: 0 }),
        BlendError::Refused(BlendRefusal::Held),
        BlendError::Refused(BlendRefusal::Seam { section: 0 }),
        BlendError::Refused(BlendRefusal::Rounded { section: 0 }),
        BlendError::Defect { why: "x" },
    ];
    let mut names: Vec<_> = kinds.iter().map(BlendError::name).collect();
    names.sort_unstable();
    names.dedup();
    assert_eq!(names.len(), kinds.len());
    assert!(kinds.iter().all(|e| !e.to_string().is_empty()));
}

/// The certificate: every section's curve is a rail the surface is proved to pass through,
/// at rounding, and a surface moved off it is bounded above the move.
#[test]
fn the_rail_bound_proves_each_section() {
    let curve = |y: f64, z: f64| -> Vec<SectionFrame> {
        (0..5)
            .map(|j| {
                let x = f64::from(j) / 4.0;
                frame([x, y + 0.3 * fmath::sin(x * 3.0), z + x * x])
            })
            .collect()
    };
    let sections = vec![
        curve(0.0, 0.0),
        curve(1.0, 0.4),
        curve(2.1, -0.2),
        curve(3.0, 0.5),
    ];
    let blend = section_blend(&sections, G0, [0.0, 0.0]).unwrap();
    let tol = Accuracy::new(Length::from_mm(1e-6)).unwrap();
    for i in 0..4 {
        let b = blend
            .rail_bound(i, tol, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        let SpanBound::Bounded(len) = b else {
            panic!("a bound holds")
        };
        assert!(len.mm() < 1e-9, "section {i}: {len:?}");
    }
    assert!(
        blend
            .rail_bound(4, tol, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .is_none()
    );
    assert!(blend.section(4).is_none());
}

/// `S^(i, 0)` at `(u, v)` from `side` along `u`.
fn run_partial(b: &Blended, u: f64, v: f64, i: usize, side: Approach) -> Arr {
    let jet = b.surface.jet::<3>([u, v], [side, Approach::Below]).unwrap();
    jet.get(i, 0).unwrap()
}

/// `n` stations of the circle of radius `r` about z at height `z`, at even angles `TAU s / n`.
fn circle(r: f64, z: f64, n: u32) -> Vec<SectionFrame> {
    (0..n)
        .map(|s| {
            let a = core::f64::consts::TAU * f64::from(s) / f64::from(n);
            frame([r * fmath::cos(a), r * fmath::sin(a), z])
        })
        .collect()
}

fn diff(a: Arr, b: Arr) -> f64 {
    (0..3)
        .map(|k| fmath::powi(a[k] - b[k], 2))
        .sum::<f64>()
        .sqrt()
}

/// The pin's `three_sections_run_through_every_station` (its interior joint): three circles,
/// the middle one smaller, G2 ends. The run's knots repeat at the middle section (one Bezier
/// span per pair of sections, degree `3 + 3 - 1`), the surface runs through every station, and
/// at the middle the two spans agree in the tangent and curvature (the secant and second
/// difference of the stations) but not in the change of curvature: no fourth section to take a
/// third difference over, so the joint is C2, not C3.
#[test]
fn three_sections_join_at_c2_on_bezier_spans() {
    let n = 9;
    let mut sections = vec![
        circle(10.0, 0.0, n),
        circle(8.0, 10.0, n),
        circle(12.0, 20.0, n),
    ];
    for f in &mut sections[0] {
        f.leave = v3([0.0, 0.0, 1.0]);
    }
    for f in &mut sections[2] {
        f.leave = v3([0.0, 0.0, -1.0]);
    }
    let orders = [EndOrder::G2, EndOrder::G2];
    let blend = section_blend(&sections, orders, [0.0, 0.0]).unwrap();
    let u = blend.surface.knot_vector(scx_nurbs_surface::ParamAxis::U);
    assert_eq!(u.degree(), 5);
    let want: Vec<f64> = [vec![0.0; 6], vec![0.5; 5], vec![1.0; 6]].concat();
    assert_eq!(u.knots(), want.as_slice());
    assert_eq!(blend.through, 0.0);
    for (k, section) in sections.iter().enumerate() {
        for (s, f) in section.iter().enumerate() {
            let (uk, vs) = (f64::from(k as u32) / 2.0, f64::from(s as u32) / 8.0);
            let p = [f.p.x, f.p.y, f.p.z];
            assert!(
                diff(at(&blend, uk, vs), p) < 1e-12,
                "section {k} station {s}"
            );
        }
    }
    for s in [0usize, 4, 8] {
        let v = f64::from(s as u32) / 8.0;
        let p = |k: usize| {
            let q = sections[k][s].p;
            [q.x, q.y, q.z]
        };
        let secant = [0, 1, 2].map(|c| p(2)[c] - p(0)[c]);
        let second = [0, 1, 2].map(|c| (p(2)[c] - 2.0 * p(1)[c] + p(0)[c]) * 4.0);
        for side in [Approach::Below, Approach::Above] {
            let d1 = run_partial(&blend, 0.5, v, 1, side);
            let d2 = run_partial(&blend, 0.5, v, 2, side);
            assert!(
                close(d1, secant, 1e-12),
                "station {s}: {d1:?} vs {secant:?}"
            );
            assert!(
                close(d2, second, 1e-11),
                "station {s}: {d2:?} vs {second:?}"
            );
        }
        let below = run_partial(&blend, 0.5, v, 3, Approach::Below);
        let above = run_partial(&blend, 0.5, v, 3, Approach::Above);
        assert!(
            diff(below, above) > 0.05,
            "a C2 joint is not C3: {below:?} vs {above:?}"
        );
    }
}

/// The pin's `four_sections_join_at_c3`: four circles, G3 ends. Every interior section has a
/// fourth to take the third difference over, so both joints are C3, and what they hold are the
/// stations' own differences: the secant, the second difference and (both joints reading the
/// same four sections, forward at the first and backward at the second, #13447) one third
/// difference.
#[test]
fn four_sections_join_at_c3() {
    let n = 9;
    let mut sections: Vec<Vec<SectionFrame>> =
        [(10.0, 0.0), (9.0, 10.0), (8.0, 20.0), (11.0, 30.0)]
            .iter()
            .map(|&(r, z)| circle(r, z, n))
            .collect();
    for f in &mut sections[0] {
        f.leave = v3([0.0, 0.0, 1.0]);
    }
    for f in &mut sections[3] {
        f.leave = v3([0.0, 0.0, -1.0]);
    }
    let blend = section_blend(&sections, [EndOrder::G3, EndOrder::G3], [0.0, 0.0]).unwrap();
    let u = blend.surface.knot_vector(scx_nurbs_surface::ParamAxis::U);
    assert_eq!(u.degree(), 7);
    let h = 1.0 / 3.0;
    for (i, s) in [(1usize, 0usize), (1, 4), (1, 8), (2, 0), (2, 4), (2, 8)] {
        let t = f64::from(i as u32) * h;
        let v = f64::from(s as u32) / 8.0;
        let p = |k: usize| {
            let q = sections[k][s].p;
            [q.x, q.y, q.z]
        };
        let d1 = [0, 1, 2].map(|c| (p(i + 1)[c] - p(i - 1)[c]) / (2.0 * h));
        let d2 = [0, 1, 2].map(|c| (p(i + 1)[c] - 2.0 * p(i)[c] + p(i - 1)[c]) / (h * h));
        let d3 =
            [0, 1, 2].map(|c| (-p(0)[c] + 3.0 * p(1)[c] - 3.0 * p(2)[c] + p(3)[c]) / (h * h * h));
        for side in [Approach::Below, Approach::Above] {
            let got = [1, 2, 3].map(|k| run_partial(&blend, t, v, k, side));
            assert!(
                close(got[0], d1, 1e-12),
                "joint {i} station {s}: {:?} vs {d1:?}",
                got[0]
            );
            assert!(
                close(got[1], d2, 1e-11),
                "joint {i} station {s}: {:?} vs {d2:?}",
                got[1]
            );
            assert!(
                close(got[2], d3, 1e-10),
                "joint {i} station {s}: {:?} vs {d3:?}",
                got[2]
            );
        }
    }
}

/// The pin's `interior_sections_hold_a_cubics_third_derivative`: five sections of the cubic
/// cylinder `(2 v, t, t^3)` at `t = 0, 1/4, .., 1`, G0 ends. A third difference is exact on a
/// cubic (forward at the second section, central at the middle, backward at the fourth: #13447
/// held the backward one's sign wrong), so the surface runs through every station and its
/// change of curvature along the run is `(0, 0, 6)` from both sides of every joint. (The central
/// first difference is not exact on a cubic, so between the sections it is not the cylinder.)
#[test]
fn interior_sections_hold_a_cubics_third_derivative() {
    let point = |t: f64, v: f64| [2.0 * v, t, t * t * t];
    let sections: Vec<Vec<SectionFrame>> = (0..5)
        .map(|i| {
            let t = f64::from(i) / 4.0;
            (0..3)
                .map(|s| frame(point(t, f64::from(s) / 2.0)))
                .collect()
        })
        .collect();
    let blend = section_blend(&sections, G0, [0.0, 0.0]).unwrap();
    for i in 0..=4 {
        for j in 0..=2 {
            let (t, v) = (f64::from(i) / 4.0, f64::from(j) / 2.0);
            let got = at(&blend, t, v);
            assert!(close(got, point(t, v), 1e-12), "({t}, {v}): {got:?}");
        }
    }
    for u in [0.25, 0.5, 0.75] {
        for v in [0.0, 0.5, 1.0] {
            for side in [Approach::Below, Approach::Above] {
                let d3 = run_partial(&blend, u, v, 3, side);
                assert!(close(d3, [0.0, 0.0, 6.0], 1e-9), "({u}, {v}): {d3:?}");
            }
        }
    }
}

/// solidcore's `interior_joints_are_c3_from_four_sections_and_c2_at_three`: with five sections
/// each interior joint agrees from both sides in the run's derivatives up to the third; with
/// three, up to the second.
#[test]
fn interior_joints_are_c3_from_four_sections_and_c2_at_three() {
    let section = |x: f64, y: f64| vec![frame([x, y, 0.0]), frame([x + 0.3, y, 2.0])];
    let five = [(0.0, 0.0), (1.0, 0.5), (2.0, 1.7), (3.0, 1.1), (4.0, 2.4)];
    for (run, order) in [(5u32, 3usize), (3, 2)] {
        let sections: Vec<_> = five
            .iter()
            .take(run as usize)
            .map(|&(x, y)| section(x, y))
            .collect();
        let blend = section_blend(&sections, G0, [0.0, 0.0]).unwrap();
        for i in 1..run - 1 {
            let joint = f64::from(i) / f64::from(run - 1);
            for v in [0.0, 0.4, 1.0] {
                for o in 1..=order {
                    let l = run_partial(&blend, joint, v, o, Approach::Below);
                    let r = run_partial(&blend, joint, v, o, Approach::Above);
                    assert!(
                        close(l, r, 1e-9),
                        "run {run}, joint {joint}, order {o}, v {v}: {l:?} vs {r:?}"
                    );
                }
            }
        }
    }
}

/// A ring of `n` stations of the circle of radius `r` at height `z`, closed (the first again
/// last), each leaving along `leave` and bending by `bend` of its outward radial direction.
fn ring(r: f64, z: f64, n: u32, leave: Arr, bend: f64) -> Vec<SectionFrame> {
    let mut out: Vec<SectionFrame> = circle(r, z, n)
        .into_iter()
        .map(|f| SectionFrame {
            leave: v3(leave),
            bend: v3([f.p.x / r * bend, f.p.y / r * bend, 0.0]),
            ..f
        })
        .collect();
    out.push(out[0]);
    out
}

/// The pin's `bridge_round` between closed chains (#3458): round two rings of radius 15 and 25
/// (the pin's script's rims, G1 and G2 ends with a crown), the closed blend's sides of its
/// seam `v = 0 = 1` are one point and carry the same first and second derivatives along the
/// rings (to rounding) at every `u`, so the face runs on across the seam without a crease; it
/// still passes through every station. The same rings blended open leave and return at
/// different slopes. A section that does not end where it starts is refused by name.
#[test]
fn a_closed_blend_runs_on_across_its_seam() {
    for order in [EndOrder::G0, EndOrder::G1, EndOrder::G2] {
        let sections = [
            ring(15.0, 40.0, 40, [0.0, 0.0, -1.0], -1.0 / 15.0),
            ring(25.0, 0.0, 40, [0.0, 0.0, 1.0], -1.0 / 25.0),
        ];
        let b = section_blend_closed(&sections, [order; 2], [3.0, 2.43]).unwrap();
        for (s, u) in sections.iter().zip([0.0, 1.0]) {
            for (f, k) in s.iter().zip(0u32..) {
                let q = at(&b, u, f64::from(k) / 40.0);
                assert!(
                    close(q, [f.p.x, f.p.y, f.p.z], 1e-12),
                    "{order:?} {u} {k}: {q:?}"
                );
            }
        }
        let crease = |b: &Blended, u: f64| {
            let n = |v: f64| {
                let (su, sv) = (partial::<1>(b, u, v, 1, 0), partial::<1>(b, u, v, 0, 1));
                let c = v3(su).cross(v3(sv));
                c * (1.0 / c.length())
            };
            n(0.0).cross(n(1.0)).length()
        };
        for k in 0..=8 {
            let u = f64::from(k) / 8.0;
            assert_eq!(at(&b, u, 0.0), at(&b, u, 1.0), "{order:?}: opens at {u}");
            for j in 1..=2 {
                let (s, e) = (
                    partial::<2>(&b, u, 0.0, 0, j),
                    partial::<2>(&b, u, 1.0, 0, j),
                );
                assert!(close(s, e, 1e-11), "{order:?} u {u} d{j}: {s:?} vs {e:?}");
            }
            assert!(
                crease(&b, u) < 1e-10,
                "{order:?}: creases {} at {u}",
                crease(&b, u)
            );
        }
        let open = section_blend(&sections, [order; 2], [3.0, 2.43]).unwrap();
        assert!(
            crease(&open, 0.5) > 1e-6,
            "{order:?}: open {}",
            crease(&open, 0.5)
        );
    }
    let mut torn = ring(15.0, 40.0, 40, [0.0, 0.0, -1.0], 0.0);
    torn.pop();
    let whole = ring(25.0, 0.0, 39, [0.0, 0.0, 1.0], 0.0);
    assert_eq!(
        refusal(section_blend_closed(
            &[whole, torn],
            [EndOrder::G1; 2],
            [0.0; 2]
        )),
        BlendRefusal::NotClosed { section: 1 }
    );
}

/// Two squares of five stations, the last the first again, at heights 0 and 1, each leaving
/// towards the other and bending outwards.
fn squares() -> [Vec<SectionFrame>; 2] {
    [(0.0, 1.0), (1.0, -1.0)].map(|(z, up)| {
        [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]]
            .map(|[x, y]| SectionFrame {
                leave: v3([0.0, 0.0, up]),
                bend: v3([x, y, 0.0]),
                bend_change: v3([x, y, 0.0]),
                ..frame([x, y, z])
            })
            .to_vec()
    })
}

/// [`squares`] held at the stations `held` of `at`, with one slope in each section at all but
/// the last, and `last` there.
fn held_squares(
    sections: &[Vec<SectionFrame>],
    order: EndOrder,
    at: &[f64],
    held: &[usize],
    last: [Arr; 2],
    ring: bool,
) -> Result<Blended, BlendError> {
    let slopes = last.map(|d| {
        let mut out = vec![v3([0.0, 6.0, 0.0]); held.len()];
        if let Some(end) = out.last_mut() {
            *end = v3(d);
        }
        out
    });
    let along = HeldStations {
        at,
        held,
        slopes: &slopes,
        ring,
    };
    section_blend_held(sections, [order; 2], [0.0; 2], along)
}

const QUARTERS: [f64; 5] = [0.0, 0.25, 0.5, 0.75, 1.0];
const UP: [Arr; 2] = [[0.0, 6.0, 0.0]; 2];

/// Held stations that are no stations of the sections, or do not rise, or whose stretches are
/// uneven, are refused by name, whatever number is given; what is wrong with the sections
/// themselves keeps its own name.
#[test]
fn held_stations_that_do_not_describe_the_sections_are_refused() {
    let s = squares();
    let make = |at: &[f64], held: &[usize], ring| held_squares(&s, G0[0], at, held, UP, ring);
    for ring in [false, true] {
        for held in [&[0, 4][..], &[0, 2, 4], &[0, 1, 2, 3, 4]] {
            assert!(make(&QUARTERS, held, ring).is_ok(), "{held:?}");
        }
        for held in [
            &[][..],
            &[0],
            &[4],
            &[1, 4],
            &[0, 3],
            &[0, 5],
            &[0, usize::MAX],
            &[0, usize::MAX, 4],
            &[0, 3, 2, 4],
            &[0, 2, 2, 4],
            &[0, 4, 4],
            &[4, 0],
        ] {
            let got = refusal(make(&QUARTERS, held, ring));
            assert_eq!(got, BlendRefusal::Held, "{held:?}");
        }
        for at in [
            &[][..],
            &[0.0, 0.25, 0.5, 1.0],
            &[0.1, 0.25, 0.5, 0.75, 1.0],
            &[0.0, 0.25, 0.5, 0.75, 1.1],
            &[0.0, 0.5, 0.25, 0.75, 1.0],
            &[0.0, 0.25, 0.25, 0.75, 1.0],
            &[0.0, 0.25, f64::NAN, 0.75, 1.0],
            // even from no held station to the next
            &[0.0, 0.25, 0.5 + 1e-6, 0.75, 1.0],
            &[0.0, 0.2, 0.4, 0.7, 1.0],
        ] {
            let got = refusal(make(at, &[0, 4], ring));
            assert_eq!(got, BlendRefusal::Held, "{at:?}");
        }
        // each stretch even by itself, and even to rounding
        assert!(make(&[0.0, 0.2, 0.4, 0.7, 1.0], &[0, 2, 4], ring).is_ok());
        let near = [0.0, 0.25 + 1e-16, 0.5 - 1e-16, 0.75 + 2e-16, 1.0];
        assert!(make(&near, &[0, 4], ring).is_ok());
    }
    let wrong = |slopes: &[Vec<Vec3>]| {
        let along = HeldStations {
            at: &QUARTERS,
            held: &[0, 4],
            slopes,
            ring: false,
        };
        refusal(section_blend_held(&s, G0, [0.0; 2], along))
    };
    let d = v3(UP[0]);
    for slopes in [
        vec![],
        vec![vec![d; 2]],
        vec![vec![d; 2], vec![d; 3]],
        vec![vec![d; 2], vec![d, v3([0.0, f64::INFINITY, 0.0])]],
    ] {
        assert_eq!(wrong(&slopes), BlendRefusal::Held);
    }
    // there and back is no ring
    let two = s.clone().map(|s| vec![s[0], s[4]]);
    let back = held_squares(&two, G0[0], &[0.0, 1.0], &[0, 1], UP, true);
    assert_eq!(refusal(back), BlendRefusal::Held);

    let mut uneven = s.clone();
    uneven[1].pop();
    let got = refusal(held_squares(&uneven, G0[0], &QUARTERS, &[0, 4], UP, true));
    let want = BlendRefusal::Uneven {
        section: 1,
        count: 4,
        expected: 5,
    };
    assert_eq!(got, want);
    let got = refusal(held_squares(&s[..1], G0[0], &QUARTERS, &[0, 4], UP, true));
    assert_eq!(got, BlendRefusal::Sections { count: 1 });
}

/// A ring between held stations runs on across its seam, in place and in both first
/// derivatives, under every order; one whose slope, or what an end's order holds, differs on
/// the two sides of the seam is refused by name and not returned with a crease. What the order
/// does not hold is not asked about, nor is the seam of an open run.
#[test]
fn a_held_ring_runs_on_across_its_seam_or_is_refused() {
    let orders = [EndOrder::G0, EndOrder::G1, EndOrder::G2, EndOrder::G3];
    let make = |s: &[Vec<SectionFrame>], order, last, ring| {
        held_squares(s, order, &QUARTERS, &[0, 2, 4], last, ring)
    };
    let s = squares();
    for order in orders {
        let whole = make(&s, order, UP, true).unwrap();
        for k in 0..=8 {
            let u = f64::from(k) / 8.0;
            assert_eq!(at(&whole, u, 0.0), at(&whole, u, 1.0), "{order:?} {u}");
            for (i, j) in [(1, 0), (0, 1)] {
                let side = |v| partial::<1>(&whole, u, v, i, j);
                assert!(close(side(0.0), side(1.0), 1e-10), "{order:?} {u} {i}{j}");
            }
        }
        // by rounding, and a longer `leave`: the same surface, to rounding
        let mut near = s.clone();
        near[0][4].leave *= 3.0;
        let b = make(&near, order, [[0.0, 6.0 + 1e-15, 0.0], UP[1]], true).unwrap();
        assert_eq!(b.surface, whole.surface, "{order:?}");

        // the slope turns by 90 degrees, or stands for another speed, in either section
        for other in [[6.0, 0.0, 0.0], [0.0, 6.000_001, 0.0], [0.0, -6.0, 0.0]] {
            for section in 0..2 {
                let mut last = UP;
                last[section] = other;
                let got = refusal(make(&s, order, last, true));
                assert_eq!(got, BlendRefusal::Seam { section }, "{order:?} {other:?}");
                assert!(make(&s, order, last, false).is_ok(), "{order:?} {other:?}");
            }
        }
        // what an end holds, each from the order that holds it
        for (least, set) in [
            (
                2,
                (|f| f.leave = v3([0.0, 1e-3, f.leave.z])) as fn(&mut SectionFrame),
            ),
            (3, |f| f.bend = v3([1.0, 1e-3, 0.0])),
            (4, |f| f.bend_change = v3([1.0, 1e-3, 0.0])),
        ] {
            for section in 0..2 {
                for station in [0, 4] {
                    let mut turned = s.clone();
                    set(&mut turned[section][station]);
                    let got = make(&turned, order, UP, true);
                    if order.conditions() < least {
                        assert!(got.is_ok(), "{order:?} {least}");
                    } else {
                        assert_eq!(refusal(got), BlendRefusal::Seam { section }, "{order:?}");
                    }
                    assert!(make(&turned, order, UP, false).is_ok(), "{order:?} {least}");
                }
            }
        }
    }
}

/// [`squares`] moved by `by`, every station held at `at` with the slope of its own corner, and
/// where `back` is set run the other way round.
fn square_ring(
    sections: [Vec<SectionFrame>; 2],
    order: EndOrder,
    by: Arr,
    at: [f64; 5],
    back: bool,
) -> Result<Blended, BlendError> {
    let mut sections = sections.map(|s| {
        s.into_iter()
            .map(|f| SectionFrame {
                p: f.p + v3(by),
                ..f
            })
            .collect::<Vec<_>>()
    });
    let mut at = at;
    let mut slopes = [
        [0.0, 6.0, 0.0],
        [-6.0, 0.0, 0.0],
        [0.0, -6.0, 0.0],
        [6.0, 0.0, 0.0],
        [0.0, 6.0, 0.0],
    ]
    .map(v3)
    .to_vec();
    if back {
        for s in &mut sections {
            s.reverse();
        }
        for d in &mut slopes {
            *d = -*d;
        }
        slopes.reverse();
        at.reverse();
        at = at.map(|t| 1.0 - t);
    }
    let along = HeldStations {
        at: &at,
        held: &[0, 1, 2, 3, 4],
        slopes: &[slopes.clone(), slopes],
        ring: true,
    };
    section_blend_held(&sections, [order; 2], [0.0; 2], along)
}

/// Far from the origin a short stretch's tangent handle is rounded away, though the slopes asked
/// for agree: such a ring turned by 45 degrees at its seam. It is refused by name, either way
/// round; near the origin, and with stretches long enough, both sides have the slope asked for.
#[test]
fn a_slope_lost_in_rounding_is_refused() {
    let short = [0.0, 1e-13, 0.5, 0.75, 1.0];
    // one bend all round: one that turned within the short stretch would be another matter
    let straight = || {
        squares().map(|s| {
            s.into_iter()
                .map(|f| SectionFrame {
                    bend: v3([0.0; 3]),
                    bend_change: v3([0.0; 3]),
                    ..f
                })
                .collect::<Vec<_>>()
        })
    };
    let far = [0.0, 10_000.0, 0.0];
    for order in [EndOrder::G0, EndOrder::G1, EndOrder::G2, EndOrder::G3] {
        for back in [false, true] {
            let make = |by, at| square_ring(straight(), order, by, at, back);
            let got = refusal(make(far, short));
            assert_eq!(
                got,
                BlendRefusal::Rounded { section: 0 },
                "{order:?} {back}"
            );
            for (by, at) in [([0.0; 3], short), (far, QUARTERS), ([0.0; 3], QUARTERS)] {
                let b = make(by, at).unwrap();
                let want = [0.0, if back { -6.0 } else { 6.0 }, 0.0];
                for v in [0.0, 1.0] {
                    for k in 0..=4 {
                        let got = partial::<1>(&b, f64::from(k) / 4.0, v, 0, 1);
                        assert!(
                            close(got, want, 1e-6),
                            "{order:?} {back} {by:?} {v}: {got:?}"
                        );
                    }
                }
            }
        }
    }
}

/// What an end's order holds can be lost alike, and is asked for only there: a bend that carries a
/// row of control points far off, where the seam's handle is rounded away though each section
/// keeps its own; and a direction between sections nearer to each other than their coordinates
/// can tell.
#[test]
fn what_an_end_holds_lost_in_rounding_is_refused() {
    let bent = || {
        squares().map(|s| {
            s.into_iter()
                .map(|f| SectionFrame {
                    bend: v3([0.0, 2e7, 0.0]),
                    ..f
                })
                .collect::<Vec<_>>()
        })
    };
    let short = [0.0, 1e-9, 0.5, 0.75, 1.0];
    for (order, held) in [
        (EndOrder::G0, false),
        (EndOrder::G1, false),
        (EndOrder::G2, true),
    ] {
        let got = square_ring(bent(), order, [0.0; 3], short, false);
        if held {
            assert!(matches!(refusal(got), BlendRefusal::Rounded { .. }));
        } else {
            assert!(got.is_ok(), "{order:?}");
        }
        assert!(square_ring(bent(), order, [0.0; 3], QUARTERS, false).is_ok());
    }

    let near = |gap: f64| {
        let [low, high] = squares();
        let high = (high.into_iter())
            .map(|f| SectionFrame {
                p: Point3::new(f.p.x, f.p.y, gap),
                ..f
            })
            .collect();
        [low, high]
    };
    let up = [0.0, 0.0, 10_000.0];
    for order in [EndOrder::G1, EndOrder::G2] {
        let make = |gap, by| square_ring(near(gap), order, by, QUARTERS, false);
        assert!(matches!(
            refusal(make(4e-12, up)),
            BlendRefusal::Rounded { .. }
        ));
        assert!(make(1e-3, up).is_ok(), "{order:?}");
    }
    for (order, by) in [(EndOrder::G0, up), (EndOrder::G1, [0.0; 3])] {
        assert!(square_ring(near(4e-12), order, by, QUARTERS, false).is_ok());
    }
}

/// The seam of a ring whose second section is the first turned by nearly half a turn: between them
/// the two rows' slopes all but cancel, and what rounding leaves each row, little beside its own
/// slope, turned the blend's by 45 degrees. Refused by name either way round. So is the same away
/// from the origin by its own size alone, where the corner was 0.15 degrees; with the seam at the
/// origin, or with quarters, the blend's slope is one on both sides.
#[test]
fn a_seam_lost_where_the_slopes_cancel_is_refused() {
    let e = 1e-6;
    let turned = |[x, y]: [f64; 2]| [(e - 1.0) * x + e * y, -e * x + (e - 1.0) * y];
    let corners = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
    let ways = [[0.0, 6.0], [-6.0, 0.0], [0.0, -6.0], [6.0, 0.0], [0.0, 6.0]];
    let make = |by: [f64; 2], at: [f64; 5], back: bool| {
        let (mut at, mut sections, mut slopes) = (at, [vec![], vec![]], [vec![], vec![]]);
        for (c, d) in corners.into_iter().zip(ways) {
            let (m, n) = (turned(c), turned(d));
            let p = [100.0 * c[0] + by[0], 100.0 * c[1] + by[1], 0.0];
            sections[0].push(frame(p));
            let p = [
                100.0 * m[0] + (100.0 * (2.0 - e) + by[0]),
                100.0 * m[1] + (100.0 * e + by[1]),
                1.0,
            ];
            sections[1].push(frame(p));
            slopes[0].push(v3([100.0 * d[0], 100.0 * d[1], 0.0]));
            slopes[1].push(v3([100.0 * n[0], 100.0 * n[1], 0.0]));
        }
        // the two rows' seams are one point, so the seam runs along z
        let seam = sections[0][0].p;
        for k in [0, 4] {
            sections[1][k].p = Point3::new(seam.x, seam.y, 1.0);
        }
        if back {
            for (s, d) in sections.iter_mut().zip(&mut slopes) {
                s.reverse();
                d.reverse();
                for d in d {
                    *d = -*d;
                }
            }
            at.reverse();
            at = at.map(|t| 1.0 - t);
        }
        let along = HeldStations {
            at: &at,
            held: &[0, 1, 2, 3, 4],
            slopes: &slopes,
            ring: true,
        };
        section_blend_held(&sections, G0, [0.0; 2], along)
    };
    let short = [0.0, 2e-9, 0.5, 0.75, 1.0];
    for by in [[0.0, 10_000.0], [0.0, 0.0]] {
        for back in [false, true] {
            let got = refusal(make(by, short, back));
            assert!(matches!(got, BlendRefusal::Rounded { .. }), "{by:?} {back}");
        }
    }
    for (by, at, back) in [
        ([-100.0, 0.0], short, false),
        ([-100.0, 0.0], QUARTERS, false),
        ([0.0, 0.0], QUARTERS, false),
        ([0.0, 0.0], QUARTERS, true),
        ([0.0, 10_000.0], QUARTERS, false),
        ([0.0, 10_000.0], QUARTERS, true),
    ] {
        let b = make(by, at, back).unwrap();
        for k in 0..=16 {
            let u = f64::from(k) / 16.0;
            let [out, into] = [0.0, 1.0].map(|v| v3(partial::<1>(&b, u, v, 0, 1)));
            let apart = (out - into).length();
            assert!(apart <= 2e-5 * out.length(), "{by:?} {back} {u}: {apart}");
        }
    }
}

/// The two slopes at a seam as curves, each at its own limit: apart by more than 1e-5 of the slope
/// at a place inside alone, by less everywhere, at a slope that vanishes, and with numbers whose
/// squares are none.
#[test]
fn two_slopes_are_compared_along_the_whole_seam() {
    let line = |a: f64, h: f64| vec![[1.0 * a, h * a, 0.0], [-1.0 * a, h * a, 0.0]];
    for a in [1.0, 1e-200, 1e200] {
        // at the middle the slope is `h` of that at the ends
        for (h, off, one) in [
            (1e-3, 0.9e-8, true),
            (1e-3, 1.1e-8, false),
            (1.0, 0.9e-5, true),
            (1.0, 1.5e-5, false),
            (0.0, 0.0, false),
        ] {
            let other = line(a, h)
                .iter()
                .map(|q| add(*q, [0.0, 0.0, off * a]))
                .collect();
            let got = super::runs_on(line(a, h), other);
            assert_eq!(got.is_ok(), one, "{a} {h} {off}: {got:?}");
        }
    }
    let bad = vec![[f64::INFINITY, 0.0, 0.0]; 2];
    assert!(super::runs_on(bad.clone(), bad).is_err());
    assert!(super::runs_on(vec![[0.0; 3]; 2], vec![[0.0; 3]; 2]).is_err());
}

fn add(a: Arr, b: Arr) -> Arr {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// [`squares`] `gap` apart and `by` from the origin, `bend` times their bend and its change.
fn bent_squares(bend: f64, gap: f64, by: f64, order: EndOrder) -> Result<Blended, BlendError> {
    let [low, high] = squares();
    let bent = |s: Vec<SectionFrame>, z: f64| {
        s.into_iter()
            .map(|f| SectionFrame {
                p: Point3::new(f.p.x, f.p.y, z),
                bend: f.bend * bend,
                bend_change: f.bend_change * bend,
                ..f
            })
            .collect::<Vec<_>>()
    };
    let sections = [bent(low, 0.0), bent(high, gap)];
    square_ring(sections, order, [by, 0.0, 0.0], QUARTERS, false)
}

/// A bend that an end holds is asked for by itself, however little it turns the blend over its
/// first handle: between sections 4e-5 apart 10,000 from the origin one of 0.05 was stored as none.
#[test]
fn a_bend_lost_in_rounding_is_refused() {
    let make = |gap: f64, by: f64| bent_squares(0.05, gap, by, EndOrder::G2);
    for gap in [4e-5, 1e-4] {
        let got = refusal(make(gap, 10_000.0));
        assert!(matches!(got, BlendRefusal::Rounded { .. }), "{gap}");
    }
    for (gap, by) in [(0.5, 10_000.0), (0.5, 0.0), (0.01, 0.0)] {
        let b = make(gap, by).unwrap();
        for v in [0.0, 0.25, 0.5] {
            let (d1, d2) = (
                partial::<2>(&b, 0.0, v, 1, 0),
                partial::<2>(&b, 0.0, v, 2, 0),
            );
            let bend = v3(d2).length() / v3(d1).length().powi(2);
            assert!((bend - 0.05).abs() < 1e-6, "{gap} {by} {v}: {bend}");
        }
    }
}

/// A bend that is only the rounding of a straight wall asks for nothing a stored number could keep:
/// such ends build, near the origin and far from it. So does one that turns the blend by less than
/// 1e-7 over its tangent handle, though it is lost; one some twenty times that is refused.
#[test]
fn a_bend_that_is_only_rounding_is_none() {
    for order in [EndOrder::G2, EndOrder::G3] {
        for bend in [0.0, 1e-31, 1e-14, -1e-14] {
            for (gap, by) in [(5.0, 0.0), (0.05, 0.0), (5.0, 10_000.0), (0.05, 10_000.0)] {
                let got = bent_squares(bend, gap, by, order);
                assert!(got.is_ok(), "{order:?} {bend} {gap} {by}: {got:?}");
            }
        }
    }
    // a handle of 3.3e-5
    let far = |bend: f64| bent_squares(bend, 1e-4, 10_000.0, EndOrder::G2);
    assert!(far(1e-3).is_ok());
    assert!(matches!(refusal(far(0.07)), BlendRefusal::Rounded { .. }));
}
