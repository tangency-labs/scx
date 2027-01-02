// Written for solidcorex. Apache-2.0.
//! A loft's square ends ([`LoftEnd::Square`]), judged against the rule written in the
//! loft's module docs: each control point leaves its section along the plane's normal with
//! the derivative `weight L / dv`, `L` the mean over the row of `|Q - P|`, `Q` the point's
//! neighbour on the next section and `dv` the chord-length parameter step. So every point
//! leaves at the section's one speed, the wall is smooth across the section's knots, a
//! rational row leaves along the normal at every `u`, the parameters are the chord lengths,
//! and a weight that would overflow the derivative never gives a body.
//!
//! Ported from the pin's sweep `tests/skin_ends.rs` (research 81 §31), whose rule took each
//! point's own `|Q - P|` and creased a curved wall at its knots; every expected value is the
//! closed form of the rule here.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_make::loft::{
    DraftMiss, End, Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal, LoftRules, Section, loft,
};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_planar::Segment;
use scx_surface::Surface;

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The square of half-side `h` about `(cx, cy)`, counter-clockwise.
fn square(h: f64, cx: f64, cy: f64) -> Vec<Segment> {
    let p = [
        Point2::new(cx - h, cy - h),
        Point2::new(cx + h, cy - h),
        Point2::new(cx + h, cy + h),
        Point2::new(cx - h, cy + h),
    ];
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
}

fn run(
    sections: &[Section],
    weight: f64,
) -> Result<scx_make::Made<LoftFaces>, scx_make::MakeError> {
    let end = LoftEnd::Square { weight, order: 1 };
    loft(
        sections,
        &Loft::new(LoftRules::as_saved()).with_ends(end, end),
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not a NURBS wall: {other:?}"),
    }
}

/// A wall's piece of the skin; `None` for a wall that is flat, so its plane (WR-782).
fn skin_of(body: &Brep, f: FaceId) -> Option<NurbsSurface<3>> {
    match body.face(f).unwrap().surface() {
        Surface::Plane(_) => None,
        _ => Some(nurbs_of(body, f)),
    }
}

/// The side to evaluate from at `x` in `[lo, hi]`: from inside the domain.
fn side(x: f64, lo: f64, hi: f64) -> Approach {
    if x >= hi || (x > lo && x - lo > hi - x) {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The point and the derivative along `v` of `s` at `(u, v)`.
fn point_and_sv(s: &NurbsSurface<3>, u: f64, v: f64) -> (Vec3, Vec3) {
    let d = s.domain();
    let sides = [side(u, d.x_min(), d.x_max()), side(v, d.y_min(), d.y_max())];
    let j = s.jet::<1>([u, v], sides).unwrap();
    (
        Vec3::from_array(j.get(0, 0).unwrap()),
        Vec3::from_array(j.get(0, 1).unwrap()),
    )
}

fn assert_along_z(sv: Vec3, what: &str) {
    let sideways = (sv.x * sv.x + sv.y * sv.y).sqrt();
    assert!(sv.z > 0.0, "{what}: {sv:?} does not go up");
    assert!(
        sideways <= 1e-9 * sv.z,
        "{what}: {sv:?} is not along the normal"
    );
}

#[test]
fn every_point_takes_the_section_s_one_length() {
    // Two squares whose corners are different distances apart: the speed leaving each corner
    // is the weight times the mean of the corners' chords (over the parameter range, 1 step).
    let sections = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(10.0), square(10.0, 5.0, 0.0)),
    ];
    for w in [0.5, 1.0, 2.0] {
        let m = run(&sections, w).unwrap();
        assert_eq!(m.faces.walls.len(), 4);
        let mut chords = Vec::new();
        let mut speeds = Vec::new();
        // The wall from x = -5 to x = -5 is flat, so its plane (WR-782); the others bend.
        for &f in &m.faces.walls {
            let Some(s) = skin_of(&m.body, f) else {
                continue;
            };
            let d = s.domain();
            let (v0, v1) = (d.y_min(), d.y_max());
            for u in [d.x_min(), d.x_max()] {
                let (p, sv) = point_and_sv(&s, u, v0);
                let (q, _) = point_and_sv(&s, u, v1);
                assert_along_z(sv, "start");
                chords.push((q - p).length());
                speeds.push(sv.length() * (v1 - v0));
            }
        }
        // The corners are not all alike (chords 125^0.5 and 15), so the check tells one
        // shared length from a per-point one. Each corner is read on both walls it bounds.
        let (lo, hi) = chords
            .iter()
            .fold((f64::INFINITY, 0.0_f64), |(a, b), &c| (a.min(c), b.max(c)));
        assert!(hi - lo > 1.0, "{chords:?}");
        // the mean over the four corners (the closed row's first point again at its end counts
        // once)
        let want = w * (2.0 * 125.0_f64.sqrt() + 2.0 * 15.0) / 4.0;
        for s in speeds {
            assert!((s - want).abs() <= 1e-9 * want, "w {w}: {s} vs {want}");
        }
    }
}

#[test]
fn given_parameters_set_the_speed() {
    // Like circles at heights 0, 2 and 8 (curved walls: like squares' would be flat, so
    // planes, WR-782): every column's chords are 2 and 6, so the
    // chord-length parameters are 0, 1/4, 1 of the range, and the start speed is the weight
    // times 2 over a quarter of the range.
    let sections = [
        Section::new(level(0.0), circle(3.0)),
        Section::new(level(2.0), circle(3.0)),
        Section::new(level(8.0), circle(3.0)),
    ];
    for w in [1.0, 3.0] {
        let m = run(&sections, w).unwrap();
        for &f in &m.faces.walls {
            let s = nurbs_of(&m.body, f);
            let d = s.domain();
            let range = d.y_max() - d.y_min();
            for u in [d.x_min(), d.mid().x, d.x_max()] {
                let (_, sv) = point_and_sv(&s, u, d.y_min());
                assert_along_z(sv, "start");
                let want = w * 2.0 / 0.25;
                assert!(
                    (sv.length() * range - want).abs() <= 1e-9 * want,
                    "w {w}: {} vs {want}",
                    sv.length() * range
                );
                // And it leaves the last section at the weight times 6 over three quarters.
                let (_, se) = point_and_sv(&s, u, d.y_max());
                assert_along_z(se, "end");
                let want = w * 6.0 / 0.75;
                assert!(
                    (se.length() * range - want).abs() <= 1e-9 * want,
                    "w {w}: {} vs {want}",
                    se.length() * range
                );
            }
        }
    }
}

#[test]
fn rational_sections_leave_along_the_direction_everywhere() {
    // Circles are rational rows: held on the rows' weights, the boundary derivative is
    // along the normal at every u, not only at the control points.
    let sections = [
        Section::new(level(0.0), circle(2.0)),
        Section::new(level(3.0), circle(2.0)),
        Section::new(level(7.0), circle(3.0)),
    ];
    let m = run(&sections, 1.0).unwrap();
    for &f in &m.faces.walls {
        let s = nurbs_of(&m.body, f);
        assert!(s.weights().is_some(), "the circle rows are rational");
        let d = s.domain();
        for k in 0..=40 {
            let u = d.x_min() + (d.x_max() - d.x_min()) * f64::from(k) / 40.0;
            let (_, sv) = point_and_sv(&s, u, d.y_min());
            assert_along_z(sv, &format!("start at u {u}"));
            let (_, se) = point_and_sv(&s, u, d.y_max());
            assert_along_z(se, &format!("end at u {u}"));
        }
    }
}

/// A square start between circles of different radii, coaxial and with the end on a tilted
/// plane, turns its normal by nothing across the wall's interior knots: each
/// point leaves at the section's one speed (each point's own `|Q - P|` turned it by up to
/// 6e-3 between the rims).
#[test]
fn a_square_start_s_wall_is_smooth_across_its_knots() {
    let tilted = Frame::new(
        Point3::new(-6.282, 0.0, 37.709),
        Vec3::new(-0.342_020_143_325_668_7, 0.0, 0.939_692_620_785_908_4),
        Vec3::new(0.939_692_620_785_908_4, 0.0, 0.342_020_143_325_668_7),
    )
    .unwrap();
    let cases = [
        [
            Section::new(level(0.0), circle(5.0)),
            Section::new(level(7.0), circle(3.0)),
        ],
        [
            Section::new(level(5.8), circle(17.0)),
            Section::new(tilted, circle(11.0)),
        ],
    ];
    for sections in cases {
        let m = loft(
            &sections,
            &Loft::new(LoftRules::as_saved()).with_ends(square_of(1.0, 1), LoftEnd::Free),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        let mut read = 0;
        for &f in &m.faces.walls {
            let s = nurbs_of(&m.body, f);
            let d = s.domain();
            let normal = |u: f64, v: f64, from: Approach| {
                let j = s.jet::<1>([u, v], [from, Approach::Above]).unwrap();
                let su = Vec3::from_array(j.get(1, 0).unwrap());
                let sv = Vec3::from_array(j.get(0, 1).unwrap());
                let n = su.cross(sv);
                n * (1.0 / n.length())
            };
            let mut inside: Vec<f64> = s
                .knots(scx_nurbs_surface::ParamAxis::U)
                .iter()
                .copied()
                .filter(|&u| u > d.x_min() && u < d.x_max())
                .collect();
            inside.dedup();
            for u in inside {
                for i in 1..10 {
                    let v = d.y_min() + (d.y_max() - d.y_min()) * f64::from(i) / 10.0;
                    let turn = normal(u, v, Approach::Below)
                        .cross(normal(u, v, Approach::Above))
                        .length();
                    // rounding of unit normals
                    assert!(
                        turn <= 1e3 * f64::EPSILON,
                        "u {u} v {v}: the normal turns by {turn:e}"
                    );
                    read += 1;
                }
            }
        }
        assert!(read > 0);
    }
}

/// A square start's speed is one length for the section whatever its seam: the same circles,
/// the second off the first's axis, seamed a quarter, a half and three quarters round leave at
/// the same speed, the mean of the distinct points' chords over the step (counting the seam's
/// point twice made it depend on where the seam is). Seams a quarter apart put the rows'
/// control points on the same places.
#[test]
fn a_square_start_s_length_does_not_depend_on_the_seam() {
    let seamed = |cx: f64, r: f64, a: f64| {
        let (s, c) = scx_num::fmath::sin_cos(a);
        vec![
            Segment::circle_seamed_at(
                Point2::new(cx, 0.0),
                r,
                Point2::new(cx + r * c, r * s),
                Sense::Forward,
            )
            .unwrap(),
        ]
    };
    let speed = |a: f64| {
        let sections = [
            Section::new(level(0.0), seamed(0.0, 5.0, a)),
            Section::new(level(7.0), seamed(2.0, 3.0, a)),
        ];
        let m = loft(
            &sections,
            &Loft::new(LoftRules::as_saved()).with_ends(square_of(1.0, 1), LoftEnd::Free),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        let s = nurbs_of(&m.body, m.faces.walls[0]);
        let d = s.domain();
        let (_, sv) = point_and_sv(&s, d.mid().x, d.y_min());
        sv.length() * (d.y_max() - d.y_min())
    };
    let first = speed(0.0);
    for a in [0.5, 1.0, 1.5].map(|k| k * core::f64::consts::PI) {
        let other = speed(a);
        assert!(
            (other - first).abs() <= 1e3 * f64::EPSILON * first,
            "seam {a}: {other} vs {first}"
        );
    }
}

#[test]
fn an_overflowing_end_is_refused_not_made() {
    // A finite weight whose derivative overflows (f64::MAX times a chord of 5 over the step)
    // gives no body, refused by name as the end's weight (research 81 §31, §39), from the
    // first end that overflows.
    let sections = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(5.0), square(5.0, 0.0, 0.0)),
    ];
    let weight = |e: scx_make::MakeError| match e {
        scx_make::MakeError::Loft(LoftError::Refused(LoftRefusal::Weight { end, value })) => {
            (end, value)
        }
        other => panic!("{other:?}"),
    };
    for w in [f64::MAX, f64::MAX / 4.0] {
        assert_eq!(
            weight(run(&sections, w).unwrap_err()),
            (End::Start, w),
            "w {w}"
        );
        let only_end = loft(
            &sections,
            &Loft::new(LoftRules::as_saved()).with_ends(
                LoftEnd::Free,
                LoftEnd::Square {
                    weight: w,
                    order: 1,
                },
            ),
            &mut PlainCx::new().cx(&Document::default()),
        );
        assert_eq!(weight(only_end.unwrap_err()), (End::End, w), "w {w}");
    }
}

/// A square end of `order` with `weight`.
fn square_of(weight: f64, order: usize) -> LoftEnd {
    LoftEnd::Square { weight, order }
}

/// The derivatives along `v` of `s` at `(u, v)`, to the third.
fn across(s: &NurbsSurface<3>, u: f64, v: f64) -> [Vec3; 4] {
    let d = s.domain();
    let sides = [side(u, d.x_min(), d.x_max()), side(v, d.y_min(), d.y_max())];
    let j = s.jet::<3>([u, v], sides).unwrap();
    [0, 1, 2, 3].map(|k| Vec3::from_array(j.get(0, k).unwrap()))
}

// The pin's `skin_ends::higher_orders_leave_on_the_prism` (#27501): circles (rational rows) at
// z = 0, 3 and 7, the last larger; the start fixes two derivatives, the end three. Along the
// whole of both end sections the skin leaves along z with no bend across the section (G2 with
// the prism, the extrusion of the section along z), and at the end with no change of that
// bend either (G3). The skin is quartic across the sections (degree order + 1).
#[test]
fn higher_orders_leave_on_the_prism() {
    let sections = [
        Section::new(level(0.0), circle(2.0)),
        Section::new(level(3.0), circle(2.0)),
        Section::new(level(7.0), circle(3.0)),
    ];
    let m = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()).with_ends(square_of(0.7, 2), square_of(1.2, 3)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert!(!m.faces.walls.is_empty());
    for &f in &m.faces.walls {
        let s = nurbs_of(&m.body, f);
        assert!(s.weights().is_some(), "the circle rows are rational");
        assert_eq!(s.degree(scx_nurbs_surface::ParamAxis::V), 4);
        let d = s.domain();
        for k in 0..=8 {
            let u = d.x_min() + (d.x_max() - d.x_min()) * f64::from(k) / 8.0;
            let [_, d1, d2, _] = across(&s, u, d.y_min());
            assert_along_z(d1, &format!("start at u {u}"));
            assert!(d2.length() <= 1e-9 * d1.length(), "start {u}: {d2:?}");
            // (the third is free at the start: two derivatives fixed)
            let [_, d1, d2, d3] = across(&s, u, d.y_max());
            assert_along_z(d1, &format!("end at u {u}"));
            assert!(d2.length() <= 1e-9 * d1.length(), "end {u}: {d2:?}");
            assert!(d3.length() <= 1e-9 * d1.length(), "end {u}: {d3:?}");
        }
    }
}

// The pin's `skin_ends::a_second_order_end_keeps_the_tangent_s_length` (#27501): squares 4
// apart and 3 aside (every corner's chord 5); the start fixes two derivatives with weight 0.9,
// the end one with weight 1.8. The first derivative is the weight times the corner's speed (its
// chord over the parameter range) along z at both ends, as with a tangent alone; the second
// vanishes at the start.
#[test]
fn a_second_order_end_keeps_the_tangent_s_length() {
    let sections = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(4.0), square(5.0, 3.0, 0.0)),
    ];
    let m = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()).with_ends(square_of(0.9, 2), square_of(1.8, 1)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let mut bent = 0;
    for &f in &m.faces.walls {
        // The walls along x are flat, so planes (WR-782).
        let Some(s) = skin_of(&m.body, f) else {
            continue;
        };
        bent += 1;
        assert_eq!(s.degree(scx_nurbs_surface::ParamAxis::V), 3);
        let d = s.domain();
        let range = d.y_max() - d.y_min();
        for u in [d.x_min(), d.mid().x, d.x_max()] {
            let [_, d1, d2, _] = across(&s, u, d.y_min());
            assert_along_z(d1, "start");
            assert!((d1.length() * range - 0.9 * 5.0).abs() < 1e-9, "{d1:?}");
            assert!(d2.length() * range * range < 1e-9, "{d2:?}");
            let [_, d1, _, _] = across(&s, u, d.y_max());
            assert_along_z(d1, "end");
            assert!((d1.length() * range - 1.8 * 5.0).abs() < 1e-9, "{d1:?}");
        }
    }
    assert_eq!(bent, 2);
}

// The pin's `skin_ends::an_order_outside_one_to_three_is_refused` and ops
// `a_loft_s_hostile_ends_are_refused` (#27501): an order outside 1 to 3 is refused by name at
// either end, before any skin.
#[test]
fn an_order_outside_one_to_three_is_refused() {
    let sections = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(5.0), square(5.0, 0.0, 0.0)),
    ];
    for order in [0, 4, usize::MAX] {
        for (ends, which) in [
            ([square_of(1.0, order), LoftEnd::Free], End::Start),
            ([square_of(1.0, 1), square_of(1.0, order)], End::End),
        ] {
            let e = loft(
                &sections,
                &Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_err();
            match e {
                scx_make::MakeError::Loft(LoftError::Refused(LoftRefusal::Order {
                    end,
                    order: o,
                })) => assert_eq!((end, o), (which, order)),
                other => panic!("{other:?}"),
            }
        }
    }
    assert_eq!(scx_make::loft::SQUARE_MOST_ORDER, 3);
}

/// A drafted end of `angle` degrees fixing `order` derivatives, weight 1.
fn drafted(angle: f64, order: usize) -> LoftEnd {
    LoftEnd::Drafted {
        angle: angle.to_radians(),
        weight: 1.0,
        order,
    }
}

/// The frame of the plane z = `z` with its origin over `(x, 0)`.
fn level_at(x: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn lofted(
    sections: &[Section],
    ends: [LoftEnd; 2],
) -> Result<scx_make::Made<LoftFaces>, scx_make::MakeError> {
    loft(
        sections,
        &Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]),
        &mut PlainCx::new().cx(&Document::default()),
    )
}

// The pin's `skin_ends::a_drafted_end_leaves_along_the_cone_of_its_circle` (#27691): a circle
// of radius 10 lofted to one of radius 5 off to the side, 20 above, drafted 5 degrees in at the
// start (the cone that narrows going up) and 8 out at the end (into the last section, so
// towards its centre on the way out of the skin). All along both ends the skin leaves along
// the cone's ruling through each point, at every order; past the first derivative the asked
// ones vanish (the rulings are straight).
#[test]
fn a_drafted_end_leaves_along_the_cone_of_its_circle() {
    let up = Vec3::new(0.0, 0.0, 1.0);
    for (o0, o1) in [(1, 1), (2, 3), (3, 2)] {
        let sections = [
            Section::new(level(0.0), circle(10.0)),
            Section::new(level_at(2.0, 20.0), circle(5.0)),
        ];
        let m = lofted(&sections, [drafted(-5.0, o0), drafted(8.0, o1)]).unwrap();
        assert!(!m.faces.walls.is_empty());
        for &f in &m.faces.walls {
            let s = nurbs_of(&m.body, f);
            let d = s.domain();
            for (v, centre, radius, angle, sign, order) in [
                (d.y_min(), Vec3::new(0.0, 0.0, 0.0), 10.0, -5.0_f64, 1.0, o0),
                (d.y_max(), Vec3::new(2.0, 0.0, 20.0), 5.0, 8.0, -1.0, o1),
            ] {
                let (sin, cos) = scx_num::fmath::sin_cos(angle.to_radians());
                for k in 0..=16 {
                    let u = d.x_min() + (d.x_max() - d.x_min()) * f64::from(k) / 16.0;
                    let (p, _) = point_and_sv(&s, u, v);
                    assert!(((p - centre).length() - radius).abs() < 1e-9, "{u} {v}");
                    let m = (p - centre) * (1.0 / radius);
                    let ruling = up * cos + m * (sin * sign);
                    let [_, d1, d2, d3] = across(&s, u, v);
                    assert!(d1.dot(ruling) > 0.0, "{u} {v}: {d1:?}");
                    assert!(
                        d1.cross(ruling).length() < 1e-9 * d1.length(),
                        "{u} {v} {order}: {d1:?} vs {ruling:?}"
                    );
                    if order >= 2 {
                        assert!(d2.length() < 1e-9 * d1.length(), "{u} {v}: {d2:?}");
                    }
                    if order >= 3 {
                        assert!(d3.length() < 1e-9 * d1.length(), "{u} {v}: {d3:?}");
                    }
                }
            }
        }
    }
}

/// The unit normals of the planes a square of half-side 10 about the z axis drafts its sides
/// to at `angle` degrees outward, each with the test that a point is on that side: `-y`, `+x`,
/// `+y`, `-x`.
/// A side's plane normal and the test that a point is on that side.
type SidePlane = (Vec3, fn(Vec3) -> bool);

fn drafted_planes(angle: f64) -> [SidePlane; 4] {
    let (sin, cos) = scx_num::fmath::sin_cos(angle.to_radians());
    let up = Vec3::new(0.0, 0.0, 1.0);
    let plane =
        |t: Vec3, m: Vec3| -> Vec3 { t.cross(up * cos + m * sin).normalized().unwrap().into() };
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    [
        (plane(x, -y), |p: Vec3| (p.y + 10.0).abs() < 1e-9),
        (plane(y, x), |p: Vec3| (p.x - 10.0).abs() < 1e-9),
        (plane(-x, y), |p: Vec3| (p.y - 10.0).abs() < 1e-9),
        (plane(-y, -x), |p: Vec3| (p.x + 10.0).abs() < 1e-9),
    ]
}

// The pin's `skin_ends::a_drafted_end_leaves_along_the_drafted_planes_of_its_lines` (#27691): a
// square of side 20 lofted to one of side 8, 10 above, drafted 10 degrees out at the start
// with two derivatives fixed: along each side the skin leaves in that side's drafted plane, and
// at each corner along the line the two planes share; the second derivative vanishes.
#[test]
fn a_drafted_end_leaves_along_the_drafted_planes_of_its_lines() {
    let sections = [
        Section::new(level(0.0), square(10.0, 0.0, 0.0)),
        Section::new(level(10.0), square(4.0, 0.0, 0.0)),
    ];
    let m = lofted(&sections, [drafted(10.0, 2), LoftEnd::Free]).unwrap();
    let planes = drafted_planes(10.0);
    let mut seen = [0; 4];
    for &f in &m.faces.walls {
        let Some(s) = skin_of(&m.body, f) else {
            continue;
        };
        let d = s.domain();
        for k in 0..=10 {
            let u = d.x_min() + (d.x_max() - d.x_min()) * f64::from(k) / 10.0;
            let (p, _) = point_and_sv(&s, u, d.y_min());
            let [_, d1, d2, _] = across(&s, u, d.y_min());
            assert!(d1.z > 0.0, "{p:?}: {d1:?}");
            for (i, (normal, on)) in planes.iter().enumerate() {
                if on(p) {
                    seen[i] += 1;
                    assert!(
                        d1.dot(*normal).abs() < 1e-9 * d1.length(),
                        "side {i} at {p:?}: {d1:?}"
                    );
                }
            }
            assert!(d2.length() < 1e-9 * d1.length(), "{p:?}: {d2:?}");
        }
    }
    assert!(seen.iter().all(|n| *n > 0), "{seen:?}");
}

fn draft_miss(e: scx_make::MakeError) -> (End, DraftMiss) {
    match e {
        scx_make::MakeError::Loft(LoftError::Refused(LoftRefusal::DraftNotExact { end, why })) => {
            (end, why)
        }
        other => panic!("{other:?}"),
    }
}

/// Half a disc of radius 5 about the origin, its arc over the top and closed by its diameter.
fn half_disc() -> Vec<Segment> {
    let (a, b) = (Point2::new(5.0, 0.0), Point2::new(-5.0, 0.0));
    vec![
        Segment::arc(Point2::new(0.0, 0.0), a, b, Sense::Forward),
        Segment::line(b, a),
    ]
}

/// The square of half-side 5 with its top side bowed out by the cubic through `(c1, c2)`.
fn bowed(c1: Point2, c2: Point2) -> Vec<Segment> {
    let p = [
        Point2::new(-5.0, -5.0),
        Point2::new(5.0, -5.0),
        Point2::new(5.0, 5.0),
        Point2::new(-5.0, 5.0),
    ];
    vec![
        Segment::line(p[0], p[1]),
        Segment::line(p[1], p[2]),
        Segment::cubic(p[2], c1, c2, p[3]),
        Segment::line(p[3], p[0]),
    ]
}

// The pin's `skin_ends::a_drafted_end_is_refused_where_it_is_not_exact` (#27691), by name: a
// spline piece that is no line or circle, and a corner on a circle arc (half a disc). The half
// disc square to its plane (draft 0) is lofted. A draft past 85 degrees, or not a number, is
// refused as the end's draft. (The pin's open section has no scx form: a section is a loop.)
#[test]
fn a_drafted_end_is_refused_where_it_is_not_exact() {
    let at = |z: f64, segs: Vec<Segment>| Section::new(level(z), segs);
    let ends = [drafted(5.0, 1), LoftEnd::Free];
    let wobbly = bowed(Point2::new(3.0, 8.0), Point2::new(-2.0, 6.0));
    assert_eq!(
        draft_miss(lofted(&[at(0.0, wobbly.clone()), at(5.0, wobbly)], ends).unwrap_err()),
        (End::Start, DraftMiss::NotLineOrArc)
    );
    let half = [at(0.0, half_disc()), at(5.0, half_disc())];
    assert_eq!(
        draft_miss(lofted(&half, [LoftEnd::Free, drafted(5.0, 1)]).unwrap_err()),
        (End::End, DraftMiss::ArcCorner)
    );
    assert!(lofted(&half, [drafted(0.0, 1), LoftEnd::Free]).is_ok());
    let cones = [at(0.0, circle(10.0)), at(20.0, circle(5.0))];
    for a in [86.0, -86.0, f64::NAN] {
        match lofted(&cones, [drafted(a, 1), LoftEnd::Free]).unwrap_err() {
            scx_make::MakeError::Loft(LoftError::Refused(LoftRefusal::Draft { end, value })) => {
                assert_eq!(end, End::Start);
                assert!(value.is_nan() || (value - a.to_radians()).abs() < 1e-15);
            }
            other => panic!("{other:?}"),
        }
    }
    assert!((scx_make::loft::DRAFT_MOST_ANGLE - 85.0_f64.to_radians()).abs() < 1e-15);
}

// A spline piece that is a line (a cubic whose control points lie evenly on its chord) is read
// as that line ([`Segment::exact_form`]), so the drafted end takes it as the pin takes a
// straight span: its side leaves in its drafted plane, as the square's do. The coordinator's
// 12-08 ruling: refuse only what recognition can't prove.
#[test]
fn a_spline_that_is_a_line_is_drafted_as_one() {
    let c1 = Point2::new(5.0 - 10.0 / 3.0, 5.0);
    let c2 = Point2::new(5.0 - 20.0 / 3.0, 5.0);
    let sections = [
        Section::new(level(0.0), bowed(c1, c2)),
        Section::new(level(10.0), square(2.0, 0.0, 0.0)),
    ];
    let m = lofted(&sections, [drafted(10.0, 1), LoftEnd::Free]).unwrap();
    let (sin, cos) = scx_num::fmath::sin_cos(10.0_f64.to_radians());
    let top: Vec3 = Vec3::new(-1.0, 0.0, 0.0)
        .cross(Vec3::new(0.0, sin, cos))
        .normalized()
        .unwrap()
        .into();
    let mut seen = 0;
    for &f in &m.faces.walls {
        let Some(s) = skin_of(&m.body, f) else {
            continue;
        };
        let d = s.domain();
        for k in 0..=10 {
            let u = d.x_min() + (d.x_max() - d.x_min()) * f64::from(k) / 10.0;
            let (p, _) = point_and_sv(&s, u, d.y_min());
            if (p.y - 5.0).abs() < 1e-9 {
                seen += 1;
                let [_, d1, _, _] = across(&s, u, d.y_min());
                assert!(
                    d1.z > 0.0 && d1.dot(top).abs() < 1e-9 * d1.length(),
                    "{p:?}: {d1:?}"
                );
            }
        }
    }
    assert!(seen > 0);
}

/// The square of half-side 5 with its corners rounded to radius 2, counter-clockwise; each
/// corner's quarter arc as an arc, or held as its rational quadratic ([`Segment::Conic`],
/// weight `cos 45`).
fn rounded(held: bool) -> Vec<Segment> {
    let (h, r) = (5.0, 2.0);
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let mut out = Vec::new();
    for k in 0..4 {
        // the corner at (sx h, sy h), turned a quarter each step
        let turn = |x: f64, y: f64| match k {
            0 => Point2::new(x, y),
            1 => Point2::new(-y, x),
            2 => Point2::new(-x, -y),
            _ => Point2::new(y, -x),
        };
        let (a, b) = (turn(h - r, -h), turn(h, -h + r));
        out.push(Segment::line(turn(-h + r, -h), a));
        out.push(if held {
            Segment::Conic {
                start: a,
                apex: turn(h, -h),
                end: b,
                weight: w,
            }
        } else {
            Segment::arc(turn(h - r, -h + r), a, b, Sense::Forward)
        });
    }
    out
}

// PF2146: a drafted end whose section holds a circle's arc as its rational quadratic (a
// `Segment::Conic`, as a sketch's rational arc may arrive) drafts it as the arc it is, proved by
// `Segment::exact_form`, not refused `NotLineOrArc`: the loft is the one of the section with
// plain arcs, to the volume, at every order.
#[test]
fn a_circle_arc_held_as_a_conic_is_drafted_as_the_arc() {
    use scx_brep::op::Scratch;
    use scx_mass::{MassSpec, RelAccuracy, mass};
    use scx_num::budget::{Budget, Stop};
    let volume = |b: &Brep| {
        let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
        mass(
            b,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .volume
    };
    for order in 1..=3 {
        let [held, plain] = [true, false].map(|held| {
            let sections = [
                Section::new(level(0.0), rounded(held)),
                Section::new(level_at(1.0, 12.0), square(3.0, 0.0, 0.0)),
            ];
            let m = lofted(&sections, [drafted(6.0, order), LoftEnd::Free]).unwrap();
            volume(&m.body)
        });
        assert!(
            (held - plain).abs() <= 1e-9 * plain,
            "order {order}: {held} vs {plain}"
        );
    }
}

/// From a circle of 20 square up to one of 30, 40 above it: the wall is a parabola, whose middle
/// row stands `weight` times half the mean slant distance over the first circle (the pin's
/// #42708): the circle's own points and the corners of its net count alike. Once that is over the
/// second circle the wall would come down on it from above.
#[test]
fn a_heavy_square_start_is_refused_before_its_wall_passes_the_end() {
    let slant = f64::midpoint(1700.0_f64.sqrt(), 1800.0_f64.sqrt());
    let made = |weight: f64| {
        loft(
            &[
                Section::new(level(0.0), circle(20.0)),
                Section::new(level(40.0), circle(30.0)),
            ],
            &Loft::new(LoftRules::for_new_loft())
                .with_ends(LoftEnd::Square { weight, order: 1 }, LoftEnd::Free),
            &mut PlainCx::new().cx(&Document::default()),
        )
    };
    for weight in [0.3, 1.0, 1.8] {
        let body = made(weight).unwrap().body;
        let want = core::f64::consts::PI * (76000.0 / 3.0 - 80.0 * weight * slant);
        let got = scx_mass::volume(
            &body,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut scx_brep::op::Scratch::new(),
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap()
        .value;
        assert!((got - want).abs() < 1e-3, "{weight}: {got} for {want}");
    }
    assert!(1.95 * slant > 80.0);
    for weight in [1.95, 2.2, 2.9] {
        assert!(made(weight).is_err(), "{weight}");
    }
}
