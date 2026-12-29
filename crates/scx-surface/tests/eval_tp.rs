// Written for solidcorex. Apache-2.0.
//! Surface evaluation against truth (research 81 §29, TP-eval-blend): the pin's `eval`
//! module tests that have no scx test yet, as closed forms and invariants.
//!
//! - A revolved rational quarter circle is the sphere: on it, with the circle's curvature
//!   along the profile, and normal along the radius.
//! - A normal follows the parametrisation, not the outside: under a rotation or a uniform
//!   scale the normal at the image is the image of the normal, and under a mirror it is turned
//!   over (the sense reverses, 63 D14), for every kind and either sense. The pin keeps a
//!   revolved surface's normal outward under a mirror; scx keeps `S_u x S_v` of the image, and
//!   a body's mirror swaps its faces' sides to match.
//! - Reversing a parameter turns the normal over.
//! - A whole turn of an analytic kind, starting a rounding off a quarter line, is on the
//!   surface and is the window asked for.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::cast_precision_loss
)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Cone, Cylinder, Procedural, Revolution, Sphere, Surface, Torus};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(0.3, 0.4, 1.0),
        Vec3::new(1.0, 0.0, -0.2),
    )
    .unwrap()
}

/// The quadrics and the points on them (in each kind's own parameters) tried below.
fn quadrics(sense: Sense) -> Vec<(Surface, Vec<Point2>)> {
    let f = frame();
    let uvs = |us: &[f64], vs: &[f64]| -> Vec<Point2> {
        us.iter()
            .flat_map(|&u| vs.iter().map(move |&v| Point2::new(u, v)))
            .collect()
    };
    vec![
        (
            Cylinder::new(f, mm(1.5), sense).unwrap().into(),
            uvs(&[0.2, 1.7, 4.0], &[-1.0, 0.3, 2.0]),
        ),
        (
            Cone::new(f, mm(1.5), 0.4, sense).unwrap().into(),
            uvs(&[0.2, 1.7, 4.0], &[-1.0, 0.3, 2.0]),
        ),
        (
            Sphere::new(f, mm(2.0), sense).unwrap().into(),
            uvs(&[0.2, 1.7, 4.0], &[0.2, 0.5, 0.8]),
        ),
        (
            Torus::new(f, mm(3.0), mm(1.0), sense).unwrap().into(),
            uvs(&[0.1, 0.4, 0.9], &[0.15, 0.5, 0.85]),
        ),
    ]
}

/// A rotation, a uniform scale and a mirror, and their products.
fn similarities() -> Vec<(Affine, f64)> {
    let o = Point3::new(0.5, 0.25, -1.0);
    let rot = Affine::rotation(o, Vec3::new(0.3, -0.4, 1.2), 0.9).unwrap();
    let scale = Affine::uniform_scaling(o, 2.5).unwrap();
    let mirror = Affine::reflection(o, Vec3::new(0.3, -1.0, 0.2)).unwrap();
    vec![
        (rot, 1.0),
        (scale * rot, 2.5),
        (mirror, 1.0),
        (mirror * rot, 1.0),
        (mirror * scale * rot, 2.5),
    ]
}

/// A quadric's normal follows its parametrisation: under a similarity of determinant `d` the
/// normal at the image of a point is `d` times the image of its normal (a mirror turns it
/// over, because the image's sense reverses), for either sense of the quadric.
#[test]
fn a_quadrics_normal_follows_its_parametrisation_under_every_similarity() {
    let mut checked = 0;
    for sense in [Sense::Forward, Sense::Reversed] {
        for (s, uvs) in quadrics(sense) {
            for (a, _) in similarities() {
                let (t, map) = s.transformed(&a).unwrap();
                for &uv in &uvs {
                    let Some(n) = s.normal(uv, ABOVE) else {
                        continue;
                    };
                    let det = a.x_axis().cross(a.y_axis()).dot(a.z_axis()).signum();
                    let want = (a.apply_vec(n.as_vec()) * det).normalized().unwrap();
                    let got = t.normal(map.apply(uv), ABOVE).unwrap();
                    assert!(
                        (*got - *want).length() < 1e-12,
                        "{s:?} under {a:?} at {uv:?}: {got:?} against {want:?}"
                    );
                    checked += 1;
                }
            }
        }
    }
    assert!(checked > 200, "{checked}");
}

/// Reversing a parameter runs the same points the other way, so the normal turns over:
/// at the mapped parameter it is the original's, negated.
#[test]
fn reversing_a_parameter_turns_the_normal_over() {
    use scx_surface::UvMap;
    let _ = UvMap::IDENTITY;
    for (s, uvs) in quadrics(Sense::Forward) {
        for axis in [
            scx_nurbs_surface::ParamAxis::U,
            scx_nurbs_surface::ParamAxis::V,
        ] {
            let Some((r, map)) = reversed(&s, axis) else {
                continue;
            };
            for &uv in &uvs {
                let (Some(n), Some(m)) = (s.normal(uv, ABOVE), r.normal(map.apply(uv), ABOVE))
                else {
                    continue;
                };
                assert!(
                    (s.point(uv) - r.point(map.apply(uv))).length() < 1e-12,
                    "{s:?} {axis:?} at {uv:?}"
                );
                assert!(
                    (*n + *m).length() < 1e-9,
                    "{s:?} {axis:?} at {uv:?}: {n:?} then {m:?}"
                );
            }
        }
    }
}

fn reversed(
    s: &Surface,
    axis: scx_nurbs_surface::ParamAxis,
) -> Option<(Surface, scx_surface::UvMap)> {
    match s {
        Surface::Cylinder(c) => {
            let (r, m) = c.reversed(axis);
            Some((r.into(), m))
        }
        Surface::Cone(c) => {
            let (r, m) = c.reversed(axis);
            Some((r.into(), m))
        }
        Surface::Sphere(c) => {
            let (r, m) = c.reversed(axis);
            Some((r.into(), m))
        }
        Surface::Torus(c) => {
            let (r, m) = c.reversed(axis);
            Some((r.into(), m))
        }
        Surface::Procedural(p) => {
            let (r, m) = p.reversed(axis);
            Some((r.into(), m))
        }
        _ => None,
    }
}

/// The rational quadratic quarter circle of radius `r` from `(r, 0, 0)` to `(0, 0, r)`.
fn quarter_circle(r: f64) -> Curve {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[r, 0.0, 0.0], [r, 0.0, r], [0.0, 0.0, r]];
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(k, pts, Some(vec![1.0, w, 1.0])).unwrap(),
    ))
}

fn revolved(g: &Curve, range: Extent1d, origin: Point3, axis: Vec3) -> Surface {
    Procedural::new(Revolution::new(g, range, origin, axis).unwrap())
        .unwrap()
        .into()
}

/// A rational quarter circle revolved about the axis through its end is the sphere of its
/// radius: every point is at `r` from the centre, the normal runs along the radius, and the
/// profile bends with the circle's curvature `1 / r`, in the plane of the profile.
#[test]
fn a_revolved_rational_quarter_circle_is_the_sphere() {
    for r in [3.0, 0.25] {
        let g = quarter_circle(r);
        let s = revolved(
            &g,
            Extent1d::new(0.0, 1.0).unwrap(),
            Point3::ORIGIN,
            Vec3::Z,
        );
        for i in 0..=10 {
            for j in 0..=6 {
                let uv = Point2::new(f64::from(i) / 10.0, f64::from(j) / 6.0);
                let p = s.point(uv);
                let rad = p.to_vec().length();
                assert!((rad - r).abs() < 1e-12 * r.max(1.0), "{uv:?}: {rad}");
                let Some(n) = s.normal(uv, ABOVE) else {
                    // The pole, where the surface has no normal.
                    assert!(uv.y > 1.0 - 1e-12 || p.to_vec().cross(Vec3::Z).length() < 1e-9);
                    continue;
                };
                let radial = p.to_vec() * (1.0 / rad);
                assert!(n.as_vec().cross(radial).length() < 1e-9, "{uv:?}");
                // Along the profile: |S_v x S_vv| / |S_v|^3 is the circle's curvature.
                let jet = s.jet::<2>(uv, ABOVE);
                let (sv, svv) = (jet.get(0, 1).unwrap(), jet.get(0, 2).unwrap());
                let k = sv.cross(svv).length() / fmath::powi(sv.length(), 3);
                assert!((k - 1.0 / r).abs() < 1e-9 / r, "{uv:?}: {k}");
                // The profile's plane holds the second derivative along it: no motion out of it.
                assert!(jet.get(1, 1).unwrap().dot(Vec3::Z).abs() < 1e-9 * r.max(1.0) + 1e-9);
            }
        }
    }
}

/// A procedural revolution has no sense: its normal is `S_u x S_v` of whatever image it has.
/// Under a similarity that keeps the uv, the image's normal is the map's, turned over when
/// the map's determinant is negative (a mirror).
#[test]
fn a_revolutions_normal_turns_with_the_determinant_of_the_map() {
    let line = Curve::Line(
        scx_curve::Line::through(Point3::new(2.0, 0.0, 0.0), Point3::new(1.0, 0.0, 3.0)).unwrap(),
    );
    let s = revolved(
        &line,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        Vec3::Z,
    );
    for (a, _) in similarities() {
        let det = a.x_axis().cross(a.y_axis()).dot(a.z_axis()).signum();
        let (t, map) = s.transformed(&a).unwrap();
        for i in 1..=9 {
            for j in 1..=4 {
                let uv = Point2::new(f64::from(i) / 10.0, f64::from(j) / 5.0);
                let n = s.normal(uv, ABOVE).unwrap();
                let want = (a.apply_vec(n.as_vec()) * det).normalized().unwrap();
                let got = t.normal(map.apply(uv), ABOVE).unwrap();
                assert!((*got - *want).length() < 1e-10, "{a:?} at {uv:?}");
                assert!(
                    (t.point(map.apply(uv)) - a.apply(s.point(uv))).length() < 1e-10,
                    "{a:?} at {uv:?}"
                );
            }
        }
    }
}

/// A whole turn of an analytic kind that starts a rounding either side of a quarter line is
/// on the surface and its net's domain is the window asked for, whichever of its ends the
/// quarter line is near.
#[test]
fn a_whole_turn_off_a_quarter_line_is_on_the_surface_and_the_window() {
    let f = frame();
    let cyl: Surface = Cylinder::new(f, mm(2.0), Sense::Forward).unwrap().into();
    let tor: Surface = Torus::new(f, mm(3.0), mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    for (s, period) in [(&cyl, cyl.domain().u.period().unwrap()), (&tor, 1.0)] {
        for quarter in 0..4 {
            for off in [0.0, 2e-12, -2e-12, 1e-9, -1e-9, 3e-7] {
                let start = f64::from(quarter) * 0.25 * period + off * period;
                let v = Extent1d::new(0.0, 0.5).unwrap();
                let u = Extent1d::new(start, start + period).unwrap();
                let n = s.to_nurbs(&Extent2d::from_intervals(u, v)).unwrap();
                assert_eq!(n.domain().x_interval(), u, "{start}");
                for k in 0..=24 {
                    let uv = Point2::new(start + period * f64::from(k) / 24.0, 0.2);
                    let on = n.point([uv.x, uv.y], ABOVE).unwrap();
                    let want = s.point(uv);
                    let d =
                        fmath::hypot(fmath::hypot(on[0] - want.x, on[1] - want.y), on[2] - want.z);
                    assert!(d < 1e-11, "start {start}: {d}");
                }
            }
        }
    }
}

/// A rational quarter circle of radius 0.2 at `x = -300`, enclosed over a span of `2.44e-4`:
/// the enclosures of its point, tangent and second derivative are as wide as the curve's own
/// change over the span (the third derivative times the span) and a few roundings of the far
/// coordinate, not widened by the distance from the origin.
#[test]
fn a_rational_curve_far_from_the_origin_has_narrow_enclosures() {
    use scx_num::interval::Ivl;
    let (r, w) = (0.2, core::f64::consts::FRAC_1_SQRT_2);
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[-300.0 + r, 0.0], [-300.0 + r, r], [-300.0, r]];
    let c = NurbsCurve::new(k, pts, Some(vec![1.0, w, 1.0])).unwrap();
    let (a, h) = (0.5, 2.44e-4);
    let (point, ders) = c.jet_over::<Ivl, 2>(Ivl::new(a, a + h), Approach::Above);
    let width = |i: Ivl| i.hi - i.lo;
    // The quarter turn is `pi / 2` of angle over the whole parameter (a rational quadratic's
    // speed varies by at most a few tenths of it), so every derivative of the circle of
    // radius r over the span moves by about r (pi/2)^(k+1) h.
    let turn = core::f64::consts::FRAC_PI_2;
    for (name, i, order) in [
        ("point", point[0], 0),
        ("point y", point[1], 0),
        ("tangent x", ders[0][0], 1),
        ("tangent y", ders[0][1], 1),
        ("second x", ders[1][0], 2),
        ("second y", ders[1][1], 2),
    ] {
        let moves = r * fmath::powi(turn, order + 1) * h * 4.0;
        let far = 300.0 * 4.0 * f64::EPSILON;
        assert!(
            width(i) <= 4.0 * moves + 64.0 * far,
            "{name}: width {} against the curve's own {moves} and the far coordinate's {far}",
            width(i)
        );
    }
    // Every sampled point of the span is held.
    for j in 0..=8 {
        let s = a + h * f64::from(j) / 8.0;
        let p = c.point(s, Approach::Above).unwrap();
        assert!(
            point[0].lo <= p[0]
                && p[0] <= point[0].hi
                && point[1].lo <= p[1]
                && p[1] <= point[1].hi
        );
    }
}

/// A revolved surface read through `jets()` keeps its profile's jet per `v`: every jet is
/// bit for bit the one `Surface::jet` gives, whatever the order the parameters come in, on
/// both sides of a knot, and when a second `u` reads the same `v` again.
#[test]
fn a_revolved_surfaces_jets_are_its_jet_bit_for_bit() {
    let s = revolved(
        &quarter_circle(2.0),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.5, -0.25, 0.0),
        Vec3::new(0.1, 0.2, 1.0),
    );
    let mut jets = s.jets::<2>();
    let sides = [Approach::Above, Approach::Below];
    for round in 0..3 {
        for i in 0..=8 {
            for j in 0..=8 {
                let uv = Point2::new(
                    f64::from(i) / 8.0 + 0.01 * f64::from(round),
                    f64::from(j) / 8.0,
                );
                for a in sides {
                    for b in sides {
                        let want = s.jet::<2>(uv, [a, b]);
                        let got = jets.jet(uv, [a, b]);
                        for (p, q) in [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2)] {
                            let (w, g) = (want.get(p, q).unwrap(), got.get(p, q).unwrap());
                            assert_eq!(
                                [w.x.to_bits(), w.y.to_bits(), w.z.to_bits()],
                                [g.x.to_bits(), g.y.to_bits(), g.z.to_bits()],
                                "{uv:?} {a:?} {b:?} d({p},{q})"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// Jets along an iso-`u` line (the axes and the trig at `u` built once, XT13) are the
/// surface's jets to the bit, for every turned kind and either sense, on either side of a
/// break in `u` and of one in `v`.
#[test]
fn jets_along_an_iso_u_line_are_the_surfaces_jets_bit_for_bit() {
    let sides = [Approach::Below, Approach::Above];
    let mut checked = 0;
    for sense in [Sense::Forward, Sense::Reversed] {
        for (s, mut uvs) in quadrics(sense) {
            // a break of every kind's arcs in u (a quarter turn) and the sphere's in v
            uvs.push(Point2::new(std::f64::consts::FRAC_PI_2, 0.5));
            uvs.push(Point2::new(0.25, 0.25));
            for p in &uvs {
                for su in sides {
                    let mut jets = s.jets::<2>();
                    let mut line = jets.iso_u(p.x, su);
                    for sv in sides {
                        let got = line.jet(p.y, sv);
                        let want = s.jet::<2>(*p, [su, sv]);
                        for i in 0..=2 {
                            for j in 0..=2 - i {
                                let (g, w) = (got.get(i, j).unwrap(), want.get(i, j).unwrap());
                                assert_eq!(
                                    (g.x.to_bits(), g.y.to_bits(), g.z.to_bits()),
                                    (w.x.to_bits(), w.y.to_bits(), w.z.to_bits()),
                                    "{s:?} at {p:?} sides {su:?} {sv:?}, partial ({i}, {j})"
                                );
                                checked += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(checked, 2 * 4 * 11 * 4 * 6);
}

/// A face's uv box is a rounded-out enclosure, so a partial revolution starting on the seam
/// can have one a few ulps short of `u = 0`, past the net's first knot. It is still read
/// through its net, cut back to the knot, with the strip cut off (its width times a bound
/// on `|S_u|` there) added to the gap; a box past the seam by more than the zone is read as it is,
/// on the net's copies.
#[test]
fn a_revolution_box_a_hair_past_the_seam_is_read_through_its_net() {
    let r = 3.0;
    let s = revolved(
        &quarter_circle(r),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        Vec3::Z,
    );
    let zone = 1e-6;
    let inside = Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap();
    let (read, base) = scx_surface::read_as(
        &s,
        &inside,
        zone,
        scx_num::Proofs::Prove,
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap();
    assert!(matches!(read.as_ref(), Surface::Nurbs(_)), "{read:?}");
    for hair in [-3.47e-16, -1e-12] {
        let past = Extent2d::from_bounds(hair, 0.0, 0.5, 1.0).unwrap();
        let (read, bound) = scx_surface::read_as(
            &s,
            &past,
            zone,
            scx_num::Proofs::Prove,
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap();
        assert!(
            matches!(read.as_ref(), Surface::Nurbs(_)),
            "{hair}: {read:?}"
        );
        // `|S_u|` is at most `2 pi r` on the period's other end; its enclosure a little more.
        // A window a rounding past the seam is cut back to it (`one_period`, PF1280), so it
        // adds no strip; a wider one is read through the net with the strip in its gap.
        let strip = bound - base;
        if hair.abs() <= 16.0 * f64::EPSILON {
            assert_eq!(scx_surface::one_period(&s, past).x_min(), 0.0, "{hair}");
            assert_eq!(strip, 0.0, "{hair}: {bound} {base}");
            continue;
        }
        assert!(strip > 0.0, "{hair}: {bound} {base}");
        assert!(
            strip <= 2.0 * hair.abs() * core::f64::consts::TAU * r,
            "{hair}: {strip}"
        );
    }
    // PF11101: a box farther past it, over it both ways or a period on, is read on the net's
    // copies, where the net is the wall as on its knots.
    for (from, to) in [(-0.01, 0.5), (0.956, 1.044), (-0.3, 0.6), (4.9, 5.2)] {
        let over = Extent2d::from_bounds(from, 0.0, to, 1.0).unwrap();
        let (read, bound) = scx_surface::read_as(
            &s,
            &over,
            zone,
            scx_num::Proofs::Prove,
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap();
        assert!(matches!(read.as_ref(), Surface::Nurbs(_)), "{read:?}");
        assert_eq!(bound, base, "{from} to {to}");
        for k in 0..=16 {
            let at = Point2::new(from + (to - from) * f64::from(k) / 16.0, 0.4);
            let off = read.point(at).distance(s.point(at));
            assert!(off <= bound + 1e-14, "{at:?}: {off}");
        }
    }
}

/// Row PF6733: a box that runs past its surface's seam by a strip narrower than the zone is read
/// through the net cut back to the knots, and the strip's width is charged to the gap. A line
/// through the strip still meets the read there, whether or not the caller uses the gap: at the
/// strip's far end and in its middle, at widths from a thousandth of what the read takes up to
/// half the zone, past either end of the period. The hit is the line's own crossing of the
/// surface, at a parameter within the gap of the true one.
fn line_through_the_strip_is_met(s: &Surface, what: &str, period: f64, v: f64, over: Extent1d) {
    let res = scx_num::units::Resolution::default();
    let zone = res.zone().mm();
    let at = |u: f64| s.point(Point2::new(u, v));
    let speed = at(1e-4 * period).distance(at(0.0)) / (1e-4 * period);
    let mut missed = Vec::new();
    let mut read_through = 0;
    for part in [0.001, 0.01, 0.1, 0.3, 0.45] {
        let hair = part * zone / speed;
        for (end, u0, u1) in [
            (-1.0, -hair, 0.5 * period),
            (1.0, 0.5 * period, period + hair),
        ] {
            let se = Extent2d::from_bounds(u0, over.min(), u1, over.max()).unwrap();
            let (read, gap) = scx_surface::read_as(
                s,
                &se,
                zone,
                scx_num::Proofs::Prove,
                &mut scx_num::budget::Budget::unlimited(),
                &scx_num::budget::Stop::new(),
            )
            .unwrap();
            let Surface::Nurbs(net) = read.as_ref() else {
                continue;
            };
            read_through += 1;
            let marked = net.period(scx_nurbs_surface::ParamAxis::U).is_some();
            for along in [0.5, 0.99] {
                let u = if end < 0.0 {
                    -along * hair
                } else {
                    period + along * hair
                };
                let q = at(u);
                let across = at(u + 0.5 * period);
                let from = across + (q - across) * 0.5;
                let line = Curve::Line(scx_curve::Line::through(from, q).unwrap());
                let ce = Extent1d::new(0.0, 1.5 * from.distance(q)).unwrap();
                let hits = scx_surface::intersect_curve(
                    &line,
                    &ce,
                    read.as_ref(),
                    &se,
                    res,
                    &mut scx_num::budget::Budget::unlimited(),
                    &scx_num::budget::Stop::new(),
                )
                .unwrap();
                let off = 1e-9 + gap;
                let met = hits.iter().any(|h| match h {
                    scx_surface::CurveSurfaceHit::Point { point, uv, .. } => {
                        point.distance(q) <= off && (uv.x - u).abs() * speed <= 1.01 * off
                    }
                    scx_surface::CurveSurfaceHit::Overlap { .. } => false,
                });
                if !met {
                    missed.push(format!(
                        "{what} {part} {end} {along} marked {marked} gap {gap:e} u {u:e}: {q:?} {hits:?}"
                    ));
                }
            }
        }
    }
    assert!(
        read_through >= 6,
        "{what}: read through its net {read_through} times"
    );
    assert!(missed.is_empty(), "{missed:#?}");
}

/// [`line_through_the_strip_is_met`] on a revolution, whose net closes exactly and is marked so.
#[test]
fn a_line_through_the_strip_past_a_revolutions_seam_meets_the_read() {
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let s = revolved(&quarter_circle(3.0), whole, Point3::ORIGIN, Vec3::Z);
    line_through_the_strip_is_met(&s, "revolution", 1.0, 0.5, whole);
}

/// [`line_through_the_strip_is_met`] on a round wall wound round a cylinder, whose net is a fit.
#[test]
fn a_line_through_the_strip_past_a_wrapped_walls_seam_meets_the_read() {
    // a cylinder's `u` is a length round it
    let turn = core::f64::consts::TAU * 2.0;
    let at = Frame::new(Point3::new(0.0, 40.0, 3.0), Vec3::Y, Vec3::X).unwrap();
    let base = Cylinder::new(at, Length::from_mm(2.0), Sense::Forward).unwrap();
    let about = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
    let bend = scx_surface::Bend::new(about, Length::from_mm(40.0)).unwrap();
    let wall = scx_surface::InVolume::new(
        Surface::Cylinder(base),
        scx_surface::VolumeMap::Bend(bend),
        Extent2d::from_bounds(0.0, 0.0, turn, 0.2).unwrap(),
        1e-6,
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap();
    let s = Surface::from(Procedural::new(wall).unwrap());
    line_through_the_strip_is_met(&s, "wrapped", turn, 0.1, Extent1d::new(0.0, 0.2).unwrap());
}

/// Row PF8450: the box of a face whose rail runs a little past its wall's net, over the top or
/// past an end of half a turn, is read through the net, and the gap holds how far the wall's own
/// points past the net are from the net's edge. By more than the zone it is not.
#[test]
fn a_box_a_little_past_a_wrapped_walls_edge_is_read_through_its_net() {
    let half = core::f64::consts::TAU;
    let at = Frame::new(Point3::new(0.0, 40.0, 3.0), Vec3::Y, Vec3::X).unwrap();
    let base = Cylinder::new(at, Length::from_mm(2.0), Sense::Forward).unwrap();
    let about = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
    let bend = scx_surface::Bend::new(about, Length::from_mm(40.0)).unwrap();
    let wall = scx_surface::InVolume::new(
        Surface::Cylinder(base),
        scx_surface::VolumeMap::Bend(bend),
        Extent2d::from_bounds(0.0, 0.0, half, 0.2).unwrap(),
        1e-6,
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap();
    let s = Surface::from(Procedural::new(wall).unwrap());
    let read = |x: [f64; 4]| {
        let over = Extent2d::from_bounds(x[0], x[1], x[2], x[3]).unwrap();
        let (read, gap) = scx_surface::read_as(
            &s,
            &over,
            1e-5,
            scx_num::Proofs::Prove,
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap();
        (matches!(read.as_ref(), Surface::Nurbs(_)), gap)
    };
    let (through, pad) = read([1.0, 0.1, half, 0.2]);
    assert!(through);
    for by in [5.7e-9, 3e-6] {
        for (what, over, past, edge) in [
            (
                "top",
                [1.0, 0.1, 5.0, 0.2 + by],
                [2.0, 0.2 + by],
                [2.0, 0.2],
            ),
            (
                "end",
                [1.0, 0.1, half + by, 0.2],
                [half + by, 0.15],
                [half, 0.15],
            ),
        ] {
            let (through, gap) = read(over);
            assert!(through, "{what} by {by}");
            let far = s
                .point(Point2::new(past[0], past[1]))
                .distance(s.point(Point2::new(edge[0], edge[1])));
            // the wall's points move about a millimetre a millimetre along both directions
            assert!(far > 0.9 * by, "{what} by {by}: {far}");
            assert!(
                gap - pad >= far * (1.0 - 1e-6) && gap - pad < 1.2 * by,
                "{what} by {by}: gap {gap}, net {pad}, {far} off"
            );
        }
    }
    assert!(!read([1.0, 0.1, 5.0, 0.21]).0);
}
