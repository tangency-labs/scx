// Written for solidcorex. Apache-2.0.
//! The pin's `a_variable_round_peaking_halfway_round_a_cone_rim_builds_at_every_height`
//! (#27035, issue #26782; row `PF2173`): a cone `r 3` at `z = 0` to `r 0.5` at `z = h`, its
//! top rim rounded by a rolling-ball law `0.07` at the rim's vertex, `0.14` halfway round and
//! `0.07` back at the vertex (SolidCraft's `variable` style: a degree-1 law through those
//! points, knots `0, 0, 0.5, 1, 1`). The pin test runs heights 30, 300 and 1000; scx has
//! no drop start to choose (a rail's pcurves come from its own trace), so every height takes
//! one route and only 30, where the pin refused, is run here (row `PF2173`).
//!
//! The law's corner at its start is on the rim's seam, so the round's ends meet along the rim
//! but not across it. In the pin the rim dropped onto the round started at whichever end of
//! the round's open direction the point solve gave; at heights 30 and 1000 that was the end
//! the rim leaves from, and the round was refused. The pin's fix moves such a start to the
//! end the drop runs into the domain from (`surface_drop_lib::p3::meeting_end_entered`).
//!
//! The round builds, checks as a solid and under the contract, and takes off more than the constant round of
//! 0.07 and less than the one of 0.14 (the pin test's bound; a law between the two everywhere
//! lies between them). The constant rounds are tori, so their volumes are closed forms
//! (Pappus over the section in the radial plane) rather than two more blends.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::ball_sweep::{depth, touch_plane};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The cone of height `h` and its top rim (the closed edge at `z = h`) with its one vertex.
fn cone(h: f64) -> (Brep, EdgeId, VertexId) {
    let body = with_cx(|cx| scx_make::cone(&Frame::WORLD, [mm(3.0), mm(0.5)], mm(h), cx))
        .unwrap()
        .body;
    let rim = body
        .edges()
        .find(|e| {
            let [a, b] = e.ends();
            a == b
                && body
                    .vertex(a)
                    .is_some_and(|v| (v.point().z - h).abs() < 1e-9)
        })
        .unwrap();
    let (id, v) = (rim.id(), rim.ends()[0]);
    (body, id, v)
}

/// `body` with `edge` rounded at `size`, checked as a solid and under the contract.
fn rounded(body: &Brep, edge: EdgeId, size: Size) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge],
        size,
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    // the import check and the contract, as `law.rs` holds its rounds (the Full check takes
    // 8 s on the law's round)
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    with_cx(|cx| scx_check::contract(&out, cx, Contacts::Refused)).unwrap();
    out
}

/// The first moment `∫ ρ dA` about the axis of the section a ball of radius `r` takes from
/// the rim of the cone of height `h` (the region between the corner and the circle tangent to
/// the top and the wall, in the radial half-plane `(ρ, z)`).
fn section_moment(h: f64, r: f64) -> f64 {
    let corner = [0.5, h];
    let len = (2.5 * 2.5 + h * h).sqrt();
    let (d1, d2) = ([-1.0, 0.0], [2.5 / len, -h / len]);
    let alpha = fmath::acos(d1[0] * d2[0] + d1[1] * d2[1]);
    let half = 0.5 * alpha;
    let bis = {
        let (x, y) = (d1[0] + d2[0], d1[1] + d2[1]);
        let n = (x * x + y * y).sqrt();
        [x / n, y / n]
    };
    let at = |d: [f64; 2], k: f64| [corner[0] + d[0] * k, corner[1] + d[1] * k];
    let foot = r / fmath::tan(half);
    let (t1, t2, centre) = (at(d1, foot), at(d2, foot), at(bis, r / fmath::sin(half)));
    // the quadrilateral corner, t1, centre, t2: Σ (x_i + x_j)(x_i y_j - x_j y_i) / 6
    let quad = [corner, t1, centre, t2];
    let mut m = 0.0;
    for i in 0..4 {
        let (a, b) = (quad[i], quad[(i + 1) % 4]);
        m += (a[0] + b[0]) * (a[0] * b[1] - b[0] * a[1]) / 6.0;
    }
    // less the ball's sector between t1 and t2, its centroid toward the corner
    let phi = core::f64::consts::PI - alpha;
    let reach = 4.0 * r * fmath::sin(0.5 * phi) / (3.0 * phi);
    m.abs() - 0.5 * r * r * phi * (centre[0] - bis[0] * reach)
}

#[test]
fn a_variable_round_peaking_halfway_round_a_cone_rim_builds() {
    let h = 30.0;
    let (body, rim, from) = cone(h);
    let before = vol(&body);
    let frustum = core::f64::consts::PI * h * (9.0 + 1.5 + 0.25) / 3.0;
    assert!(
        (before - frustum).abs() < 1e-9 * frustum,
        "{before} vs {frustum}"
    );
    let constant = |r: f64| before - core::f64::consts::TAU * section_moment(h, r);
    let (v07, v14) = (constant(0.07), constant(0.14));
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &[mm(0.07), mm(0.14), mm(0.07)],
        from,
    )
    .unwrap();
    let v = vol(&rounded(&body, rim, Size::law(law)));
    assert!(v14 < v && v < v07, "{v} not between {v14} and {v07}");
}

/// The closed form of a constant round, held to the blend's own torus at one radius.
#[test]
fn the_constant_rim_round_s_closed_form_holds() {
    let h = 30.0;
    let (body, rim, _) = cone(h);
    let before = vol(&body);
    let want = before - core::f64::consts::TAU * section_moment(h, 0.1);
    let got = vol(&rounded(&body, rim, Size::Radius(mm(0.1))));
    assert!((got - want).abs() < 1e-9 * want, "{got} vs {want}");
}

/// The ball of the rim round at edge fraction `s` (angle `2 pi s` about the axis from the
/// rim's vertex at angle `from`) for radius `r` and its rate `dr`: the centre, `r` under the
/// top and `r` inside the wall (`rho = 0.5 + r (2.5 - L) / h`, `L` the wall's slant), and the
/// centre's derivative in `s`.
fn rim_ball(h: f64, from: f64, s: f64, r: f64, dr: f64) -> ([f64; 3], [f64; 3]) {
    let slant = (2.5 * 2.5 + h * h).sqrt();
    let k = (2.5 - slant) / h;
    let rho = 0.5 + r * k;
    let t = from + core::f64::consts::TAU * s;
    let (sin, cos) = (fmath::sin(t), fmath::cos(t));
    let tau = core::f64::consts::TAU;
    (
        [rho * cos, rho * sin, h - r],
        [
            k * dr * cos - tau * rho * sin,
            k * dr * sin + tau * rho * cos,
            -dr,
        ],
    )
}

/// The round `law` (radius and its rate at each edge fraction) gives the rim of the cone of
/// height `h`, with its law corner, a minimum of 0.07, at fraction `s0`: the body has six
/// faces, one of them the corner ball's sphere, and that sphere is the union of the balls'
/// boundary between the two sides' characteristic circles (`scx_testkit::ball_sweep`):
///
/// - each of its edges lies on the corner ball and on one side's circle plane, and both
///   planes hold one;
/// - its points between the planes lie on the corner ball, inside no other ball of the edge
///   (dense sampling) and inside the cone: they bound the union;
/// - the two circles are apart by more than ten times the body's zone along the zone's middle, so
///   with the sphere taken away (the round as two faces meeting on one curve) the body would
///   have a gap there.
fn law_corner_zone_is_the_union_s(h: f64, s0: f64, law: impl Fn(f64) -> (f64, f64)) {
    let (body, rim, from_v) = cone(h);
    let v = body.vertex(from_v).unwrap().point();
    let from = fmath::atan2(v.y, v.x);
    let law_bs = if s0 == 0.0 {
        [0.07, 0.14, 0.07]
    } else {
        [0.14, 0.07, 0.14]
    };
    let edge_law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &law_bs.map(mm),
        from_v,
    )
    .unwrap();
    let out = rounded(&body, rim, Size::law(edge_law));
    assert_eq!(out.faces().count(), 6);
    let spheres: Vec<_> = out
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Sphere(s) => Some((f, *s)),
            _ => None,
        })
        .collect();
    let [(face, sphere)] = spheres.as_slice() else {
        panic!("one sphere: {}", spheres.len());
    };
    // the corner ball, and its two sides' circle planes (the law's slope is ±0.14 there)
    let r = 0.07;
    let (c0, dc_after) = rim_ball(h, from, s0, r, 0.14);
    let (_, dc_before) = rim_ball(h, from, s0, r, -0.14);
    let after = touch_plane(c0, dc_after, r, 0.14).unwrap();
    let before = touch_plane(c0, dc_before, r, -0.14).unwrap();
    let o = sphere.frame().origin();
    let centre = [o.x, o.y, o.z];
    assert!(
        (0..3).all(|i| (centre[i] - c0[i]).abs() < 1e-12),
        "{centre:?} vs {c0:?}"
    );
    assert!((sphere.radius().mm() - r).abs() < 1e-15);
    let zone = out.resolution().zone().mm();
    let off =
        |p: [f64; 3], (n, k): ([f64; 3], f64)| (p[0] * n[0] + p[1] * n[1] + p[2] * n[2] - k).abs();
    let mut on = [false; 2];
    for u in face.uses() {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            panic!("a curve edge");
        };
        let pts: Vec<[f64; 3]> = (0..=8)
            .map(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                [p.x, p.y, p.z]
            })
            .collect();
        let worst = |plane| pts.iter().map(|&p| off(p, plane)).fold(0.0, f64::max);
        let (wa, wb) = (worst(after), worst(before));
        println!("sphere edge: off the after plane {wa:.3e}, the before plane {wb:.3e}");
        assert!(wa.min(wb) <= 1e-12, "an edge on neither circle: {wa} {wb}");
        on[usize::from(wb < wa)] = true;
        for p in pts {
            assert!(depth(p, [(c0, r)]).abs() <= 1e-12);
        }
    }
    assert_eq!(on, [true, true], "both circles bound the zone");
    // the zone's points, on meridians of the corner ball from the top's foot to the wall's
    let slant = (2.5 * 2.5 + h * h).sqrt();
    let t0 = from + core::f64::consts::TAU * s0;
    let (sin, cos) = (fmath::sin(t0), fmath::cos(t0));
    let tangent = [-sin, cos, 0.0];
    let top = [0.0, 0.0, 1.0];
    let wall = [h * cos / slant, h * sin / slant, 2.5 / slant];
    let balls: Vec<([f64; 3], f64)> = (1..20_000)
        .map(|i| f64::from(i) / 20_000.0)
        .filter(|&s| (s - s0).abs() > 1e-9)
        .map(|s| {
            let (r, dr) = law(s);
            (rim_ball(h, from, s, r, dr).0, r)
        })
        .collect();
    let mut gap = f64::INFINITY;
    for a in 1..10 {
        let a = f64::from(a) / 10.0;
        let m = {
            let w = [0, 1, 2].map(|i| top[i] * (1.0 - a) + wall[i] * a);
            let n = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
            w.map(|x| x / n)
        };
        // where the meridian cos(phi) m + sin(phi) t meets each plane, nearest phi = 0
        let meet = |(n, k): ([f64; 3], f64)| {
            let d = |x: [f64; 3]| x[0] * n[0] + x[1] * n[1] + x[2] * n[2];
            let (p, q, rhs) = (d(m), d(tangent), (k - d(c0)) / r);
            let len = (p * p + q * q).sqrt();
            let base = fmath::atan2(q, p);
            let spread = fmath::acos(rhs / len);
            [base + spread, base - spread]
                .into_iter()
                .min_by(|x, y| x.abs().total_cmp(&y.abs()))
                .unwrap()
        };
        let (pa, pb) = (meet(after), meet(before));
        gap = gap.min(r * (pa - pb).abs());
        for j in 1..10 {
            let phi = pb + (pa - pb) * f64::from(j) / 10.0;
            let p = [0, 1, 2]
                .map(|i| c0[i] + r * (fmath::cos(phi) * m[i] + fmath::sin(phi) * tangent[i]));
            let d = depth(p, balls.iter().copied());
            assert!(d > -1e-12, "a zone point inside another ball by {d}");
            // inside the cone, under its top and inside its wall
            let rho = (p[0] * p[0] + p[1] * p[1]).sqrt();
            assert!(p[2] <= h && rho <= 0.5 + (h - p[2]) * 2.5 / h);
        }
    }
    println!("the zone is {gap:.3e} wide at its narrowest meridian");
    assert!(gap > 10.0 * zone, "{gap} against the zone {zone}");
}

/// The law of the rim round: 0.07 at its start, 0.14 halfway round, 0.07 back at the start
/// (SolidCraft's case), its radius and rate in the edge fraction `s`.
fn peak_halfway(s: f64) -> (f64, f64) {
    let s = s.rem_euclid(1.0);
    if s <= 0.5 {
        (0.07 + 0.14 * s, 0.14)
    } else {
        (0.21 - 0.14 * s, -0.14)
    }
}

/// The law turned half a turn: 0.14 at the start, 0.07 halfway round.
fn dip_halfway(s: f64) -> (f64, f64) {
    let s = s.rem_euclid(1.0);
    if s <= 0.5 {
        (0.14 - 0.14 * s, -0.14)
    } else {
        (0.14 * s, 0.14)
    }
}

/// SolidCraft's `a_variable_round_peaking_halfway_round_a_cone_rim_builds_at_every_height`
/// at height 30 (row `PF2614` case 1) expects five faces; scx builds six. The law's minimum
/// is at the rim's start, on its seam, and there the union of balls has the corner ball's
/// zone between the two sides' characteristic circles, as at any law minimum: the pin finds
/// law corners only at interior knots of its skin (`find_law_corner_pieces`, `i > 0 && i <
/// last`), so it closes the round across that corner without the zone
/// (`bug:law-corner-at-seam-zone-lost`). The same law turned half a turn puts its minimum
/// halfway round, an interior corner, and builds the same zone there.
#[test]
fn a_law_minimum_on_a_rim_s_seam_keeps_the_corner_ball_s_zone() {
    law_corner_zone_is_the_union_s(30.0, 0.0, peak_halfway);
    law_corner_zone_is_the_union_s(30.0, 0.5, dip_halfway);
}

/// SolidCraft's `a_variable_round_peaking_halfway_round_a_cone_rim_builds_at_every_height`
/// (`crates/engine/src/tests.rs`, PF3018 batch B1): the peaking law at every height the app
/// test runs, 30, 300 and 1000. Each builds, checks as a solid and under the contract, takes
/// off more than the constant round of 0.07 and less than the one of 0.14 (closed forms), and
/// has six faces: the cone's three, the round's two and the law corner's ball. SolidCraft
/// expects five, the pin's count, which loses the corner ball's zone on the seam
/// (`law-corner-at-seam-zone-lost` in docs/12; truth is the union of balls, six).
#[test]
fn a_variable_round_peaking_halfway_round_a_cone_rim_builds_at_every_height() {
    for h in [30.0, 300.0, 1000.0] {
        let (body, rim, from) = cone(h);
        let before = vol(&body);
        let constant = |r: f64| before - core::f64::consts::TAU * section_moment(h, r);
        let (v07, v14) = (constant(0.07), constant(0.14));
        let law = EdgeLaw::bspline(
            Measure::Radius,
            LawRound::RollingBall,
            1,
            &[0.0, 0.0, 0.5, 1.0, 1.0],
            &[mm(0.07), mm(0.14), mm(0.07)],
            from,
        )
        .unwrap();
        let out = rounded(&body, rim, Size::law(law));
        let v = vol(&out);
        assert!(
            v14 < v && v < v07,
            "height {h}: {v} not between {v14} and {v07}"
        );
        assert_eq!(out.faces().count(), 6, "height {h}");
    }
}
