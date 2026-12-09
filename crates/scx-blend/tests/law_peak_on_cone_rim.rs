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
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::blend::{LawRound, Measure, Section};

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
