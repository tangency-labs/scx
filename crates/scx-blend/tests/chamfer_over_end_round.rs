// Written for solidcorex. Apache-2.0.
//! A chamfer wider than the small round its edge ends at (rows PF8366, PF9007): it takes the
//! round's end whole and is cut by the wall beyond. The round's cylinder crosses the flat face
//! in a whole circle of its radius, which the chamfer's rail, more than its diameter in, never
//! meets. Whether that was read as passing over the end face hung on the edge's length, so the
//! chamfer was refused at some positions of a wall and built at others.
//!
//! The volumes are integrals over the chamfer's triangle of the part's length there.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_4, SQRT_2};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under both proof modes.
fn modes(f: impl Fn(&mut Cx<'_>)) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    }
}

/// The volume of `b`, a clean solid.
fn volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == Class::Solid, "{c:?}");
    let accuracy = scx_mass::RelAccuracy::new(1e-11).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::volume(b, accuracy, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// The plane face square to `n` at `at` along it.
fn flat(b: &Brep, n: Vec3, at: f64) -> FaceId {
    let on = |s: &Surface| {
        matches!(s, Surface::Plane(p) if p.frame().z().as_vec().dot(n).abs() > 0.999_999
            && ((p.frame().origin() - Point3::ORIGIN).dot(n) - at).abs() < 1e-7)
    };
    b.faces().find(|f| on(f.surface())).unwrap().id()
}

fn between(b: &Brep, f: FaceId, g: FaceId) -> EdgeId {
    let has = |e: &scx_brep::Edge<'_>, f| e.fins().any(|n| n.face == f);
    b.edges().find(|e| has(e, f) && has(e, g)).unwrap().id()
}

fn chamfer(d: f64) -> (Size, Section) {
    (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
}

const fn round(r: Length) -> (Size, Section) {
    (Size::Radius(r), Section::Circle)
}

/// `edges` of `b` blended, `ids` followed, the new face added to them.
fn put(
    b: &Brep,
    edges: Vec<EdgeId>,
    (size, section): (Size, Section),
    ids: &mut Vec<FaceId>,
    cx: &mut Cx<'_>,
) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let made = blend_with(b, &[ask], &options, cx).unwrap();
    for id in ids.iter_mut() {
        *id = *made.done.changes.faces.kept(*id).first().unwrap();
    }
    ids.push(made.made.first().unwrap().face());
    made.done.body
}

/// The integral of `f` from `a` to `b`, smooth inside and with square-root ends at most.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: u32 = 4000;
    // Simpson's rule in s, x = a + (b - a)(3 s^2 - 2 s^3)
    let at = |i: u32| {
        let s = f64::from(i) / f64::from(N);
        f(a + (b - a) * s * s * (3. - 2. * s)) * 6. * s * (1. - s)
    };
    let inner: f64 = (1..N).map(|i| at(i) * f64::from(2 + 2 * (i % 2))).sum();
    (b - a) * (at(0) + inner + at(N)) / (3. * f64::from(N))
}

/// How far in from its first face a round of radius `r` between two square faces starts, `u` in
/// from the second.
fn past_round(r: f64, u: f64) -> f64 {
    if u < r {
        r - (r * r - (r - u) * (r - u)).max(0.).sqrt()
    } else {
        0.
    }
}

/// A post of radius 11 and height 17 cut flat at `x = -d`, its rim and the flat's upright edge on
/// the side `sign` of y rounded 0.3: the body, its flat and its foot.
fn post(d: f64, sign: f64, cx: &mut Cx<'_>) -> (Brep, Vec<FaceId>) {
    let bar = scx_make::cylinder(&Frame::WORLD, mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(-d, -22., -1.), Vec3::Z, Vec3::X).unwrap();
    let half = scx_make::block(&at, [mm(44.), mm(44.), mm(19.)], cx)
        .unwrap()
        .body;
    let b = boolean(&bar, &half, BooleanOp::Intersect, cx).unwrap().body;
    let y = sign * (121. - d * d).sqrt();
    let corner = |p: Point3| (p.x + d).abs() < 1e-7 && (p.y - y).abs() < 1e-7;
    let edges = b
        .edges()
        .filter(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            let rim =
                |p: Point3| (p.z - 17.).abs() < 1e-7 && (fmath::hypot(p.x, p.y) - 11.).abs() < 1e-7;
            let arc = matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            );
            (arc && rim(p) && rim(q)) || (corner(p) && corner(q))
        })
        .map(scx_brep::Edge::id)
        .collect();
    let mut ids = vec![flat(&b, Vec3::X, -d), flat(&b, Vec3::Z, 0.)];
    let b = put(&b, edges, round(mm(0.3)), &mut ids, cx);
    (b, ids)
}

/// What a chamfer of `c`, at least 0.3, on the foot of the flat of [`post`] takes away.
fn off_post(d: f64, c: f64) -> f64 {
    let r = 0.3;
    let centre = ((11. - r) * (11. - r) - (d - r) * (d - r)).sqrt();
    let wall = |u: f64| (121. - (u - d) * (u - d)).sqrt();
    // the round runs from the flat to where it touches the wall
    let touch = (r - d) * 11. / (11. - r) + d;
    let rounded = |u: f64| centre + (r * r - (u - r) * (u - r)).max(0.).sqrt();
    integral(|u| (c - u) * (rounded(u) + wall(u)), 0., touch)
        + integral(|u| (c - u) * 2. * wall(u), touch, c)
}

#[test]
fn a_chamfer_on_a_posts_foot_passes_the_small_round_beside_it_at_every_flat() {
    modes(|cx| {
        let sizes = [8.4, 8.45, 8.5, 8.55, 8.7, 10.2].map(|d| (d, 1., 0.8));
        // the round's diameter is 0.6: no size over it is too large
        let wider = [(8.5, 1., 0.6001), (8.5, 1., 1.5), (8.5, -1., 0.8)];
        for (d, sign, c) in sizes.into_iter().chain(wider) {
            let (b, mut ids) = post(d, sign, cx);
            let foot = between(&b, ids[0], ids[1]);
            let made = put(&b, vec![foot], chamfer(c), &mut ids, cx);
            let off = volume(&b, cx) - volume(&made, cx);
            assert!((off - off_post(d, c)).abs() < 1e-7, "{d} {sign} {c}: {off}");
            assert_eq!(made.faces().len(), 7);
        }
    });
}

/// A block from `(lo, lo, 0)` to `(20, 20, 20)`, its top edge at `x = lo` chamfered 4 and the edge
/// between that chamfer and the wall `y = lo` rounded 0.25, then its top edge at `y = lo`
/// chamfered `d`.
fn block(lo: f64, d: f64, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(lo, lo, 0.), Vec3::Z, Vec3::X).unwrap();
    let b = scx_make::block(&at, [mm(20. - lo), mm(20. - lo), mm(20.)], cx)
        .unwrap()
        .body;
    let mut ids = vec![
        flat(&b, Vec3::X, lo),
        flat(&b, Vec3::Y, lo),
        flat(&b, Vec3::Z, 20.),
    ];
    let e = between(&b, ids[0], ids[2]);
    let b = put(&b, vec![e], chamfer(4.), &mut ids, cx);
    let e = between(&b, ids[1], ids[3]);
    let b = put(&b, vec![e], round(mm(0.25)), &mut ids, cx);
    let e = between(&b, ids[1], ids[2]);
    put(&b, vec![e], chamfer(d), &mut ids, cx)
}

/// The volume of [`block`]. `s` in from the first chamfer the rounded corner is `4 sqrt(2) + 2 s`
/// long; `u` in from the wall and `w` down, the last chamfer's prism starts `4 - w` in, and
/// further by the round.
fn block_volume(lo: f64, d: f64) -> f64 {
    let (side, c, r) = (20. - lo, 4., 0.25);
    let area = (1. - FRAC_PI_4) * r * r;
    let centroid = r * (5. / 6. - FRAC_PI_4) / (1. - FRAC_PI_4);
    let before = side * side * 20. - c * c / 2. * side - area * c * SQRT_2 - 2. * area * centroid;
    let off = |u: f64| (side - c - SQRT_2 * past_round(r, u)) * (d - u) + (d - u) * (d - u) / 2.;
    before - integral(off, 0., r) - integral(off, r, d)
}

#[test]
fn a_chamfer_beside_a_rounded_chamfer_builds_wherever_the_walls_stand() {
    modes(|cx| {
        for (lo, d) in [(0.1, 1.), (0.1, 2.), (0.15, 1.), (0., 1.), (-0.1, 2.)] {
            let made = block(lo, d, cx);
            let (got, want) = (volume(&made, cx), block_volume(lo, d));
            assert!((got - want).abs() < 1e-6, "{lo} {d}: {got} {want}");
            assert_eq!(made.faces().len(), 9);
        }
    });
}
