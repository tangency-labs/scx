// Written for solidcorex. Apache-2.0.
//! A round past a corner rounded smaller is the smaller ball rolled along the crease of the
//! larger rounds (row `PF7558`), against volumes and ball places found outside the kernel
//! (`scx_testkit::tight_corner`).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{Region, Segment};
use scx_testkit::tight_corner::{holds, off_ball};

use crate::sc::vol;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The walls' length from the corner, and the solid's or the pocket's depth.
const WALL: f64 = 40.0;
const DEEP: f64 = 20.0;

/// A kite's prism, its corner on the z axis between two walls [`WALL`] long that turn by `turn`,
/// its other two walls square to them: standing from `z = -DEEP` to its top at 0, or a pocket of
/// it in a block, floor at `z = -DEEP`.
fn cornered(turn: f64, pocket: bool) -> Brep {
    let half = (PI - turn) / 2.0;
    let (c, s) = (fmath::cos(half), fmath::sin(half));
    let p = [
        Point2::new(0.0, 0.0),
        Point2::new(WALL * c, -WALL * s),
        Point2::new(WALL / c, 0.0),
        Point2::new(WALL * c, WALL * s),
    ];
    let sides = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    let f = Frame::new(Point3::new(0.0, 0.0, -DEEP), Vec3::Z, Vec3::X).unwrap();
    with(Proofs::Prove, |cx| {
        let rise = if pocket { 2.0 * DEEP } else { DEEP };
        let span = scx_make::Span::new(mm(0.0), mm(rise));
        let prism = scx_make::extrude(&region, &f, span, cx).unwrap().body;
        if !pocket {
            return prism;
        }
        let f = Frame::new(Point3::new(-10.0, -100.0, -2.0 * DEEP), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&f, [mm(200.0), mm(200.0), mm(2.0 * DEEP)], cx).unwrap();
        boolean(&block.body, &prism, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The edges of `b` both of whose ends, and one of them, answer `all` and `one`.
fn found(b: &Brep, all: impl Fn(Point3) -> bool, one: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let p = e.ends().map(|v| b.vertex(v).unwrap().point());
            p.iter().all(|&p| all(p)) && p.iter().any(|&p| one(p))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// How far the points of the corner's own face stand off the ball, the farthest inside and out:
/// the net face whose middle is between the two walls' rounds.
fn off(b: &Brep, [big, small, turn]: [f64; 3], base: f64, pocket: bool) -> Option<[f64; 2]> {
    let local = |p: Point3| [p.x, p.y, if pocket { p.z - base } else { base - p.z }];
    let points = |f: &scx_brep::Face, n: u32| -> Option<Vec<[f64; 3]>> {
        let uv = f.uv_box()?;
        let at = |i: u32| f64::from(i) / f64::from(n);
        Some(
            (0..=n)
                .flat_map(|i| (0..=n).map(move |j| (i, j)))
                .map(|(i, j)| {
                    local(f.surface().point(Point2::new(
                        uv.x_min() + uv.x_length() * at(i),
                        uv.y_min() + uv.y_length() * at(j),
                    )))
                })
                .collect(),
        )
    };
    let far = big / fmath::cos(turn / 2.0);
    let own = b.faces().find(|f| {
        matches!(f.surface(), Surface::Nurbs(_))
            && points(f, 4).is_some_and(|p| {
                p.iter().all(|&[x, y, z]| {
                    x < far * 1.001
                        && y.abs() < big
                        && z > -1e-3 * big
                        && z < 1.001 * big
                        && off_ball(big, small, turn, [x, y, z]).abs() < 0.05 * big
                })
            })
    })?;
    let mut most = [0.0_f64; 2];
    for p in points(&own, 24)? {
        let d = off_ball(big, small, turn, p);
        most = [most[0].min(d), most[1].max(d)];
    }
    Some(most)
}

/// Both senses of the corner, each made first and with the pair in one blend, in both modes: the
/// volume the ball leaves, clean, and the corner's face on the ball.
fn the_ball(corners: &[(f64, f64, f64)]) {
    let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions::default();
    let axis = |p: Point3| fmath::hypot(p.x, p.y) < 1e-6;
    let mut wrong = Vec::new();
    for &(big, small, deg) in corners {
        let half = deg.to_radians() / 2.0;
        let tan = fmath::sin(half) / fmath::cos(half);
        for pocket in [false, true] {
            let base = if pocket { -DEEP } else { 0.0 };
            let flat = |p: Point3| (p.z - base).abs() < 1e-6;
            let sharp = cornered(2.0 * half, pocket);
            let plain = (1.0 - PI / 4.0) * big * big;
            let held = small * small * (tan - half) * DEEP
                + 2.0 * plain * (WALL - big * tan)
                + holds(big, small, 2.0 * half);
            let truth = vol(&sharp) + if pocket { held } else { -held };
            let b = &sharp;
            let modes = [Proofs::Sample, Proofs::Prove];
            for (proofs, once) in modes.into_iter().flat_map(|p| [(p, true), (p, false)]) {
                let what =
                    format!("R {big} r {small} turn {deg} pocket {pocket} {proofs:?} once {once}");
                let said = with(proofs, |cx| {
                    let up = found(b, axis, axis);
                    let done = if once {
                        let asks = [ask(found(b, flat, axis), big), ask(up, small)];
                        blend_with(b, &asks, &opts, cx)
                    } else {
                        blend_with(b, &[ask(up, small)], &opts, cx).and_then(|one| {
                            let one = one.done.body;
                            let near = |p: Point3| fmath::hypot(p.x, p.y) < 6.0 * small;
                            blend_with(&one, &[ask(found(&one, flat, near), big)], &opts, cx)
                        })
                    };
                    let done = done
                        .map_err(|e| format!("{e:?}").chars().take(160).collect::<String>())?
                        .done
                        .body;
                    let clean = scx_check::check(&done, cx, scx_check::Scope::Full)
                        .unwrap()
                        .is_clean();
                    let far = off(&done, [big, small, 2.0 * half], base, pocket);
                    Ok::<_, String>((vol(&done) - truth, clean, far, done.faces().count()))
                });
                let right = said.as_ref().is_ok_and(|(v, clean, far, _)| {
                    *clean
                        && v.abs() < 1e-9 * truth
                        && far.is_some_and(|[a, b]| a > -1e-9 * big && b < 1e-9 * big)
                });
                if !right {
                    wrong.push(format!("{what}: {said:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn a_larger_round_past_a_smaller_square_corner_is_the_smaller_ball() {
    the_ball(&[(0.5, 0.3, 90.0), (5.0, 2.0, 90.0), (5.0, 4.0, 90.0)]);
}

#[test]
fn a_larger_round_past_a_smaller_blunt_or_sharp_corner_is_the_smaller_ball() {
    the_ball(&[(5.0, 2.0, 60.0), (5.0, 2.0, 120.0), (2.0, 0.5, 135.0)]);
}

/// The corners the pin's patch is farthest off: up to 0.13 mm.
#[test]
fn a_larger_round_past_a_thin_wedge_is_the_smaller_ball() {
    the_ball(&[(2.0, 1.0, 135.0), (2.0, 0.5, 150.0), (2.0, 1.0, 150.0)]);
}
