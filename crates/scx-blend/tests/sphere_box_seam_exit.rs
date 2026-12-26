// Written for solidcorex. Apache-2.0.
//! Rows `PF7074` and `PF7073` (case-lab reports, `sphere_box`): a box 10 by 10 standing on a ball
//! of radius 10, every edge rounded 3, turned about the ball's axis. The ball's seam runs down
//! to the junction. It parts only the ball's parameters, so the body is one body at every
//! angle: the round of a side, or of an upright edge's foot, that the seam comes to is one face,
//! and the seam ends on that face's rail, whichever round's rail it crosses on its way out:
//! - its foot under a side's flat part, near its middle: that side's own rail;
//! - its foot under a side short of the corner (tan of the angle past 1/4, where the seam misses
//!   the side's rail): the corner's rail;
//! - its foot under the corner (tan past 2/5): the corner's rail.
//!
//! The control is the same body with the ball's poles turned level, its seam nowhere near.
//! The volume was derived apart from the kernels (row `PF7074`): 4675.087043517724.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

const TRUTH: f64 = 4_675.087_043_517_724;
/// The ball's radius, half the box's side, and the heights of its bottom and top.
const R: f64 = 10.0;
const A: f64 = 5.0;
const TOP: f64 = 15.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The ball at `(x, 0, 0)`, its poles up or level, united with the box turned by `deg`.
fn body(deg: f64, x: f64, level: bool, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let o = Point3::new(x, 0.0, 0.0);
        let ball = if level {
            Frame::new(o, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, -1.0)).unwrap()
        } else {
            Frame::new(o, Vec3::Z, Vec3::new(1.0, 0.0, 0.0)).unwrap()
        };
        let ball = sphere(&ball, mm(R), cx).unwrap().body;
        let bottom = (R * R - 2.0 * A * A).sqrt() - 2.0;
        let (s, c) = fmath::sin_cos(deg.to_radians());
        let at = Point3::new(x - A * c + A * s, -A * s - A * c, bottom);
        let at = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let size = [mm(2.0 * A), mm(2.0 * A), mm(TOP - bottom)];
        let stood = block(&at, size, cx).unwrap().body;
        boolean(&ball, &stood, BooleanOp::Union, cx).unwrap().body
    })
}

/// Every edge between two faces: all but the ball's seam and the box's hidden part.
fn edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let on: Vec<_> = e.fins().map(|f| f.face).collect();
            matches!(on[..], [a, b] if a != b)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The body rounded 3, held to a clean check and the volume.
fn rounded(deg: f64, x: f64, level: bool, proofs: Proofs) -> Brep {
    let name = format!("{deg} degrees, x {x}, level {level}, {proofs:?}");
    let sharp = body(deg, x, level, proofs);
    let asks = [BlendAsk {
        edges: edges(&sharp),
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    }];
    let out = with_cx(proofs, |cx| {
        blend_with(&sharp, &asks, &BlendOptions::default(), cx)
    })
    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
    .done
    .body;
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(found.list.is_empty(), "{name}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{name}: {:?}", found.undecided);
    let got = volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // the corners' rounds are nets within the resolution, 1e-5, of the rolling ball's surface
    // at the most, over their area of about 80
    assert!((got - TRUTH).abs() <= 1e-5, "{name}: {got}");
    out
}

/// One face to each of the control's, whatever the angle.
fn one_body(angles: &[f64], x: f64, proofs: Proofs) {
    let control = rounded(0.0, 0.0, true, proofs).faces().count();
    assert_eq!(control, 26);
    for &deg in angles {
        let out = rounded(deg, x, false, proofs);
        assert_eq!(
            out.faces().count(),
            control,
            "{deg} degrees, x {x}, {proofs:?}"
        );
    }
}

#[test]
fn the_seam_leaves_across_its_own_sides_round() {
    one_body(&[0.0, 5.0, 14.0], 0.0, Proofs::Sample);
}

#[test]
fn the_seam_leaves_across_the_next_round() {
    // 285 is the report's; its mirror image and the middle of the band
    one_body(&[14.1, 15.0, 17.0, 18.5, 285.0], 0.0, Proofs::Sample);
}

#[test]
fn the_seam_leaves_where_the_ball_has_left_the_flat() {
    one_body(&[18.9, 20.0, 21.7, 290.0], 0.0, Proofs::Sample);
}

#[test]
fn the_seam_under_a_corner_parts_no_round() {
    one_body(&[21.9, 25.0, 45.0, 60.0, 300.0], 0.0, Proofs::Sample);
}

#[test]
fn the_same_body_far_out() {
    one_body(&[10.0, 15.0, 20.0, 45.0], 2000.0, Proofs::Sample);
}

#[test]
fn the_same_body_proved() {
    one_body(&[0.0, 15.0, 20.0, 45.0, 285.0], 0.0, Proofs::Prove);
}

/// Rows `PF7311` and `PF7559`: the body's NURBS twin, geometry promotion disabled. The ball's net
/// closes and records no period; its seam is a seam all the same, and leaves across the rail it
/// crosses. (Read as a slit, it was left out: `Trim` at 15 and 285 degrees, `Loop` at 20 and 290.)
/// 26 faces, the body's own still nets, Full-clean, and the one volume.
fn twin(angles: &[f64], proofs: Proofs) {
    let run = |f: &mut dyn FnMut(&mut Cx<'_>) -> Brep| {
        let doc = Document::default();
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    };
    for &deg in angles {
        let name = format!("{deg} degrees, {proofs:?}");
        let sharp = body(deg, 0.0, false, proofs);
        let sharp = scx_bodyq::nurbs_twin(&sharp, &[]).unwrap().body;
        let asks = [BlendAsk {
            edges: edges(&sharp),
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        }];
        let out = run(&mut |cx| {
            let out = blend_with(&sharp, &asks, &BlendOptions::default(), cx)
                .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                .done
                .body;
            let found = scx_check::check(&out, cx, Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{name}: {:?}", found.list);
            assert!(found.undecided.is_empty(), "{name}: {:?}", found.undecided);
            out
        });
        assert_eq!(out.faces().count(), 26, "{name}");
        assert!(
            sharp.faces().all(|f| out
                .face(f.id())
                .is_none_or(|g| matches!(g.surface(), Surface::Nurbs(_)))),
            "{name}: a face was promoted"
        );
        let got = volume(
            &out,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        // every round is a net within the resolution, 1e-5, of the rolling ball's surface, over
        // no more than the body's whole area of 1424 mm2
        assert!((got - TRUTH).abs() <= 1424.0 * 1e-5, "{name}: {got}");
    }
}

#[test]
fn the_seam_of_the_nurbs_twin_leaves_across_the_rail_it_crosses() {
    twin(&[14.0, 15.0, 20.0, 285.0, 290.0], Proofs::Sample);
}

#[test]
fn the_seam_of_the_nurbs_twin_under_a_corner() {
    twin(&[25.0, 45.0, 60.0], Proofs::Sample);
}

/// What a bore of radius 1 along +X from x 3, its mouth on the ball rounded 1, takes: a solid of
/// revolution. The rolling ball's middle is 2 from the axis, at height `h`, and touches the ball
/// where its radius from the axis is `2 R / (R - 1)`.
fn bored() -> f64 {
    let turn = 2.0 * core::f64::consts::PI;
    let ball = |q: f64| (R * R - q * q).sqrt();
    let (mid, h) = (2.0, ((R - 1.0) * (R - 1.0) - 4.0).sqrt());
    let bore = turn * ((R * R * R - ball(1.0) * ball(1.0) * ball(1.0)) / 3.0 - 1.5);
    // over the ball's section, by the angle about its middle from the bore's wall
    let last = fmath::acos(mid - mid * R / (R - 1.0));
    let n = 2000_i32;
    let step = last / f64::from(n);
    let round: f64 = (0..=n)
        .map(|k| {
            let (sin, cos) = fmath::sin_cos(step * f64::from(k));
            let q = mid - cos;
            let w = match k {
                0 => 1.0,
                k if k == n => 1.0,
                k if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * turn * q * (ball(q) - h - sin) * sin
        })
        .sum::<f64>()
        * step
        / 3.0;
    bore + round
}

/// The seam's exit and, on the same piece of it, a hole the same blend leaves (row `PF7087`): a
/// bore beside the seam, clear of it, whose mouth's round runs over it. The seam ends at the
/// corner's rail above and is cut where it passes the round below.
#[test]
fn an_exit_above_a_round_that_cuts_the_same_seam() {
    let seam = 8.0_f64;
    for (deg, proofs) in [
        (285.0, Proofs::Sample),
        (15.0, Proofs::Sample),
        (20.0, Proofs::Sample),
        (285.0, Proofs::Prove),
    ] {
        let sharp = with_cx(proofs, |cx| {
            let (s, c) = fmath::sin_cos(seam.to_radians());
            let o = Point3::new(0.0, 0.0, 0.0);
            let ball = Frame::new(o, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
            let ball = sphere(&ball, mm(R), cx).unwrap().body;
            let bottom = (R * R - 2.0 * A * A).sqrt() - 2.0;
            let (s, c) = fmath::sin_cos((deg + seam).to_radians());
            let at = Point3::new(-A * c + A * s, -A * s - A * c, bottom);
            let at = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
            let stood = block(&at, [mm(2.0 * A), mm(2.0 * A), mm(TOP - bottom)], cx)
                .unwrap()
                .body;
            let whole = boolean(&ball, &stood, BooleanOp::Union, cx).unwrap().body;
            let at = Frame::new(Point3::new(3.0, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
            let bore = cylinder(&at, mm(1.0), mm(10.0), cx).unwrap().body;
            boolean(&whole, &bore, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        let on_bore = |e: &EdgeId| {
            let e = sharp.edge(*e).unwrap();
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().z.abs() < 1.5 && v.point().x > 0.0)
        };
        let (bore, rest): (Vec<_>, Vec<_>) = edges(&sharp).into_iter().partition(on_bore);
        let mouth = bore
            .into_iter()
            .filter(|&e| sharp.edge(e).unwrap().start().point().x > 5.0)
            .collect();
        let ask = |edges, r| BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let asks = [ask(rest, 3.0), ask(mouth, 1.0)];
        let name = format!("{deg} degrees, {proofs:?}");
        let out = with_cx(proofs, |cx| {
            blend_with(&sharp, &asks, &BlendOptions::default(), cx)
        })
        .unwrap_or_else(|e| panic!("{name}: {e:?}"))
        .done
        .body;
        let found = with_cx(proofs, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert!(found.list.is_empty(), "{name}: {:?}", found.list);
        assert!(found.undecided.is_empty(), "{name}: {:?}", found.undecided);
        // the bore's wall, its end and its mouth's round
        assert_eq!(out.faces().count(), 26 + 3, "{name}");
        // the pieces of the ball's seam: from the corner's rail to the round, and on to the pole
        let pieces = out
            .edges()
            .filter(|e| {
                let on: Vec<_> = e.fins().map(|f| f.face).collect();
                matches!(on[..], [a, b] if a == b
                    && matches!(out.face(a).unwrap().surface(), Surface::Sphere(s)
                        if s.radius().mm() > 9.0))
            })
            .count();
        assert_eq!(pieces, 2, "{name}");
        let got = volume(
            &out,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let truth = TRUTH - bored();
        assert!((got - truth).abs() <= 2e-5, "{name}: {got}, truth {truth}");
    }
}
