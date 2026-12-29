// Written for solidcorex. Apache-2.0.
//! A steep chamfer on a bore's rim whose rail stands a few resolutions past the wall beside the
//! bore (row PF11295). The rail dips past the wall's top edge by `h`; the chamfer, `0.3 + h` wide
//! and `down` deep, goes through the wall `h down / 0.3` below that edge. Where that is the
//! resolution or more the notch is cut: held as a touch the chamfer crossed the wall there.
//! Thinner, the rail touches the edge and nothing is cut.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

const TOP: f64 = 4.0;
const WALL: f64 = 1.3;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A block with a bore of radius 1 about z, its wall at `x = WALL`, the bore's seam at `seam`
/// degrees.
fn bored(seam: f64) -> Brep {
    with_cx(Proofs::Prove, |cx| {
        let corner = Frame::new(Point3::new(-5.0, -5.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&corner, [5.0 + WALL, 10.0, TOP].map(mm), cx).unwrap();
        let (s, c) = scx_num::fmath::sin_cos(seam.to_radians());
        let axis = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let tool = scx_make::cylinder(&axis, mm(1.0), mm(6.0), cx).unwrap();
        boolean(&block.body, &tool.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The chamfer of the bore's top rim, `wide` across the top and `down` the bore.
fn rim_ask(body: &Brep, wide: f64, down: f64) -> BlendAsk {
    let rim = body
        .edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { .. })
                && e.start().id() == e.end().id()
                && (e.start().point().z - TOP).abs() < 1e-9
        })
        .unwrap();
    let top = rim
        .fins()
        .map(|f| f.face)
        .find(|&f| matches!(body.face(f).unwrap().surface(), Surface::Plane(_)))
        .unwrap();
    BlendAsk {
        edges: vec![rim.id()],
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(wide),
            second: mm(down),
            along: top,
        }),
        section: Section::Chord,
    }
}

/// The rim chamfered with the rail `h` past the wall: the volume and a clean Full check, and how
/// far below the top the deepest notch in the wall goes.
fn chamfered(body: &Brep, h: f64, down: f64, proofs: Proofs) -> Option<f64> {
    let tag = format!("h {h:e} down {down} {proofs:?}");
    let wide = 0.3 + h;
    let ask = rim_ask(body, wide, down);
    let made = with_cx(proofs, |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    let out = &made.done.body;
    with_cx(Proofs::Prove, |cx| {
        let full = scx_check::check(out, cx, scx_check::Scope::Full).unwrap();
        assert!(full.is_clean(), "{tag}: {full:?}");
    });
    // what the bore and the cone take; the cone's part past the wall is under h^1.5 down, 1e-7
    let r = 1.0 + wide;
    let taken = core::f64::consts::PI * ((TOP - down) + down * (1.0 + r + r * r) / 3.0);
    let volume = scx_mass::volume(
        out,
        scx_mass::RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = (5.0 + WALL) * 10.0 * TOP - taken;
    assert!((volume - want).abs() < 1e-7, "{tag}: {volume} for {want}");
    out.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } if !matches!(curve, scx_curve::Curve::Line(_)) => {
                let p = curve.point(interval.mid());
                ((p.x - WALL).abs() < 1e-7).then_some(TOP - p.z)
            }
            _ => None,
        })
        .max_by(f64::total_cmp)
}

#[test]
fn a_chamfer_that_goes_through_the_wall_is_cut_there() {
    for seam in [90.0, 200.0] {
        let body = bored(seam);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (h, down) in [
                (1e-5, 1.0),
                (5e-6, 1.0),
                (5e-6, 2.0),
                (2e-6, 3.5),
                (2e-5, 1.0),
            ] {
                let deep = chamfered(&body, h, down, proofs);
                let want = h * down / 0.3;
                assert!(
                    deep.is_some_and(|d| (d - want).abs() < 1e-3 * want),
                    "seam {seam} h {h:e} down {down} {proofs:?}: {deep:?} for {want:e}"
                );
            }
        }
    }
}

#[test]
fn a_chamfer_through_the_wall_by_less_than_the_resolution_touches_it() {
    let body = bored(90.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (h, down) in [(1e-6, 1.0), (2e-6, 1.0), (5e-6, 0.3), (1e-6, 2.0)] {
            assert_eq!(
                chamfered(&body, h, down, proofs),
                None,
                "h {h:e} down {down}"
            );
        }
    }
}

/// The rail's own vertex in the dip: met on either side of it, one touch.
#[test]
fn a_rail_that_dips_past_the_wall_at_its_own_vertex_touches_it_there() {
    let body = bored(0.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for down in [0.3, 1.0, 2.0] {
            assert_eq!(chamfered(&body, 5e-7, down, proofs), None, "down {down}");
        }
    }
}

/// Two walls beside the bore, the chamfer's rail a millionth past each: refused in the end, as the
/// finished body still goes through a wall. With less and less work allowed it runs out of
/// budget, and no size of budget gives the body that main gave.
#[test]
fn a_test_of_the_wall_cut_short_gives_no_body() {
    let body = between_walls(0.0);
    let ask = rim_ask(&body, 0.3 + 1e-6, 3.5);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = |limit: u64| {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs).with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend_with(
                &body,
                core::slice::from_ref(&ask),
                &BlendOptions::default(),
                &mut cx,
            )
        };
        let short = |limit: u64| {
            made(limit).is_err_and(|e| e.kind() == scx_num::error::ErrorKind::Exhausted)
        };
        let whole = 1 << 40;
        assert!(made(whole).is_err(), "{proofs:?}");
        assert!(!short(whole) && short(0), "{proofs:?}");
        let (mut under, mut over) = (0, whole);
        while over - under > 1 {
            let mid = under + (over - under) / 2;
            *(if short(mid) { &mut under } else { &mut over }) = mid;
        }
        // the first budget that is an answer, and more: the refusal, and never the body
        for more in [0, 1, 10, 100, 500, 1000, 2000, 4000] {
            assert!(made(over + more).is_err(), "{proofs:?}: {more} past {over}");
        }
        for less in [1, 2, 10, 100, 500, 1000, 2000, 4000] {
            let limit = over.saturating_sub(less);
            assert!(made(limit).is_err(), "{proofs:?}: {less} short of {over}");
        }
    }
}

/// A block 2.6 wide with the bore between its two walls, the bore's seam at `seam` degrees.
fn between_walls(seam: f64) -> Brep {
    with_cx(Proofs::Prove, |cx| {
        let corner = Frame::new(Point3::new(-WALL, -5.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&corner, [2.0 * WALL, 10.0, TOP].map(mm), cx).unwrap();
        let (s, c) = scx_num::fmath::sin_cos(seam.to_radians());
        let axis = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let tool = scx_make::cylinder(&axis, mm(1.0), mm(6.0), cx).unwrap();
        boolean(&block.body, &tool.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// A notch a hair (3e-10) under the resolution is held, and the crossing test cannot tell it
/// from its allowance: the body stands and its report says so, under Prove too. A chamfer clear
/// of the walls says nothing.
#[test]
fn a_wall_not_proved_clear_is_a_warning_in_every_mode() {
    for seam in [90.0, 200.0] {
        let body = between_walls(seam);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (h, warned) in [(1e-5, true), (-0.01, false), (-0.2, false)] {
                let ask = rim_ask(&body, 0.3 + h, 0.3);
                let made = with_cx(proofs, |cx| {
                    blend_with(&body, &[ask], &BlendOptions::default(), cx)
                })
                .unwrap();
                let wall = |w: &Warning| matches!(w.kind, WarningKind::Sampled { owed } if owed == Owed::WallBeside);
                let told = made.done.report.warnings.iter().any(wall);
                assert_eq!(told, warned, "seam {seam} h {h:e} {proofs:?}");
            }
        }
    }
}
