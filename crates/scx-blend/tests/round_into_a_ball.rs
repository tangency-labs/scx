// Written for solidcorex. Apache-2.0.
//! Rounds and chamfers of a box's edge that end on a ball standing out of the box's side, cut
//! through its middle (rows PF9539, PF9540). Each volume is the integral of the edge's length up to
//! the ball.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_PI_2;

use crate::sc::b3::{block, close, edge_at, full_clean, mm, union, vol, with_cx};
use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, SurfaceExtension, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath::sin_cos;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const GAUSS: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (0.906_179_845_938_664, 0.236_926_885_056_189_08),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
];

/// What a round or a chamfer of `r` takes off the edge `(40, 0, 0)` to `(40, 8, 0)`, the edge's
/// length `to(u, w)` at `u` behind the side and `w` above the foot.
fn taken(r: f64, round: bool, to: impl Fn(f64, f64) -> f64) -> f64 {
    let mut sum = 0.0;
    for i in 0..12 {
        for (x, wx) in GAUSS {
            let h = FRAC_PI_2 / 12.0;
            let a = h * (f64::from(i) + 0.5 * (x + 1.0));
            // the section's foot at `u`, `u` running so that the round's is smooth
            let (u, du, top) = if round {
                let (s, c) = sin_cos(a);
                (r * (1.0 - c), r * s, r * (1.0 - s))
            } else {
                (r * a / FRAC_PI_2, r / FRAC_PI_2, r * (1.0 - a / FRAC_PI_2))
            };
            for (y, wy) in GAUSS {
                sum += 0.25 * h * top * wx * wy * du * to(u, 0.5 * top * (y + 1.0));
            }
        }
    }
    sum
}

/// `b` with its edge at `(40, 4, 0)` rounded or chamfered by `r`, Full-clean and less by `want`.
fn blended(b: &Brep, r: f64, round: bool, how: SurfaceExtension, proofs: Proofs, want: f64) {
    let what = format!("round {round} {r}, {how:?}, {proofs:?}");
    let ask = BlendAsk {
        edges: vec![edge_at(b, Point3::new(40.0, 4.0, 0.0))],
        size: if round {
            Size::Radius(mm(r))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(r)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    };
    let opts = BlendOptions {
        surface_extension: how,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let nets = b
        .faces()
        .any(|f| matches!(f.surface(), scx_surface::Surface::Nurbs(_)));
    let settings = Settings::new()
        .with_geometry_promotion_disabled(nets)
        .with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(b, &[ask], &opts, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body;
    full_clean(&out, &what);
    close(vol(b) - vol(&out), want, 1e-6, &what);
}

fn twin(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// The box 40 x 40 x 20 and the upper half of the ball of radius 12 about (40, 20, 0).
fn box_and_dome() -> Brep {
    let ball = with_cx(|cx| {
        let f = Frame::new(Point3::new(40.0, 20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        scx_make::sphere(&f, mm(12.0), cx).unwrap().body
    });
    let clip = block([0.0, -10.0, 0.0], [90.0, 70.0, 40.0]);
    let dome = with_cx(|cx| {
        boolean(&ball, &clip, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    });
    union(&block([0.0; 3], [40.0, 40.0, 20.0]), &dome)
}

fn to_the_ball(u: f64, w: f64) -> f64 {
    20.0 - (144.0 - u * u - w * w).sqrt()
}

/// Row PF9539. The round's end piece on the ball and the wall lie on either side of the plane
/// `x = 40`, and their edges touch on it at the round's far rail. A round of 11 was built until
/// two faces on one sphere had to be proved apart from those edges alone.
#[test]
fn a_round_into_a_dome_ends_on_it_where_its_edges_touch() {
    let b = box_and_dome();
    for (r, volume) in [(7.25, 94.562_647), (11.0, 231.681_166)] {
        let want = taken(r, true, to_the_ball);
        close(want, volume, 1e-6, "the integral");
        for (how, proofs) in [
            (SurfaceExtension::Tangent, Proofs::Prove),
            (SurfaceExtension::Tangent, Proofs::Sample),
            (SurfaceExtension::Follow, Proofs::Prove),
        ] {
            blended(&b, r, true, how, proofs, want);
        }
    }
}

/// Row PF9540. The dome's net is carried on below its foot for the blend's end, and stops at its
/// pole: carried on past it, the pole stood inside the wall's net.
#[test]
fn a_domes_net_is_not_carried_past_its_pole() {
    let b = twin(&box_and_dome());
    for (r, round, proofs) in [
        (4.0, true, Proofs::Prove),
        (4.0, false, Proofs::Sample),
        (9.0, true, Proofs::Sample),
        (9.0, false, Proofs::Prove),
    ] {
        let want = taken(r, round, to_the_ball);
        blended(&b, r, round, SurfaceExtension::Follow, proofs, want);
    }
}
