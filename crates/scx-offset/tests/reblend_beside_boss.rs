// Written for solidcorex. Apache-2.0.
//! Row `PF1875`: the round put back on a drafted cylinder's top rim beside a boss that
//! overhangs the drafted side: the draft's reblend of #25310 (`tests/draft_standing.rs`,
//! cylinder, boss at rho 15) when the boss stays on.
//!
//! A cylinder r 20 x 60 has its side drafted 3 degrees in about the bottom (the top's rim at
//! rho `20 - 60 tan 3`, 16.8555), a boss r 2.4 x 4.8 joined on the top at (15, 0), past the
//! rim, and the rim's edge left beside the boss rounded 2. The round ends on the boss's
//! cylinder carried on below the top, as `scx-blend`'s `tests/chain_end_at_boss.rs` (#4365):
//! under the boss the edge stays sharp.
//!
//! **Truth.** The cylinder drafted and rounded all round with the boss joined after is
//! `tests/draft_standing.rs`'s `CYLINDER + BOSS`, 64173.502784853. This blend leaves the
//! round's cut inside the boss's circle: in the plane through the axis, the corner between the
//! top, the drafted side and the ball (centre z 58, rho `20 - 58 tan 3 - 2 / cos 3`), each point
//! at rho weighted by the angle `2 acos((rho^2 + 15^2 - 2.4^2) / (2 15 rho))` the circle spans
//! there, integrated in polar form about the ball's centre by Gauss and Legendre (10, 20 and 40
//! nodes agree to 1e-9): 2.946800902 more. So the draft's #25310 truth needs the boss off while
//! the round goes back (the pin's `reached_features`); with the boss on, the blend is right.

#![allow(clippy::unwrap_used, clippy::panic, clippy::expect_used)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::draft_faces;
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

const THREE: f64 = PI / 60.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn post(at: [f64; 3], r: f64, h: f64) -> Brep {
    let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx))
        .unwrap()
        .body
}

/// `CYLINDER + BOSS` with the round's cut inside the boss's circle left (module docs).
const TRIMMED: f64 = 64_176.449_585_754_8;

#[test]
fn a_rim_round_beside_a_boss_over_the_drafted_side_ends_on_the_boss_wall_carried_down() {
    let c = post([0.0; 3], 20.0, 60.0);
    let side: Vec<FaceId> = c
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    let floor = Plane::new(Frame::WORLD);
    let d = with_cx(|cx| {
        draft_faces(
            &c,
            &side,
            &floor,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(THREE),
            cx,
        )
    })
    .unwrap()
    .body;
    let u = with_cx(|cx| boolean(&d, &post([15.0, 0.0, 60.0], 2.4, 4.8), BooleanOp::Union, cx))
        .unwrap()
        .body;
    // The top's rim: on z 60 past rho 16.5, not on the boss's underside (facing down).
    let underside = |f: FaceId| matches!(u.face(f).unwrap().surface(), Surface::Plane(p) if p.frame().z().z < -0.5);
    let edges: Vec<_> = u
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (p.z - 60.0).abs() < 1e-9
                    && scx_num::fmath::hypot(p.x, p.y) > 16.5
                    && e.fins().all(|n| !underside(n.face))
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 1);
    let ask = BlendAsk {
        edges,
        size: AskSize::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let b = with_cx(|cx| blend(&u, &[ask], cx)).unwrap().done.body;
    let class = with_cx(|cx| scx_check::check(&b, cx, Scope::Import))
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    let got = vol(&b);
    assert!((got / TRIMMED - 1.0).abs() < 1e-12, "{got}");
    assert_eq!(b.faces().count(), 7);
    // The boss's wall is carried down to the round's foot on the side (z 58.105).
    let wall = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 2.4).abs() < 1e-12)
        })
        .unwrap();
    let low = wall.bounding_box().unwrap().min().z;
    assert!(low < 58.2 && low > 58.0, "{low}");
}
