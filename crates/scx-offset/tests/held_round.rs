// Written for solidcorex. Apache-2.0.
//! A face that is a round held on an edge (issue #4362), in a body: its ball is not of the size its
//! blend asks, and touches one support only. Offset and thickened it goes by what it is, a strip of
//! a cylinder here, and it is recognised as no fillet.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, Thicken, thicken};
use scx_surface::blend::{Blend, BlendNet, HoldLine, HoldSection, Section, Side, Size, Support};
use scx_surface::{BlendSurface, Definition, Plane, Procedural, Surface};

/// The ball between the floor z = 0, touched at y = 1.5, and the edge y = 0, z = 2.
const R: f64 = 1.5625;

/// The angle between its two contacts: from straight down to (-1.5, 2 - R) from its centre.
fn turn() -> f64 {
    core::f64::consts::FRAC_PI_2 + fmath::atan2(2.0 - R, 1.5)
}

/// The net of that round, 10 long, its edge at `v` = 1.
fn net() -> NurbsSurface<3> {
    let half = 0.5 * turn();
    let out = R / fmath::cos(half);
    // the apex, half the turn from straight down towards the edge
    let apex = [1.5 - out * fmath::sin(half), R - out * fmath::cos(half)];
    let rows = [0.0, 10.0].map(|x| [[x, 1.5, 0.0], [x, apex[0], apex[1]], [x, 0.0, 2.0]]);
    let weights = [1.0, fmath::cos(half), 1.0].repeat(2);
    let u = KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = Net::new(2, 3, rows.concat()).unwrap();
    NurbsSurface::new(u, v, points, Some(Net::new(2, 3, weights).unwrap())).unwrap()
}

/// The round held on the edge, asked at 3.
fn held() -> Surface {
    let on = |o: Point3, z: Vec3, rail: f64| {
        let s = Surface::Plane(Plane::new(Frame::new(o, z, Vec3::X).unwrap()));
        let rail = Line2::new(Point2::new(0.0, rail), Vec2::new(1.0, 0.0)).unwrap();
        Support::new(Arc::new(s), Side::Front, Curve2::Line(rail))
    };
    let top = Point3::new(0.0, 0.0, 2.0);
    let edge = Curve::Line(Line::new(top, Vec3::X).unwrap());
    let sides = [on(Point3::ORIGIN, Vec3::Z, 1.5), on(top, Vec3::Y, 0.0)];
    let size = Size::Constant(Length::from_mm(3.0));
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let blend = Blend::new(sides, edge.clone(), size, Section::Circle)
        .unwrap()
        .with_hold_line(
            HoldLine {
                kept_support: 0,
                cliff_curve: edge,
                cliff_span: [0.0, 10.0],
                min_effective_r: Length::from_mm(R),
                section: HoldSection::Envelope,
            },
            budget,
            stop,
        )
        .unwrap();
    let along = Extent1d::new(0.0, 10.0).unwrap();
    let net = BlendNet::from_hold_line(blend, along, 1e-6, net(), budget, stop).unwrap();
    let p = Procedural::new(Definition::Blend(BlendSurface::from(net))).unwrap();
    Surface::Procedural(Arc::new(p))
}

/// The sheet of that net, its one face on `surface`.
fn sheet(surface: Surface, cx: &mut Cx<'_>) -> Brep {
    let made = scx_make::nurbs_sheet(net(), None, cx).unwrap().body;
    let face = made.faces().next().unwrap().id();
    let mut draft = made.edit();
    draft.face_mut(face).unwrap().surface = surface;
    draft.finish(cx.doc).unwrap().0
}

fn volume(b: &Brep) -> f64 {
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    let rel = RelAccuracy::new(1e-9).unwrap();
    scx_mass::volume(b, rel, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

fn modes(f: impl Fn(&mut Cx<'_>)) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    }
}

/// Thickened by 0.5 to either side, it is the part of a tube its own ball gives, as its net alone
/// is; by the size it asks it would be one of 3.
#[test]
fn a_held_round_is_thickened_as_the_strip_it_is() {
    modes(|cx| {
        let by = Length::from_mm(0.5);
        let want = [R - 0.5, R + 0.5].map(|o| 5.0 * turn() * (o * o - R * R).abs());
        for how in [Thicken::Out(by), Thicken::In(by)] {
            for s in [Surface::Nurbs(Arc::new(net())), held()] {
                let b = sheet(s, cx);
                let made = thicken(&b, how, Join::Extend, cx).unwrap().body;
                let v = volume(&made);
                assert!(
                    want.iter().any(|w| (v - w).abs() < 1e-4),
                    "{how:?}: {v} of {want:?}"
                );
                let c = scx_check::check(&made, cx, scx_check::Scope::Full).unwrap();
                assert!(c.is_clean(), "{c:?}");
            }
        }
    });
}

/// It is no fillet of a stored definition: nothing takes it off or asks it again by that.
#[test]
fn a_held_round_is_not_recognised_as_a_fillet() {
    modes(|cx| {
        let b = sheet(held(), cx);
        let f = b.faces().next().unwrap().id();
        assert!(scx_local::blend::stored_supports(&b, f).is_none());
    });
}
