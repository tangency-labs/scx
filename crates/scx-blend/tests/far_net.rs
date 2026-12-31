// Written for solidcorex. Apache-2.0.
//! Row `PF12055`: a net across a far edge of a blend's supports does not turn the closed form away:
//! the rail is proved clear of that edge. A rod whose foot is a net has the band of the rod.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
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

/// Radius 6 and height 10, blended 1.5 round the top. By Pappus the chamfer takes a triangle of area
/// `d^2 / 2` whose middle is `d / 3` from the rim. The round takes the square of side `d` less the
/// quarter disc: `d^2 (r - d / 2)` less `pi d^2 / 4 (r - d) + d^3 / 3`, times `2 pi`.
#[test]
fn a_rim_far_from_a_net_has_the_closed_band() {
    let (r, h, d) = (6.0, 10.0, 1.5);
    let rod = with(Settings::new(), |cx| {
        scx_make::cylinder(&Frame::WORLD, mm(r), mm(h), cx)
            .unwrap()
            .body
    });
    let height = |e: scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => Some(c.frame().origin().z),
        _ => None,
    };
    let [top, foot] = [h, 0.0].map(|z| {
        let on = |e: &scx_brep::Edge<'_>| height(*e).is_some_and(|at| (at - z).abs() < 1e-9);
        rod.edges().find(on).unwrap()
    });
    let plane = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
    let foot = foot
        .fins()
        .filter_map(|u| rod.face(u.face))
        .find(plane)
        .unwrap()
        .id();
    let body = scx_bodyq::nurbs_twin_of(&rod, &[foot]).unwrap().body;
    let chamfer = 2.0 * PI * (d * d / 2.0) * (r - d / 3.0);
    let quarter = PI * d * d / 4.0 * (r - d) + d * d * d / 3.0;
    let round = 2.0 * PI * (d * d * (r - d / 2.0) - quarter);
    for (size, section, gone) in [
        (
            Size::Chamfer(Chamfer::Equal(mm(d))),
            Section::Chord,
            chamfer,
        ),
        (Size::Radius(mm(d)), Section::Circle, round),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = BlendAsk {
                edges: vec![top.id()],
                size: size.clone(),
                section,
            };
            let out = with(Settings::new().with_proofs(proofs), |cx| {
                blend_with(&body, &[ask], &BlendOptions::default(), cx).unwrap()
            });
            let out = out.done.body;
            let nets = out
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Nurbs(_)));
            let nets: Vec<_> = nets.map(scx_brep::Face::id).collect();
            assert_eq!(
                nets,
                [foot],
                "{section:?} {proofs:?}: the foot alone is a net"
            );
            let want = PI * r * r * h - gone;
            assert!(
                (vol(&out) - want).abs() < 1e-9 * want,
                "{section:?} {proofs:?}"
            );
            let check = with(Settings::new(), |cx| {
                scx_check::check(&out, cx, Scope::Full).unwrap()
            });
            assert!(check.list.is_empty(), "{:?}", check.list);
        }
    }
}
