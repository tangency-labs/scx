// Written for solidcorex. Apache-2.0.
//! Row `SD20`: a chamfer along a straight edge between two planes is the closed-form run
//! (nothing marched): its round is the plane the chord sweeps, its swept point and both
//! rails lines along the edge. The truths are the volumes: a block's edge chamfered `d1`
//! back along one face and `d2` along the other loses the prism `d1 d2 / 2` times the
//! edge's length.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chain, Chamfer, Size, blend_with, trace};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::Surface;
use scx_surface::blend::{ExactRound, Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The block `[0, 10] x [0, 20] x [0, 30]`.
fn block() -> Brep {
    let doc = Document::default();
    scx_make::block(
        &Frame::WORLD,
        [mm(10.0), mm(20.0), mm(30.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edge along z at `(0, 0)`, 30 long.
fn corner(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            p.x.abs() < 1e-9 && p.y.abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

/// The edge's face in the plane `x = 0`.
fn wall_x0(b: &Brep, e: EdgeId) -> FaceId {
    b.edge(e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| match b.face(*f).unwrap().surface() {
            Surface::Plane(p) => p.frame().z().as_vec().x.abs() > 0.5,
            _ => false,
        })
        .unwrap()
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

#[test]
fn a_chamfer_along_a_straight_edge_between_planes_is_closed_form() {
    let b = block();
    let e = corner(&b);
    let along = wall_x0(&b, e);
    for (size, d1, d2) in [
        (Size::Chamfer(Chamfer::Equal(mm(2.0))), 2.0, 2.0),
        (
            Size::Chamfer(Chamfer::Distances {
                first: mm(2.0),
                second: mm(3.0),
                along,
            }),
            2.0,
            3.0,
        ),
    ] {
        let chain = Chain::new(&b, &[e]).unwrap();
        let t = trace(
            &b,
            &chain,
            &size,
            Section::Chord,
            mm(1e-4),
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap();
        let run = &t.runs()[0];
        assert!(run.closed_form() && run.spans().is_empty(), "{size:?}");
        assert!(run.bound() <= 1e-9, "{size:?}: bound {}", run.bound());
        assert!(
            matches!(run.exact(), Some(ExactRound::Plane(_))),
            "{size:?}"
        );

        let asks = [BlendAsk {
            edges: vec![e],
            size: size.clone(),
            section: Section::Chord,
        }];
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = blend_with(&b, &asks, &BlendOptions::default(), &mut cx)
            .unwrap()
            .done
            .body;
        assert_eq!(out.faces().len(), 7, "{size:?}");
        let want = 6000.0 - 30.0 * d1 * d2 / 2.0;
        let got = vol(&out);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{size:?}: {got} want {want}"
        );
        let report = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(report.is_clean(), "{size:?}: {:?}", report.list);
    }
}
