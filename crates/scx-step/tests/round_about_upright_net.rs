// Written for solidcorex. Apache-2.0.
//! Row `PF9678`: a block with a square hole, the hole's rim rounded, written as NURBS nets and read
//! back. At each corner of the rim the round swings about the hole's sharp upright, a quarter of a
//! horn torus: its net has its middle row on the axis, one point to a rounding, which the Full
//! check read as a pinch.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn cuboid(lo: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::from_array(lo), Vec3::Z, Vec3::X).unwrap();
    block(&at, size.map(Length::from_mm), cx).unwrap().body
}

/// `b` written to a file and read back.
fn reopened(b: &Brep, cx: &mut Cx<'_>) -> Brep {
    let text = write_bodies(
        "part",
        &[Body::new("part", b)],
        &WriteOptions::default(),
        cx,
    )
    .unwrap()
    .into_parts()
    .0
    .text;
    let ex = parse(&text)
        .unwrap_or_else(|e| panic!("{}", e.one_line()))
        .exchange;
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let read = import(&ex, &opts, cx).unwrap();
    assert!(read.unbuilt.is_empty(), "{:?}", read.unbuilt);
    assert_eq!(read.built.len(), 1);
    read.built.into_iter().next().unwrap().body
}

#[test]
fn a_hole_s_rounded_rim_read_back_as_nets_is_clean() {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let mut scratch = Scratch::new();
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = 2.0;
    for at in [0.0, 300.0] {
        let plate = cuboid([at - 10.0, at - 10.0, 0.0], [20.0, 20.0, 10.0], cx);
        let hole = cuboid([at - 5.0, at - 5.0, -5.0], [10.0, 10.0, 30.0], cx);
        let body = boolean(&plate, &hole, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let rim: Vec<EdgeId> = body
            .edges()
            .filter(|e| {
                [e.start().point(), e.end().point()].iter().all(|p| {
                    let across = (p.x - at).abs().max((p.y - at).abs());
                    (p.z - 10.0).abs() < 1e-6 && across < 6.0
                })
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(rim.len(), 4);
        let ask = BlendAsk {
            edges: rim,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let body = blend_with(&body, &[ask], &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{e}"))
            .done
            .body;
        let nets = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let back = reopened(&nets, cx);
        // a round about an upright is a face with an edge of no length, at the pole; read back as a
        // net, not known for a torus again
        let about = back.faces().filter(|f| {
            let mut edges = f.uses().map(scx_brep::Use::edge);
            matches!(f.surface(), Surface::Nurbs(_))
                && edges.any(|e| matches!(e.shape(), EdgeShape::Collapsed))
        });
        assert_eq!(about.count(), 4, "{at}");
        let check = scx_check::check(&back, cx, Scope::Full).unwrap();
        assert!(
            check.list.is_empty() && check.undecided.is_empty(),
            "{at}: {check:?}"
        );
        let (k, c) = (1.0 - FRAC_PI_4, 5.0 / 3.0 - FRAC_PI_2);
        let truth = 3000.0 - k * r * r * 40.0 - FRAC_PI_4 * 4.0 * c * r * r * r;
        let v = volume(
            &back,
            RelAccuracy::new(1e-11).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!((v - truth).abs() < 1e-6, "{at}: {v:.9} for {truth:.9}");
    }
}
