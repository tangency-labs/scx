// Written for solidcorex. Apache-2.0.
//! A chamfer written to STEP and read back has the shape of a chamfer still (row `PF13486`, ruling
//! D216): on a box and on a rod, as exact faces and as splines. The file says nothing of a chamfer.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_bodyq::{StripShape, chamfer_shape, closest_to_point, nurbs_twin};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_make::{block, cylinder};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_surface::blend::Section;

/// What of `b` is nearest `p`.
fn at(b: &Brep, p: Point3, edge: bool) -> Entity {
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let edges: Vec<_> = b.edges().map(scx_brep::Edge::id).collect();
    let (f, e): (&[_], &[_]) = if edge { (&[], &edges) } else { (&faces, &[]) };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let near = closest_to_point(b, f, e, p, &mut budget, &stop);
    near.unwrap().unwrap().member
}

fn chamfered(b: &Brep, edge: Point3, cx: &mut Cx<'_>) -> Brep {
    let Entity::Edge(e) = at(b, edge, true) else {
        panic!("no edge")
    };
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.5))),
        section: Section::Chord,
    };
    let done = blend_with(b, &[ask], &BlendOptions::default(), cx);
    done.unwrap().done.body
}

fn read_back(b: &Brep, cx: &mut Cx<'_>) -> Brep {
    let body = [Body::new("part", b)];
    let file = write_bodies("part", &body, &WriteOptions::default(), cx).unwrap();
    let ex = scx_p21::parse(&file.into_parts().0.text).unwrap().exchange;
    let read = import(&ex, &ReadOptions::default(), cx).unwrap();
    assert!(read.unbuilt.is_empty(), "{:?}", read.unbuilt);
    read.built.into_iter().next().unwrap().body
}

#[test]
fn a_chamfer_read_from_a_file_is_known_by_its_shape() {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mm = Length::from_mm;
    let size = [mm(40.0), mm(30.0), mm(20.0)];
    let boxed = block(&Frame::WORLD, size, &mut cx).unwrap().body;
    let boxed = chamfered(&boxed, Point3::new(20.0, 0.0, 20.0), &mut cx);
    let rod = cylinder(&Frame::WORLD, mm(20.0), mm(30.0), &mut cx).unwrap();
    let rod = chamfered(&rod.body, Point3::new(0.0, 20.0, 30.0), &mut cx);
    for (name, b, on) in [
        ("box", boxed, Point3::new(20.0, 0.75, 19.25)),
        ("rod", rod, Point3::new(0.0, 19.25, 29.25)),
    ] {
        for b in [nurbs_twin(&b, &[]).unwrap().body, b] {
            let back = read_back(&b, &mut cx);
            let Entity::Face(f) = at(&back, on, false) else {
                panic!("{name}: no face")
            };
            let got = chamfer_shape(&back, f, &mut Budget::unlimited(), &stop).unwrap();
            let StripShape::Chamfer(c) = got else {
                panic!("{name}: {got:?}")
            };
            for side in &c.sides {
                assert!((side.setback.mm() - 1.5).abs() < 1e-5, "{name}: {c:?}");
            }
        }
    }
}
