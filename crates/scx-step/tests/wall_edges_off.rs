// Written for solidcorex. Apache-2.0.
//! PF8153: a cylinder wall of radius 2 read from a file whose rims and seam are written at radius 2.0005, inside the
//! file's stated uncertainty. The edges are part of the body where they are written, so a box against the seam
//! touches it, and the 5e-4 between the seam and the surface is no gap.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{contact, faces_contact};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::{ReadOptions, import};
use scx_surface::Aim;
use scx_testkit::bodies::made::block;

#[test]
fn a_read_wall_is_as_near_as_its_edges_are_written() {
    let doc = Document::default();
    let ex = scx_p21::parse(include_str!("data/wall_edges_off.step"))
        .unwrap()
        .exchange;
    let mut plain = PlainCx::new();
    let read = import(&ex, &ReadOptions::default(), &mut plain.cx(&doc)).unwrap();
    let [built] = read.built.as_slice() else {
        panic!("one body");
    };
    let wall = &built.body;
    for u in wall.faces().flat_map(scx_brep::Face::uses) {
        println!(
            "edge {:?}: use {:?}, edge {:?}",
            u.edge().id(),
            u.bound(),
            u.edge().accuracy()
        );
    }
    let walls: Vec<_> = wall.faces().map(scx_brep::Face::id).collect();
    for (gap, meets) in [(0.0, true), (5e-6, true), (1e-3, false)] {
        let at = Point3::new(2.0005 + gap, -0.1, 3.9);
        let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let b = block(&at, [0.1, 0.2, 0.2].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        let sides: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
        for aim in [Aim::Against(1e-5), Aim::Width(1e-9)] {
            for first in [true, false] {
                let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
                let got = if first {
                    faces_contact(wall, &walls, &b, &sides, aim, &mut budget, &stop)
                } else {
                    faces_contact(&b, &sides, wall, &walls, aim, &mut budget, &stop)
                };
                println!(
                    "gap {gap}, {aim:?}, wall first {first}: {got:?} in {}",
                    budget.used()
                );
                let br = got.unwrap().gap;
                assert!(
                    br.lower() <= gap + 1e-12 && gap <= br.upper() + 1e-12,
                    "{gap}, {aim:?}: {br:?}"
                );
            }
        }
        for (x, y) in [(wall, &b), (&b, wall)] {
            let mut budget = Budget::new(1_000_000);
            let c = contact(x, y, Aim::Against(1e-5), &mut budget, &Stop::new()).unwrap();
            assert_eq!(c.meets(1e-5), Some(meets), "{gap}: {c:?}");
        }
    }
}
