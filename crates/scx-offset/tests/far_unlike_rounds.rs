// Written for solidcorex. Apache-2.0.
//! A block's lid and one of its two unlike rounds put down together, far from the origin (row
//! PF9821): the cut between the rounds is made anew and ends on a tangency, where the coordinates'
//! rounding moves it by its root. A body moved is the same body: its volume is the one there.
#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, Size};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, blend::Section};

/// The block of 20 about the origin with the lid's edges at +x rounded by 1 and at +y by 3,
/// moved by `by`; the lid and the round of `radius` put down by 0.3: the volume, Full clean.
fn put_down(by: &Affine, radius: f64) -> f64 {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let at = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&at, [Length::from_mm(20.0); 3], cx)
        .unwrap()
        .body;
    let edge = |side: Vec3| {
        let on = |p: Point3| {
            let p = p - Point3::ORIGIN;
            (p.z - 10.0).abs() < 1e-9 && (p.dot(side) - 10.0).abs() < 1e-9
        };
        let found = block
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()));
        found.unwrap().id()
    };
    let ask = |side: Vec3, r: f64| BlendAsk {
        edges: vec![edge(side)],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let asks = [ask(Vec3::X, 1.0), ask(Vec3::Y, 3.0)];
    let home = scx_blend::blend(&block, &asks, cx).unwrap().done.body;
    let picked: Vec<usize> = home
        .faces()
        .enumerate()
        .filter(|(_, f)| match f.surface() {
            Surface::Plane(p) => {
                f.uses().all(|u| (u.start().point().z - 10.0).abs() < 1e-9)
                    && p.frame().z().as_vec().z.abs() > 0.5
            }
            Surface::Cylinder(c) => (c.radius().mm() - radius).abs() < 1e-9,
            _ => false,
        })
        .map(|(i, _)| i)
        .collect();
    assert_eq!(picked.len(), 2);
    let mut moved = home.edit();
    moved.transform(by, &doc).unwrap();
    let body = moved.finish(&doc).unwrap().0;
    let down = Affine::translation(by.apply_vec(Vec3::Z * -0.3));
    let ids: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let with: Vec<(FaceId, Surface)> = picked
        .iter()
        .filter_map(|&i| ids.get(i))
        .map(|&f| {
            (
                f,
                body.face(f)
                    .unwrap()
                    .surface()
                    .transformed(&down)
                    .unwrap()
                    .0,
            )
        })
        .collect();
    let out = scx_offset::direct::replace_faces(&body, &with, cx)
        .unwrap()
        .body;
    let found = scx_check::check(&out, cx, scx_check::Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let tight = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(&out, tight, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

#[test]
fn a_lid_and_one_of_two_unlike_rounds_go_down_far_from_the_origin() {
    let turn = scx_testkit::relations::turned().affine;
    for radius in [1.0, 3.0] {
        // the volume of the block 19.7 high with its edges rounded there, at the origin
        for x in [0.0, 3e4, 1e5, 1.3e5, 1.5e5, 1e6] {
            let v = put_down(&(Affine::translation(Vec3::new(x, -x, x)) * turn), radius);
            assert!((v - 7_837.505_201_7).abs() < 1e-6, "{radius} {x}: {v}");
        }
    }
}
