// Written for solidcorex. Apache-2.0.
//! PF8041 (PR #375): the full check reads a round wall that ends on a traced rim over the
//! wall's own reach when it asks it against a plane. A box shorter than the wall would hide a
//! plane that cuts it at its very end, so that crossing is asked for here.
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common;

use common::{doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_check::{Finding, Scope, check};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// A block 40 x 40 x 70 hollowed by the post of scx-check's `tilted_chamfer` (radius 10, height
/// 17, its chamfer leaning by 0.001), brought beside the origin; the post's frame; and the
/// hollow's round wall.
fn hollow() -> (Brep, Frame, FaceId) {
    let far = scx_record::read_text(
        include_str!("../../scx-check/tests/data/tilted_chamfer.scx.txt"),
        &doc(),
        scx_record::Limits::default(),
    )
    .unwrap();
    let mut near = far.edit();
    let home = Affine::translation(Vec3::new(-630_000.0, 220_500.0, -693_000.0));
    near.transform(&home, &doc()).unwrap();
    let post = near.finish(&doc()).map_err(|u| u.cause).unwrap().0;
    let round = |b: &Brep| {
        b.faces()
            .find_map(|f| match f.surface() {
                Surface::Cylinder(c) => Some((f.id(), *c.frame())),
                _ => None,
            })
            .unwrap()
    };
    let (_, on) = round(&post);
    let corner = on.to_world(Point3::new(-20.0, -20.0, -30.0));
    let at = Frame::new(corner, on.z().as_vec(), on.x().as_vec()).unwrap();
    let body = with_cx(|cx| {
        let block = scx_make::block(&at, [mm(40.0), mm(40.0), mm(70.0)], cx)
            .unwrap()
            .body;
        boolean(&block, &post, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let (wall, _) = round(&body);
    (body, on, wall)
}

/// `body` with the block's top set down to height `to` on `on`, whatever stands in the way; and
/// that top.
fn lid(body: &Brep, on: &Frame, to: f64) -> (Brep, FaceId) {
    let height = |p: Point3| on.to_local(p).z;
    let high = |p: Point3| height(p) > 39.0;
    let down = Affine::translation(on.z().as_vec() * (to - 40.0));
    let top = body
        .faces()
        .find(|f| f.uses().all(|u| high(u.start().point())))
        .unwrap()
        .id();
    let mut d = body.edit();
    for v in body.vertices().filter(|v| high(v.point())) {
        d.vertex_mut(v.id()).unwrap().point = down.apply(v.point());
    }
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = &mut d.edge_mut(e.id()).unwrap().shape else {
            continue;
        };
        let (lo, hi) = (interval.min(), interval.max());
        match [lo, hi].map(|t| high(curve.point(t))) {
            [true, true] => *curve = curve.transformed(&down).unwrap().0,
            // the block's uprights, 70 long
            [true, false] => {
                *interval = Extent1d::new(lo + (hi - lo) * (40.0 - to) / 70.0, hi).unwrap();
            }
            [false, true] => {
                *interval = Extent1d::new(lo, hi - (hi - lo) * (40.0 - to) / 70.0).unwrap();
            }
            [false, false] => {}
        }
    }
    let rec = d.face_mut(top).unwrap();
    rec.surface = rec.surface.transformed(&down).unwrap().0;
    for f in body
        .faces()
        .filter(|f| f.uses().any(|u| high(u.start().point())))
    {
        d.write_pcurves(f.id(), &doc()).unwrap();
    }
    (d.finish(&doc()).map_err(|u| u.cause).unwrap().0, top)
}

#[test]
fn a_plane_through_the_last_of_a_charted_wall_is_found() {
    let (body, on, wall) = hollow();
    let face = body.face(wall).unwrap();
    // The fault's own body: the box of the rim's image runs past the post's cap at 17.
    let v = |e: scx_num::extent2d::Extent2d| e.y_min().abs().max(e.y_max().abs());
    let end = v(face.uv_enclosure().unwrap());
    assert!(v(face.uv_box().unwrap()) > 17.0 && (16.25..16.27).contains(&end));
    let crossed = |to: f64| {
        let (b, top) = lid(&body, &on, to);
        let found = with_cx(|cx| check(&b, cx, Scope::Full)).unwrap();
        found.list.iter().any(|x| {
            matches!(x, Finding::FacesCross { a, b, .. } if [*a, *b] == [wall.min(top), wall.max(top)])
        })
    };
    // 1e-4 is ten times the resolution.
    for under in [1e-3, 1e-4] {
        assert!(crossed(end - under), "{under} before the wall's end");
    }
    // Past the end the plane cuts the chamfer beside it, not the wall.
    assert!(!crossed(end + 1e-3));
}
