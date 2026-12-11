// Written for solidcorex. Apache-2.0.
//! SolidCraft's emboss-on-a-rounded-face tests (`crates/engine/src/cmd/features_more_tests.rs`,
//! row PF3018) as scx library tests: a profile on a flat face whose edges are rounded is
//! raised from that face, though the rounds' cylinders touch the sketch's plane (#21195).
//! SolidCraft's "no face given" picks the face the sketch lies on; that pick is the app's,
//! so here the face is given.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_plastic::emboss::{Emboss, emboss};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(corner: [f64; 3], size: [f64; 3]) -> Brep {
    with_cx(|cx| {
        scx_make::block(&up(corner), size.map(Length::from_mm), cx)
            .unwrap()
            .body
    })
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

/// The edge through `p` (a straight edge's points are on its line within 1e-9 of it).
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = Point3::new(p[0], p[1], p[2]);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                (curve.point(t) - q).length() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

/// SolidCraft's `solid.fillet` of the picks at `ps` with their tangent chain, radius `r`.
fn round_chain(b: &Brep, ps: &[[f64; 3]], r: f64) -> Brep {
    let picks: Vec<EdgeId> = ps.iter().map(|&p| edge_at(b, p)).collect();
    let angles = ChainAngles {
        join: 2f64.to_radians(),
        smooth: 0.5f64.to_radians(),
        stop_where_creases_close: true,
    };
    let edges = tangent_edge_chain(
        b,
        &picks,
        &[],
        angles,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .edges;
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx).unwrap().done.body)
}

/// The plane face at height `z` facing up whose loop runs round `inside` (x, y).
fn flat_at(b: &Brep, z: f64, inside: [f64; 2]) -> FaceId {
    b.faces()
        .find(|f| {
            let Surface::Plane(pl) = f.surface() else {
                return false;
            };
            let o = pl.frame().origin();
            let n = Vec3::from(pl.frame().z());
            if (o.z - z).abs() > 1e-9 || n.z.abs() < 1.0 - 1e-12 {
                return false;
            }
            // the face's extent in x and y holds the point
            let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
            for u in f.uses() {
                let p = u.start().point();
                lo = [lo[0].min(p.x), lo[1].min(p.y)];
                hi = [hi[0].max(p.x), hi[1].max(p.y)];
            }
            (lo[0]..=hi[0]).contains(&inside[0]) && (lo[1]..=hi[1]).contains(&inside[1])
        })
        .unwrap()
        .id()
}

fn rect(a: [f64; 2], b: [f64; 2]) -> Region {
    let c = [[a[0], a[1]], [b[0], a[1]], [b[0], b[1]], [a[0], b[1]]];
    let segs = (0..4)
        .map(|i| {
            let (p, q) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    Region::new(segs, Vec::new(), Document::default().resolution()).unwrap()
}

fn raised(b: &Brep, face: FaceId, z: f64, profile: &Region) -> Brep {
    let e = Emboss {
        regions: std::slice::from_ref(profile),
        plane: up([0.0, 0.0, z]),
        face,
        at: Point3::new(0.0, 0.0, z),
        depth: 1.0,
    };
    let out = with_cx(|cx| emboss(b, &e, cx)).unwrap_or_else(|e| panic!("{e:?}"));
    let body = out.body.body().clone();
    let f = with_cx(|cx| check(&body, cx, Scope::Full).unwrap());
    assert!(f.is_clean() && f.class == Class::Solid, "{f:?}");
    body
}

/// `features_more_tests.rs::emboss_with_no_face_raises_a_profile_on_a_flat_top_with_rounded_edges`:
/// a 60 x 40 x 10 plate with its top edges rounded R2; a 20 x 30 profile on the top, 3 mm
/// from the rounds' tangent lines, raised 1 adds its prism, 600.
#[test]
fn emboss_with_no_face_raises_a_profile_on_a_flat_top_with_rounded_edges() {
    let plate = block([-30.0, -20.0, 0.0], [60.0, 40.0, 10.0]);
    let b = round_chain(
        &plate,
        &[
            [0.0, 20.0, 10.0],
            [0.0, -20.0, 10.0],
            [30.0, 0.0, 10.0],
            [-30.0, 0.0, 10.0],
        ],
        2.0,
    );
    let before = vol(&b);
    let top = flat_at(&b, 10.0, [0.0, 0.0]);
    let out = raised(&b, top, 10.0, &rect([-10.0, -15.0], [10.0, 15.0]));
    let added = vol(&out) - before;
    assert!((added - 600.0).abs() < 600.0 * 1e-6, "{added}");
}

/// `features_more_tests.rs::emboss_with_no_face_raises_a_profile_on_a_pocket_floor_with_rounded_inside_corners`:
/// a 60 x 40 x 20 tray with a 40 x 24 pocket 10 deep, its floor edges rounded R2 (cylinders
/// touching the floor's plane from above); a 16 x 12 profile on the floor raised 1 adds 192.
#[test]
fn emboss_with_no_face_raises_a_profile_on_a_pocket_floor_with_rounded_inside_corners() {
    let tray = block([-30.0, -20.0, 0.0], [60.0, 40.0, 20.0]);
    let pocket = block([-20.0, -12.0, 10.0], [40.0, 24.0, 20.0]);
    let tray = with_cx(|cx| {
        boolean(&tray, &pocket, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let b = round_chain(
        &tray,
        &[
            [0.0, 12.0, 10.0],
            [0.0, -12.0, 10.0],
            [20.0, 0.0, 10.0],
            [-20.0, 0.0, 10.0],
        ],
        2.0,
    );
    let before = vol(&b);
    let floor = flat_at(&b, 10.0, [0.0, 0.0]);
    let out = raised(&b, floor, 10.0, &rect([-8.0, -6.0], [8.0, 6.0]));
    let added = vol(&out) - before;
    assert!((added - 192.0).abs() < 192.0 * 1e-6, "{added}");
}
