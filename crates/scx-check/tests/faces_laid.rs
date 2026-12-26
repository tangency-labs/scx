// Written for solidcorex. Apache-2.0.
//! Row `PF9165`: two faces with the same edges round both. On one surface they lie on each other and
//! enclose nothing, which the check names as a crossing; two bowed sheets a hair apart are a thin
//! body, whose faces lie within the allowance of each other and cross nowhere.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexRecord,
};
use scx_check::{Finding, Findings, Scope, check};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::faces_cross_flat_net::{Leaf, Sewing, along};

/// The side of the square, mm. Its inscribed circle's radius bounds every depth.
const SIDE: f64 = 10.0;

const CORNERS: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [SIDE, 0.0, 0.0],
    [SIDE, SIDE, 0.0],
    [0.0, SIDE, 0.0],
];

fn found(b: &Brep, proofs: Proofs) -> Findings {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    check(b, &mut cx, Scope::Full).unwrap()
}

/// The one crossing found, held to a true depth: past the allowance, and no more than the square's
/// inscribed circle (`rise` more for a bowed face).
fn laid(b: &Brep, rise: f64) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let f = found(b, proofs);
        let [Finding::FacesCross { depth, allowed, .. }] = f.list.as_slice() else {
            panic!("{proofs:?}: one crossing: {f:?}");
        };
        assert!(depth.lower() > allowed.mm(), "{depth:?}");
        assert!(depth.lower() <= SIDE / 2.0 + rise, "{depth:?}");
    }
}

/// Two nets on the square, their middle control points `h` over and under 1.5.
fn bowed(h: f64) -> Brep {
    let m = Affine::IDENTITY;
    let mut s = Sewing::new(&m);
    let v = CORNERS.map(|p| s.vertex(p));
    let [a, b, c, d] = v;
    let e = [[a, b], [b, c], [c, d], [d, a]].map(|ends| s.line(ends));
    let at = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let by = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
    let leaf = |mid: f64| -> Leaf {
        let uses = e
            .into_iter()
            .zip(at.into_iter().zip(by))
            .map(|(e, (p, d))| (e, Sense::Forward, along(p, d)))
            .collect();
        let grid = [0.0, 0.5, 1.0];
        let points = grid
            .into_iter()
            .flat_map(|u| grid.map(|v| (u, v)))
            .map(|(u, v)| {
                let z = if (u, v) == (0.5, 0.5) { mid } else { 0.0 };
                [SIDE * u, SIDE * v, z]
            })
            .collect();
        ([2, 2], points, None, uses)
    };
    s.body(vec![leaf(1.5 + h), leaf(1.5 - h)], false)
}

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// Two plane faces on the square, the second's plane written from another point of it and looking
/// down where `turned`, and `gap` over the first.
fn flat(turned: bool, gap: f64) -> Brep {
    let up = if turned { -UP } else { UP };
    let far = Point3::from(CORNERS[2]) + gap * UP;
    on_planes([(CORNERS[0].into(), UP), (far, up)], turned)
}

/// Two plane faces on the square's four edges, as [`on_corners`].
fn on_planes(planes: [(Point3, Vec3); 2], turned: bool) -> Brep {
    on_corners(CORNERS.map(Point3::from), planes, turned)
}

/// Two plane faces on the four edges round `p`, each plane by its origin and normal, the second's
/// loop run backwards where `turned`.
fn on_corners(p: [Point3; 4], [first, second]: [(Point3, Vec3); 2], turned: bool) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let v = p.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let e: Vec<EdgeId> = (0..4_usize)
        .map(|k| {
            let ends = [v[k], v[(k + 1) % 4]];
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p[k], p[(k + 1) % 4] - p[k]).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        })
        .collect();
    for ((o, z), back) in [(first, false), (second, turned)] {
        let plane = Surface::Plane(Plane::new(Frame::new(o, z, p[1] - p[0]).unwrap()));
        let mut ring: Vec<_> = e.iter().map(|&e| (e, Sense::Forward)).collect();
        if back {
            ring = ring
                .into_iter()
                .rev()
                .map(|(e, _)| (e, Sense::Reversed))
                .collect();
        }
        let loops = d.exact_loops(&plane, &[ring], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, [shell, shell], loops))
            .unwrap();
    }
    d.finish(&doc).unwrap().0
}

#[test]
fn two_nets_laid_on_each_other_cross() {
    laid(&bowed(0.0), 1.5);
}

#[test]
fn two_flat_faces_laid_on_each_other_cross() {
    laid(&flat(false, 0.0), 0.0);
    laid(&flat(true, 0.0), 0.0);
}

/// Sheets nearer than the resolution, and well past it: a body, thin or not, with no crossing.
#[test]
fn two_sheets_a_hair_apart_do_not_cross() {
    for h in [1e-7, 1e-6, 1e-5, 5e-3] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let f = found(&bowed(h), proofs);
            assert!(f.list.is_empty(), "{h} {proofs:?}: {f:?}");
        }
    }
}

/// A floor and a lid on the same four edges, less than the resolution apart: a file's box as thin as
/// that comes in so, with its volume. No crossing is found.
#[test]
fn a_floor_and_a_lid_a_hair_apart_do_not_cross() {
    for gap in [1e-9, 1e-6, 4e-6] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let f = found(&flat(true, gap), proofs);
            assert!(f.list.is_empty(), "{gap} {proofs:?}: {f:?}");
        }
    }
}

/// Origins 2^29 mm along the plane from the faces. The same floor and lid 1e-9 apart, the lid's
/// plane only written from there; and two planes through one far point, the second turned by 2^-49,
/// which stand 9.5e-7 mm apart all over the square. Neither pair is one plane.
#[test]
fn planes_written_from_far_away_are_no_nearer_for_it() {
    let out = f64::from(1_u32 << 29) * Vec3::new(1.0, 0.0, 0.0);
    let zero = Point3::from(CORNERS[0]);
    let lid = Point3::from(CORNERS[2]) + 1e-9 * UP + out;
    let turn = Vec3::new(
        -1.0 / f64::from(1_u32 << 29) / f64::from(1_u32 << 20),
        0.0,
        -1.0,
    );
    for planes in [
        [(zero, UP), (lid, -UP)],
        [(zero + out, UP), (zero + out, turn)],
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let f = found(&on_planes(planes, true), proofs);
            assert!(f.list.is_empty(), "{planes:?} {proofs:?}: {f:?}");
        }
    }
}

/// A floor and a lid on a rectangle 2^29 mm out in x and y, 1e-6 apart, and on one 1e6 mm long, 1e-9
/// apart: neither where the faces lie nor how long they are makes the two planes one. With no gap
/// each pair is laid on itself.
#[test]
fn far_out_or_long_a_floor_and_a_lid_do_not_cross() {
    let far = f64::from(1_u32 << 29);
    for (at, long, gap) in [(far, SIDE, 1e-6), (0.0, 1e6, 1e-9)] {
        let p = [[0.0, 0.0], [long, 0.0], [long, SIDE], [0.0, SIDE]]
            .map(|[x, y]| Point3::new(at + x, at + y, 0.0));
        let [first, _, across, _] = p;
        let body = |gap: f64| on_corners(p, [(first, UP), (across + gap * UP, -UP)], true);
        laid(&body(0.0), 0.0);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let f = found(&body(gap), proofs);
            assert!(f.list.is_empty(), "{at} {long} {proofs:?}: {f:?}");
        }
    }
}
