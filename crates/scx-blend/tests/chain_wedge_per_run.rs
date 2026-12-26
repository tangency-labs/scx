// Written for solidcorex. Apache-2.0.
//! Row `PF2971`: a chamfer's chain wedge is read once per split run, at the run's middle,
//! so a seam that splits a curved rim does not move the chamfer (docs/12
//! `chamfer-wedge-at-link-middle`).
//!
//! The body: a cylinder of radius 5 to z 12, its side a NURBS face with its seam at `s`
//! degrees, under a ridge roof (two planes through y = 0, z = 8, slopes 0.6 each side).
//! The whole rim is chamfered 1. The ridge's ends are sharp corners, so each plane's rim is
//! its own chain, and the seam splits one of them in two. Truth: the seam-free body with 1
//! held along each face at every station ([`SEAM_FREE`]). The pin keeps each chain's middle
//! offsets, 501.910445313506 with the seam at a ridge end (`s` = 0); the pin's own
//! answers move with `s` (508.578126 at 30, 507.374545 at 60, 505.697201 at 90), as scx's
//! did before (docs/12 `chamfer-wedge-at-link-middle`).
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::{ChainAngles, pick_at, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean_with};
use scx_brep::op::{Cx, MergeFaces, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The held chamfer's volume (rulings D59, D70 = B): on each half `y >= 0` the rim is
/// `(5 cos t, 5 sin t, 8 - 3 sin t)`, and at every station the section square to it is the
/// corner between the slope's line and the cylinder's ellipse arc, each 1 long from the rim,
/// cut by the chord. Its integral along the rim, run on past the ridge and clipped by the
/// mirror plane `y = 0` (the mitre), with `|X_t . (X_l x X_s)|` for the measure: Chebyshev in
/// `t`, Gauss-Legendre in the section, 60 and 90 stations agree to 1e-9. The body before is
/// `200 pi - 100`.
const SEAM_FREE: f64 = 513.349_070_401;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn volume_of(b: &Brep) -> f64 {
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

/// The roofed cylinder, its side a NURBS face over one turn from the seam at `seam` degrees.
fn roofed(seam: f64) -> Brep {
    let a = seam.to_radians();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    let mut b = made::cylinder(&f, mm(5.0), mm(12.0), &Document::default())
        .unwrap()
        .body;
    for sign in [1.0, -1.0] {
        let n = Vec3::new(0.0, sign * 0.6, 1.0)
            .normalized()
            .unwrap()
            .as_vec();
        let across = n.cross(Vec3::X).normalized().unwrap().as_vec();
        let o = Point3::new(0.0, 0.0, 8.0) - Vec3::X * 20.0 - across * 20.0;
        let frame = Frame::new(o, n, Vec3::X).unwrap();
        let block = made::block(&frame, [40.0, 40.0, 20.0].map(mm), &Document::default())
            .unwrap()
            .body;
        b = with_cx(|cx| {
            boolean_with(
                &b,
                &block,
                BooleanOp::Subtract,
                MergeFaces::AcrossOperandEdges,
                cx,
            )
        })
        .unwrap()
        .body;
    }
    let mut draft = b.clone().into_draft();
    for face in b.faces() {
        if let Surface::Cylinder(_) = face.surface() {
            let turn = face.surface().domain().u.period().unwrap();
            let bx = face.uv_box().unwrap();
            let u0 = if bx.min().x.abs() < 1e-9 {
                0.0
            } else {
                bx.min().x
            };
            let over = Extent2d::from_bounds(u0, bx.min().y, u0 + turn, bx.max().y).unwrap();
            let image = face.surface().to_nurbs(&over).unwrap();
            draft.face_mut(face.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
        }
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The rim's edges: the tangent chains through a point of each plane's rim.
fn rim(body: &Brep) -> Vec<EdgeId> {
    let (x, y) = (-2.5, 5.0 * 0.75f64.sqrt());
    let z = 8.0 - 0.6 * y;
    let points = [Point3::new(x, y, z), Point3::new(x, -y, z)];
    let found = pick_at(
        body,
        &points,
        EntityKind::Edge,
        Length::from_mm(1e-4),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let picked: Vec<EdgeId> = found
        .iter()
        .map(|near| {
            match near
                .iter()
                .min_by(|a, b| a.distance.total_cmp(&b.distance))
                .map(|n| n.entity)
            {
                Some(Entity::Edge(e)) => e,
                other => panic!("no rim edge: {other:?}"),
            }
        })
        .collect();
    let mut edges = Vec::new();
    for e in picked {
        let chain = tangent_edge_chain(
            body,
            &[e],
            &[],
            ChainAngles::one(2f64.to_radians()),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        edges.extend(chain.edges);
    }
    edges.sort_unstable();
    edges.dedup();
    edges
}

fn chamfered(seam: f64) -> Brep {
    chamfered_to(seam, Document::default().resolution().zone().mm())
}

/// [`chamfered`] at the resolution `res`.
fn chamfered_to(seam: f64, res: f64) -> Brep {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(res)).unwrap());
    let body = roofed(seam).edit().finish(&doc).unwrap().0;
    let ask = BlendAsk {
        edges: rim(&body),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    };
    let made = blend(&body, &[ask], &mut PlainCx::new().cx(&doc)).unwrap();
    let b = made.done.body;
    let found = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        found.class == Class::Solid && found.list.is_empty() && found.undecided.is_empty(),
        "seam {seam} to {res}: not Full-clean: {found:?}"
    );
    b
}

/// The area of the two halves' nets: the chord between the feet times the rim's speed over each
/// half turn (the clip at the ridge left out).
const NETS: f64 = 2.0 * 27.465_5;

/// The seam splits one plane's rim off its middle: the chamfer is the seam-free one (the
/// per-link reading was 1.3% apart). It is a traced net, each point of it within the accuracy
/// asked of the exact surface, so the volume is owed to that accuracy times the nets' area
/// ([`NETS`]): 5.5e-4 at 1e-5, 1.1e-5 at 2e-7. The miss is the trace's alone where it falls with
/// the accuracy: at the finest it is at most a quarter of the worst at the two coarsest.
#[test]
fn a_seam_off_the_rims_middle_leaves_the_chamfer_seam_free() {
    for seam in [30.0, 60.0, 150.0, -60.0, 95.0] {
        let misses = [1e-5, 5e-6, 1e-6, 2e-7].map(|acc| {
            let miss = volume_of(&chamfered_to(seam, acc)) - SEAM_FREE;
            assert!(
                miss.abs() <= acc * NETS,
                "seam {seam} to {acc}: off {miss:e}"
            );
            miss.abs()
        });
        assert!(
            misses[3] <= 0.25 * misses[0].max(misses[1]),
            "seam {seam}: the misses do not fall: {misses:?}"
        );
    }
}

/// The seam at (or within 0.0005 degrees of) the split rim's middle: the run's middle is the
/// seam's vertex, whose section holds (or passes within the zone of) the seam, so the rail on
/// the cylinder meets its face's own seam at the join; past it the rail is on the same face,
/// no leaving (row PF2971). Main and the pin build these at the per-link wedge (505.697).
#[test]
fn a_seam_at_the_rims_middle_leaves_the_chamfer_seam_free() {
    for seam in [90.0, 90.0005, 89.9995, -90.0] {
        let v = volume_of(&chamfered(seam));
        let rel = (v - SEAM_FREE) / SEAM_FREE;
        assert!(
            rel.abs() < 5e-8,
            "seam {seam}: {v} vs {SEAM_FREE} ({rel:e})"
        );
    }
}
