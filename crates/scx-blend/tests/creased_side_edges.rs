// Written for solidcorex. Apache-2.0.
//! Row `PF2725`, its review: a side edge reads smooth past the rounding only where its crease
//! is unresolved where the round meets it, with the round's real reach, and never between flat
//! walls however they are stored.
//!
//! - SolidCraft's thin groove (`tests/data/groove_floor_chamfer.txt`, the reshaped body of
//!   PF2615's groove-chamfer capture): the chamfer 0.3 of its floor loop builds Full-clean
//!   (refused `JoinUncrossed` before PF2725). Its wall side edges fold 4e-8 to 1e-7 rad; the
//!   rail leaving a wall reads them as seams where it crosses them.
//! - A prism lofted with one bottom side edge whose fold runs from 1e-4 rad at its foot to
//!   about minus that at its top (so about 1e-6 at its middle): the round of the two bottom
//!   edges at its foot reads the fold at the vertex, sharp, and builds as before PF2725 (a
//!   reading at the edge's middle read it smooth and refused `Rib`).
//! - A plate whose two walls meet at a kink of 3e-4 and 5e-4 degrees, the walls stored as
//!   NURBS images of their planes: the mitred round and chamfer of the two top edges build
//!   Full-clean with the exact mitre's volume (closed form), as with plane walls (a test of
//!   the surface's kind read them as curved walls, smooth, and refused `Rib`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, TurnChoice, blend, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_make::loft::{Loft, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section as BlendSection;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The volume and its estimated error.
fn vol(b: &Brep) -> (f64, f64) {
    let v = volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (v.value, v.error)
}

/// `out` checked Full: clean and solid.
fn assert_clean(out: &Brep, what: &str) {
    let found = with_cx(|cx| scx_check::check(out, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{what}: {:?}", found.list);
    assert_eq!(found.class, Class::Solid, "{what}");
}

#[test]
fn the_groove_floor_chamfer_builds_full_clean() {
    let text = include_str!("data/groove_floor_chamfer.txt");
    let part =
        scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap();
    let doc = Document::with_resolution(part.resolution());
    let edges = [199, 200, 198, 193, 197, 194, 196, 195]
        .map(EdgeId::from_raw)
        .to_vec();
    let asks = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.3))),
        section: BlendSection::Chord,
    }];
    let mut plain = PlainCx::with_budget(1 << 30);
    let out = blend_with(&part, &asks, &BlendOptions::default(), &mut plain.cx(&doc))
        .unwrap()
        .done
        .body;
    assert_clean(&out, "groove floor chamfer");
    // the chamfer stands proud of the rod past the walls' rims: it adds material, at most its
    // triangle (half 0.3 squared) along a loop shorter than 80
    let added = vol(&out).0 - vol(&part).0;
    assert!(added > 0.0 && added < 0.5 * 0.09 * 80.0, "added {added}");
}

/// A prism lofted from z = 0 to z = 20: its bottom side kinks at (0, -5) by `f0` at the base
/// and `fh` at the top (wall B twisted between), so the vertical side edge between wall A (a
/// plane) and wall B folds by `f0` at its foot.
fn twisted(f0: f64, fh: f64) -> (Brep, FaceId, [FaceId; 2]) {
    let p = Point2::new;
    let sec = |z: f64, f: f64| {
        let at = Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let q = p(10.0, -5.0 + 10.0 * tan(f));
        Section::new(
            at,
            vec![
                Segment::line(p(-10.0, -5.0), p(0.0, -5.0)),
                Segment::line(p(0.0, -5.0), q),
                Segment::line(q, p(10.0, 5.0)),
                Segment::line(p(10.0, 5.0), p(-10.0, 5.0)),
                Segment::line(p(-10.0, 5.0), p(-10.0, -5.0)),
            ],
        )
    };
    let m = with_cx(|cx| loft(&[sec(0.0, f0), sec(20.0, fh)], &Loft::new(), cx)).unwrap();
    let base = m.faces.start.unwrap();
    (m.body, base, [m.faces.walls[0], m.faces.walls[1]])
}

/// The edge `f` and `g` share.
fn common(body: &Brep, f: FaceId, g: FaceId) -> EdgeId {
    body.edges()
        .find(|e| e.fins().any(|x| x.face == f) && e.fins().any(|x| x.face == g))
        .map(Edge::id)
        .unwrap()
}

#[test]
fn a_side_edge_folded_at_its_foot_is_read_there() {
    for f0 in [1e-4, 3e-4] {
        let (part, base, [a, b]) = twisted(f0, 2e-6 - f0);
        let asks = [BlendAsk {
            edges: vec![common(&part, base, a), common(&part, base, b)],
            size: Size::Radius(Length::from_mm(0.3)),
            section: BlendSection::Chord,
        }];
        let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
        assert_clean(&out, &format!("fold {f0}"));
        // a chord of a right wedge's ball cuts half the radius squared along the two bottom
        // edges, 10 and (to first order) 10 long; wall B, twisted by about `2 f0` over its
        // height of 20, leans from square to the base by up to `f0` along its 10, which moves
        // the cut by less than `f0` in all (0.45 `f0` here)
        let removed = vol(&part).0 - vol(&out).0;
        let want = 0.5 * 0.09 * 20.0;
        assert!((removed - want).abs() < f0, "fold {f0}: removed {removed}");
    }
}

/// The prism of `pts` from z = 0 to z = 2.
fn prism(pts: &[(f64, f64)]) -> Brep {
    let doc = Document::default();
    let p = |q: (f64, f64)| Point2::new(q.0, q.1);
    let segs: Vec<Segment> = (0..pts.len())
        .map(|i| Segment::line(p(pts[i]), p(pts[(i + 1) % pts.len()])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edge whose middle is `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let (p0, p1) = (curve.point(interval.min()), curve.point(interval.max()));
            (p0 + (p1 - p0) * 0.5 - q).length() < 1e-6
        })
        .unwrap()
        .id()
}

/// `body` with `faces` stored as NURBS images of their surfaces over their boxes.
fn as_nurbs(body: &Brep, faces: &[FaceId]) -> Brep {
    let mut draft = body.clone().into_draft();
    for &f in faces {
        let face = body.face(f).unwrap();
        let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

#[test]
fn flat_walls_stored_as_nets_keep_the_exact_mitre() {
    for kink in [3e-4_f64, 5e-4] {
        for round in [true, false] {
            // walls 50 and 40 long meeting at (50, 0), the second turned out by `kink`
            // degrees (convex)
            let t = -kink.to_radians();
            let (c, s) = (cos(t), sin(t));
            let (u, n) = ([c, s], [s, -c]);
            let local = [
                (0.0, 0.0),
                (50.0, 0.0),
                (50.0 + 40.0 * u[0], 40.0 * u[1]),
                (50.0 + 40.0 * u[0] + 30.0 * n[0], 40.0 * u[1] + 30.0 * n[1]),
                (0.0, -30.0),
            ];
            let area = (0..local.len())
                .map(|i| {
                    let (a, b) = (local[i], local[(i + 1) % local.len()]);
                    a.0 * b.1 - b.0 * a.1
                })
                .sum::<f64>()
                .abs()
                / 2.0;
            let flat = prism(&local);
            let side = edge_at(&flat, Point3::new(50.0, 0.0, 1.0));
            let walls: Vec<FaceId> = flat.edge(side).unwrap().fins().map(|f| f.face).collect();
            let part = as_nurbs(&flat, &walls);
            let ask = BlendAsk {
                edges: vec![
                    edge_at(&part, Point3::new(25.0, 0.0, 2.0)),
                    edge_at(&part, Point3::new(50.0 + 20.0 * u[0], 20.0 * u[1], 2.0)),
                ],
                size: if round {
                    Size::Radius(Length::from_mm(1.0))
                } else {
                    Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0)))
                },
                section: if round {
                    BlendSection::Circle
                } else {
                    BlendSection::Chord
                },
            };
            let options = BlendOptions {
                turn: TurnChoice::Mitre,
                ..BlendOptions::default()
            };
            let what = format!("kink {kink} round {round}");
            let out = with_cx(|cx| blend_with(&part, &[ask], &options, cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            assert_clean(&out, &what);
            // the section's area along the 90 of edge, less the mitre's wedge at the convex
            // kink: twice the section's first moment about the edge times tan(kink / 2)
            let quarter = core::f64::consts::PI / 4.0;
            let (a, m) = if round {
                (1.0 - quarter, 5.0 / 6.0 - quarter)
            } else {
                (0.5, 1.0 / 6.0)
            };
            let want = 90.0 * a - 2.0 * m * tan(kink.to_radians() / 2.0);
            let off = 2.0 * area - vol(&out).0;
            assert!(
                ((off - want) / want).abs() < 1e-11,
                "{what}: off {off} want {want}"
            );
        }
    }
}
