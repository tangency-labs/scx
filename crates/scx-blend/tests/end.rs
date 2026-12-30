// Written for solidcorex. Apache-2.0.
//! Ends at a smooth vertex against closed forms (row `BL10`'s truth). A round along a line
//! between two planes that runs on tangentially into an unasked sharp edge stops at the
//! plane through the vertex square to the edge: the round's section there is the rib, and a
//! plane cap closes the round between the rib and the vertex. Removed volume is the
//! section's area `(1 − π/4) r²` times the round's length exactly (each end is square to the
//! edge), each body passes the check as a solid, and a repeat run gives the same record
//! bytes.
//!
//! A chamfer ends on the same cap, its section's line the rib (row `PF939`). An end that runs
//! out stays `BL10`'s.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{
    BlendAsk, Blended, Chamfer, CornerEvent, CornerKind, CornerRoute, EdgeLaw, EndKind,
    InsertError, Size, blend, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self as rel, Map};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn extrude(segs: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// A prism `h` high on the polygon `pts` (its sides in order, collinear runs kept as
/// separate sides, so each split point is a vertex with a smooth seam below it).
fn prism(pts: &[[f64; 2]], h: f64) -> Brep {
    let n = pts.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    extrude(segs, h)
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(edges: Vec<EdgeId>, r: f64, section: Section) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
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

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The corner section's area at `r`.
fn section(r: f64) -> f64 {
    (1.0 - FRAC_PI_4) * r * r
}

/// The plane faces square to x at `x`: the caps there.
fn caps_at(b: &Brep, x: f64) -> usize {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(pl) => {
                let fr = pl.frame();
                Vec3::from(fr.z()).cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12
                    && (fr.origin().x - x).abs() < 1e-12
            }
            _ => false,
        })
        .count()
}

/// Blends `asks` twice: both runs pass, are solids, and give the same record bytes.
fn twice(body: &Brep, asks: &[BlendAsk]) -> Brep {
    let a = run(body, asks).unwrap().done.body;
    let b = run(body, asks).unwrap().done.body;
    sound(&a);
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    a
}

#[test]
fn a_round_on_part_of_a_split_edge_ends_on_a_cap_at_the_split() {
    // the front top edge split at x = 6: the round on its first part ends at the split
    let body = prism(
        &[
            [0.0, 0.0],
            [6.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ],
        10.0,
    );
    let before = vol(&body);
    let part = edge_at(&body, p(3.0, 0.0, 10.0));
    for r in [0.5, 2.0, 3.0] {
        let out = twice(&body, &[ask(vec![part], r, Section::Circle)]);
        close(vol(&out), before - section(r) * 6.0);
        assert_eq!(caps_at(&out, 6.0), 1);
    }
}

#[test]
fn a_round_on_the_middle_of_a_split_edge_is_capped_at_both_ends() {
    let body = prism(
        &[
            [0.0, 0.0],
            [3.0, 0.0],
            [7.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ],
        10.0,
    );
    let before = vol(&body);
    let middle = edge_at(&body, p(5.0, 0.0, 10.0));
    for r in [0.5, 1.5] {
        let out = twice(&body, &[ask(vec![middle], r, Section::Circle)]);
        close(vol(&out), before - section(r) * 4.0);
        assert_eq!(caps_at(&out, 3.0), 1);
        assert_eq!(caps_at(&out, 7.0), 1);
    }
}

/// A chamfer was refused here under row `BL10`, whose cap was built and tested for rounds only.
/// The cap needs nothing of the arc: the section at the vertex lies in the plane square to the
/// edge whatever its shape, a chamfer's as a line. The pin builds both (9/20/13).
#[test]
fn a_smooth_end_routes_to_the_cap_for_a_round_and_a_chamfer() {
    let split = prism(
        &[
            [0.0, 0.0],
            [6.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ],
        10.0,
    );
    for m in [Map::IDENTITY, rel::mirrored(), rel::turned()] {
        let body = rel::moved(&split, &m).unwrap();
        let part = edge_at(&body, m.point(p(3.0, 0.0, 10.0)));
        for (kind, r) in [Section::Circle, Section::Chord]
            .into_iter()
            .flat_map(|k| [0.5, 1.0, 2.0].map(|r| (k, r)))
        {
            let asks = [ask(vec![part], r, kind)];
            let pl = plan(
                &body,
                &asks,
                Document::default().resolution().approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let c = pl
                .corners()
                .iter()
                .find(|c| matches!(c.kind(), CornerKind::End(EndKind::AtSmooth { .. })))
                .unwrap();
            let route = classify(&body, &pl, &asks, c, &scx_blend::BlendOptions::default());
            assert!(matches!(
                route,
                CornerRoute::Built(CornerEvent::End(EndKind::AtSmooth { .. }))
            ));
            let out = twice(&body, &asks);
            let area = match kind {
                Section::Circle => section(r),
                _ => 0.5 * r * r,
            };
            close(vol(&out), 1000.0 - area * 6.0);
            assert!(sampled_warnings(&out).is_empty());
            let counts = (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            );
            assert_eq!(counts, (9, 20, 13), "{} {kind:?} {r}", m.name);
        }
    }
}

/// The two outer parts of an edge split in three, chamfered in either order: a cap each.
#[test]
fn two_parts_of_a_split_edge_are_chamfered_in_either_order() {
    let split = prism(
        &[
            [0.0, 0.0],
            [3.0, 0.0],
            [7.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ],
        10.0,
    );
    for m in [Map::IDENTITY, rel::mirrored(), rel::turned()] {
        let body = rel::moved(&split, &m).unwrap();
        let [a, b] = [1.5, 8.5].map(|x| edge_at(&body, m.point(p(x, 0.0, 10.0))));
        for order in [vec![a, b], vec![b, a]] {
            let out = twice(&body, &[ask(order, 1.0, Section::Chord)]);
            close(vol(&out), 1000.0 - 0.5 * 6.0);
        }
    }
}

/// The cap takes every section and size along the part ending at the split: a law from either
/// end, a chamfer of two distances either way round and a chord width, each against its closed
/// form. The section's area integrated along the part: `d` running from 1 to 2 over its 6
/// gives `d²` a mean of 7/3.
#[test]
fn a_cap_ends_laws_distances_and_widths() {
    let split = prism(
        &[
            [0.0, 0.0],
            [6.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ],
        10.0,
    );
    let mean = 7.0 / 3.0;
    for m in [Map::IDENTITY, rel::mirrored(), rel::turned()] {
        let body = rel::moved(&split, &m).unwrap();
        let part = edge_at(&body, m.point(p(3.0, 0.0, 10.0)));
        let edge = body.edge(part).unwrap();
        let faces: Vec<_> = edge.fins().map(|f| f.face).collect();
        let law = |from| {
            let law = EdgeLaw::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[mm(1.0), mm(2.0)],
                from,
            );
            Size::law(law.unwrap())
        };
        let mut sizes = vec![];
        for from in [edge.start().id(), edge.end().id()] {
            sizes.push((law(from), Section::Circle, (1.0 - FRAC_PI_4) * mean * 6.0));
            sizes.push((law(from), Section::Chord, 0.5 * mean * 6.0));
        }
        for &along in &faces {
            let (first, second) = (mm(1.0), mm(2.0));
            let size = Size::Chamfer(Chamfer::Distances {
                first,
                second,
                along,
            });
            sizes.push((size, Section::Chord, 6.0));
        }
        let width = Size::ChordWidth(mm(1.0));
        sizes.push((
            width.clone(),
            Section::Circle,
            section(0.5_f64.sqrt()) * 6.0,
        ));
        sizes.push((width, Section::Chord, 0.25 * 6.0));
        for (size, section, off) in sizes {
            let asks = [BlendAsk {
                edges: vec![part],
                size,
                section,
            }];
            let out = twice(&body, &asks);
            close(vol(&out), 1000.0 - off);
            assert!(sampled_warnings(&out).is_empty());
        }
    }
}

/// The outline of both bodies below: a line along `y = 0` running on at `x = 20` into an arc of
/// radius 8, which ends in a corner after 60 degrees, a line from there to `y = 30`, and back.
fn line_arc_corner() -> Vec<Segment> {
    let q = Point2::new;
    let corner = arc_at(60.0);
    vec![
        Segment::line(q(0.0, 0.0), q(20.0, 0.0)),
        Segment::arc(q(20.0, 8.0), q(20.0, 0.0), corner, Sense::Forward),
        Segment::line(corner, q(corner.x, 30.0)),
        Segment::line(q(corner.x, 30.0), q(0.0, 30.0)),
        Segment::line(q(0.0, 30.0), q(0.0, 0.0)),
    ]
}

/// The point of that arc `degrees` round from its start.
fn arc_at(degrees: f64) -> Point2 {
    let a = degrees.to_radians();
    Point2::new(20.0 + 8.0 * fmath::sin(a), 8.0 - 8.0 * fmath::cos(a))
}

/// `body` with the edges at `picks` blended at `size`, checked in full, on the body as it is,
/// mirrored and turned, picked in either order, under both proof modes: each volume.
fn every_way(body: &Brep, picks: &[Point3], size: f64, section: Section, faces: usize) -> Vec<f64> {
    let mut volumes = Vec::new();
    for m in [Map::IDENTITY, rel::mirrored(), rel::turned()] {
        let body = rel::moved(body, &m).unwrap();
        let edges: Vec<EdgeId> = picks.iter().map(|&q| edge_at(&body, m.point(q))).collect();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for edges in [edges.clone(), edges.iter().rev().copied().collect()] {
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let out = blend(&body, &[ask(edges, size, section)], &mut cx)
                    .unwrap_or_else(|e| panic!("{} {proofs:?} {section:?} {size}: {e}", m.name))
                    .done
                    .body;
                sound(&out);
                let full = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
                assert_eq!(full.class, Class::Solid, "{} {proofs:?}: {full:?}", m.name);
                assert_eq!(out.faces().count(), faces, "{} {proofs:?} {size}", m.name);
                volumes.push(vol(&out));
            }
        }
    }
    volumes
}

/// A boss on a floor: chamfers along two edges of its foot and up the upright edge at the far
/// end of one. The other foot edge runs on into the arc's, so its chamfer ends on a cap at
/// `x = 20`, where no crossing of its rail is read; that says nothing of the corner at `(0, 0)`.
///
/// By hand, at `c`: the feet add `c^2 / 2` over 30 and 20 and `c^3 / 3` round the corner. The
/// upright takes `15 c^2 / 2` off, less what lies under the foot chamfer's plane carried on
/// inward, `2 c^3 / 3`: together `17.5 c^2 + c^3`.
#[test]
fn a_foot_chamfer_capped_at_one_end_leaves_the_corner_at_the_other_its_own() {
    let doc = Document::default();
    let q = Point2::new;
    let sides = [
        q(-20.0, -20.0),
        q(50.0, -20.0),
        q(50.0, 50.0),
        q(-20.0, 50.0),
    ];
    let floor = (0..4)
        .map(|i| Segment::line(sides[i], sides[(i + 1) % 4]))
        .collect();
    let region = Region::new(floor, vec![], doc.resolution()).unwrap();
    let floor = made::extrude(&region, &Frame::WORLD, Span::new(mm(-10.0), mm(0.0)), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let boss = extrude(line_arc_corner(), 15.0);
    let body = boolean(&floor, &boss, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let before = vol(&body);
    let picks = [p(0.0, 15.0, 0.0), p(10.0, 0.0, 0.0), p(0.0, 30.0, 7.5)];
    for c in [0.5, 1.0, 3.0] {
        for v in every_way(&body, &picks, c, Section::Chord, 16) {
            close(v, before + 17.5 * c * c + c * c * c);
        }
    }
}

/// A block whose top side edge is rounded 3 first; then its bottom arc edge, the upright edge
/// at the arc's end and that edge's run on over the round, at 0.5. The bottom arc's round ends
/// on a cap where the arc meets the front line. The volumes are integrals worked out apart from
/// the kernel: each round's sections square to its ball's path, and at the bottom corner both
/// cuts run on until they meet, level by level. They are good to about 3e-6.
#[test]
fn a_bottom_arc_capped_at_one_end_leaves_the_upright_corner_its_own() {
    let block = extrude(line_arc_corner(), 30.0);
    let corner = arc_at(60.0);
    let side = edge_at(&block, p(corner.x, 0.5 * (corner.y + 30.0), 30.0));
    let body = twice(&block, &[ask(vec![side], 3.0, Section::Circle)]);
    let middle = arc_at(30.0);
    let picks = [
        p(middle.x, middle.y, 0.0),
        p(corner.x, corner.y, 13.5),
        run_middle(&body, corner),
    ];
    for (section, truth) in [
        (Section::Chord, 23_940.181_069),
        (Section::Circle, 23_941.040_236),
    ] {
        for v in every_way(&body, &picks, 0.5, section, 14) {
            assert!(
                (v - truth).abs() <= 1e-5,
                "{section:?}: {v} against {truth}"
            );
        }
    }
}

/// The middle of the edge that runs on up from `corner` over the side's round, 27 up.
fn run_middle(body: &Brep, corner: Point2) -> Point3 {
    let foot = p(corner.x, corner.y, 27.0);
    body.edges()
        .find_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
                let middle = curve.point(interval.mid());
                let starts = ends.iter().any(|&q| (q - foot).length() < 1e-6);
                (starts && middle.z > 27.0 && middle.y < corner.y - 1e-3).then_some(middle)
            }
            EdgeShape::Collapsed => None,
        })
        .unwrap()
}
