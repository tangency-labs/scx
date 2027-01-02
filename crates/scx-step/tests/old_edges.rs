// Written for solidcorex. Apache-2.0.
//! A step on a body that came with a fault (row `PF12554`, scx issue #3221; 09 §6, "Old faults in an edit's
//! check"): an imported block of 40 x 30 x 20 with one top edge written as a bow off its faces, past the ratio
//! limit of 0.01 mm, and an extrusion whose outline turns tighter than the resolution. What the body had before,
//! on what the step left alone or only trimmed, is `Findings::carried`, a warning; what the step made is a
//! finding as ever. The volumes are closed forms of the planes: the faces are exact, only the edge is off.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, Face, FaceId, Loop};
use scx_check::{Finding, Findings, Scope};
use scx_make::{Span, cylinder, extrude, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_surface::blend::Section;
use scx_surface::{Cylinder, Surface};
use scx_testkit::bodies::made::block;

mod prisms;
use prisms::prism;

const WHOLE: f64 = 40.0 * 30.0 * 20.0;

fn run<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (
        Document::default(),
        Settings::new().with_proofs(proofs),
        Stop::new(),
    );
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The cosine and sine of the angle with this slope.
fn turned(slope: f64) -> (f64, f64) {
    let cos = 1.0 / (1.0 + slope * slope).sqrt();
    (cos, slope * cos)
}

fn upright(at: [f64; 3]) -> Frame {
    Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap()
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    block(&upright(lo), size, &Document::default())
        .unwrap()
        .body
}

fn ball(at: [f64; 3], r: f64) -> Brep {
    run(Proofs::Prove, |cx| sphere(&upright(at), mm(r), cx))
        .unwrap()
        .body
}

fn rod(at: [f64; 3], r: f64, h: f64) -> Brep {
    run(Proofs::Prove, |cx| cylinder(&upright(at), mm(r), mm(h), cx))
        .unwrap()
        .body
}

/// The block whose top front edge (`y = 0`, `z = 20`) bows `off` under the top at its middle.
fn bowed(off: f64) -> Brep {
    let base = [[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]];
    let text = prism(base, 20.0, [0.0; 4], [2.0 * off, 0.0, 0.0, 0.0]);
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let mut read = run(Proofs::Prove, |cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert_eq!(read.built.len(), 1);
    read.built.remove(0).body
}

fn cut(proofs: Proofs, a: &Brep, b: &Brep) -> Brep {
    run(proofs, |cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn join(proofs: Proofs, a: &Brep, b: &Brep) -> Brep {
    run(proofs, |cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn edit(proofs: Proofs, now: &Brep, was: &Brep) -> Findings {
    run(proofs, |cx| {
        scx_check::check_edit(now, was, None, cx, Scope::Feature)
    })
    .unwrap()
}

fn widest(b: &Brep) -> f64 {
    b.edges()
        .filter_map(Edge::accuracy)
        .map(|r| r.acc.length().mm())
        .fold(0.0, f64::max)
}

fn holds(now: &Brep, want: f64, what: &str) {
    let v = vol(now);
    assert!((v - want).abs() < 1e-8 * want, "{what}: {v} for {want}");
}

/// `now` keeps the old fault as a warning and nothing else, has the volume `want`, and is saved and exported.
fn warned(proofs: Proofs, now: &Brep, was: &Brep, want: f64, what: &str) {
    holds(now, want, what);
    let found = edit(proofs, now, was);
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
    assert!(
        !found.carried.is_empty()
            && (found.carried.iter()).all(|f| matches!(f, Finding::WideEdge { .. })),
        "{what}: {:?}",
        found.carried
    );
    assert!(!found.is_clean() && !found.is_proved(), "{what}");
    // without the body before, the finding is one as before
    let plain = run(proofs, |cx| scx_check::check(now, cx, Scope::Feature)).unwrap();
    assert_eq!(plain.list, found.carried, "{what}");
    assert!(plain.carried.is_empty(), "{what}");
    // saved and exported
    let saved = scx_record::encode(now).unwrap();
    let back = scx_record::decode(&saved, &Document::default(), scx_record::Limits::DEFAULT);
    assert_eq!(scx_record::encode(&back.unwrap()).unwrap(), saved, "{what}");
    let file = run(proofs, |cx| {
        write_bodies("p", &[Body::new("p", now)], &WriteOptions::default(), cx)
    });
    assert!(file.is_ok(), "{what}: {:?}", file.err());
}

/// A hole and a ball away from the edge, cuts across it that leave a piece of it as far off, and one at a small
/// angle to it through its middle, from its front face.
#[test]
fn a_step_away_from_an_old_loose_edge_or_across_it_builds_with_a_warning() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let part = bowed(0.015);
        let hole = cut(proofs, &part, &rod([20.0, 15.0, -5.0], 3.0, 40.0));
        warned(proofs, &hole, &part, WHOLE - 180.0 * PI, "hole");
        let more = join(proofs, &part, &ball([80.0, 15.0, 5.0], 3.0));
        warned(proofs, &more, &part, WHOLE + 36.0 * PI, "ball");
        let end = cut(
            proofs,
            &part,
            &cuboid([25.0, -5.0, 12.0], [50.0, 40.0, 30.0]),
        );
        warned(proofs, &end, &part, WHOLE - 15.0 * 30.0 * 8.0, "end");
        let notch = cut(
            proofs,
            &part,
            &cuboid([15.0, -5.0, 12.0], [25.0, 5.0, 30.0]),
        );
        warned(proofs, &notch, &part, WHOLE - 10.0 * 5.0 * 8.0, "notch");
        // the step after it, on the body as it is now
        let next = cut(proofs, &notch, &rod([32.0, 20.0, -5.0], 2.0, 40.0));
        warned(proofs, &next, &notch, WHOLE - 400.0 - 80.0 * PI, "next");
        for slope in [0.001, 0.005, 0.1] {
            let (cos, sin) = turned(slope);
            let along = Vec3::new(cos, sin, 0.0);
            let out = Vec3::new(sin, -cos, 0.0);
            let at = Point3::new(20.0, 0.0, -50.0) - along * 100.0 + out * 10.0;
            let size = [200.0, 10.0, 100.0].map(mm);
            let frame = Frame::new(at, Vec3::Z, along).unwrap();
            let tool = block(&frame, size, &Document::default()).unwrap().body;
            let side = cut(proofs, &part, &tool);
            let want = WHOLE - 0.5 * 20.0 * 20.0 * slope * 20.0;
            warned(proofs, &side, &part, want, &format!("side {slope}"));
        }
    }
}

/// The edge that bows 0.015 mm is within 0.01 mm of its faces over its first 8 mm: 0.06 t (1 - t) under the top.
/// Cut there, what is left of it no longer carries the whole edge's 0.015.
#[test]
fn a_piece_that_lies_nearer_its_faces_loses_the_old_figure() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let part = bowed(0.015);
        let low = cut(
            proofs,
            &part,
            &cuboid([2.0, -5.0, 12.0], [50.0, 40.0, 30.0]),
        );
        holds(&low, WHOLE - 38.0 * 30.0 * 8.0, "low");
        let found = edit(proofs, &low, &part);
        assert!(found.is_clean(), "{found:?}");
        let needs = 0.06 * 0.05 * 0.95;
        let wide = widest(&low);
        assert!((needs..needs + 2e-4).contains(&wide), "{wide} for {needs}");
    }
}

/// A round far from the loose edge, and a round and a chamfer of an edge that ends on it: the corner they make
/// there records how far it stands from the loose edge's curve, so the step's check has nothing of the step's.
/// Past the ratio limit the old edge is warned of as before.
#[test]
fn a_blend_at_an_old_loose_edge_records_its_new_corner_and_passes() {
    let near = |e: &Edge<'_>, q: Point3| {
        let (s, t) = (e.start().point(), e.end().point());
        (s + (t - s) * 0.5).distance(q)
    };
    let blend = |part: &Brep, mid: Point3, (size, section): (Size, Section), proofs: Proofs| {
        let edge = part.edges().find(|e| near(e, mid) < 1e-9).unwrap();
        let ask = BlendAsk {
            edges: vec![edge.id()],
            size,
            section,
        };
        let made = run(proofs, |cx| {
            blend_with(part, &[ask], &BlendOptions::default(), cx)
        });
        made.unwrap().done.body
    };
    let round = || (Size::Radius(mm(2.0)), Section::Circle);
    let flat = || (Size::Chamfer(Chamfer::Equal(mm(2.0))), Section::Chord);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let part = bowed(0.015);
        let far = blend(&part, Point3::new(40.0, 30.0, 10.0), round(), proofs);
        warned(proofs, &far, &part, WHOLE - (4.0 - PI) * 20.0, "far");
        for off in [0.0005, 0.002, 0.005, 0.009, 0.015] {
            let part = bowed(off);
            for (ask, area) in [(round(), 4.0 - PI), (flat(), 2.0)] {
                let what = format!("{off} {proofs:?} {area}");
                let beside = blend(&part, Point3::new(0.0, 15.0, 20.0), ask, proofs);
                let want = WHOLE - area * 30.0;
                if off > 0.01 {
                    warned(proofs, &beside, &part, want, &what);
                } else {
                    holds(&beside, want, &what);
                    let found = edit(proofs, &beside, &part);
                    assert!(found.is_clean(), "{what}: {found:?}");
                }
                // the corner is 2 of 40 along the bow, which is a parabola
                let own: Vec<f64> = (beside.vertices())
                    .filter_map(scx_brep::Vertex::accuracy)
                    .map(|r| r.acc.length().mm())
                    .collect();
                let stands = 4.0 * off * 0.05 * 0.95;
                assert!(
                    own.len() == 1 && (own[0] - stands).abs() < 1e-7,
                    "{what}: {own:?} for {stands}"
                );
            }
        }
    }
}

/// A shell through the bottom: the loose edge stays as it is outside.
#[test]
fn a_shell_of_a_part_with_an_old_loose_edge_builds_with_a_warning() {
    let part = bowed(0.015);
    let low = |f: &Face<'_>| {
        f.loops()
            .flat_map(Loop::uses)
            .all(|u| u.edge().start().point().z.abs() < 1e-9)
    };
    let bottom: FaceId = part.faces().find(low).map(Face::id).unwrap();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = run(proofs, |cx| {
            scx_offset::shell(&part, &[bottom], mm(-2.0), scx_offset::Join::Extend, cx)
        })
        .unwrap();
        let want = WHOLE - 36.0 * 26.0 * 18.0;
        warned(proofs, &made.body, &part, want, "shell");
    }
}

/// What the step made itself is refused as ever: a corner of its own farther off the loose edge than a vertex may
/// be, the loose edge taken for the side of the tool's face, and a section of its own fitted past the limit.
#[test]
fn what_the_step_made_itself_stays_a_finding() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let part = bowed(0.025);
        let end = cut(
            proofs,
            &part,
            &cuboid([25.0, -5.0, 12.0], [50.0, 40.0, 30.0]),
        );
        let found = edit(proofs, &end, &part);
        assert!(
            matches!(found.list[..], [Finding::WideVertex { .. }]),
            "{:?}",
            found.list
        );
        assert!(matches!(found.carried[..], [Finding::WideEdge { .. }]));

        let skim = cut(
            proofs,
            &part,
            &cuboid([-5.0, -5.0, 19.95], [45.0, 35.0, 30.0]),
        );
        let found = edit(proofs, &skim, &part);
        assert!(
            matches!(found.list[..], [Finding::WideEdge { .. }]) && found.carried.is_empty(),
            "{found:?}"
        );

        let part = bowed(0.015);
        let (cos, sin) = turned(0.1);
        let along = Vec3::new(cos, 0.0, sin);
        let up = Vec3::new(-sin, 0.0, cos);
        let at = Point3::new(20.0, -50.0, 20.0) - along * 100.0;
        let size = [200.0, 130.0, 10.0].map(mm);
        let frame = Frame::new(at, up, along).unwrap();
        let tool = block(&frame, size, &Document::default()).unwrap().body;
        let lean = cut(proofs, &part, &tool);
        holds(&lean, WHOLE - 0.5 * 20.0 * 20.0 * 0.1 * 30.0, "lean");
        let found = edit(proofs, &lean, &part);
        assert!(
            matches!(found.list[..], [Finding::WideEdge { .. }])
                && matches!(found.carried[..], [Finding::WideEdge { .. }]),
            "{found:?}"
        );
    }
}

/// Five cubics and a line, in 700ths of 8.4 mm, extruded by 3.6: the outline turns tighter than the resolution at
/// one place, so two edges have a curve shape finding from the start. The area is Green's theorem on the cubics.
fn tight() -> (Brep, f64) {
    let to = |a: [f64; 2]| [a[0] * 0.012, a[1] * 0.012];
    let cubics = [
        [[20.0, 430.0], [10.0, 200.0], [60.0, 10.0], [180.0, 0.0]],
        [[180.0, 0.0], [300.0, 0.0], [380.0, 300.0], [340.0, 700.0]],
        [
            [340.0, 700.0],
            [344.0, 702.0],
            [214.0, 656.0],
            [215.0, 652.0],
        ],
        [
            [215.0, 652.0],
            [250.0, 420.0],
            [240.0, 170.0],
            [190.0, 160.0],
        ],
        [
            [190.0, 160.0],
            [150.0, 240.0],
            [140.0, 340.0],
            [135.0, 440.0],
        ],
    ]
    .map(|c| c.map(to));
    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    let at = |a: [f64; 2]| Point2::new(a[0], a[1]);
    let (first, last) = (cubics[0][0], cubics[4][3]);
    let mut area = 0.5 * cross(last, first);
    let mut outline = Vec::new();
    for [a, b, c, d] in cubics {
        area += (6.0 * cross(a, b)
            + 3.0 * cross(a, c)
            + cross(a, d)
            + 3.0 * cross(b, c)
            + 3.0 * cross(b, d)
            + 6.0 * cross(c, d))
            / 20.0;
        outline.push(Segment::Cubic {
            start: at(a),
            c1: at(b),
            c2: at(c),
            end: at(d),
        });
    }
    outline.push(Segment::Line {
        start: at(last),
        end: at(first),
    });
    let region = Region::drawn(outline, vec![], Document::default().resolution())
        .unwrap()
        .into_region()
        .unwrap();
    let span = Span::new(mm(0.0), mm(3.6));
    let made = run(Proofs::Prove, |cx| {
        extrude(&region, &Frame::WORLD, span, cx)
    });
    (made.unwrap().body, area.abs() * 3.6)
}

#[test]
fn a_curve_shape_the_body_had_is_a_warning_and_a_new_one_is_not() {
    let (part, whole) = tight();
    holds(&part, whole, "part");
    let shapes = |l: &[Finding]| (l.iter()).all(|f| matches!(f, Finding::CurveShape { .. }));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let had = run(proofs, |cx| scx_check::check(&part, cx, Scope::Feature)).unwrap();
        assert!(had.list.len() == 2 && shapes(&had.list), "{:?}", had.list);
        let more = join(proofs, &part, &ball([15.0, 0.0, 2.0], 0.9));
        holds(&more, whole + 0.972 * PI, "ball");
        let hole = cut(proofs, &part, &rod([1.2, 2.16, -1.0], 0.25, 6.0));
        holds(&hole, whole - 0.225 * PI, "hole");
        for made in [&more, &hole] {
            let found = edit(proofs, made, &part);
            assert!(found.list.is_empty(), "{:?}", found.list);
            assert_eq!(found.carried, had.list);
        }
        // cut in half, one of the two is left and the section has the same turn anew
        let half = cut(
            proofs,
            &part,
            &cuboid([-5.0, -5.0, -5.0], [15.0, 15.0, 1.8]),
        );
        holds(&half, 0.5 * whole, "half");
        let found = edit(proofs, &half, &part);
        assert!(
            found.list.len() == 1 && shapes(&found.list) && found.carried.len() == 1,
            "{found:?}"
        );
    }
}

/// A block whose back wall is a cubic with two triple knots 5e-7 mm apart: the poles between them are nearer than
/// the shape test allows, so both its long edges have a curve shape finding from the start. A hole away from the
/// place, and one through it. The volumes are the integral of the hole's chord times the wall's height.
#[test]
fn a_hole_in_a_wall_with_two_breaks_a_hair_apart_builds_with_a_warning() {
    let text = include_str!("data/block_wall_two_breaks_a_hair_apart.step");
    let ex = scx_p21::parse(text).unwrap().exchange;
    let read = run(Proofs::Prove, |cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    let part = &read.built[0].body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (x, r, want) in [(24.0, 1.5, 3500.276586445), (13.1, 1.3, 3523.694816434)] {
            let at = Frame::new(Point3::new(x, -5.0, 4.0), Vec3::Y, Vec3::X).unwrap();
            let tool = run(proofs, |cx| cylinder(&at, mm(r), mm(40.0), cx)).unwrap();
            let made = cut(proofs, part, &tool.body);
            holds(&made, want, "hole");
            let found = edit(proofs, &made, part);
            assert!(found.list.is_empty(), "{x}: {:?}", found.list);
            assert!(
                !found.carried.is_empty()
                    && (found.carried.iter()).all(|f| matches!(f, Finding::CurveShape { .. })),
                "{x}: {:?}",
                found.carried
            );
        }
    }
}

/// A thin rod cut lengthwise by a plane that leans 0.0004 off its axis: the section is an ellipse of 100 by 0.04 mm
/// whose ends turn tighter than the resolution, which is no fault between that plane and that cylinder. Once a step
/// has put another wall there the same ellipse on the same stretch is one, and new.
#[test]
fn a_tight_section_its_old_wall_cleared_is_a_new_fault() {
    let rod = rod([0.0, 0.0, 0.0], 0.02, 140.0);
    let (cos, sin) = turned(0.0004);
    let along = Vec3::new(sin, 0.0, cos);
    let out = Vec3::new(cos, 0.0, -sin);
    let at = Point3::new(0.0, -1.0, 70.0) - along * 100.0;
    let frame = Frame::new(at, along, out).unwrap();
    let tool = block(&frame, [2.0, 2.0, 200.0].map(mm), &Document::default());
    let shapes = |l: &[Finding]| {
        (l.iter())
            .filter(|f| matches!(f, Finding::CurveShape { .. }))
            .count()
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let part = cut(proofs, &rod, &tool.as_ref().unwrap().body);
        let alone = run(proofs, |cx| scx_check::check(&part, cx, Scope::Full)).unwrap();
        assert_eq!(shapes(&alone.list), 0, "{:?}", alone.list);
        let mut d = part.edit();
        for f in part.faces() {
            if let Surface::Cylinder(c) = f.surface() {
                let wider = Cylinder::new(*c.frame(), mm(0.020_000_5), c.sense()).unwrap();
                d.face_mut(f.id()).unwrap().surface = Surface::Cylinder(wider);
            }
        }
        let now = d.finish(&Document::default()).unwrap().0;
        let found = edit(proofs, &now, &part);
        assert!(shapes(&found.list) > 0, "{:?}", found.list);
        assert_eq!(shapes(&found.carried), 0);
        // from a body that has the other wall already it is an old one
        let found = edit(proofs, &now.clone(), &now);
        assert!(shapes(&found.carried) > 0 && shapes(&found.list) == 0);
    }
}
