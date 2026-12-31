// Written for solidcorex. Apache-2.0.
//! The work and the warnings of lines drawn back on a blended floor (row PF9587).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_boolean::{BooleanError, BooleanOp, Cut, boolean};
use scx_brep::op::{Cx, Mm, NoTrace, PlainCx, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use super::{MayGo, drawn_back, imprint_met};
use crate::insert::blend_placed;
use crate::{BlendAsk, BlendOptions, Size};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(z: f64) -> Frame {
    let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    Frame::new(Point3::new(0.0, 0.0, z), up, x).unwrap()
}

/// A plate of 20 x 20, its top at `z = 0`, with a boss of radius 6 on it, and the plate's top.
fn plate() -> (Brep, FaceId) {
    let doc = Document::default();
    let low = Frame::new(
        Point3::new(-10.0, -10.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let block = made::block(&low, [20.0, 20.0, 5.0].map(mm), &doc).unwrap();
    let boss = made::cylinder(&frame(0.0), mm(6.0), mm(10.0), &doc).unwrap();
    let mut plain = PlainCx::new();
    let body = boolean(
        &block.body,
        &boss.body,
        BooleanOp::Union,
        &mut plain.cx(&doc),
    )
    .unwrap()
    .body;
    let top = body
        .faces()
        .find(|f| {
            f.loops().len() == 2
                && f.uses().all(|u| match u.edge().shape() {
                    EdgeShape::Curve { curve, interval } => {
                        curve.point(interval.mid()).z.abs() < 1e-9
                    }
                    EdgeShape::Collapsed => false,
                })
        })
        .unwrap()
        .id();
    (body, top)
}

fn line(a: [f64; 2], b: [f64; 2]) -> Cut {
    let [a, b] = [a, b].map(|p| Point3::new(p[0], p[1], 0.0));
    let long = (b - a).length();
    let line = Line::new(a, (b - a) * (1.0 / long)).unwrap();
    Cut::over(Curve::Line(line), Extent1d::new(0.0, long).unwrap())
}

/// Three lines inside the boss's foot, which cut nothing of the plate's top, before one that
/// cuts it: four readings. Each comes off the one budget: what they need together builds, and one unit
/// less, enough for any one of them, does not.
#[test]
fn every_reading_of_the_curves_comes_off_one_budget() {
    let doc = Document::default();
    let (body, top) = plate();
    let cuts = vec![
        line([-1.0, 1.0], [1.0, 1.0]),
        line([-1.0, 2.0], [1.0, 2.0]),
        line([-1.0, 3.0], [1.0, 3.0]),
        line([-10.0, 8.0], [10.0, 8.0]),
    ];
    let run = |cuts: &[Cut], limit: u64| {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::new(limit);
        let made = imprint_met(&body, top, cuts.to_vec(), &mut budget, &mut cx);
        assert_eq!(cx.scratch.unreported(), 0, "counted once");
        (made, budget.used())
    };
    let plenty = 1_000_000;
    let (whole, all) = run(&cuts, plenty);
    assert!(whole.unwrap().is_some());
    // the readings one by one: the four curves, then without the first, ...
    let missed: Vec<u64> = (0..3)
        .map(|k| {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = scx_boolean::imprint_curves(&body, top, &cuts[k..], &mut cx);
            assert!(made.is_err());
            cx.scratch.unreported()
        })
        .collect();
    let (last, alone) = run(&cuts[3..], plenty);
    assert!(last.unwrap().is_some());
    assert!(missed.iter().all(|&w| w > 0) && alone > 0);
    assert_eq!(all, missed.iter().sum::<u64>() + alone);
    assert!(missed.iter().all(|&w| w < all - 1) && alone < all - 1);
    assert!(run(&cuts, all).0.is_ok());
    for limit in [missed[0], all - 1] {
        let (short, used) = run(&cuts, limit);
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{limit} of {all}: {short:?}"
        );
        assert!(used > limit);
    }
    // nothing of the curves cuts: no body, and the work is still charged
    let (none, used) = run(&cuts[..1], plenty);
    assert!(none.unwrap().is_none() && used > 0);
}

/// The whole operation: a budget short of the lines' share ends it as spent, not as a line that is
/// not put back.
#[test]
fn a_blend_with_no_budget_left_for_its_lines_is_out_of_budget() {
    let doc = Document::default();
    let (body, top) = plate();
    let foot = foot(&body);
    let ask = BlendAsk {
        edges: vec![foot],
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    };
    let opts = BlendOptions::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let blended = blend_placed(&body, &[ask], &opts, crate::plan::Earlier::default(), cx).unwrap();
    let cuts = [line([-10.0, 8.0], [10.0, 8.0])];
    let short = drawn_back(blended, top, (&cuts, MayGo::Yes), &mut Budget::new(3), cx).unwrap_err();
    assert_eq!(short.kind(), ErrorKind::Exhausted, "{short}");
    assert!(matches!(short, crate::InsertError::Exhausted(_)), "{short}");
}

fn foot(body: &Brep) -> EdgeId {
    body.edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if c.frame().origin().z.abs() < 1e-9)
        })
        .unwrap()
        .id()
}

/// What the blend said stands: of the pick it used up, as said, and of an edge a line drawn back
/// parts, on each of its pieces.
#[test]
fn what_the_blend_said_is_still_said_with_the_lines_drawn_back() {
    let doc = Document::default();
    let (body, top) = plate();
    let foot = foot(&body);
    let ask = BlendAsk {
        edges: vec![foot],
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    };
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let mut blended = blend_placed(
        &body,
        &[ask],
        &BlendOptions::default(),
        crate::plan::Earlier::default(),
        cx,
    )
    .unwrap();
    assert!(blended.done.body.edge(foot).is_none());
    // the side x = 10 of the top
    let side = blended
        .done
        .body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m.x - 10.0).abs() < 1e-9 && m.y.abs() < 1e-9 && m.z.abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let kind = WarningKind::ChamferRanRound {
        at: [0.0, 0.0, 0.0].map(Mm::new),
    };
    let on = |e: EdgeId| Warning {
        entity: Entity::Edge(e),
        kind,
    };
    blended.done.report.warnings = vec![on(foot), on(side)];
    let cuts = [line([-10.0, 8.0], [10.0, 8.0])];
    let mut budget = Budget::new(1_000_000);
    let made = drawn_back(blended, top, (&cuts, MayGo::Yes), &mut budget, cx).unwrap();
    let pieces = &made.done.changes.edges.split_of(side).unwrap().pieces;
    assert_eq!(pieces.len(), 2);
    let said = &made.done.report.warnings;
    assert_eq!(said.len(), 3, "{said:?}");
    for e in pieces.iter().copied().chain([foot]) {
        assert!(said.contains(&on(e)), "{said:?}");
    }
}

/// A curve that cannot be drawn again, one that ends in the middle of the floor, is a refusal: the blend
/// is not returned without it.
#[test]
fn a_line_that_does_not_go_back_refuses_the_blend() {
    let doc = Document::default();
    let (body, top) = plate();
    let ask = BlendAsk {
        edges: vec![foot(&body)],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let opts = BlendOptions::default();
    let blended = blend_placed(&body, &[ask], &opts, crate::plan::Earlier::default(), cx).unwrap();
    let cuts = [line([-10.0, 8.0], [0.0, 8.0])];
    let mut budget = Budget::new(1_000_000);
    let kept = drawn_back(blended, top, (&cuts, MayGo::Yes), &mut budget, cx).unwrap_err();
    assert!(
        matches!(kept, crate::InsertError::SplitBack { face, .. } if face == top),
        "{kept:?}"
    );
}
