// Written for solidcorex. Apache-2.0.
//! What setting lone vertices aside and putting them back costs.

use scx_brep::Document;
use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

use super::*;
use crate::touching_rims::tests::paid_and_polled;

/// A 20 mm cube with a hollow of 10 mm in it, and `n` lone vertices beside it and `n` in the hollow.
fn hollow_with(n: usize) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let block = |at: f64, size: f64| {
        let frame = Frame::new(Point3::new(at, at, at), Vec3::Z, Vec3::X).unwrap();
        let made = scx_make::block(&frame, [mm(size); 3], &mut PlainCx::new().cx(&doc));
        made.unwrap().body
    };
    let (cube, inner) = (block(0.0, 20.0), block(5.0, 10.0));
    let cut = boolean(
        &cube,
        &inner,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    );
    let body = cut.unwrap().body;
    let mut regions = body.regions();
    let hollow = regions.find(|r| !r.is_solid() && !r.is_outside()).unwrap();
    let mut draft = body.edit();
    for (region, from) in [(RegionId::OUTSIDE, 30.0), (hollow.id(), 7.0)] {
        for i in 0..n {
            let at = from + 5.0 * i as f64 / n as f64;
            let record = VertexRecord::new(Point3::new(at, from, from));
            let mut shell = ShellRecord::new(region);
            shell.lone_vertices.push(draft.add_vertex(record).unwrap());
            draft.add_shell(shell).unwrap();
        }
    }
    draft.finish(&doc).unwrap().0
}

/// Out of the body and back into it: paid by the vertex and polled, out of budget one unit short, and
/// the same body again. Four times the vertices cost about four times as much.
#[test]
fn lone_vertices_set_aside_are_paid_for_one_by_one() {
    let cost = |n: usize| {
        let body = hollow_with(n);
        paid_and_polled(&|budget, stop| {
            let (doc, settings) = (Document::default(), Settings::new());
            let mut scratch = Scratch::new();
            let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let aside = points(&body, budget, &cx).map_err(|e| e.kind())?.unwrap();
            assert_eq!(aside.part.vertices().len(), 16);
            let mut changes = Changes::default();
            let part = aside.part.clone();
            let back = aside.put_back(&part, &mut changes, 0, budget, &cx);
            let back = back.map_err(|e| e.kind())?.unwrap();
            let lone = |out: bool| -> usize {
                let there = back.shells().filter(|s| s.region().is_outside() == out);
                there.map(|s| s.lone_vertices().len()).sum()
            };
            assert_eq!([lone(true), lone(false)], [n, n]);
            assert_eq!(changes.vertices.created.len(), 2 * n);
            Ok(())
        })
    };
    let (few, many) = (cost(8), cost(32));
    assert!(many > 2 * few && many < 5 * few, "{few} {many}");
}

/// Ids of removed shells are paid for and polled in blocks, before the last shell and behind it: with a
/// lone vertex behind them in the pass over the shells and in both copies, with none in the pass alone.
#[test]
fn removed_shells_are_paid_for_wherever_they_were() {
    const BLOCKS: usize = 4096;
    let cost = |blocks: usize, vertex: bool| {
        let doc = Document::default();
        let mut draft = hollow_with(0).edit();
        for _ in 0..blocks * SLOTS {
            let empty = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE));
            draft.remove_shell(empty.unwrap());
        }
        if vertex {
            let record = VertexRecord::new(Point3::new(30.0, 30.0, 30.0));
            let mut shell = ShellRecord::new(RegionId::OUTSIDE);
            shell.lone_vertices.push(draft.add_vertex(record).unwrap());
            draft.add_shell(shell).unwrap();
        }
        let body = draft.finish(&doc).unwrap().0;
        assert!(body.shell_slots() >= blocks * SLOTS);
        let walk = |budget: &mut Budget, stop: &scx_num::budget::Stop| {
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let aside = points(&body, budget, &cx).map_err(|e| e.kind())?;
            assert_eq!(aside.is_some(), vertex);
            if let Some(aside) = aside {
                let part = aside.part.clone();
                let back = aside.put_back(&part, &mut Changes::default(), 0, budget, &cx);
                back.map_err(|e| e.kind())?.unwrap();
            }
            Ok(())
        };
        if blocks > 0 {
            return paid_and_polled(&walk);
        }
        let mut budget = Budget::unlimited();
        walk(&mut budget, &scx_num::budget::Stop::new()).unwrap();
        budget.used()
    };
    assert_eq!(cost(BLOCKS, false) - cost(0, false), BLOCKS as u64);
    assert_eq!(cost(BLOCKS, true) - cost(0, true), 3 * BLOCKS as u64);
}
