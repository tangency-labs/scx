// Written for solidcorex. Apache-2.0.
//! What a rim in arcs costs, step by step, and how a short grant and a stop come out of each step.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Document, EntityKind};
use scx_curve::{Chart, ChartKind, Circle, OnChart};
use scx_make::Bound;
use scx_num::cert::{Basis, Recorded};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Vec3;
use scx_surface::Cylinder;

use super::super::{Continuation, Measure, grow_sheet, own_face};
use super::*;

const TURN: f64 = TAU;
const BY: f64 = 1.5;

fn cylinder() -> Cylinder {
    Cylinder::new(Frame::WORLD, Length::from_mm(6.0), Sense::Forward).unwrap()
}

/// A tube of radius 6 and height 20 in `faces` faces side by side, `net` on their spline images.
fn tube(faces: u32, net: bool) -> Brep {
    let doc = Document::default();
    let (s, step) = (cylinder(), 6.0 * TURN / f64::from(faces));
    let parts: Vec<Brep> = (0..faces)
        .map(|k| {
            let (lo, hi) = (f64::from(k) * step, f64::from(k + 1) * step);
            let over = Extent2d::from_bounds(lo, 0.0, hi, 20.0).unwrap();
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            let s = Surface::Cylinder(s);
            if net {
                let n = s.to_nurbs(&over).unwrap();
                scx_make::nurbs_sheet(n, None, &mut cx).unwrap().body
            } else {
                scx_make::face(&s, &Bound::Box(over), &mut cx).unwrap().body
            }
        })
        .collect();
    let all: Vec<&Brep> = parts.iter().collect();
    scx_stitch::stitch(&all, scx_stitch::Want::Sheets, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body
}

/// The edges of `b` round the tube at height `z`.
fn ring(b: &Brep, z: f64) -> BTreeSet<EdgeId> {
    let there = |e: &scx_brep::Edge<'_>| {
        e.middle().is_some_and(|p| (p.z - z).abs() < 1e-6) && e.fins().len() == 1
    };
    b.edges().filter(there).map(scx_brep::Edge::id).collect()
}

/// `b` with each edge of its lower rim cut into `pieces` alike.
fn cut(b: &Brep, pieces: u32) -> Brep {
    let mut d = b.edit();
    for e in ring(b, 0.0) {
        let EdgeShape::Curve { interval, .. } = b.edge(e).unwrap().shape() else {
            panic!("a rim is a curve");
        };
        let at = |k: u32| interval.min() + interval.length() * f64::from(k) / f64::from(pieces);
        let at: Vec<f64> = (1..pieces).map(at).collect();
        d.split_edge_at(e, &at).unwrap();
    }
    d.finish(&Document::default()).unwrap().0
}

/// `f` on a context of its own that polls `stop`.
fn with<R>(stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings) = (Document::default(), Settings::new());
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace))
}

/// The whole call on a grant: the sheet grown past the rim `picked` is an arc of.
fn whole(b: &Brep, picked: EdgeId, budget: &mut Budget) -> Result<Brep, LocalError> {
    grown(b, &[picked], budget).map(|x| x.body)
}

fn grown(b: &Brep, picked: &[EdgeId], budget: &mut Budget) -> Result<Done<Extended>, LocalError> {
    let (by, how) = (Length::from_mm(BY), Continuation::Natural);
    let along = Measure::AllAlong;
    with(&Stop::new(), |cx| {
        grow_sheet(b, picked, by, how, along, true, budget, cx)
    })
}

/// The first step: the rim found and joined. `inside` is polled by the joins' fits alone, `stop` by
/// everything else.
fn joined(
    b: &Brep,
    picked: EdgeId,
    budget: &mut Budget,
    [stop, inside]: [&Stop; 2],
) -> Result<Option<Joined>, LocalError> {
    let (res, along) = (b.resolution(), Measure::AllAlong);
    let mut x = Grow::new(b, res, budget, stop, BY, None, along);
    let rims = x.rims(&BTreeSet::from([picked]))?;
    with(inside, |cx| x.rims_in_one(rims, cx))
}

fn exhausted<T>(got: Result<T, LocalError>, what: &str) {
    match got {
        Ok(_) => panic!("{what}: built"),
        Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{what}: {e:?}"),
    }
}

/// The three steps have one grant: what joining and growing took, the proof that no grown face runs
/// back through itself too, is gone when the rim is cut again. The call costs their sum; less is
/// exhausted, though it is more than the dearest of growing and cutting needs after the join.
#[test]
fn joining_growing_and_cutting_are_paid_from_one_grant() {
    for (faces, net, pieces) in [(1, false, 8), (4, true, 2)] {
        let what = format!("{faces} faces, spline {net}, {pieces} arcs");
        let b = cut(&tube(faces, net), pieces);
        let e = *ring(&b, 0.0).first().unwrap();
        let go = Stop::new();
        let mut spent = [0; 3];
        let mut budget = Budget::unlimited();
        let one = joined(&b, e, &mut budget, [&go, &go]).unwrap().unwrap();
        spent[0] = budget.used();
        let mut budget = Budget::unlimited();
        let long = grown(&one.done.body, &one.picked, &mut budget).unwrap();
        spent[1] = budget.used();
        if net {
            let mut budget = Budget::unlimited();
            let faces = long.body.faces().map(Face::id).collect();
            let (was, now) = (&one.done.body, &long.body);
            with(&go, |cx| {
                own_face::runs_back(was, now, &faces, Proofs::Prove, &mut budget, cx)
            })
            .unwrap();
            assert!((1..spent[1]).contains(&budget.used()), "{what}: {spent:?}");
        }
        let mut budget = Budget::unlimited();
        with(&go, |cx| one.cut_again(long, &mut budget, cx)).unwrap();
        spent[2] = budget.used();
        assert!(spent.iter().all(|&s| s > 1), "{what}: {spent:?}");

        let all: u64 = spent.iter().sum();
        let mut exact = Budget::new(all);
        let made = whole(&b, e, &mut exact).unwrap_or_else(|x| panic!("{what}: {x:?}"));
        assert_eq!(exact.used(), all, "{what}");
        assert_eq!(made.edges().len(), b.edges().len(), "{what}");
        let dearest = spent[0] + spent[1].max(spent[2]);
        assert!(dearest < all, "{what}: {spent:?}");
        for grant in [dearest, dearest.midpoint(all), all - 1] {
            let got = whole(&b, e, &mut Budget::new(grant));
            exhausted(got, &format!("{what}: {grant} of {spent:?}"));
        }
    }
}

/// The tube with its upper rim on a spline 3e-5 outside the cylinder, as it records, whose image there
/// is fitted, and its lower one in two arcs whose images are written in two ways: they join only with the face's images written
/// anew, the upper rim's fitted again.
fn traced() -> (Brep, EdgeId) {
    let (doc, b) = (Document::default(), cut(&tube(1, false), 2));
    let f = b.faces().next().unwrap().id();
    let top = *ring(&b, 20.0).first().unwrap();
    let mut d = b.edit();
    let up = Frame::new(Point3::new(0.0, 0.0, 20.0), Vec3::Z, Vec3::X).unwrap();
    let wide = Circle::new(up, Length::from_mm(6.0 + 3e-5), Sense::Forward).unwrap();
    let turn = Extent1d::new(0.0, TURN).unwrap();
    let spline = Curve::Circle(wide).nurbs_over(turn).unwrap();
    let near = Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(6e-5)).unwrap(),
        basis: Basis::Measured,
    });
    d.vertex_mut(b.edge(top).unwrap().ends()[0])
        .unwrap()
        .accuracy = Some(near.clone());
    let wide = d.edge_mut(top).unwrap();
    wide.accuracy = Some(near);
    wide.shape = EdgeShape::Curve {
        interval: spline.domain(),
        curve: Curve::Nurbs(Arc::new(spline)),
    };
    let budget = &mut Budget::unlimited();
    d.write_pcurves_fitting(f, &doc, Proofs::Prove, budget, &Stop::new())
        .unwrap();
    let low = ring(&b, 0.0);
    let (first, second) = (*low.first().unwrap(), *low.last().unwrap());
    let EdgeShape::Curve {
        curve: circle,
        interval,
    } = b.edge(second).unwrap().shape()
    else {
        panic!("a rim is a curve");
    };
    // the same image, told through the cylinder's chart
    let radius = Length::from_mm(6.0);
    let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Cylinder { radius }).unwrap();
    let of_second = d.face(f).unwrap().record().loops[0]
        .uses
        .iter()
        .find(|u| u.edge == second)
        .unwrap()
        .geom
        .clone();
    let UseGeom::Pcurve { curve: old, .. } = of_second else {
        panic!("an arc has an image");
    };
    let ends = [old.point(interval.min()), old.point(interval.max())];
    let told = OnChart::new(circle.clone(), chart, *interval, ends).unwrap();
    let write = |r: &mut scx_brep::FaceRecord| {
        for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if let UseGeom::Pcurve { curve, .. } = &mut u.geom
                && u.edge == second
            {
                *curve = told.clone().into();
            }
        }
    };
    d.edit_face(f, write).unwrap();
    (d.finish(&doc).unwrap().0, first)
}

/// A grant that ends inside the fit of a join, and a stop that comes there, end the call. They were
/// read as two edges that do not join, and the sheet was grown as it stood.
#[test]
fn a_halt_inside_a_join_s_fit_is_no_edge_that_does_not_join() {
    let (b, e) = traced();
    let (go, halt) = (Stop::new(), Stop::new());
    halt.set();
    let mut all = Budget::unlimited();
    assert!(joined(&b, e, &mut all, [&go, &go]).unwrap().is_some());
    let mut before = Budget::unlimited();
    let got = joined(&b, e, &mut before, [&go, &halt]);
    assert!(matches!(got, Err(LocalError::Stopped)), "{:?}", got.err());
    let (before, all) = (before.used(), all.used());
    assert!(before < all, "{before} {all}: the fit costs something");
    let part = |k: u64| before + (all - before) * k / 16;
    for grant in (0..16).map(part).chain([all - 1]) {
        let got = joined(&b, e, &mut Budget::new(grant), [&go, &go]);
        exhausted(got, &format!("{grant} of {before} to {all}"));
        let got = whole(&b, e, &mut Budget::new(grant));
        exhausted(got, &format!("the call, {grant} of {before} to {all}"));
    }
    let exact = joined(&b, e, &mut Budget::new(all), [&go, &go]);
    assert!(exact.unwrap().is_some());
}

/// A sheet whose ids are mostly unused pays for the slots the copies step over.
#[test]
fn a_rim_on_a_sparse_sheet_pays_for_its_empty_slots() {
    let full = cut(&tube(1, false), 3);
    let e = *ring(&full, 0.0).first().unwrap();
    let cost = |b: &Brep| {
        let mut budget = Budget::unlimited();
        whole(b, e, &mut budget).unwrap();
        budget.used()
    };
    let told = cost(&full);
    for kind in [EntityKind::Vertex, EntityKind::Edge, EntityKind::Face] {
        let more = [500, 2000].map(|empty| {
            let mut d = full.edit();
            d.skip(kind, empty).unwrap();
            let sparse = d.finish(&Document::default()).unwrap().0;
            let all = cost(&sparse);
            exhausted(
                whole(&sparse, e, &mut Budget::new(all - 1)),
                &format!("{kind:?}"),
            );
            all - told
        });
        // at least a copy, a join at each of two vertices and a check, then a copy and a check
        assert!(more[0] >= 6 * 500, "{kind:?}: {more:?}");
        assert_eq!(more[1], 4 * more[0], "{kind:?}");
    }
}

/// The box of a procedural face's pcurves is walked once, however many of its edges are asked for.
#[test]
fn a_procedural_face_s_box_is_paid_for_once() {
    let doc = Document::default();
    let round =
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(6.0), Sense::Forward).unwrap());
    let turn = Extent1d::new(0.0, TURN).unwrap();
    let round = round.nurbs_over(turn).unwrap();
    let (turn, unit) = (round.domain(), Extent1d::new(0.0, 1.0).unwrap());
    let round = Curve::Nurbs(Arc::new(round));
    let up = Vec3::new(0.0, 0.0, 20.0);
    let wall = scx_surface::Extrusion::new(&round, turn, up, unit).unwrap();
    let s: Surface = scx_surface::Procedural::new(wall).unwrap().into();
    let over = Extent2d::from_intervals(turn, unit);
    let (net, loops) = (
        s.to_nurbs(&over).unwrap(),
        scx_brep::iso_face::box_loops(&over).unwrap(),
    );
    let mut all = Budget::unlimited();
    let (b, _) = scx_brep::iso_face::iso_sheet(&s, &net, loops, true, &mut all, doc).unwrap();
    let b = cut(&b, 40);
    let (f, low) = (b.faces().next().unwrap(), ring(&b, 0.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let along = Measure::AllAlong;
    let mut x = Grow::new(&b, b.resolution(), &mut budget, &stop, BY, None, along);
    let e = *low.first().unwrap();
    let mut asked = || {
        let before = x.work.budget.used();
        assert!(x.side_of(f.id(), e).unwrap().is_some());
        x.work.budget.used() - before
    };
    let (first, second) = (asked(), asked());
    let uses = f.uses().count() as u64;
    assert!(first >= second + 2 * uses, "{first} {second}, {uses} uses");
}
