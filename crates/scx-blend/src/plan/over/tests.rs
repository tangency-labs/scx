// Written for solidcorex. Apache-2.0.
//! What the lists say is what a search of every chain and run says, they are paid for edge by edge,
//! and a short grant or a stop ends a plan as itself while they are made and while they are read.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Mutex;

use super::{Over, step};
use crate::error::PlanError;
use crate::plan::plan;
use crate::{BlendAsk, Plan, Run, Size, Trace};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The plans stopped while their lists are made or read, each known by its own [`Stop`], and how many
/// more steps it takes before that is set.
static LEFT: Mutex<Vec<(usize, usize)>> = Mutex::new(Vec::new());

/// Sets `stop` at the step [`stopped_at`] says.
pub(super) fn tick(stop: &Stop) {
    let key = std::ptr::from_ref(stop) as usize;
    if let Some(run) = LEFT.lock().unwrap().iter_mut().find(|r| r.0 == key) {
        match run.1.checked_sub(1) {
            Some(left) => run.1 = left,
            None => stop.set(),
        }
    }
}

/// `run` with its `stop` set at its step `steps`, and how many steps were left.
fn stopped_at<T>(stop: &Stop, steps: usize, run: impl FnOnce() -> T) -> (T, usize) {
    let key = std::ptr::from_ref(stop) as usize;
    LEFT.lock().unwrap().push((key, steps));
    let out = run();
    let mut all = LEFT.lock().unwrap();
    let i = all.iter().position(|r| r.0 == key).unwrap();
    (out, all.swap_remove(i).1)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn extruded(outer: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    made::extrude(
        &region,
        &Frame::WORLD,
        made::Span::new(mm(0.0), mm(h)),
        &doc,
    )
    .unwrap()
    .body
}

/// A prism over a regular polygon of `n` corners 100 from its axis.
fn drum(n: u32) -> Brep {
    let at = |i: u32| {
        let a = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
        Point2::new(100.0 * fmath::cos(a), 100.0 * fmath::sin(a))
    };
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    extruded(sides, 20.0)
}

/// A slot's outline, 20 between the centres of its two half circles of radius 5: one closed chain.
fn slot() -> Brep {
    let at = Point2::new;
    let half = |x: f64, from: f64| {
        let ends = [at(x, from), at(x, -from)];
        Segment::arc(at(x, 0.0), ends[0], ends[1], Sense::Forward)
    };
    let sides = vec![
        Segment::line(at(0.0, -5.0), at(20.0, -5.0)),
        half(20.0, -5.0),
        Segment::line(at(20.0, 5.0), at(0.0, 5.0)),
        half(0.0, 5.0),
    ];
    extruded(sides, 10.0)
}

/// A post of radius 5 cut flat at x = 3 above its middle, its seam on the rim's arc 7 degrees from
/// where the flat ends it: the arc is two edges, one link of a chain.
fn parted() -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(60.0_f64.to_radians());
    let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let post = made::cylinder(&at, mm(5.0), mm(12.0), &doc).unwrap().body;
    let corner = Frame::new(Point3::new(3.0, -20.0, 6.0), Vec3::Z, Vec3::X).unwrap();
    let off = made::block(&corner, [20.0, 40.0, 20.0].map(mm), &doc)
        .unwrap()
        .body;
    boolean(
        &post,
        &off,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// A round of `r` along every edge at the height `z`.
fn rounds(body: &Brep, z: f64, r: f64) -> [BlendAsk; 1] {
    let level = |e: &scx_brep::Edge<'_>| {
        [e.start(), e.end()]
            .iter()
            .all(|v| (v.point().z - z).abs() < 1e-9)
    };
    [BlendAsk {
        edges: (body.edges().filter(level))
            .map(scx_brep::Edge::id)
            .collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
}

fn planned(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan(body, asks, mm(5e-6), budget, stop)
}

/// Every edge and every vertex of `body` asked for in `plan`, against a search of all it holds.
fn agrees(body: &Brep, plan: &Plan) {
    let same = |a: Option<&Run>, b: Option<&Run>| match (a, b) {
        (Some(a), Some(b)) => std::ptr::eq(a, b),
        (None, None) => true,
        _ => false,
    };
    for e in body.edges().map(scx_brep::Edge::id) {
        let runs = || {
            (plan.chains().iter().enumerate()).flat_map(|(i, c)| {
                let runs = c.trace().map_or(&[][..], Trace::runs);
                runs.iter().enumerate().map(move |(k, r)| ([i, k], r))
            })
        };
        let over: Vec<_> = (runs().filter(|(_, r)| r.covers(e)))
            .map(|(at, _)| at)
            .collect();
        assert_eq!(plan.rest.over.runs(e).collect::<Vec<_>>(), over, "{e:?}");
        let first = runs().map(|(_, r)| r).find(|r| r.covers(e));
        assert!(same(plan.first_run(e).map(|(r, _)| r), first), "{e:?}");
        let linked = |c: &&crate::Planned| (c.chain().links().iter()).any(|l| l.covers(e));
        let chain = plan.chains().iter().find(linked);
        assert_eq!(
            plan.chain_over(e).map(std::ptr::from_ref),
            chain.map(std::ptr::from_ref),
            "{e:?}"
        );
        let inside = chain
            .and_then(|c| c.trace())
            .and_then(|t| t.runs().iter().find(|r| r.covers(e)));
        assert!(same(plan.run_in_chain(e), inside), "{e:?}");
    }
    for v in body.vertices().map(scx_brep::Vertex::id) {
        let found = plan.corners().iter().find(|c| c.vertex() == v);
        assert_eq!(
            plan.corner(v).map(std::ptr::from_ref),
            found.map(std::ptr::from_ref),
            "{v:?}"
        );
    }
}

#[test]
fn each_look_finds_what_a_search_of_every_chain_finds() {
    let (drum, slot, parted) = (drum(12), slot(), parted());
    for (body, z, r, chains) in [
        (&drum, 20.0, 0.2, 12),
        (&slot, 10.0, 0.5, 1),
        (&parted, 12.0, 0.5, 2),
    ] {
        let asks = rounds(body, z, r);
        let plan = planned(body, &asks, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(plan.chains().len(), chains);
        agrees(body, &plan);
        // and with the corners of a plan made of this one
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut walk = crate::room::Meter::new(&mut budget, &stop);
        agrees(body, &plan.with_poles_gone(Vec::new(), &mut walk).unwrap());
    }
}

#[test]
fn the_second_piece_of_a_link_a_seam_parts_finds_its_run() {
    let body = parted();
    let asks = rounds(&body, 12.0, 0.5);
    let plan = planned(&body, &asks, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let runs = plan.chains().iter().flat_map(|c| c.trace().unwrap().runs());
    let pairs: Vec<Vec<EdgeId>> = (runs.map(|r| r.pieces().iter().collect::<Vec<_>>()))
        .filter(|p| p.len() > 1)
        .collect();
    let [pair] = &pairs[..] else {
        panic!("one run over two edges: {pairs:?}")
    };
    let [a, b] = [pair[0], pair[1]].map(|e| std::ptr::from_ref(plan.first_run(e).unwrap().0));
    assert_eq!(a, b);
}

/// Each edge is paid for twice, in its link and in its run, before it is listed: a grant or a stop that
/// ends the listing at any step ends it there, as itself.
#[test]
fn the_lists_are_paid_for_edge_by_edge() {
    for n in [32, 128] {
        let body = drum(n);
        let asks = rounds(&body, 20.0, 0.2);
        let plan = planned(&body, &asks, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let all = 2 * u64::from(n);
        let mut budget = Budget::new(all);
        let lists = Over::of(plan.chains(), &mut budget, &Stop::new()).unwrap();
        assert_eq!(budget.charged(), all);
        assert_eq!(lists, plan.rest.over);
        for k in 0..all {
            let short = Over::of(plan.chains(), &mut Budget::new(k), &Stop::new());
            assert!(matches!(short, Err(PlanError::Exhausted(_))), "{k}");
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let steps = usize::try_from(k).unwrap();
            let (out, _) = stopped_at(&stop, steps, || Over::of(plan.chains(), &mut budget, &stop));
            assert_eq!(out.unwrap_err(), PlanError::Stopped, "{k}");
            assert_eq!(budget.charged(), k);
        }
    }
}

/// A plan of `n` plain turns takes `2 n` steps to list its edges and two more at each corner, and a stop
/// set at any of them ends the plan.
#[test]
fn a_stop_while_a_plan_lists_or_looks_ends_the_plan() {
    for n in [16, 64] {
        let body = drum(n);
        let asks = rounds(&body, 20.0, 0.2);
        let stop = Stop::new();
        let run = |stop: &Stop| planned(&body, &asks, &mut Budget::unlimited(), stop);
        let n = usize::try_from(n).unwrap();
        let (made, left) = stopped_at(&stop, 1_000_000, || run(&stop));
        assert_eq!(
            (made.unwrap().corners().len(), left),
            (n, 1_000_000 - 4 * n)
        );
        for at in [0, n, 2 * n - 1, 2 * n, 3 * n, 4 * n - 1] {
            let stop = Stop::new();
            let (out, _) = stopped_at(&stop, at, || run(&stop));
            assert_eq!(out.unwrap_err(), PlanError::Stopped, "{at} of {}", 4 * n);
        }
    }
}

#[test]
fn a_step_asks_the_stop_before_it_pays() {
    let (mut budget, stop) = (Budget::new(0), Stop::new());
    assert!(matches!(
        step(&mut budget, &stop),
        Err(PlanError::Exhausted(_))
    ));
    stop.set();
    let mut budget = Budget::new(0);
    assert_eq!(step(&mut budget, &stop), Err(PlanError::Stopped));
    assert_eq!(budget.charged(), 0);
}
