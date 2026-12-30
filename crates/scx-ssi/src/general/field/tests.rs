// Written for solidcorex. Apache-2.0.
//! Placing a chain's vertices with stretches proved past a side skipped (PF2311): the
//! runs are those of placing every vertex, bit for bit, and a stretch proved past a side
//! places past it at every point. And the pin's `collapse_pole_spans` (#30534) on a run's
//! vertices: chords within test 15's zone merge into their neighbours.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{
    Cylinder, Definition, Plane, Sphere, SpindlePart, SpindleTorus, Surface, Torus, TorusPart,
};

use scx_curve::{Curve2, INNER_POLE_ZONE};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::super::difference::{Difference, SpindlePair};
use super::super::zeros::Join;

use scx_algo::bernstein::Bernstein2;

use super::super::zeros::{Rules as _, column, crossing_past};
use super::{
    Chain, Claim, Near, Open, Out, Placed, Touch, along_convex, clear_by, collapse_pole_spans,
    edge_bend, face_gap, face_hull, feet_on, floor_answered, left_by_valleys, nearest_cross,
    node_arms, off_traced_poles, onto_nodes, placed_skipping, point_of_run, runs, runs_from,
    stand_again, standing, touches,
};
use crate::error::SsiError;

/// A cylinder of radius 10 about z as a NURBS net, over most of a turn (`u` is its arc
/// length) and heights -2 to 2; the plane z = 0, its `u` and `v` along x and y, which meets
/// it in the circle at height 0; the plane's extent `[5, 11] x [-3, 3]`, which holds the
/// circle's arc about `u = 0`.
fn sides() -> (Surface, Extent2d, Surface, Extent2d) {
    let c = Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
    let ne = Extent2d::from_bounds(0.0, -2.0, 61.0, 2.0).unwrap();
    let ns = Surface::Nurbs(Arc::new(Surface::Cylinder(c).to_nurbs(&ne).unwrap()));
    let fs = Surface::Plane(Plane::new(Frame::WORLD));
    let fe = Extent2d::from_bounds(5.0, -3.0, 11.0, 3.0).unwrap();
    (ns, ne, fs, fe)
}

fn out<'a>(ns: &'a Surface, ne: &'a Extent2d, fs: &'a Surface, fe: &'a Extent2d) -> Out<'a> {
    Out {
        ns,
        fs,
        feet: fs,
        cut: 0.0,
        ne,
        fe,
        // a plane field side has no sector
        sector: None,
        nside: 0,
        bar: 1e-6,
        floor: 1e-9,
        tol: 1e-5,
        rule: super::Rule::CERTIFIED,
        margined: std::sync::OnceLock::new(),
        unsettled: std::sync::OnceLock::new(),
        nodes: &[],
        beside: false,
    }
}

/// `n` vertices along the net's `u` at height `v`, from `u0` to `u1`.
fn chain(n: usize, v: f64, u0: f64, u1: f64, ends: Option<[Open; 2]>) -> Chain {
    #[allow(clippy::cast_precision_loss)]
    let at = |k: usize| u0 + (u1 - u0) * k as f64 / (n - 1) as f64;
    Chain {
        verts: (0..n).map(|k| (Point2::new(at(k), v), 1e-9)).collect(),
        ends,
        sag: 1e-6,
        net: f64::INFINITY,
        d2: 0.0,
    }
}

/// The runs, nodes and crossings of `chain`, every vertex placed or with skipping, as text.
fn both(out: &Out<'_>, chain: &Chain) -> (String, String, usize) {
    let stop = Stop::new();
    let mut budget = Budget::new(u64::MAX / 4);
    let every = chain
        .verts
        .iter()
        .map(|&(uv, err)| out.place(uv, err, &mut budget, &stop).unwrap())
        .collect();
    let (mut n0, mut c0) = (Vec::new(), BTreeMap::new());
    let a = runs_from(
        out,
        chain,
        None,
        every,
        &mut n0,
        &mut c0,
        &mut budget,
        &stop,
    );
    let (mut n1, mut c1) = (Vec::new(), BTreeMap::new());
    let b = runs(out, chain, None, &mut n1, &mut c1, &mut budget, &stop);
    let kept = placed_skipping(out, chain, &mut budget, &stop)
        .unwrap()
        .len();
    (
        format!("{a:?} {n0:?} {c0:?}"),
        format!("{b:?} {n1:?} {c1:?}"),
        kept,
    )
}

/// Two branches that end at one crossing node, the second `gap` mm along from the first: both are
/// ends at the node within the coincidence of its point, and the further one is refused past it,
/// at either end of a chain (row PF4788).
#[test]
fn a_branch_that_ends_past_the_coincidence_of_its_node_is_refused() {
    let (ns, ne, fs, fe) = sides();
    let out = out(&ns, &ne, &fs, &fe);
    let node = Open::Node(7);
    for (gap, stands) in [(0.0, true), (0.9e-5, true), (1.1e-5, false), (1e-3, false)] {
        for turned in [false, true] {
            let first = chain(5, 0.0, 0.0, 1.0, Some([Open::Rim, node]));
            let second = if turned {
                chain(5, 0.0, 2.0, 1.0 + gap, Some([Open::Rim, node]))
            } else {
                chain(5, 0.0, 1.0 + gap, 2.0, Some([node, Open::Rim]))
            };
            let (mut nodes, mut crossings) = (Vec::new(), BTreeMap::new());
            let (mut budget, stop) = (Budget::new(u64::MAX / 4), Stop::new());
            let mut read = |c: &Chain| {
                runs(
                    &out,
                    c,
                    None,
                    &mut nodes,
                    &mut crossings,
                    &mut budget,
                    &stop,
                )
                .is_ok()
            };
            assert!(read(&first), "gap {gap}: the first");
            assert_eq!(read(&second), stands, "gap {gap}, turned {turned}");
            assert_eq!(nodes.len(), 1, "gap {gap}: one node");
        }
    }
}

#[test]
fn skipping_stretches_past_a_side_leaves_the_runs_of_placing_every_vertex() {
    let (ns, ne, fs, fe) = sides();
    let out = out(&ns, &ne, &fs, &fe);
    let loose = Some([Open::Loose; 2]);
    // Along the circle: from inside out; outside all the way, past each side in turn; from
    // outside back in; and a loop read from its first outside vertex.
    let cases = [
        chain(4000, 0.0, 0.0, 54.0, Some([Open::Rim, Open::Loose])),
        chain(4000, 0.0, 10.0, 50.0, loose),
        chain(3000, 0.0, 20.0, 61.0, Some([Open::Loose, Open::Rim])),
        chain(3000, 0.0, 1.0, 54.0, None),
    ];
    for c in &cases {
        let (every, skipping, kept) = both(&out, c);
        assert_eq!(every, skipping, "the runs differ");
        assert!(
            kept * 4 < c.verts.len(),
            "only {} of {kept} skipped",
            c.verts.len() - kept
        );
    }
    // Runs at all, where the chains pass through the extent.
    for c in [&cases[0], &cases[2], &cases[3]] {
        let (every, _, _) = both(&out, c);
        assert!(
            every.starts_with("Ok("),
            "{}",
            &every[..every.len().min(300)]
        );
        assert!(
            every.matches("inside: true").count() > 10,
            "no inside vertices"
        );
    }
}

#[test]
fn a_stretch_proved_past_a_side_places_past_it_at_every_point() {
    let (ns, ne, fs, fe) = sides();
    let out = out(&ns, &ne, &fs, &fe);
    let stop = Stop::new();
    let mut budget = Budget::new(u64::MAX / 4);
    let mut proved = 0;
    for k in 0..40 {
        let u0 = 0.25 + 1.35 * f64::from(k);
        for (v0, v1) in [(-1.9, -1.2), (1.2, 1.9), (-0.5, 0.5), (-2.0, 2.0)] {
            let uv = Extent2d::from_bounds(u0, v0, u0 + 1.0, v1).unwrap();
            let Some(side) = out.apart_over(uv) else {
                continue;
            };
            proved += 1;
            for i in 0..=8 {
                for j in 0..=8 {
                    let t = |a: f64, b: f64, s: i32| a + (b - a) * f64::from(s) / 8.0;
                    let p = Point2::new(t(u0, u0 + 1.0, i), t(v0, v1, j));
                    let v = out.place(p, 0.0, &mut budget, &stop).unwrap();
                    assert!(
                        !v.inside && v.past & side != 0,
                        "{p:?} is not past side {side}"
                    );
                }
            }
        }
    }
    assert!(proved > 100, "only {proved} stretches proved");
    // Across the extent nothing is proved: about u = 0 and u = 60 (x near 10, y near -3).
    for u in [0.0, 59.5] {
        let uv = Extent2d::from_bounds(u, -0.5, u + 0.5, 0.5).unwrap();
        assert_eq!(out.apart_over(uv), None);
    }
}

/// Row PF3663: a point whose foot lies past the plane's extent by a rounding, within the pin's
/// margin (`trace2d::Emit::point_at`, -1e-12 of the extent's width), is on the face under the
/// march's sampled arm, which records that it owes `Owed::TraceMargin`; under the certified
/// rule it is past the side. A foot past by more than the margin is past under both.
#[test]
fn a_foot_past_the_extent_within_the_pin_s_margin_is_inside_under_the_sampled_arm_only() {
    let (ns, ne, fs, _) = sides();
    let stop = Stop::new();
    let mut budget = Budget::new(u64::MAX / 4);
    // The circle's point at `u = 0` is (10, 0, 0); the extents end just short of it in x.
    assert!((ns.point(Point2::new(0.0, 0.0)) - Point3::new(10.0, 0.0, 0.0)).length() < 1e-12);
    for (short, within) in [(1e-12, true), (1e-9, false)] {
        let fe = Extent2d::from_bounds(5.0, -3.0, 10.0 - short, 3.0).unwrap();
        let certified = out(&ns, &ne, &fs, &fe);
        let sampled = Out {
            rule: super::Rule::SAMPLED,
            ..out(&ns, &ne, &fs, &fe)
        };
        let at = Point2::new(0.0, 0.0);
        let c = certified.place(at, 0.0, &mut budget, &stop).unwrap();
        let s = sampled.place(at, 0.0, &mut budget, &stop).unwrap();
        assert!(
            !c.inside && certified.margined.get().is_none(),
            "{short}: certified"
        );
        assert_eq!(s.inside, within, "{short}: sampled");
        assert_eq!(sampled.margined.get().is_some(), within, "{short}: owed");
    }
}

/// Vertices along x at `xs`, each with distance bound `err`.
fn along_x(xs: &[f64], err: f64) -> Vec<Placed> {
    xs.iter()
        .map(|&x| Placed {
            uv: Point2::new(x, 0.0),
            p: Point3::new(x, 0.0, 0.0),
            q: Point2::new(x, 0.0),
            inside: true,
            past: 0,
            err,
            residual: 0.0,
            apart: 0.0,
        })
        .collect()
}

/// Each vertex's place and bound.
fn read(vs: &[Placed]) -> Vec<(f64, f64)> {
    vs.iter().map(|v| (v.p.x, v.err)).collect()
}

/// The pin's `a_crossing_sub_pole_span_is_collapsed_to_avoid_repeated_cpts` (#30534): a trace
/// whose last steps shrink below test 15's zone keeps the knots the pin keeps, its ends in
/// place, and no chord within the zone. The kept vertex beside each merge carries the gap.
#[test]
fn a_run_s_chords_within_the_inner_pole_zone_merge_into_their_neighbours() {
    let xs = [
        0.0,
        0.5,
        1.0 - 5.0e-6,
        1.0 - 1.5e-6,
        1.0 - 3.0e-7,
        1.0 - 7.0e-8,
        1.0,
    ];
    let mut vs = along_x(&xs, 1e-9);
    collapse_pole_spans(&mut vs, 1e-5, 0.0);
    let kept: Vec<f64> = vs.iter().map(|v| v.p.x).collect();
    assert_eq!(kept, vec![0.0, 0.5, 1.0 - 5.0e-6, 1.0 - 1.5e-6, 1.0]);
    assert!(
        vs.windows(2)
            .all(|w| (w[1].p - w[0].p).length() > INNER_POLE_ZONE)
    );
    let last = vs.last().unwrap();
    assert!(last.err >= 1e-9 + 3.0e-7 - 7.0e-8 && last.err <= 1e-5);
    assert_eq!(vs.get(2).unwrap().err, 1e-9);
}

/// A merge that would take a vertex's bound past the bar is not made (the pin's
/// `run_span_keeps_accuracy` failing), nor any in a run one of whose bounds already passes
/// the bar less the sag: the run stays as it is. A run with no short chord is returned
/// unchanged.
#[test]
fn a_merge_past_the_bar_leaves_the_run() {
    let xs = [0.0, 0.5, 0.5 + 4.0e-7, 1.0];
    let mut vs = along_x(&xs, 1e-9);
    collapse_pole_spans(&mut vs, 1e-7, 0.0);
    assert_eq!(read(&vs), read(&along_x(&xs, 1e-9)));
    let mut loose = along_x(&xs, 1e-9);
    loose.first_mut().unwrap().err = 9e-6;
    let before = read(&loose);
    collapse_pole_spans(&mut loose, 1e-5, 2e-6);
    assert_eq!(read(&loose), before);
    let ys = [0.0, 0.5, 1.0];
    let mut ws = along_x(&ys, 1e-9);
    collapse_pole_spans(&mut ws, 1e-5, 0.0);
    assert_eq!(read(&ws), read(&along_x(&ys, 1e-9)));
}

/// Row PF5311 (rig 1207's refusal 4): a crossing chain with an end left open inside a valley
/// floor's zone, lying along the floor's chain nearer than the resolution, is the floor's own
/// zero set and the floor answers it. On the plane z = 0 (`u`, `v` along x, y), the floor's
/// chain runs along y = 0 from x = 0 to 1, its zone `[0, 0.5] x [-0.01, 0.01]`; the crossing
/// runs from x = 0.5 (the zone's side, open there) to x = 1 (the net's rim), `dy` off the
/// floor. The resolution is 1e-5 and both sags 1e-7: answered at 6e-6 (rig 1207's
/// 6.2e-6), not at 2e-5, nor with its open end past the zone, nor with an end at a node.
#[test]
fn a_crossing_along_a_floor_from_its_zone_is_the_floor() {
    let ns = Surface::Plane(Plane::new(Frame::WORLD));
    let line = |n: usize, y: f64, x0: f64, x1: f64, ends: [Open; 2]| {
        let mut c = chain(n, y, x0, x1, Some(ends));
        c.sag = 1e-7;
        c
    };
    // Chords 0.05 long: the last one from 0.95 to the rim end at 1.
    let floor = [line(21, 0.0, 0.0, 1.0, [Open::Loose, Open::Rim])];
    // The zone of a floor whose vertices are the tangent chain's.
    let zones = [(
        Extent2d::from_bounds(0.9, -0.01, 1.0, 0.01).unwrap(),
        floor[0].verts.iter().map(|v| v.0).collect::<Vec<_>>(),
    )];
    let answered = |c: Chain| floor_answered(&ns, &[c], &floor, &zones, 1e-5)[0];
    assert!(answered(line(
        40,
        6e-6,
        0.96,
        1.0,
        [Open::Loose, Open::Rim]
    )));
    assert!(answered(line(
        40,
        -6e-6,
        1.0,
        0.96,
        [Open::Rim, Open::Loose]
    )));
    assert!(!answered(line(
        40,
        2e-5,
        0.96,
        1.0,
        [Open::Loose, Open::Rim]
    )));
    assert!(!answered(line(
        40,
        6e-6,
        0.96,
        1.0,
        [Open::Loose, Open::Node(0)]
    )));
    assert!(!answered(line(40, 6e-6, 0.96, 1.0, [Open::Rim, Open::Rim])));
    // PF5444: the other end open too (its continuation unknown).
    assert!(!answered(line(
        40,
        6e-6,
        0.96,
        1.0,
        [Open::Loose, Open::Loose]
    )));
    // Its rim end short of the floor's: not the same subarc to the floor's end.
    assert!(!answered(line(
        40,
        6e-6,
        0.96,
        0.99,
        [Open::Loose, Open::Rim]
    )));
    // PF5471: along more of the floor than its last chord (from 0.5, ten chords), within
    // the reach all the way: a polyline is not matched in order here, so not answered.
    assert!(!answered(line(
        40,
        6e-6,
        0.5,
        1.0,
        [Open::Loose, Open::Rim]
    )));
    // Falling back along the chord, by any amount.
    let mut fold = line(40, 6e-6, 0.96, 1.0, [Open::Loose, Open::Rim]);
    for (k, v) in fold.verts.iter_mut().enumerate().skip(10).take(10) {
        #[allow(clippy::cast_precision_loss)]
        let back = 0.975 - 0.0005 * k as f64;
        v.0.x = back;
    }
    assert!(!answered(fold));
    // The zone of another floor: the tangent chain does not hold that floor's vertices.
    let other = [(
        Extent2d::from_bounds(0.9, -0.01, 1.0, 0.01).unwrap(),
        vec![Point2::new(0.25, 0.003)],
    )];
    let c = line(40, 6e-6, 0.96, 1.0, [Open::Loose, Open::Rim]);
    assert!(!floor_answered(&ns, &[c], &floor, &other, 1e-5)[0]);
    // The floor's own end open: no rim end for the crossing's to match.
    let loose = [line(21, 0.0, 0.0, 1.0, [Open::Loose, Open::Loose])];
    let c = line(40, 6e-6, 0.96, 1.0, [Open::Loose, Open::Rim]);
    assert!(!floor_answered(&ns, &[c], &loose, &zones, 1e-5)[0]);
}

/// The floor kept answers a crossing only by its span as emitted (PF5471, `floor_kept`): a
/// cubic branch whose last span is straight from (0.75, 0) to the rim end (1, 0) answers a
/// crossing 6e-6 off it, at either end of the curve; the same span bowed 4.5e-6 the other way
/// (its controls 6e-6 off), 1.05e-5 from the crossing, does not; a branch clipped short of the crossing's rim end, or
/// one ending elsewhere, answers nothing.
#[test]
fn a_crossing_is_answered_by_the_floor_s_span_as_emitted() {
    let ns = Surface::Plane(Plane::new(Frame::WORLD));
    let mut c = chain(611, 6e-6, 0.8, 1.0, Some([Open::Loose, Open::Rim]));
    c.sag = 1e-7;
    // Two Bezier spans, 0 to 0.75 and 0.75 to `end`, the last one's inner controls `y` off.
    let curve = |end: f64, y: f64, rev: bool| {
        let third = |a: f64, b: f64, k: f64| a + (b - a) * k / 3.0;
        let mut pts = vec![
            [0.0, 0.0, 0.0],
            [0.25, 0.0, 0.0],
            [0.5, 0.0, 0.0],
            [0.75, 0.0, 0.0],
            [third(0.75, end, 1.0), y, 0.0],
            [third(0.75, end, 2.0), y, 0.0],
            [end, 0.0, 0.0],
        ];
        if rev {
            pts.reverse();
        }
        let kv = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 2.]).unwrap();
        NurbsCurve::new(kv, pts, None).unwrap()
    };
    assert!(super::floor_kept(
        &ns,
        &c,
        &curve(1.0, 0.0, false),
        1e-7,
        1e-5
    ));
    assert!(super::floor_kept(
        &ns,
        &c,
        &curve(1.0, 0.0, true),
        1e-7,
        1e-5
    ));
    assert!(!super::floor_kept(
        &ns,
        &c,
        &curve(1.0, -6e-6, false),
        1e-7,
        1e-5
    ));
    assert!(!super::floor_kept(
        &ns,
        &c,
        &curve(1.0, -6e-6, true),
        1e-7,
        1e-5
    ));
    assert!(!super::floor_kept(
        &ns,
        &c,
        &curve(0.9, 0.0, false),
        1e-7,
        1e-5
    ));
}

/// Rig 1207's shape (PF5311, PF5444): the crossing's 611 vertices lie on the floor's last
/// chord, from inside the zone of the floor's last square to the floor's rim end (the net's
/// pole there), 6e-6 off it: answered by that floor.
#[test]
fn a_crossing_on_a_floors_last_chord_to_its_rim_end_is_the_floor() {
    let ns = Surface::Plane(Plane::new(Frame::WORLD));
    let mut t = chain(5, 0.0, 0.0, 1.0, Some([Open::Loose, Open::Rim]));
    let mut c = chain(611, 6e-6, 0.8, 1.0, Some([Open::Loose, Open::Rim]));
    t.sag = 1e-7;
    c.sag = 1e-7;
    let fv: Vec<Point2> = t.verts.iter().skip(3).map(|v| v.0).collect();
    let zones = [(Extent2d::from_bounds(0.75, -0.01, 1.0, 0.01).unwrap(), fv)];
    assert!(floor_answered(&ns, &[c], &[t], &zones, 1e-5)[0]);
}

/// The reviewer's probe (PF5444, review of PF5311 refusal 4): one straight crossing chord
/// whose ends lie on a bowed floor, on different segments, while its midpoint is 1.06e-4 off
/// it, ten resolutions. Vertices near the floor do not make the chord near it: the union of
/// the segments' capsules is not convex.
#[test]
fn review_crossing_skips_bow() {
    let ns = Surface::Plane(Plane::new(Frame::WORLD));
    let mut c = chain(2, -6e-6, 0.5, 1., Some([Open::Loose, Open::Rim]));
    let mut t = chain(101, 0., 0.5, 1., Some([Open::Loose, Open::Rim]));
    c.sag = 1e-7;
    t.sag = 1e-7;
    for (p, _) in &mut t.verts {
        p.y = 0.0016 * (p.x - 0.5) * (1. - p.x);
    }
    let zones = [(
        Extent2d::from_bounds(0., -0.01, 0.5, 0.01).unwrap(),
        t.verts.iter().map(|v| v.0).collect::<Vec<_>>(),
    )];
    let path: Vec<_> = t.verts.iter().map(|(p, _)| ns.point(*p)).collect();
    let d = super::to_polyline(ns.point(Point2::new(0.75, -6e-6)), &path);
    assert!(d > 1e-4);
    assert!(!floor_answered(&ns, &[c], &[t], &zones, 1e-5)[0]);
}

/// The reviewer's first probe (PF5471, verbatim): the answering floor clips away.
#[test]
#[allow(clippy::items_after_statements)] // Verbatim.
fn review_floor_clipped() {
    let fs = Surface::Plane(Plane::new(Frame::WORLD));
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let a = 3e-6_f64;
    let h = 9.0 * a;
    let ne = Extent2d::from_bounds(0., -h, 1., h).unwrap();
    let z = |y: f64| 1e9 * (y + a) * (y + a) * (y - a);
    let dz = |y: f64| 1e9 * (y + a) * (3.0 * y - a);
    let mut pts = vec![];
    for x in [0., 1.] {
        pts.extend([
            [x, -h, z(-h)],
            [x, -h / 3., z(-h) + 2. * h * dz(-h) / 3.],
            [x, h / 3., z(h) - 2. * h * dz(h) / 3.],
            [x, h, z(h)],
        ]);
    }
    let ns = Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
            KnotVector::new(3, vec![-h, -h, -h, -h, h, h, h, h]).unwrap(),
            Net::new(2, 4, pts).unwrap(),
            None,
        )
        .unwrap(),
    ));
    let fe = Extent2d::from_bounds(0., 0., 1., 0.01).unwrap();
    let mut o = out(&ns, &ne, &fs, &fe);
    o.floor = 1e-5;
    o.bar = 2e-5;
    let mut t = chain(21, -3e-6, 0., 1., Some([Open::Rim, Open::Rim]));
    let mut c = chain(40, 3e-6, 0.5, 1., Some([Open::Loose, Open::Rim]));
    t.sag = 1e-7;
    c.sag = 1e-7;
    for v in &mut t.verts {
        v.1 = 1e-5;
    }
    let zones = [(
        Extent2d::from_bounds(0., -h, 0.5, h).unwrap(),
        t.verts.iter().take(11).map(|v| v.0).collect(),
    )];
    let mut b = Budget::new(u64::MAX / 4);
    let s = Stop::new();
    let run = |ch, b: &mut Budget| runs(&o, ch, None, &mut Vec::new(), &mut BTreeMap::new(), b, &s);
    assert!(
        o.place(c.verts[0].0, c.verts[0].1, &mut b, &s)
            .unwrap()
            .inside
    );
    let answered = floor_answered(
        &ns,
        std::slice::from_ref(&c),
        std::slice::from_ref(&t),
        &zones,
        o.floor,
    )[0];
    assert!(run(&t, &mut b).unwrap().is_empty());
    assert!(run(&c, &mut b).is_err());
    assert!(!answered);
}
/// The reviewer's second probe (PF5471, verbatim): the floor runs backwards twice.
#[test]
fn review_floor_reverses() {
    let ns = Surface::Plane(Plane::new(Frame::WORLD));
    let mut t = chain(6, 0., 0., 1., Some([Open::Rim, Open::Rim]));
    let mut c = chain(4, 0., 0., 1., Some([Open::Loose, Open::Rim]));
    t.sag = 1e-7;
    c.sag = 1e-7;
    let xy = [
        (0., 0.),
        (0.25, 0.),
        (0.01, 2e-6),
        (0.99, 4e-6),
        (0.75, 6e-6),
        (1., 6e-6),
    ];
    for (v, (x, y)) in t.verts.iter_mut().zip(xy) {
        v.0 = Point2::new(x, y);
    }
    for (v, i) in c.verts.iter_mut().zip([0, 1, 4, 5]) {
        v.0 = t.verts[i].0;
    }
    let zones = [(
        Extent2d::from_bounds(0., -0.01, 0.25, 0.01).unwrap(),
        t.verts.iter().take(2).map(|v| v.0).collect(),
    )];
    assert!(!floor_answered(&ns, &[c], &[t], &zones, 1e-5)[0]);
}

/// Row PF7015: the skewed patch `(x0 + long (u + v), lean long v, 0)` on the unit square, its
/// partials `lean` apart.
fn skewed(x0: f64, long: f64, lean: f64) -> Surface {
    let at = |u: f64, v: f64| [x0 + long * (u + v), lean * long * v, 0.0];
    let ks = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)];
    let net = Net::new(2, 2, points).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(ks(), ks(), net, None).unwrap()))
}

/// Row PF7015: a point beside a side of a patch whose partials are nearly along each other is
/// past that side, though its offset runs across both partials: 1e-4 below the low corner,
/// below the middle of the low side, and as far above the high one. The points of the patch
/// itself, its corners and sides among them, are past none.
#[test]
fn a_foot_on_a_skewed_patch_s_rim_is_past_the_side_it_leaves() {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ns = Surface::Plane(Plane::new(Frame::WORLD));
    let (stop, mut budget) = (Stop::new(), Budget::new(u64::MAX / 4));
    for lean in [1e-8, 1e-6, 1e-3, 0.5] {
        let fs = skewed(1000.0, 1.0, lean);
        let ne = Extent2d::from_bounds(-3000.0, -3000.0, 3000.0, 3000.0).unwrap();
        let o = out(&ns, &ne, &fs, &whole);
        for (x, y, side) in [
            (1000.0, -1e-4, 4),
            (1000.5, -1e-4, 4),
            (1001.5, lean + 1e-4, 8),
        ] {
            let v = o.place(Point2::new(x, y), 0.0, &mut budget, &stop).unwrap();
            assert!((v.residual - 1e-4).abs() < 1e-9, "{lean:e}: {v:?}");
            assert!(!v.inside && v.past & side != 0, "{lean:e}: {v:?}");
        }
        for (u, v) in [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5), (1.0, 1.0), (0.3, 0.7)] {
            let p = fs.point(Point2::new(u, v));
            let v = o
                .place(Point2::new(p.x, p.y), 0.0, &mut budget, &stop)
                .unwrap();
            assert!(v.inside && v.past == 0, "{lean:e} at {u}, {v:?}");
        }
    }
}

/// Row PF7015: a crossing whose last vertex alone lies farther from the field side than the
/// bound it publishes is refused at that vertex, never answered as a contact: the plane's line
/// through the patch, run on 1e-4 past the patch's far side. So is one held in a ball about
/// its proved first node, whose last vertex is within the whole bound, the ball's, and past
/// the one that holds away from it. A contact's claim on the same line is its distance to the
/// surfaces, and widens to what it is. The line that stays inside crosses.
#[test]
fn a_crossing_with_one_end_off_the_patch_is_refused_there() {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ne = Extent2d::from_bounds(-3000.0, -3000.0, 3000.0, 3000.0).unwrap();
    let (ns, fs) = (
        Surface::Plane(Plane::new(Frame::WORLD)),
        skewed(1000.0, 1.0, 0.5),
    );
    let o = out(&ns, &ne, &fs, &whole);
    let (stop, mut budget) = (Stop::new(), Budget::new(u64::MAX / 4));
    let cross: fn(Length) -> super::CurveBound = super::CurveBound::ToIntersection;
    let touch: fn(Length) -> super::CurveBound = super::CurveBound::ToSurfaces;
    // The line leaves the patch at x = 1001.2, whose side runs along (1, 0.5).
    let gap = 1e-4 / 5.0_f64.sqrt();
    let cases = [
        (1001.1, false, cross),
        (1001.1, true, cross),
        (1001.2 + 1e-4, false, cross),
        (1001.2 + 1e-4, true, cross),
        (1001.2 + 1e-4, false, touch),
    ];
    for (x, at_node, claim) in cases {
        let tag = format!("to {x}, node {at_node}, {:?}", claim(Length::ZERO));
        let c = Chain {
            sag: 1e-7,
            ..chain(5, 0.1, 1000.5, x, Some([Open::Rim; 2]))
        };
        let mut vs: Vec<_> = c
            .verts
            .iter()
            .map(|&(uv, err)| o.place(uv, err, &mut budget, &stop).unwrap())
            .collect();
        let mut nodes = [None; 2];
        if at_node {
            vs[0].err = 0.3;
            nodes[0] = Some(super::TouchEnd {
                point: vs[0].p,
                uv: [vs[0].uv, vs[0].q],
                err: 1e-3,
                by: 1e-3,
                held: 0.0,
                chart: None,
                sheets: None,
                crossed: 0,
                owes: false,
                bend: None,
                along: None,
            });
        }
        let end = vs[4].p;
        let ends = [super::End::Rim(crate::general::Rim::A); 2];
        let got = super::branch((&o, o.fe), (vs, Vec::new()), ends, false, &c, claim, &nodes);
        let past = x > 1001.2;
        match got {
            Ok(Some(b)) => {
                let at = b.certificate.curve;
                if past {
                    assert_eq!(b.contact(), crate::analytic::Contact::Tangent, "{tag}");
                    assert!(at == touch(at.to_surfaces()) && at.to_surfaces().mm() >= gap);
                } else {
                    assert_eq!(b.contact(), crate::analytic::Contact::Transversal, "{tag}");
                    let away = b.certificate.away.map(|a| a.within.mm());
                    assert_eq!(away.is_some(), at_node, "{tag}");
                    assert!(
                        away.unwrap_or_else(|| at.to_surfaces().mm()) < 1e-5,
                        "{tag}"
                    );
                }
            }
            Err(SsiError::Refuted { at, gap: g }) => {
                assert!(past && claim(Length::ZERO) == cross(Length::ZERO), "{tag}");
                assert!(
                    at == end && (g.mm() - gap).abs() < 1e-9,
                    "{tag}: {at:?} {g:?}"
                );
            }
            other => panic!("{tag}: {other:?}"),
        }
    }
}

/// Row PF7015: a run that stays off the patch, every foot inside it, holds no point of the
/// intersection (a form's other sheet); one with a chord that may reach the patch is kept.
#[test]
fn a_run_off_the_patch_all_the_way_is_no_crossing() {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ne = Extent2d::from_bounds(-3000.0, -3000.0, 3000.0, 3000.0).unwrap();
    let fs = skewed(1000.0, 1.0, 0.5);
    let (stop, mut budget) = (Stop::new(), Budget::new(u64::MAX / 4));
    // The plane stands `lift` over the patch, then leans down to it along the run.
    for (lift, lean, off) in [(0.5, 0.0, true), (0.5, 1.0, false), (1e-7, 0.0, false)] {
        let ns = Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(1000.5, 0.1, lift),
                Vec3::new(lean, 0.0, 1.0),
                Vec3::new(1.0, 0.0, -lean),
            )
            .unwrap(),
        ));
        let o = out(&ns, &ne, &fs, &whole);
        let c = chain(9, 0.0, 0.0, 0.5 * (1.0 + lean * lean).sqrt(), None);
        let vs: Vec<_> = c
            .verts
            .iter()
            .map(|&(uv, err)| o.place(uv, err, &mut budget, &stop).unwrap())
            .collect();
        assert!(vs.iter().all(|v| v.inside), "{lift} {lean}: {vs:?}");
        assert_eq!(super::off_the_field(&o, &vs, c.sag), off, "{lift} {lean}");
    }
}

/// Row PF7015: a run is left out, and a clip's point read as past the rim, by what is proved
/// of the distance alone. A chord 2e-6 long whose ends' feet were found 1.1e-6 off by searches
/// that left 2e-7 open (so 9e-7 off at least) may touch the patch at its middle, whatever the
/// feet say; and a foot 1.1e-6 off a point bounded at 1e-6 does not show the point outside.
/// What a placed point is proved off is never more than its distance.
#[test]
fn a_run_with_poor_feet_is_not_left_out() {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ne = Extent2d::from_bounds(-3000.0, -3000.0, 3000.0, 3000.0).unwrap();
    let (ns, fs) = (
        Surface::Plane(Plane::new(Frame::WORLD)),
        skewed(0.0, 1.0, 0.5),
    );
    let o = out(&ns, &ne, &fs, &whole);
    let vertex = |x: f64, gap: f64| Placed {
        residual: 1.1e-6,
        apart: super::below(1.1e-6 - gap),
        ..along_x(&[x], 4e-8)[0]
    };
    let left_out =
        |gap: f64| super::off_the_field(&o, &[vertex(0.0, gap), vertex(2e-6, gap)], 1e-8);
    assert!(!left_out(2e-7));
    // With the feet's distances proved, the chord's middle is 1e-7 off at least.
    assert!(left_out(0.0));
    let beside = |gap: f64| {
        o.beside(&Placed {
            err: 1e-6,
            ..vertex(0.0, gap)
        })
    };
    assert!(!beside(2e-7) && beside(0.0));
    let (stop, mut budget) = (Stop::new(), Budget::new(u64::MAX / 4));
    for lift in [0.0, 1e-9, 1.3] {
        let ns = Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.5, 0.1, lift),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let o = out(&ns, &ne, &fs, &whole);
        let v = o
            .place(Point2::new(0.0, 0.0), 0.0, &mut budget, &stop)
            .unwrap();
        assert!(v.apart <= lift && v.apart >= lift - 1e-10, "{lift}: {v:?}");
        let near = Point3::new(0.5, 0.1, lift - 1.0);
        assert!(v.apart_at(near) <= (lift - 1.0).max(0.0), "{lift}");
    }
}

/// Contacts on the rim of a net side, the plane `z = 0` tilted by `lean` along `x` as a net over
/// `[0, 1]` squared, against the plane `z = 0` over `x` in `[from, 9]`: one square per `(x, y)`,
/// 2e-6 wide from there, deepest first, each with a box of half-width `zeros` about its point where
/// it has zeros.
fn rim_touches(
    lean: f64,
    from: f64,
    squares: &[([f64; 2], Option<f64>, Claim)],
) -> Result<Vec<Touch>, SsiError> {
    let flat = Surface::Plane(Plane::new(Frame::WORLD));
    let fe = Extent2d::from_bounds(from, -9.0, 9.0, 9.0).unwrap();
    rim_touches_on(lean, &flat, &fe, squares)
}

/// [`rim_touches`] against the face `fs` over `fe`.
fn rim_touches_on(
    lean: f64,
    fs: &Surface,
    fe: &Extent2d,
    squares: &[([f64; 2], Option<f64>, Claim)],
) -> Result<Vec<Touch>, SsiError> {
    let ne = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let across = Frame::new(
        Point3::ORIGIN,
        Vec3::new(-lean, 0.0, 1.0),
        Vec3::new(1.0, 0.0, lean),
    )
    .unwrap();
    let tilted = Surface::Plane(Plane::new(across));
    let ns = Surface::Nurbs(Arc::new(tilted.to_nurbs(&ne).unwrap()));
    let ball = |p: Point3, r: f64| {
        let d = Vec3::new(r, r, r);
        Extent3d::from_corners(p - d, p + d).unwrap()
    };
    let mut depth = 0.0;
    let near: Vec<Near> = squares
        .iter()
        .map(|&([x, y], zeros, claim)| {
            let uv = Point2::new(x, y);
            let p = ns.point(uv);
            depth += 1e-9;
            Near {
                rect: Extent2d::from_bounds(x, y, x + 2e-6, y + 2e-6).unwrap(),
                bbox: ball(p, 1e-6),
                uv,
                depth,
                zeros: zeros.map(|r| ball(p, r)),
                wide: false,
                proved: true,
                rim: true,
                claim,
            }
        })
        .collect();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    touches(&out(&ns, &ne, fs, fe), &near, &[], 5e-6, &mut budget, &stop)
}

/// A group of contacts on the net side's rim whose deepest point misses the face (row PF7317):
/// dropped only where every square's zeros are past the face's side. Where a square's, a slope's
/// too, may be on the face, the contact is answered if a square's point is within the tolerance
/// (5e-6) of the face's edge, and refused farther off.
#[test]
fn a_rim_contact_is_dropped_only_where_all_its_zeros_miss_the_face() {
    let c = Claim::Contact;
    let one = |from: f64| rim_touches(0.0, from, &[([0.0, 0.5], Some(7e-7), c)]);
    assert_eq!(one(1e-7).unwrap().len(), 1);
    assert!(one(1e-6).unwrap().is_empty());
    assert_eq!(one(0.0).unwrap().len(), 1);
    // The second square's zeros reach the face, the first's do not.
    for claim in [c, Claim::Slope] {
        let pair = [
            ([0.0, 0.5], Some(1e-8), c),
            ([5e-7, 0.5], Some(6e-7), claim),
        ];
        assert_eq!(rim_touches(0.0, 1e-6, &pair).unwrap().len(), 1, "{claim:?}");
        assert!(rim_touches(0.0, 2e-6, &pair).unwrap().is_empty());
        let far = [
            ([0.0, 0.5], Some(1e-8), c),
            ([6.5e-6, 0.5], Some(1.9e-6), Claim::Slope),
        ];
        let got = rim_touches(0.0, 8e-6, &far);
        assert!(matches!(got, Err(SsiError::Unresolved { .. })), "{got:?}");
    }
}

/// A flat face that is one bilinear spline bent round a notch, `8e-6 + near` wide about `x = 0`: an arm
/// at `x <= -8e-6` that ends at `y = 0.6`, the bottom at `y <= 0`, an arm at `x >= near`, and past
/// the face (its extent the first three spans) a tail of 2e7 along the second arm.
fn notched(near: f64) -> (Surface, Extent2d) {
    let inner = [
        [-8e-6, 0.6],
        [-8e-6, 0.0],
        [near, 0.0],
        [near, 3.0],
        [near, 2e7],
    ];
    let outer = [
        [-1.0, 0.6],
        [-1.0, -1.0],
        [1.0, -1.0],
        [1.0, 3.0],
        [1.0, 2e7],
    ];
    let points = inner
        .iter()
        .zip(&outer)
        .flat_map(|(a, b)| [[a[0], a[1], 0.0], [b[0], b[1], 0.0]])
        .collect();
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = NurbsSurface::new(ku, kv, Net::new(5, 2, points).unwrap(), None).unwrap();
    let fe = Extent2d::from_bounds(0.0, 0.0, 3.0, 1.0).unwrap();
    (Surface::Nurbs(Arc::new(net)), fe)
}

/// The foot a NURBS search returns is the nearest only to a gap that grows with the whole net, its
/// part past the face included: 2e-5 here, so it may answer the arm 8e-6 off though the other is
/// 1e-6 off, inside the zeros' box. The distance to that foot proves nothing off the face: the
/// contact is refused or answered. With the second arm clear of the box too, it is none.
#[test]
fn a_farther_foot_of_a_long_net_does_not_prove_the_zeros_off_the_face() {
    let at = |near: f64| {
        let (fs, fe) = notched(near);
        let (flat, ne) = (
            Surface::Plane(Plane::new(Frame::WORLD)),
            Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
        );
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let foot = out(&flat, &ne, &fs, &fe)
            .place(Point2::new(0.0, 0.5), 0.0, &mut budget, &stop)
            .unwrap();
        let square = ([0.0, 0.5], Some(1.4e-6), Claim::Contact);
        (foot.residual, rim_touches_on(0.0, &fs, &fe, &[square]))
    };
    let (foot, got) = at(1e-6);
    assert!(foot > 7.9e-6, "the search now finds the nearer arm: {foot}");
    match got {
        Err(SsiError::Unresolved { .. }) => {}
        got => assert_eq!(got.unwrap().len(), 1),
    }
    let (_, clear) = at(3e-6);
    assert!(clear.unwrap().is_empty());
}

/// The face search on a kind whose extent no foot parameter reads, a torus over less than a turn of
/// its tube: a box a hair past the end of the tube's arc is clear of the face, one on it is not.
#[test]
fn a_box_past_the_end_of_a_tubes_arc_is_clear_of_the_face() {
    let mm = Length::from_mm;
    let t = Torus::new(Frame::WORLD, mm(10.0), mm(2.5), Sense::Forward).unwrap();
    let s = Surface::Torus(t);
    // A quarter turn each way: a torus's parameters run over `[0, 1]` for a turn.
    let (lo, hi, mid) = (0.1, 0.35, 0.225);
    let e = Extent2d::from_bounds(lo, lo, hi, hi).unwrap();
    let clear = |q: Point2, r: f64| {
        let (p, h) = (s.point(q), Vec3::new(r, r, r));
        let b = Extent3d::from_corners(p - h, p + h).unwrap();
        let (mut left, mut budget, stop) = (super::MISS_PARTS, Budget::unlimited(), Stop::new());
        super::face_clear(&s, &e, &b, &mut left, &mut budget, &stop).unwrap()
    };
    for d in [1e-2, 1e-6, 1e-10] {
        assert!(
            clear(Point2::new(mid, hi + d), 1e-11),
            "{d} past the tube's end"
        );
        assert!(
            clear(Point2::new(hi + d, 0.17), 1e-11),
            "{d} past the turn's end"
        );
    }
    assert!(!clear(Point2::new(mid, hi - 1e-6), 1e-11));
}

/// A group with no exact zero, gaps within the coincidence alone: the deepest square's point misses
/// the face and the next one's is on it, so the contact is answered there. With none on the face
/// there is no contact.
#[test]
fn a_gap_on_the_rim_is_answered_at_the_square_on_the_face() {
    let c = Claim::Contact;
    let pair = [([0.0, 0.5], None, c), ([5e-7, 0.5], None, c)];
    let on = rim_touches(0.0, 1e-7, &pair).unwrap();
    assert!(
        on.len() == 1 && (on[0].point.x - 5e-7).abs() <= 1e-12,
        "{on:?}"
    );
    assert!(rim_touches(0.0, 1e-6, &pair).unwrap().is_empty());
}

/// A point whose foot is on the face but farther off than the tolerance is another fault than a
/// miss: the form and the surfaces disagree there, and the group is refused.
#[test]
fn a_rim_contact_off_the_surface_over_the_face_is_refused() {
    for zeros in [None, Some(1e-8)] {
        let got = rim_touches(0.1, 0.0, &[([0.5, 0.5], zeros, Claim::Contact)]);
        assert!(matches!(got, Err(SsiError::Unresolved { .. })), "{got:?}");
    }
}

/// The strip of `h = 4e-6 + 0.01 d + d^2` along a side, from its end `x`, `d` inward: `h` grows over
/// the whole side, so its least value is the end's and nothing is at or below 1e-9, though the
/// parabola's own least value, past the end, is far below it. At a threshold above the end's value the
/// strip is there, and holds the truth.
#[test]
fn a_side_rising_from_its_end_is_least_at_the_end() {
    for x in [0.0, 1.0] {
        let slope = if x > 0.5 { -0.01 } else { 0.01 };
        let strip = |t: f64| along_convex(x, Ivl::from(4e-6), Ivl::from(slope), 2.0, Ivl::from(t));
        let (rho, floor, empty) = strip(1e-9);
        assert!(
            empty && rho == 0.0 && (floor.lo - 4e-6).abs() <= 1e-18,
            "{x}: {rho} {floor:?}"
        );
        let (rho, _, empty) = strip(1e-5);
        // `0.01 d + d^2 = 6e-6`
        let truth = (2.5e-5_f64 + 6e-6).sqrt() - 5e-3;
        assert!(!empty && rho >= truth, "{x}: {rho}, not {truth}");
    }
}

/// A pole's contact that is an arc's end is taken out by its mark, so the places a piece keeps of
/// its own contacts still name them (row PF4788): a piece whose contacts are answered as valleys
/// takes those out and no other's, wherever a pole's contact stood before or among them, and one
/// left with none is not asked. In a layout `p` is a contact at the ball net's pole an arc runs
/// to, `q` one at the pole no arc runs to, `c` one on the ball, `.` in the marks one that is out.
#[test]
fn a_pole_contact_taken_out_leaves_the_places_of_the_others() {
    let ball = Sphere::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    let ball = Surface::Sphere(ball);
    let ne = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ns = Surface::Nurbs(Arc::new(ball.to_nurbs(&ne).unwrap()));
    let Surface::Nurbs(net) = &ns else { panic!() };
    let whole = net.domain();
    let square = |kind: char, k: usize| {
        #[allow(clippy::cast_precision_loss)]
        let x = whole.x_min() + 0.1 * (k + 1) as f64;
        let y = match kind {
            'p' => whole.y_max(),
            'q' => whole.y_min(),
            _ => whole.mid().y,
        };
        let uv = Point2::new(x, y);
        let p = ns.point(uv);
        let r = if kind == 'c' { 1e-3 } else { 1e-7 };
        let d = Vec3::new(r, r, r);
        let zeros = Extent3d::from_corners(p - d, p + d).unwrap();
        Near {
            rect: Extent2d::from_bounds(
                x,
                (y - 1e-6).max(whole.y_min()),
                x + 0.05,
                (y + 1e-6).min(whole.y_max()),
            )
            .unwrap(),
            bbox: zeros,
            uv,
            depth: 0.0,
            zeros: Some(zeros),
            wide: false,
            proved: true,
            rim: false,
            claim: Claim::Contact,
        }
    };
    let arc = [
        whole.mid().y,
        0.5 * (whole.mid().y + whole.y_max()),
        whole.y_max(),
    ]
    .map(|y| (Point2::new(whole.mid().x, y), 0.0));
    let marks = |layout: &str, live: &[bool]| -> String {
        let mark = |(c, live): (char, &bool)| if *live { c } else { '.' };
        layout.chars().zip(live).map(mark).collect()
    };
    let (fs, fe) = (
        Surface::Plane(Plane::new(Frame::WORLD)),
        Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap(),
    );
    let out = out(&ns, &whole, &fs, &fe);
    for (layout, pieces, stand, asked, left) in [
        // Before the piece: the last contact is another piece's, and stays to be refused.
        ("pcc", &[[1, 2]][..], ".cc", vec![true], "..c"),
        // Inside it, at its start and at its end.
        ("cpcc", &[[0, 3]][..], "c.cc", vec![true], "...c"),
        ("pccc", &[[0, 2]][..], ".ccc", vec![true], "..cc"),
        ("cpcc", &[[0, 2]][..], "c.cc", vec![true], "..cc"),
        // A piece left with none, alone and before another.
        ("cpc", &[[1, 2]][..], "c.c", vec![false], "c.c"),
        (
            "ppccc",
            &[[0, 2], [3, 4]][..],
            "..ccc",
            vec![false, true],
            "..c.c",
        ),
        // Two pieces, a contact taken out before each.
        (
            "pcpccc",
            &[[1, 2], [3, 5]][..],
            ".c.ccc",
            vec![true, true],
            ".....c",
        ),
        // No arc runs to the other pole: its contact stands.
        ("qpc", &[[0, 1]][..], "q.c", vec![true], "..c"),
        // Nothing left over.
        ("pc", &[[1, 2]][..], ".c", vec![true], ".."),
    ] {
        let near: Vec<Near> = layout
            .chars()
            .enumerate()
            .map(|(k, c)| square(c, k))
            .collect();
        let ranges: Vec<_> = pieces.iter().map(|&[a, b]| a..b).collect();
        let sides = [false, false, true, true];
        let live = off_traced_poles(&ns, &whole, sides, &near, &[&arc], 1e-5);
        assert_eq!(marks(layout, &live), stand, "{layout}");
        let (a, l) = left_by_valleys(&live, ranges.iter());
        assert_eq!((a, marks(layout, &l).as_str()), (asked, left), "{layout}");
        // Each contact on the ball has zeros wider than the coincidence: one left is refused.
        let rest = standing(&near, &l);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = touches(&out, &rest, &[], 1e-5, &mut budget, &stop);
        if left.contains('c') {
            assert!(matches!(got, Err(SsiError::Unresolved { .. })), "{layout}");
        } else {
            assert!(got.unwrap().is_empty(), "{layout}");
        }
    }
}

/// A net of bilinear or higher Bezier spans over the unit square.
fn bezier(k: [usize; 2], points: Vec<[f64; 3]>) -> Surface {
    let kv = |n: usize| KnotVector::new(n - 1, [vec![0.0; n], vec![1.0; n]].concat()).unwrap();
    let net = Net::new(k[0], k[1], points).unwrap();
    Surface::from(NurbsSurface::new(kv(k[0]), kv(k[1]), net, None).unwrap())
}

/// Row PF7608's review: a place of the face that its restriction, cut in floating point, does not
/// reach is not proved off the face, by distance or by a plane.
#[test]
fn a_place_lost_where_a_net_is_cut_is_not_proved_off_the_face() {
    let two = |k: i32| scx_num::fmath::powi(2.0, k);
    let kv = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let far = two(40);
    let points = vec![
        [far, 0.0, 0.0],
        [far, 1.0, far],
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let net = Net::new(2, 2, points).unwrap();
    let fs = Surface::from(NurbsSurface::new(kv(-1.0, 1.0), kv(0.0, 1.0), net, None).unwrap());
    let fe = Extent2d::from_bounds(1.0 - two(-35) - two(-53), 0.0, 1.0, 1.0).unwrap();
    // The face reaches x = 16 + 2^-14 along y = 0; the net side holds a point of it past 16.
    let at = Point3::new(16.0 + two(-15), 0.0, 0.0);
    let ns = Surface::Plane(Plane::new(
        Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    let ne = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    let part = feet_on(&fs, &fe);
    let out = Out {
        feet: part.as_ref().map_or(&fs, |(s, _)| s),
        cut: part.as_ref().map_or(0.0, |(_, off)| *off),
        ..out(&ns, &ne, &fs, &fe)
    };
    let v = out
        .place(
            Point2::new(0.0, 0.0),
            0.0,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let hull = face_hull(&fs, &fe).unwrap();
    assert!(face_gap(&out, Some(&hull), &v) <= 0.0, "{v:?}");
    // The plane at the lost end, square to x.
    let by = clear_by(&hull, Point3::new(16.0, 0.0, 0.0), at, &[at]);
    assert!(by <= 0.0, "{by}");
}

/// Row PF7608's review: a plane's extent far from its origin, where a point's own place in it is
/// rounded onto the wrong one, claims no more than the true distance.
#[test]
fn a_plane_extents_gap_is_no_more_than_the_distance() {
    let far = scx_num::fmath::powi(2.0, 40);
    let frame = Frame::new(
        Point3::new(far, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let fs = Surface::Plane(Plane::new(frame));
    let fe = Extent2d::from_bounds(-far, 0.0, 1.0 - far, 1.0).unwrap();
    let hull = face_hull(&fs, &fe).unwrap();
    // Over the extent's side y = 0, which is x in 0..1, by 1e-8; the foot as first evaluated, and
    // the true one.
    let p = Point3::new(4e-5, -1e-8, 0.0);
    let by = |foot: Point3| clear_by(&hull, foot, p, &[p]);
    assert!(by(Point3::new(0.0, 0.0, 0.0)) <= 1e-8);
    let near = by(Point3::new(4e-5, 0.0, 0.0));
    assert!(near > 0.99e-8 && near <= 1e-8, "{near}");
}

/// A wall that leaves a corner of the unit square, bowed out over its side and back past the next
/// corner. With a halving or none to spend, what lies beyond the corner is still open: the touch
/// there may not settle it. With all of them it is one touch, and settled.
#[test]
fn a_touch_does_not_settle_a_stretch_left_open_beside_it() {
    let fs = bezier(
        [2, 2],
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
    );
    let row = [[0.0, 1.0], [0.5, 2.0], [1.5, 1.5]];
    let ns = bezier(
        [3, 2],
        row.iter()
            .flat_map(|p| [[p[0], p[1], -1.0], [p[0], p[1], 1.0]])
            .collect(),
    );
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for rule in [super::Rule::CERTIFIED, super::Rule::SAMPLED] {
        for (tries, settled) in [
            (Some(0), false),
            (Some(1), false),
            (Some(3), false),
            (None, true),
        ] {
            let out = Out {
                rule: tries.map_or(rule, |n| rule.cut_off_at(n)),
                ..out(&ns, &whole, &fs, &whole)
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut end = |u: f64| {
                let v = out
                    .place(Point2::new(u, 0.5), 0.0, &mut budget, &stop)
                    .unwrap();
                Placed { inside: false, ..v }
            };
            let ends = [end(0.0), end(1.0)];
            // The second partials of the wall along its row, bounded.
            let got = nearest_cross(&out, ends, 0.0, 8.0, &mut budget, &stop);
            let got = got.unwrap();
            assert_eq!(out.unsettled.get().is_none(), settled, "{tries:?}: {got:?}");
            if settled {
                assert!(got.is_some_and(|v| v.p.distance(Point3::new(0.0, 1.0, 0.0)) < 1e-9));
            }
        }
    }
}

/// Row PF7608's review: a net side whose control points lie 2^40 out and whose points lie near the
/// origin, evaluated 2^-14 off. By the evaluated points it passes the plane's extent; the exact line
/// runs inside it. It is not taken to miss with nothing owed.
#[test]
fn a_net_side_evaluated_off_its_place_is_not_proved_to_miss() {
    let two = |k: i32| scx_num::fmath::powi(2.0, k);
    let (far, t) = (two(40), 0.1);
    let ns = bezier(
        [2, 2],
        vec![
            [far, 0.0, 0.0],
            [far, 1.0, 0.0],
            [-9.0 * far, 0.0, 1.0],
            [-9.0 * far, 1.0, 1.0],
        ],
    );
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let at = Point3::new(0.0, 0.0, t);
    let fs = Surface::Plane(Plane::new(
        Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    let fe = Extent2d::from_bounds(-1.0, 0.0, -two(-15), 0.5).unwrap();
    for rule in [super::Rule::CERTIFIED, super::Rule::SAMPLED] {
        let out = Out {
            rule,
            ..out(&ns, &whole, &fs, &fe)
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let ends = [0.0, 1.0].map(|v| {
            let v = out.place(Point2::new(t, v), 0.0, &mut budget, &stop);
            v.unwrap()
        });
        assert!(ends.iter().all(|v| !v.inside && v.p.x == 0.0), "{ends:?}");
        let got = nearest_cross(&out, ends, 0.0, 0.0, &mut budget, &stop).unwrap();
        assert!(got.is_some() || out.unsettled.get().is_some());
    }
}

/// Row PF7608's review: the same net side over a stretch shorter than rounding, evaluated on the
/// extent's corner, where the exact line passes 2^-14 off. It is no vertex there: what is returned
/// lies within its error of the line, or nothing is and the proof is owed.
#[test]
fn a_point_evaluated_onto_the_corner_is_no_touch() {
    let two = |k: i32| scx_num::fmath::powi(2.0, k);
    let (far, t) = (two(40), 0.1);
    let ns = bezier(
        [2, 2],
        vec![
            [far, 0.0, 0.0],
            [far, 1.0, 0.0],
            [-9.0 * far, 0.0, 1.0],
            [-9.0 * far, 1.0, 1.0],
        ],
    );
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let at = Point3::new(0.0, 0.0, t);
    let fs = Surface::Plane(Plane::new(
        Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    let fe = Extent2d::from_bounds(-1.0, -1.0, -two(-51), two(-53)).unwrap();
    let asked = |rule| Out {
        rule,
        floor: 1e-5,
        ..out(&ns, &whole, &fs, &fe)
    };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    // Placed by the certified rule: the sampled one reads a foot this little past as inside.
    let certified = asked(super::Rule::CERTIFIED);
    let ends = [0.0, two(-52)].map(|v| {
        let v = certified.place(Point2::new(t, v), 0.0, &mut budget, &stop);
        v.unwrap()
    });
    assert!(ends.iter().all(|v| !v.inside && v.p.x == 0.0), "{ends:?}");
    for rule in [super::Rule::CERTIFIED, super::Rule::SAMPLED] {
        let out = asked(rule);
        let got = nearest_cross(&out, ends, 0.0, 0.0, &mut budget, &stop).unwrap();
        // The exact line is x = -2^-14.
        assert!(got.is_none_or(|v| v.err >= two(-14)), "{got:?}");
        assert!(out.unsettled.get().is_some());
    }
}

/// A touch settles the stretch it is found in only where all of it is within the resolution, and
/// says no less than that of its own place: the wall's touch at the corner, asked at a resolution
/// it keeps and at one below its rounding.
#[test]
fn a_touch_settles_no_more_than_one_place() {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let fs = bezier(
        [2, 2],
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
    );
    let ns = bezier(
        [2, 2],
        vec![
            [0.0, 1.0, -1.0],
            [0.0, 1.0, 1.0],
            [1.0, 2.0, -1.0],
            [1.0, 2.0, 1.0],
        ],
    );
    for (floor, settled) in [(1e-9, true), (1e-17, false)] {
        let out = Out {
            floor,
            ..out(&ns, &whole, &fs, &whole)
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let ends = [0.0, 1.0].map(|u| {
            let v = out.place(Point2::new(u, 0.5), 0.0, &mut budget, &stop);
            Placed {
                inside: false,
                ..v.unwrap()
            }
        });
        let got = nearest_cross(&out, ends, 0.0, 0.0, &mut budget, &stop).unwrap();
        assert_eq!(out.unsettled.get().is_none(), settled, "{floor}: {got:?}");
        let v = got.unwrap();
        assert!(v.p.distance(Point3::new(0.0, 1.0, 0.0)) <= v.err, "{v:?}");
    }
}

/// An answer that owes several proofs names each, whatever was found and in whatever order.
#[test]
fn an_answer_owes_a_corner_pass_beside_its_other_debts() {
    use scx_num::cert::Owed;
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let fs = Surface::Plane(Plane::new(Frame::WORLD));
    let touch = Touch {
        point: Point3::ORIGIN,
        uv: [Point2::new(0.0, 0.0); 2],
    };
    for touches in [Vec::new(), vec![touch]] {
        for retried in [false, true] {
            let out = out(&fs, &whole, &fs, &whole);
            out.margined.get_or_init(|| ());
            out.unsettled.get_or_init(|| ());
            let mut t = super::Traced {
                touches: touches.clone(),
                ..Default::default()
            };
            let mut want = vec![Owed::TraceMargin, Owed::CornerPass];
            if retried {
                t.owe(Owed::ScxRetry);
                want.push(Owed::ScxRetry);
            }
            out.owe(&mut t);
            out.owe(&mut t);
            want.sort_unstable();
            assert_eq!(t.debts().collect::<Vec<_>>(), want);
            assert_eq!(
                t.clone().turned().unwrap().debts().collect::<Vec<_>>(),
                want
            );
            // Beside the debts that have places of their own (PF7637, PF7882), each kind once.
            (t.start_unheld, t.by_fits) = (true, true);
            want.extend([Owed::StartUnheld, Owed::RimStripWidth]);
            assert_eq!(t.debts().collect::<Vec<_>>(), want);
            t.owe(Owed::RimStripWidth);
            t.owe(Owed::StartUnheld);
            let mut all: Vec<_> = t.debts().collect();
            all.sort_unstable();
            want.sort_unstable();
            assert_eq!(all, want);
        }
    }
}

/// A horn torus of radius 1 over `v` from `lo` to `hi`, all of its turns in `u`: its pole, the
/// origin, is at `v = 1/2` and every whole period from there.
fn horn(lo: f64, hi: f64) -> (Surface, Extent2d) {
    let t = Torus::horn(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    (
        Surface::Torus(t),
        Extent2d::from_bounds(0.0, lo, 1.0, hi).unwrap(),
    )
}

/// The vertex on the torus at `q`, its foot there.
fn on_horn(fs: &Surface, q: Point2) -> Placed {
    let p = fs.point(q);
    Placed {
        // On the plane y = 0, whose `u` is x and `v` is -z.
        uv: Point2::new(p.x, -p.z),
        p,
        q,
        inside: true,
        past: 0,
        err: 1e-9,
        residual: 0.0,
        apart: 0.0,
    }
}

/// A chain's end on a pole keeps the pole's `v` in the extent, a period from the one the
/// surface names, and takes its neighbour's `u` (row PF8326); where the extent holds no copy of
/// the pole the end is left as it was. Its residual covers the foot either way.
#[test]
fn an_end_on_a_pole_stays_at_the_poles_own_copy_in_the_extent() {
    for (lo, hi, at) in [(1.49, 1.51, 1.5), (-0.51, -0.49, -0.5), (0.4, 0.6, 0.5)] {
        let (fs, fe) = horn(lo, hi);
        let mut end = on_horn(&fs, Point2::new(0.3, at));
        end.q.x = 0.31;
        let next = on_horn(&fs, Point2::new(0.3, at + 0.005));
        for first in [true, false] {
            let mut vs = if first { [end, next] } else { [next, end] };
            super::ends_at_poles(&fs, &fe, 1e-6, &mut vs);
            let v = vs[usize::from(!first)];
            assert_eq!((v.q.x, v.q.y), (0.3, at), "{lo}: {v:?}");
            assert!(v.residual < 1e-12, "{lo}: {v:?}");
            assert!((fs.point(v.q) - v.p).length() <= v.residual, "{lo}: {v:?}");
        }
    }
    let (fs, fe) = horn(1.501, 1.51);
    let mut end = on_horn(&fs, Point2::new(0.31, 1.5));
    (end.q.y, end.residual) = (1.501, 7e-3);
    let mut vs = [end, on_horn(&fs, Point2::new(0.3, 1.505))];
    super::ends_at_poles(&fs, &fe, 1e-6, &mut vs);
    assert_eq!((vs[0].q, vs[0].residual), (end.q, end.residual));
}

/// A cone of half angle 45 degrees with its apex at `at`, `z` its axis, over the nappe `v` up to 0.
fn nappe(at: Point3, z: Vec3) -> (Surface, Extent2d) {
    let x = if z.x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
    let f = Frame::new(at - z * 4.0, z, x - z * z.dot(x)).unwrap();
    let r = Length::from_mm(4.0);
    let c = scx_surface::Cone::new(f, r, -core::f64::consts::FRAC_PI_4, Sense::Forward).unwrap();
    let apex = c.pole().v;
    let fe = Extent2d::from_bounds(0.0, apex.min(0.0), 1.0, apex.max(0.0)).unwrap();
    (Surface::Cone(c), fe)
}

/// Row PF9329: a vertex 4e-13 off a cone's apex, said to be on the crossing and its foot the apex
/// with whatever `u`, is cut there with the `u` of the vertex beside it, where the curve ends and
/// where it goes on up the ruling opposite. One whose foot is 1e-9, 1e-6 or 1e-4 of the way up a
/// ruling keeps its own `u` and bound.
#[test]
fn a_foot_at_an_apex_takes_the_branchs_own_ruling() {
    let far = Point3::new(1e6, -1e6, 1e6);
    let tilted = Vec3::new(0.6, 0.48, 0.64);
    for (at, z) in [
        (Point3::ORIGIN, Vec3::Z),
        (Point3::ORIGIN, tilted),
        (far, Vec3::Z),
        (far, tilted),
    ] {
        let (fs, fe) = nappe(at, z);
        let apex = super::field_poles(&fs)[0].v;
        let ns = Surface::Plane(Plane::new(Frame::WORLD));
        let o = out(&ns, &fe, &fs, &fe);
        let periods = [Some(1.0), None];
        let up = |u: f64, h: f64| {
            let mut v = on_horn(&fs, Point2::new(u, apex * (1.0 - h)));
            v.err = 0.0;
            v
        };
        for u in [0.0, 0.1, 0.5, 0.9] {
            let mut end = up(u, 0.0);
            end.p += z * 4e-13;
            let mut vs = [up(0.25, 0.5), end, up(0.75, 0.5)];
            super::reach_poles(&fs, &fe, 1e-6, &mut vs);
            assert!(
                (vs[1].p - at).length() <= vs[1].err,
                "{at:?} {u}: {:?}",
                vs[1]
            );
            assert_eq!((vs[0].err, vs[2].err), (0.0, 0.0));
            let (a, _, into, _) = super::seam_cut(&o, &vs[0], &vs[1], periods, 0.0).unwrap();
            let (_, b, on, _) = super::seam_cut(&o, &vs[1], &vs[2], periods, 0.0).unwrap();
            assert_eq!((into, on), (super::NodeKind::Pole, super::NodeKind::Pole));
            assert_eq!((a.q.x, b.q.x), (0.25, 0.75), "{at:?} {u}");
            // Read from the other end too.
            let (_, b, ..) = super::seam_cut(&o, &vs[1], &vs[0], periods, 0.0).unwrap();
            assert_eq!(b.q.x, 0.25, "{at:?} {u}");
        }
        for h in [1e-9, 1e-6, 1e-4] {
            let mut vs = [up(0.25, 0.5), up(0.45, h), up(0.7, 0.5)];
            let beside = vs[1];
            super::reach_poles(&fs, &fe, 1e-6, &mut vs);
            assert_eq!((vs[1].q, vs[1].err), (beside.q, 0.0), "{at:?} {h}");
        }
    }
}

/// Row PF9329, far from the origin: a ruling that stops short of the apex is not cut at it, though
/// the rounding of a place there is more than the way left, and its end keeps its own `v` (t2
/// 1308Y); nor is one with a vertex that near in its middle. One that ends at the apex is cut there
/// where the rounding is within the coincidence.
#[test]
fn a_ruling_short_of_an_apex_is_not_cut_there_far_from_the_origin() {
    const TOL: f64 = 1e-5;
    // 2^34
    let far = 17_179_869_184.0;
    for (at, h) in [
        (Point3::new(far, 0.0, 0.0), 4e-6),
        (Point3::new(far, -far, far), 4e-6),
        (Point3::new(1e6, 0.0, 0.0), 1e-10),
        (Point3::new(1e6, -1e6, 1e6), 1e-10),
        (Point3::ORIGIN, 1e-10),
    ] {
        let (fs, fe) = nappe(at, Vec3::Z);
        let apex = super::field_poles(&fs)[0].v;
        // The plane of the ruling and the axis, its `u` along x and its `v` down.
        let side = Frame::new(Point3::new(0.0, at.y, 0.0), Vec3::Y, Vec3::X).unwrap();
        let ns = Surface::Plane(Plane::new(side));
        let mut o = out(&ns, &fe, &fs, &fe);
        (o.bar, o.tol) = (TOL, TOL);
        let up = |u: f64, h: f64| {
            let mut v = on_horn(&fs, Point2::new(u, apex * (1.0 - h)));
            v.err = 0.0;
            v
        };
        let periods = [Some(1.0), None];
        let jumps = |vs: &mut [Placed], ends: bool| {
            super::reach_poles(&fs, &fe, TOL, vs);
            if ends {
                super::ends_at_poles(&fs, &fe, TOL, vs);
            }
            super::seam_jumps(&o, vs, periods, 0.0)
        };
        let mut short = [up(0.0, 0.5), up(0.0, h)];
        let end = short[1];
        assert!(jumps(&mut short, false).is_empty(), "{at:?} {h}");
        if h > 1e-9 {
            assert!(jumps(&mut short, true).is_empty(), "{at:?} {h}");
            assert_eq!((short[1].q, short[1].err), (end.q, 0.0), "{at:?} {h}");
        }
        let mut through = [up(0.0, 0.5), up(0.0, h), up(0.0, 0.25)];
        assert!(jumps(&mut through, false).is_empty(), "{at:?} {h}");
        let mut whole = [up(0.0, 0.5), up(0.3, 0.0)];
        whole[1].p.z += 1e-9;
        if at.max_dimension() < 1e7 {
            assert_eq!(jumps(&mut whole, true), [0], "{at:?}");
            let (a, b, kind, _) = super::seam_cut(&o, &whole[0], &whole[1], periods, 0.0).unwrap();
            assert_eq!((a.q.x, b.q.x, kind), (0.0, 0.3, super::NodeKind::Pole));
            assert!(a.residual <= TOL, "{at:?}: {a:?}");
        } else {
            // The place's own rounding is past the coincidence: its bound is left as it was.
            jumps(&mut whole, false);
            assert_eq!(whole[1].err, 0.0, "{at:?}");
        }
    }
}

/// A chord through a pole is cut there at the pole's copy in the extent on both sides, and
/// where the extent holds none the residual says how far the feet given are off.
#[test]
fn a_cut_through_a_pole_covers_the_feet_it_gives() {
    let down = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let ns = Surface::Plane(Plane::new(down));
    let ne = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    for (lo, hi, want) in [(1.49, 1.51, 1.5), (1.501, 1.51, 1.501)] {
        let (fs, fe) = horn(lo, hi);
        let a = on_horn(&fs, Point2::new(0.0, 1.505));
        let b = on_horn(&fs, Point2::new(0.5, 1.495));
        assert!((ns.point(a.uv) - a.p).length() < 1e-15);
        let o = out(&ns, &ne, &fs, &fe);
        let (end, start, kind, _) =
            super::seam_cut(&o, &a, &b, [Some(1.0), Some(1.0)], 1e-2).unwrap();
        assert_eq!(kind, super::NodeKind::Pole);
        assert_eq!((end.q.y, start.q.y), (want, want));
        assert_eq!((end.q.x, start.q.x), (0.0, 0.5));
        for v in [end, start] {
            let off = (fs.point(v.q) - v.p).length();
            assert!(off <= v.residual && v.residual < off + 1e-3, "{v:?}: {off}");
        }
    }
}

/// A rim's corner is read as zero only where every square with an end of that side there reads it
/// so: one beside it, or past the seam of a net that closes (row PF8326).
#[test]
fn a_corner_is_zero_only_where_every_square_there_reads_it_so() {
    // A whole turn in `u`, which closes.
    let (ns, ne) = horn(0.0, 1.0);
    // Four squares about the turn, and a fifth above the first, off the side `v = 0`.
    let quarter = |k: f64| Extent2d::from_bounds(0.25 * k, 0.0, 0.25 * (k + 1.0), 0.5).unwrap();
    let above = Extent2d::from_bounds(0.0, 0.5, 0.25, 1.0).unwrap();
    let uvs = [
        quarter(0.0),
        quarter(1.0),
        quarter(2.0),
        quarter(3.0),
        above,
    ];
    let agreed = |id: usize, e: usize, signs: Option<(usize, bool)>| {
        let mut asked = Vec::new();
        let p = super::side_ends(&uvs[id], 2)[e];
        let yes = super::corner_agreed(&ns, &ne, &uvs, (id, 2, e, p), 1e-6, &mut |j, k, last| {
            assert_eq!(k, 2);
            asked.push((j, last));
            signs != Some((j, last))
        });
        (yes, asked)
    };
    assert_eq!(agreed(1, 1, None), (true, vec![(2, false)]));
    assert_eq!(agreed(1, 1, Some((2, false))), (false, vec![(2, false)]));
    assert_eq!(agreed(0, 0, None), (true, vec![(3, true)]));
    assert_eq!(agreed(3, 1, Some((0, false))), (false, vec![(0, false)]));
}

/// The spindle of arc radius 109/6 about a circle of radius 91/6, its axis through the origin
/// along `z`: its net, extent and torus. It is 3 mm from its axis at its widest.
fn lemon(z: Vec3) -> (Surface, Extent2d, SpindleTorus) {
    let mm = Length::from_mm;
    let f = Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let p = SpindlePart::new(&f, mm(91.0 / 6.0), mm(109.0 / 6.0), TorusPart::Lemon).unwrap();
    let over = p.over();
    let Definition::Revolution(r) = p.surface().definition() else {
        panic!("a revolution");
    };
    let t = r.spindle_torus(&over).unwrap();
    (Surface::Nurbs(Arc::new(p.to_nurbs().unwrap())), over, t)
}

/// [`node_arms`] on two spindles 60 degrees apart. They cross in the planes square to the sum and
/// to the difference of their axes, `a` and `b`, so at the node `3 a x b / |a x b|` the four arms
/// run along `+-(a + b)` and `+-(a - b)`: that is where the chains are laid here, not read from the
/// saddle.
#[test]
fn a_node_has_just_the_arms_its_saddle_gives_it() {
    const TOL: f64 = 1e-5;
    let a = Vec3::new(0.0, 0.0, 1.0);
    let b = Vec3::new(0.75_f64.sqrt(), 0.0, 0.5);
    let ((ns, all, ta), (_, _, tb)) = (lemon(a), lemon(b));
    let d = Difference::of(&SpindlePair::new([ta, tb], [0.0; 2]).unwrap()).unwrap();
    let p = Point3::new(0.0, 3.0, 0.0);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let node = ns
        .invert(p, None, Some(&all), &mut budget, &stop)
        .unwrap()
        .into_foot()
        .at;
    assert!(all.x_min() < node.x && node.x < all.x_max());
    let jet = ns.jet::<1>(node, [Approach::Above; 2]);
    let (u, v) = (jet.get(1, 0).unwrap(), jet.get(0, 1).unwrap());
    // `u` runs round the axis and `v` along it, square to each other.
    let arm = |way: Vec3, end: Open| Chain {
        verts: [0.0, 1e-3, 0.2]
            .map(|s| {
                let to = way * (s / way.length());
                let uv = Point2::new(to.dot(u) / u.dot(u), to.dot(v) / v.dot(v));
                (Point2::new(node.x + uv.x, node.y + uv.y), 1e-9)
            })
            .to_vec(),
        ends: Some([end, Open::Loose]),
        sag: 0.0,
        net: 0.0,
        d2: 0.0,
    };
    let ways = [a + b, a - b, (a + b) * -1.0, (a - b) * -1.0];
    let beside =
        Extent2d::from_bounds(node.x - 1e-7, node.y - 1e-7, node.x + 1e-7, node.y + 1e-7).unwrap();
    let beside = Join {
        uv: beside,
        bbox: Extent3d::from_point(p).unwrap(),
        more: 1e-6,
    };
    let ask = |e: &Extent2d, chains: &mut [Chain]| {
        node_arms(
            &d,
            [0.0; 3],
            (&ns, e),
            &BTreeMap::new(),
            std::slice::from_ref(&beside),
            chains,
            TOL,
        )
    };
    let refused = |e: &Extent2d, mut chains: Vec<Chain>| {
        let got = ask(e, &mut chains).map(|n| n.len());
        assert!(matches!(got, Err(SsiError::Unresolved { .. })), "{got:?}");
    };

    // Inside the extent: all four, each once, one of them read to leave by a rim in the ball.
    let four = || -> Vec<Chain> {
        ways.iter()
            .enumerate()
            .map(|(k, w)| arm(*w, if k == 3 { Open::Rim } else { Open::Node(k) }))
            .collect()
    };
    let mut chains = four();
    let nodes = ask(&all, &mut chains).unwrap();
    assert_eq!(nodes.len(), 1);
    // The two branches meet: what is read of the neck is `sqrt(2 |g| / k)` of the rounding of `D`,
    // a few 1e-16 over a curvature of a few hundredths, 1.7e-7 mm here.
    let (f, _) = nodes[0];
    assert!((f.p - p).length() <= 1e-9, "{:?}", f.p);
    assert!(f.neck <= 0.1 * TOL, "{}", f.neck);
    // One node, by one name.
    for c in &chains {
        assert!(matches!(c.ends, Some([Open::Node(0), Open::Loose])));
    }
    onto_nodes(&mut chains, &nodes, &ns, TOL);
    for c in &chains {
        assert_eq!((c.verts.len(), c.verts[0].0), (3, nodes[0].0.uv));
    }
    for lost in 0..4 {
        let mut chains = four();
        chains.remove(lost);
        refused(&all, chains);
    }
    let mut twice = four();
    twice.push(arm(ways[0], Open::Node(0)));
    refused(&all, twice);

    // On the extent's rim, a meridian or the widest circle: the two arms on its side of it.
    let cut = |x: f64, y: f64| Extent2d::from_bounds(x, y, all.x_max(), all.y_max()).unwrap();
    for e in [cut(node.x, all.y_min()), cut(all.x_min(), node.y)] {
        let stays = |c: &Chain| {
            let at = c.verts[2].0;
            at.x > e.x_min() && at.y > e.y_min()
        };
        let two = || -> Vec<Chain> { four().into_iter().filter(|c| stays(c)).collect() };
        assert_eq!(two().len(), 2);
        assert_eq!(ask(&e, &mut two()).unwrap().len(), 1);
        for lost in 0..2 {
            let mut chains = two();
            chains.remove(lost);
            refused(&e, chains);
        }
        refused(&e, four());
    }
}

/// A side is read as a rim by its rounding only on the piece's field as made (row PF8460): the
/// flat patch `x = 1 + e - 1.2 s t`, `y = 0`, `z = s` against the unit cylinder about z, `e` one
/// rounding. Its side `s = 0` is one point beside the cylinder. Divided by `s`, the field drops
/// that row and is zero on `t = 0`, crossing it steeply; the field itself is `2 e` there for
/// every `t`, and never zero at `s = 0`.
#[test]
fn a_field_divided_off_a_pole_is_no_rim() {
    let e = f64::EPSILON;
    let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [1.0 + e, 0.0, 0.0],
        [1.0 + e, 0.0, 0.0],
        [1.0 + e, 0.0, 1.0],
        [-0.2, 0.0, 1.0],
    ];
    let net = NurbsSurface::new(kv(), kv(), Net::new(2, 2, pts).unwrap(), None).unwrap();
    let ns = Surface::Nurbs(Arc::new(net));
    let ne = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let c = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    let fs = Surface::Cylinder(c);
    let fe = Extent2d::from_bounds(0.0, -1.0, 6.0, 2.0).unwrap();
    let form = super::Implicit::of(&fs).unwrap();
    let net = super::Net::of(&ns, &ne).unwrap();
    let bbox = Extent3d::from_bounds(-0.2, 0.0, 0.0, 1.0 + e, 0.0, 1.0).unwrap();
    let tol = 1e-5;
    let rules = |plain: bool| super::FieldRules {
        ns: &ns,
        fs: &fs,
        ne: &ne,
        fe: &fe,
        sector: None,
        partners: Vec::new(),
        tol,
        floor: 1e-9,
        b: super::bounds(&form, &bbox, &net, tol).unwrap(),
        field_slack: 0.0,
        form: &form,
        net: &net,
        plain,
    };
    let g = form.field(&net).unwrap();
    let wk = net.weight_power(form.degree()).unwrap();
    let c = g.f.coefficients();
    assert!(
        c[0] != 0.0 && c[1] != 0.0,
        "the row the quotient drops: {c:?}"
    );
    let (h, runs) = super::off_pole(&g, 0).unwrap();
    assert!(runs, "a curve runs to the pole");
    // The side `t = 0`, one variable along `s`.
    let side = |b: &super::Bounded| super::Bounded {
        f: Bernstein2::new(b.f.degrees().0, 0, column(&b.f, 0)).unwrap(),
        err: b.err,
    };
    let exact = rules(true).exact();
    // The quotient alone passes every test of the side; the field as made is what refuses it.
    assert!(rules(true).rim_zero(&side(&h), Some(&side(&wk))));
    assert!(crossing_past(&h, Some(&wk), 2, exact).is_some());
    assert!(!rules(false).rim_zero(&side(&h), Some(&side(&wk))));
    assert_eq!(crossing_past(&g, Some(&wk), 2, exact), None);
}

/// A net of degree 1 in `u` with the knots `ks`, its rows `rows` at them, each lifted along z over
/// `v` in `[0, 1]`: its rim `v = 0` is the polyline of the rows, on the plane z = 0.
fn bent_wall(ks: &[f64], rows: &[[f64; 2]]) -> Surface {
    let mut knots = vec![ks[0]];
    knots.extend(ks);
    knots.push(ks[ks.len() - 1]);
    let pts = (rows.iter())
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(rows.len(), 2, pts).unwrap(),
            None,
        )
        .unwrap(),
    ))
}

/// The rim run along `v = 0` over the knots `ks`, a span each with the second partial `d2`.
fn run_over(ns: &Surface, ks: &[f64], strips: &[f64], d2: &[f64]) -> Vec<Chain> {
    let ne = Extent2d::from_bounds(ks[0], 0.0, ks[ks.len() - 1], 1.0).unwrap();
    let spans: Vec<_> = (ks.windows(2).zip(strips).zip(d2))
        .map(|((w, &strip), &d2)| {
            let uv = Extent2d::from_bounds(w[0], 0.0, w[1], 1.0).unwrap();
            let r = super::RimSpan {
                edge: 2,
                along: [0.0, 1.0],
                strip,
                sign: 1,
            };
            (uv, r, [d2; 2])
        })
        .collect();
    super::rim_runs(ns, &ne, &spans, 1e-5, 1e-6)
}

/// The joint of two spans of a rim run is a vertex of it (t2 1273C, 1273F): each half of the rim
/// `(u, |u - 0.3|)` is straight, so no second partial says that the chord from end to end misses
/// the corner by 0.42; and t2's bevel, whose second span turns by a half and is run 5e-6 past the
/// knot. Every chord's middle lies within the run's sag of the rim. The joint keeps the wider of
/// the two strips, and a span with a bend of its own is spaced by it, the other not.
#[test]
fn a_rim_run_keeps_the_joints_of_its_spans() {
    let far = 1.0 + 5e-6;
    for (ks, rows) in [
        ([0.0, 0.3, 1.0], [[0.0, 0.3], [0.3, 0.0], [1.0, 0.7]]),
        ([0.0, 1.0, far], [[0.0, 0.0], [1.0, 0.0], [far, 2.5e-6]]),
    ] {
        let ns = bent_wall(&ks, &rows);
        let runs = run_over(&ns, &ks, &[1e-9, 3e-9], &[0.0, 0.0]);
        assert_eq!(runs.len(), 1);
        let c = &runs[0];
        let got: Vec<_> = c.verts.iter().map(|v| (v.0.x, v.1)).collect();
        assert_eq!(got, [(ks[0], 1e-9), (ks[1], 3e-9), (ks[2], 3e-9)]);
        for w in c.verts.windows(2) {
            let (a, b) = (w[0].0, w[1].0);
            let mid = ns.point(a + (b - a) * 0.5);
            let chord = ns.point(a) + (ns.point(b) - ns.point(a)) * 0.5;
            assert!((mid - chord).length() <= c.sag + 1e-15, "{a:?} {b:?}");
        }
        let c = &run_over(&ns, &ks, &[0.0; 2], &[8.0, 0.0])[0];
        assert!(c.verts.len() > 100, "{}", c.verts.len());
        assert_eq!(c.verts[c.verts.len() - 2].0.x, ks[1]);
        assert!(c.sag <= 0.5e-6 * (1.0 + 1e-12) && c.net == c.sag && c.d2 == 8.0);
    }
}

/// A span with no room for the vertices its bend asks for says so in its sag (t2 1275K): over
/// `[1, next_up(1)]` a bow of 1 mm has a second partial of 8 over the width squared, and every
/// vertex is one of the two ends.
#[test]
fn a_rim_run_s_sag_is_that_of_the_steps_it_takes() {
    let ks = [1.0, 1.0_f64.next_up()];
    let ns = bent_wall(&ks, &[[0.0, 0.0], [1.0, 0.0]]);
    let c = &run_over(
        &ns,
        &ks,
        &[0.0],
        &[8.0 / ((ks[1] - ks[0]) * (ks[1] - ks[0]))],
    )[0];
    assert_eq!(c.verts.len(), 2);
    assert!(c.sag >= 1.0 && c.net == c.sag, "{}", c.sag);
}

/// A run whose vertices are all at one place is a pole's only if nothing between them strays
/// (t2 1276S): the rim `(0, 0), (0, 2), (1e-6, 0)` over `[1, next_up(1)]` rises 1 mm between two
/// vertices 1e-6 apart, and is kept with that in its sag. A rim that is one point is dropped.
#[test]
fn a_rim_run_that_rises_between_two_near_vertices_is_no_pole() {
    let (a, b) = (1.0, 1.0_f64.next_up());
    for (rim, runs) in [
        ([[0.0, 0.0], [0.0, 2.0], [1e-6, 0.0]], 1),
        ([[0.0, 0.0]; 3], 0),
    ] {
        let pts = (rim.iter())
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
            .collect();
        let n = NurbsSurface::new(
            KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, pts).unwrap(),
            None,
        );
        let ns = Surface::Nurbs(Arc::new(n.unwrap()));
        // The rim's second derivative: twice its second difference, over the width squared.
        let turn = rim[2][0] + 2.0 * rim[1][1];
        let got = run_over(&ns, &[a, b], &[0.0], &[2.0 * turn / ((b - a) * (b - a))]);
        assert_eq!(got.len(), runs);
        assert!(got.iter().all(|c| c.sag >= 1.0 && c.net == c.sag));
    }
}

/// A chord that has lost the vertex at a knot line is held to what it misses there: end to end
/// over the corner of `(u, |u - 0.3|)` the chord is 0.42 off it, with the corner kept nothing.
#[test]
fn a_chord_over_a_lost_joint_is_told() {
    let ns = bent_wall(&[0.0, 0.3, 1.0], &[[0.0, 0.3], [0.3, 0.0], [1.0, 0.7]]);
    let on = |ns: &Surface, u: f64| {
        let uv = Point2::new(u, 0.0);
        Placed {
            uv,
            p: ns.point(uv),
            q: uv,
            inside: true,
            past: 0,
            err: 0.0,
            residual: 0.0,
            apart: 0.0,
        }
    };
    let missed = |ns: &Surface, us: &[f64]| {
        let vs: Vec<_> = us.iter().map(|&u| on(ns, u)).collect();
        super::knots_missed(ns, &vs)
    };
    let off = missed(&ns, &[0.0, 1.0]).unwrap();
    assert!((off - 0.42).abs() < 1e-12, "{off}");
    assert_eq!(missed(&ns, &[0.0, 0.3, 1.0]), Some(0.0));
    // A knot nearer the chord's end than its parameter there can say (t2 1275K): the corner is
    // 1 mm off, either way round.
    let k = 0.25 * f64::EPSILON;
    let ns = bent_wall(&[0.0, k, 1.0], &[[0.0, 0.0], [k, 1.0], [1.0, 0.0]]);
    for ends in [[1.0, 0.0], [0.0, 1.0]] {
        let off = missed(&ns, &ends).unwrap();
        assert!((off - 1.0).abs() < 1e-12, "{ends:?}: {off}");
    }
}

/// A run in two spans joined to a traced chain that ends where it starts keeps its joint and its
/// chords' bounds: the chain's are the larger of the two, never less than a part's own.
#[test]
fn a_rim_run_keeps_its_joints_where_a_chain_runs_on_from_it() {
    let ks = [0.1, 0.3, 1.0];
    let ns = bent_wall(&ks, &[[0.1, 0.2], [0.3, 0.0], [1.0, 0.7]]);
    let mut runs = run_over(&ns, &ks, &[1e-9, 3e-9], &[8.0, 0.0]);
    runs[0].ends = Some([Open::Loose, Open::Rim]);
    let (sag, net) = (runs[0].sag, runs[0].net);
    let traced = Chain {
        verts: vec![
            (Point2::new(0.0, 0.5), 1e-10),
            (Point2::new(0.1, 0.0), 1e-10),
        ],
        ends: Some([Open::Rim; 2]),
        sag: 1e-8,
        net: 1e-8,
        d2: 1.0,
    };
    let mut chains = vec![traced];
    super::join_rim_runs(&mut chains, runs);
    assert_eq!(chains.len(), 1);
    let c = &chains[0];
    assert!(c.verts.iter().any(|v| v.0 == Point2::new(0.3, 0.0)));
    assert_eq!(c.verts.last().unwrap().0, Point2::new(1.0, 0.0));
    assert!(c.sag >= sag && c.net >= net && c.d2 == 8.0);
}

/// The plane z = 0 and a wall that stands on it, bent at a knot of its rim: the answer is the bent
/// rim, its corner a point of it, not the chord from end to end.
#[test]
fn a_bent_wall_s_rim_on_a_plane_keeps_its_corner() {
    let ns = bent_wall(&[0.0, 0.3, 1.0], &[[0.0, 0.3], [0.3, 0.0], [1.0, 0.7]]);
    let square = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let res = scx_num::units::Resolution::new(Length::from_mm(1e-6)).unwrap();
    let t = crate::general::intersect(
        &ns,
        &square,
        &Surface::Plane(Plane::new(Frame::WORLD)),
        &Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap(),
        [scx_num::units::Accuracy::ZERO; 2],
        res,
        res.approx(),
        &mut Budget::new(1 << 26),
        &Stop::new(),
    )
    .unwrap();
    assert!(!t.branches.is_empty(), "{t:?}");
    // How near the answer comes to the rim's corner, by the chords of each branch's points.
    let corner = Point3::new(0.3, 0.0, 0.0);
    let near = (t.branches.iter())
        .flat_map(|b| b.curve.points().windows(2))
        .map(|w| {
            let [a, b] = [w[0], w[1]].map(|[x, y, z]| Point3::new(x, y, z));
            let d = b - a;
            let t = ((corner - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
            (a + d * t - corner).length()
        })
        .fold(f64::INFINITY, f64::min);
    assert!(near < 1e-6, "{near}: {t:?}");
}

/// On a cell a few roundings wide the largest second partial is rounding over the width squared,
/// while the edge's own stays the curve's (row PF8496): the bump `(u, v, u v (1 - v))` cut at
/// u = 1/4 + 7e-16, whose edge there bends by `2 u = 1/2` everywhere, and whose edge v = 0 is
/// straight.
#[test]
fn an_edge_s_bend_is_its_own_on_a_cell_a_rounding_wide() {
    let mut pts = Vec::new();
    for u in [0.0, 0.5, 1.0] {
        for (v, b) in [(0.0, 0.0), (0.5, 0.5), (1.0, 0.0)] {
            pts.push([u, v, u * b]);
        }
    }
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(kv(), kv(), Net::new(3, 3, pts).unwrap(), None).unwrap();
    let uv = Extent2d::from_bounds(0.25, 0.0, 0.250_000_000_000_000_67, 1.0).unwrap();
    let (cell, _, d2) = super::cell_bounds(&Surface::Nurbs(Arc::new(n)), &uv).unwrap();
    assert!(d2 > 1e6, "{d2}");
    for k in [0, 1] {
        let b = edge_bend(&cell, &uv, k).unwrap();
        assert!((0.5 - 1e-9..0.5 + 1e-9).contains(&b), "edge {k}: {b}");
    }
}

/// Two rims of one net are one curve only where they lie together all along (t2 1273F): the net
/// `(u, 4 u (1 - u)(1 - v) + v (1 - v)(1 - 2v), v (1 - v))` lies on z = 0 along v = 0, a bow, and
/// along v = 1, straight, and the two meet at both ends, a millimetre apart half way. Neither run
/// is the other's copy. The straight one has no more than its ends for vertices. A net whose two
/// rims are the bow and its copy keeps one.
#[test]
fn a_straight_rim_is_not_the_copy_of_a_bow_it_shares_its_ends_with() {
    let square = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let net = |bow: [f64; 4]| {
        let third = 1.0 / 3.0;
        let (c, z) = ([0.0, third, -third, 0.0], [0.0, third, third, 0.0]);
        let mut pts = Vec::new();
        for (x, a) in [(0.0, 0.0), (0.5, 2.0), (1.0, 0.0)] {
            for j in 0..4 {
                pts.push([x, a * bow[j] + c[j], z[j]]);
            }
        }
        let kv =
            |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
        let n = NurbsSurface::new(kv(2), kv(3), Net::new(3, 4, pts).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    };
    let third = 1.0 / 3.0;
    for (bow, runs) in [([1.0, 2.0 * third, third, 0.0], 2), ([1.0; 4], 1)] {
        let ns = net(bow);
        let (cell, _, d2) = super::cell_bounds(&ns, &square).unwrap();
        let spans = [2, 3].map(|edge| {
            let r = super::RimSpan {
                edge,
                along: [0.0, 1.0],
                strip: 0.0,
                sign: 1,
            };
            (square, r, [d2, edge_bend(&cell, &square, edge).unwrap()])
        });
        let got = super::rim_runs(&ns, &square, &spans, 1e-5, 1e-6);
        assert_eq!(got.len(), runs);
        if runs == 2 {
            assert_eq!(got.iter().map(|c| c.verts.len()).min(), Some(2));
        }
    }
}

/// Two runs are one curve only where the steps really taken prove it (t2 1275K): 1 mm apart midway
/// over the two parameters `[1, next_up(1)]` nothing between them can be read; and 1.2e-6 apart at
/// both ends but 1.6e-6 midway is past the 1.25e-6 asked, however little that bends. A copy is
/// still one, bent or not, and so is one that strays by less than is asked.
#[test]
fn two_runs_are_one_curve_only_by_the_steps_taken() {
    let one = |[a, b]: [f64; 2], bend: f64, off: &dyn Fn(f64) -> f64| {
        let span = [[a, b, bend]];
        let at = |x: f64| [Point3::new(x, 0.0, 0.0), Point3::new(x, off(x), 0.0)];
        super::one_curve(&at, [&span, &span], 1.25e-6)
    };
    let (a, b) = (1.0, 1.0_f64.next_up());
    let bow = |x: f64| {
        let u = (x - a) / (b - a);
        4.0 * u * (1.0 - u)
    };
    assert!(!one([a, b], 4.0 / ((b - a) * (b - a)), &bow));
    assert!(!one([0.0, 1.0], 1.6e-6, &|u| 1.2e-6 + 1.6e-6 * u * (1.0 - u)));
    assert!(one([0.0, 1.0], 1.6e-6, &|u| 0.8e-6 + 1.6e-6 * u * (1.0 - u)));
    assert!(one([0.0, 1.0], 8.0, &|_| 0.0));
}

/// A branch stands for a strip beside a line only over the spans its control points hold to the line
/// (t2 1276S): on the plane `(u, v, 0)`, a strip 1e-7 wide at u = 0, the bow `(4 v (1 - v), v)` has
/// both its ends on the line and its middle 1 mm off. One straight on the line does, one a hair off
/// it by what that is on the surface, and none with a bound past what is left.
#[test]
fn a_branch_is_on_a_line_only_where_its_control_points_are() {
    let line = |speed: f64| {
        let pts = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [speed, 0.0, 0.0],
            [speed, 1.0, 0.0],
        ];
        let flat = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(flat(), flat(), Net::new(2, 2, pts).unwrap(), None);
        Surface::Nurbs(Arc::new(n.unwrap()))
    };
    let on = |speed: f64, us: [f64; 3], err: f64| {
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[us[0], 0.0], [us[1], 0.5], [us[2], 1.0]];
        let p = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, pts, None).unwrap()));
        let strip = (ParamAxis::U, 0.0, [0.0, 1e-7 / speed]);
        super::along_line(&line(speed), &p, err, strip, 1e-5)
    };
    assert!(on(1.0, [0.0, 2.0, 0.0], 0.0).is_empty());
    assert_eq!(on(1.0, [0.0; 3], 0.0), [[0.0, 1.0]]);
    assert_eq!(on(1.0, [0.0, 1e-9, 0.0], 0.0), [[0.0, 1.0]]);
    assert!(on(1e6, [0.0, 1e-9, 0.0], 0.0).is_empty());
    assert!(on(1.0, [0.0; 3], 0.995e-5).is_empty());
}

/// A crossing run that is left no length is a touch only where one point stands for all of it
/// (t2 1278M). At x = 2^30 two vertices 1.2e-5 apart are within the rounding a run is thinned by,
/// and past the coincidence of 1e-5: refused, not answered by one of them. So is a run between two
/// neighbouring parameters whose bend may take it 1 mm away. A short straight one is a touch, and
/// one cut at a seam is left to the seam.
#[test]
fn a_run_of_no_length_is_a_touch_only_where_one_point_stands_for_it() {
    let ns = Surface::Plane(Plane::new(Frame::WORLD));
    let e = Extent2d::from_bounds(-2e9, -1.0, 2e9, 1.0).unwrap();
    let o = out(&ns, &e, &ns, &e);
    let at = |x: f64, y: f64| Placed {
        uv: Point2::new(x, y),
        p: Point3::new(x, y, 0.0),
        q: Point2::new(x, y),
        inside: true,
        past: 0,
        err: 0.0,
        residual: 0.0,
        apart: 0.0,
    };
    let rims = [super::Cut::RimNet; 2];
    let ask = |run: &[Placed], cuts: [super::Cut; 2], d2: f64| {
        assert!(super::prepared(&o, run.to_vec(), cuts, false).is_none());
        super::no_length(&o, run, cuts, false, d2, o.tol)
    };
    let refused = |r: Result<Option<Touch>, SsiError>, least: f64| match r {
        Err(SsiError::Unresolved { size, .. }) => size.mm() >= least,
        _ => false,
    };
    let far = f64::from(1_u32 << 30);
    let apart = [at(far, 0.0), at(far, 1.2e-5)];
    assert!(refused(ask(&apart, rims, 0.0), 1.2e-5));
    let (a, b) = (1.0, 1.0_f64.next_up());
    let short = [at(a, 0.0), at(b, 0.0)];
    assert!(refused(ask(&short, rims, 8.0 / ((b - a) * (b - a))), 1.0));
    let t = ask(&short, rims, 0.0).unwrap().unwrap();
    assert!((t.point - short[0].p).length() < 1e-15);
    assert!(
        ask(&short, [super::Cut::Seam(0, None); 2], 0.0)
            .unwrap()
            .is_none()
    );
}

/// A chain on a rim run whose ends are a few ulps apart, a tent of height `2^-23` far out along
/// the rim, and the field side starting half way up it (row PF7189, review 1279L): the rim and
/// both the tent's ends are outside, its top is inside. It is no point of the run, so it is
/// clipped as any chain is, and the part inside is left.
#[test]
fn a_short_chain_on_a_run_keeps_the_part_the_window_holds() {
    let u = f64::from(1_u32 << 20);
    let h = 1.0 / f64::from(1_u32 << 23);
    let mut points = Vec::new();
    for v in [0.0, 1.0] {
        for (x, g) in [(-1.0, 0.0), (0.0, 0.0), (h, h), (2.0 * h, 0.0), (1.0, 0.0)] {
            points.push((v, [x, v, v - g]));
        }
    }
    // the rows of a net run along v first
    let points = (0..5)
        .flat_map(|k| [points[k].1, points[k + 5].1])
        .collect::<Vec<_>>();
    let ns = Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(
                1,
                vec![u - 1.0, u - 1.0, u, u + h, u + 2.0 * h, u + 1.0, u + 1.0],
            )
            .unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 2, points).unwrap(),
            None,
        )
        .unwrap(),
    ));
    let ne = Extent2d::from_bounds(u - 1.0, 0.0, u + 1.0, 1.0).unwrap();
    let straight = |verts: &[(f64, f64)], ends| Chain {
        verts: verts
            .iter()
            .map(|&(x, y)| (Point2::new(x, y), 0.0))
            .collect(),
        ends: Some(ends),
        sag: 0.0,
        net: 0.0,
        d2: 0.0,
    };
    let run = straight(&[(u - 1.0, 0.0), (u + 1.0, 0.0)], [Open::Loose; 2]);
    let tent = straight(&[(u, 0.0), (u + h, h), (u + 2.0 * h, 0.0)], [Open::Rim; 2]);
    assert!(!point_of_run(&tent, &run, 1e-5));
    let fs = Surface::Plane(Plane::new(Frame::WORLD));
    let fe = Extent2d::from_bounds(-2.0, 0.5 * h, 2.0, 2.0).unwrap();
    for nside in [0, 1] {
        let o = Out {
            nside,
            ..out(&ns, &ne, &fs, &fe)
        };
        let kept = runs(
            &o,
            &tent,
            None,
            &mut Vec::new(),
            &mut BTreeMap::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let [part] = &kept[..] else {
            panic!("{nside}: {} runs", kept.len());
        };
        assert!(
            part.0.iter().any(|v| v.p.y.to_bits() == h.to_bits()),
            "{nside}"
        );
    }
    // Its first end alone, the same bits over, is a point of the run.
    let point = straight(&[(u, 0.0), (u, 0.0)], [Open::Rim; 2]);
    assert!(point_of_run(&point, &run, 1e-5));
}

/// A point chain left to a rim run that no branch holds (row PF7189): a touch where the field
/// side holds its place, or its edge is within the chain's reach of it; nothing where the chain
/// is proved past the edge; refused where the place is on the face and off the surface.
#[test]
fn a_point_no_branch_holds_stands_or_is_proved_off_the_face() {
    // the plane y = 0, its uv along x and z
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let ns = Surface::Plane(Plane::new(up.unwrap()));
    let ne = Extent2d::from_bounds(-2.0, 0.0, 2.0, 2.0).unwrap();
    let fs = Surface::Plane(Plane::new(Frame::WORLD));
    let at = |from: f64, z: f64, reach: f64, nside: usize| {
        let fe = Extent2d::from_bounds(-2.0, from, 2.0, 2.0).unwrap();
        let o = Out {
            nside,
            ..out(&ns, &ne, &fs, &fe)
        };
        let mut traced = super::Traced::default();
        stand_again(
            &o,
            &mut traced,
            &[],
            &[(Point2::new(1.0, z), reach)],
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .map(|()| traced.touches)
    };
    for nside in [0, 1] {
        for (from, reach) in [(-1.0, 0.0), (0.0, 0.0), (5e-7, 1e-6)] {
            let found = at(from, 0.0, reach, nside).unwrap();
            let [t] = &found[..] else {
                panic!("{from:e} {nside}: {found:?}");
            };
            assert!((t.point - Point3::new(1.0, 0.0, 0.0)).length() <= 1e-12);
            assert_eq!(t.uv[nside], Point2::new(1.0, 0.0), "{from:e} {nside}");
        }
        for (from, reach) in [(5e-7, 1e-9), (2e-5, 1e-6)] {
            let found = at(from, 0.0, reach, nside).unwrap();
            assert!(found.is_empty(), "{from:e} {nside}: {found:?}");
        }
        assert!(matches!(
            at(-1.0, 2e-5, 1e-6, nside),
            Err(SsiError::Unresolved { .. })
        ));
    }
}

/// A run of the plane `z = 0`'s curve on `fs` through `vs`, its chain's sag `sag`, put through
/// [`super::bent_through`]; with the units of the budget it took.
fn bent(fs: &Surface, fe: &Extent2d, vs: &[Placed], sag: f64) -> (Vec<Placed>, u64) {
    let ns = Surface::Plane(Plane::new(Frame::WORLD));
    let e = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    let o = out(&ns, &e, fs, fe);
    let chain = Chain {
        verts: Vec::new(),
        ends: None,
        sag,
        net: f64::INFINITY,
        d2: 0.0,
    };
    let mut budget = Budget::unlimited();
    let (got, halves) =
        super::bent_through(&o, vs.to_vec(), false, &chain, &mut budget, &Stop::new()).unwrap();
    // the spans told apart: every one that is not a half joins two neighbours of the run
    let traced = |a: &Placed, b: &Placed| {
        vs.windows(2)
            .any(|w| matches!(w, [x, y] if x.p == a.p && y.p == b.p))
    };
    let spans: Vec<bool> = got.windows(2).map(|w| !traced(&w[0], &w[1])).collect();
    if got.len() == vs.len() {
        assert!(halves.is_empty());
    } else {
        assert_eq!(halves, spans);
    }
    (got, budget.used())
}

/// Row PF4051: a run whose vertices stand 40 degrees apart round a bend of radius `2e-5` is
/// given points of the curve there, each on both surfaces and its bound no less than its way
/// from the bend, until no chord is left where the run turns; the vertices it had stay. One
/// that turns by less than a degree takes no work.
#[test]
fn a_tight_bend_s_chords_are_halved_on_the_curve() {
    let r = 2e-5;
    let fs =
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap());
    let fe = Extent2d::from_bounds(0.0, -1.0, core::f64::consts::TAU * r, 1.0).unwrap();
    let run = |step: f64, n: u32| -> Vec<Placed> {
        (0..n)
            .map(|i| {
                let q = Point2::new((0.5 + step * f64::from(i)) * r, 0.0);
                let p = fs.point(q);
                Placed {
                    uv: Point2::new(p.x, p.y),
                    p,
                    q,
                    inside: true,
                    past: 0,
                    err: 0.0,
                    residual: 0.0,
                    apart: 0.0,
                }
            })
            .collect()
    };
    let vs = run(40_f64.to_radians(), 5);
    let (got, work) = bent(&fs, &fe, &vs, 1e-8);
    assert!(got.len() > vs.len(), "{} vertices", got.len());
    assert!(
        work <= 2 * vs.len() as u64 * super::BEND_ROUNDS as u64,
        "{work}"
    );
    let mut old = vs.iter().peekable();
    for v in &got {
        if old.next_if(|o| o.p == v.p).is_none() {
            // solved to rounding (row PF11281), and no farther from the field side than its
            // residual says
            let off = (scx_num::fmath::hypot(v.p.x, v.p.y) - r).abs();
            assert!(off <= 1e-15, "{off}");
            assert!(off <= v.residual + 1e-15, "{off} {v:?}");
            assert!(v.p.z == 0.0 && v.err > 0.0, "{v:?}");
        }
    }
    assert!(old.next().is_none());
    // a vertex known no nearer than its chord is long gives no turn to follow
    let mut wide = run(40_f64.to_radians(), 3);
    wide[2].err = 2.0 * r;
    let (kept, work) = bent(&fs, &fe, &wide, 1e-8);
    assert_eq!((kept.len(), work), (wide.len(), 0));
    let (same, work) = bent(&fs, &fe, &run(0.9_f64.to_radians(), 9), 1e-8);
    assert_eq!((same.len(), work), (9, 0));
}

/// Row PF11281: the run's least radius is paid for and stopped as its vertices are read, and a run
/// whose tight cubics are all too short to split is not measured.
#[test]
fn a_run_s_least_radius_pays_as_it_is_read() {
    let xs: Vec<f64> = (0..3000).map(|i| 1e-3 * f64::from(i)).collect();
    let vs = along_x(&xs, 0.0);
    let ask = |limit, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let got = super::least_radius(&vs, &mut budget, stop);
        (got, budget.used())
    };
    let (got, work) = ask(3, &Stop::new());
    assert!((got.unwrap() - 1e-4).abs() < 1e-15);
    assert_eq!(work, 3);
    for limit in 0..3 {
        assert!(matches!(
            ask(limit, &Stop::new()).0,
            Err(SsiError::Budget(_))
        ));
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(ask(9, &stop), (Err(SsiError::Stopped), 1)));
}

/// Row PF10356: a run that touches the side of its extent at a vertex, in a bend of `1.5e-4`,
/// keeps cubic spans there whatever its spacing either side: its slope across that side is zero,
/// and no control point falls past it by a rounding. The side stands on the vertex or a rounding
/// beyond it.
#[test]
fn a_run_that_touches_its_extent_s_side_keeps_its_cubics() {
    let r = 1.5e-4;
    let fs =
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap());
    let ns = Surface::Plane(Plane::new(Frame::WORLD));
    let turn = core::f64::consts::TAU;
    let fe = Extent2d::from_bounds(0.0, -1.0, turn * r, 1.0).unwrap();
    let limit = |_: f64| 1e-6;
    for beyond in [0.0, 1e-20] {
        for k in 0..40 {
            let [before, after] = [0.035, 0.012 + 0.001 * f64::from(k)];
            let vs: Vec<Placed> = (-3..=3)
                .map(|i| {
                    let step = if i < 0 { before } else { after };
                    let q = Point2::new((0.75 * turn + step * f64::from(i)) * r, 0.0);
                    let p = fs.point(q);
                    Placed {
                        uv: Point2::new(p.x, p.y),
                        p,
                        q,
                        inside: true,
                        past: 0,
                        err: 0.0,
                        residual: 0.0,
                        apart: 0.0,
                    }
                })
                .collect();
            let ne = Extent2d::from_bounds(-1.0, vs[3].p.y - beyond, 1.0, 1.0).unwrap();
            let c = super::Cubic::new(&out(&ns, &ne, &fs, &fe), &vs, false, &limit);
            let cubic: Vec<bool> = c.spans.iter().map(|s| s.cubic).collect();
            assert_eq!(cubic, [true; 6], "{beyond:e} {after}");
        }
    }
}

/// The control beside it (review 1365P): a straight run that passes through vertices `5e-7` apart
/// beside a side of its extent, on through every one, keeps its slope across that side, at home and
/// `2^30` off along the plane's normal, where that distance is under a coordinate's rounding.
#[test]
fn a_run_that_passes_beside_its_extent_s_side_keeps_its_slope() {
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for off in [0.0, f64::from(1_u32 << 30)] {
        let at = |x: f64, y: f64| Point3::new(x, y, off);
        let ns = Surface::Plane(Plane::new(
            Frame::new(at(0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        ));
        let vs: Vec<Placed> = (1..=3)
            .map(|k| {
                let uv = Point2::new(5e-7 * f64::from(k), 0.1 * f64::from(k));
                Placed {
                    uv,
                    p: at(uv.x, uv.y),
                    q: uv,
                    inside: true,
                    past: 0,
                    err: 0.0,
                    residual: 0.0,
                    apart: 0.0,
                }
            })
            .collect();
        assert_eq!(ns.point(vs[1].uv), vs[1].p);
        let c = super::Cubic::new(&out(&ns, &e, &ns, &e), &vs, false, &|_| 1e-6);
        assert!(c.spans.iter().all(|s| s.cubic), "{off}");
        for (k, p) in c.pn.iter().enumerate() {
            // the vertices and the thirds between them, the middle vertex implied
            let third = if k < 3 { k } else { k + 1 };
            let want = 5e-7 * (1.0 + third as f64 / 3.0);
            assert!((p[0] - want).abs() < 1e-15, "{off} {k}: {p:?}");
        }
    }
}

/// Only the side a run turns back from holds its slope, and only as far as its controls need:
/// a vertex nearer the side than both its neighbours, at the least and the greatest end, and the
/// same places passed on through.
#[test]
fn a_slope_is_held_only_where_the_run_turns_back() {
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let held = |x: [f64; 3], slope: f64| {
        let near = [(Point2::new(x[0], 0.4), 0.1), (Point2::new(x[2], 0.6), 0.1)];
        let v = super::along_side(&e, Point2::new(x[1], 0.5), near, Vec2::new(slope, 1.0));
        assert_eq!(v.y, 1.0);
        v.x
    };
    for s in [1e-3, -1e-3] {
        assert_eq!(held([1e-3, 0.0, 1e-3], s), 0.0);
        assert_eq!(held([0.75, 1.0, 0.75], s), 0.0);
        // room for the slope: left as it is
        assert_eq!(held([0.5, 0.25, 0.5], s), s);
        assert_eq!(held([0.0, 1e-9, 2e-9], s), s);
        assert_eq!(held([1.0, 1.0 - 1e-9, 1.0 - 2e-9], s), s);
    }
}

/// A vertex where the surface itself turns by a right angle is no bend: its spans are solved
/// once each and the run is left as it was (row PF4051).
#[test]
fn a_crease_s_vertex_is_left() {
    let wall = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(
            3,
            2,
            vec![
                [-0.5, 0.0, -0.5],
                [-0.5, 0.0, 0.5],
                [0.0, 0.0, -0.5],
                [0.0, 0.0, 0.5],
                [0.0, 0.5, -0.5],
                [0.0, 0.5, 0.5],
            ],
        )
        .unwrap(),
        None,
    )
    .unwrap();
    let fs = Surface::Nurbs(Arc::new(wall));
    let fe = Extent2d::from_bounds(0.0, 0.0, 2.0, 1.0).unwrap();
    let vs: Vec<Placed> = [0.9, 0.95, 1.0, 1.05, 1.1]
        .iter()
        .map(|&u| {
            let q = Point2::new(u, 0.5);
            let p = fs.point(q);
            Placed {
                uv: Point2::new(p.x, p.y),
                p,
                q,
                inside: true,
                past: 0,
                err: 0.0,
                residual: 0.0,
                apart: 0.0,
            }
        })
        .collect();
    let (got, work) = bent(&fs, &fe, &vs, 1e-8);
    assert_eq!(got.len(), vs.len());
    assert_eq!(work, 2);
}

/// Row PF4051: a pcurve's controls are rounded where they lie on the chart. The flat net
/// `(u - H, v, 0)` at `H = 2^39`, where `u` steps by `2^-13`, and a unit straight run along it:
/// the written pcurve, read off its stored controls, stands `3 / (32 * 8192)` from its curve a
/// quarter along, and the branch says no less. At `H = 0` it says next to nothing.
#[test]
fn a_chart_s_rounding_of_a_pcurve_s_controls_is_in_its_bound() {
    let y = Vec3::new(0.0, 1.0, 0.0);
    let wall = Frame::new(Point3::new(0.0, 0.0, 0.0), y, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let fs = Surface::Plane(Plane::new(wall));
    let fe = Extent2d::from_bounds(-1.0, -1.0, 2.0, 1.0).unwrap();
    for h in [0.0, 549_755_813_888.0] {
        let pts = vec![
            [0.0, -1.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let ku = KnotVector::new(1, vec![h, h, h + 1.0, h + 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(ku, kv, Net::new(2, 2, pts).unwrap(), None).unwrap();
        let ns = Surface::Nurbs(Arc::new(net));
        let ne = Extent2d::from_bounds(h, -1.0, h + 1.0, 1.0).unwrap();
        let o = out(&ns, &ne, &fs, &fe);
        let at = |x: f64| Placed {
            uv: Point2::new(h + x, 0.0),
            p: Point3::new(x, 0.0, 0.0),
            q: Point2::new(x, 0.0),
            inside: true,
            past: 0,
            err: 0.0,
            residual: 0.0,
            apart: 0.0,
        };
        assert_eq!(fs.point(at(1.0).q), at(1.0).p);
        let c = Chain {
            verts: Vec::new(),
            ends: Some([Open::Rim; 2]),
            sag: 0.0,
            net: f64::INFINITY,
            d2: 0.0,
        };
        let ends = [super::End::Rim(crate::general::Rim::A); 2];
        let run = (vec![at(0.0), at(1.0)], Vec::new());
        let claim = super::CurveBound::ToSurfaces;
        let got = super::branch((&o, o.fe), run, ends, false, &c, claim, &[None; 2]);
        let b = got.unwrap().unwrap();
        let (Curve2::Nurbs(pc), super::OnSurface::Within(said)) =
            (&b.pcurves[0], b.certificate.on_surface[0])
        else {
            panic!("a written pcurve and its bound")
        };
        // the cubic at a quarter from its controls less `h`, exact in these numbers
        let u: Vec<f64> = pc.points().iter().map(|p| p[0] - h).collect();
        let x: Vec<f64> = b.curve.points().iter().map(|p| p[0]).collect();
        let quarter = |c: &[f64]| (27.0 * c[0] + 27.0 * c[1] + 9.0 * c[2] + c[3]) / 64.0;
        assert_eq!((u.len(), x.len()), (4, 4));
        let off = (quarter(&u) - quarter(&x)).abs();
        assert!(said.mm() >= off - 1e-15, "h {h}: {said:?} against {off}");
        if h == 0.0 {
            assert!(said.mm() < 1e-13, "{said:?}");
        } else {
            assert!((off - 1.144_409_179_687_5e-5).abs() < 1e-12, "{off}");
            assert!(said.mm() < 1e-4, "{said:?}");
        }
    }
}

/// Row PF4051: a vertex a double knot implies is the mean of the inner controls beside it by the
/// spans' lengths, so the span's way from its chord counts it, on uneven spans too.
#[test]
fn a_vertex_a_double_knot_implies_is_in_the_span_s_bound() {
    let one = |c: [f64; 2], h: f64, before: Option<(f64, f64)>| {
        let before = before.map(|(p, by)| ([p], Ivl::from(by)));
        super::swerve_of([[0.0], [3.0]], c.map(|x| [x]), Ivl::from(h), [before, None])[0]
    };
    assert!(one([1.0, 2.0], 1.0, None) < 1e-15);
    // on the line: the vertex stands where it did
    assert!(one([1.0, 2.0], 1.0, Some((-1.0, 1.0))) < 1e-15);
    assert!(one([1.0, 2.0], 1.0, Some((-2.0, 2.0))) < 1e-15);
    // off it by a mean of 1 at length 3 and -2 at length 1: (3 * 1 + 1 * -2) / 4
    let off = one([1.0, 2.0], 1.0, Some((-2.0, 3.0)));
    // no less than that, and over it by the enclosure's own rounding: some ten steps on numbers
    // up to 7, each within two ulps
    assert!((0.25..0.25 + 1e-14).contains(&off), "{off}");
}

/// The field sides a seam is cut on, each with the parameter that goes round, its period, its other
/// extent, and a plane as a net that cuts it in a circle round that parameter: a cylinder's `u` and
/// a torus's `v`.
fn rounds() -> [(Surface, bool, f64, [f64; 2], Surface); 2] {
    let net = |f: Frame, e: f64| {
        let e = Extent2d::from_bounds(-e, -e, e, e).unwrap();
        Surface::Nurbs(Arc::new(
            Surface::Plane(Plane::new(f)).to_nurbs(&e).unwrap(),
        ))
    };
    let mm = Length::from_mm;
    let c = Cylinder::new(Frame::WORLD, mm(3.0), Sense::Forward).unwrap();
    let c = Surface::Cylinder(c);
    let t = Torus::new(Frame::WORLD, mm(10.0), mm(3.0), Sense::Forward).unwrap();
    let t = Surface::Torus(t);
    let side = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let (pc, pt) = (
        c.domain().u.period().unwrap(),
        t.domain().v.period().unwrap(),
    );
    [
        (c, true, pc, [-1.0, 1.0], net(Frame::WORLD, 20.0)),
        (t, false, pt, [-0.25, 0.25], net(side, 20.0)),
    ]
}

/// The extent `[lo, hi]` along the parameter that goes round, `other` along the other.
fn round_extent(along_u: bool, [lo, hi]: [f64; 2], other: [f64; 2]) -> Extent2d {
    let [a, b] = other;
    if along_u {
        Extent2d::from_bounds(lo, a, hi, b).unwrap()
    } else {
        Extent2d::from_bounds(a, lo, b, hi).unwrap()
    }
}

/// Row PF9743 (t2 1350A): on an extent wider than a turn, the two places of a seam cut are one point,
/// a period apart, whichever way the seam is crossed; both halves of the run fit a net of one turn,
/// read the other way round too. Of the extent's two edges, which are not one place there, the
/// second foot was 1.83 mm off. Feet that do not jump are not cut.
#[test]
fn a_seam_cut_on_an_extent_wider_than_a_turn_names_one_point_twice() {
    let stop = Stop::new();
    for (fs, along_u, p, other, ns) in rounds() {
        let ne = Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap();
        // In periods: the extent.
        for [lo, hi] in [
            [0.0, 1.0],
            [0.0, 1.1],
            [0.0, 1.000_001],
            [-0.1, 1.0],
            [-0.05, 1.05],
            [0.3, 1.4],
        ] {
            let fe = round_extent(along_u, [lo * p, hi * p], other);
            let mut o = out(&ns, &ne, &fs, &fe);
            o.feet = &fs;
            let periods = super::periods(&fs, &fe, o.bar);
            let mut budget = Budget::new(1 << 40);
            let mut at = |t: f64| {
                let q = if along_u {
                    Point2::new(t * p, 0.0)
                } else {
                    Point2::new(0.0, t * p)
                };
                let x = fs.point(q);
                let uv = if along_u {
                    Point2::new(x.x, x.y)
                } else {
                    ns.invert(x, None, Some(&ne), &mut Budget::new(1 << 40), &stop)
                        .unwrap()
                        .into_foot()
                        .at
                };
                o.place(uv, 0.0, &mut budget, &stop).unwrap()
            };
            let along = |v: &Placed| if along_u { v.q.x } else { v.q.y };
            // Once round in steps of a twentieth, both ways, with a step across the surface's seam
            // of its own a hundred thousandth each side.
            for sense in [1.0, -1.0] {
                let mut cuts = 0;
                let mut round: Vec<f64> = (-10..=10).map(|k| 0.05 * f64::from(k)).collect();
                round.splice(10..11, [-0.000_01, 0.000_01]);
                let near: Vec<Placed> = round.iter().map(|t| at(sense * t)).collect();
                let middle = [0.45, 0.5, 0.55].map(|t: f64| at(sense * t));
                assert!(super::seam_jumps(&o, &middle, periods, 1e-8).is_empty());
                for (k, w) in near.windows(2).enumerate() {
                    let [a, b] = w else { unreachable!() };
                    if super::seam_jumps(&o, w, periods, 1e-8).is_empty() {
                        continue;
                    }
                    cuts += 1;
                    let label = format!("{along_u} [{lo}, {hi}] {sense} {k}");
                    let (end, start, kind, turn) =
                        super::seam_cut(&o, a, b, periods, 1e-8).expect(&label);
                    assert_eq!(kind, super::NodeKind::Seam);
                    assert_eq!(turn.is_some(), hi - lo > 1.000_000_1, "{label}");
                    let step = (along(&end) - along(&start)).abs();
                    assert!(
                        (step - p).abs() <= 4.0 * f64::EPSILON * p,
                        "{label}: {step}"
                    );
                    // Off the chord's point by no more than the chord's own sag.
                    let sag = (b.p - a.p).length_squared() / 24.0 + 1e-12;
                    for v in [end, start] {
                        let off = (fs.point(v.q) - end.p).length();
                        assert!(fe.contains_point(v.q, 0.0) && off <= sag, "{label}: {off}");
                    }
                    let seam = super::Cut::Seam(0, turn);
                    for (run, ends) in [
                        ([*a, end], [super::Cut::RimField, seam]),
                        ([start, *b], [seam, super::Cut::RimField]),
                    ] {
                        let over = super::run_extent(&fe, &run, ends).expect(&label);
                        assert!(fs.to_nurbs(&over).is_ok(), "{label}: {over:?}");
                        let back = super::run_extent(&fe, &[run[1], run[0]], [ends[1], ends[0]]);
                        assert_eq!(back.unwrap(), over, "{label}");
                    }
                }
                assert_eq!(cuts, 1, "{along_u} [{lo}, {hi}] {sense}");
            }
        }
    }
}

/// Row PF9743 (t2 1352O): the stored width counts to its last step. On an extent of a turn, or a step
/// or two over or under it, near the seam and `2^34` turns out, both ways round and on both axes, a
/// cut either names two places whose points are as near as its own bounds say, or is refused; never
/// silently two points. At `2^34` turns a step was 6.5e-5 mm on the torus, with a residual of
/// 3.9e-16.
#[test]
fn a_seam_cut_counts_an_extent_s_last_steps() {
    let stop = Stop::new();
    let far = 17_179_869_184.0_f64;
    // The cylinder also with a period of 16, whose places far out are stored exactly.
    let [c, torus] = rounds();
    let sixteen = Cylinder::new(
        Frame::WORLD,
        Length::from_mm(8.0 / core::f64::consts::PI),
        Sense::Forward,
    )
    .unwrap();
    let even = (Surface::Cylinder(sixteen), true, 16.0, c.3, c.4.clone());
    assert_eq!(even.0.domain().u.period(), Some(16.0));
    // The torus also where the other parameter's extent is wider than a turn, which has no net.
    let mut wide = torus.clone();
    wide.3 = [-0.25, 0.9];
    for (fs, along_u, p, other, ns) in [c, even, torus, wide] {
        let ne = Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap();
        for lo in [0.0, 0.3 * p, -0.3 * p, far * p, -far * p] {
            let turn = lo + p;
            let (under, over) = (turn.next_down(), turn.next_up());
            for (steps, hi) in [
                (-2, under.next_down()),
                (-1, under),
                (0, turn),
                (1, over),
                (2, over.next_up()),
            ] {
                let fe = round_extent(along_u, [lo, hi], other);
                let mut o = out(&ns, &ne, &fs, &fe);
                o.feet = &fs;
                let periods = super::periods(&fs, &fe, o.bar);
                let mut budget = Budget::new(1 << 40);
                // The extent's low edge, and the surface's own seam where that is inside.
                let mut seams = vec![lo / p];
                if lo.abs() < p {
                    seams.push(0.0);
                }
                let along = |v: &Placed| if along_u { v.q.x } else { v.q.y };
                for seam in seams {
                    let mut at = |t: f64| {
                        let t = (seam - seam.round() + t) * p;
                        let q = if along_u {
                            Point2::new(t, 0.0)
                        } else {
                            Point2::new(0.0, t)
                        };
                        let x = fs.point(q);
                        let uv = if along_u {
                            Point2::new(x.x, x.y)
                        } else {
                            ns.invert(x, None, Some(&ne), &mut Budget::new(1 << 40), &stop)
                                .unwrap()
                                .into_foot()
                                .at
                        };
                        o.place(uv, 0.0, &mut budget, &stop).unwrap()
                    };
                    let by = 1.0 / 65_536.0;
                    let (below, above) = (at(-by), at(by));
                    for w in [[below, above], [above, below]] {
                        let label = format!("{along_u} {lo} {steps} {seam}");
                        let [a, b] = w;
                        assert!(a.inside && b.inside, "{label}");
                        if super::seam_jumps(&o, &w, periods, 1e-8).is_empty() {
                            // the seam inside, on feet that keep to one copy
                            assert!(seam == 0.0 && lo != 0.0, "{label}");
                            continue;
                        }
                        let got = super::seam_cut(&o, &a, &b, periods, 1e-8);
                        // Far out a step short of a turn is a gap over the bar, and where the
                        // period (6 pi) is no stored number every pair there is.
                        let short = lo.abs() > p && (steps < 0 || p.fract() != 0.0);
                        assert_eq!(got.is_err(), short, "{label}: {got:?}");
                        let Ok((end, start, _, turn)) = got else {
                            continue;
                        };
                        let off = (fs.point(end.q) - fs.point(start.q)).length();
                        let said = end.residual.min(start.residual);
                        assert!(off <= said + 1e-14, "{label}: {off} of {said}");
                        assert!(said < 1e-12, "{label}: {said}");
                        // No less than the way between the places, by hand: a cylinder's
                        // parameter is its arc, a torus's tube is 6 pi round.
                        let speed = if along_u { 1.0 } else { p * 18.849 };
                        let by = super::over_a_turn(
                            along(&end).min(along(&start)),
                            along(&end).max(along(&start)),
                            p,
                        );
                        assert!(said >= by.abs() * speed, "{label}: {said} for {by}");
                        let seam = super::Cut::Seam(0, turn);
                        for (run, ends) in [
                            ([a, end], [super::Cut::RimField, seam]),
                            ([start, b], [seam, super::Cut::RimField]),
                        ] {
                            let over = super::run_extent(&fe, &run, ends).expect(&label);
                            // a net goes round once at most, the other way too
                            let once = along_u || other[1] - other[0] <= 1.0;
                            assert_eq!(fs.to_nurbs(&over).is_ok(), once, "{label}: {over:?}");
                        }
                    }
                }
            }
        }
    }
}

/// Row PF9743 (t2 1354M): a chord over both seams of a torus is one cut only where it crosses them
/// at one place. On an extent of just a turn each way, one that crosses `v`'s seam away from `u`'s
/// had its second foot held back at the edge: two points 1.6e-5 mm apart, both said to be within
/// 1.8e-15. It is refused, whichever seam comes first and either way along. Through the seams'
/// crossing it is one cut, and one a hair off that says how far.
#[test]
fn a_chord_over_both_seams_is_cut_only_where_they_cross() {
    let stop = Stop::new();
    let [_, (fs, ..)] = rounds();
    let fe = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ne = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    let d = 1.0 / 1_048_576.0;
    // The feet either side: where the chord meets `u`'s seam `v` is off its own by about `off`.
    for (from, to, off) in [
        ([1.0 - d, 1.0 - 3.0 * d], [d, d], d),
        ([1.0 - d, 1.0 - d], [d, 3.0 * d], d),
        ([1.0 - d, 1.0 - d], [d, d], 0.0),
        ([1.0 - d, 1.0 - d * (1.0 + 1e-6)], [d, d], 5e-7 * d),
        // the other corner
        ([1.0 - d, d], [d, 1.0 - d], 0.0),
        ([1.0 - d, 3.0 * d], [d, 1.0 - d], d),
    ] {
        let [a, b] = [from, to].map(|[u, v]| fs.point(Point2::new(u, v)));
        let way = b - a;
        let frame = Frame::new(a, way.cross(Vec3::X), way).unwrap();
        let ns = Surface::Nurbs(Arc::new(
            Surface::Plane(Plane::new(frame)).to_nurbs(&ne).unwrap(),
        ));
        let mut o = out(&ns, &ne, &fs, &fe);
        o.feet = &fs;
        let periods = super::periods(&fs, &fe, o.bar);
        let mut budget = Budget::new(1 << 40);
        let mut at = |x: f64| {
            o.place(Point2::new(x, 0.0), 0.0, &mut budget, &stop)
                .unwrap()
        };
        let (a, b) = (at(0.0), at(way.length()));
        assert!(a.inside && b.inside);
        for w in [[a, b], [b, a]] {
            let label = format!("{from:?} {to:?} from {:?}", w[0].q);
            assert_eq!(super::seam_jumps(&o, &w, periods, 1e-8), [0], "{label}");
            let got = super::seam_cut(&o, &w[0], &w[1], periods, 1e-8);
            if off == d {
                // by how far apart they are: 1.6e-5 or more, over the bar
                let Err(SsiError::Unresolved { size, .. }) = got else {
                    panic!("{label}: {got:?}")
                };
                assert!((1.6e-5..1e-3).contains(&size.mm()), "{label}: {size:?}");
                continue;
            }
            let (end, start, kind, turn) = got.expect(&label);
            assert_eq!((kind, turn), (super::NodeKind::Seam, None), "{label}");
            let apart = (fs.point(end.q) - fs.point(start.q)).length();
            let said = end.residual.min(start.residual);
            // 6 pi round the tube, `off` of it
            assert!(said >= 18.849 * off && said >= apart, "{label}: {said}");
            assert!(said < 1e-9, "{label}: {said}");
            assert!((end.p - fs.point(end.q)).length() <= 1e-9, "{label}");
        }
    }
}

/// The width less the period keeps what its subtractions round away, and one end stored as the
/// other a period on is one turn.
#[test]
fn an_extent_is_past_a_turn_by_its_stored_ends() {
    let far = 17_179_869_184.0_f64;
    let past = super::past_a_turn;
    let step = 1.0 / 262_144.0;
    assert_eq!(super::over_a_turn(far, far + 1.0, 1.0), 0.0);
    assert_eq!(super::over_a_turn(far, (far + 1.0).next_up(), 1.0), step);
    assert_eq!(super::over_a_turn(far, (far + 1.0).next_down(), 1.0), -step);
    // 1 + 2^-60 is stored as 1: a turn, short of one by 2^-60, which a plain subtraction loses
    let tiny = f64::EPSILON / 256.0;
    assert_eq!(super::over_a_turn(tiny, 1.0, 1.0), -tiny);
    assert_eq!(super::over_a_turn(-tiny, 1.0, 1.0), tiny);
    for [lo, hi] in [[far, far + 1.0], [tiny, 1.0], [-tiny, 1.0], [0.3, 1.3]] {
        assert!(!past(lo, hi, 1.0), "[{lo}, {hi}]");
        assert!(past(lo, hi.next_up(), 1.0) && !past(lo, hi.next_down(), 1.0));
    }
}

/// A turn is cut only where the feet cross it: upwards from its high end to its low one, downwards
/// the other way. Feet that change their copy of a place inside the extent, against the way they go
/// or away from every edge, cross none, nor do feet two periods apart.
#[test]
fn a_turn_is_cut_where_the_feet_cross_it_and_nowhere_else() {
    let cut = |e: [f64; 2], x: [f64; 2], turns: f64| super::turn_cut(e, [0.0, 1.0], x, turns);
    let wide = [0.0, 1.25];
    assert_eq!(cut(wide, [0.875, 1.125], -1.0), Some([0.0, 1.0]));
    assert_eq!(cut(wide, [0.125, -0.125], 1.0), Some([0.0, 1.0]));
    // The edges' own turns, where the surface's seam is not on the chord.
    assert_eq!(cut(wide, [1.125, 1.375], -1.0), Some([0.25, 1.25]));
    assert_eq!(cut([0.5, 1.75], [0.625, 0.375], 1.0), Some([0.5, 1.5]));
    assert_eq!(cut([0.5, 1.75], [1.375, 1.625], -1.0), Some([0.5, 1.5]));
    // A small overhang: both edges on the chord, and the seam is taken.
    assert_eq!(
        cut([0.0, 1.0 + 1e-6], [0.999, 1.001], -1.0),
        Some([0.0, 1.0])
    );
    // Against the way they go, between the edges, two periods at once.
    assert_eq!(cut(wide, [1.125, 0.875], -1.0), None);
    assert_eq!(cut(wide, [1.0625, 1.125], -1.0), None);
    assert_eq!(cut([0.0, 2.5], [1.875, 2.125], -2.0), None);
}

/// Only a seam's cut over a turn narrows a run's extent, and only along its own parameter: a run
/// that ends on the extent's limit at a rim, at a crossing, at a pole or at a seam of the other
/// parameter is read over the whole extent there. A run that does not fit the turn is refused, and
/// one whose ends name two turns.
#[test]
fn an_end_on_the_limit_that_no_seam_cut_narrows_nothing() {
    use super::Cut;
    let fe = Extent2d::from_bounds(0.0, 0.0, 1.25, 1.25).unwrap();
    let at = |u: f64, v: f64| Placed {
        uv: Point2::new(u, v),
        p: Point3::new(u, v, 0.0),
        q: Point2::new(u, v),
        inside: true,
        past: 0,
        err: 0.0,
        residual: 0.0,
        apart: 0.0,
    };
    let turn = |along_u: bool, lo: f64| super::Turn {
        along_u,
        lo,
        hi: lo + 1.0,
    };
    let run = [at(0.0, 0.0), at(0.5, 0.5), at(1.0, 1.0)];
    for end in [Cut::RimNet, Cut::RimField, Cut::Node(0), Cut::Seam(0, None)] {
        assert_eq!(super::run_extent(&fe, &run, [end; 2]).unwrap(), fe);
    }
    let (u, v) = (
        Cut::Seam(0, Some(turn(true, 0.0))),
        Cut::Seam(1, Some(turn(false, 0.0))),
    );
    let bounds = |x: f64, y: f64| Extent2d::from_bounds(0.0, 0.0, x, y).unwrap();
    for (cuts, want) in [
        ([Cut::Node(2), u], bounds(1.0, 1.25)),
        ([v, Cut::Node(2)], bounds(1.25, 1.0)),
        ([u, v], bounds(1.0, 1.0)),
        ([u, u], bounds(1.0, 1.25)),
    ] {
        assert_eq!(super::run_extent(&fe, &run, cuts).unwrap(), want);
        let [a, b] = cuts;
        assert_eq!(super::run_extent(&fe, &run, [b, a]).unwrap(), want);
    }
    let past = [at(0.0, 0.0), at(1.125, 0.5)];
    assert!(super::run_extent(&fe, &past, [u, Cut::RimField]).is_err());
    let other = Cut::Seam(1, Some(turn(true, 0.25)));
    assert!(super::run_extent(&fe, &run[1..], [u, other]).is_err());
}

#[test]
fn a_unique_field_needs_no_ranking_and_two_fields_keep_their_order() {
    let (net, ne, plane, pe) = sides();
    let cylinder = Surface::Cylinder(
        Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap(),
    );
    let cut = Extent2d::from_bounds(0.25, -0.5, 1.5, 0.75).unwrap();
    // With two analytic forms the plane costs 1*(2+1) and the
    // cylinder 2*(1+1). The trimmed net itself has no analytic form.
    for (other, extent) in [(&net, &ne), (&net, &cut), (&cylinder, &cut)] {
        for (pair, boxes, expected) in [
            ([&plane, other], [&pe, extent], 0),
            ([other, &plane], [extent, &pe], 1),
        ] {
            let (side, form) = super::field_side(pair, boxes, 1e-5).unwrap();
            assert_eq!(side, expected);
            assert_eq!(form.degree(), 1);
        }
    }
}
