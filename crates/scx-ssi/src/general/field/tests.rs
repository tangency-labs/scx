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
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Plane, Sphere, Surface, Torus};

use scx_curve::INNER_POLE_ZONE;
use scx_num::vector3d::{Point3, Vec3};

use super::{
    Chain, Claim, Near, Open, Out, Placed, SsiError, Touch, along_convex, clear_by,
    collapse_pole_spans, face_gap, face_hull, feet_on, floor_answered, left_by_valleys,
    nearest_cross, off_traced_poles, placed_skipping, runs, runs_from, standing, touches,
};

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
    use scx_nurbs::{KnotVector, NurbsCurve};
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
                crossed: 0,
                owes: false,
            });
        }
        let end = vs[4].p;
        let ends = [super::End::Rim(crate::general::Rim::A); 2];
        let got = super::branch(&o, vs, ends, false, &c, claim, &nodes);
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
        let (end, start, kind) = super::seam_cut(&o, &a, &b, [Some(1.0), Some(1.0)], 1e-2).unwrap();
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
