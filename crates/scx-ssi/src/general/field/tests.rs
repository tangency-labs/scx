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
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::{Cylinder, Plane, Surface};

use scx_curve::INNER_POLE_ZONE;
use scx_num::vector3d::Point3;

use super::{
    Chain, Open, Out, Placed, collapse_pole_spans, floor_answered, placed_skipping, runs, runs_from,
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
        ne,
        fe,
        // a plane field side has no sector
        sector: None,
        nside: 0,
        bar: 1e-6,
        floor: 1e-9,
        rule: super::Rule::CERTIFIED,
        margined: std::sync::OnceLock::new(),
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
