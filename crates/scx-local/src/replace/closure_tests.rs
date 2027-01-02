// Written for solidcorex. Apache-2.0.
//! [`closure`], [`across_closure`], [`run_holding`] and [`restarted`] on a curve closed on a
//! point with no period: a unit square traced as one degree-1 NURBS, closed at the origin
//! (t = 0 and t = 4).

use super::*;
use scx_brep::op::PlainCx;
use scx_num::error::ErrorKind;
use scx_nurbs::KnotVector;

const TOL: f64 = 1e-9;

/// [`restart_at_vertex`] with no limit on its work.
fn again_at(c: &Curve, t: f64, vertex: Point3, zone: f64) -> Option<Curve> {
    restart_at_vertex(c, t, vertex, zone, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// [`one_visit::comes_by_once`] with no limit on its work.
fn comes_by_once(n: &NurbsCurve<3>, point: Point3, near: f64) -> bool {
    one_visit::comes_by_once(n, point, near, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// A square traced from the origin, one unit of parameter a side, ending at `last`.
fn traced(last: [f64; 3]) -> Curve {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        last,
    ];
    Curve::Nurbs(Arc::new(NurbsCurve::new(kv, pts, None).unwrap()))
}

/// The square (0,0) (1,0) (1,1) (0,1) (0,0), closed at the origin.
fn square() -> Curve {
    traced([0.0, 0.0, 0.0])
}

/// The same square open: its last side stops short of the origin.
fn open_square() -> Curve {
    traced([0.0, 0.5, 0.0])
}

#[test]
fn a_curve_closed_on_a_point_has_a_closure_and_an_open_one_none() {
    let d = closure(&square(), TOL).unwrap();
    assert_eq!((d.min(), d.max()), (0.0, 4.0));
    assert!(closure(&open_square(), TOL).is_none());
}

/// A run from (1,1) on to the origin, whose foot there came back at 0, ends at the domain's
/// high end rather than not at all (the torii fillet's spoke, PF1198); one starting there,
/// whose foot came back at 4, starts at the low end.
#[test]
fn a_run_ending_at_the_closure_ends_at_the_high_end() {
    assert_eq!(across_closure(&square(), 2.0, 0.0, TOL), (2.0, 4.0));
    assert_eq!(across_closure(&square(), 4.0, 2.0, TOL), (0.0, 2.0));
}

/// A run that already comes after its start, or one on a curve that does not close, is kept.
#[test]
fn a_run_in_order_or_on_an_open_curve_is_kept() {
    assert_eq!(across_closure(&square(), 1.0, 3.0, TOL), (1.0, 3.0));
    assert_eq!(across_closure(&open_square(), 2.0, 0.0, TOL), (2.0, 0.0));
}

/// The run between the origin and (0,1) that holds (0,0.5) is the last side, [3, 4], not the
/// three sides [0, 3] that the feet 0 and 3 span; the one holding (1,0.5) is [0, 3].
#[test]
fn the_run_holding_a_middle_point_takes_the_closure_at_its_other_end() {
    assert_eq!(run_holding(&square(), 0.0, 3.0, 3.5, TOL), (3.0, 4.0));
    assert_eq!(run_holding(&square(), 3.0, 4.0, 0.5, TOL), (0.0, 3.0));
    assert_eq!(run_holding(&square(), 0.0, 3.0, 1.5, TOL), (0.0, 3.0));
    assert_eq!(run_holding(&open_square(), 0.0, 3.0, 3.5, TOL), (0.0, 3.0));
}

#[test]
fn the_run_holding_a_middle_point_on_a_circle_goes_on_past_its_period() {
    // fillet_each_torii_fillet's run-on rim: one end's foot lands at the period's start (0
    // for 2 pi), the other at 5.06, the middle between 5.06 and 2 pi.
    let frame = Frame::new(
        Point3::new(12.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(-1.0, 0.0, 0.0),
    )
    .unwrap();
    let c = Curve::Circle(Circle::new(frame, Length::from_mm(5.83), Sense::Reversed).unwrap());
    let tau = core::f64::consts::TAU;
    assert_eq!(run_holding(&c, 0.0, 5.06, 5.67, TOL), (5.06, tau));
    assert_eq!(run_holding(&c, 5.06, 0.0, 5.67, TOL), (5.06, tau));
    assert_eq!(run_holding(&c, 1.0, 5.06, 0.5, TOL), (5.06 - tau, 1.0));
    assert_eq!(run_holding(&c, 1.0, 5.06, 3.0, TOL), (1.0, 5.06));
}

/// The square started again at (1,0.5), t = 1.5: its domain is [1.5, 5.5], a parameter after
/// 1.5 names the same point as before and one before it the point a period (4) on, so the
/// run from (0,0.5) round the origin to (1,0.5)'s far side, [3.5, 4.5], is one interval
/// (the pin's `restarted_curves`, row PF4887).
#[test]
fn a_closed_curve_started_again_keeps_its_points_a_period_on() {
    let c = square();
    let again = restarted(&c, 1.5, TOL).unwrap();
    let ParamDomain::Bounded(d) = again.domain() else {
        panic!("a bounded domain");
    };
    assert_eq!((d.min(), d.max()), (1.5, 5.5));
    for t in [1.5, 2.0, 2.5, 3.0, 3.5, 4.0] {
        assert!(again.point(t).distance(c.point(t)) <= 1e-15, "t {t}");
    }
    for t in [0.0, 0.5, 1.0, 1.5] {
        assert!(again.point(t + 4.0).distance(c.point(t)) <= 1e-15, "t {t}");
    }
}

/// A start at the domain's ends or past them, or a curve that is no NURBS, is not started
/// again.
#[test]
fn a_start_outside_the_domain_or_another_curve_is_not_restarted() {
    let c = square();
    assert!(restarted(&c, 0.0, TOL).is_none());
    assert!(restarted(&c, 4.0, TOL).is_none());
    assert!(restarted(&c, 5.0, TOL).is_none());
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    assert!(restarted(&line, 0.5, TOL).is_none());
}

/// Two pieces of the square cut at (1,0) and (0,1), and a third piece apart from them: the
/// first two go on in each other at both their ends, the third does not (the pin's
/// `goes_on_at_both_ends`, row PF4887); a section of one piece goes on nowhere.
#[test]
fn a_piece_goes_on_at_both_ends_where_others_start_there() {
    let piece = |pts: Vec<[f64; 3]>| {
        let n = pts.len();
        let mut knots = vec![0.0];
        knots.extend((0..n).map(|i| i as f64));
        knots.push((n - 1) as f64);
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(1, knots).unwrap(), pts, None).unwrap(),
        ))
    };
    let a = piece(vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]);
    let b = piece(vec![[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let c = piece(vec![[5.0, 0.0, 0.0], [6.0, 0.0, 0.0]]);
    let all: Vec<IntersectionCurve> = [&a, &b, &c]
        .into_iter()
        .map(|k| {
            let ParamDomain::Bounded(span) = k.domain() else {
                panic!("a bounded piece");
            };
            IntersectionCurve::new(k.clone(), span, analytic::Contact::Transversal)
        })
        .collect();
    assert!(goes_on_at_both_ends(&all, &a, TOL));
    assert!(goes_on_at_both_ends(&all, &b, TOL));
    assert!(!goes_on_at_both_ends(&all, &c, TOL));
    assert!(!goes_on_at_both_ends(&all[..1], &a, TOL));
}

/// An old edge from (0.25,0) back through the origin and up to (0,0.5), across the square's
/// closure: the square's own run from (0.25,0) on to (0,0.5), [0.25, 3.5], holds both ends
/// but leaves the one and reaches the other against the edge, and in its middle does not run
/// against it: it is the other arc (the pin's `runs_the_other_arc`, row PF4887). Where the
/// old edge ran round by (1,0) and (1,1) itself, the run is its own arc.
#[test]
fn a_run_leaving_and_reaching_its_ends_against_the_old_edge_is_the_other_arc() {
    let c = square();
    let corner = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let across = Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            corner,
            vec![[0.25, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.5, 0.0]],
            None,
        )
        .unwrap(),
    ));
    let two = Extent1d::new(0.0, 2.0).unwrap();
    assert!(runs_the_other_arc(&c, [0.25, 3.5], &across, &two));
    let round = Extent1d::new(0.25, 3.5).unwrap();
    assert!(!runs_the_other_arc(&c, [0.25, 3.5], &c, &round));
}

#[test]
fn restarting_a_closed_edge_keeps_its_vertex_and_rejects_an_open_trace() {
    let c = square();
    let vertex = c.point(1.0);
    for t in [1.0 - TOL / 4.0, 1.0, 1.0 + TOL / 4.0] {
        let again = again_at(&c, t, vertex, TOL).unwrap();
        let ParamDomain::Bounded(d) = again.domain() else {
            panic!("a bounded domain");
        };
        assert_eq!((d.min(), d.max()), (1.0, 5.0));
        assert_eq!(again.point(d.min()), vertex);
        assert_eq!(again.point(d.max()), vertex);
        assert_eq!(again.point(1.5), c.point(1.5));
        assert_eq!(again.point(4.5), c.point(0.5));
    }
    let away = c.point(1.5);
    assert!(again_at(&c, 1.5, away, TOL).is_some());
    assert!(again_at(&c, 1.5, vertex, TOL).is_none());
    assert!(again_at(&open_square(), 1.5, away, TOL).is_none());
    let short = traced([0.0, TOL / 4.0, 0.0]);
    assert!(again_at(&short, 1.5, away, TOL).is_none());
}

/// A trace that comes back to within a hair of its own start has two places at the vertex.
/// Neither is taken, from whichever of them the foot came, and also where one is the closure.
#[test]
fn a_trace_that_passes_the_vertex_twice_is_not_restarted() {
    // two unit squares joined at a corner, the second pass `gap` off the first
    let pinched = |gap: f64| {
        let kv = KnotVector::new(
            1,
            (0..=8)
                .flat_map(|k| vec![f64::from(k); if k == 0 || k == 8 { 2 } else { 1 }])
                .collect(),
        )
        .unwrap();
        let pts = vec![
            [-1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [1.0, -gap, 0.0],
            [gap, -gap, 0.0],
            [gap, -1.0, 0.0],
            [-1.0, -1.0, 0.0],
            [-1.0, 0.0, 0.0],
        ];
        Curve::Nurbs(Arc::new(NurbsCurve::new(kv, pts, None).unwrap()))
    };
    for (gap, once) in [
        (0.0, false),
        (TOL / 2.0, false),
        (TOL, false),
        (4.0 * TOL, true),
    ] {
        let c = pinched(gap);
        for t in [1.0, 5.0] {
            let again = again_at(&c, t, c.point(t), TOL);
            assert_eq!(again.is_some(), once, "gap {gap}, from {t}");
        }
        // away from the pinch the start is sure, and a run across the closure is one run
        assert!(again_at(&c, 2.5, c.point(2.5), TOL).is_some());
        let Curve::Nurbs(n) = &c else {
            panic!("a net");
        };
        assert!(comes_by_once(n, c.point(0.0), 2.0 * TOL));
    }
}

/// A rational trace cut inside a span, at a double knot and beside it stays the same curve:
/// each point as before to rounding, its weights matched where the two pieces join.
#[test]
fn a_restarted_rational_trace_stays_where_it_was() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let kv = KnotVector::new(2, vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.]).unwrap();
    let at = |x: f64, y: f64| [5e3 + x, y, 0.];
    let pts = vec![
        at(1., 0.),
        at(1., 1.),
        at(0., 1.),
        at(-1., 1.),
        at(-1., 0.),
        at(-1., -1.),
        at(0., -1.),
        at(1., -1.),
        at(1., 0.),
    ];
    // the last quarter's weights three times the first's: the same circle, joined unevenly
    let w = vec![1., h, 1., h, 1., h, 1., 3. * h, 9.];
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(kv, pts, Some(w)).unwrap()));
    let zone = 1e-6;
    for t in [0.3, 1.0, 1.0 - 1e-9, 1.0 + 1e-9, 2.0, 3.7] {
        let again = again_at(&c, t, c.point(t), zone).unwrap();
        let ParamDomain::Bounded(d) = again.domain() else {
            panic!("a bounded domain");
        };
        let start = d.min();
        assert!((start - t).abs() <= 2e-9);
        for i in 0..=400 {
            let u = start + f64::from(i) * 0.01;
            let old = if u > 4.0 { u - 4.0 } else { u };
            let off = again.point(u.min(start + 4.0)).distance(c.point(old));
            assert!(off < 1e-11, "{t} {u}: {off}");
        }
    }
}

/// A closed degree-1 trace through `pts` in the plane, a knot a unit apart from `from` on, its
/// weights all 1.
fn polygon(from: f64, pts: &[[f64; 2]]) -> Curve {
    let last = pts.len() - 1;
    let knots = (0..=last)
        .flat_map(|k| vec![from + k as f64; if k == 0 || k == last { 2 } else { 1 }])
        .collect();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(1, knots).unwrap(),
            pts.iter().map(|&[x, y]| [x, y, 0.0]).collect(),
            Some(vec![1.0; pts.len()]),
        )
        .unwrap(),
    ))
}

/// The parameters the traces below start from: 0, and 2^52, from where on no double lies between
/// one knot and the next.
const FROM: [f64; 2] = [0.0, 4_503_599_627_370_496.0];

/// A trace that leaves the vertex by 2.47 zones and comes back to half a zone from it passes it
/// twice, however short the way out (the box of the way out is 1.75 zones wide).
#[test]
fn a_short_way_out_and_back_is_a_second_pass() {
    for z in [1e-9, 1e-5] {
        for from in FROM {
            let c = polygon(
                from,
                &[
                    [-1.0, -1.0],
                    [-1.0, 0.0],
                    [0.0, 0.0],
                    [1.75 * z, 1.75 * z],
                    [0.5 * z, 0.0],
                    [1.0, 0.0],
                    [1.0, -1.0],
                    [0.0, -1.0],
                    [-1.0, -1.0],
                ],
            );
            for t in [from + 2.0, from + 4.0] {
                assert!(again_at(&c, t, Point3::ORIGIN, z).is_none(), "{z} {t}");
            }
        }
    }
}

/// A trace that goes a millimetre out and comes back beside the vertex passes it twice, also
/// where the knots leave no double on the way.
#[test]
fn a_way_out_with_no_double_on_it_is_a_second_pass() {
    for z in [1e-9, 1e-5] {
        for from in FROM {
            let c = polygon(
                from,
                &[
                    [-1.0, -1.0],
                    [0.0, 0.0],
                    [0.0, 1.0],
                    [0.5 * z, 0.0],
                    [-1.0, -1.0],
                ],
            );
            for t in [from + 1.0, from + 3.0] {
                assert!(again_at(&c, t, Point3::ORIGIN, z).is_none(), "{z} {t}");
            }
        }
    }
}

/// A trace that passes the vertex once is started again there, whatever its knots: past a
/// corner, and where its other side comes back to 2.68 zones from the vertex and no nearer. A
/// side that comes back to 1.79 zones is a second pass.
#[test]
fn a_single_pass_is_restarted_whatever_its_knots() {
    for z in [1e-9, 1e-5] {
        for from in FROM {
            let back = |off: f64| {
                polygon(
                    from,
                    &[
                        [-1.0, -1.0],
                        [0.0, 0.0],
                        [0.0, 1.0],
                        [off, 0.0],
                        [-1.0, -2.0],
                        [-1.0, -1.0],
                    ],
                )
            };
            for (off, once) in [(1.0, true), (3.0 * z, true), (2.0 * z, false)] {
                let again = again_at(&back(off), from + 1.0, Point3::ORIGIN, z);
                assert_eq!(again.is_some(), once, "{z} {from} {off}");
                let Some(ParamDomain::Bounded(d)) = again.map(|c| c.domain()) else {
                    continue;
                };
                assert_eq!((d.min(), d.max()), (from + 1.0, from + 6.0));
            }
        }
    }
}

/// A trace that stays by the vertex all the way round, or never comes near it, has no one visit;
/// the search ends on a work limit and on a stop.
#[test]
fn a_trace_all_near_or_all_far_has_no_visit_and_the_search_is_bounded() {
    let c = square();
    let Curve::Nurbs(n) = &c else {
        panic!("a net");
    };
    let mid = Point3::new(0.5, 0.5, 0.0);
    assert!(!comes_by_once(n, mid, 1.0));
    assert!(!comes_by_once(n, mid, 0.25));
    // in along the left side, and the lower and upper just touch the distance: no halving decides
    assert!(!comes_by_once(n, Point3::new(0.4, 0.5, 0.0), 0.5));
    let search = |limit: u64, stop: &Stop| {
        one_visit::comes_by_once(n, Point3::ORIGIN, TOL, &mut Budget::new(limit), stop)
    };
    // the closure is on the vertex: one run through it
    assert!(search(400, &Stop::new()).unwrap());
    assert!(search(3, &Stop::new()).is_err());
    let stop = Stop::new();
    stop.set();
    assert!(matches!(search(1000, &stop), Err(LocalError::Stopped)));
}

/// Two ends that evaluate to the same doubles but stand, as stored, either side of two zones
/// from the vertex: the trace comes within them by a hair at its start and again round its third
/// point, and is refused, run backwards too. Where the two ends are exactly one point, whatever
/// their weights, the closure is one crossing and the trace passes once.
#[test]
fn ends_apart_by_less_than_a_double_are_not_one_crossing() {
    let z = 1e-5;
    let end = [2.0 * z, 0.0, 0.0];
    let points = vec![end, [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [0.0; 3], end];
    for (weights, once) in [([1.1, 1.5], false), ([1.0, 2.0], true), ([1.5, 1.5], true)] {
        let mut points = points.clone();
        let mut w = vec![weights[0], 1.0, 1.0, 1.0, weights[1]];
        for t in [3.0, 1.0] {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
            let c = Curve::Nurbs(Arc::new(
                NurbsCurve::new(knots, points.clone(), Some(w.clone())).unwrap(),
            ));
            assert_eq!(c.point(0.0), c.point(4.0));
            let again = again_at(&c, t, Point3::ORIGIN, z);
            assert_eq!(again.is_some(), once, "{weights:?} {t}");
            points.reverse();
            w.reverse();
        }
    }
}

/// Two arches in a row, or one over the other as a loop's halves: traced pieces of degree 2,
/// whose feet are searched for (a straight piece's are not).
fn arches(ctrl: [[[f64; 3]; 3]; 2]) -> Vec<IntersectionCurve> {
    ctrl.map(|pts| {
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let c = Curve::Nurbs(Arc::new(NurbsCurve::new(kv, pts.to_vec(), None).unwrap()));
        let span = Extent1d::new(0.0, 1.0).unwrap();
        IntersectionCurve::new(c, span, analytic::Contact::Transversal)
    })
    .into()
}

/// `ask` on a plan of a block allowed `limit`, with the work it used.
fn asked<T>(
    limit: u64,
    stop: &Stop,
    ask: impl FnOnce(&mut Work<'_, '_>) -> Result<T, LocalError>,
) -> (Result<T, LocalError>, u64) {
    let doc = scx_brep::Document::default();
    let side = Length::from_mm(10.0);
    let body = scx_make::block(&Frame::WORLD, [side; 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    asked_on(&body, limit, stop, ask)
}

/// [`asked`] on a plan of `body`.
fn asked_on<T>(
    body: &Brep,
    limit: u64,
    stop: &Stop,
    ask: impl FnOnce(&mut Work<'_, '_>) -> Result<T, LocalError>,
) -> (Result<T, LocalError>, u64) {
    let face = body.faces().next().unwrap().id();
    let mut budget = Budget::new(limit);
    let mut work = reach_extent_tests::beside_open(body, BTreeMap::new(), face, &mut budget, stop);
    let got = ask(&mut work);
    (got, budget.used())
}

/// Row PF9763: two pieces, each read at both ends, and the curve joined from them read again.
/// A budget that runs out anywhere in it is the answer, also where both pieces were read and
/// only the joined curve was not; so is a stop. Neither says that no run holds the ends.
#[test]
fn a_run_across_a_joint_that_was_not_read_out_is_no_miss() {
    let pieces = arches([
        [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
        [[2.0, 0.0, 0.0], [3.0, -1.0, 0.0], [4.0, 0.0, 0.0]],
    ]);
    let ends = [pieces[0].curve.point(0.3), pieces[1].curve.point(0.6)];
    let go = Stop::new();
    let run = |limit, stop: &Stop| asked(limit, stop, |w| w.across_joint(&pieces, ends));
    let (found, all) = run(u64::MAX, &go);
    assert!(found.unwrap().is_some());
    let (_, read) = asked(u64::MAX, &go, |w| {
        for pc in &pieces {
            for p in ends {
                w.feet.nearest(&pc.curve, p, w.budget, w.stop)?;
            }
        }
        Ok(())
    });
    assert!(0 < read && read < all, "{read} of {all}");
    for limit in [0, read / 2, read, (read + all) / 2, all - 1] {
        let e = run(limit, &go).0.unwrap_err();
        assert_eq!(
            e.kind(),
            ErrorKind::Exhausted,
            "{limit} of {read}, {all}: {e:?}"
        );
    }
    assert!(run(all, &go).0.unwrap().is_some());
    let stopped = Stop::new();
    stopped.set();
    let e = run(u64::MAX, &stopped).0.unwrap_err();
    assert!(matches!(e, LocalError::Stopped), "{e:?}");
}

/// Row PF9763: a loop cut in two, both ends of the edge on its upper half and the old edge's
/// middle by its lower one. The lower arc is the edge's; where the budget runs out, or the
/// caller stops, before that is read, the upper half is not taken for want of an answer.
#[test]
fn the_other_arc_not_read_out_does_not_leave_the_first() {
    let pieces = arches([
        [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
        [[2.0, 0.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, 0.0]],
    ]);
    let upper = &pieces[0].curve;
    let ends = [upper.point(0.2), upper.point(0.8)];
    let mid = pieces[1].curve.point(0.5);
    let go = Stop::new();
    let run = |limit, stop: &Stop| {
        asked(limit, stop, |w| {
            w.other_arc_nearer(&pieces, upper, ends, mid)
        })
    };
    let (found, all) = run(u64::MAX, &go);
    assert!(found.unwrap().is_some());
    for k in 0..16 {
        let limit = all * k / 16;
        let e = run(limit, &go).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {all}: {e:?}");
    }
    let stopped = Stop::new();
    stopped.set();
    let e = run(u64::MAX, &stopped).0.unwrap_err();
    assert!(matches!(e, LocalError::Stopped), "{e:?}");
}

/// Whether another edge of the same two faces is on a closed edge's loop is asked of each use of the
/// face with fewer edges, whichever comes first: a unit each, before it is read. A budget one short and
/// a stop are errors, not a loop that is the edge's alone.
#[test]
fn a_look_for_another_edge_on_a_loop_is_paid_use_by_use() {
    let whole = square();
    let run = |limit, stop: &Stop, turned: bool| {
        asked(limit, stop, |w| {
            let edge = w.body.edges().next().unwrap();
            let mut faces: Vec<FaceId> = edge.fins().map(|n| n.face).collect();
            if turned {
                faces.reverse();
            }
            w.also_on(edge.id(), &faces, &whole, &BTreeMap::new())
        })
    };
    let (go, stopped) = (Stop::new(), Stop::new());
    stopped.set();
    for turned in [false, true] {
        // a block's faces have four edges each, and two of them share one
        assert!(matches!(run(4, &go, turned), (Ok(false), 4)));
        for short in 0..4 {
            let e = run(short, &go, turned).0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{short}: {e:?}");
        }
        let (e, used) = run(u64::MAX, &stopped, turned);
        assert!(matches!(e, Err(LocalError::Stopped)), "{e:?}");
        assert_eq!(used, 0);
    }
}

/// The upper half of a ring of 10 and 2 about z, its inner rim cut in `n` pieces: the flat and the
/// ring's wall share the outer rim, returned with them, and every piece.
fn rim_in_pieces(n: usize) -> (Brep, EdgeId, [FaceId; 2]) {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let doc = scx_brep::Document::default();
    let p = |x| Point2::new(x, 0.0);
    let outline = vec![
        Segment::line(p(8.0), p(12.0)),
        Segment::arc(p(10.0), p(12.0), p(8.0), Sense::Forward),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let up = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let mut plain = PlainCx::new();
    let made = scx_make::revolve(&region, &up, scx_make::Turn::Full, &mut plain.cx(&doc));
    let body = made.unwrap().body;
    let rim = |b: &Brep, r: f64| {
        let mut all = b.edges();
        let on = |p: Point3| (p.distance(Point3::ORIGIN) - r).abs() < 1e-9 && p.z.abs() < 1e-9;
        all.find(|e| {
            on(e.start().point())
                && matches!(e.shape(), EdgeShape::Curve { curve, interval } if on(curve.point(interval.mid())))
        })
        .unwrap()
        .id()
    };
    let inner = rim(&body, 8.0);
    let EdgeShape::Curve { interval, .. } = body.edge(inner).unwrap().shape() else {
        panic!("the rim has a curve");
    };
    let at: Vec<f64> = (1..n)
        .map(|k| interval.evaluate(k as f64 / n as f64))
        .collect();
    let mut draft = body.into_draft();
    draft.split_edge_at(inner, &at).unwrap();
    let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let outer = rim(&body, 12.0);
    let faces: Vec<FaceId> = body.edge(outer).unwrap().fins().map(|x| x.face).collect();
    let faces = <[FaceId; 2]>::try_from(faces).unwrap();
    (body, outer, faces)
}

/// A smooth loop in the plane z = 0 from (12, 0), clear of the inner rim: a place on it is searched for,
/// which is charged.
fn wide_loop() -> Curve {
    let kv = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let pts = [
        [12.0, 0.0],
        [12.0, 12.0],
        [0.0, 12.0],
        [-12.0, 12.0],
        [-12.0, 0.0],
        [-12.0, -12.0],
        [0.0, -12.0],
        [12.0, -12.0],
        [12.0, 0.0],
    ];
    let pts = pts.map(|[x, y]| [x, y, 0.0]).to_vec();
    let n = NurbsCurve::new(KnotVector::new(2, kv).unwrap(), pts, None);
    Curve::Nurbs(Arc::new(n.unwrap()))
}

/// Places as they are asked for: `moved` to the loop's start, the stop set at the `halt`th.
struct Watched<'s> {
    moved: Option<VertexId>,
    halt: usize,
    stop: &'s Stop,
    asked: std::sync::Mutex<Vec<VertexId>>,
}

impl Placed for Watched<'_> {
    fn place(&self, v: VertexId) -> Option<Point3> {
        let mut asked = self.asked.lock().unwrap();
        asked.push(v);
        if asked.len() == self.halt {
            self.stop.set();
        }
        (self.moved == Some(v)).then(|| Point3::new(12.0, 0.0, 0.0))
    }
}

/// A second rim in many pieces: each of its vertices is asked for once and searched for once, a
/// loop through the last one is found, and a stop or a short budget on the way is an
/// error. Whichever face comes first.
#[test]
fn a_long_second_rim_is_looked_through_once() {
    let whole = wide_loop();
    for turned in [false, true] {
        for n in [16, 64] {
            let (body, outer, mut faces) = rim_in_pieces(n);
            if turned {
                faces.reverse();
            }
            let run = |limit, moved, halt| {
                let stop = Stop::new();
                let places = Watched {
                    moved,
                    halt,
                    stop: &stop,
                    asked: std::sync::Mutex::default(),
                };
                let (got, used) = asked_on(&body, limit, &stop, |w| {
                    w.also_on(outer, &faces, &whole, &places)
                });
                (got, used, places.asked.into_inner().unwrap())
            };
            let (none, all, asked) = run(u64::MAX, None, usize::MAX);
            assert!(!none.unwrap());
            let once: BTreeSet<VertexId> = asked.iter().copied().collect();
            assert_eq!((asked.len(), once.len()), (n, n));
            // a unit for each edge of the flat, one for each place, and each place's own search
            let mut searches = Budget::unlimited();
            for v in &asked {
                let p = body.vertex(*v).unwrap().point();
                whole
                    .invert_within(p, None, &mut searches, &Stop::new())
                    .unwrap();
            }
            assert_eq!(all, (2 * n + 1) as u64 + searches.used());
            let (late, spent, seen) = run(u64::MAX, asked.last().copied(), usize::MAX);
            assert!(late.unwrap());
            assert_eq!(seen, asked);
            assert!(spent > all / 2, "{spent} of {all}");
            assert!(!run(all, None, usize::MAX).0.unwrap());
            for limit in [0, 1, all / 2, all - 1] {
                let e = run(limit, None, usize::MAX).0.unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
            }
            for halt in [1, n / 2, n] {
                let (e, _, seen) = run(u64::MAX, None, halt);
                assert!(matches!(e, Err(LocalError::Stopped)), "{halt}: {e:?}");
                assert_eq!(seen.len(), halt);
            }
        }
    }
}

/// At a capped vertex the two pieces of a rim end apart. The end that is on the loop is found, be it the
/// one asked first or second.
#[test]
fn each_end_at_a_capped_vertex_is_looked_at() {
    let whole = wide_loop();
    let (body, outer, faces) = rim_in_pieces(8);
    let v = body
        .vertices()
        .find(|v| {
            let p = v.point();
            (p.distance(Point3::ORIGIN) - 8.0).abs() < 1e-9 && v.edges().count() == 2
        })
        .unwrap();
    let pair: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
    let (clear, on) = (v.point(), Point3::new(12.0, 0.0, 0.0));
    for (places, want) in [
        ([clear, clear], false),
        ([on, clear], true),
        ([clear, on], true),
    ] {
        let ends = pair.iter().zip(places).map(|(&e, p)| ((e, v.id()), p));
        let sampled = Sampled {
            ends: ends.collect(),
            ..Sampled::default()
        };
        let (got, _) = asked_on(&body, u64::MAX, &Stop::new(), |w| {
            w.sampled = Some(sampled);
            w.also_on(outer, &faces, &whole, &BTreeMap::new())
        });
        assert_eq!(got.unwrap(), want);
    }
}
