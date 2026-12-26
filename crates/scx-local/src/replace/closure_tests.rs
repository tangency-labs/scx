// Written for solidcorex. Apache-2.0.
//! [`closure`], [`across_closure`], [`run_holding`] and [`restarted`] on a curve closed on a
//! point with no period: a unit square traced as one degree-1 NURBS, closed at the origin
//! (t = 0 and t = 4).

use super::*;
use scx_nurbs::KnotVector;

const TOL: f64 = 1e-9;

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
        let again = restart_at_vertex(&c, t, vertex, TOL).unwrap();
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
    assert!(restart_at_vertex(&c, 1.5, away, TOL).is_some());
    assert!(restart_at_vertex(&c, 1.5, vertex, TOL).is_none());
    assert!(restart_at_vertex(&open_square(), 1.5, away, TOL).is_none());
    let short = traced([0.0, TOL / 4.0, 0.0]);
    assert!(restart_at_vertex(&short, 1.5, away, TOL).is_none());
}
