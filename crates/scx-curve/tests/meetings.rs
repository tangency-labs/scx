// Written for solidcorex. Apache-2.0.
//! `Curve::meetings` against curves whose meetings are known in closed form (research 88
//! `PF694`). Every case runs in the plane and turned in space, and with the curves swapped.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, CurveError, Line, Meeting, Meetings};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

const REACH: f64 = 5e-6;

fn e(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn homes() -> [Frame; 2] {
    let z = Vec3::new(1.0, 2.0, 2.0);
    [
        Frame::WORLD,
        Frame::new(Point3::new(31.0, -17.0, 9.0), z, Vec3::new(2.0, 1.0, -2.0)).unwrap(),
    ]
}

fn at(f: &Frame, x: f64, y: f64) -> Point3 {
    f.origin() + f.x().as_vec() * x + f.y().as_vec() * y
}

/// The segment over `[0, 1]`.
fn line(f: &Frame, a: [f64; 2], b: [f64; 2]) -> Curve {
    let (p, q) = (at(f, a[0], a[1]), at(f, b[0], b[1]));
    Curve::Line(Line::new(p, q - p).unwrap())
}

fn circle(f: &Frame, c: [f64; 2], r: f64) -> Curve {
    let g = Frame::new(at(f, c[0], c[1]), f.z().as_vec(), f.x().as_vec()).unwrap();
    Curve::Circle(Circle::new(g, Length::from_mm(r), Sense::Forward).unwrap())
}

/// The polyline through `pts`, at its points at 0, 1, 2 and on.
fn polyline(f: &Frame, pts: &[[f64; 2]]) -> Curve {
    let mut knots = vec![0.0];
    knots.extend((0..pts.len()).map(|i| i as f64));
    knots.push((pts.len() - 1) as f64);
    let poles = pts.iter().map(|p| at(f, p[0], p[1]).to_array()).collect();
    let knots = KnotVector::new(1, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
}

/// The whole circle about the origin as a NURBS curve over `[0, 4]`, a quarter each, from the
/// x axis.
fn nurbs_circle(f: &Frame, r: f64) -> Curve {
    let knots = vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.];
    let poles = [
        [1., 0.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
        [1., 0.],
    ];
    let w = (0..9)
        .map(|i| if i % 2 == 0 { 1.0 } else { SQRT_2 / 2.0 })
        .collect();
    let poles = poles
        .iter()
        .map(|p| at(f, r * p[0], r * p[1]).to_array())
        .collect();
    let knots = KnotVector::new(2, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, Some(w)).unwrap()))
}

fn ask(a: &Curve, over: Extent1d, b: &Curve, other: Extent1d) -> Meetings {
    let got = a
        .meetings(
            over,
            b,
            other,
            REACH,
            &mut Budget::new(200_000),
            &Stop::new(),
        )
        .unwrap();
    for m in &got.meets {
        match *m {
            Meeting::Point { t, gap } => {
                assert!(over.contains_value(t[0], 0.0) && other.contains_value(t[1], 0.0));
                assert!(gap <= REACH && gap == a.point(t[0]).distance(b.point(t[1])));
            }
            Meeting::Overlap {
                over: [p, q],
                reversed,
                gap_at_ends,
            } => {
                let (s, t) = if reversed {
                    (q.max(), q.min())
                } else {
                    (q.min(), q.max())
                };
                let ends =
                    [(p.min(), s), (p.max(), t)].map(|(x, y)| a.point(x).distance(b.point(y)));
                assert!(gap_at_ends <= REACH && gap_at_ends == ends[0].max(ends[1]));
                assert!(p.length() > 0.0 && q.length() > 0.0);
            }
        }
    }
    // only an overlap can owe its proof
    if !got
        .meets
        .iter()
        .any(|m| matches!(m, Meeting::Overlap { .. }))
    {
        assert_eq!(got.owed, None, "{got:?}");
    }
    got
}

/// What `ask` gives, and the same the other way round.
fn both(a: &Curve, over: Extent1d, b: &Curve, other: Extent1d) -> Meetings {
    let got = ask(a, over, b, other);
    let back = ask(b, other, a, over);
    assert_eq!(got.proved, back.proved);
    let points = |m: &Meetings, i: usize| {
        let mut out: Vec<(bool, f64, f64)> = m
            .meets
            .iter()
            .map(|m| match m {
                Meeting::Point { t, .. } => (false, t[i], t[i]),
                Meeting::Overlap { over, .. } => (true, over[i].min(), over[i].max()),
            })
            .collect();
        out.sort_by(|x, y| x.1.total_cmp(&y.1));
        out
    };
    for i in 0..2 {
        let (x, y) = (points(&got, i), points(&back, 1 - i));
        assert_eq!(x.len(), y.len(), "{got:?}\n{back:?}");
        for (p, q) in x.iter().zip(&y) {
            assert!(p.0 == q.0, "{got:?}\n{back:?}");
            assert!(
                (p.1 - q.1).abs() < 1e-3 && (p.2 - q.2).abs() < 1e-3,
                "{got:?}\n{back:?}"
            );
        }
    }
    got
}

fn point(m: &Meeting) -> [f64; 2] {
    match m {
        Meeting::Point { t, .. } => *t,
        Meeting::Overlap { .. } => panic!("{m:?}"),
    }
}

fn overlap(m: &Meeting) -> ([f64; 2], [f64; 2], bool) {
    match m {
        Meeting::Overlap { over, reversed, .. } => (
            [over[0].min(), over[0].max()],
            [over[1].min(), over[1].max()],
            *reversed,
        ),
        Meeting::Point { .. } => panic!("{m:?}"),
    }
}

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} is not {b}");
}

#[test]
fn a_chord_crosses_a_circle_at_two_points() {
    for f in homes() {
        let (l, c) = (
            line(&f, [-20.0, 8.0], [20.0, 8.0]),
            circle(&f, [0.0, 0.0], 10.0),
        );
        let got = both(&l, e(0.0, 1.0), &c, e(0.0, TAU));
        assert!(got.proved);
        let up = fmath::asin(0.8);
        assert_eq!(got.meets.len(), 2);
        for (m, (t, s)) in got.meets.iter().zip([(0.35, PI - up), (0.65, up)]) {
            close(point(m)[0], t, 1e-12);
            close(point(m)[1], s, 1e-12);
        }
    }
}

#[test]
fn curves_further_apart_than_the_reach_have_no_meeting() {
    for f in homes() {
        let l = line(&f, [0.0, 0.0], [10.0, 0.0]);
        for (off, met) in [(0.5, true), (0.99, true), (1.01, false), (2.0, false)] {
            let y = off * REACH;
            // along each other
            let m = line(&f, [-5.0, y], [15.0, y]);
            let got = both(&l, e(0.0, 1.0), &m, e(0.0, 1.0));
            assert_eq!(got.meets.len(), usize::from(met), "{off}");
            if met {
                let (p, q, reversed) = overlap(&got.meets[0]);
                assert_eq!(p, [0.0, 1.0]);
                close(q[0], 0.25, 1e-9);
                close(q[1], 0.75, 1e-9);
                assert!(!reversed && !got.proved);
            } else {
                assert!(got.proved, "{off}");
            }
            // end to end
            let m = line(&f, [10.0 + y, 0.0], [20.0, 7.0]);
            let got = both(&l, e(0.0, 1.0), &m, e(0.0, 1.0));
            assert_eq!(got.meets.len(), usize::from(met), "{off}");
            if met {
                assert_eq!(point(&got.meets[0]), [1.0, 0.0]);
            }
        }
    }
}

#[test]
fn an_end_has_its_own_parameter() {
    for f in homes() {
        let l = line(&f, [0.0, 0.0], [10.0, 0.0]);
        // an end inside the other, at an angle, and square to it
        for tip in [[3.0, 4.0], [4.5, 0.5]] {
            let m = line(&f, tip, [3.0, 0.0]);
            let got = both(&l, e(0.0, 1.0), &m, e(0.0, 1.0));
            let [t, s] = point(&got.meets[0]);
            assert_eq!((got.meets.len(), s), (1, 1.0));
            close(t, 0.3, 1e-9);
        }
        // run on from one another
        let m = line(&f, [10.0, 0.0], [17.0, 0.0]);
        let got = both(&l, e(0.0, 1.0), &m, e(0.0, 1.0));
        assert_eq!(got.meets.len(), 1);
        assert_eq!(point(&got.meets[0]), [1.0, 0.0]);
    }
}

#[test]
fn lines_that_overlap_in_part() {
    for f in homes() {
        let l = line(&f, [0.0, 0.0], [10.0, 0.0]);
        for back in [false, true] {
            let (a, b) = ([7.0, 0.0], [17.0, 0.0]);
            let m = if back { line(&f, b, a) } else { line(&f, a, b) };
            let got = both(&l, e(0.0, 1.0), &m, e(0.0, 1.0));
            assert_eq!(got.meets.len(), 1, "{got:?}");
            let (p, q, reversed) = overlap(&got.meets[0]);
            assert_eq!((p[1], reversed), (1.0, back));
            close(p[0], 0.7, 1e-12);
            if back {
                assert_eq!(q[1], 1.0);
                close(q[0], 0.7, 1e-12);
            } else {
                assert_eq!(q[0], 0.0);
                close(q[1], 0.3, 1e-12);
            }
        }
    }
}

#[test]
fn overlaps_and_a_crossing_of_one_pair() {
    for f in homes() {
        let l = line(&f, [0.0, 0.0], [10.0, 0.0]);
        let p = polyline(
            &f,
            &[
                [1.0, 2.0],
                [1.0, 0.0],
                [3.0, 0.0],
                [4.0, 1.0],
                [6.0, -1.0],
                [7.0, 0.0],
                [12.0, 0.0],
            ],
        );
        let got = both(&l, e(0.0, 1.0), &p, e(0.0, 6.0));
        assert_eq!(got.meets.len(), 3, "{got:?}");
        assert!(!got.proved);
        let (a, b, _) = overlap(&got.meets[0]);
        close(a[0], 0.1, 1e-12);
        close(a[1], 0.3, 1e-12);
        close(b[0], 1.0, 1e-12);
        close(b[1], 2.0, 1e-12);
        let [t, s] = point(&got.meets[1]);
        close(t, 0.5, 1e-9);
        close(s, 3.5, 1e-9);
        let (a, b, _) = overlap(&got.meets[2]);
        close(a[0], 0.7, 1e-12);
        assert_eq!(a[1], 1.0);
        close(b[0], 5.0, 1e-12);
        close(b[1], 5.6, 1e-12);
    }
}

#[test]
fn circles_that_touch_meet_at_one_point() {
    for f in homes() {
        let a = circle(&f, [0.0, 0.0], 10.0);
        // from outside and from inside, the touch on neither seam
        for (r, d) in [(5.0, 15.0), (6.0, 4.0)] {
            let at = [d * fmath::cos(1.0), d * fmath::sin(1.0)];
            let b = circle(&f, at, r);
            let got = both(&a, e(0.0, TAU), &b, e(0.0, TAU));
            assert_eq!(got.meets.len(), 1, "{got:?}");
            let t = point(&got.meets[0]);
            // where the gap is within the reach
            close(t[0], 1.0, 2e-3);
            // near it over that one stretch, and past the reach elsewhere
            assert!(got.proved, "{got:?}");
        }
    }
}

#[test]
fn a_thin_lens_is_two_points() {
    for f in homes() {
        // two circles of radius 10 that cross at (0, h) and (0, -h), the lens 40 reaches deep
        let deep = 40.0 * REACH;
        let d = 10.0 - 0.5 * deep;
        let (a, b) = (circle(&f, [-d, 0.0], 10.0), circle(&f, [d, 0.0], 10.0));
        let up = fmath::acos(d / 10.0);
        let got = both(&a, e(-PI, PI), &b, e(0.0, TAU));
        assert_eq!(got.meets.len(), 2, "{got:?}");
        for (m, t) in got.meets.iter().zip([-up, up]) {
            close(point(m)[0], t, 1e-6);
            close(point(m)[1], PI - t, 1e-6);
        }
    }
}

#[test]
fn a_crossing_at_a_seam_is_one_meeting() {
    for f in homes() {
        // the seam is at (10, 0)
        for c in [circle(&f, [0.0, 0.0], 10.0), nurbs_circle(&f, 10.0)] {
            let whole = match c {
                Curve::Circle(_) => e(0.0, TAU),
                _ => e(0.0, 4.0),
            };
            for tip in [[8.0, 0.0], [9.0, -1.0], [9.9, -2.0]] {
                let l = line(&f, tip, [20.0 - tip[0], -tip[1]]);
                let got = both(&c, whole, &l, e(0.0, 1.0));
                let first = point(&got.meets[0]);
                assert_eq!(first[0], 0.0, "{got:?}");
                close(first[1], 0.5, 1e-9);
                assert!(
                    got.meets.iter().skip(1).all(|m| point(m)[1] < 0.499),
                    "{got:?}"
                );
            }
        }
    }
}

#[test]
fn an_arc_on_a_circle_of_another_kind() {
    for f in homes() {
        let (c, n) = (circle(&f, [0.0, 0.0], 10.0), nurbs_circle(&f, 10.0));
        // clear of the seam
        let got = both(&c, e(0.5, 2.0), &n, e(0.0, 4.0));
        assert_eq!(got.meets.len(), 1, "{got:?}");
        let (p, q, reversed) = overlap(&got.meets[0]);
        assert_eq!((p, reversed), ([0.5, 2.0], false));
        assert!(n.point(q[0]).distance(c.point(0.5)) < 1e-9);
        assert!(n.point(q[1]).distance(c.point(2.0)) < 1e-9);
        // over it: two that touch there
        let got = both(&c, e(-0.5, 0.5), &n, e(0.0, 4.0));
        assert_eq!(got.meets.len(), 2, "{got:?}");
        let (p, q, _) = overlap(&got.meets[0]);
        assert_eq!((p[0], q[1]), (-0.5, 4.0));
        close(p[1], 0.0, 1e-12);
        let (p, q, _) = overlap(&got.meets[1]);
        assert_eq!((p[1], q[0]), (0.5, 0.0));
        close(p[0], 0.0, 1e-12);
        // all of both
        let got = both(&c, e(0.0, TAU), &n, e(0.0, 4.0));
        assert_eq!(got.meets.len(), 1, "{got:?}");
        let (p, q, _) = overlap(&got.meets[0]);
        assert_eq!((p, q), ([0.0, TAU], [0.0, 4.0]));
        // all of both, their seams a quarter apart
        let got = both(&c, e(FRAC_PI_2, FRAC_PI_2 + TAU), &n, e(0.0, 4.0));
        assert_eq!(got.meets.len(), 2, "{got:?}");
        let (p, q, _) = overlap(&got.meets[0]);
        close(p[1], TAU, 1e-12);
        assert_eq!((p[0], q[1]), (FRAC_PI_2, 4.0));
        close(q[0], 1.0, 1e-12);
    }
}

/// The cubic with these poles over `[0, 1]`.
fn cubic(f: &Frame, poles: [[f64; 3]; 4]) -> Curve {
    let poles = poles
        .iter()
        .map(|p| (at(f, p[0], p[1]) + f.z().as_vec() * p[2]).to_array())
        .collect();
    let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
}

#[test]
fn space_curves() {
    let poles = [
        [0.0, -3.0, 0.0],
        [4.0, -1.0, 3.0],
        [8.0, 1.0, 3.5],
        [9.0, 3.0, 9.0],
    ];
    for f in homes() {
        let c = cubic(&f, poles);
        // its image in the plane y = 0 meets it where it goes through, at the middle
        let image = cubic(&f, poles.map(|[x, y, z]| [x, -y, z]));
        let got = both(&c, e(0.0, 1.0), &image, e(0.0, 1.0));
        assert!(got.proved);
        assert_eq!(got.meets.len(), 1, "{got:?}");
        let t = point(&got.meets[0]);
        close(t[0], 0.5, 1e-9);
        close(t[1], 0.5, 1e-9);
        // its first half, run the other way, its poles by de Casteljau
        let mid = |p: [f64; 3], q: [f64; 3]| [0, 1, 2].map(|i| 0.5 * (p[i] + q[i]));
        let [a, b, c0, d] = poles;
        let (ab, bc, cd) = (mid(a, b), mid(b, c0), mid(c0, d));
        let (l, r) = (mid(ab, bc), mid(bc, cd));
        let half = cubic(&f, [mid(l, r), l, ab, a]);
        let got = both(&c, e(0.0, 1.0), &half, e(0.0, 1.0));
        assert_eq!(got.meets.len(), 1, "{got:?}");
        let (p, q, reversed) = overlap(&got.meets[0]);
        assert_eq!((p[0], q, reversed), (0.0, [0.0, 1.0], true));
        close(p[1], 0.5, 1e-9);
    }
}

#[test]
fn a_reach_that_is_no_length_and_a_budget_that_ends_are_refused() {
    let f = Frame::WORLD;
    let (l, c) = (
        line(&f, [0.0, 10.0], [5.0, 10.0]),
        circle(&f, [0.0, 0.0], 10.0),
    );
    let ask = |reach: f64, budget: u64| {
        l.meetings(
            e(0.0, 1.0),
            &c,
            e(0.0, TAU),
            reach,
            &mut Budget::new(budget),
            &Stop::new(),
        )
    };
    assert!(matches!(ask(0.0, 1000), Err(CurveError::Degenerate(_))));
    assert!(matches!(ask(f64::NAN, 1000), Err(CurveError::NotFinite(_))));
    assert!(matches!(ask(REACH, 3), Err(CurveError::Exhausted(_))));
}

/// Two curves on one basis are proved by their control points, before any piece: that read is paid
/// for and stopped as the pieces are, and costs more the more points there are.
#[test]
fn a_pair_on_one_basis_is_paid_before_its_points_are_read() {
    let bow = |spans: usize| {
        let mut knots = vec![0.0; 3];
        knots.extend((0..=spans).map(|i| i as f64 / spans as f64));
        knots.extend([1.0; 3]);
        let points = (0..spans + 3).map(|i| [i as f64, (i % 2) as f64, 0.0]);
        let knots = KnotVector::new(3, knots).unwrap();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, points.collect(), None).unwrap(),
        ))
    };
    let round = nurbs_circle(&Frame::WORLD, 10.0);
    let mut spent = Vec::new();
    for n in [round, bow(100), bow(10_000)] {
        // the whole of it against itself, and a pairing its basis does not give
        for (to, held) in [([1.0, 1.0], true), ([1.0, 0.75], false)] {
            let ask = |budget: &mut Budget, stop: &Stop| {
                n.proved_along_paid(&n, [0.0, 0.0], to, 1e-6, budget, stop)
            };
            let mut all = Budget::unlimited();
            assert_eq!(ask(&mut all, &Stop::new()).unwrap(), held);
            for grant in [0, all.used() - 1] {
                let short = ask(&mut Budget::new(grant), &Stop::new());
                assert!(matches!(short, Err(CurveError::Exhausted(_))), "{grant}");
            }
            let (mut none, set) = (Budget::unlimited(), Stop::new());
            set.set();
            assert!(matches!(ask(&mut none, &set), Err(CurveError::Stopped)));
            assert_eq!(none.used(), 0);
            if held {
                spent.push(all.used());
            }
        }
    }
    let [_, few, many] = spent[..] else {
        panic!("{spent:?}")
    };
    assert!(many > 50 * few && many >= 2 * 20_000 / 16, "{spent:?}");
}

/// The paid proof answers as the unpaid one does, pays more for a harder pair, and ends at any grant
/// short of what it takes and at a stop.
#[test]
fn a_paired_path_is_paid_piece_by_piece() {
    let f = Frame::WORLD;
    let (c, n) = (circle(&f, [0.0, 0.0], 10.0), nurbs_circle(&f, 10.0));
    let mut spent = Vec::new();
    for (radius, held) in [(1e-2, true), (1e-6, true)] {
        let ask = |budget: &mut Budget, stop: &Stop| {
            c.proved_along_paid(&n, [0.0, 0.0], [FRAC_PI_2, 1.0], radius, budget, stop)
        };
        let mut all = Budget::unlimited();
        assert_eq!(ask(&mut all, &Stop::new()).unwrap(), held);
        let plain = c.proved_along(
            &n,
            [0.0, 0.0],
            [FRAC_PI_2, 1.0],
            radius,
            &mut Budget::new(0),
            &Stop::new(),
        );
        assert_eq!(plain.unwrap(), held);
        for grant in [0, 1, all.used() / 2, all.used() - 1] {
            let short = ask(&mut Budget::new(grant), &Stop::new());
            assert!(matches!(short, Err(CurveError::Exhausted(_))), "{grant}");
        }
        assert!(ask(&mut Budget::new(all.used()), &Stop::new()).unwrap());
        let set = Stop::new();
        set.set();
        assert!(matches!(
            ask(&mut Budget::unlimited(), &set),
            Err(CurveError::Stopped)
        ));
        spent.push(all.used());
    }
    assert!(spent[0] < spent[1], "{spent:?}");
}

#[test]
fn overlaps_found_are_proved_along_their_paired_ends() {
    for f in homes() {
        let l = line(&f, [0.0, 0.0], [10.0, 0.0]);
        let m = line(&f, [17.0, 0.0], [7.0, 0.0]);
        assert_eq!(both(&l, e(0.0, 1.0), &m, e(0.0, 1.0)).owed, None);
        let p = polyline(&f, &[[1.0, 2.0], [1.0, 0.0], [3.0, 0.0], [4.0, 1.0]]);
        assert_eq!(both(&l, e(0.0, 1.0), &p, e(0.0, 3.0)).owed, None);
        let (c, n) = (circle(&f, [0.0, 0.0], 10.0), nurbs_circle(&f, 10.0));
        for over in [e(0.5, 2.0), e(-0.5, 0.5), e(0.0, TAU)] {
            let got = both(&c, over, &n, e(0.0, 4.0));
            assert_eq!(got.owed, None, "{over:?} {got:?}");
        }
    }
}

/// #24794 (the pin's `goes_away_between`): a curve that passes a point once a turn crosses
/// there once a turn. A circle over three turns crosses a chord six times; two crossings two
/// turns apart are the same point of it, and its point half way between them is that point
/// too, so a third look ([`Curve::meetings`]' `one_contact`, at 0.456789 of the way, as the
/// pin) tells the passes apart.
#[test]
fn a_circle_over_three_turns_crosses_a_chord_once_a_turn_each_side() {
    for f in homes() {
        let (l, c) = (
            line(&f, [-20.0, 8.0], [20.0, 8.0]),
            circle(&f, [0.0, 0.0], 10.0),
        );
        let up = fmath::asin(0.8);
        let want: Vec<f64> = (0..3)
            .flat_map(|k| [up, PI - up].map(|s| s + TAU * f64::from(k)))
            .collect();
        let got = ask(&c, e(0.0, 3.0 * TAU), &l, e(0.0, 1.0));
        assert_eq!(got.meets.len(), 6, "{got:?}");
        for (m, s) in got.meets.iter().zip(&want) {
            close(point(m)[0], *s, 1e-9);
            close(
                point(m)[1],
                if (*s % TAU) < FRAC_PI_2 { 0.65 } else { 0.35 },
                1e-9,
            );
        }
        let back = ask(&l, e(0.0, 1.0), &c, e(0.0, 3.0 * TAU));
        assert_eq!(back.meets.len(), 6, "{back:?}");
    }
}
