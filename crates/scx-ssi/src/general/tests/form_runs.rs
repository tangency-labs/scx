// Written for solidcorex. Apache-2.0.
//! Row PF7015: a fitted form's refuted crossings are placed by another answer only where it
//! holds every run of them, end to end.

use scx_curve::Curve;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;
use crate::general::form_runs::{FormRun, Refuted, held_by};

/// The Bezier patch of `n x n` control heights `z` over the unit square.
fn patch(n: usize, z: &[f64]) -> Surface {
    let k = || {
        let ends = |x: f64| std::iter::repeat_n(x, n);
        KnotVector::new(n - 1, ends(0.0).chain(ends(1.0)).collect()).unwrap()
    };
    let at = |i: usize| i as f64 / (n - 1) as f64;
    let points = z
        .iter()
        .enumerate()
        .map(|(i, &z)| [at(i / n), at(i % n), z])
        .collect();
    let net = Net::new(n, n, points).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

/// The run over `z = 0` along `(x, y)` at `t` of `ts`, each vertex on `s` where `s` stands
/// `lift` over the plane: at `x + lift / slope`.
fn run(s: &Surface, slope: f64, ts: [f64; 2], x: f64) -> FormRun {
    let lift = 1.4e-5;
    let points: Vec<_> = (0..=20)
        .map(|k| {
            let y = ts[0] + (ts[1] - ts[0]) * f64::from(k) / 20.0;
            let uv = Point2::new(x + lift / slope, y);
            ([uv, uv], s.point(uv))
        })
        .collect();
    FormRun {
        points,
        closed: false,
        cut: true,
    }
}

fn whole() -> Extent2d {
    Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
}

fn answer(a: &Surface, b: &Surface, e: &Extent2d) -> Traced {
    let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
    intersect(
        a,
        e,
        b,
        e,
        [Accuracy::ZERO; 2],
        Resolution::default(),
        Length::from_mm(1e-6),
        &mut budget,
        &stop,
    )
    .unwrap()
}

fn held(a: &Surface, b: &Surface, runs: Vec<FormRun>, rest: Traced, t: &Traced) -> bool {
    let form = Refuted {
        at: runs[0].points[0].1,
        gap: Length::from_mm(1.4e-5),
        runs,
        rest,
    };
    let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
    let (res, within) = (Resolution::default(), Length::from_mm(1e-6));
    held_by(
        &form,
        t,
        [a, b],
        [&whole(); 2],
        res,
        within,
        &mut budget,
        &stop,
    )
    .unwrap()
}

/// Two walls of one patch cross the flat one along x = 0.25 and x = 0.75. Both runs, 1.4e-5
/// off, are placed by both curves, in either order. One curve alone places neither the pair
/// nor the other's run, whichever of the two was refuted; nor does it place two runs of its
/// own. A curve that stops short of the run's end does not place it, nor does a contact's.
/// The second crossing left out is a refusal, though the first passes the point refuted.
#[test]
fn every_refuted_run_needs_its_own_curve() {
    // z = 4 (x - 1/4)(x - 3/4).
    let (flat, two) = (
        patch(2, &[0.0; 4]),
        patch(
            3,
            &[0.75, 0.75, 0.75, -1.25, -1.25, -1.25, 0.75, 0.75, 0.75],
        ),
    );
    let near = || run(&two, -2.0, [0.0, 1.0], 0.25);
    let far = || run(&two, 2.0, [0.0, 1.0], 0.75);
    let both = answer(&two, &flat, &whole());
    assert_eq!((both.branches.len(), both.touches.len()), (2, 0));
    let mut turned = both.clone();
    turned.branches.reverse();
    let is = |runs: Vec<FormRun>, rest: Traced, t: &Traced| held(&two, &flat, runs, rest, t);
    for t in [&both, &turned] {
        assert!(is(vec![near(), far()], Traced::default(), t));
        assert!(is(vec![near()], Traced::default(), t));
        assert!(!is(vec![near(), near()], Traced::default(), t));
    }
    for k in 0..2 {
        let mut one = both.clone();
        let other = one.branches.remove(k);
        let left = &one.branches[0].curve;
        let x = Curve::Nurbs(left.clone()).point(left.domain().min()).x;
        let (its, not) = if x < 0.5 {
            (near(), far())
        } else {
            (far(), near())
        };
        assert!(!is(vec![near(), far()], Traced::default(), &one), "{x}");
        assert!(!is(vec![not], Traced::default(), &one), "{x}");
        assert!(is(vec![its], Traced::default(), &one), "{x}");
        // The form's other curve, not refuted, is lost just as well.
        let mut rest = Traced::default();
        rest.branches.push(other);
        let its = || if x < 0.5 { near() } else { far() };
        assert!(!is(vec![its()], rest.clone(), &one), "{x}");
        assert!(is(vec![its()], rest, &both), "{x}");
        let claim = &mut one.branches[0].certificate.curve;
        *claim = CurveBound::ToSurfaces(claim.to_surfaces());
        assert!(!is(vec![its()], Traced::default(), &one), "{x}");
    }
    let short = answer(
        &two,
        &flat,
        &Extent2d::from_bounds(0.0, 0.0, 1.0, 0.9).unwrap(),
    );
    assert!(!is(vec![near()], Traced::default(), &short));
    // Two parts of one curve, the form's zero set off the patch between them, are on it; two
    // that overlap are not both.
    let part = |a: f64, b: f64| run(&two, -2.0, [a, b], 0.25);
    assert!(is(
        vec![part(0.1, 0.4), part(0.6, 0.9)],
        Traced::default(),
        &both
    ));
    assert!(!is(
        vec![part(0.1, 0.6), part(0.4, 0.9)],
        Traced::default(),
        &both
    ));
}

/// A curve that crosses a refuted run does not place it, though it passes the run's middle
/// vertex, 1.4e-5 off, at its foot or 1.2e-5 from that (18.4e-6 from the vertex): the run's
/// two arms leave it there.
#[test]
fn a_curve_that_only_meets_a_refuted_run_does_not_place_it() {
    let flat = patch(2, &[0.0; 4]);
    // z = 2 (x - 1/4).
    let slope = patch(2, &[-0.5, -0.5, 1.5, 1.5]);
    let runs = || vec![run(&slope, 2.0, [0.0, 1.0], 0.25)];
    let own = answer(&slope, &flat, &whole());
    assert_eq!(own.branches.len(), 1);
    assert!(held(&slope, &flat, runs(), Traced::default(), &own));
    for off in [0.0, 1.2e-5] {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let at = |x: f64, z: f64| [x, 0.5 + off, z];
        let points = vec![at(0.0, -1.0), at(0.0, 1.0), at(1.0, -1.0), at(1.0, 1.0)];
        let net = Net::new(2, 2, points).unwrap();
        let wall = Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()));
        let across = answer(&wall, &flat, &whole());
        assert_eq!(across.branches.len(), 1);
        assert!(!held(&slope, &flat, runs(), Traced::default(), &across));
        // Beside the run's own curve it changes nothing.
        let mut both = own.clone();
        both.branches.extend(across.branches);
        assert!(held(&slope, &flat, runs(), Traced::default(), &both));
    }
}

/// Where the surfaces cross at less than 30 degrees a vertex off the patch does not say where
/// the crossing is within twice its gap: no curve places a refuted run there, not even its own.
/// A chain not cut into runs is held to what its vertices solve to: its own curve holds it, and
/// no answer that lacks the curve does; one that solves to nothing, above the sloped patch's
/// top, is no crossing. A steep vertex of it is to be placed all the same.
#[test]
fn a_run_where_the_surfaces_cross_shallowly_is_not_placed() {
    let flat = patch(2, &[0.0; 4]);
    // z = (x - 1/4) / 5.
    let slope = patch(2, &[-0.05, -0.05, 0.15, 0.15]);
    let own = answer(&slope, &flat, &whole());
    assert_eq!(own.branches.len(), 1);
    let none = Traced::default;
    let is = |s: &Surface, r: FormRun, t: &Traced| held(s, &flat, vec![r], none(), t);
    let shallow = |cut: bool| FormRun {
        cut,
        ..run(&slope, 0.2, [0.0, 1.0], 0.25)
    };
    assert!(!is(&slope, shallow(true), &own));
    assert!(is(&slope, shallow(false), &own));
    assert!(!is(&slope, shallow(false), &none()));
    // z = 0.01 + x / 5, over the flat patch everywhere.
    let above = patch(2, &[0.01, 0.01, 0.21, 0.21]);
    let stray = FormRun {
        cut: false,
        ..run(&above, 0.2, [0.0, 1.0], 0.0)
    };
    assert!(is(&above, stray, &none()));
    // z = 2 (x - 1/4).
    let steep = patch(2, &[-0.5, -0.5, 1.5, 1.5]);
    let part = || FormRun {
        cut: false,
        ..run(&steep, 2.0, [0.1, 0.4], 0.25)
    };
    assert!(is(&steep, part(), &answer(&steep, &flat, &whole())));
    assert!(!is(&steep, part(), &none()));
}

/// An open curve once round a circle of radius 1, its ends half a zone apart, is one stretch: two
/// runs that each go all the way round it are not both on it, though what they share starts and
/// ends at one place (review of PF7015: they were). One run is, and so are two that share only
/// their joint, whichever way each runs.
#[test]
fn a_curve_back_beside_its_start_does_not_place_two_runs() {
    let zone = Resolution::default().zone().mm();
    // z = 2 (x - 1/4): the uv says how steeply the two cross and how far the vertex is off.
    let (slope, flat) = (patch(2, &[-0.5, -0.5, 1.5, 1.5]), patch(2, &[0.0; 4]));
    let mut one = answer(&slope, &flat, &whole());
    assert_eq!(one.branches.len(), 1);
    let turn = TAU - 0.5 * zone;
    let round: Vec<[f64; 3]> = (0..=32)
        .map(|i| {
            let a = turn * f64::from(i) / 32.0;
            [scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.0]
        })
        .collect();
    let ends = Point3::from(round[0]).distance(Point3::from(round[32]));
    assert!(0.4 * zone < ends && ends < 0.6 * zone, "{ends}");
    let knots = [0.0]
        .into_iter()
        .chain((0..=32).map(f64::from))
        .chain([32.0])
        .collect();
    let knots = KnotVector::new(1, knots).unwrap();
    one.branches[0].curve =
        Arc::new(scx_nurbs::NurbsCurve::new(knots, round.clone(), None).unwrap());
    let uv = Point2::new(0.25 + 0.7e-5, 0.5);
    // the vertices at eighths of the turn from `a` to `b`
    let part = |a: usize, b: usize, back: bool| {
        let mut points: Vec<_> = (a..=b)
            .map(|k| ([uv, uv], Point3::from(round[4 * k])))
            .collect();
        if back {
            points.reverse();
        }
        FormRun {
            points,
            closed: false,
            cut: true,
        }
    };
    let is = |runs: Vec<FormRun>| held(&slope, &flat, runs, Traced::default(), &one);
    for back in [false, true] {
        assert!(is(vec![part(0, 8, back)]), "{back}");
        for other in [false, true] {
            let say = format!("{back} {other}");
            assert!(!is(vec![part(0, 8, back), part(0, 8, other)]), "{say}");
            assert!(!is(vec![part(0, 5, back), part(4, 8, other)]), "{say}");
            assert!(is(vec![part(0, 4, back), part(4, 8, other)]), "{say}");
            assert!(is(vec![part(4, 8, back), part(0, 4, other)]), "{say}");
        }
    }
    // A run steps back by no more than its vertices' bounds from the farthest place it reached,
    // along the branch: not all the way round to beside its start, a chord of 2.5e-5 (review of
    // PF7015: the branch was then taken there alone, and free for another run), nor by many
    // small steps. One such step it may take.
    let on = |i: usize, x: f64| {
        let (p, q) = (Point3::from(round[i]), Point3::from(round[i + 1]));
        ([uv, uv], p + (q - p) * x)
    };
    let then = |b: usize, more: &[_], back: bool| {
        let mut r = part(0, b, false);
        r.points.extend_from_slice(more);
        if back {
            r.points.reverse();
        }
        r
    };
    let small: Vec<_> = (1..=10)
        .map(|k| on(7, 1.0 - 1.2e-4 * f64::from(k)))
        .collect();
    let start = [on(0, 1e-4)];
    for back in [false, true] {
        assert!(!is(vec![then(8, &start, back)]), "{back}");
        for other in [false, true] {
            let mid = || part(2, 6, other);
            assert!(!is(vec![then(8, &start, back), mid()]), "{back} {other}");
            assert!(!is(vec![mid(), then(8, &start, back)]), "{back} {other}");
        }
        assert!(is(vec![then(2, &small[..1], back)]), "{back}");
        assert!(!is(vec![then(2, &small, back)]), "{back}");
    }
}

/// Two vertices stand in order only within their own two bounds, whatever stands between or
/// beside them (review of PF7015: a loosely known vertex a little ahead took the place of a tight
/// one, and the next tight one, 1.2e-5 behind the first where the two allow 2e-6, passed). A
/// vertex 7e-6 aside of a crossing is known to 1.7e-5, one on it to 1e-6.
#[test]
fn vertices_are_in_order_within_their_own_two_bounds() {
    let flat = patch(2, &[0.0; 4]);
    // z = 2 (x - 1/4).
    let slope = patch(2, &[-0.5, -0.5, 1.5, 1.5]);
    let own = answer(&slope, &flat, &whole());
    assert_eq!(own.branches.len(), 1);
    let (tight, loose) = (0.0, 7e-6);
    for (middle, placed) in [
        // the reviewed run: the first and the last of the three are out of order
        (
            vec![(0.5, tight), (0.500_001, loose), (0.499_988, tight)],
            false,
        ),
        // the same, the loose one well ahead or behind both
        (vec![(0.5, tight), (0.6, loose), (0.499_988, tight)], false),
        (
            vec![(0.5, tight), (0.499_99, loose), (0.499_988, tight)],
            false,
        ),
        // a loose vertex and a tight one, 1.2e-5 back and 2e-5 back
        (vec![(0.500_012, loose), (0.5, tight)], true),
        (vec![(0.500_012, tight), (0.5, loose)], true),
        (vec![(0.500_02, loose), (0.5, tight)], false),
        (vec![(0.500_02, tight), (0.5, loose)], false),
        // two loose ones, 3e-5 and 4e-5 back
        (vec![(0.500_03, loose), (0.5, loose)], true),
        (vec![(0.500_04, loose), (0.5, loose)], false),
        // two tight ones on either side of a loose one, in order
        (
            vec![(0.5, tight), (0.499_99, loose), (0.500_001, tight)],
            true,
        ),
    ] {
        for back in [false, true] {
            let mut points: Vec<_> = [(0.0, tight)]
                .into_iter()
                .chain(middle.iter().copied())
                .chain([(1.0, tight)])
                .map(|(y, off)| {
                    let uv = Point2::new(0.25 + off, y);
                    ([uv, uv], slope.point(uv))
                })
                .collect();
            if back {
                points.reverse();
            }
            let run = FormRun {
                points,
                closed: false,
                cut: true,
            };
            let got = held(&slope, &flat, vec![run], Traced::default(), &own);
            assert_eq!(got, placed, "{middle:?} {back}");
        }
    }
}
