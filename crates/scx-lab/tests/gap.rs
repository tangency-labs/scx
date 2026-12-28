// Written for solidcorex. Apache-2.0.
//! The proved gap between two edges (`scx_lab::gap`): a deviation between samples is found,
//! a run within the reach is proved, an exhausted budget proves nothing, and collapsed edges
//! are compared by where they are.

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_lab::gap::{Gap, Track, gap};
use scx_lab::run::{Mode, shown_body};
use scx_lab::{Point, load};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

/// Twice the default resolution (1e-5 mm): the reach of two bodies built at it.
const REACH: f64 = 2e-5;

fn line(y: f64) -> Curve {
    let Ok(l) = Line::through(Point3::new(0.0, y, 0.0), Point3::new(1.0, y, 0.0)) else {
        panic!("a line");
    };
    Curve::Line(l)
}

/// t2's cubic (1218zzCW): knots `[0 x4, .400, .4005, .401, .4015, .402, 1 x4]`, its poles
/// on the x axis at their Greville abscissae but pole 4 raised to y = `bump`. At t = .401
/// it stands `bump * 2/3` off the line (0.001 for 0.0015), between every sample of the old
/// sampled compare.
fn bumped(bump: f64) -> Curve {
    let knots = vec![
        0.0, 0.0, 0.0, 0.0, 0.400, 0.4005, 0.401, 0.4015, 0.402, 1.0, 1.0, 1.0, 1.0,
    ];
    let poles: Vec<[f64; 3]> = (0..9)
        .map(|i| {
            let g = knots
                .get(i + 1..i + 4)
                .map_or(0.0, |k| k.iter().sum::<f64>() / 3.0);
            [g, if i == 4 { bump } else { 0.0 }, 0.0]
        })
        .collect();
    let c = KnotVector::new(3, knots).and_then(|k| NurbsCurve::new(k, poles, None));
    let Ok(c) = c else {
        panic!("the cubic: {c:?}");
    };
    Curve::Nurbs(Arc::new(c))
}

fn gap_of(a: &Curve, b: &Curve, budget: u64) -> Gap {
    let (ta, tb) = (Track::curve(1, a, 0.0, 1.0), Track::curve(2, b, 0.0, 1.0));
    gap(&ta, &tb, REACH, &mut Budget::new(budget), &Stop::new())
}

#[test]
fn a_bump_between_the_samples_is_proved_apart() {
    let (cubic, flat) = (bumped(0.0015), line(0.0));
    // The old sampled compare reads the two as one curve: every dense point of the cubic
    // has y = 0.
    let (ta, tb) = (
        Track::curve(1, &cubic, 0.0, 1.0),
        Track::curve(2, &flat, 0.0, 1.0),
    );
    assert!(ta.sampled_gap(&tb) < 1e-12, "{}", ta.sampled_gap(&tb));
    // The proof finds the bump: a point of the cubic on the bump's spans proved past the
    // reach, and no farther than the bump's height.
    let g = gap_of(&cubic, &flat, scx_lab::gap::WORK);
    let Gap::Apart(w) = g else {
        panic!("not proved apart: {g:?}");
    };
    assert_eq!(w.side, 0, "{w:?}");
    assert!(w.t > 0.4 && w.t < 0.402, "{w:?}");
    assert!(w.at_least > REACH && w.at_least <= 1e-3 + 1e-12, "{w:?}");
    // Either way round.
    let g = gap_of(&flat, &cubic, scx_lab::gap::WORK);
    assert!(matches!(g, Gap::Apart(_)), "{g:?}");
}

#[test]
fn a_bump_inside_the_reach_is_proved_within() {
    // 1e-5 * 2/3 off at most: inside the reach.
    let g = gap_of(&bumped(1e-5), &line(0.0), scx_lab::gap::WORK);
    assert_eq!(g, Gap::Within);
    // The same cubic against itself.
    let c = bumped(0.0015);
    assert_eq!(gap_of(&c, &c, scx_lab::gap::WORK), Gap::Within);
}

#[test]
fn a_parallel_line_is_within_or_apart_by_its_offset() {
    assert_eq!(
        gap_of(&line(0.0), &line(1.5e-5), scx_lab::gap::WORK),
        Gap::Within
    );
    let g = gap_of(&line(0.0), &line(3e-5), scx_lab::gap::WORK);
    assert!(
        matches!(g, Gap::Apart(w) if w.at_least > REACH && w.at_least <= 3e-5),
        "{g:?}"
    );
}

#[test]
fn no_work_left_proves_nothing() {
    let c = bumped(0.0015);
    assert_eq!(gap_of(&c, &c, 0), Gap::Unresolved);
    assert_eq!(gap_of(&c, &line(0.0), 0), Gap::Unresolved);
}

#[test]
fn collapsed_edges_are_compared_where_they_are() {
    let source = "describe(\"ball\", \"a sphere\"); show(sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 2.0));";
    let body = load(source, &Point::new())
        .ok()
        .and_then(|c| shown_body(&c, Mode::Prove).ok());
    let Some(body) = body else {
        panic!("no sphere");
    };
    let tracks: Vec<Track<'_>> = body.edges().map(Track::of).collect();
    let poles: Vec<&Track<'_>> = tracks.iter().filter(|t| t.collapsed()).collect();
    let seam = tracks.iter().find(|t| !t.collapsed());
    let ([north, south], Some(seam)) = (poles.as_slice(), seam) else {
        panic!("a sphere has a seam and two poles: {tracks:?}");
    };
    let mut budget = Budget::new(scx_lab::gap::WORK);
    let stop = Stop::new();
    assert_eq!(gap(north, north, REACH, &mut budget, &stop), Gap::Within);
    // The two poles are a diameter apart, not one point.
    let g = gap(north, south, REACH, &mut budget, &stop);
    assert!(
        matches!(g, Gap::Apart(w) if (w.at_least - 4.0).abs() < 1e-9),
        "{g:?}"
    );
    assert_eq!(gap(north, seam, REACH, &mut budget, &stop), Gap::Unlike);
}

/// The x-axis line `x(u) = origin + speed * u`.
fn x_line(origin: f64, speed: f64) -> Curve {
    let l = Line::new(Point3::new(origin, 0.0, 0.0), Vec3::new(speed, 0.0, 0.0));
    let Ok(l) = l else {
        panic!("a line: {l:?}");
    };
    Curve::Line(l)
}

fn two_pow(e: i32) -> f64 {
    scx_num::fmath::powi(2.0, e)
}

#[test]
fn coincident_lines_evaluated_with_cancellation_are_never_apart() {
    // t2 1218zzDJ: two parameterisations of one stretch of the x axis. The first evaluates
    // with cancellation (to 1 and 2 at its ends in doubles); its rounded points were taken
    // as exact and the pair proved apart. The source is now enclosed: never apart.
    let big = two_pow(40);
    let s = 1.0 - two_pow(-15);
    let t = s + two_pow(-40);
    let steep = x_line(-big + two_pow(25), big + 1.0);
    let unit = x_line(0.0, 1.0);
    let (a, b) = (
        Track::curve(1, &steep, s, t),
        Track::curve(2, &unit, s, s + 1.0 + two_pow(-40)),
    );
    // the second example: true gap 1.9999999989916972e-5, inside the reach
    let steep2 = x_line(-1023.0, 1025.0);
    let (c, d) = (
        Track::curve(3, &steep2, 1.0 - two_pow(-10), 1.0 - two_pow(-45)),
        Track::curve(4, &unit, 1.0 - two_pow(-10), 1.999_979_999_970_877_8),
    );
    // t2's 2000 work units, and a budget 32 times that: never apart (the default WORK,
    // run by hand, too; it spends its whole budget, too slow for a test)
    for (x, y) in [(&a, &b), (&b, &a), (&c, &d), (&d, &c)] {
        for work in [2000, 64_000] {
            let g = gap(x, y, REACH, &mut Budget::new(work), &Stop::new());
            assert!(g.possible(), "{} against {} ({work}): {g:?}", x.id, y.id);
        }
    }
}

#[test]
fn lines_far_apart_at_a_tiny_scale_are_never_within() {
    // t2 1218zzDJ: (u, 0, 0) and (u, q, 0) over [0, 128q], reach q/4: four reaches apart
    // everywhere. Squares of 2^-600 underflow, and the pair read as within.
    for e in [-600, -540] {
        let q = two_pow(e);
        let (low, high) = (x_line(0.0, 1.0), {
            let l = Line::new(Point3::new(0.0, q, 0.0), Vec3::new(1.0, 0.0, 0.0));
            let Ok(l) = l else {
                panic!("a line: {l:?}");
            };
            Curve::Line(l)
        });
        let (a, b) = (
            Track::curve(1, &low, 0.0, 128.0 * q),
            Track::curve(2, &high, 0.0, 128.0 * q),
        );
        let g = gap(
            &a,
            &b,
            q / 4.0,
            &mut Budget::new(scx_lab::gap::WORK),
            &Stop::new(),
        );
        assert_ne!(g, Gap::Within, "q = 2^{e}");
        // below the least reach compared: outside the supported range
        assert_eq!(g, Gap::Unresolved, "q = 2^{e}");
    }
    // inside the range, the same picture at q = 2^-380 is proved apart by about 3q/4
    let q = two_pow(-380);
    let high = {
        let l = Line::new(Point3::new(0.0, q, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let Ok(l) = l else {
            panic!("a line: {l:?}");
        };
        Curve::Line(l)
    };
    let low = x_line(0.0, 1.0);
    let (a, b) = (
        Track::curve(1, &low, 0.0, 128.0 * q),
        Track::curve(2, &high, 0.0, 128.0 * q),
    );
    let g = gap(
        &a,
        &b,
        q / 4.0,
        &mut Budget::new(scx_lab::gap::WORK),
        &Stop::new(),
    );
    assert!(
        matches!(g, Gap::Apart(w) if w.at_least > q / 4.0 && w.at_least <= q),
        "{g:?}"
    );
}

#[test]
fn a_span_reversed_or_not_finite_is_unresolved() {
    // t2 1218zzDU: the quick witness clamped into [lo, hi] and panicked on these.
    let l = line(0.0);
    let good = Track::curve(1, &l, 0.0, 1.0);
    for (lo, hi) in [(1.0, 0.0), (f64::NAN, 1.0), (0.0, f64::INFINITY)] {
        let bad = Track::curve(2, &l, lo, hi);
        for (x, y) in [(&good, &bad), (&bad, &good)] {
            let g = gap(x, y, REACH, &mut Budget::new(2000), &Stop::new());
            assert_eq!(g, Gap::Unresolved, "[{lo}, {hi}]");
        }
    }
}

/// PF8132: two edges that run together end to end, parameterised apart and either way round,
/// are proved in one walk. The twisted star's 48 pairs charged 10 million units (and 11 of the
/// comparison's 12 seconds) while each way searched the whole other curve for its feet.
#[test]
fn two_edges_running_together_are_proved_in_one_walk() {
    let bezier = |poles: Vec<[f64; 3]>| {
        let n = poles.len() - 1;
        let knots = [vec![0.0; n + 1], vec![1.0; n + 1]].concat();
        let c = KnotVector::new(n, knots).and_then(|k| NurbsCurve::new(k, poles, None));
        let Ok(c) = c else {
            panic!("the curve: {c:?}");
        };
        Curve::Nurbs(Arc::new(c))
    };
    let poles = [
        [0.0, 0.0, 0.0],
        [10.0, 30.0, 5.0],
        [30.0, -10.0, 20.0],
        [40.0, 20.0, 40.0],
    ];
    let one = bezier(poles.to_vec());
    // the same curve a quarter of the reach aside, as the quartic it also is
    let Ok(raised) = scx_nurbs::bezier::elevate(&poles, 1) else {
        panic!("the quartic");
    };
    let aside: Vec<[f64; 3]> = raised
        .iter()
        .map(|&[x, y, z]| [x, y + 0.25 * REACH, z])
        .collect();
    let back: Vec<[f64; 3]> = aside.iter().rev().copied().collect();
    for other in [bezier(aside), bezier(back)] {
        let (a, b) = (
            Track::curve(1, &one, 0.0, 1.0),
            Track::curve(2, &other, 0.0, 1.0),
        );
        let mut budget = Budget::new(scx_lab::gap::WORK);
        assert_eq!(gap(&a, &b, REACH, &mut budget, &Stop::new()), Gap::Within);
        assert!(budget.used() < 1000, "{} units", budget.used());
    }
}

/// The sampled gap by its definition: every one of the 33 samples of each edge searched for its
/// foot on the other, the largest distance.
fn every_sample(a: &Track<'_>, b: &Track<'_>) -> f64 {
    let one_way = |from: &Track<'_>, to: &Track<'_>| match from.span() {
        Some((curve, lo, hi)) => (0..=32)
            .map(|i| lo + (hi - lo) * f64::from(8 * i) / 256.0)
            .map(|t| to.sampled_foot(curve.point(t)).1)
            .fold(0.0, f64::max),
        None => f64::INFINITY,
    };
    one_way(a, b).max(one_way(b, a))
}

#[test]
fn the_nearest_edge_found_with_less_work_is_the_one_every_sample_gives() {
    // edges far apart, crossing, nearly on each other, the same twice, and one of another length
    let curves = [
        line(0.0),
        bumped(0.0015),
        bumped(0.4),
        line(3e-5),
        line(7.0),
        bumped(-0.2),
        line(0.0),
    ];
    let mut tracks: Vec<Track<'_>> = (1..)
        .zip(&curves)
        .map(|(id, c)| Track::curve(id, c, 0.0, 1.0))
        .collect();
    tracks.push(Track::curve(8, &curves[2], 0.1, 0.6));
    for (i, a) in tracks.iter().enumerate() {
        let gaps: Vec<f64> = tracks.iter().map(|b| every_sample(a, b)).collect();
        for (b, &g) in tracks.iter().zip(&gaps) {
            assert_eq!(a.sampled_gap(b), g);
            assert_eq!(a.gap_between(b, 0.01, f64::INFINITY), Some(g.max(0.01)));
            // a gap equal to the bound is not below it
            assert_eq!(a.gap_between(b, 0.0, g), None);
        }
        // the first of the nearest among the others
        let nearest = (0..).zip(&gaps).skip(i + 1).fold(None, |best, (j, &g)| {
            if best.is_some_and(|(_, d)| d <= g) {
                best
            } else {
                Some((j, g))
            }
        });
        assert_eq!(
            a.sampled_nearest(tracks.iter().skip(i + 1)),
            nearest.map(|(j, g): (usize, f64)| (j - i - 1, g))
        );
    }
}
