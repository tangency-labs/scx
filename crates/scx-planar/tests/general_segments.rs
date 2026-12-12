// Written for solidcorex. Apache-2.0.
//! Ellipse arcs and cubic Béziers in a region (research 78, TA3b): areas against closed
//! forms and an independent quadrature, classification, the degenerate refusals, contacts,
//! the offset's refusal, and the walls' clearance certificate.

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    Clearance, Corner, Degenerate, Draft, OffsetError, Place, PlanarError, Polycurve, Region,
    Segment, Sense, offset_within, walls_apart,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn res(r: f64) -> Resolution {
    Resolution::new(Length::from_mm(r)).unwrap_or(Resolution::DEFAULT)
}

/// The ellipse `a` by `b` about the origin as two half arcs split at the major vertices.
fn ellipse(a: f64, b: f64) -> Vec<Segment> {
    let m = Vec2::new(a, 0.0);
    let (e, w) = (p(a, 0.0), p(-a, 0.0));
    vec![
        Segment::ellipse(p(0.0, 0.0), m, b / a, [e, w], Sense::Forward),
        Segment::ellipse(p(0.0, 0.0), m, b / a, [w, e], Sense::Forward),
    ]
}

/// Line, quarter arc, line, cubic, line, line: smooth joints but at `(0, 4)` and `(0, 0)`.
fn mixed() -> Vec<Segment> {
    vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::arc(p(4.0, 1.0), p(4.0, 0.0), p(5.0, 1.0), Sense::Forward),
        Segment::line(p(5.0, 1.0), p(5.0, 2.0)),
        Segment::cubic(p(5.0, 2.0), p(5.0, 3.0), p(3.0, 4.0), p(2.0, 4.0)),
        Segment::line(p(2.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ]
}

fn bezier(q: [Point2; 4], s: f64) -> (Point2, Vec2) {
    let t = 1.0 - s;
    let w = [t * t * t, 3.0 * t * t * s, 3.0 * t * s * s, s * s * s];
    let dw = [
        -3.0 * t * t,
        3.0 * t * t - 6.0 * t * s,
        6.0 * t * s - 3.0 * s * s,
        3.0 * s * s,
    ];
    let pt = p(
        q.iter().zip(w).map(|(c, w)| c.x * w).sum(),
        q.iter().zip(w).map(|(c, w)| c.y * w).sum(),
    );
    let d = Vec2::new(
        q.iter().zip(dw).map(|(c, w)| c.x * w).sum(),
        q.iter().zip(dw).map(|(c, w)| c.y * w).sum(),
    );
    (pt, d)
}

#[test]
fn ellipse_region_has_the_ellipse_area() {
    let r = Region::new(ellipse(4.0, 2.0), vec![], res(1e-9)).unwrap();
    let want = PI * 4.0 * 2.0;
    assert!(
        (r.area() - want).abs() < 1e-12 * want,
        "{} vs {want}",
        r.area()
    );
    assert!(!r.outer_reversed());
    // Given clockwise, it is reversed and keeps its area.
    let cw: Vec<Segment> = ellipse(4.0, 2.0)
        .iter()
        .rev()
        .map(Segment::reversed)
        .collect();
    let r = Region::new(cw, vec![], res(1e-9)).unwrap();
    assert!(r.outer_reversed());
    assert!((r.area() - want).abs() < 1e-12 * want);
}

#[test]
fn ellipse_classifies_points_near_its_boundary() {
    let r = Region::new(ellipse(4.0, 2.0), vec![], res(1e-9)).unwrap();
    assert_eq!(r.classify(p(0.0, 1.999)).unwrap(), Place::Inside);
    assert_eq!(r.classify(p(0.0, 2.001)).unwrap(), Place::Outside);
    assert_eq!(r.classify(p(3.999, 0.0)).unwrap(), Place::Inside);
    assert_eq!(r.classify(p(-4.001, 0.0)).unwrap(), Place::Outside);
    // On the curve (x = 4 cos 1, y = 2 sin 1).
    let on = p(4.0 * fmath::cos(1.0), 2.0 * fmath::sin(1.0));
    assert_eq!(r.classify(on).unwrap(), Place::Boundary);
}

#[test]
fn mixed_region_area_matches_quadrature() {
    let r = Region::new(mixed(), vec![], res(1e-9)).unwrap();
    // Shoelace of the joints, the quarter circle's segment, and the cubic's bulge past its
    // chord by Simpson's rule on 2000 panels (an independent method).
    let v = [
        p(0.0, 0.0),
        p(4.0, 0.0),
        p(5.0, 1.0),
        p(5.0, 2.0),
        p(2.0, 4.0),
        p(0.0, 4.0),
    ];
    let mut area = 0.0;
    for (a, b) in v.iter().zip(v.iter().cycle().skip(1)) {
        area += 0.5 * (a.x * b.y - a.y * b.x);
    }
    area += 0.5 * (PI / 2.0 - 1.0);
    let q = [p(5.0, 2.0), p(5.0, 3.0), p(3.0, 4.0), p(2.0, 4.0)];
    let n = 2000;
    let f = |s: f64| {
        let (pt, d) = bezier(q, s);
        0.5 * (pt.x * d.y - pt.y * d.x)
    };
    let h = 1.0 / f64::from(n);
    let mut simpson = f(0.0) + f(1.0);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        simpson += w * f(f64::from(i) * h);
    }
    simpson *= h / 3.0;
    let chord = 0.5 * (q[0].x * q[3].y - q[0].y * q[3].x);
    area += simpson - chord;
    assert!((r.area() - area).abs() < 1e-11, "{} vs {area}", r.area());
    assert_eq!(r.classify(p(4.5, 2.5)).unwrap(), Place::Inside);
    assert_eq!(r.classify(p(4.9, 3.9)).unwrap(), Place::Outside);
}

#[test]
fn cubic_turning_a_half_turn_is_refused() {
    let outer = vec![
        Segment::cubic(p(0.0, 0.0), p(2.0, 0.0), p(2.0, 2.0), p(0.0, 2.0)),
        Segment::line(p(0.0, 2.0), p(0.0, 0.0)),
    ];
    let e = Region::new(outer, vec![], res(1e-9)).unwrap_err();
    assert!(
        matches!(
            e,
            PlanarError::Degenerate {
                why: Degenerate::Turns,
                ..
            }
        ),
        "{e}"
    );
    assert_eq!(e.name(), "Degenerate.Turns");
}

#[test]
fn ellipse_end_off_its_curve_is_refused() {
    let m = Vec2::new(4.0, 0.0);
    let outer = vec![
        Segment::ellipse(
            p(0.0, 0.0),
            m,
            0.5,
            [p(4.0, 0.0), p(-4.0, 0.0)],
            Sense::Forward,
        ),
        // Its parameter is pi/2's neighbour, but the point is 0.1 off the ellipse.
        Segment::ellipse(
            p(0.0, 0.0),
            m,
            0.5,
            [p(-4.0, 0.0), p(0.0, -2.1)],
            Sense::Forward,
        ),
        Segment::line(p(0.0, -2.1), p(4.0, 0.0)),
    ];
    let e = Region::new(outer, vec![], res(1e-9)).unwrap_err();
    assert_eq!(e.name(), "Degenerate.EndOffCircle", "{e}");
}

#[test]
fn hole_touching_the_ellipse_is_refused() {
    let c = p(3.0, 0.0);
    let hole = vec![
        Segment::arc(c, p(4.0, 0.0), p(2.0, 0.0), Sense::Forward),
        Segment::arc(c, p(2.0, 0.0), p(4.0, 0.0), Sense::Forward),
    ];
    let e = Region::new(ellipse(4.0, 2.0), vec![hole], res(1e-9)).unwrap_err();
    assert_eq!(e.name(), "Touching", "{e}");
    // Moved in by a tenth it is apart and inside.
    let c = p(2.9, 0.0);
    let hole = vec![
        Segment::arc(c, p(3.9, 0.0), p(1.9, 0.0), Sense::Forward),
        Segment::arc(c, p(1.9, 0.0), p(3.9, 0.0), Sense::Forward),
    ];
    let r = Region::new(ellipse(4.0, 2.0), vec![hole], res(1e-9)).unwrap();
    assert!((r.area() - (8.0 * PI - PI)).abs() < 1e-11);
}

#[test]
fn offset_refuses_a_general_region() {
    let r = Region::new(mixed(), vec![], res(1e-9)).unwrap();
    let o = offset_within(&r, Draft::new(0.1).unwrap(), Corner::Extend, 1.0);
    assert!(o.first_event().is_none());
    let e = o.section(0.5).unwrap_err();
    assert!(
        matches!(e, OffsetError::GeneralCurve { at } if at.segment == 3),
        "{e}"
    );
    assert!(o.joints_at(0.5).is_err());
}

/// Leaning out, the ellipse's moved halves separate, so they are proved apart far past its
/// width; a hole 0.1 from the ellipse, both moving toward each other, is apart for a reach
/// of 0.02 and not proved for 0.2 (they meet at 0.05).
#[test]
fn walls_apart_follows_the_lean() {
    let r = Region::new(ellipse(4.0, 2.0), vec![], res(1e-5)).unwrap();
    for (offset, reach) in [(0.9, 0.9), (-3.0, 3.0), (-10.0, 10.0)] {
        assert_eq!(walls_apart(&r, offset, reach), Clearance::Apart, "{offset}");
    }
    let c = p(2.9, 0.0);
    let hole = vec![
        Segment::arc(c, p(3.9, 0.0), p(1.9, 0.0), Sense::Forward),
        Segment::arc(c, p(1.9, 0.0), p(3.9, 0.0), Sense::Forward),
    ];
    let r = Region::new(ellipse(4.0, 2.0), vec![hole], res(1e-5)).unwrap();
    assert_eq!(walls_apart(&r, 0.02, 0.02), Clearance::Apart);
    assert!(matches!(
        walls_apart(&r, 0.2, 0.2),
        Clearance::Undecided { .. }
    ));
}

/// The general segments `Region::new` keeps, or reads as a line or arc (PF1126).
fn first(outer: Vec<Segment>) -> Option<Segment> {
    let r = Region::new(outer, vec![], res(1e-6)).ok()?;
    r.outer().segments().first().copied()
}

fn closed_by_lines(s: Segment) -> Vec<Segment> {
    let (a, b) = (s.start(), s.end());
    vec![
        s,
        Segment::line(b, p(b.x, 20.0)),
        Segment::line(p(b.x, 20.0), p(a.x, 20.0)),
        Segment::line(p(a.x, 20.0), a),
    ]
}

/// A cubic on its chord, running forward, is the line; one bowing off it by more than
/// rounding (a thousandth of the resolution at most), or running back along it, stays the
/// cubic (the pin's `p3::sweeps::straight_bound`, #26596).
#[test]
fn a_cubic_on_its_chord_is_read_as_the_line() {
    let a = p(0.0, 0.0);
    let b = p(30.0, 0.0);
    let on = Segment::cubic(a, p(10.0, 0.0), p(20.0, 0.0), b);
    assert_eq!(first(closed_by_lines(on)), Some(Segment::line(a, b)));
    // Off its chord by rounding (128 ulps of 30 is 8.5e-13): still the line.
    let rounded = Segment::cubic(a, p(10.0, -4e-13), p(20.0, 4e-13), b);
    assert_eq!(first(closed_by_lines(rounded)), Some(Segment::line(a, b)));
    // Within the resolution of its chord but past rounding: the cubic it is. Read as the
    // line before #26596 (changed on purpose).
    let near = Segment::cubic(a, p(10.0, -4e-7), p(20.0, 4e-7), b);
    assert_eq!(first(closed_by_lines(near)), Some(near));
    let bowed = Segment::cubic(a, p(10.0, -1e-5), p(20.0, -1e-5), b);
    assert_eq!(first(closed_by_lines(bowed)), Some(bowed));
    // Running back along its chord: no line (a region refuses it as folded on itself).
    let back = Segment::cubic(a, p(20.0, 0.0), p(10.0, 0.0), b);
    assert_eq!(back.exact_form(1e-6), back);
}

/// An ellipse arc of ratio one is the circular arc between its ends, the same way round;
/// one whose semi-axes differ by more than the resolution stays the ellipse arc.
#[test]
fn a_circular_ellipse_arc_is_read_as_the_arc() {
    let (c, a, b) = (p(5.0, 0.0), p(0.0, 0.0), p(10.0, 0.0));
    let circle = Segment::ellipse(c, Vec2::new(-5.0, 0.0), 1.0, [a, b], Sense::Reversed);
    assert_eq!(
        first(closed_by_lines(circle)),
        Some(Segment::arc(c, a, b, Sense::Reversed))
    );
    let oval = Segment::ellipse(c, Vec2::new(-5.0, 0.0), 0.999, [a, b], Sense::Reversed);
    assert_eq!(first(closed_by_lines(oval)), Some(oval));
}

/// `a` and `b` agree to `tol` relative to the larger of them and 1.
fn near(a: Vec2, b: Vec2, tol: f64) -> bool {
    (a - b).length() <= tol * a.length().max(b.length()).max(1.0)
}

/// `Segment::derivatives` (SolidCraft's `Seg2Geom::derivatives`, PF1591 B12): the closed forms
/// of a line, an arc and a cubic exactly; every kind's first derivative is `derivative_at`, and
/// each higher order is the central difference of the order below; past order 4 and at a NaN
/// parameter it refuses.
#[test]
fn derivatives_to_order_four_follow_each_kind_exactly() {
    use scx_planar::MAX_DERIVATIVE_ORDER;
    let line = Segment::line(p(1.0, 2.0), p(4.0, 6.0));
    let d = line.derivatives(0.3, 4).unwrap_or_default();
    assert_eq!(
        d,
        vec![Vec2::new(3.0, 4.0), Vec2::ZERO, Vec2::ZERO, Vec2::ZERO]
    );

    // the quarter of the unit circle from (1, 0) to (0, 1): (cos ps, sin ps), p = pi / 2
    let arc = Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), Sense::Forward);
    let (s, h) = (0.4, PI / 2.0);
    let (sn, cs) = fmath::sin_cos(h * s);
    let want = [
        Vec2::new(-sn, cs) * h,
        Vec2::new(-cs, -sn) * (h * h),
        Vec2::new(sn, -cs) * (h * h * h),
        Vec2::new(cs, sn) * (h * h * h * h),
    ];
    let got = arc.derivatives(s, 4).unwrap_or_default();
    assert_eq!(got.len(), 4);
    for (g, w) in got.iter().zip(want) {
        assert!(near(*g, w, 1e-14), "arc: {g:?} vs {w:?}");
    }

    let (q0, q1, q2, q3) = (p(0.0, 0.0), p(1.0, 3.0), p(4.0, -1.0), p(6.0, 2.0));
    let cubic = Segment::cubic(q0, q1, q2, q3);
    let third = ((q3 - q0) - (q2 - q1) * 3.0) * 6.0;
    let got = cubic.derivatives(0.7, 4).unwrap_or_default();
    assert!(near(got[2], third, 1e-14), "{:?} vs {third:?}", got[2]);
    assert_eq!(got[3], Vec2::ZERO);

    let bez = Segment::bezier(&[
        p(0.0, 0.0),
        p(1.0, 2.0),
        p(2.0, 3.0),
        p(4.0, 3.0),
        p(5.0, 1.0),
        p(6.0, 0.0),
    ]);
    let kinds = [
        Some(line),
        Some(arc),
        Some(cubic),
        Some(Segment::ellipse(
            p(1.0, -1.0),
            Vec2::new(3.0, 1.0),
            0.5,
            [p(4.0, 0.0), p(-2.0, -2.0)],
            Sense::Forward,
        )),
        Segment::rational(p(0.0, 0.0), p(2.0, 2.0), p(4.0, 0.0), 2.5),
        bez,
    ];
    assert_eq!(kinds.iter().flatten().count(), 6, "every kind is built");
    let e = 1e-4;
    for seg in kinds.into_iter().flatten() {
        for s in [0.0, 0.35, 0.8] {
            let d = seg.derivatives(s, MAX_DERIVATIVE_ORDER).unwrap_or_default();
            assert_eq!(d.len(), MAX_DERIVATIVE_ORDER, "{seg:?}");
            assert!(near(d[0], seg.derivative_at(s), 1e-12), "{seg:?} at {s}");
            let lo = seg
                .derivatives(s - e, MAX_DERIVATIVE_ORDER)
                .unwrap_or_default();
            let hi = seg
                .derivatives(s + e, MAX_DERIVATIVE_ORDER)
                .unwrap_or_default();
            for j in 1..MAX_DERIVATIVE_ORDER {
                let diff = (hi[j - 1] - lo[j - 1]) / (2.0 * e);
                assert!(near(d[j], diff, 1e-5), "{seg:?} order {} at {s}", j + 1);
            }
        }
        assert_eq!(seg.derivatives(0.5, 2).map(|d| d.len()), Some(2));
        assert_eq!(seg.derivatives(0.5, 0), Some(vec![]));
        assert!(seg.derivatives(0.5, MAX_DERIVATIVE_ORDER + 1).is_none());
        assert!(seg.derivatives(f64::NAN, 1).is_none());
    }
}

/// The `n + 1` points of `seg` at even steps of its parameter.
fn samples(seg: &Segment, n: u32) -> Vec<Point2> {
    (0..=n)
        .map(|i| seg.point_at(f64::from(i) / f64::from(n)))
        .collect()
}

/// `|P'|` integrated over `[0, 1]` by Simpson's rule on `n` (even) steps.
fn simpson_length(seg: &Segment, n: u32) -> f64 {
    let f = |i: u32| seg.derivative_at(f64::from(i) / f64::from(n)).length();
    let mut sum = f(0) + f(n);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(i);
    }
    sum / (3.0 * f64::from(n))
}

/// One of each kind, for the measures below.
fn one_of_each() -> Vec<Segment> {
    let kinds = [
        Some(Segment::line(p(1.0, 2.0), p(4.0, -2.0))),
        Some(Segment::arc(
            p(0.0, 0.0),
            p(2.0, 0.0),
            p(-1.2, 1.6),
            Sense::Forward,
        )),
        Some(Segment::arc(
            p(1.0, 1.0),
            p(1.0, 3.0),
            p(3.0, 1.0),
            Sense::Reversed,
        )),
        Some(Segment::circle(p(1.0, -1.0), 1.5, Sense::Forward)),
        Some(Segment::ellipse(
            p(1.0, -1.0),
            Vec2::new(3.0, 1.0),
            0.5,
            [p(4.0, 0.0), p(-2.0, -2.0)],
            Sense::Forward,
        )),
        Some(Segment::cubic(
            p(0.0, 0.0),
            p(1.0, 3.0),
            p(4.0, -1.0),
            p(6.0, 2.0),
        )),
        Segment::rational(p(0.0, 0.0), p(2.0, 2.0), p(4.0, 0.0), 2.5),
        Segment::bezier(&[
            p(0.0, 0.0),
            p(1.0, 2.0),
            p(2.0, 3.0),
            p(4.0, 3.0),
            p(5.0, 1.0),
            p(6.0, 0.0),
        ]),
    ];
    let out: Vec<Segment> = kinds.into_iter().flatten().collect();
    assert_eq!(out.len(), 8, "every kind is built");
    out
}

/// `Segment::bounds` (PF1591 B15): every kind's box holds a dense sample of it and is no more
/// than a hair larger than the sample's box for the conics (their extremes are exact); a
/// quarter arc's box is the unit square; a number not finite gives none.
#[test]
fn bounds_hold_each_kind_and_are_tight_for_the_conics() {
    for seg in one_of_each() {
        let b = seg.bounds();
        assert!(b.is_some(), "{seg:?}");
        let Some(b) = b else { continue };
        let pts = samples(&seg, 20_000);
        for q in &pts {
            // point_at rounds (a line's at 1 can miss its end by an ulp)
            let e = 1e-14 * (1.0 + q.x.abs().max(q.y.abs()));
            assert!(
                q.x >= b.x_min() - e
                    && q.x <= b.x_max() + e
                    && q.y >= b.y_min() - e
                    && q.y <= b.y_max() + e,
                "{seg:?}: {q:?} outside {b:?}"
            );
        }
        if seg.ellipse_angles().is_some()
            || matches!(seg, Segment::Arc { .. } | Segment::Circle { .. })
        {
            let fold = |f: fn(&Point2) -> f64| pts.iter().map(f).fold(f64::NAN, f64::min);
            let fold_hi = |f: fn(&Point2) -> f64| pts.iter().map(f).fold(f64::NAN, f64::max);
            let slack = 1e-6;
            assert!(b.x_min() >= fold(|q| q.x) - slack && b.x_max() <= fold_hi(|q| q.x) + slack);
            assert!(b.y_min() >= fold(|q| q.y) - slack && b.y_max() <= fold_hi(|q| q.y) + slack);
        }
    }
    let quarter = Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), Sense::Forward);
    let b = quarter.bounds();
    assert!(b.is_some_and(|b| b.x_min().abs() < 1e-12
        && b.y_min().abs() < 1e-12
        && (b.x_max() - 1.0).abs() < 1e-12
        && (b.y_max() - 1.0).abs() < 1e-12));
    assert!(
        Segment::line(p(0.0, 0.0), p(f64::NAN, 1.0))
            .bounds()
            .is_none()
    );
    assert!(
        Segment::cubic(p(0.0, 0.0), p(f64::INFINITY, 0.0), p(1.0, 1.0), p(2.0, 0.0))
            .bounds()
            .is_none()
    );
}

/// `Segment::split_at` and `part` (PF1591 B17, sheet metal's `Seg::split_at`): each piece is
/// of its kind (a circle's an arc), the halves meet at `points().point(s)` and keep the given
/// ends, and every piece's points lie on the segment where its parameter says (a
/// hyperbola's piece, whose weights are put back in standard form, lies on the curve).
#[test]
fn parts_keep_their_kind_and_lie_on_the_segment() {
    for seg in one_of_each() {
        let (s0, s1) = (0.2, 0.7);
        let piece = seg.part(s0, s1);
        assert!(piece.is_some(), "{seg:?}");
        let Some(piece) = piece else { continue };
        let want = if matches!(seg, Segment::Circle { .. }) {
            scx_planar::SegmentKind::Arc
        } else {
            seg.kind()
        };
        assert_eq!(piece.kind(), want, "{seg:?}");
        assert!(piece.start().distance(seg.point_at(s0)) < 1e-12);
        assert!(piece.end().distance(seg.point_at(s1)) < 1e-12);
        let dense = samples(&seg, 40_000);
        for u in [0.1, 0.5, 0.9] {
            let q = piece.point_at(u);
            if matches!(seg, Segment::Conic { .. }) {
                let gap = dense.iter().map(|d| d.distance(q)).fold(f64::MAX, f64::min);
                assert!(gap < 1e-4, "{seg:?}: {q:?} is {gap} off");
            } else {
                let on = seg.point_at(s0 + u * (s1 - s0));
                assert!(q.distance(on) < 1e-9, "{seg:?} at {u}: {q:?} vs {on:?}");
            }
        }
        let halves = seg.split_at(0.4);
        assert!(halves.is_some(), "{seg:?}");
        if let Some((a, b)) = halves {
            assert_eq!(a.end(), b.start());
            assert_eq!(a.end(), seg.points().point(0.4));
            assert_eq!((a.start(), b.end()), (seg.start(), seg.end()));
        }
        assert_eq!(seg.part(0.0, 1.0), Some(seg));
        assert!(seg.split_at(0.0).is_none() && seg.split_at(1.0).is_none());
        assert!(seg.split_at(f64::NAN).is_none() && seg.part(0.5, 0.5).is_none());
        assert!(seg.part(-0.1, 0.5).is_none() && seg.part(0.5, 1.1).is_none());
    }
    // a sliver of an arc whose ends round past each other is refused, never read as a whole
    // turn: a quarter turn on from the start's angle, the float nearest pi/2, the plain point
    // a hair further on reads that angle again, whose cosine (6.1e-17) puts it just before the
    // start
    let arc = Segment::arc(p(0.0, 0.0), p(0.0, 1.0), p(-1.0, 0.0), Sense::Forward);
    assert!(arc.part(0.0, 1e-300).is_none());
    // a sliver whose ends stay apart is that sliver (PF2583: the interval middle rounded its
    // far end onto the start, so it was refused before), its length the share of the turn
    let arc = Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), Sense::Forward);
    let sliver = arc.part(0.0, 1e-300);
    assert!(sliver.is_some_and(|s| {
        s.start() == p(1.0, 0.0)
            && s.end().x == 1.0
            && s.end().y > 0.0
            && s.length(0.0).is_some_and(|l| l.max() < 2e-300)
    }));
}

/// `Segment::length` (PF1591 B22, sheet metal's `Seg::length`): an enclosure that holds each
/// kind's length (closed forms for the line, arcs and circle, a fine Simpson sum for the
/// rest, whose error is far inside the tolerance), at most about `tol` wide.
#[test]
fn length_encloses_each_kind() {
    let tol = 1e-6;
    for seg in one_of_each() {
        let l = seg.length(tol);
        assert!(l.is_some(), "{seg:?}");
        let Some(l) = l else { continue };
        let want = match seg {
            Segment::Line { start, end } => start.distance(end),
            Segment::Circle { radius, .. } => 2.0 * PI * radius,
            _ => simpson_length(&seg, 20_000),
        };
        assert!(
            l.min() <= want + 1e-9 && want - 1e-9 <= l.max(),
            "{seg:?}: {want} outside {l:?}"
        );
        assert!(l.max() - l.min() <= 2.0 * tol, "{seg:?}: {l:?} too wide");
    }
    // a quarter of the circle of radius 2: pi exactly, within rounding
    let quarter = Segment::arc(p(0.0, 0.0), p(2.0, 0.0), p(0.0, 2.0), Sense::Forward);
    assert!(
        quarter
            .length(tol)
            .is_some_and(|l| l.min() <= PI && PI <= l.max() && l.max() - l.min() < 1e-12)
    );
    // the ellipse 3 by 1 as two half arcs: its perimeter 13.364893220555... (Simpson above)
    let (lo, hi) = ellipse(3.0, 1.0)
        .iter()
        .filter_map(|s| s.length(tol))
        .fold((0.0, 0.0), |(lo, hi), l| (lo + l.min(), hi + l.max()));
    let perimeter = 13.364_893_220_555;
    assert!(
        lo <= perimeter && perimeter <= hi && hi - lo <= 4.0 * tol,
        "{lo} {hi}"
    );
    assert!(
        Segment::line(p(0.0, 0.0), p(f64::NAN, 0.0))
            .length(tol)
            .is_none()
    );
}

/// How far `q` is from the segment `a b`.
fn to_chord(q: Point2, a: Point2, b: Point2) -> f64 {
    let d = b - a;
    let t = ((q - a).dot(d) / d.length_squared()).clamp(0.0, 1.0);
    q.distance(a + d * t)
}

/// `Segment::chord_count` and `polyline` (PF1591 B19, SolidCraft's `Seg2Geom::chords` and
/// `polyline`): for each kind, every point of the segment between two polyline points lies
/// within `tol` of their chord; the ends are the segment's own; a line is its two ends; a
/// `tol` not above 0 gives none.
#[test]
fn polylines_keep_within_their_tolerance() {
    let tol = 1e-3;
    for seg in one_of_each() {
        let pts = seg.polyline(tol);
        assert!(pts.is_some(), "{seg:?}");
        let Some(pts) = pts else { continue };
        assert_eq!(pts.first(), Some(&seg.start()));
        assert_eq!(pts.last(), Some(&seg.end()));
        let n = pts.len() - 1;
        if matches!(seg, Segment::Line { .. }) {
            assert_eq!(n, 1);
            continue;
        }
        assert!(
            (2..=scx_planar::MAX_POLYLINE_PIECES).contains(&n),
            "{seg:?}: {n}"
        );
        let nf = n as f64;
        for (i, w) in pts.windows(2).enumerate() {
            for j in 1..20 {
                let s = (i as f64 + f64::from(j) / 20.0) / nf;
                let gap = to_chord(seg.point_at(s), w[0], w[1]);
                assert!(gap <= tol * (1.0 + 1e-9), "{seg:?}: chord {i} strays {gap}");
            }
        }
        let count = seg.chord_count(tol).unwrap_or(f64::NAN);
        assert!(count.is_finite() && count > 0.0, "{seg:?}");
        assert!(seg.polyline(0.0).is_none() && seg.chord_count(f64::NAN).is_none());
    }
}

/// The centroid of the closed polyline through dense samples of `segs` (a check, not a rule).
fn sampled_centroid(segs: &[Segment]) -> Point2 {
    let mut pts = Vec::new();
    for s in segs {
        let n = 100_000;
        pts.extend((0..n).map(|i| s.point_at(f64::from(i) / f64::from(n))));
    }
    let (mut a2, mut cx, mut cy) = (0.0, 0.0, 0.0);
    for (p, q) in pts.iter().zip(pts.iter().skip(1).chain(pts.first())) {
        let k = p.x * q.y - q.x * p.y;
        a2 += k;
        cx += (p.x + q.x) * k;
        cy += (p.y + q.y) * k;
    }
    p(cx / (3.0 * a2), cy / (3.0 * a2))
}

/// `Region::centroid`, `Loop::centroid`, `Loop::polyline` (PF1591 B20, B19): closed forms for
/// a square, a half disc and a half ellipse; a square less a disc; regions closed by a cubic,
/// a degree-5 Bezier and hyperbola arcs (a weight above and below the closed form's cut)
/// against a dense polyline's centroid.
#[test]
fn centroids_follow_the_exact_area_moments() {
    let near = |a: Point2, b: Point2, tol: f64| a.distance(b) <= tol;
    let sq = |x0: f64, y0: f64, s: f64| {
        let c = [p(x0, y0), p(x0 + s, y0), p(x0 + s, y0 + s), p(x0, y0 + s)];
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let r = Region::new(sq(0.0, 0.0, 2.0), vec![], res(1e-9)).unwrap();
    assert!(r.centroid().is_some_and(|c| near(c, p(1.0, 1.0), 1e-15)));
    assert_eq!(r.outer().polyline(1e-3).map(|v| v.len()), Some(4));

    let half_disc = vec![
        Segment::line(p(-1.0, 0.0), p(1.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(-1.0, 0.0), Sense::Forward),
    ];
    let r = Region::new(half_disc, vec![], res(1e-9)).unwrap();
    let want = p(0.0, 4.0 / (3.0 * PI));
    assert!(
        r.centroid().is_some_and(|c| near(c, want, 1e-15)),
        "{:?}",
        r.centroid()
    );
    assert!(r.outer().centroid().is_some_and(|c| near(c, want, 1e-15)));

    let (a, b) = (3.0, 1.5);
    let half_ellipse = vec![
        Segment::line(p(-a, 0.0), p(a, 0.0)),
        Segment::ellipse(
            p(0.0, 0.0),
            Vec2::new(a, 0.0),
            b / a,
            [p(a, 0.0), p(-a, 0.0)],
            Sense::Forward,
        ),
    ];
    let r = Region::new(half_ellipse, vec![], res(1e-9)).unwrap();
    let want = p(0.0, 4.0 * b / (3.0 * PI));
    assert!(
        r.centroid().is_some_and(|c| near(c, want, 1e-14)),
        "{:?}",
        r.centroid()
    );

    // a 4 x 4 square less the unit disc at (1.5, 1.5): (16 (2, 2) - pi (1.5, 1.5)) / (16 - pi)
    let hole = vec![Segment::circle(p(1.5, 1.5), 1.0, Sense::Reversed)];
    let r = Region::new(sq(0.0, 0.0, 4.0), vec![hole], res(1e-9)).unwrap();
    let k = 1.0 / (16.0 - PI);
    let want = p((32.0 - 1.5 * PI) * k, (32.0 - 1.5 * PI) * k);
    assert!(
        r.centroid().is_some_and(|c| near(c, want, 1e-14)),
        "{:?}",
        r.centroid()
    );

    let closed_by = |curve: Segment| vec![curve, Segment::line(curve.end(), curve.start())];
    let curves = [
        Some(Segment::cubic(
            p(0.0, 0.0),
            p(1.0, 3.0),
            p(4.0, 2.0),
            p(6.0, 0.0),
        )),
        Segment::bezier(&[
            p(0.0, 0.0),
            p(1.0, 2.0),
            p(2.0, 3.0),
            p(4.0, 3.0),
            p(5.0, 1.0),
            p(6.0, 0.0),
        ]),
        Segment::rational(p(0.0, 0.0), p(2.0, 2.0), p(4.0, 0.0), 2.5),
        Segment::rational(p(0.0, 0.0), p(2.0, 2.0), p(4.0, 0.0), 1.05),
        Segment::rational(p(0.0, 0.0), p(2.0, 2.0), p(4.0, 0.0), 40.0),
    ];
    for curve in curves.into_iter().flatten() {
        let segs = closed_by(curve);
        let r = Region::new(segs.clone(), vec![], res(1e-9)).unwrap();
        let want = sampled_centroid(&segs);
        let got = r.centroid();
        assert!(
            got.is_some_and(|c| near(c, want, 1e-8)),
            "{curve:?}: {got:?} vs {want:?}"
        );
    }
}

/// `Region::interior_point` (PF1591 B20): the centroid when it is inside; otherwise a point
/// proved inside (here a square whose centroid is in its hole).
#[test]
fn interior_points_are_classified_inside() {
    let sq: Vec<Segment> = {
        let c = [p(-2.0, -2.0), p(2.0, -2.0), p(2.0, 2.0), p(-2.0, 2.0)];
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect()
    };
    let r = Region::new(sq.clone(), vec![], res(1e-9)).unwrap();
    assert!(
        r.interior_point()
            .is_some_and(|q| q.distance(p(0.0, 0.0)) < 1e-15)
    );
    let hole = vec![Segment::circle(p(0.0, 0.0), 1.0, Sense::Reversed)];
    let r = Region::new(sq, vec![hole], res(1e-9)).unwrap();
    let q = r.interior_point();
    assert!(q.is_some());
    if let Some(q) = q {
        assert_eq!(r.classify(q).ok(), Some(Place::Inside), "{q:?}");
    }
}

#[test]
fn closest_params_find_the_nearest_point_of_each_kind() {
    // Exact cases: the projection on a line, the angle on an arc, the nearer end off it.
    let line = Segment::line(p(0.0, 0.0), p(4.0, 0.0));
    assert_eq!(line.closest_param(p(1.0, 3.0)), Some(0.25));
    assert_eq!(line.closest_param(p(-2.0, 1.0)), Some(0.0));
    assert_eq!(line.closest_param(p(9.0, 1.0)), Some(1.0));
    assert_eq!(line.distance_to(p(1.0, 3.0)), Some(3.0));
    let quarter = Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), Sense::Forward);
    let s = quarter.closest_param(p(2.0, 2.0)).unwrap();
    assert!((s - 0.5).abs() < 1e-15, "{s}");
    assert_eq!(quarter.closest_param(p(1.0, -0.1)), Some(0.0));
    assert_eq!(quarter.closest_param(p(-1.0, 0.1)), Some(1.0));
    // An ellipse's nearest point to a point on its major axis beyond it is the vertex.
    let ellipse = Segment::ellipse(
        p(0.0, 0.0),
        Vec2::new(2.0, 0.0),
        0.5,
        [p(0.0, -1.0), p(0.0, 1.0)],
        Sense::Forward,
    );
    let s = ellipse.closest_param(p(5.0, 0.0)).unwrap();
    assert!((s - 0.5).abs() < 1e-12, "{s}");
    assert!((ellipse.distance_to(p(5.0, 0.0)).unwrap() - 3.0).abs() < 1e-12);
    // Every kind: no denser sample is nearer, and the place is a stationary one.
    for seg in one_of_each() {
        for q in [
            p(0.3, 0.7),
            p(2.0, 1.0),
            p(5.0, -3.0),
            p(-1.0, 4.0),
            p(1.0, -1.0),
            p(3.0, 1.5),
        ] {
            let s = seg.closest_param(q).unwrap();
            assert!((0.0..=1.0).contains(&s));
            let d = seg.distance_to(q).unwrap();
            if !matches!(
                seg.kind(),
                scx_planar::SegmentKind::Line
                    | scx_planar::SegmentKind::Arc
                    | scx_planar::SegmentKind::Circle
            ) {
                assert_eq!(d, seg.point_at(s).distance(q));
            }
            let n = 20_000;
            let sampled = (0..=n)
                .map(|i| seg.point_at(f64::from(i) / f64::from(n)).distance(q))
                .fold(f64::INFINITY, f64::min);
            assert!(
                d <= sampled + 1e-12,
                "{seg:?} {q:?}: {d} > sampled {sampled}"
            );
            assert!(
                d >= sampled - 1e-6,
                "{seg:?} {q:?}: {d} far below sampled {sampled}"
            );
        }
    }
    assert_eq!(line.closest_param(p(f64::NAN, 0.0)), None);
}

/// PF19-a2: a joint is smooth for walls moved by `moved` when its unit tangents differ by
/// at most the zone over `moved` (the moved ends within the zone), just inside that and
/// not just past it, whichever side it turns; past `smooth_joint`'s `1e-9` but inside the
/// rule, a kink between an arc and a cubic. Two lines meet exactly, so they keep
/// `smooth_joint` alone; a `moved` not finite reads `smooth_joint` alone; tangents turned
/// back are never smooth.
#[test]
fn a_joint_is_smooth_while_its_moved_ends_are_within_the_zone() {
    let r = Resolution::DEFAULT;
    let zone = r.zone().mm();
    let moved = 14.0;
    let arc = Segment::arc(p(0.0, 0.0), p(0.0, -5.0), p(0.0, 5.0), Sense::Forward);
    // the arc arrives at (0, 5) along (-1, 0)
    let cubic = |turn: f64| {
        let (s, c) = (fmath::sin(turn), fmath::cos(turn));
        Segment::cubic(
            p(0.0, 5.0),
            p(-3.3 * c, 5.0 - 3.3 * s),
            p(-6.0, 3.3),
            p(-6.0, 0.0),
        )
    };
    let turn = |gap: f64| 2.0 * fmath::asin(0.5 * gap / moved);
    for side in [1.0, -1.0] {
        let under = cubic(side * turn(0.9 * zone));
        let over = cubic(side * turn(1.1 * zone));
        assert!(!scx_planar::smooth_joint(&arc, &under));
        assert!(scx_planar::smooth_joint_moved(&arc, &under, moved, r));
        assert!(scx_planar::smooth_joint_moved(&arc, &under, -moved, r));
        assert!(!scx_planar::smooth_joint_moved(&arc, &over, moved, r));
        assert!(!scx_planar::smooth_joint_moved(&arc, &under, f64::NAN, r));
    }
    let a = Segment::line(p(0.0, 0.0), p(1.0, 0.0));
    let b = Segment::line(p(1.0, 0.0), p(2.0, 1e-8));
    assert!(!scx_planar::smooth_joint_moved(&a, &b, 1.0, r));
    let back = Segment::line(p(1.0, 0.0), p(0.0, 1e-12));
    let arc_back = Segment::arc(p(1.0, 1.0), p(1.0, 0.0), p(2.0, 1.0), Sense::Forward);
    assert!(!scx_planar::smooth_joint_moved(&back, &arc_back, 1e-9, r));
}

/// The pin's `a_profile_with_a_piece_shorter_than_its_bend_shows_sweeps_one_wall` (#26596),
/// at the segment: a Hermite piece 1.5e-4 long of the circle of radius 1 about (70, 20) lies
/// 2.8e-9 off its chord, well inside the resolution, yet it is no line: read in a polycurve
/// between its neighbours it stays the cubic it is, so the curve keeps its tangent at both
/// joints.
#[test]
fn a_short_bent_piece_stays_a_cubic() {
    let c = p(70.0, 20.0);
    let on = |t: f64| p(c.x + fmath::cos(t), c.y + fmath::sin(t));
    let tangent = |t: f64| Vec2::new(-fmath::sin(t), fmath::cos(t));
    let hermite = |t0: f64, t1: f64| {
        let h = t1 - t0;
        Segment::cubic(
            on(t0),
            on(t0) + tangent(t0) * (h / 3.0),
            on(t1) - tangent(t1) * (h / 3.0),
            on(t1),
        )
    };
    let at = [0.0, 0.5, 0.5 + 1.5e-4, 1.0 + 1.5e-4];
    let pieces: Vec<Segment> = at.windows(2).map(|w| hermite(w[0], w[1])).collect();
    let short = pieces[1];
    let res = Resolution::DEFAULT;
    assert_eq!(short.exact_form(res.zone().mm()), short);
    let chain = Polycurve::new(pieces.clone(), res).unwrap();
    assert_eq!(chain.segments(), pieces.as_slice());
}

/// `int (x dy - y dx) / 2` along a cubic, by composite Simpson on its exact derivative.
fn cubic_green(q: [Point2; 4]) -> f64 {
    let at = |t: f64| {
        let s = 1.0 - t;
        let w = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
        let dw = [
            -3.0 * s * s,
            3.0 * s * s - 6.0 * s * t,
            6.0 * s * t - 3.0 * t * t,
            3.0 * t * t,
        ];
        let sum = |w: [f64; 4], f: fn(&Point2) -> f64| {
            w.iter().zip(&q).map(|(w, c)| w * f(c)).sum::<f64>()
        };
        let (x, y) = (sum(w, |c| c.x), sum(w, |c| c.y));
        let (dx, dy) = (sum(dw, |c| c.x), sum(dw, |c| c.y));
        0.5 * (x * dy - y * dx)
    };
    let n = 2000;
    let h = 1.0 / f64::from(n);
    let mut acc = at(0.0) + at(1.0);
    for i in 1..n {
        acc += if i % 2 == 1 { 4.0 } else { 2.0 } * at(f64::from(i) * h);
    }
    acc * h / 3.0
}

/// PF1707: an S-cubic's end legs are parallel, yet its tangent stays within the cone of its
/// legs, which is under a half turn. The bisector of the hull's extreme legs proves it.
#[test]
fn an_s_cubic_whose_legs_span_less_than_a_half_turn_is_a_region_edge() {
    // each S-cubic closed by a box around it (the chord would cross the curve)
    for (q, far) in [
        (
            [p(40.0, 20.0), p(30.0, 35.0), p(10.0, 5.0), p(0.0, 20.0)],
            [p(0.0, -10.0), p(40.0, -10.0)],
        ),
        (
            [p(0.0, 0.0), p(10.0, 15.0), p(30.0, -10.0), p(40.0, 5.0)],
            [p(40.0, 30.0), p(0.0, 30.0)],
        ),
    ] {
        let ring = [q[3], far[0], far[1], q[0]];
        let mut outer = vec![Segment::cubic(q[0], q[1], q[2], q[3])];
        let mut want = cubic_green(q);
        for w in ring.windows(2) {
            outer.push(Segment::line(w[0], w[1]));
            want += 0.5 * (w[0].x * w[1].y - w[0].y * w[1].x);
        }
        let r = Region::new(outer, vec![], res(1e-9)).unwrap();
        assert!(
            (r.area().abs() - want.abs()).abs() < 1e-9,
            "{} vs {want}",
            r.area()
        );
    }
}

/// Legs spanning more than a half turn stay refused, whichever legs are the extreme ones.
#[test]
fn a_cubic_whose_legs_span_past_a_half_turn_is_still_refused() {
    let outer = vec![
        Segment::cubic(p(0.0, 0.0), p(2.0, 0.0), p(2.0, 2.0), p(-1.0, 1.0)),
        Segment::line(p(-1.0, 1.0), p(0.0, 0.0)),
    ];
    let e = Region::new(outer, vec![], res(1e-9)).unwrap_err();
    assert!(
        matches!(
            e,
            PlanarError::Degenerate {
                why: Degenerate::Turns,
                ..
            }
        ),
        "{e}"
    );
}

/// The signed area of the closed loop of cubics `q` (Green's theorem, Simpson over the
/// degree-five integrand of each, exact to rounding at this many steps).
fn cubic_loop_area(q: &[[Point2; 4]]) -> f64 {
    let n = 2000_u32;
    let h = 1.0 / f64::from(n);
    q.iter()
        .map(|c| {
            let f = |s: f64| {
                let (pt, d) = bezier(*c, s);
                0.5 * (pt.x * d.y - pt.y * d.x)
            };
            let mut sum = f(0.0) + f(1.0);
            for i in 1..n {
                sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(f64::from(i) * h);
            }
            sum * h / 3.0
        })
        .sum()
}

fn is_turns(e: &PlanarError) -> bool {
    matches!(
        e,
        PlanarError::Degenerate {
            why: Degenerate::Turns,
            ..
        }
    )
}

/// PF3223: a cubic whose end handle sits on its end point (a font glyph's, zero speed at the
/// tip) has its tangent there in the limit, the next non-zero leg (the derivative's first
/// non-vanishing order); the half-turn proof reads it so, wherever the zero leg is: at the
/// end, at the start, at both ends, or at the joint of two cubics meeting at a corner or
/// smoothly. Each region has the cubics' own area and classifies by it.
#[test]
fn a_cubic_with_a_collapsed_handle_is_a_region_of_its_own_area() {
    let (a, tip, z) = (p(0.0, 0.0), p(10.0, 10.0), p(0.0, 20.0));
    for (name, cubics) in [
        // the glyph bowl: both handles at the tip, meeting at a corner and smoothly
        (
            "corner",
            vec![[a, p(6.0, 0.0), tip, tip], [tip, tip, p(6.0, 20.0), z]],
        ),
        (
            "smooth",
            vec![[a, p(10.0, 0.0), tip, tip], [tip, tip, p(10.0, 20.0), z]],
        ),
        // one cubic with its end handle collapsed, or its start handle
        ("end", vec![[a, p(12.0, 2.0), p(8.0, 18.0), p(8.0, 18.0)]]),
        ("start", vec![[a, a, p(12.0, 18.0), p(8.0, 18.0)]]),
        // both handles collapsed: the line from start to end
        ("both", vec![[a, a, p(8.0, 18.0), p(8.0, 18.0)]]),
    ] {
        let mut outer: Vec<Segment> = cubics
            .iter()
            .map(|&[s, c1, c2, e]| Segment::cubic(s, c1, c2, e))
            .collect();
        let end = cubics.last().map_or(a, |c| c[3]);
        let want = if end == z {
            outer.push(Segment::line(z, a));
            cubic_loop_area(&cubics)
        } else {
            let back = p(-5.0, end.y);
            outer.push(Segment::line(end, back));
            outer.push(Segment::line(back, a));
            let closed = [
                cubics.as_slice(),
                &[[end, end, back, back], [back, back, a, a]],
            ]
            .concat();
            cubic_loop_area(&closed)
        };
        let r = Region::new(outer, vec![], res(1e-9)).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(
            (r.area().abs() - want.abs()).abs() < 1e-8 * want.abs(),
            "{name}: {} vs {want}",
            r.area()
        );
    }
}

/// PF3223: a collapsed handle does not hide a turn. The tangent's cone is the non-zero legs',
/// so the two legs left (the other end collapsed) running against each other, a half turn,
/// stay refused whichever end the collapsed one is at.
#[test]
fn a_collapsed_handle_does_not_hide_a_half_turn() {
    let (a, back, down) = (p(0.0, 0.0), p(-2.0, 0.0), p(0.0, -1.0));
    for cubic in [
        Segment::cubic(a, p(2.0, 0.0), back, back),
        Segment::cubic(a, a, p(2.0, 0.0), back),
    ] {
        let outer = vec![cubic, Segment::line(back, down), Segment::line(down, a)];
        let e = Region::new(outer, vec![], res(1e-9)).unwrap_err();
        assert!(is_turns(&e), "{e}");
    }
}

/// PF1722: an arc's rational quadratic pieces (the rows a taper rules a closing-cut arc's
/// wall between, and the parameter its certificate reads): one piece a quarter turn of
/// sweep or less, then one more each further quarter (a half circle two, so no piece
/// reaches a half turn and every middle weight is at least `cos(pi/4)`); every piece on
/// the circle between the arc's ends, a reversed arc's pieces the same run backward.
#[test]
fn an_arcs_conic_pieces_lie_on_it_a_quarter_turn_each_at_most() {
    let c = p(1.0, -2.0);
    let r = 3.0;
    let on = |a: f64| p(c.x + r * fmath::cos(a), c.y + r * fmath::sin(a));
    for (a0, sweep, pieces) in [
        (0.3, 0.4 * PI, 1),
        (-0.5 * PI, PI, 2),
        (0.1, 1.2 * PI, 3),
        (2.0, -1.9 * PI, 4),
    ] {
        let sense = if sweep > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let arc = Segment::arc(c, on(a0), on(a0 + sweep), sense);
        let k = arc.conic_pieces().unwrap();
        assert_eq!(k.pieces(), pieces, "{sweep}");
        assert!(k.weight >= fmath::cos(0.25 * PI) - 1e-15);
        let q = &k.controls;
        assert!((q[0] - arc.start()).length() < 1e-12);
        assert!((q[q.len() - 1] - arc.end()).length() < 1e-12);
        for piece in q.windows(3).step_by(2) {
            for i in 0..=8 {
                let t = f64::from(i) / 8.0;
                let b = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * k.weight, t * t];
                let den = b[0] + b[1] + b[2];
                let x = (b[0] * piece[0].x + b[1] * piece[1].x + b[2] * piece[2].x) / den;
                let y = (b[0] * piece[0].y + b[1] * piece[1].y + b[2] * piece[2].y) / den;
                let off = (fmath::hypot(x - c.x, y - c.y) - r).abs();
                assert!(off < 1e-12, "{sweep} {t}: {off}");
            }
        }
        let back = arc.reversed().conic_pieces().unwrap();
        assert_eq!(back.pieces(), pieces);
        for (a, b) in q.iter().zip(back.controls.iter().rev()) {
            assert!((*a - *b).length() < 1e-12, "{sweep}");
        }
    }
}

/// The arc of the circle of radius `r` about the origin from angle `-t` to `t`, held as the
/// rational quadratic of middle weight `w` (`cos t` for the circle's own arc).
fn held(r: f64, t: f64, w: f64) -> Segment {
    let (s, c) = fmath::sin_cos(t);
    Segment::Conic {
        start: p(r * c, -r * s),
        apex: p(r / c, 0.0),
        end: p(r * c, r * s),
        weight: w,
    }
}

// PF2146: a circle's arc held as its rational form (a weight near 1, whose ellipse is not
// certified, or one kept so by `Segment::rational`) is the arc it is, proved within the zone
// (the pin's `prism::read::circle_span`), from its start to its end about the circle's centre,
// counter-clockwise as it turns. Turned round it is the arc the other way. A conic whose weight
// is not the circle's (an ellipse's arc) and a hyperbola's arc stay the conics they are.
#[test]
fn a_conic_that_is_a_circle_s_arc_is_read_as_the_arc() {
    let zone = Resolution::DEFAULT.zone().mm();
    for (r, t) in [(10.0, 1e-3), (10.0, 0.05), (3.0, PI / 3.0), (250.0, 1.2)] {
        let conic = held(r, t, fmath::cos(t));
        let Segment::Arc {
            centre,
            start,
            end,
            sense,
        } = conic.exact_form(zone)
        else {
            panic!("{r} {t}: {:?}", conic.exact_form(zone));
        };
        assert_eq!((start, end), (conic.start(), conic.end()));
        assert_eq!(sense, Sense::Forward);
        assert!(centre.distance(p(0.0, 0.0)) < 1e-9 * r, "{centre:?}");
        let Segment::Conic {
            start,
            apex,
            end,
            weight,
        } = conic
        else {
            unreachable!()
        };
        let back = Segment::Conic {
            start: end,
            apex,
            end: start,
            weight,
        };
        assert!(matches!(
            back.exact_form(zone),
            Segment::Arc {
                sense: Sense::Reversed,
                ..
            }
        ));
    }
    let ellipse = held(3.0, PI / 3.0, 0.7);
    assert_eq!(ellipse.exact_form(zone), ellipse);
    let hyperbola = held(3.0, PI / 3.0, 1.5);
    assert_eq!(hyperbola.exact_form(zone), hyperbola);
}
