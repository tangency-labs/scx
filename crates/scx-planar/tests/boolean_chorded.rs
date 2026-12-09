// Written for solidcorex. Apache-2.0.
//! The region Boolean with an ellipse arc or a cubic in an operand (PF1037): a cubic is cut
//! as chords, the arrangement runs on them, and the result's stretches along it come back as
//! the exact curve; an ellipse arc is an exact atom (PF1378). Judged by closed-form areas of
//! the pieces, and the basis it reports.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    CHORDED, Place, Region, RegionBooleanError, RegionOp, RegionPiece, Segment, boolean,
    boolean_chorded, eroded, regions_overlap,
};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    let pts = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    let segs = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    Region::new(segs, vec![], res()).unwrap()
}

/// The ellipse about the origin with semi-axes `a` along x and `b`, as two half arcs.
fn ellipse(a: f64, b: f64) -> Region {
    let major = Vec2::new(a, 0.0);
    let half = |from: Point2, to: Point2| {
        Segment::ellipse(p(0.0, 0.0), major, b / a, [from, to], Sense::Forward)
    };
    Region::new(
        vec![half(p(a, 0.0), p(-a, 0.0)), half(p(-a, 0.0), p(a, 0.0))],
        vec![],
        res(),
    )
    .unwrap()
}

/// Under the cubic `y = 1 + 3t(1 - t)`, `x = 3t`, down to `y = 0`: area 4.5.
fn bump() -> Region {
    Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(3.0, 0.0)),
            Segment::line(p(3.0, 0.0), p(3.0, 1.0)),
            Segment::cubic(p(3.0, 1.0), p(2.0, 2.0), p(1.0, 2.0), p(0.0, 1.0)),
            Segment::line(p(0.0, 1.0), p(0.0, 0.0)),
        ],
        vec![],
        res(),
    )
    .unwrap()
}

fn run(a: &Region, b: &Region, op: RegionOp) -> Vec<RegionPiece> {
    boolean_chorded(
        &[a],
        &[b],
        op,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

#[test]
fn an_ellipse_cut_by_a_box_has_the_closed_form_area_exactly() {
    // the area of x in [-1, 1] under y = 0.5 sqrt(1 - x^2 / 4), both sides:
    // 2 (asin(1/2) + (1/2) sqrt(3) / 2 ) = 1.9132...
    let truth = 2.0 * (core::f64::consts::FRAC_PI_6 + 0.25 * 3.0_f64.sqrt());
    let pieces = run(
        &ellipse(2.0, 0.5),
        &rect(-1.0, -1.0, 1.0, 1.0),
        RegionOp::Intersect,
    );
    assert_eq!(pieces.len(), 1);
    assert!(
        close(pieces[0].region.area(), truth),
        "{}",
        pieces[0].region.area()
    );
    // exact atoms (PF1378): no chords, so nothing owed
    assert_eq!(pieces[0].basis, None);
    // the curved sides are the exact ellipse
    let curves = pieces[0]
        .region
        .outer()
        .segments()
        .iter()
        .filter(|s| s.is_general())
        .count();
    assert_eq!(curves, 2);
}

#[test]
fn a_cubic_cut_by_a_box_has_the_closed_form_area() {
    // x in [1, 2] under the bump: 3 [t + 3t^2/2 - t^3] from 1/3 to 2/3 = 31/18
    let pieces = run(&bump(), &rect(1.0, -1.0, 2.0, 3.0), RegionOp::Intersect);
    assert_eq!(pieces.len(), 1);
    assert!(
        close(pieces[0].region.area(), 31.0 / 18.0),
        "{}",
        pieces[0].region.area()
    );
    // and what the box leaves of it is the rest: 4.5 - 31/18
    assert_eq!(pieces[0].basis, Some(CHORDED));
    assert_eq!(
        CHORDED,
        Basis::Sampled {
            owed: Owed::ChordArrangement
        }
    );
    let rest = run(&bump(), &rect(1.0, -1.0, 2.0, 3.0), RegionOp::Subtract);
    let total: f64 = rest.iter().map(|q| q.region.area()).sum();
    assert!(close(total, 4.5 - 31.0 / 18.0), "{total}");
    assert_eq!(rest.len(), 2);
}

#[test]
fn a_union_and_a_disjoint_pair() {
    let far = rect(10.0, 10.0, 11.0, 11.0);
    let u = run(&bump(), &far, RegionOp::Union);
    assert_eq!(u.len(), 2);
    let total: f64 = u.iter().map(|q| q.region.area()).sum();
    assert!(close(total, 5.5), "{total}");
    assert!(run(&bump(), &far, RegionOp::Intersect).is_empty());
}

#[test]
fn exact_operands_report_no_basis() {
    let pieces = run(
        &rect(0.0, 0.0, 2.0, 2.0),
        &rect(1.0, 1.0, 3.0, 3.0),
        RegionOp::Intersect,
    );
    assert_eq!(pieces.len(), 1);
    assert_eq!(pieces[0].basis, None);
}

#[test]
fn overlap_with_a_curve() {
    let e = ellipse(2.0, 0.5);
    let o = |a: &Region, b: &Region| {
        regions_overlap(a, b, res(), &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    assert!(o(&e, &rect(0.0, 0.0, 1.0, 1.0)));
    assert!(!o(&e, &rect(5.0, 5.0, 6.0, 6.0)));
    // beside the ellipse's tip, past its end: no area shared
    assert!(!o(&e, &rect(2.5, -1.0, 3.0, 1.0)));
}

#[test]
fn erosion_of_regions_with_curves() {
    let wide = ellipse(2.0, 1.0);
    let e = eroded(
        std::slice::from_ref(&wide),
        1.0,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(!e.regions.is_empty());
    // the ellipse's arcs are exact atoms (PF1378)
    assert_eq!(e.basis, None);
    let area: f64 = e.regions.iter().map(Region::area).sum();
    // worn by half the width all round, the ellipse of semi-axes 2 and 1 keeps about the
    // parallel set inside it, near an ellipse of 1.5 and 0.5 (area 2.36); the nine copies err
    // toward keeping
    assert!(area > 1.5 && area < 3.0, "{area}");
    assert_eq!(e.regions[0].classify(p(0.0, 0.0)).unwrap(), Place::Inside);
    // an ellipse thinner than the width wears away whole
    let thin = ellipse(2.0, 0.2);
    let e = eroded(&[thin], 1.0, res(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(e.regions.is_empty());
}

#[test]
fn the_exact_boolean_still_refuses_a_curve_by_name() {
    let r = boolean(
        &[&bump()],
        &[&rect(1.0, -1.0, 2.0, 3.0)],
        RegionOp::Intersect,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(matches!(r, Err(RegionBooleanError::GeneralCurve)));
}

/// The cubic's controls raised to degree 7 (the same curve): each raise takes
/// `q_i = i/(n+1) p_(i-1) + (1 - i/(n+1)) p_i`.
fn raised_to_7(c: [Point2; 4]) -> Vec<Point2> {
    let mut pts = c.to_vec();
    while pts.len() < 8 {
        let n = pts.len() - 1;
        let k = (n + 1) as f64;
        let mut up = vec![pts[0]];
        for i in 1..=n {
            let a = i as f64 / k;
            let (x, y) = (pts[i - 1], pts[i]);
            up.push(p(a * x.x + (1.0 - a) * y.x, a * x.y + (1.0 - a) * y.y));
        }
        up.push(pts[n]);
        pts = up;
    }
    pts
}

/// The bump of [`bump`] at `(x, y)`, its top a degree-7 Bézier: area 4.5.
fn bump_hole(x: f64, y: f64) -> Vec<Segment> {
    let q = |a: f64, b: f64| p(x + a, y + b);
    let top = raised_to_7([q(3.0, 1.0), q(2.0, 2.0), q(1.0, 2.0), q(0.0, 1.0)]);
    vec![
        Segment::line(q(0.0, 0.0), q(3.0, 0.0)),
        Segment::line(q(3.0, 0.0), q(3.0, 1.0)),
        Segment::Bezier(scx_planar::Bezier::new(&top).unwrap()),
        Segment::line(q(0.0, 1.0), q(0.0, 0.0)),
    ]
}

/// Two operands sharing many Bézier holes (PF2427's shape: a sheet's cut-outs, each in both
/// operands): the intersection is the smaller outline less every hole, the holes put back
/// as the exact Béziers. Each traced line of the answer is matched to the chords it lies on
/// from the chords' ends as drawn, not by evaluating the curve again at both ends of every
/// chord for every line (14 s for one such Boolean before).
#[test]
fn shared_bezier_holes_come_back_exact_in_an_intersection() {
    let holes: Vec<Vec<Segment>> = (0..4)
        .flat_map(|i| {
            (0..3).map(move |j| bump_hole(5.0 + 8.0 * f64::from(i), 4.0 + 6.0 * f64::from(j)))
        })
        .collect();
    let outline = |x0: f64, y0: f64, x1: f64, y1: f64| -> Vec<Segment> {
        let pts = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
        (0..4)
            .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
            .collect()
    };
    let a = Region::new(outline(0.0, 0.0, 60.0, 30.0), holes.clone(), res()).unwrap();
    let b = Region::new(outline(2.0, 1.0, 40.0, 25.0), holes, res()).unwrap();
    let pieces = run(&a, &b, RegionOp::Intersect);
    assert_eq!(pieces.len(), 1);
    let truth = 38.0 * 24.0 - 12.0 * 4.5;
    assert!(
        close(pieces[0].region.area(), truth),
        "{}",
        pieces[0].region.area()
    );
    let region = &pieces[0].region;
    assert_eq!(region.holes().len(), 12);
    // every hole's top is one exact Bézier again
    for h in region.holes() {
        let curves: Vec<_> = h.segments().iter().filter(|s| s.is_general()).collect();
        assert_eq!(curves.len(), 1, "{:?}", h.segments());
        assert!(matches!(curves[0], Segment::Bezier(_)));
    }
}
