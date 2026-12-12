// Written for solidcorex. Apache-2.0.
//! SolidCraft's free-form cut-out tests (`crates/kernel-solidcore/src/prism.rs`, PF3018 batch
//! B10): an ellipse drawn as four rational conics, cut from a plate, cut at its edge and
//! joined with another, held to closed-form areas and to the conics coming back exact; a
//! conic with a coordinate not finite is refused.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
// The closed forms the answers are judged by use std's consts: they are truths, not results.

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Region, RegionOp, RegionPiece, Segment, SegmentKind, boolean};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-7)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn plate() -> Region {
    let pts = [p(0.0, 0.0), p(100.0, 0.0), p(100.0, 60.0), p(0.0, 60.0)];
    let segs = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    Region::new(segs, vec![], res()).unwrap()
}

/// SolidCraft's `ellipse(c, a, b)`: the ellipse about `c` with semi-axes `a` along x and `b`,
/// as four conics of weight `1/sqrt 2` from axis end to axis end.
fn ellipse_segments(c: Point2, a: f64, b: f64) -> Vec<Segment> {
    let k = [
        p(c.x + a, c.y),
        p(c.x, c.y + b),
        p(c.x - a, c.y),
        p(c.x, c.y - b),
    ];
    (0..4)
        .map(|i| {
            let (s, e) = (k[i], k[(i + 1) % 4]);
            let apex = p(s.x + e.x - c.x, s.y + e.y - c.y);
            Segment::conic(s, apex, e, FRAC_1_SQRT_2).unwrap()
        })
        .collect()
}

fn ellipse(c: Point2, a: f64, b: f64) -> Region {
    Region::new(ellipse_segments(c, a, b), vec![], res()).unwrap()
}

fn run(a: &Region, b: &[&Region], op: RegionOp) -> Vec<RegionPiece> {
    boolean(&[a], b, op, res(), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// No segment of `segs` is a line or a circular arc.
fn free_form(segs: &[Segment]) -> bool {
    segs.iter()
        .all(|s| !matches!(s.kind(), SegmentKind::Line | SegmentKind::Arc))
}

/// Every segment of `segs` is an ellipse arc (or a rational conic) on the ellipse about `c`
/// with semi-axes `a` along x and `b`: nine points of each within 1e-9 of it.
fn on_ellipse(segs: &[Segment], c: Point2, a: f64, b: f64) -> bool {
    segs.iter().all(|s| {
        matches!(s.kind(), SegmentKind::Ellipse | SegmentKind::Conic)
            && (0..=8).all(|k| {
                let q = s.point_at(f64::from(k) / 8.0);
                let (u, v) = ((q.x - c.x) / a, (q.y - c.y) / b);
                (u * u + v * v - 1.0).abs() < 1e-9
            })
    })
}

/// SolidCraft's `free_form_cut_outs_stay_exact_whole_or_cut`. SolidCraft's hole came back as
/// its four given conics; scx's comes back as arcs of the same ellipse, quarters joined where
/// nothing cuts them (one exact ellipse either way), so the arcs are held to the ellipse.
#[test]
fn free_form_cut_outs_stay_exact_whole_or_cut() {
    let plate = plate();
    let hole = ellipse(p(40.0, 30.0), 15.0, 8.0);
    let out = run(&plate, &[&hole], RegionOp::Subtract);
    assert!(out.iter().all(|q| q.basis.is_none()));
    assert_eq!(out.len(), 1);
    let r = &out[0].region;
    assert_eq!(r.holes().len(), 1);
    // The whole ellipse comes back exact, running as a hole (clockwise): the plate less
    // pi 15 8.
    let h = r.holes()[0].segments();
    assert!(on_ellipse(h, p(40.0, 30.0), 15.0, 8.0), "{h:?}");
    assert!(r.holes()[0].signed_area() < 0.0);
    let exact = 6000.0 - PI * 15.0 * 8.0;
    assert!((r.area() - exact).abs() < 1e-9, "{} vs {exact}", r.area());
    // What the cut takes is the ellipse, whole and exact, counter-clockwise.
    let taken = run(&plate, &[&hole], RegionOp::Intersect);
    assert_eq!(taken.len(), 1);
    let t = taken[0].region.outer().segments();
    assert!(on_ellipse(t, p(40.0, 30.0), 15.0, 8.0), "{t:?}");
    assert!((taken[0].region.area() - PI * 15.0 * 8.0).abs() < 1e-9);
    // An ellipse centred on the plate's edge makes a notch of half the ellipse, cut from the
    // ellipse's own conics.
    let over = ellipse(p(100.0, 30.0), 15.0, 8.0);
    let out = run(&plate, &[&over], RegionOp::Subtract);
    assert_eq!(out.len(), 1);
    let r = &out[0].region;
    assert!(r.holes().is_empty());
    let curved: Vec<Segment> = r
        .outer()
        .segments()
        .iter()
        .filter(|s| s.kind() != SegmentKind::Line)
        .copied()
        .collect();
    assert!(
        !curved.is_empty() && on_ellipse(&curved, p(100.0, 30.0), 15.0, 8.0),
        "{r:?}"
    );
    let notched = 6000.0 - PI * 15.0 * 8.0 / 2.0;
    assert!(
        (r.area() - notched).abs() < 1e-6,
        "{} vs {notched}",
        r.area()
    );
    // Two ellipses that overlap join into one outline of their conics; apart, both stay whole.
    let beside = |dx: f64| ellipse(p(40.0 + dx, 30.0), 15.0, 8.0);
    let joined = run(&hole, &[&beside(20.0)], RegionOp::Union);
    assert!(
        joined.len() == 1 && free_form(joined[0].region.outer().segments()),
        "{joined:?}"
    );
    let apart = run(&hole, &[&beside(40.0)], RegionOp::Union);
    assert_eq!(apart.len(), 2, "{apart:?}");
    for q in &apart {
        let s = q.region.outer().segments();
        let c = q.region.outer().segments()[0].start();
        let c = if c.x < 70.0 {
            p(40.0, 30.0)
        } else {
            p(80.0, 30.0)
        };
        assert!(on_ellipse(s, c, 15.0, 8.0), "{s:?}");
        assert!((q.region.area() - PI * 15.0 * 8.0).abs() < 1e-9);
    }
}

/// SolidCraft's `free_form_loops_that_are_not_finite_are_refused`: a conic whose control
/// point is NaN is no segment (SolidCraft refused it at the boolean; scx at the segment).
#[test]
fn free_form_loops_that_are_not_finite_are_refused() {
    let s = ellipse_segments(p(40.0, 30.0), 15.0, 8.0);
    let (a, b) = (s[1].start(), s[1].end());
    assert!(Segment::conic(a, p(f64::NAN, 0.0), b, 1.0).is_none());
    assert!(Segment::conic(a, p(f64::NAN, 0.0), b, FRAC_1_SQRT_2).is_none());
}
