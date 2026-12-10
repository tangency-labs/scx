// Written for solidcorex. Apache-2.0.
//! PF2719: planar booleans of a folded sheet's flat pieces, each answered where it was
//! undecided. A cut whose edge reaches a little over the resolution past a panel's edge
//! leaves a piece of its side that short, its middle on the panel's edge: it is placed by
//! its end, clear inside. A hole whose outline comes from arcs of three ellipses, each a
//! rounding off the next, joins them one to the next all the way round but for one place:
//! it is a segment per ellipse, not one arc closing on itself. Every expected area is a
//! closed form. solidcore leaves the panel whole instead of notched:
//! bug:region-overlap-past-resolution-read-as-touch.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Region, RegionOp, RegionPiece, Segment, boolean_with_sources};

const RES: f64 = 1e-7;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(RES)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn poly(pts: &[Point2]) -> Region {
    let n = pts.len();
    let segs = (0..n)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % n]))
        .collect();
    Region::new(segs, vec![], res()).unwrap()
}

fn run(a: &[&Region], b: &[&Region], op: RegionOp) -> Vec<RegionPiece> {
    boolean_with_sources(a, b, op, res(), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// A panel, the trapezoid on `y = 0` to `y = 25` (66 wide at the top, 60 at the bottom),
/// and a relief cut 58 wide below its bottom edge whose top is `d` above that edge.
fn panel_and_cut(d: f64) -> (Region, Region) {
    let a = poly(&[p(30.0, 0.0), p(33.0, 25.0), p(-33.0, 25.0), p(-30.0, 0.0)]);
    let b = poly(&[p(29.0, d), p(-29.0, d), p(-29.0, d - 2.0), p(29.0, d - 2.0)]);
    (a, b)
}

const PANEL: f64 = 0.5 * (60.0 + 66.0) * 25.0;

#[test]
fn a_cut_a_little_over_the_resolution_into_a_panel_notches_it() {
    // 1.5 resolutions in: each side of the cut crosses the panel's edge 1.5e-7 from its end,
    // a piece whose middle is within the resolution of the edge and whose end is clear
    // inside. Undecided before PF2719.
    let d = 1.5 * RES;
    let (a, b) = panel_and_cut(d);
    let out = run(&[&a], &[&b], RegionOp::Subtract);
    assert_eq!(out.len(), 1);
    let r = &out[0].region;
    assert!(r.holes().is_empty());
    // The trapezoid's four sides, its bottom in two, and the notch's three.
    assert_eq!(r.outer().segments().len(), 8);
    let notch = [p(-29.0, 0.0), p(-29.0, d), p(29.0, d), p(29.0, 0.0)];
    for (i, w) in notch.windows(2).enumerate() {
        let s = Segment::line(w[0], w[1]);
        assert!(
            r.outer().segments().contains(&s),
            "notch side {i} {s:?} in {:?}",
            r.outer().segments()
        );
    }
    assert!(
        (r.area() - (PANEL - 58.0 * d)).abs() < 1e-10,
        "{}",
        r.area()
    );
}

#[test]
fn the_sliver_a_cut_shares_with_a_panel_is_kept() {
    // The same pieces, kept by the intersection: the 58 by 1.5e-7 sliver.
    let d = 1.5 * RES;
    let (a, b) = panel_and_cut(d);
    let out = run(&[&a], &[&b], RegionOp::Intersect);
    assert_eq!(out.len(), 1);
    let r = &out[0].region;
    assert_eq!(r.outer().segments().len(), 4);
    assert!((r.area() - 58.0 * d).abs() < 1e-12, "{}", r.area());
}

#[test]
fn a_cut_a_little_over_the_resolution_below_a_panel_leaves_it() {
    // Apart by 1.5 resolutions: the panel as it was (decided before PF2719 too).
    let (a, b) = panel_and_cut(-1.5 * RES);
    let out = run(&[&a], &[&b], RegionOp::Subtract);
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].region.outer().segments().len(), 4);
    assert!((out[0].region.area() - PANEL).abs() < 1e-10);
}

/// The ellipse of semi-axes 20 and 10 about `(cx, 0)`.
const A: f64 = 20.0;
const RATIO: f64 = 0.5;

fn arc(cx: f64, from: Point2, to: Point2) -> Segment {
    Segment::ellipse(
        p(cx, 0.0),
        Vec2::new(A, 0.0),
        RATIO,
        [from, to],
        Sense::Reversed,
    )
}

#[test]
fn a_hole_drawn_on_three_nearby_ellipses_is_a_segment_per_ellipse() {
    // A sheet cut along x = -1 and x = 1 into three pieces, with an elliptical hole across
    // the cuts: the right piece's arcs on the ellipse about the origin, the left piece's on
    // one moved 0.6 resolutions along x, the strip's top arc on the first and its bottom arc
    // on one moved 1.2 resolutions. Each joins the next round the hole within the
    // resolution but the bottom arc and the right piece's (1.2 apart): one break, so the
    // trace ran one curve all the way round. Undecided before PF2719.
    let y1 = 10.0 * (1.0 - (1.0 / A) * (1.0 / A)).sqrt();
    let (e0, e1, eb) = (0.0, 0.6 * RES, 1.2 * RES);
    let right = Region::new(
        vec![
            Segment::line(p(60.0, -30.0), p(60.0, 30.0)),
            Segment::line(p(60.0, 30.0), p(1.0, 30.0)),
            Segment::line(p(1.0, 30.0), p(1.0, y1)),
            arc(e0, p(1.0, y1), p(A, 0.0)),
            arc(e0, p(A, 0.0), p(1.0, -y1)),
            Segment::line(p(1.0, -y1), p(1.0, -30.0)),
            Segment::line(p(1.0, -30.0), p(60.0, -30.0)),
        ],
        vec![],
        res(),
    )
    .unwrap();
    let left = Region::new(
        vec![
            Segment::line(p(-60.0, 30.0), p(-60.0, -30.0)),
            Segment::line(p(-60.0, -30.0), p(-1.0, -30.0)),
            Segment::line(p(-1.0, -30.0), p(-1.0, -y1)),
            arc(e1, p(-1.0, -y1), p(-A + e1, 0.0)),
            arc(e1, p(-A + e1, 0.0), p(-1.0, y1)),
            Segment::line(p(-1.0, y1), p(-1.0, 30.0)),
            Segment::line(p(-1.0, 30.0), p(-60.0, 30.0)),
        ],
        vec![],
        res(),
    )
    .unwrap();
    let top = Region::new(
        vec![
            Segment::line(p(1.0, 30.0), p(-1.0, 30.0)),
            Segment::line(p(-1.0, 30.0), p(-1.0, y1)),
            arc(e0, p(-1.0, y1), p(1.0, y1)),
            Segment::line(p(1.0, y1), p(1.0, 30.0)),
        ],
        vec![],
        res(),
    )
    .unwrap();
    let bottom = Region::new(
        vec![
            Segment::line(p(-1.0, -30.0), p(1.0, -30.0)),
            Segment::line(p(1.0, -30.0), p(1.0, -y1)),
            arc(eb, p(1.0, -y1), p(-1.0, -y1)),
            Segment::line(p(-1.0, -y1), p(-1.0, -30.0)),
        ],
        vec![],
        res(),
    )
    .unwrap();
    let out = run(&[&right, &left], &[&top, &bottom], RegionOp::Union);
    assert_eq!(out.len(), 1);
    let r = &out[0].region;
    assert_eq!(r.outer().segments().len(), 4, "{:?}", r.outer().segments());
    assert_eq!(r.holes().len(), 1);
    // A segment per ellipse: the bottom arc's, the left piece's two arcs as one, and the
    // top arc with the right piece's two.
    let hole = r.holes()[0].segments();
    assert_eq!(hole.len(), 3, "{hole:?}");
    let mut centres: Vec<f64> = hole
        .iter()
        .map(|s| match *s {
            Segment::Ellipse { centre, .. } => centre.x,
            _ => panic!("not an ellipse: {s:?}"),
        })
        .collect();
    centres.sort_by(f64::total_cmp);
    assert_eq!(centres, [e0, e1, eb]);
    // The sheet less the ellipse; the moved arcs change it by under 1e-5.
    let want = 120.0 * 60.0 - PI * A * A * RATIO;
    assert!((r.area() - want).abs() < 1e-5, "{} vs {want}", r.area());
}
