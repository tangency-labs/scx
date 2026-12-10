// Written for solidcorex. Apache-2.0.
//! `Region::drawn` (PF2595): the two loop shapes the pin's profile takes and `Region::new`
//! refuses, from SolidCraft's tests on the pin. (a) A whole circle as one segment of a loop
//! with others: a hook whose opening touches the post, the opening's circle joined into the
//! outer loop at the touch (SolidCraft `a_hook_whose_opening_touches_the_post_extrudes_around_
//! the_opening`, #16613). (b) A cubic whose tangent turns more than a half turn: an SVG
//! outline of two such cubics (SolidCraft `repeated_svg_cubic_outlines_keep_their_curves_and_
//! extrude`, #15408). Truths: the areas in closed form (two circles' lens; Green's theorem over
//! the cubics' polynomials, 1353/20); the refusals each by its typed cause.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{Degenerate, LobeJoint, LoopId, PlanarError, Region, Segment, SegmentRef, Sense};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn at(in_loop: LoopId, segment: usize) -> SegmentRef {
    SegmentRef { in_loop, segment }
}

/// The hook's numbers: the post's radius, the outer arc's, the opening's, and the distance
/// of the arc's and the opening's common centre from the post's.
const POST: f64 = 34.0;
const ARC: f64 = 23.0;
const OPENING: f64 = 11.0;
const D: f64 = 45.0;

/// The hook's outer loop as SolidCraft's profile finder draws it, the opening joined in at
/// its touch with the post (34, 0): the arc of radius 23 about (45, 0) counter-clockwise from
/// where it meets the post below round to where it meets it above, the post's circle
/// clockwise down to the touch, the opening's whole circle clockwise from there, and the
/// post's circle on down to the start.
fn hook() -> Vec<Segment> {
    let x = (D * D + POST * POST - ARC * ARC) / (2.0 * D);
    let y = (POST * POST - x * x).sqrt();
    let o = p(0.0, 0.0);
    let c = p(D, 0.0);
    let touch = p(POST, 0.0);
    vec![
        Segment::arc(c, p(x, -y), p(x, y), Sense::Forward),
        Segment::arc(o, p(x, y), touch, Sense::Reversed),
        Segment::circle_seamed_at(c, OPENING, touch, Sense::Reversed).unwrap(),
        Segment::arc(o, touch, p(x, -y), Sense::Reversed),
    ]
}

/// The hook's area: the arc's disc less its lens with the post and the opening.
fn hook_area() -> f64 {
    let (r, s, d) = (ARC, POST, D);
    let lens = r * r * fmath::acos((d * d + r * r - s * s) / (2.0 * d * r))
        + s * s * fmath::acos((d * d + s * s - r * r) / (2.0 * d * s))
        - 0.5 * ((-d + r + s) * (d + r - s) * (d - r + s) * (d + r + s)).sqrt();
    PI * r * r - lens - PI * OPENING * OPENING
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

#[test]
fn a_whole_circle_in_the_outer_loop_is_a_hole_pinched_at_its_seam() {
    let res = Resolution::default();
    assert!(matches!(
        Region::new(hook(), Vec::new(), res),
        Err(PlanarError::CircleWithOthers { at: a }) if a == at(LoopId::Outer, 2)
    ));
    let drawn = Region::drawn(hook(), Vec::new(), res).unwrap();
    let region = drawn.region();
    assert_eq!(region.pinches(), &[p(POST, 0.0)]);
    assert_eq!(region.outer().segments().len(), 3);
    assert_eq!(region.holes().len(), 1);
    assert!(rel(region.area(), hook_area()) < 1e-12, "{}", region.area());
    // the circle taken out is the given segment 2; the rest keep their numbers
    let given = |l, s| drawn.given(at(l, s));
    assert_eq!(given(LoopId::Hole(0), 0), Some(at(LoopId::Outer, 2)));
    assert_eq!(given(LoopId::Outer, 2), Some(at(LoopId::Outer, 3)));
    assert_eq!(given(LoopId::Outer, 3), None);
    assert_eq!(drawn.joins(), vec![vec![false; 3], vec![false]]);
}

#[test]
fn a_profile_with_nothing_to_redraw_is_region_new() {
    let res = Resolution::default();
    let square = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let hole = vec![Segment::circle(p(5.0, 5.0), 2.0, Sense::Forward)];
    let drawn = Region::drawn(square.clone(), vec![hole.clone()], res).unwrap();
    assert_eq!(
        drawn.region(),
        &Region::new(square, vec![hole], res).unwrap()
    );
    assert_eq!(
        drawn.given(at(LoopId::Hole(0), 0)),
        Some(at(LoopId::Hole(0), 0))
    );
}

#[test]
fn circles_that_bound_no_hole_touching_their_loop_are_refused_by_name() {
    let res = Resolution::default();
    // a loop of two circles: no other segment to touch
    let two = vec![
        Segment::circle(p(0.0, 0.0), 1.0, Sense::Forward),
        Segment::circle(p(2.0, 0.0), 1.0, Sense::Forward),
    ];
    assert!(matches!(
        Region::drawn(two, Vec::new(), res),
        Err(PlanarError::CircleWithOthers { at: a }) if a == at(LoopId::Outer, 0)
    ));
    // a circle round the whole outline, touching it at one vertex: neither a hole of the
    // region nor a lobe outside it
    let tip = p(10.0, 0.0);
    let round = vec![
        Segment::line(p(0.0, -1.0), tip),
        Segment::circle_seamed_at(p(0.0, 0.0), 10.0, tip, Sense::Forward).unwrap(),
        Segment::line(tip, p(0.0, 1.0)),
        Segment::line(p(0.0, 1.0), p(0.0, -1.0)),
    ];
    assert!(matches!(
        Region::drawn(round, Vec::new(), res),
        Err(PlanarError::CircleWithOthers { at: a }) if a == at(LoopId::Outer, 1)
    ));
    // a circle of a hole's loop outside the outer loop: not a lobe
    let square = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let hole = vec![
        Segment::line(p(4.0, 4.0), p(6.0, 4.0)),
        Segment::circle_seamed_at(p(6.0, 20.0), 16.0, p(6.0, 4.0), Sense::Reversed).unwrap(),
        Segment::line(p(6.0, 4.0), p(5.0, 6.0)),
        Segment::line(p(5.0, 6.0), p(4.0, 4.0)),
    ];
    assert!(Region::drawn(square, vec![hole], res).is_err());
}

/// A square (0, 0) to (10, 10) drawn counter-clockwise as one loop with a disc of radius
/// `sqrt 18` about (13, 13) touching its corner (10, 10) from outside: the loop runs up the
/// right side to the corner, round the disc, and on along the top.
fn square_with_lobe() -> Vec<Segment> {
    let corner = p(10.0, 10.0);
    vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), corner),
        Segment::circle_seamed_at(p(13.0, 13.0), 18f64.sqrt(), corner, Sense::Forward).unwrap(),
        Segment::line(corner, p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ]
}

/// The rays at `j`: (component, segment, leaving), counter-clockwise.
fn rays(j: &LobeJoint) -> Vec<(usize, usize, bool)> {
    j.rays
        .iter()
        .map(|r| (r.component, r.at.segment, r.leaving))
        .collect()
}

#[test]
fn a_disc_touching_the_outline_from_outside_is_a_lobe_joined_at_its_seam() {
    let res = Resolution::default();
    let drawn = Region::drawn(square_with_lobe(), Vec::new(), res).unwrap();
    let region = drawn.region();
    assert!(region.pinches().is_empty());
    assert!(region.holes().is_empty());
    assert!(rel(region.area(), 100.0) < 1e-14, "{}", region.area());
    assert_eq!(drawn.lobes().len(), 1);
    let lobe = &drawn.lobes()[0];
    assert!(rel(lobe.area(), 18.0 * PI) < 1e-12, "{}", lobe.area());
    assert!(!lobe.outer_reversed());
    assert_eq!(drawn.lobe_given(0), Some(at(LoopId::Outer, 2)));
    assert_eq!(
        drawn.given(at(LoopId::Outer, 2)),
        Some(at(LoopId::Outer, 3))
    );
    // the corner, the square's two sides and the disc's circle both ways round it,
    // counter-clockwise: the square's wedge (west to south) clear of the disc's (north-east)
    let joints = drawn.joints();
    assert_eq!(joints.len(), 1);
    assert_eq!(joints[0].at, p(10.0, 10.0));
    let mut got = rays(&joints[0]);
    let first = got.iter().position(|&r| r == (0, 2, true)).unwrap();
    got.rotate_left(first);
    assert_eq!(
        got,
        vec![(0, 2, true), (0, 1, false), (1, 0, true), (1, 0, false)]
    );
    assert!(matches!(
        drawn.clone().into_region(),
        Err(PlanarError::CircleWithOthers { at: a }) if a == at(LoopId::Outer, 2)
    ));
    // drawn clockwise: the same region and lobe, each turned counter-clockwise
    let turned: Vec<Segment> = square_with_lobe()
        .iter()
        .rev()
        .map(Segment::reversed)
        .collect();
    let back = Region::drawn(turned, Vec::new(), res).unwrap();
    assert!(back.region().outer_reversed());
    assert!(back.lobes()[0].outer_reversed());
    assert!(rel(back.lobes()[0].area(), 18.0 * PI) < 1e-12);
    assert_eq!(back.lobe_given(0), Some(at(LoopId::Outer, 2)));
}

/// The square with the lobe at (10, 10), its bottom side split at (5, 0) where a circle of
/// radius 2 about (5, 2) runs round inside it (a hole pinched at its seam), and a disc of
/// radius 1 about (2, 7) given as a hole.
fn square_with_lobe_and_holes() -> (Vec<Segment>, Vec<Vec<Segment>>) {
    let mut outer = square_with_lobe();
    let mid = p(5.0, 0.0);
    outer.splice(
        0..1,
        [
            Segment::line(p(0.0, 0.0), mid),
            Segment::circle_seamed_at(p(5.0, 2.0), 2.0, mid, Sense::Reversed).unwrap(),
            Segment::line(mid, p(10.0, 0.0)),
        ],
    );
    let hole = vec![Segment::circle(p(2.0, 7.0), 1.0, Sense::Reversed)];
    (outer, vec![hole])
}

#[test]
fn a_lobe_beside_holes_keeps_them_in_the_region() {
    let res = Resolution::default();
    let (outer, holes) = square_with_lobe_and_holes();
    let drawn = Region::drawn(outer, holes, res).unwrap();
    let region = drawn.region();
    assert_eq!(region.pinches(), &[p(5.0, 0.0)]);
    assert_eq!(region.holes().len(), 2);
    assert!(
        rel(region.area(), 100.0 - 5.0 * PI) < 1e-13,
        "{}",
        region.area()
    );
    assert_eq!(drawn.lobes().len(), 1);
    assert_eq!(drawn.lobe_given(0), Some(at(LoopId::Outer, 4)));
    // the given hole, then the pinched circle taken out of the outer loop
    assert_eq!(
        drawn.given(at(LoopId::Hole(0), 0)),
        Some(at(LoopId::Hole(0), 0))
    );
    assert_eq!(
        drawn.given(at(LoopId::Hole(1), 0)),
        Some(at(LoopId::Outer, 1))
    );
    assert_eq!(drawn.given(at(LoopId::Hole(2), 0)), None);
    assert_eq!(drawn.joins().len(), 3);
    assert_eq!(drawn.joints().len(), 1);
    assert_eq!(drawn.joints()[0].at, p(10.0, 10.0));
}

/// The SVG outline `M0 0 C0 5 12 4 11 -1 C10 -6 -1 -5 0 0 Z`, its y down as drawn.
fn svg_cubics() -> Vec<Segment> {
    vec![
        Segment::cubic(p(0.0, 0.0), p(0.0, 5.0), p(12.0, 4.0), p(11.0, -1.0)),
        Segment::cubic(p(11.0, -1.0), p(10.0, -6.0), p(-1.0, -5.0), p(0.0, 0.0)),
    ]
}

#[test]
fn cubics_turning_past_a_half_turn_are_halved_until_each_part_is_proved() {
    let res = Resolution::default();
    assert!(matches!(
        Region::new(svg_cubics(), Vec::new(), res),
        Err(PlanarError::Degenerate { at: a, why: Degenerate::Turns }) if a == at(LoopId::Outer, 0)
    ));
    let drawn = Region::drawn(svg_cubics(), Vec::new(), res).unwrap();
    let region = drawn.region();
    let n = region.outer().segments().len();
    assert!(n > 2, "{n}");
    // 1/2 the integral of x dy - y dx over the two cubics' polynomials
    assert!(
        rel(region.area(), 1353.0 / 20.0) < 1e-12,
        "{}",
        region.area()
    );
    // the parts of each cubic continue it: each later part joins the one before
    let joins = drawn.joins();
    let parts = |g: usize| {
        (0..n)
            .filter(|&i| drawn.given(at(LoopId::Outer, i)) == Some(at(LoopId::Outer, g)))
            .count()
    };
    assert_eq!(parts(0) + parts(1), n);
    assert!(parts(0) > 1 && parts(1) > 1);
    assert_eq!(joins[0].iter().filter(|&&j| !j).count(), 2, "{joins:?}");
    for s in region.outer().segments() {
        assert!(matches!(s, Segment::Cubic { .. }), "{s:?}");
    }
}

#[test]
fn a_cubic_with_a_cusp_is_still_refused_as_turning() {
    let res = Resolution::default();
    // B'(1/2) = 0: the tangent reverses at the cusp, and no part holding it is proved
    let cusp = vec![
        Segment::cubic(p(0.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), p(1.0, 0.0)),
        Segment::line(p(1.0, 0.0), p(1.0, -1.0)),
        Segment::line(p(1.0, -1.0), p(0.0, 0.0)),
    ];
    assert!(matches!(
        Region::drawn(cusp, Vec::new(), res),
        Err(PlanarError::Degenerate { at: a, why: Degenerate::Turns }) if a == at(LoopId::Outer, 0)
    ));
}
