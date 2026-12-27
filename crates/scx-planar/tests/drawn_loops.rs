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

/// A closed polyline through `pts`.
fn poly(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a.0, a.1), p(b.0, b.1))
        })
        .collect()
}

/// SolidCraft `fold_past_zone_material_one_side_holds` (sc-911 G9, PF4605): two diamond
/// cut-outs of a 120 x 80 plate meeting at the origin, as the pin's sheet reads them back: one
/// hole loop through the origin twice. The pin's `region_loops_with_data` splits it there into
/// two simple loops (`simple_loops_with_data`); here they are two holes pinched at the origin.
/// Truth: each diamond's diagonals are 10 and 10, 50 mm² each, so 9600 - 100.
#[test]
fn a_hole_through_a_point_twice_is_two_holes_pinched_there() {
    let res = Resolution::default();
    let plate = poly(&[(-60.0, -40.0), (60.0, -40.0), (60.0, 40.0), (-60.0, 40.0)]);
    let diamonds = poly(&[
        (5.0, -5.0),
        (0.0, -10.0),
        (-5.0, -5.0),
        (0.0, 0.0),
        (-5.0, 5.0),
        (0.0, 10.0),
        (5.0, 5.0),
        (0.0, 0.0),
    ]);
    assert!(matches!(
        Region::new(plate.clone(), vec![diamonds.clone()], res),
        Err(PlanarError::Touching { .. })
    ));
    let drawn = Region::drawn(plate, vec![diamonds], res).unwrap();
    let region = drawn.region();
    assert_eq!(region.pinches(), &[p(0.0, 0.0)]);
    assert_eq!(region.holes().len(), 2);
    assert!(rel(region.area(), 9500.0) < 1e-14, "{}", region.area());
    // every segment maps back to one given, each given once
    let mut given: Vec<SegmentRef> = (0..2)
        .flat_map(|h| (0..4).map(move |s| at(LoopId::Hole(h), s)))
        .map(|a| drawn.given(a).unwrap())
        .collect();
    given.sort();
    assert_eq!(
        given,
        (0..8).map(|s| at(LoopId::Hole(0), s)).collect::<Vec<_>>()
    );
    let region = drawn.into_region().unwrap();
    assert_eq!(region.holes().len(), 2);
}

/// SolidCraft `a_cut_out_with_a_corner_on_the_sheets_edge_at_a_bend_folds_with_the_sheet`
/// (#1095; sc-911 G9, PF4605): a triangle 3 deep and 2 across cut from a 100 x 60 flat with
/// its corner on the flat's edge x = 0, the outline passing that corner twice as the pin reads
/// it. Split there (the pin's `simple_loops_with_data`): the outline, and the triangle a hole
/// pinched to it. Truth: 6000 - 3.
#[test]
fn an_outline_through_a_point_twice_is_the_outline_and_a_hole_pinched_to_it() {
    let res = Resolution::default();
    let notched = poly(&[
        (0.0, 0.0),
        (100.0, 0.0),
        (100.0, 60.0),
        (0.0, 60.0),
        (0.0, 30.0),
        (3.0, 31.0),
        (3.0, 29.0),
        (0.0, 30.0),
    ]);
    assert!(matches!(
        Region::new(notched.clone(), Vec::new(), res),
        Err(PlanarError::Touching { .. })
    ));
    let drawn = Region::drawn(notched, Vec::new(), res).unwrap();
    let region = drawn.region();
    assert_eq!(region.pinches(), &[p(0.0, 30.0)]);
    assert_eq!(region.outer().segments().len(), 5);
    assert_eq!(region.holes().len(), 1);
    assert!(rel(region.area(), 5997.0) < 1e-14, "{}", region.area());
    // the outline keeps its given numbers; the triangle is given segments 4, 5 and 6
    assert_eq!(
        drawn.given(at(LoopId::Outer, 0)),
        Some(at(LoopId::Outer, 0))
    );
    let mut hole: Vec<usize> = (0..3)
        .map(|s| drawn.given(at(LoopId::Hole(0), s)).unwrap().segment)
        .collect();
    hole.sort_unstable();
    assert_eq!(hole, [4, 5, 6]);
}

/// Material touching material at a point (two squares meeting at a corner, drawn as one loop
/// through it twice) is no one region: still refused as a touch, as is an island inside a
/// hole drawn as the hole's loop passing a point twice.
#[test]
fn loops_through_a_point_twice_that_no_one_region_holds_are_still_refused() {
    let res = Resolution::default();
    let bow = poly(&[
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 10.0),
        (20.0, 10.0),
        (20.0, 20.0),
        (10.0, 20.0),
        (10.0, 10.0),
        (0.0, 10.0),
    ]);
    assert!(matches!(
        Region::drawn(bow, Vec::new(), res),
        Err(PlanarError::Touching { .. })
    ));
    let plate = poly(&[(-60.0, -40.0), (60.0, -40.0), (60.0, 40.0), (-60.0, 40.0)]);
    // a hole with an island hung inside it at (10, 0)
    let hole_with_island = poly(&[
        (-20.0, -20.0),
        (-20.0, 20.0),
        (20.0, 20.0),
        (20.0, 0.0),
        (10.0, 0.0),
        (5.0, -5.0),
        (5.0, 5.0),
        (10.0, 0.0),
        (20.0, 0.0),
        (20.0, -20.0),
    ]);
    assert!(Region::drawn(plate, vec![hole_with_island], res).is_err());
}

/// A loose polyline loop through `pts`.
fn loose(pts: &[(f64, f64)]) -> scx_planar::Loop2 {
    scx_planar::Loop2 {
        segs: (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                scx_planar::Seg2::Line {
                    a: p(a.0, a.1),
                    b: p(b.0, b.1),
                }
            })
            .collect(),
    }
}

/// SolidCraft `a_hole_reaching_into_a_bend_is_refused_and_a_deep_pocket_kept` (#6748; sc-911
/// G9, PF4605): the web's flat panel, x -98..-2 by 40, with a hole of diameter 6 about
/// (-5, 20) whose circle touches the panel's edge x = -2, as SolidCraft hands it to the
/// planar reader: one outer loop passing (-2, 20) twice, the circle there as two arcs. The
/// pin's reader (`prism::sheet::region_loops_with_data`) splits it; here the circle is a hole
/// pinched to the outline. Truth: 96 · 40 - 9π.
#[test]
fn a_loose_outline_through_a_point_twice_reads_as_a_pinched_hole() {
    use scx_planar::{Loop2, Region2, Seg2};
    let res = Resolution::new(scx_num::units::Length::from_mm(1.118_034_292_855_154_6e-4)).unwrap();
    let line = |a: (f64, f64), b: (f64, f64)| Seg2::Line {
        a: p(a.0, a.1),
        b: p(b.0, b.1),
    };
    let arc = |start: f64, sweep: f64| Seg2::Arc {
        centre: p(-5.0, 20.0),
        radius: 2.999_999_999_999_999_6,
        start,
        sweep,
    };
    let outer = Loop2 {
        segs: vec![
            line((-98.0, 0.0), (-2.0, 0.0)),
            line((-2.0, 0.0), (-2.0, 20.0)),
            arc(core::f64::consts::TAU, -3.754_592_653_589_792),
            arc(2.528_592_653_589_793_6, -2.528_592_653_589_793_6),
            line((-2.0, 20.0), (-2.0, 40.0)),
            line((-2.0, 40.0), (-98.0, 40.0)),
            line((-98.0, 40.0), (-98.0, 0.0)),
        ],
    };
    let given = Region2::new(outer, Vec::new());
    assert!(matches!(
        Region::from_loose(&given, res),
        Err(PlanarError::Touching { a, b }) if a == at(LoopId::Outer, 1) && b == at(LoopId::Outer, 3)
    ));
    let region = Region::from_loose_drawn(&given, res.zone(), Resolution::DEFAULT).unwrap();
    // the pinch is the arc's end as computed, an ulp off (-2, 20)
    assert_eq!(region.pinches().len(), 1);
    assert!(region.pinches()[0].distance(p(-2.0, 20.0)) < 1e-12);
    assert_eq!(region.holes().len(), 1);
    assert!(
        rel(region.area(), 3840.0 - 9.0 * PI) < 1e-9,
        "{}",
        region.area()
    );
}

/// SolidCraft `a_plate_widened_by_a_strip_a_hair_off_its_faces_keeps_the_strip` (#24489; sc-911
/// G9, PF4663): a section 100 long and 1.524 high whose top runs on 200 further as a strip
/// 0.2 µm thin, read at SolidCraft's tolerance 3.6e-4: its end, a segment 0.2 µm long, is in
/// a run of short segments, so its two ends are not one point (`short_runs`), and the pin's
/// reader keeps it; the pin builds the section at its zone, 1e-5, where the strip is a sliver
/// 20 zones thin. Read at the tolerance and checked at the pin's zone, the section is the
/// pin's: six segments, 100 · 1.524 + 200 · 2e-4.
#[test]
fn a_loose_loop_with_a_strip_under_the_tolerance_keeps_it_at_the_pins_zone() {
    use scx_planar::Region2;
    let res = Resolution::new(scx_num::units::Length::from_mm(3.616_167_586_906_358e-4)).unwrap();
    let given = Region2::new(
        loose(&[
            (0.0, 0.0),
            (0.0, 1.524),
            (-300.0, 1.524),
            (-300.0, 1.5238),
            (-100.0, 1.5238),
            (-100.0, 0.0),
        ]),
        Vec::new(),
    );
    assert!(matches!(
        Region::from_loose(&given, res),
        Err(PlanarError::Degenerate { at: a, why: Degenerate::Short }) if a == at(LoopId::Outer, 2)
    ));
    let region = Region::from_loose_drawn(&given, res.zone(), Resolution::DEFAULT).unwrap();
    assert_eq!(region.outer().segments().len(), 6);
    assert!(
        rel(region.area(), 152.4 + 200.0 * 2e-4) < 1e-12,
        "{}",
        region.area()
    );
}

/// SolidCraft `a_cut_out_with_a_corner_on_the_sheets_edge_at_a_bend_folds_with_the_sheet`
/// (sc-911 G9, PF4605): a plate 100 by 4.712 with a triangular hole whose corner is a vertex
/// of the plate's edge, the loops given apart. The pin's reader takes them as drawn; here the
/// shared vertex is a pinch. Truth: 100 · 4.71238898 − 3.
#[test]
fn a_hole_given_with_a_corner_on_a_vertex_of_the_outline_is_pinched_there() {
    use scx_planar::Region2;
    let res = Resolution::new(scx_num::units::Length::from_mm(1.260_507_745_772_140_8e-5)).unwrap();
    let (top, mid, low) = (-56.0, -58.356_194_490_192_344, -60.712_388_98);
    let outer = loose(&[
        (0.0, top),
        (0.0, mid),
        (0.0, low),
        (100.0, low),
        (100.0, top),
    ]);
    let hole = loose(&[(0.0, mid), (3.0, mid + 1.0), (3.0, mid - 1.0)]);
    let given = Region2::new(outer, vec![hole]);
    assert!(Region::from_loose(&given, res).is_err());
    let region = Region::from_loose_drawn(&given, res.zone(), Resolution::DEFAULT).unwrap();
    assert_eq!(region.pinches(), &[p(0.0, mid)]);
    assert_eq!(region.holes().len(), 1);
    assert!(
        rel(region.area(), 100.0 * (top - low) - 3.0) < 1e-12,
        "{}",
        region.area()
    );
}

/// A chain's Bézier that turns exactly a half turn is held in halves that are pieces of the one
/// segment given. A cubic whose two arms cross (at x = 1/2, t = 0.0303 and 0.9697) is refused, not
/// taken: its halves meet twice. The refusal is [`PlanarError::Touching`], two curves not proved
/// apart: a pair with a spline is never proved to cross.
///
/// [`PlanarError::Touching`]: scx_planar::PlanarError::Touching
#[test]
fn a_chain_holds_a_curve_turning_a_half_turn_in_halves() {
    let res = Resolution::default();
    let bell = [
        p(-10.0, 2.0),
        p(-10.0, 4.0),
        p(-5.0, 6.0),
        p(5.0, 6.0),
        p(10.0, 4.0),
        p(10.0, 2.0),
    ];
    let whole = Segment::bezier(&bell).unwrap();
    let lead = Segment::line(p(-12.0, 2.0), p(-10.0, 2.0));
    let c = scx_planar::Polycurve::new(vec![lead, whole], res).unwrap();
    assert_eq!((c.segments().len(), c.sources().given_len()), (3, 2));
    let given: Vec<_> = (0..3).map(|k| c.sources().given(k).unwrap()).collect();
    assert_eq!(
        given.iter().map(|g| g.segment).collect::<Vec<_>>(),
        [0, 1, 1]
    );
    assert!(!c.sources().goes_on(1) && c.sources().goes_on(2));
    // at the cut, t = 1/2: x = 0, y = (2 (2 + 5 * 4 + 10 * 6)) / 32
    let cut = c.segments()[1].end();
    assert!(
        cut.x.abs() < 1e-14 && (cut.y - 5.125).abs() < 1e-14,
        "{cut:?}"
    );

    let looped = Segment::cubic(p(0.0, 0.0), p(6.0, 5.0), p(-5.0, 5.0), p(1.0, 0.0));
    let e = scx_planar::Polycurve::new(vec![looped], res).unwrap_err();
    assert_eq!(e.name(), "Touching", "{e}");
}

/// A loose outline read at a tolerance of 1.2 zones: starts up to 12 zones apart are one point.
fn read_loose(pts: &[(f64, f64)]) -> Region {
    let given = scx_planar::Region2::new(loose(pts), vec![]);
    let read = scx_num::units::Length::from_mm(1.2e-5);
    Region::from_loose_drawn(&given, read, Resolution::DEFAULT).unwrap()
}

/// `pts` from every start, one way round and then the other.
fn every_way(pts: &[(f64, f64)]) -> impl Iterator<Item = Vec<(f64, f64)>> {
    let back: Vec<_> = pts.iter().rev().copied().collect();
    [pts.to_vec(), back].into_iter().flat_map(|run| {
        (0..run.len()).map(move |first| {
            let mut run = run.clone();
            run.rotate_left(first);
            run
        })
    })
}

/// Two corners of an outline 2.4 zones apart, read as one point: a slit's two lips where a corner
/// of a hole was opened on the side `x = 0`. The pinch is their middle, whichever way the loop is
/// run and wherever it starts, so two readings of one outline are one region (PF9999). Two within
/// the zone stay the first of them.
#[test]
fn a_loose_outline_pinches_at_the_middle_of_two_corners_past_the_zone() {
    let outline = |half: f64| {
        [
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (8e-6, 5.0 + half),
            (3.0, 6.0),
            (3.0, 4.0),
            (8e-6, 5.0 - half),
        ]
    };
    for pts in every_way(&outline(1.2e-5)) {
        let r = read_loose(&pts);
        assert_eq!(r.holes().len(), 1);
        let [pinch] = r.pinches() else {
            panic!("one pinch: {:?}", r.pinches())
        };
        let off = pinch.distance(p(8e-6, 5.0));
        assert!(off < 1e-14, "{off} off the middle: {pts:?}");
        // a triangle on the base 2 with its tip at the pinch
        let want = 100.0 - 2.0 * (3.0 - 8e-6) / 2.0 - 10.0 * 8e-6 / 2.0;
        assert!((r.area() - want).abs() < 1e-9, "{} of {want}", r.area());
    }
    let r = read_loose(&outline(4e-6));
    assert_eq!(r.pinches(), [p(8e-6, 5.0 + 4e-6)]);
}

/// Three starts near one point are no pair, and are read as before PF9999: pinched at the first start
/// the loop comes to that another is near, with the starts within 12 zones of that one. Three
/// groups, lengths in millionths of a millimetre, from every start and both ways round:
/// - two ends 100 apart, and a third start 128 from each, 118 from their middle: never a second
///   hole, which it was when the middle was asked who is near it;
/// - three within 96 of each other: two holes;
/// - a chain, its ends 158 apart: two holes only where its middle one comes first.
#[test]
fn a_group_of_starts_that_is_no_pair_is_read_from_the_first_of_them() {
    let along = |up: f64, down: f64| {
        vec![
            (0.0, 5.0 + up),
            (3.0, 7.6),
            (3.0, 6.4),
            (0.0, 5.0),
            (3.0, 5.6),
            (3.0, 4.4),
            (0.0, 5.0 - down),
        ]
    };
    let aside = vec![
        (0.000_118, 5.000_05),
        (3.0, 7.6),
        (3.0, 6.4),
        (0.000_118, 4.999_95),
        (3.0, 4.7),
        (3.0, 1.0),
        (0.0, 5.0),
    ];
    // each group with the starts that match another, and the holes read from each of them
    let groups = [
        (aside, vec![(0, 1), (3, 1)]),
        (along(48e-6, 48e-6), vec![(0, 2), (3, 2), (6, 2)]),
        (along(94e-6, 64e-6), vec![(0, 1), (3, 2), (6, 1)]),
    ];
    for (tail, starts) in groups {
        let square = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
        let outline: Vec<_> = square.into_iter().chain(tail.iter().copied()).collect();
        for pts in every_way(&outline) {
            let (first, holes) = pts
                .iter()
                .find_map(|q| starts.iter().find(|(k, _)| tail[*k] == *q))
                .map(|&(k, holes)| (tail[k], holes))
                .unwrap();
            let r = read_loose(&pts);
            assert_eq!(r.holes().len(), holes, "{pts:?}");
            assert_eq!(r.pinches(), [p(first.0, first.1)], "{pts:?}");
        }
    }
}

/// The two faces of one cut, read alike (PF9999): a plate 100 by 76 with a triangle of slopes 1/3
/// cut in from (0, 58.5), whose tip was opened, 1.2e-5 back along the plate's side and 1.2e-5 along
/// the cut's. The caller closed each joint by moving the leaving side's end, on one face with the loop
/// one way round and on the other the other way. Both are pinched at the tip itself, so a line
/// across the cut meets both in one point: what one face lost beyond y = 58.712 less what the other
/// kept there is what it lost.
#[test]
fn an_opened_corner_is_pinched_where_it_was_whichever_sides_were_moved() {
    use scx_num::budget::{Budget, Stop};
    use scx_planar::{RegionOp, boolean_with_sources};
    let (y, back) = (58.5, 1.2e-5);
    let along = back / 10.0_f64.sqrt();
    let [side, cut] = [(0.0, back), (3.0 * along, along)];
    // the feet of the upper and the lower end, on the plate's side and on the cut's
    let up = [(side.0, y + side.1), (cut.0, y + cut.1)];
    let low = [(side.0, y - side.1), (cut.0, y - cut.1)];
    let face = |a: (f64, f64), b: (f64, f64)| {
        [
            (0.0, 0.0),
            (100.0, 0.0),
            (100.0, 76.0),
            (0.0, 76.0),
            a,
            (3.0, y + 1.0),
            (3.0, y - 1.0),
            b,
        ]
    };
    let op = |a: &Region, b: &Region, op| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let made = boolean_with_sources(&[a], &[b], op, Resolution::DEFAULT, &mut budget, &stop);
        let [one] = made.unwrap().try_into().unwrap();
        one.region
    };
    let whole = read_loose(&[(0.0, 0.0), (100.0, 0.0), (100.0, 76.0), (0.0, 76.0)]);
    let far = read_loose(&[(0.0, 58.712), (100.0, 58.712), (100.0, 76.0), (0.0, 76.0)]);
    let mut lost = Vec::new();
    for outline in [face(up[0], low[1]), face(up[1], low[0])] {
        for pts in every_way(&outline) {
            let r = read_loose(&pts);
            let [pinch] = r.pinches() else {
                panic!("one pinch: {:?}", r.pinches())
            };
            assert!(pinch.distance(p(0.0, y)) < 1e-10, "{pinch:?}");
            assert!((r.area() - 7597.0).abs() < 1e-8, "{}", r.area());
        }
        lost.push(op(&whole, &read_loose(&outline), RegionOp::Subtract));
    }
    // the cut's side is at x = 0.636 on that line
    let want = (3.0 - 0.636) * (y + 1.0 - 58.712) / 2.0;
    for (a, b) in [(0, 1), (1, 0)] {
        let gone = op(&lost[a], &far, RegionOp::Intersect);
        let kept = op(&far, &lost[b], RegionOp::Subtract);
        let off = op(&gone, &kept, RegionOp::Subtract);
        assert!((off.area() - want).abs() < 1e-8, "{} of {want}", off.area());
    }
}
