// Written for solidcorex. Apache-2.0.
//! [`scx_planar::boolean_with_sources`]: each answer segment names the operand segments it
//! lies on, whole where it is all of one (the pin's `planar_regions_boolean_with_history`,
//! whose `InputBoundary` is [`SegmentSource`]). Each expectation is read off the drawing:
//! which input edge a piece of the answer's outline runs along and whether it runs its
//! full length.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    LoopId, Region, RegionBooleanError, RegionOp, RegionPiece, Segment, SegmentSource, Which,
    boolean_chorded, boolean_with_sources, boolean_with_sources_points, line_continues,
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

fn disc(c: Point2, r: f64) -> Region {
    Region::new(vec![Segment::circle(c, r, Sense::Forward)], vec![], res()).unwrap()
}

fn run(a: &[&Region], b: &[&Region], op: RegionOp) -> Vec<RegionPiece> {
    let traced =
        boolean_with_sources(a, b, op, res(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    // The same answer as without sources, segment for segment.
    let plain = boolean_chorded(a, b, op, res(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(traced.len(), plain.len());
    for (t, q) in traced.iter().zip(&plain) {
        assert_eq!(t.region.outer().segments(), q.region.outer().segments());
        assert_eq!(t.region.holes().len(), q.region.holes().len());
        assert!(q.sources.is_none());
        let s = t.sources.as_ref().unwrap();
        assert_eq!(s.outer.len(), t.region.outer().segments().len());
        assert_eq!(s.holes.len(), t.region.holes().len());
        for (h, l) in s.holes.iter().zip(t.region.holes()) {
            assert_eq!(h.len(), l.segments().len());
        }
    }
    traced
}

fn src(
    operand: Which,
    region: usize,
    in_loop: LoopId,
    segment: usize,
    whole: bool,
) -> SegmentSource {
    SegmentSource {
        operand,
        region,
        in_loop,
        segment,
        whole,
    }
}

/// The sources of the outer segment of `piece` that starts at `at`.
fn outer_from(piece: &RegionPiece, at: Point2) -> Vec<SegmentSource> {
    let segs = piece.region.outer().segments();
    let i = segs
        .iter()
        .position(|s| s.start().distance(at) < 1e-9)
        .unwrap_or_else(|| panic!("no segment from {at:?} in {segs:?}"));
    piece.sources.as_ref().unwrap().outer[i].clone()
}

use LoopId::{Hole, Outer};
use Which::{A, B};

/// Two overlapping squares united: the bottom and top runs are joined across the overlap
/// and lie on both squares' edges, part of each; the far sides are whole edges.
#[test]
fn overlapping_squares_name_both_edges_on_the_joined_runs() {
    let (a, b) = (rect(0.0, 0.0, 10.0, 10.0), rect(5.0, 0.0, 15.0, 10.0));
    let out = run(&[&a], &[&b], RegionOp::Union);
    assert_eq!(out.len(), 1);
    let r = &out[0];
    assert_eq!(r.region.outer().segments().len(), 4);
    assert_eq!(
        outer_from(r, p(0.0, 0.0)),
        vec![src(A, 0, Outer, 0, false), src(B, 0, Outer, 0, false)]
    );
    assert_eq!(outer_from(r, p(15.0, 0.0)), vec![src(B, 0, Outer, 1, true)]);
    assert_eq!(
        outer_from(r, p(15.0, 10.0)),
        vec![src(A, 0, Outer, 2, false), src(B, 0, Outer, 2, false)]
    );
    assert_eq!(outer_from(r, p(0.0, 10.0)), vec![src(A, 0, Outer, 3, true)]);
}

/// Regions of one operand are told apart by index; a second operand that is empty leaves
/// every edge whole.
#[test]
fn an_empty_operand_leaves_every_edge_whole() {
    let (a, b) = (rect(0.0, 0.0, 1.0, 1.0), rect(3.0, 0.0, 4.0, 1.0));
    let out = run(&[&a, &b], &[], RegionOp::Union);
    assert_eq!(out.len(), 2);
    for r in &out {
        let s = r.sources.as_ref().unwrap();
        let region = usize::from(r.region.outer().segments()[0].start().x > 2.0);
        for (i, seg) in s.outer.iter().enumerate() {
            assert_eq!(seg.len(), 1);
            assert_eq!(seg[0].operand, A);
            assert_eq!(seg[0].region, region);
            assert!(seg[0].whole, "{i}: {seg:?}");
        }
    }
}

/// A disc cut from a square is a hole whose one segment is the whole circle; a disc
/// crossing the square's side leaves arcs that are parts of the circle and a side cut in
/// two.
#[test]
fn a_circle_is_whole_as_a_hole_and_part_where_it_crosses() {
    let a = rect(0.0, 0.0, 10.0, 10.0);
    let out = run(&[&a], &[&disc(p(5.0, 5.0), 2.0)], RegionOp::Subtract);
    let s = out[0].sources.as_ref().unwrap();
    assert_eq!(s.holes, vec![vec![vec![src(B, 0, Outer, 0, true)]]]);
    assert!(s.outer.iter().flatten().all(|x| x.operand == A && x.whole));
    // Crossing the right side x = 10.
    let out = run(&[&a], &[&disc(p(10.0, 5.0), 2.0)], RegionOp::Subtract);
    let r = &out[0];
    let s = r.sources.as_ref().unwrap();
    assert!(s.holes.is_empty());
    let sides: Vec<&Vec<SegmentSource>> = s.outer.iter().filter(|x| x[0].operand == A).collect();
    let arcs: Vec<&Vec<SegmentSource>> = s.outer.iter().filter(|x| x[0].operand == B).collect();
    assert_eq!(arcs, vec![&vec![src(B, 0, Outer, 0, false)]]);
    assert_eq!(sides.len(), 5);
    assert_eq!(
        sides.iter().filter(|x| x[0].segment == 1).count(),
        2,
        "the right side in two"
    );
    assert!(sides.iter().all(|x| x[0].whole == (x[0].segment != 1)));
}

/// Coinciding edges are named from both operands, each whole where the edges are equal.
#[test]
fn equal_squares_intersected_name_both_whole() {
    let a = rect(0.0, 0.0, 1.0, 1.0);
    let out = run(&[&a], &[&a], RegionOp::Intersect);
    let s = out[0].sources.as_ref().unwrap();
    for (i, seg) in s.outer.iter().enumerate() {
        let k = out[0].region.outer().segments()[i];
        let j = (0..4)
            .find(|&j| a.outer().segments()[j].start().distance(k.start()) < 1e-12)
            .unwrap();
        assert_eq!(
            seg,
            &vec![src(A, 0, Outer, j, true), src(B, 0, Outer, j, true)]
        );
    }
}

/// A hole of an operand keeps its loop's name.
#[test]
fn a_hole_of_an_operand_is_named_by_its_loop() {
    let ring = Region::new(
        rect(0.0, 0.0, 10.0, 10.0).outer().segments().to_vec(),
        vec![vec![Segment::circle(p(5.0, 5.0), 2.0, Sense::Reversed)]],
        res(),
    )
    .unwrap();
    let out = run(&[&ring], &[&rect(20.0, 0.0, 21.0, 1.0)], RegionOp::Union);
    let r = out.iter().find(|r| !r.region.holes().is_empty()).unwrap();
    assert_eq!(
        r.sources.as_ref().unwrap().holes,
        vec![vec![vec![src(A, 0, Hole(0), 0, true)]]]
    );
}

/// An ellipse arc is an exact atom (PF1378): a square over the upper half cuts the lower arc
/// at `y = -1`; the answer's ellipse runs from one cut to the other through the whole upper
/// arc (one curve, joined where nothing else meets, as a circle's arcs are), so it lies on
/// both operand arcs and is all of neither.
#[test]
fn an_ellipse_arc_is_whole_or_part_on_the_exact_ellipse() {
    let (ea, eb) = (4.0, 2.0);
    let major = Vec2::new(ea, 0.0);
    let half = |from: Point2, to: Point2| {
        Segment::ellipse(p(0.0, 0.0), major, eb / ea, [from, to], Sense::Forward)
    };
    let e = Region::new(
        vec![half(p(ea, 0.0), p(-ea, 0.0)), half(p(-ea, 0.0), p(ea, 0.0))],
        vec![],
        res(),
    )
    .unwrap();
    let out = run(&[&e], &[&rect(-5.0, -1.0, 5.0, 3.0)], RegionOp::Intersect);
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].basis, None);
    let s = out[0].sources.as_ref().unwrap();
    assert!(
        s.outer.contains(&vec![
            src(A, 0, Outer, 0, false),
            src(A, 0, Outer, 1, false)
        ]),
        "{s:?}"
    );
    assert!(s.outer.contains(&vec![src(B, 0, Outer, 0, false)]), "{s:?}");
    // the area: the ellipse above y = -1, pi a b less the cap below it,
    // a b (acos(y/b) - (y/b) sqrt(1 - (y/b)^2)) at y/b = 1/2
    let cap = ea * eb * (core::f64::consts::FRAC_PI_3 - 0.5 * 0.75_f64.sqrt());
    let truth = core::f64::consts::PI * ea * eb - cap;
    let area = out[0].region.area();
    assert!((area - truth).abs() <= 1e-9 * truth, "{area} {truth}");
}

// The pin's `planar_regions_boolean_with_history` tests (solidcore-ops tests/prism.rs).

/// The pin's `planar_boolean_history_names_the_original_clipped_boundary`.
#[test]
fn the_pins_clipped_boundary_names_each_original_edge_as_a_part() {
    let a = rect(0.0, 0.0, 10.0, 10.0);
    let b = rect(5.0, -5.0, 15.0, 5.0);
    let out = run(&[&a], &[&b], RegionOp::Intersect);
    assert_eq!(out.len(), 1);
    let r = &out[0];
    assert!((r.region.area() - 25.0).abs() < 1e-9);
    assert_eq!(r.region.outer().segments().len(), 4);
    assert_eq!(outer_from(r, p(5.0, 0.0)), vec![src(A, 0, Outer, 0, false)]);
    assert_eq!(
        outer_from(r, p(10.0, 0.0)),
        vec![src(A, 0, Outer, 1, false)]
    );
    assert_eq!(
        outer_from(r, p(10.0, 5.0)),
        vec![src(B, 0, Outer, 2, false)]
    );
    assert_eq!(outer_from(r, p(5.0, 5.0)), vec![src(B, 0, Outer, 3, false)]);
    assert!(r.region.holes().is_empty());
}

/// The pin's `coincident_planar_boundaries_keep_both_operands_sources` (a union).
#[test]
fn the_pins_coincident_union_keeps_both_operands() {
    let a = rect(0.0, 0.0, 10.0, 10.0);
    let out = run(&[&a], &[&a], RegionOp::Union);
    assert_eq!(out.len(), 1);
    assert!((out[0].region.area() - 100.0).abs() < 1e-9);
    for (i, k) in out[0].region.outer().segments().iter().enumerate() {
        let j = (0..4)
            .find(|&j| a.outer().segments()[j].start().distance(k.start()) < 1e-12)
            .unwrap();
        assert_eq!(
            out[0].sources.as_ref().unwrap().outer[i],
            vec![src(A, 0, Outer, j, true), src(B, 0, Outer, j, true)]
        );
    }
}

/// The pin's `planar_boundary_history_follows_reversal_holes_and_canonical_order`: an outer
/// loop given clockwise is named by the slots as given.
#[test]
fn the_pins_reversed_outer_and_hole_are_named_by_their_given_slots() {
    let outer: Vec<Segment> = rect(0.0, 0.0, 10.0, 10.0).outer().segments().to_vec();
    let backwards: Vec<Segment> = outer.iter().rev().map(Segment::reversed).collect();
    let hole: Vec<Segment> = rect(2.0, 2.0, 4.0, 4.0).outer().segments().to_vec();
    let a = Region::new(backwards.clone(), vec![hole.clone()], res()).unwrap();
    assert!(a.outer_reversed() && a.holes_reversed() == [true]);
    let out = run(&[&a], &[&rect(-1.0, -1.0, 11.0, 11.0)], RegionOp::Intersect);
    assert_eq!(out.len(), 1);
    let r = &out[0];
    assert!((r.region.area() - 96.0).abs() < 1e-9);
    let s = r.sources.as_ref().unwrap();
    let same = |x: &Segment, y: &Segment| {
        x.start().distance(y.start()) < 1e-9 && x.end().distance(y.end()) < 1e-9
    };
    for (segs, sources, in_loop, given) in [
        (r.region.outer().segments(), &s.outer, Outer, &backwards),
        (r.region.holes()[0].segments(), &s.holes[0], Hole(0), &hole),
    ] {
        assert_eq!(segs.len(), sources.len());
        for (seg, source) in segs.iter().zip(sources) {
            assert_eq!(source.len(), 1);
            let o = source[0];
            assert_eq!(
                (o.operand, o.region, o.in_loop, o.whole),
                (A, 0, in_loop, true)
            );
            let original = &given[o.segment];
            assert!(
                same(seg, original) || same(seg, &original.reversed()),
                "{seg:?} {original:?}"
            );
        }
    }
}

/// The pin's `empty_planar_operand_history_keeps_exact_input_slots_and_geometry`.
#[test]
fn the_pins_empty_first_operand_keeps_the_second_whole() {
    let a = rect(0.0, 0.0, 10.0, 10.0);
    let out = run(&[], &[&a], RegionOp::Union);
    assert_eq!(out.len(), 1);
    assert!((out[0].region.area() - 100.0).abs() < 1e-12);
    for (i, k) in out[0].region.outer().segments().iter().enumerate() {
        let j = (0..4)
            .find(|&j| a.outer().segments()[j].start().distance(k.start()) < 1e-12)
            .unwrap();
        assert_eq!(
            out[0].sources.as_ref().unwrap().outer[i],
            vec![src(B, 0, Outer, j, true)]
        );
    }
    assert!(run(&[], &[&a], RegionOp::Intersect).is_empty());
}

/// The pin's `clipped_merged_planar_boundaries_never_keep_removed_contributors`: the bottom
/// and top runs never name the right rectangle the intersection removed.
#[test]
fn the_pins_clipped_merged_boundary_names_only_the_kept_region() {
    let a = [rect(0.0, 0.0, 5.0, 10.0), rect(5.0, 0.0, 10.0, 10.0)];
    let b = rect(-1.0, -1.0, 2.0, 11.0);
    let out = run(&[&a[0], &a[1]], &[&b], RegionOp::Intersect);
    assert_eq!(out.len(), 1);
    let r = &out[0];
    assert!((r.region.area() - 20.0).abs() < 1e-9);
    assert_eq!(outer_from(r, p(0.0, 0.0)), vec![src(A, 0, Outer, 0, false)]);
    assert_eq!(outer_from(r, p(2.0, 0.0)), vec![src(B, 0, Outer, 1, false)]);
    assert_eq!(
        outer_from(r, p(2.0, 10.0)),
        vec![src(A, 0, Outer, 2, false)]
    );
    assert_eq!(outer_from(r, p(0.0, 10.0)), vec![src(A, 0, Outer, 3, true)]);
}

/// The pin's `circular_readback_pieces_never_claim_the_other_authored_half`. scx joins the
/// two co-circular halves into one circle (nothing else meets them), so its one segment
/// names both halves, each a part: neither half is claimed whole.
#[test]
fn the_pins_two_half_circles_read_back_as_one_circle_naming_both_halves() {
    let c = p(0.0, 0.0);
    let circle = Region::new(
        vec![
            Segment::arc(c, p(5.0, 0.0), p(-5.0, 0.0), Sense::Forward),
            Segment::arc(c, p(-5.0, 0.0), p(5.0, 0.0), Sense::Forward),
        ],
        vec![],
        res(),
    )
    .unwrap();
    let out = run(
        &[&circle],
        &[&rect(-10.0, -10.0, 10.0, 10.0)],
        RegionOp::Intersect,
    );
    assert_eq!(out.len(), 1);
    let r = &out[0];
    assert!((r.region.area() - 25.0 * core::f64::consts::PI).abs() < 1e-7);
    assert_eq!(
        r.sources.as_ref().unwrap().outer,
        vec![vec![src(A, 0, Outer, 0, false), src(A, 0, Outer, 1, false)]]
    );
}

/// PF4089, [`scx_planar::boolean_with_sources_points`]: a tip of a profile past a line, 2e-5
/// past it and 2e-5 across where it crosses (its sides at `atan(1 / 2)` to the line's normal),
/// cut by the half plane past the line, at the default resolution (zone 1e-5). The stretch of
/// the line inside the tip has its middle 8.9e-6 from the tip's sides and its ends on them, so
/// the zone leaves it on the boundary: [`boolean_with_sources`] answers `Undecided`. At the
/// pin's band (1e-7, its bend cut's tolerance) the middle is proved inside, and the cut is the
/// tip, the triangle of area `2e-5 x 2e-5 / 2`, with the line's stretch from the half plane.
#[test]
fn a_tip_past_a_line_under_twice_the_zone_is_cut_at_the_finer_band() {
    let res = Resolution::DEFAULT;
    let fine = Resolution::new(Length::from_mm(1e-7)).unwrap();
    let e = 2e-5;
    let pts = [
        p(e - 6.0, -3.0),
        p(e, 0.0),
        p(e - 6.0, 3.0),
        p(e - 10.0, 3.0),
        p(e - 10.0, -3.0),
    ];
    let segs = (0..5)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 5]))
        .collect();
    let profile = Region::new(segs, vec![], res).unwrap();
    let far = 100.0;
    let half = [p(0.0, -far), p(far, -far), p(far, far), p(0.0, far)];
    let half = Region::new(
        (0..4)
            .map(|i| Segment::line(half[i], half[(i + 1) % 4]))
            .collect(),
        vec![],
        res,
    )
    .unwrap();
    let zone = boolean_with_sources(
        &[&profile],
        &[&half],
        RegionOp::Intersect,
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(
        matches!(zone, Err(RegionBooleanError::Undecided)),
        "{zone:?}"
    );
    let cut = boolean_with_sources_points(
        &[&profile],
        &[&half],
        RegionOp::Intersect,
        (res, fine),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(cut.len(), 1);
    let tip = &cut[0];
    assert_eq!(tip.region.outer().segments().len(), 3);
    let area = tip.region.area();
    assert!((area - 0.5 * e * e).abs() <= 1e-20, "area {area:e}");
    // the stretch on the line is the half plane's, the sides the profile's first two edges
    let s = tip.sources.as_ref().unwrap();
    let by = |w: Which| s.outer.iter().flatten().filter(|x| x.operand == w).count();
    assert_eq!((by(A), by(B)), (2, 1));
}

/// PF4409, PF4453: the near side of a tip cut off along a line at its crossings `2 w e / l`
/// apart (`w` 1, `l` 6). The stretch between the crossings leaves the tip's edge before it at
/// 80.5 degrees, its far end `cos(atan(1 / 6))` of its length from that edge's line: within the
/// zone at `e` 3.04e-5 (9.99e-6), clear of it at 3.05e-5 (1.003e-5). The pin joins two
/// straight edges only where they run on within its parallel angle (half a degree,
/// `is_topological_vertex`), so the trace keeps the corner at either reach (6 segments) and
/// the cut loses nothing (PF4453; main joined at 3.04e-5 and dropped the sliver `y (l - e)`).
/// [`line_continues`] answers which, before the cut, as the trace reads it.
#[test]
fn a_stretch_turning_off_the_edge_before_it_never_continues_it() {
    let res = Resolution::DEFAULT;
    let zone = res.zone().mm();
    let fine = Resolution::new(Length::from_mm(1e-7)).unwrap();
    let (w, l) = (1.0, 6.0);
    for e in [3.04e-5, 3.05e-5] {
        let y = w * e / l;
        let (a, from, to) = (p(e - l, -w), p(0.0, -y), p(0.0, y));
        let pts = [
            a,
            from,
            to,
            p(e - l, w),
            p(e - l - 4.0, w),
            p(e - l - 4.0, -w),
        ];
        let segs = (0..6)
            .map(|i| Segment::line(pts[i], pts[(i + 1) % 6]))
            .collect();
        let profile = Region::new(segs, vec![], res).unwrap();
        let far = 100.0;
        let half = [p(-far, -far), p(0.0, -far), p(0.0, far), p(-far, far)];
        let half = Region::new(
            (0..4)
                .map(|i| Segment::line(half[i], half[(i + 1) % 4]))
                .collect(),
            vec![],
            res,
        )
        .unwrap();
        let cut = boolean_with_sources_points(
            &[&profile],
            &[&half],
            RegionOp::Intersect,
            (res, fine),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(cut.len(), 1, "e {e:e}");
        assert!(!line_continues((a, from), (from, to), zone), "e {e:e}");
        let n = cut[0].region.outer().segments().len();
        assert_eq!(n, 6, "e {e:e}");
        let lost = profile.area() - cut[0].region.area();
        assert!(lost.abs() <= 1e-12, "e {e:e}: lost {lost:e}");
    }
}

/// PF4453: two line pieces meeting at a vertex nothing else meets are one line where the pin's
/// planar boolean joins its two straight edges (`is_topological_vertex`, then
/// `prepare_vertex_join`): their directions within half a degree, and the shorter's far end
/// within the zone of the longer's line. Each case is read off the drawing (zone 1e-5):
/// - a long edge then a short one turning 1 degree: the short one's far end is within the
///   zone (3e-4 sin 1 degree, 5.2e-6) but the turn is past the angle: two lines;
/// - a short edge (1e-3) then a long one (10) turning 0.005 rad (0.29 degree): the short one's
///   start is 1e-3 sin 0.005, 5.0e-6, from the long one's line: one line, though the long
///   one's far end is 0.05 from the short one's line;
/// - a short edge then a long one turning 0.02 rad (1.15 degree): past the angle, two lines;
/// - the same as the second, 0.009 rad (0.52 degree) and its start 9.0e-6 off: past the
///   angle; at 0.008 rad (8.0e-6 off) one line.
#[test]
fn lines_are_one_where_the_pin_joins_their_edges() {
    let zone = Resolution::DEFAULT.zone().mm();
    let turned = |o: Point2, len: f64, angle: f64| {
        p(o.x + len * fmath::cos(angle), o.y + len * fmath::sin(angle))
    };
    let o = p(0.0, 0.0);
    let cases = [
        (10.0, 3e-4, 1f64.to_radians(), false),
        (1e-3, 10.0, 0.005, true),
        (1e-3, 10.0, 0.02, false),
        (1e-3, 10.0, 0.009, false),
        (1e-3, 10.0, 0.008, true),
        (10.0, 1e-3, 0.008, true),
    ];
    for (la, lb, angle, one) in cases {
        let v = p(o.x + la, o.y);
        let far = turned(v, lb, angle);
        assert_eq!(
            line_continues((o, v), (v, far), zone),
            one,
            "{la} then {lb} turning {angle}"
        );
        // either way round
        assert_eq!(
            line_continues((far, v), (v, o), zone),
            one,
            "{lb} then {la} turning {angle}"
        );
    }
}

/// PF4453: a square's bottom edge broken at a vertex `d` below the line 1e-3 from its corner
/// (the two pieces turning 0.23 degree, the corner 1e-3 sin 0.23 degree, 4e-6, from the long piece's
/// line): the pin joins the two straight edges, so the region boolean traces them as one line,
/// the square's 4 segments, the triangle the vertex stood out by (`10 d / 2`, 2e-5) gone. At `d` 4e-5 (the turn
/// 2.3 degrees) the vertex stays: 5 segments, nothing lost.
#[test]
fn a_vertex_a_hair_off_an_edge_is_joined_as_the_pin_joins_it() {
    let res = Resolution::DEFAULT;
    for (d, one) in [(4e-6, true), (4e-5, false)] {
        let pts = [
            p(0.0, 0.0),
            p(1e-3, -d),
            p(10.0, 0.0),
            p(10.0, 10.0),
            p(0.0, 10.0),
        ];
        let segs = (0..5)
            .map(|i| Segment::line(pts[i], pts[(i + 1) % 5]))
            .collect();
        let profile = Region::new(segs, vec![], res).unwrap();
        let cover = {
            let c = [p(-1.0, -1.0), p(11.0, -1.0), p(11.0, 11.0), p(-1.0, 11.0)];
            Region::new(
                (0..4)
                    .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                    .collect(),
                vec![],
                res,
            )
            .unwrap()
        };
        let out = boolean_with_sources(
            &[&profile],
            &[&cover],
            RegionOp::Intersect,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(out.len(), 1, "d {d:e}");
        let n = out[0].region.outer().segments().len();
        assert_eq!(n, if one { 4 } else { 5 }, "d {d:e}");
        let lost = profile.area() - out[0].region.area();
        let sliver = if one { 0.5 * 10.0 * d } else { 0.0 };
        assert!((lost - sliver).abs() <= 1e-12, "d {d:e}: lost {lost:e}");
    }
}

#[test]
fn loop_sample_matches_uniform_segment_points_and_handles_zero() {
    let r = rect(0.0, 0.0, 2.0, 4.0);
    assert!(r.outer().sample(0).is_empty());

    // 1 sample per segment yields each segment's start point (the 4 rectangle corners, CCW).
    let corners = r.outer().sample(1);
    assert_eq!(
        corners,
        vec![p(0.0, 0.0), p(2.0, 0.0), p(2.0, 4.0), p(0.0, 4.0)]
    );

    // 4 samples per segment on a 4-segment rectangle yields 16 points matching `point_at(k / 4)`.
    let pts = r.outer().sample(4);
    assert_eq!(pts.len(), 16);
    assert_eq!(pts[0], p(0.0, 0.0));
    assert_eq!(pts[1], p(0.5, 0.0));
    assert_eq!(pts[2], p(1.0, 0.0));
    assert_eq!(pts[4], p(2.0, 0.0));
    assert_eq!(pts[5], p(2.0, 1.0));

    // Works on curved loops too (a full circle sampled at 4 points gives the 4 cardinal points).
    let c = disc(p(1.0, -2.0), 3.0);
    let ring = c.outer().sample(4);
    assert_eq!(ring.len(), 4);
    let expected = [p(4.0, -2.0), p(1.0, 1.0), p(-2.0, -2.0), p(1.0, -5.0)];
    for (got, want) in ring.iter().zip(expected) {
        assert!(got.distance(want) < 1e-12, "got {got:?}, want {want:?}");
    }
}
