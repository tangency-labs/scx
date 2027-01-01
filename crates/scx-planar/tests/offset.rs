// Written for solidcorex. Apache-2.0.
//! Offsets under a draft, judged against closed forms (research 78 §7.1, TA1): a square's
//! section, a disc's closing height, the incentre apex of a triangle, the hip-roof ridge
//! of a rectangle, the inscribed apex of a quarter disc, the corner rules, the angle range,
//! events between loops, and the regions a section becomes past its first event.
#![allow(clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{
    Above, Corner, Draft, EventKind, Joint, Loop, LoopId, Offset, OffsetError, PastError, Region,
    RegionBooleanError, Segment, SegmentRef, Sense, offset, offset_charged, offset_within,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(pts: &[Point2]) -> Vec<Segment> {
    pts.iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect()
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Segment> {
    polygon(&[p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)])
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Resolution::DEFAULT).unwrap_or_else(|e| panic!("region: {e}"))
}

fn draft(deg: f64) -> Draft {
    Draft::new(deg.to_radians()).unwrap_or_else(|e| panic!("draft: {e}"))
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn near(a: Point2, b: Point2, tol: f64) -> bool {
    close(a.x, b.x, tol) && close(a.y, b.y, tol)
}

/// The start points of a loop's segments.
fn starts(l: &[Segment]) -> Vec<Point2> {
    l.iter().map(Segment::start).collect()
}

#[test]
fn square_section_is_the_smaller_square() {
    let a = 10.0;
    let r = region(rect(0.0, 0.0, a, a), vec![]);
    for deg in [5.0_f64, 10.0, 30.0, 45.0, 60.0] {
        let dr = draft(deg);
        let t = fmath::tan(deg.to_radians());
        let o = offset(&r, dr, Corner::Extend);
        for h in [0.5, 1.0, 2.0, 0.49 * a / t] {
            let s = o.section(h).unwrap_or_else(|e| panic!("{deg} {h}: {e}"));
            let side = a - 2.0 * h * t;
            let d = h * t;
            let want = [p(d, d), p(a - d, d), p(a - d, a - d), p(d, a - d)];
            assert_eq!(s.outer.len(), 4);
            for (got, want) in starts(&s.outer).iter().zip(want) {
                assert!(near(*got, want, 1e-12), "{deg} {h}: {got:?} vs {want:?}");
            }
            let w = s.outer[1].start().x - s.outer[0].start().x;
            assert!(close(w, side, 1e-12));
        }
        // The square closes to its centre at a / (2 tan θ).
        let e = o.first_event().unwrap_or_else(|| panic!("{deg}: no event"));
        assert!(close(e.height, a / (2.0 * t), 1e-12), "{deg}: {}", e.height);
        assert!(e.proved && e.bracket[0] <= e.height && e.height <= e.bracket[1]);
        match e.kind {
            EventKind::Apex { point } => assert!(near(point, p(5.0, 5.0), 1e-12)),
            k => panic!("{deg}: {k:?}"),
        }
    }
}

#[test]
fn disc_closes_at_r_over_tan() {
    let (c, rad) = (p(3.0, -2.0), 4.0);
    let two_arcs = vec![
        Segment::arc(c, p(7.0, -2.0), p(-1.0, -2.0), Sense::Forward),
        Segment::arc(c, p(-1.0, -2.0), p(7.0, -2.0), Sense::Forward),
    ];
    for outer in [vec![Segment::circle(c, rad, Sense::Forward)], two_arcs] {
        let r = region(outer, vec![]);
        for deg in [10.0_f64, 30.0, 45.0, 80.0] {
            let t = fmath::tan(deg.to_radians());
            let o = offset(&r, draft(deg), Corner::Extend);
            let e = o.first_event().unwrap_or_else(|| panic!("{deg}: no event"));
            assert!(
                close(e.height, rad / t, 1e-12 * rad / t),
                "{deg}: {}",
                e.height
            );
            assert!(e.proved);
            match e.kind {
                EventKind::Apex { point } => assert!(near(point, c, 1e-9)),
                k => panic!("{deg}: {k:?}"),
            }
            // The section's radius is r - h tan θ.
            let h = 0.5 * rad / t;
            let s = o.section(h).unwrap_or_else(|e| panic!("{e}"));
            for seg in &s.outer {
                let q = seg.start();
                let rr = fmath::hypot(q.x - c.x, q.y - c.y);
                assert!(close(rr, rad - h * t, 1e-12), "{rr}");
            }
        }
    }
}

#[test]
fn triangle_closes_at_its_incentre() {
    // issue_1449:215-216: the 3-4-5 triangle at 45° closes at (1, 1, 1).
    let r = region(polygon(&[p(0.0, 0.0), p(4.0, 0.0), p(0.0, 3.0)]), vec![]);
    let o = offset(&r, draft(45.0), Corner::Extend);
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, 1.0, 1e-12), "{}", e.height);
    match e.kind {
        EventKind::Apex { point } => assert!(near(point, p(1.0, 1.0), 1e-12), "{point:?}"),
        k => panic!("{k:?}"),
    }
    // A scalene triangle at 20°: the apex at its incentre, the inradius over tan θ.
    let (a, b, c) = (p(0.0, 0.0), p(7.0, 1.0), p(2.0, 5.0));
    let r = region(polygon(&[a, b, c]), vec![]);
    let (la, lb, lc) = (b.distance(c), c.distance(a), a.distance(b));
    let per = la + lb + lc;
    let inc = p(
        (la * a.x + lb * b.x + lc * c.x) / per,
        (la * a.y + lb * b.y + lc * c.y) / per,
    );
    let area = 0.5 * ((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)).abs();
    let inr = 2.0 * area / per;
    let t = fmath::tan(20.0_f64.to_radians());
    let o = offset(&r, draft(20.0), Corner::Round);
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, inr / t, 1e-12 * inr / t), "{}", e.height);
    match e.kind {
        EventKind::Apex { point } => assert!(near(point, inc, 1e-12), "{point:?} {inc:?}"),
        k => panic!("{k:?}"),
    }
}

#[test]
fn strip_closes_to_its_ridge() {
    // issue_1449: the strip 20 x 2 at 10° closes at z* = b / (2 t) along a ridge a - b long.
    let (a, b) = (20.0, 2.0);
    let r = region(rect(0.0, 0.0, a, b), vec![]);
    let t = fmath::tan(10.0_f64.to_radians());
    let o = offset(&r, draft(10.0), Corner::Extend);
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, b / (2.0 * t), 1e-12), "{}", e.height);
    match e.kind {
        EventKind::Ridge { from, to } => {
            let (lo, hi) = if from.x < to.x {
                (from, to)
            } else {
                (to, from)
            };
            assert!(near(lo, p(1.0, 1.0), 1e-12), "{lo:?}");
            assert!(near(hi, p(19.0, 1.0), 1e-12), "{hi:?}");
        }
        k => panic!("{k:?}"),
    }
}

#[test]
fn near_square_rectangle_ridge_or_apex() {
    // issue_1449:340: the rectangle 2 x (2 + δ) at 45° closes at height 1; a ridge δ long
    // when δ is above the resolution, an apex when below.
    for (delta, ridge) in [(1e-3, true), (1e-12, false)] {
        let r = region(rect(0.0, 0.0, 2.0 + delta, 2.0), vec![]);
        let o = offset(&r, draft(45.0), Corner::Extend);
        let e = o.first_event().unwrap_or_else(|| panic!("no event"));
        assert!(close(e.height, 1.0, 1e-12), "{}", e.height);
        match (e.kind, ridge) {
            (EventKind::Ridge { from, to }, true) => {
                assert!(close(from.distance(to), delta, 1e-12));
                assert!(close(from.y, 1.0, 1e-12) && close(to.y, 1.0, 1e-12));
            }
            (EventKind::Apex { point }, false) => assert!(near(point, p(1.0, 1.0), 1e-9)),
            (k, _) => panic!("{delta}: {k:?}"),
        }
    }
}

#[test]
fn quarter_disc_closes_at_its_inscribed_centre() {
    // issue_1449:322: R = 10 at 45°; the apex at (ρ, ρ), ρ = R sin45 / (1 + sin45).
    let big = 10.0;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(big, 0.0)),
        Segment::arc(p(0.0, 0.0), p(big, 0.0), p(0.0, big), Sense::Forward),
        Segment::line(p(0.0, big), p(0.0, 0.0)),
    ];
    let r = region(outer, vec![]);
    let h = FRAC_1_SQRT_2;
    let rho = big * h / (1.0 + h);
    for corner in [Corner::Extend, Corner::Tangent, Corner::Round] {
        let o = offset(&r, draft(45.0), corner);
        let e = o.first_event().unwrap_or_else(|| panic!("no event"));
        assert!(
            close(e.height, rho, 1e-12),
            "{corner:?}: {} vs {rho}",
            e.height
        );
        match e.kind {
            EventKind::Apex { point } => {
                assert!(near(point, p(rho, rho), 1e-9), "{point:?}");
                // On the bisector at R / (1 + sin45) from the corner.
                assert!(close(fmath::hypot(point.x, point.y), big / (1.0 + h), 1e-9));
            }
            k => panic!("{corner:?}: {k:?}"),
        }
    }
}

#[test]
fn circular_segment_closes_at_its_inscribed_circle() {
    // The segment of a circle of radius R cut by a chord at distance c from the centre:
    // its inscribed circle has radius (R - c) / 2.
    let (s, c) = (4.0, 3.0);
    let big = fmath::hypot(s, c);
    let centre = p(0.0, -c);
    let outer = vec![
        Segment::line(p(-s, 0.0), p(s, 0.0)),
        Segment::arc(centre, p(s, 0.0), p(-s, 0.0), Sense::Forward),
    ];
    let r = region(outer, vec![]);
    let o = offset(&r, draft(45.0), Corner::Extend);
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    let want = (big - c) / 2.0;
    assert!(close(e.height, want, 1e-12), "{} vs {want}", e.height);
    match e.kind {
        EventKind::Apex { point } => assert!(near(point, p(0.0, want), 1e-6), "{point:?}"),
        k => panic!("{k:?}"),
    }
}

#[test]
fn outward_rectangle_keeps_its_corners() {
    // issue_1449: the rectangle 20 x 10 at -10°: every corner moves out by o = h tan 10.
    let r = region(rect(0.0, 0.0, 20.0, 10.0), vec![]);
    let o = offset(&r, draft(-10.0), Corner::Extend);
    assert!(o.first_event().is_none());
    let h = 7.0;
    let off = h * fmath::tan(10.0_f64.to_radians());
    let s = o.section(h).unwrap_or_else(|e| panic!("{e}"));
    let want = [
        p(-off, -off),
        p(20.0 + off, -off),
        p(20.0 + off, 10.0 + off),
        p(-off, 10.0 + off),
    ];
    assert_eq!(s.outer.len(), 4);
    for (got, want) in starts(&s.outer).iter().zip(want) {
        assert!(near(*got, want, 1e-12), "{got:?} vs {want:?}");
    }
    // Rounded corners: four lines and four quarter circles of radius o.
    let o = offset(&r, draft(-10.0), Corner::Round);
    let s = o.section(h).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(s.outer.len(), 8);
    let arcs = s
        .outer
        .iter()
        .filter(|g| matches!(g, Segment::Arc { .. }))
        .count();
    assert_eq!(arcs, 4);
}

#[test]
fn the_sign_picks_the_side() {
    let r = region(rect(0.0, 0.0, 6.0, 4.0), vec![]);
    let area = |s: &[Segment]| {
        starts(s)
            .iter()
            .zip(starts(s).iter().cycle().skip(1))
            .map(|(a, b)| a.x * b.y - a.y * b.x)
            .sum::<f64>()
            / 2.0
    };
    let inward = offset(&r, draft(20.0), Corner::Extend);
    let outward = offset(&r, draft(-20.0), Corner::Extend);
    let si = inward.section(1.0).unwrap_or_else(|e| panic!("{e}"));
    let so = outward.section(1.0).unwrap_or_else(|e| panic!("{e}"));
    assert!(area(&si.outer) < 24.0 && area(&so.outer) > 24.0);
    // A zero angle moves nothing and has no event.
    let zero = offset(&r, draft(0.0), Corner::Extend);
    assert!(zero.first_event().is_none());
    let sz = zero.section(100.0).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(sz.outer, r.outer().segments());
}

#[test]
fn angle_out_of_range_is_refused() {
    for a in [
        FRAC_PI_2,
        -FRAC_PI_2,
        100.0_f64.to_radians(),
        PI,
        f64::NAN,
        f64::INFINITY,
    ] {
        match Draft::new(a) {
            Err(e @ OffsetError::AngleOutOfRange { .. }) => {
                assert_eq!(e.name(), "AngleOutOfRange");
            }
            other => panic!("{a}: {other:?}"),
        }
    }
    assert!(Draft::new(89.9_f64.to_radians()).is_ok());
    assert!(Draft::new(-89.9_f64.to_radians()).is_ok());
}

#[test]
fn heights_past_the_event_are_refused() {
    let r = region(rect(0.0, 0.0, 2.0, 2.0), vec![]);
    let o = offset(&r, draft(45.0), Corner::Extend);
    assert!(o.section(0.999).is_ok());
    assert!(matches!(o.section(1.0), Err(OffsetError::PastEvent { .. })));
    assert!(matches!(
        o.section(-1.0),
        Err(OffsetError::HeightOutOfRange { .. })
    ));
    assert!(matches!(
        o.section(f64::NAN),
        Err(OffsetError::HeightOutOfRange { .. })
    ));
}

#[test]
fn half_disc_outward_corner_rules() {
    // The half disc of radius R drafted outward: Extend continues the line and the arc to
    // their meet; Tangent adds a vertical piece at each corner; Round adds a quarter circle.
    let big = 10.0;
    let outer = vec![
        Segment::line(p(-big, 0.0), p(big, 0.0)),
        Segment::arc(p(0.0, 0.0), p(big, 0.0), p(-big, 0.0), Sense::Forward),
    ];
    let r = region(outer, vec![]);
    let h = 3.0;
    let d = h * fmath::tan(15.0_f64.to_radians());
    for (corner, count) in [
        (Corner::Extend, 2),
        (Corner::Tangent, 4),
        (Corner::Round, 4),
    ] {
        let o = offset(&r, draft(-15.0), corner);
        assert!(
            o.first_event().is_none(),
            "{corner:?}: {:?}",
            o.first_event()
        );
        let s = o.section(h).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(s.outer.len(), count, "{corner:?}: {:?}", s.outer);
        let first = s.outer[0];
        match corner {
            // The line y = -d meets the circle of radius R + d.
            Corner::Extend => {
                let x = ((big + d) * (big + d) - d * d).sqrt();
                assert!(near(first.end(), p(x, -d), 1e-12), "{first:?}");
            }
            // The line meets the arc's end tangent x = R + d.
            Corner::Tangent => assert!(near(first.end(), p(big + d, -d), 1e-12)),
            Corner::Round => assert!(near(first.end(), p(big, -d), 1e-12)),
        }
    }
}

#[test]
fn concave_arc_corner_parts_under_extend() {
    // A square whose left side is an arc bulging in, about (-5, 5): drafted outward, the
    // bottom line y = -|d| and the arc's circle of radius √50 - |d| part at
    // |d| = (√50 - 5) / 2. Tangent and Round never part.
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::arc(p(-5.0, 5.0), p(0.0, 10.0), p(0.0, 0.0), Sense::Reversed),
    ];
    let r = region(outer, vec![]);
    let t = fmath::tan(30.0_f64.to_radians());
    let want = (50.0_f64.sqrt() - 5.0) / 2.0 / t;
    let o = offset(&r, draft(-30.0), Corner::Extend);
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, want, 1e-9), "{} vs {want}", e.height);
    assert!(matches!(e.kind, EventKind::Apart { .. }), "{:?}", e.kind);
    for corner in [Corner::Tangent, Corner::Round] {
        let o = offset(&r, draft(-30.0), corner);
        if let Some(e) = o.first_event() {
            assert!(
                !matches!(e.kind, EventKind::Apart { .. }),
                "{corner:?}: {e:?}"
            );
            assert!(e.height > want, "{corner:?}: {e:?}");
        }
    }
}

#[test]
fn hole_meets_outer_loop() {
    // A square hole 1 from the left side: both move 0.5 inward before they meet.
    let hole = rect(1.0, 4.0, 3.0, 6.0);
    let r = region(rect(0.0, 0.0, 10.0, 10.0), vec![hole]);
    let o = offset(&r, draft(45.0), Corner::Extend);
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, 0.5, 1e-12), "{}", e.height);
    match e.kind {
        EventKind::WallsMeet { at, between } => {
            assert!(close(at.x, 0.5, 1e-12), "{at:?}");
            let loops = [between[0].in_loop, between[1].in_loop];
            assert!(loops.contains(&LoopId::Outer), "{between:?}");
            assert!(
                loops.iter().any(|l| matches!(l, LoopId::Hole(0))),
                "{between:?}"
            );
        }
        k => panic!("{k:?}"),
    }
    // The hole grows: at height 0.25 it is the square 1.5 wide.
    let s = o.section(0.25).unwrap_or_else(|e| panic!("{e}"));
    let hp = starts(&s.holes[0]);
    let (xmin, xmax) = hp
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), q| {
            (a.min(q.x), b.max(q.x))
        });
    assert!(close(xmax - xmin, 2.5, 1e-12));
}

#[test]
fn disc_hole_touches_the_outer_side() {
    // A hole of radius 1 at (3, 5): the gap of 2 closes when each has moved 1.
    let hole = vec![Segment::circle(p(3.0, 5.0), 1.0, Sense::Reversed)];
    let r = region(rect(0.0, 0.0, 10.0, 10.0), vec![hole]);
    let t = fmath::tan(30.0_f64.to_radians());
    let o = offset(&r, draft(30.0), Corner::Extend);
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, 1.0 / t, 1e-12), "{}", e.height);
    match e.kind {
        EventKind::WallsMeet { at, between } => {
            assert!(near(at, p(1.0, 5.0), 1e-9), "{at:?}");
            assert!(between.contains(&SegmentRef {
                in_loop: LoopId::Hole(0),
                segment: 0
            }));
        }
        k => panic!("{k:?}"),
    }
}

#[test]
fn notch_vertex_splits_the_far_side() {
    // A U shape: the notch's inner corners move out as the region narrows; the arms close
    // first (each is 2 wide: 1 / tan θ), before the base (3 high).
    let outer = polygon(&[
        p(0.0, 0.0),
        p(8.0, 0.0),
        p(8.0, 6.0),
        p(6.0, 6.0),
        p(6.0, 3.0),
        p(2.0, 3.0),
        p(2.0, 6.0),
        p(0.0, 6.0),
    ]);
    let r = region(outer, vec![]);
    let o = offset(&r, draft(45.0), Corner::Extend);
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, 1.0, 1e-12), "{}", e.height);
    assert!(
        matches!(e.kind, EventKind::WallsMeet { .. }),
        "{:?}",
        e.kind
    );
}

#[test]
fn reach_stops_the_search() {
    // The hole meets the outer loop at 0.5: a reach short of it sees no event, and knows
    // nothing above the reach.
    let hole = rect(1.0, 4.0, 3.0, 6.0);
    let r = region(rect(0.0, 0.0, 10.0, 10.0), vec![hole]);
    let short = offset_within(&r, draft(45.0), Corner::Extend, 0.4);
    assert!(short.first_event().is_none());
    assert!(close(short.reach(), 0.4, 0.0));
    assert!(short.section(0.3).is_ok());
    assert!(matches!(
        short.section(0.6),
        Err(OffsetError::PastReach { .. })
    ));
    let long = offset_within(&r, draft(45.0), Corner::Extend, 0.6);
    let e = long.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, 0.5, 1e-12), "{}", e.height);
}

#[test]
fn a_far_pair_is_found_past_the_first_window() {
    // Nine disc holes in a 100 × 12 strip: each grows to touch both long sides at
    // 2.5, well past the search's first window (a 64th of the size), and before the
    // holes touch each other (4) or the short sides (4.5).
    let holes = (1..10)
        .map(|i| {
            vec![Segment::circle(
                p(10.0 * f64::from(i), 6.0),
                1.0,
                Sense::Reversed,
            )]
        })
        .collect();
    let r = region(rect(0.0, 0.0, 100.0, 12.0), holes);
    let e = offset(&r, draft(45.0), Corner::Extend)
        .first_event()
        .copied()
        .unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, 2.5, 1e-12), "{}", e.height);
    match e.kind {
        EventKind::WallsMeet { at, .. } => {
            assert!(close(at.y, 2.5, 1e-9) || close(at.y, 9.5, 1e-9), "{at:?}");
        }
        k => panic!("{k:?}"),
    }
}

/// PF1059 (#24053): a horn, two circles touching at its tip (radius 10 about the origin, radius 5
/// about (5, 0), the tip at (10, 0)). Drafted outward the first circle grows and the second
/// shrinks, so the continued carriers part at once: `Extend` and `Tangent` have an `Apart` event
/// at height 0 at the tip; `Round` has none there (its half turn about the tip joins the
/// pieces), and inward the carriers keep meeting until the radii have moved 5.
#[test]
fn a_horn_tip_drafted_outward_parts_at_once() {
    let horn = region(
        vec![
            Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
            Segment::line(p(0.0, 10.0), p(5.0, 5.0)),
            Segment::arc(p(5.0, 0.0), p(5.0, 5.0), p(10.0, 0.0), Sense::Reversed),
        ],
        vec![],
    );
    let [arc_in, arc_out] = [2, 0].map(|segment| SegmentRef {
        in_loop: LoopId::Outer,
        segment,
    });
    for corner in [Corner::Extend, Corner::Tangent] {
        let e = offset(&horn, draft(-1.0), corner)
            .first_event()
            .copied()
            .unwrap_or_else(|| panic!("{corner:?}: no event"));
        assert_eq!(e.height, 0.0, "{corner:?}");
        let EventKind::Apart { at, between } = e.kind else {
            panic!("{corner:?}: {:?}", e.kind)
        };
        assert!(near(at, p(10.0, 0.0), 1e-12), "{at:?}");
        assert_eq!(between, [arc_in, arc_out]);
    }
    let round = offset(&horn, draft(-1.0), Corner::Round);
    assert!(
        round.first_event().is_none_or(|e| e.height > 0.0),
        "{:?}",
        round.first_event()
    );
    // Inward the carriers meet until `R1 - R2 = 5 - 2 d` has fallen to the circles' tangency
    // again at d = 5 (then they part): no event at height 0.
    let inward = offset(&horn, draft(3.0), Corner::Extend);
    assert!(inward.first_event().is_none_or(|e| e.height > 0.0));
}

/// The regions past `o`'s first event.
fn past(o: &Offset) -> Result<Vec<Above>, PastError> {
    o.past(&mut Budget::unlimited(), &Stop::new())
}

/// The profile segment index each segment of `a`'s outer loop lies on, by its sources.
fn outer_sources(o: &Offset, a: &Above) -> Vec<Vec<usize>> {
    let plan = o.plan();
    a.sources[0]
        .iter()
        .map(|seg| {
            seg.iter()
                .map(|r| plan[r.ring].pieces[r.piece].source.segment)
                .collect()
        })
        .collect()
}

#[test]
fn past_a_vanished_wall_the_section_goes_on() {
    // A 10 x 4 rectangle with its top right corner chamfered 0.5: the chamfer's ends close
    // at d = (0.5 √2) / (2 tan 22.5°), long before the ridge at d = 2; above, the chamfer is
    // gone and the rectangle's four sides go on.
    let outer = polygon(&[
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 3.5),
        p(9.5, 4.0),
        p(0.0, 4.0),
    ]);
    let o = offset(&region(outer, vec![]), draft(45.0), Corner::Extend);
    let d = 0.5 * 2.0_f64.sqrt() / (2.0 * fmath::tan(22.5_f64.to_radians()));
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, d, 1e-12), "{}", e.height);
    assert!(
        matches!(e.kind, EventKind::WallsMeet { .. }),
        "{:?}",
        e.kind
    );
    let above = past(&o).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(above.len(), 1);
    let a = &above[0];
    assert!(a.region.holes().is_empty());
    assert_eq!(a.region.outer().segments().len(), 4);
    assert!(close(
        a.region.area(),
        (10.0 - 2.0 * d) * (4.0 - 2.0 * d),
        1e-9
    ));
    let mut src: Vec<Vec<usize>> = outer_sources(&o, a);
    src.sort();
    assert_eq!(src, vec![vec![0], vec![1], vec![3], vec![4]]);
    // The corner the chamfer left.
    assert!(starts(a.region.outer().segments()).iter().any(|q| near(
        *q,
        p(10.0 - d, 4.0 - d),
        1e-9
    )));
}

#[test]
fn past_a_vertex_reaching_the_far_side_splits_the_region() {
    // A V notch from the top of a 10 x 4 rectangle, its tip 1 above the base: the tip moves
    // down at √10 (its sides lean 1 in 3) and the base up at 1, so they meet at
    // d = 1 / (1 + √10) and the region splits in two, the base cut at the tip.
    let outer = polygon(&[
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 4.0),
        p(6.0, 4.0),
        p(5.0, 1.0),
        p(4.0, 4.0),
        p(0.0, 4.0),
    ]);
    let o = offset(&region(outer, vec![]), draft(45.0), Corner::Extend);
    let d = 1.0 / (1.0 + 10.0_f64.sqrt());
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, d, 1e-12), "{}", e.height);
    let above = past(&o).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(above.len(), 2);
    let h = 4.0 - 2.0 * d;
    let want = h * ((5.0 - d) + (5.0 - (4.0 - 2.0 * d) / 3.0 - d)) / 2.0;
    for a in &above {
        assert_eq!(a.region.outer().segments().len(), 4);
        assert!(close(a.region.area(), want, 1e-9), "{}", a.region.area());
        assert!(
            starts(a.region.outer().segments())
                .iter()
                .any(|q| near(*q, p(5.0, d), 1e-9))
        );
        // Each half keeps a piece of the base.
        assert!(outer_sources(&o, a).contains(&vec![0]));
    }
}

#[test]
fn past_a_neck_the_coincident_stretch_is_dropped() {
    // The dumbbell: two 4 x 4 squares joined by a neck 1 wide. At 45° the neck's sides meet
    // along its length at height 0.5 and are dropped; each square goes on 3 wide, its side
    // by the neck one segment on both of the profile's sides there.
    let outer = polygon(&[
        p(0.0, 0.0),
        p(4.0, 0.0),
        p(4.0, 1.5),
        p(6.0, 1.5),
        p(6.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 4.0),
        p(6.0, 4.0),
        p(6.0, 2.5),
        p(4.0, 2.5),
        p(4.0, 4.0),
        p(0.0, 4.0),
    ]);
    let o = offset(&region(outer, vec![]), draft(45.0), Corner::Extend);
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, 0.5, 1e-12), "{}", e.height);
    let above = past(&o).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(above.len(), 2);
    let mut joined = Vec::new();
    for a in &above {
        assert_eq!(a.region.outer().segments().len(), 4);
        assert!(close(a.region.area(), 9.0, 1e-9), "{}", a.region.area());
        joined.extend(outer_sources(&o, a).into_iter().filter(|s| s.len() == 2));
    }
    joined.sort();
    assert_eq!(joined, vec![vec![1, 9], vec![3, 7]]);
}

#[test]
fn past_an_arc_reaching_zero_leaves_a_corner() {
    // A 10 x 4 rectangle with its top right corner rounded 1: at 45° the arc's radius
    // reaches 0 at height 1, and the sides it joined meet in a corner above.
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 3.0)),
        Segment::arc(p(9.0, 3.0), p(10.0, 3.0), p(9.0, 4.0), Sense::Forward),
        Segment::line(p(9.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ];
    let o = offset(&region(outer, vec![]), draft(45.0), Corner::Extend);
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, 1.0, 1e-12), "{}", e.height);
    let above = past(&o).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(above.len(), 1);
    let a = &above[0];
    assert_eq!(a.region.outer().segments().len(), 4);
    assert!(close(a.region.area(), 16.0, 1e-9));
    assert!(
        a.region
            .outer()
            .segments()
            .iter()
            .all(|s| matches!(s, Segment::Line { .. }))
    );
    assert!(
        starts(a.region.outer().segments())
            .iter()
            .any(|q| near(*q, p(9.0, 3.0), 1e-9))
    );
}

#[test]
fn past_simultaneous_events_are_taken_at_once() {
    // All four corners rounded 1: the four arcs reach 0 together at height 1.
    let c = |x: f64, y: f64, a: Point2, b: Point2| Segment::arc(p(x, y), a, b, Sense::Forward);
    let outer = vec![
        Segment::line(p(1.0, 0.0), p(9.0, 0.0)),
        c(9.0, 1.0, p(9.0, 0.0), p(10.0, 1.0)),
        Segment::line(p(10.0, 1.0), p(10.0, 3.0)),
        c(9.0, 3.0, p(10.0, 3.0), p(9.0, 4.0)),
        Segment::line(p(9.0, 4.0), p(1.0, 4.0)),
        c(1.0, 3.0, p(1.0, 4.0), p(0.0, 3.0)),
        Segment::line(p(0.0, 3.0), p(0.0, 1.0)),
        c(1.0, 1.0, p(0.0, 1.0), p(1.0, 0.0)),
    ];
    let o = offset(&region(outer, vec![]), draft(45.0), Corner::Extend);
    let e = o.first_event().unwrap_or_else(|| panic!("no event"));
    assert!(close(e.height, 1.0, 1e-12), "{}", e.height);
    let above = past(&o).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(above.len(), 1);
    let a = &above[0];
    let mut src = outer_sources(&o, a);
    src.sort();
    assert_eq!(src, vec![vec![0], vec![2], vec![4], vec![6]]);
    assert!(close(a.region.area(), 16.0, 1e-9));
}

#[test]
fn past_a_hole_opens_into_the_outer_loop() {
    // A square hole 1 from the left side: at height 0.5 the hole's left side runs along
    // the outer loop's, both are dropped there, and the hole becomes a notch of one loop.
    let hole = rect(1.0, 4.0, 3.0, 6.0);
    let o = offset(
        &region(rect(0.0, 0.0, 10.0, 10.0), vec![hole]),
        draft(45.0),
        Corner::Extend,
    );
    let above = past(&o).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(above.len(), 1);
    let a = &above[0];
    assert!(a.region.holes().is_empty());
    assert!(
        close(a.region.area(), 81.0 - 9.0, 1e-9),
        "{}",
        a.region.area()
    );
    // Both loops' pieces are on the one loop.
    let rings: Vec<usize> = a.sources[0].iter().flatten().map(|r| r.ring).collect();
    assert!(rings.contains(&0) && rings.contains(&1));
}

#[test]
fn past_refusals() {
    let tb = || {
        past(&offset(
            &region(rect(0.0, 0.0, 4.0, 4.0), vec![]),
            draft(45.0),
            Corner::Extend,
        ))
    };
    assert!(matches!(tb(), Err(PastError::Closes { .. })));
    let out = past(&offset(
        &region(rect(0.0, 0.0, 4.0, 4.0), vec![]),
        draft(-45.0),
        Corner::Extend,
    ));
    assert!(matches!(out, Err(PastError::NoEvent)));
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::arc(p(-5.0, 5.0), p(0.0, 10.0), p(0.0, 0.0), Sense::Reversed),
    ];
    let apart = past(&offset(
        &region(outer, vec![]),
        draft(-30.0),
        Corner::Extend,
    ));
    match apart {
        Err(e @ PastError::Apart { .. }) => assert_eq!(e.kind(), ErrorKind::Unsupported),
        r => panic!("{r:?}"),
    }
}

/// A disc hole that reaches the outer side, `3 - d = 1 + d` at a move of 1, touches it in one
/// point: the section is pinched there, and as it narrows on the two loops go on as one, the
/// side's halves and the disc's arc between them.
#[test]
fn past_a_touch_the_section_is_pinched() {
    let hole = vec![Segment::circle(p(3.0, 5.0), 1.0, Sense::Reversed)];
    let r = region(rect(0.0, 0.0, 10.0, 10.0), vec![hole]);
    let above = past(&offset(&r, draft(30.0), Corner::Extend)).unwrap();
    let [a] = above.as_slice() else {
        panic!("{above:?}")
    };
    let at = a.region.pinches();
    assert!(at.len() == 1 && near(at[0], p(1.0, 5.0), 1e-12), "{at:?}");
    assert_eq!(a.region.outer().segments().len(), 5);
    assert_eq!(a.region.holes().len(), 1);
    let on = offset(&a.region, draft(30.0), Corner::Extend);
    let plan = on.plan();
    assert_eq!(plan.len(), 1);
    assert_eq!(plan[0].pieces.len(), 6);
    // at a further move of 1: the disc of radius 3 about (3, 5) across the side x = 2
    let joints = on.joints_at(1.0 / fmath::tan(30f64.to_radians())).unwrap();
    for y in [5.0 - 8f64.sqrt(), 5.0 + 8f64.sqrt()] {
        assert!(
            joints[0].iter().any(|q| near(*q, p(2.0, y), 1e-9)),
            "{joints:?}"
        );
    }
    // widening from there they part, each loop its own
    let out = offset(&a.region, draft(-30.0), Corner::Extend);
    assert_eq!(out.plan().len(), 2);
}

/// A whole circle offset keeps its seam (PF1043): the section of a disc seamed at a quarter
/// turn is the smaller circle seamed there.
#[test]
fn an_offset_circle_keeps_its_seam() {
    let seam = scx_num::vector2d::UnitVec2::Y;
    let r = region(
        vec![Segment::circle_from(p(1.0, 2.0), 4.0, seam, Sense::Forward)],
        vec![],
    );
    let t = fmath::tan(20f64.to_radians());
    let s = offset(&r, draft(20.0), Corner::Extend)
        .section(1.0)
        .unwrap();
    assert_eq!(s.outer.len(), 1);
    let Segment::Circle {
        radius, seam: got, ..
    } = s.outer[0]
    else {
        panic!("{:?}", s.outer);
    };
    assert_eq!(got, seam);
    assert!(close(radius, 4.0 - t, 1e-12));
    assert!(near(s.outer[0].start(), p(1.0, 2.0 + 4.0 - t), 1e-12));
}

/// Two pointed holes tip to tip at the origin, one lying along x and one standing along y, in
/// the square of side 40 about it: each zero of the two tips with either sign, and the holes in
/// both orders.
fn tips_at_the_origin() -> Vec<(String, Region)> {
    let mut out = Vec::new();
    for signs in 0..16_u32 {
        let zero = |bit: u32| if signs >> bit & 1 == 1 { -0.0 } else { 0.0 };
        let lying = polygon(&[p(zero(0), zero(1)), p(-10.0, -2.0), p(-10.0, 2.0)]);
        let standing = polygon(&[p(zero(2), zero(3)), p(-2.0, 10.0), p(2.0, 10.0)]);
        for holes in [[&lying, &standing], [&standing, &lying]] {
            let holes = holes.map(Clone::clone).to_vec();
            let outer = rect(-20.0, -20.0, 20.0, 20.0);
            let r = Region::with_pinches(outer, holes, Resolution::DEFAULT);
            let name = format!("signs {signs:04b}, holes {}", out.len() % 2);
            out.push((name, r.unwrap_or_else(|e| panic!("region: {e}"))));
        }
    }
    out
}

/// Where two tips meet with more than a half turn of the region between them they part at once
/// as it narrows. A zero coordinate is one number whatever its sign: the event is there for
/// either sign and either order of the holes.
#[test]
fn tips_that_meet_part_whatever_the_sign_of_zero() {
    let narrowing = Draft::new(fmath::atan(0.2)).unwrap();
    for (name, r) in tips_at_the_origin() {
        for corner in [Corner::Extend, Corner::Tangent, Corner::Round] {
            let o = offset(&r, narrowing, corner);
            let e = o.first_event().unwrap_or_else(|| panic!("{name}"));
            assert_eq!(e.height, 0.0, "{name} {corner:?}");
            let EventKind::Apart { at, between } = e.kind else {
                panic!("{name} {corner:?}: {:?}", e.kind)
            };
            assert!(at.x == 0.0 && at.y == 0.0, "{name}: {at:?}");
            assert_ne!(between[0].in_loop, between[1].in_loop, "{name}");
        }
    }
}

/// A draft of slope 0, of either sign, moves nothing: tips that meet stay as they are, with no
/// event and both holes in every section.
#[test]
fn tips_that_meet_stay_under_a_draft_of_nothing() {
    for (name, r) in tips_at_the_origin() {
        for angle in [0.0, -0.0] {
            for corner in [Corner::Extend, Corner::Tangent, Corner::Round] {
                let o = offset(&r, Draft::new(angle).unwrap(), corner);
                assert!(o.first_event().is_none(), "{name} {corner:?} {angle:?}");
                let s = o.section(1.0).unwrap();
                assert_eq!(s.holes.len(), 2, "{name} {corner:?} {angle:?}");
                assert_eq!(s.outer.len(), 4, "{name} {corner:?} {angle:?}");
            }
        }
    }
}

/// A round of radius 2.5 about (7, 10) cut into a plate, in two arcs that turn by `turn` at their
/// joint (7, 7.5), the second one's centre moved for it.
fn round_in_two(turn: f64) -> Region {
    let [s, m, e] = [p(9.5, 10.0), p(7.0, 7.5), p(4.5, 10.0)];
    // The tangent at the joint and the chord on from it, 2.5 √2 long, are an eighth of a turn
    // apart at the first centre, and `turn` less with the second `out` along x and y from it.
    let eighth = core::f64::consts::FRAC_PI_4;
    let out = 1.25 * (1.0 / fmath::tan(eighth - turn) - 1.0);
    let mut outer = polygon(&[p(0.0, 0.0), p(20.0, 0.0), p(20.0, 20.0), p(9.5, 20.0), s]);
    outer.pop();
    outer.push(Segment::arc(p(7.0, 10.0), s, m, Sense::Reversed));
    outer.push(Segment::arc(
        p(7.0 + out, 10.0 + out),
        m,
        e,
        Sense::Reversed,
    ));
    let mut rest = polygon(&[e, p(4.5, 20.0), p(0.0, 20.0), p(0.0, 0.0)]);
    rest.pop();
    outer.extend(rest);
    region(outer, vec![])
}

/// Two arcs run on smoothly as long as their moved ends are within the resolution of each other
/// over the draft asked for, and part in a corner from there on: the same turn is smooth under a
/// low draft and a corner under a high one. A line and an arc keep the corner at any turn, whose
/// seam has a closed form.
#[test]
fn arcs_part_where_their_moved_ends_do() {
    let draft = draft(30.0);
    let kind = |turn: f64, moved: f64| {
        let o = offset_within(
            &round_in_two(turn),
            draft,
            Corner::Extend,
            moved / draft.slope(),
        );
        // the joint after the round's first arc
        o.plan()[0].pieces[4].end.unwrap().kind
    };
    for moved in [0.5, 2.0] {
        let zone = Resolution::DEFAULT.zone().mm();
        assert_eq!(kind(0.0, moved), Joint::Smooth);
        assert_eq!(kind(0.9 * zone / moved, moved), Joint::Smooth);
        assert_eq!(kind(1.1 * zone / moved, moved), Joint::Meet);
    }
}

/// The ends' own distance decides, `2 d sin(turn / 2)` after moving `d`: at a turn that is not
/// small under a short travel, and at a small one over a travel far longer than the loop.
#[test]
fn a_joint_is_smooth_by_the_distance_of_its_moved_ends() {
    let kind = |r: &Region, degrees: f64, moved: f64, piece: usize| {
        let draft = draft(degrees);
        let o = offset_within(r, draft, Corner::Extend, moved / draft.slope().abs());
        o.plan()[0].pieces[piece].end.unwrap().kind
    };
    for (turn, moved, want) in [
        (30.0_f64, 1.93e-5, Joint::Smooth),
        (30.0, 1.95e-5, Joint::Meet),
        (30.0, 2.01e-5, Joint::Meet),
        (20.0, 2.87e-5, Joint::Smooth),
        (20.0, 2.90e-5, Joint::Meet),
    ] {
        let r = round_in_two(turn.to_radians());
        assert_eq!(kind(&r, 0.5, moved, 4), want, "{turn} over {moved}");
    }
    // two quarters about centres 1e-6 apart both ways: the directions 1e-6 apart
    let round = |out: f64| {
        let (a, b, c) = (p(1.0, 0.0), p(0.0, 1.0), p(-1.0, 0.0));
        let sides = [p(-1.0, -1.0), p(1.0, -1.0)];
        region(
            vec![
                Segment::arc(p(0.0, 0.0), a, b, Sense::Forward),
                Segment::arc(p(out, -out), b, c, Sense::Forward),
                Segment::line(c, sides[0]),
                Segment::line(sides[0], sides[1]),
                Segment::line(sides[1], a),
            ],
            vec![],
        )
    };
    for (moved, want) in [
        (9.0, Joint::Smooth),
        (11.0, Joint::Meet),
        (100.0, Joint::Meet),
    ] {
        assert_eq!(kind(&round(1e-6), -30.0, moved, 0), want, "over {moved}");
    }
    assert_eq!(kind(&round(0.0), -30.0, 100.0, 0), Joint::Smooth);
    // a travel without an end
    for (out, want) in [(0.0, Joint::Smooth), (1e-6, Joint::Meet)] {
        let o = offset(&round(out), draft(-30.0), Corner::Extend);
        assert_eq!(o.plan()[0].pieces[0].end.unwrap().kind, want, "{out}");
    }
}

/// Half a round of 10 on a box, in two arcs about (0, 0): their outer ends `e` outside the circle,
/// the joint at the top `e` inside, so both have a radius of 10. The loop starts at its segment
/// `start`.
fn half_round(e: f64, start: usize) -> Vec<Segment> {
    let x = 10.0 + e;
    let (o, top) = (p(0.0, 0.0), p(0.0, 10.0 - e));
    let mut segs = vec![
        Segment::arc(o, p(x, 0.0), top, Sense::Forward),
        Segment::arc(o, top, p(-x, 0.0), Sense::Forward),
        Segment::line(p(-x, 0.0), p(-x, -10.0)),
        Segment::line(p(-x, -10.0), p(x, -10.0)),
        Segment::line(p(x, -10.0), p(x, 0.0)),
    ];
    segs.rotate_left(start);
    segs
}

/// `segs` walked the other way.
fn backwards(segs: &[Segment]) -> Vec<Segment> {
    segs.iter()
        .rev()
        .map(|s| match *s {
            Segment::Line { start, end } => Segment::line(end, start),
            Segment::Arc {
                centre, start, end, ..
            } => Segment::arc(centre, end, start, Sense::Reversed),
            ref other => panic!("{other:?}"),
        })
        .collect()
}

/// Past an event two arcs of one stored circle are one wall only where the joint between them is
/// within half the resolution of the wall that is kept, whose radius is that of the outer ends:
/// a half round whose hole reaches its foot, and a half round hole whose foot reaches the
/// plate's side. From every start of the loop, the joint at the top included.
#[test]
fn a_joint_inside_a_kept_wall_is_on_it() {
    let half = 0.5 * Resolution::DEFAULT.zone().mm();
    for e in [0.0, 2.4e-6, 2.6e-6, 4e-6, 4.9e-6] {
        for start in 0..5 {
            let hole = vec![Segment::circle(p(0.0, -7.0), 1.0, Sense::Reversed)];
            let solid = region(half_round(e, start), vec![hole]);
            let cut = region(
                rect(-20.0, -12.0, 20.0, 20.0),
                vec![backwards(&half_round(e, start))],
            );
            for (r, radius) in [(&solid, 9.0), (&cut, 11.0)] {
                let what = format!("{e} from {start}, to {radius}");
                let o = offset_within(r, draft(5.0), Corner::Extend, 16.0);
                let h = o.first_event().unwrap().height;
                assert!(close(h * draft(5.0).slope(), 1.0, 1e-6), "{what}: {h}");
                let joints = o.joints_at(h).unwrap();
                let top = joints
                    .iter()
                    .flatten()
                    .find(|q| near(**q, p(0.0, radius), 1e-4))
                    .unwrap();
                let above = past(&o).unwrap();
                let mut arcs = 0;
                for s in above.iter().flat_map(|a| {
                    let holes = a.region.holes().iter().flat_map(Loop::segments);
                    a.region.outer().segments().iter().chain(holes)
                }) {
                    let Segment::Arc {
                        centre, start, end, ..
                    } = *s
                    else {
                        continue;
                    };
                    let from = |q: Point2| fmath::hypot(q.x - centre.x, q.y - centre.y);
                    let kept = 0.5 * (from(start) + from(end));
                    if close(kept, radius, 1e-4) {
                        arcs += 1;
                        let off = (from(*top) - kept).abs();
                        assert!(off <= half + 1e-12, "{what}: {off}");
                    }
                }
                assert_eq!(arcs, if 2.0 * e <= half { 1 } else { 2 }, "{what}");
            }
        }
    }
}

/// A line that touches a round at the joint they share, drawn a hair to either side of touching:
/// the joint moves as the exact one does, `sqrt(4 r d)` along the line, whichever side it is.
#[test]
fn a_touch_out_by_a_hair_is_a_touch() {
    for out in [0.0, 1e-12, 5e-10, 1e-8, 1e-6] {
        for out in [out, -out] {
            // the plate left of a round of 4.75 about (7, 10) that touches its side x = 2.25
            let c = p(7.0 + out, 10.0);
            let (s, e) = (p(7.0, 5.25), p(2.25, 10.0));
            let r = region(
                vec![
                    Segment::line(p(2.25, 2.25), p(7.0, 2.25)),
                    Segment::line(p(7.0, 2.25), s),
                    Segment::arc(c, s, e, Sense::Reversed),
                    Segment::line(e, p(2.25, 2.25)),
                ],
                vec![],
            );
            let o = offset_within(&r, draft(30.0), Corner::Extend, 0.2);
            assert!(o.first_event().is_none(), "{out}: {:?}", o.first_event());
            for d in [0.0_f64, 1e-9, 1e-5, 0.01, 0.1] {
                let h = d / draft(30.0).slope();
                let got = o.joints_at(h).unwrap()[0][2];
                // on x = 2.25 + d and the circle of 4.75 + d
                let want = p(2.25 + d, 10.0 - (4.0 * 4.75 * d).sqrt());
                assert!(near(got, want, 1e-5), "{out}, {d}: {got:?} for {want:?}");
            }
        }
    }
}

/// A stop that is set is heard without a joint to pay for.
#[test]
fn a_disc_hears_the_stop() {
    let disc = Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward);
    let r = region(vec![disc], vec![]);
    let run = |stop: &Stop| {
        let mut none = Budget::new(0);
        offset_charged(&r, draft(3.0), Corner::Extend, 0.2, &mut none, stop).map(|_| ())
    };
    let stop = Stop::new();
    assert_eq!(run(&stop), Ok(()));
    stop.set();
    let stopped = PastError::Arrangement(RegionBooleanError::Stopped);
    assert_eq!(run(&stop), Err(stopped));
}

/// Two units a joint, each taken before the joint is read: the grant that is enough, one less,
/// and a stop.
#[test]
fn the_joints_are_paid_for() {
    for n in [12_u32, 48] {
        let at = |i: u32| {
            let t = 2.0 * PI * f64::from(i) / f64::from(n);
            p(10.0 * fmath::cos(t), 10.0 * fmath::sin(t))
        };
        let r = region(polygon(&(0..n).map(at).collect::<Vec<_>>()), vec![]);
        let run = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let o = offset_charged(&r, draft(5.0), Corner::Extend, 1.0, &mut budget, stop);
            (o.map(|_| ()), budget.used())
        };
        let all = 2 * u64::from(n);
        let go = Stop::new();
        assert_eq!(run(u64::MAX, &go), (Ok(()), all));
        assert_eq!(run(all, &go), (Ok(()), all));
        let short = run(all - 1, &go).0.unwrap_err();
        assert_eq!(short.kind(), ErrorKind::Exhausted);
        go.set();
        let stopped = PastError::Arrangement(RegionBooleanError::Stopped);
        assert_eq!(run(all, &go), (Err(stopped), 0));
    }
}
