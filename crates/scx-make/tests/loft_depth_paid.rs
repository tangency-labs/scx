// Written for solidcorex. Apache-2.0.
//! The work of saying where the walls of a loft cross, and how deep, is paid for: with less than it
//! takes the loft ends as out of budget, never with another answer.
//!
//! **Truth.** The shapes are refused for what they are: a flat side that runs back over itself between
//! two level sections, by the 1 mm worked out in `loft_crossing_depth`, and three squares whose middle
//! is so small that the parabola through the three widths, 40, 1 and 36, goes below 0. The strip is
//! 10 x 5, one column of it a corner drawn twice.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_curve::Curve;
use scx_make::loft::{Leave, Leaves, Loft, LoftEnd, LoftRules, Section, loft, loft_sheet};
use scx_make::{MakeError, PatchSide};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;

fn level(z: f64, sides: Vec<Segment>) -> Section {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    Section::new(frame, sides)
}

/// The section at `z` whose lower side is a cubic to (10, `y`) that runs back over 1 mm of x.
fn curled(z: f64, y: f64) -> Section {
    // 2 e sqrt(1.5 e / (120 + 18 e)) = 1 for the control points at 10 + e and -e.
    let e = 3.080_859_460_4;
    let p = Point2::new;
    level(
        z,
        vec![
            Segment::Cubic {
                start: p(0.0, 0.0),
                c1: p(10.0 + e, 0.0),
                c2: p(-e, y),
                end: p(10.0, y),
            },
            Segment::line(p(10.0, y), p(30.0, y)),
            Segment::line(p(30.0, y), p(30.0, 30.0)),
            Segment::line(p(30.0, 30.0), p(0.0, 30.0)),
            Segment::line(p(0.0, 30.0), p(0.0, 0.0)),
        ],
    )
}

fn square(z: f64, width: f64) -> Section {
    let h = 0.5 * width;
    let corners = [[-h, -h], [h, -h], [h, h], [-h, h]].map(|[x, y]| Point2::new(x, y));
    let next = corners.iter().cycle().skip(1);
    let sides = corners.iter().zip(next).map(|(&a, &b)| Segment::line(a, b));
    level(z, sides.collect())
}

fn line(a: [f64; 3], b: [f64; 3]) -> PatchSide {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let curve = NurbsCurve::new(knots, vec![a, b], None).unwrap();
    PatchSide::new(
        Curve::Nurbs(Arc::new(curve)),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// What `made` says with a budget, as text, and the work it charged.
fn said(
    made: &dyn Fn(&mut PlainCx) -> Result<usize, MakeError>,
    limit: Option<u64>,
) -> (Result<usize, MakeError>, u64) {
    let mut plain = limit.map_or_else(PlainCx::new, PlainCx::with_budget);
    let got = made(&mut plain);
    (got, plain.charged())
}

/// With every grant `made` ends as out of budget or gives the answer it gives with the full one, and
/// more work never takes the answer away again. Gives the least grant that is enough.
#[track_caller]
fn paid(what: &str, made: &dyn Fn(&mut PlainCx) -> Result<usize, MakeError>) -> u64 {
    let (whole, charged) = said(made, None);
    if let Err(e) = &whole {
        assert_ne!(e.kind(), ErrorKind::Exhausted, "{what}: {e}");
    }
    let enough = |limit: u64| {
        let (got, _) = said(made, Some(limit));
        match &got {
            Err(e) if e.kind() == ErrorKind::Exhausted => false,
            _ => {
                assert_eq!(got, whole, "{what}: with {limit}");
                true
            }
        }
    };
    assert!(enough(charged), "{what}: {charged} charged is not enough");
    let (mut short, mut least) = (0, charged);
    assert!(!enough(short), "{what}: nothing is charged");
    while least - short > 1 {
        let mid = u64::midpoint(short, least);
        if enough(mid) {
            least = mid;
        } else {
            short = mid;
        }
    }
    for part in 0..32 {
        assert!(!enough(least * part / 32), "{what}: {part} parts of 32");
    }
    least
}

#[test]
fn the_place_and_the_depth_of_a_fold_are_paid_for() {
    let doc = Document::default();
    let run = |sections: &[Section], cx: &mut PlainCx| {
        loft(
            sections,
            &Loft::new(LoftRules::as_saved()),
            &mut cx.cx(&doc),
        )
        .map(|m| m.body.faces().count())
    };
    let folded = [curled(0.0, -3.0), curled(10.0, 6.0)];
    let (got, _) = said(&|cx| run(&folded, cx), None);
    let text = got.unwrap_err().to_string();
    assert!(text.contains("fold through themselves"), "{text}");
    // The 5 sides are walls of their own, sampled at 33 places each, two curves a place. The halving
    // towards the fold's two ends and the reading of its depth come on top of that.
    let least = paid("a fold", &|cx| run(&folded, cx));
    assert!(least > 5 * 2 * 33 + 2 * 2 * 40, "{least}");
    // A loft that does not fold pays for its samples.
    let plain = [square(0.0, 20.0), square(10.0, 14.0)];
    assert!(paid("two squares", &|cx| run(&plain, cx)) >= 2 * 33 * 4);
}

#[test]
fn the_depth_of_a_wall_through_its_centre_is_paid_for() {
    let doc = Document::default();
    // As a sheet: a solid's walls would be made again.
    let ring = |z: f64, width: f64| {
        let h = 0.5 * width;
        let p = [[-h, -h, z], [h, -h, z], [h, h, z], [-h, h, z]];
        let next = p.iter().cycle().skip(1);
        p.iter()
            .zip(next)
            .map(|(&a, &b)| line(a, b))
            .collect::<Vec<_>>()
    };
    let waist = [ring(0.0, 40.0), ring(8.0, 1.0), ring(40.0, 36.0)];
    let run = |cx: &mut PlainCx| {
        loft_sheet(&waist, 3, Leaves::default(), &mut cx.cx(&doc)).map(|m| m.body.faces().count())
    };
    let text = said(&run, None).0.unwrap_err().to_string();
    assert!(text.contains("through its own centre"), "{text}");
    // 64 places round the first section, two points each, and the places across.
    assert!(paid("a waist", &run) > 2 * 64);
}

#[test]
fn a_column_of_no_width_is_looked_for_within_the_budget() {
    let doc = Document::default();
    let strip = |y: f64| {
        let corner = [5.0, y, 0.0];
        vec![
            line([0.0, y, 0.0], corner),
            line(corner, corner),
            line(corner, [10.0, y, 0.0]),
        ]
    };
    let sections = [strip(0.0), strip(5.0)];
    let run = |cx: &mut PlainCx| {
        loft_sheet(&sections, 1, Leaves::default(), &mut cx.cx(&doc))
            .map(|m| m.body.faces().count())
    };
    assert!(said(&run, None).0.is_ok());
    // Each curve's ends, but only the first section's of a column that has a width there, and the
    // two points of each form of the corner.
    assert!(paid("a strip", &run) > 1 + 2 * (1 + 2));
}

/// The wall between level sections is read, one spaced otherwise is read beside it, and it is made
/// again, all from the one grant: a short one never gives the other wall, or none of the warning.
#[test]
fn a_wall_read_and_made_again_is_paid_for() {
    let doc = Document::default();
    let circle =
        |[r, z]: [f64; 2]| level(z, vec![Segment::circle(Point2::ORIGIN, r, Sense::Forward)]);
    let by = |sections: &[Section], rules: LoftRules, cx: &mut PlainCx| {
        let made = loft(sections, &Loft::new(rules), &mut cx.cx(&doc))?;
        // (which wall it is shows in its rows across; and whether it is warned of)
        let rows = made.body.faces().filter_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some(n.points().ncols()),
            _ => None,
        });
        Ok(rows.sum::<usize>() * 10 + made.faces.warnings.len())
    };
    let run = |sections: &[Section], cx: &mut PlainCx| by(sections, LoftRules::as_saved(), cx);
    let new = |sections: &[Section], cx: &mut PlainCx| by(sections, LoftRules::for_new_loft(), cx);
    // Made again; kept, and warned of; refused for its rim.
    let squares = [square(0.0, 40.0), square(2.0, 10.0), square(40.0, 36.0)];
    let kept = [[20.0, 0.0], [18.0, 9.5], [10.0, 10.0]].map(circle);
    let tight = [[21.0, 0.0], [104.0, 9.5], [21.0, 10.0]].map(circle);
    let plain = [[20.0, 0.0], [18.0, 5.0], [20.0, 10.0]].map(circle);
    // A grid of 25 rows and at least 96 columns, its points gone over several times.
    let least = paid("read once", &|cx| run(&plain, cx));
    assert!(least > 25 * 96 / 64, "{least}");
    // And one of 97 rows and four times the columns.
    let again = paid("made again", &|cx| run(&squares, cx));
    assert!(again > least, "{again} {least}");
    let both = paid("kept", &|cx| run(&kept, cx));
    assert!(both > least + 97 * 96 / 64, "{both} {least}");
    let refused = paid("refused", &|cx| run(&tight, cx));
    assert!(refused > least + 97 * 96 / 64, "{refused} {least}");
    // Spaced by points on the curves: those are paid for on top, 17 places on each of three circles,
    // and where that wall is seen wrong it is made again from the same grant.
    let curves = paid("spaced on the curves", &|cx| new(&plain, cx));
    assert!(curves > least, "{curves} {least}");
    let again = paid("spaced on the curves and made again", &|cx| new(&kept, cx));
    assert!(again > curves, "{again} {curves}");
    // Its end turned after that, and proved to rise still.
    let far = [[10.0, 0.0], [14.0, 152.0], [20.0, 160.0]].map(circle);
    let leave = LoftEnd::Leave(Leave {
        angle: 0.1,
        strength: 1.0,
    });
    let turned = |cx: &mut PlainCx| {
        let how = Loft::new(LoftRules::for_new_loft()).with_ends(leave, LoftEnd::Free);
        loft(&far, &how, &mut cx.cx(&doc)).map(|m| m.body.faces().count())
    };
    let free = paid("free and made again", &|cx| new(&far, cx));
    let turned = paid("made again and turned", &turned);
    assert!(turned > free, "{turned} {free}");
}

/// Reading a section by its whole curves is paid for: the parts put together, the faces cut where
/// they meet, and how far the two walls of circles that leave the slab reach.
#[test]
fn sections_read_by_their_curves_are_paid_for() {
    let doc = Document::default();
    // the circle of radius r at height z, in n equal arcs from `from` radians
    let cut = |r: f64, z: f64, from: f64, n: u32| {
        let at = |k: u32| {
            let (s, c) = fmath::sin_cos(from + f64::from(k % n) * TAU / f64::from(n));
            Point2::new(r * c, r * s)
        };
        let arc = |k| Segment::arc(Point2::ORIGIN, at(k), at(k + 1), Sense::Forward);
        level(z, (0..n).map(arc).collect())
    };
    let by = |sections: &[Section], rules: LoftRules, cx: &mut PlainCx| {
        let made = loft(sections, &Loft::new(rules), &mut cx.cx(&doc))?;
        Ok(made.faces.walls.len())
    };
    let new = LoftRules::for_new_loft();
    let three = |n| {
        [
            cut(20.0, 0.0, 0.7, n),
            cut(40.0, 1.0, 0.7, n),
            cut(41.0, 2.0, 0.7, n),
        ]
    };
    let least = [3, 12, 48].map(|n| {
        let sections = three(n);
        let least = paid("circles in parts", &|cx| by(&sections, new, cx));
        let drawn = by(&sections, new, &mut PlainCx::new()).unwrap();
        assert_eq!(drawn, n as usize);
        least
    });
    // 36 parts more, each on three sections, are more work than 9.
    let [few, some, many] = least;
    assert!(few < some && some - few < many - some, "{least:?}");
}

/// A stop set before the loft is one, whatever it reads of its sections.
#[test]
fn a_stop_is_a_stop_where_sections_are_read_by_their_curves() {
    let doc = Document::default();
    let circle =
        |r: f64, z: f64| level(z, vec![Segment::circle(Point2::ORIGIN, r, Sense::Forward)]);
    let sections = [circle(20.0, 0.0), circle(40.0, 1.0), circle(41.0, 2.0)];
    let mut cx = PlainCx::new();
    let cx = cx.cx(&doc);
    cx.stop.set();
    let mut cx = cx;
    let got = loft(&sections, &Loft::new(LoftRules::for_new_loft()), &mut cx);
    assert_eq!(got.unwrap_err().kind(), ErrorKind::Cancelled);
}

/// A loft with conditioned ends spaced by its curves pays for its points on them and for its edges read
/// for too sharp a turn, whether it is built or refused for one.
#[test]
fn conditioned_ends_spaced_by_the_curves_are_paid_for() {
    let doc = Document::default();
    let circle =
        |[r, z]: [f64; 2]| level(z, vec![Segment::circle(Point2::ORIGIN, r, Sense::Forward)]);
    let by = |sections: &[Section], start: LoftEnd, rules: LoftRules, cx: &mut PlainCx| {
        let how = Loft::new(rules).with_ends(start, LoftEnd::Free);
        Ok(loft(sections, &how, &mut cx.cx(&doc))?.faces.walls.len())
    };
    let strong = LoftEnd::Leave(Leave {
        angle: 0.0,
        strength: 1.2,
    });
    let square = LoftEnd::Square {
        weight: 2.5,
        order: 1,
    };
    let (new, saved) = (LoftRules::for_new_loft(), LoftRules::as_saved());
    let plain = [[20.0, 0.0], [10.0, 5.0], [20.0, 40.0]].map(circle);
    let out = [[5.0, 0.0], [20.0, 2.0], [8.0, 40.0]].map(circle);
    let least = paid("by control points", &|cx| by(&plain, strong, saved, cx));
    let held = paid("by the curves", &|cx| by(&plain, strong, new, cx));
    // (two spans of 64 places at 16 visits, 64 visits a unit)
    assert!(held > least + 16, "{held} {least}");
    let refused = paid("too sharp", &|cx| by(&out, square, new, cx));
    assert!(refused > 0, "{refused}");
    // one made again by the heights, its first wall found out by the walls' crossing, and by its way back
    // through the first circle
    for (weight, circles) in [
        (1.0, [[20.0, 0.0], [6.0, 144.0], [18.0, 160.0]]),
        (2.5, [[20.0, 0.0], [12.0, 10.0], [20.0, 40.0]]),
    ] {
        let (sections, order) = (circles.map(circle), 1);
        let end = LoftEnd::Square { weight, order };
        let again = paid("made again", &|cx| by(&sections, end, new, cx));
        assert!(again > held, "{again} {held}");
    }
    let mut cx = PlainCx::new();
    let cx = &mut cx.cx(&doc);
    cx.stop.set();
    let how = Loft::new(new).with_ends(strong, LoftEnd::Free);
    let stopped = loft(&plain, &how, cx).unwrap_err();
    assert_eq!(stopped.kind(), ErrorKind::Cancelled);
}
