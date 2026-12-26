// Written for solidcorex. Apache-2.0.
//! Tapered extrudes in which a side reaches the one across from it (solidcore #39182, issue
//! #38852): the section parts into pieces, a slot closes, or a web closes
//! along its whole length. Each volume is the integral of the section's area over the height,
//! the section written down apart from the kernel.

#![allow(clippy::unwrap_used, clippy::panic, clippy::cast_precision_loss)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_check::Scope;
use scx_make::Made;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Corner, Region, Segment};
use scx_taper::{Span, Taper, TaperError, TaperFaces, extrude};

/// The closed outline of lines through `points`, the side from point `i` to the next an arc about
/// `centre` for each `(i, centre, sense)` in `arcs`.
fn outline(points: &[[f64; 2]], arcs: &[(usize, [f64; 2], Sense)]) -> Region {
    let p = |[x, y]: [f64; 2]| Point2::new(x, y);
    let next = points.iter().cycle().skip(1);
    let sides = points.iter().zip(next).enumerate().map(|(i, (&a, &b))| {
        match arcs.iter().find(|(j, ..)| *j == i) {
            Some(&(_, c, sense)) => Segment::arc(p(c), p(a), p(b), sense),
            None => Segment::line(p(a), p(b)),
        }
    });
    Region::new(sides.collect(), vec![], Document::default().resolution()).unwrap()
}

/// `region` extruded by 10, drafted in by `angle` (radians; out where negative).
fn taper(region: &Region, angle: f64, corner: Corner) -> Result<Made<TaperFaces>, TaperError> {
    extrude(
        region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
        Taper::new(angle, corner),
        &mut PlainCx::new().cx(&Document::default()),
    )
}

/// The taper builds a body the full check finds nothing in, of the volume `want`: its faces.
fn built(what: &str, region: &Region, angle: f64, corner: Corner, want: f64, rel: f64) -> usize {
    let body = taper(region, angle, corner)
        .unwrap_or_else(|e| panic!("{what} {corner:?}: {e:?}, want {want}"))
        .body;
    let full = scx_check::check(
        &body,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap();
    let got = volume(
        &body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        full.list.is_empty() && (got - want).abs() <= rel * want,
        "{what} {corner:?}: {got}, want {want}: {:?}",
        full.list
    );
    body.faces().count()
}

/// Simpson's rule for `f` over `a` to `b` in `n` pairs of steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let step = (b - a) / f64::from(2 * n);
    let mut sum = f(a) + f(b);
    for i in 1..2 * n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(a + f64::from(i) * step);
    }
    sum * step / 3.0
}

/// The part of a disc of radius `r` on one side of its centre line, up to `h` from that line.
fn disc_strip(r: f64, h: f64) -> f64 {
    let h = h.min(r);
    h * (r * r - h * h).max(0.0).sqrt() + r * r * fmath::asin((h / r).min(1.0))
}

const EVERY: [Corner; 2] = [Corner::Tangent, Corner::Extend];

/// A 30 x 10 block with a half round of radius 6 cut into its long side, drafted in 20 degrees
/// over 10. The round grows to 6 + d while the far side comes in to 10 - d from its centre, so
/// they touch at d = 2 and the section falls into two pieces that both go on. It is the
/// rectangle (30 - 2d)(10 - 2d) less the disc between d and 10 - d from its centre line.
#[test]
fn a_round_growing_into_the_wall_across_splits_the_section() {
    let r = outline(
        &[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 10.0],
            [21.0, 10.0],
            [9.0, 10.0],
            [0.0, 10.0],
        ],
        &[(3, [15.0, 10.0], Sense::Reversed)],
    );
    let angle = 20.0_f64.to_radians();
    let t = fmath::tan(angle);
    let area = |d: f64| {
        let r = 6.0 + d;
        (30.0 - 2.0 * d) * (10.0 - 2.0 * d) - disc_strip(r, 10.0 - d) + disc_strip(r, d)
    };
    let want = (simpson(area, 0.0, 2.0, 2000) + simpson(area, 2.0, 10.0 * t, 20_000)) / t;
    for corner in EVERY {
        assert_eq!(built("round", &r, angle, corner, want, 1e-6), 9);
    }
}

/// A 30 x 20 block with a slot 4 wide and 12 deep, its lips rounded 2, drafted out 20 degrees. It
/// closes along its whole depth at d = 2, and from there on the two lips, circles of radius 2 + d
/// about centres 8 apart, leave a groove down to where they cross: the rectangle 8 by r less two
/// quarter discs while r is at most 4, then cut at the height sqrt(r^2 - 16).
#[test]
fn a_slot_that_closes_between_round_lips_leaves_their_groove() {
    let r = outline(
        &[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 20.0],
            [19.0, 20.0],
            [17.0, 18.0],
            [17.0, 8.0],
            [13.0, 8.0],
            [13.0, 18.0],
            [11.0, 20.0],
            [0.0, 20.0],
        ],
        &[
            (3, [19.0, 18.0], Sense::Forward),
            (7, [11.0, 18.0], Sense::Forward),
        ],
    );
    let angle = 20.0_f64.to_radians();
    let t = fmath::tan(angle);
    let block = |d: f64| (30.0 + 2.0 * d) * (20.0 + 2.0 * d);
    let open = |d: f64| {
        let r = 2.0 + d;
        block(d) - (8.0 * r - 2.0 * FRAC_PI_4 * r * r) - (4.0 - 2.0 * d) * (10.0 - d)
    };
    let groove = |d: f64| {
        let r = 2.0 + d;
        let under = 0.5 * (4.0 * (r * r - 16.0).max(0.0).sqrt() + r * r * fmath::asin(4.0 / r));
        2.0 * (4.0 * r - under)
    };
    let shut = simpson(|d| block(d) - groove(d), 2.0, 10.0 * t, 20_000);
    let want = (simpson(open, 0.0, 2.0, 1) + shut) / t;
    built("lips", &r, -angle, Corner::Extend, want, 1e-6);
}

/// A 60 x 40 plate with a slot 6 wide in its top that ends in a full round 4 above the bottom,
/// drafted in by 5 and by 8 over 10. The bottom touches the round at d = 2, where the plate falls
/// into two pieces, and passes the round's centre at d = 7.
#[test]
fn a_side_that_comes_past_the_centre_of_a_slots_round_end_still_splits_the_plate() {
    let r = outline(
        &[
            [0.0, 0.0],
            [60.0, 0.0],
            [60.0, 40.0],
            [28.0, 40.0],
            [28.0, 7.0],
            [22.0, 7.0],
            [22.0, 40.0],
            [0.0, 40.0],
        ],
        &[(4, [25.0, 7.0], Sense::Reversed)],
    );
    let section = |d: f64| {
        let (r, under) = (3.0 + d, 7.0 - d);
        let strip = 2.0 * r * (40.0 - d - d.max(7.0));
        (60.0 - 2.0 * d) * (40.0 - 2.0 * d) - disc_strip(r, under.max(0.0)) - strip
    };
    for lean in [5.0_f64, 8.0] {
        let mut parts = simpson(section, 0.0, 2.0, 1);
        parts += simpson(section, 2.0, lean.min(7.0), 20_000);
        if lean > 7.0 {
            parts += simpson(section, 7.0, lean, 1);
        }
        for corner in EVERY {
            let angle = fmath::atan2(lean, 10.0);
            let what = format!("plate by {lean}");
            built(&what, &r, angle, corner, 10.0 * parts / lean, 1e-6);
        }
    }
}

/// A block with a slot in its top and one in its bottom, a web 4 thick between their floors, every
/// inside corner rounded 1, drafted in 20 degrees over 10. The web closes along its whole length
/// at d = 2 and the section falls into two bars, each with the ridge the two slots' round corners,
/// of radius r = 1 + d about centres 6 apart, leave between them (solidcore refuses it there).
///
/// Up to d = 2 the section is the rectangle (30 - 2d)(24 - 2d) less two slots 10 + 2d by 10 with two
/// corners rounded r. From there on it is two bars 10 - 2d by 24 - 2d, and beside each a ridge of
/// 2 times the integral of r - sqrt(r^2 - h^2) over h from 0 to 3, less what r falls short of 3.
#[test]
fn a_web_closing_between_two_slots_leaves_two_bars() {
    let back = Sense::Reversed;
    let r = outline(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 9.0],
            [11.0, 10.0],
            [19.0, 10.0],
            [20.0, 9.0],
            [20.0, 0.0],
            [30.0, 0.0],
            [30.0, 24.0],
            [20.0, 24.0],
            [20.0, 15.0],
            [19.0, 14.0],
            [11.0, 14.0],
            [10.0, 15.0],
            [10.0, 24.0],
            [0.0, 24.0],
        ],
        &[
            (2, [11.0, 9.0], back),
            (4, [19.0, 9.0], back),
            (10, [19.0, 15.0], back),
            (12, [11.0, 15.0], back),
        ],
    );
    let angle = 20.0_f64.to_radians();
    let t = fmath::tan(angle);
    let web = |d: f64| {
        let r = 1.0 + d;
        let slot = (10.0 + 2.0 * d) * 10.0 - 2.0 * (1.0 - FRAC_PI_4) * r * r;
        (30.0 - 2.0 * d) * (24.0 - 2.0 * d) - 2.0 * slot
    };
    let bars = |d: f64| {
        let r = 1.0 + d;
        let ridge = 2.0 * (3.0 * r - 0.5 * disc_strip(r, 3.0));
        2.0 * ((10.0 - 2.0 * d) * (24.0 - 2.0 * d) + ridge)
    };
    let want = (simpson(web, 0.0, 2.0, 1) + simpson(bars, 2.0, 10.0 * t, 20_000)) / t;
    for corner in EVERY {
        built("web", &r, angle, corner, want, 1e-6);
    }
}

/// A star of five points, 30 to its tips and 12 to its inside corners, its corners given to six
/// decimals, drafted in 60 degrees to its middle. Every wall lies as far from the middle, `a`, so
/// the star only shrinks: a pyramid of height a / tan 60.
#[test]
fn a_star_drafted_to_its_middle_is_a_pyramid() {
    let six = |v: f64| (v * 1e6).round() / 1e6;
    let tenth = PI / 5.0;
    let mut points = Vec::new();
    for i in 0..10 {
        let r = if i % 2 == 0 { 30.0 } else { 12.0 };
        let turn = tenth * f64::from(i);
        points.push([six(r * fmath::cos(turn)), six(r * fmath::sin(turn))]);
    }
    let area = 5.0 * 30.0 * 12.0 * fmath::sin(tenth);
    let side = (30.0_f64 * 30.0 + 12.0 * 12.0 - 2.0 * 30.0 * 12.0 * fmath::cos(tenth)).sqrt();
    let angle = 60.0_f64.to_radians();
    let height = area / (5.0 * side) / fmath::tan(angle);
    let want = area * height / 3.0;
    let r = outline(&points, &[]);
    assert_eq!(built("star", &r, angle, Corner::Tangent, want, 1e-6), 11);
}
