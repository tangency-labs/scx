// Written for solidcorex. Apache-2.0.
//! Lofts in which a straight wall turns round between the sections: its width is a quadratic
//! through the sections' widths and dips below zero. The walls beside it pass through each other
//! where both leave it to one side, and stay clear of each other where they leave it to opposite
//! sides (PF7471, solidcore's `rounded_rectangle_loft_refuses_walls_crossing_between_sections`
//! and the two tests after it).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_curve::{Curve, Line};
use scx_make::MakeError;
use scx_make::PatchSide;
use scx_make::loft::{
    Leave, Loft, LoftError, LoftRefusal, LoftRules, Section, loft, loft_sheet, loft_uncapped,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// The plane at `x`, its own axes y and z.
fn across(x: f64) -> Frame {
    Frame::new(
        Point3::new(x, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap()
}

/// 136 wide from z -60 to `top`, the two upper corners rounded `r`.
fn rounded(x: f64, top: f64, r: f64) -> Section {
    let p = Point2::new;
    let arc = |y: f64, a: Point2, b: Point2| Segment::arc(p(y, top - r), a, b, Sense::Forward);
    let (a, b) = (68.0 - r, top - r);
    Section::new(
        across(x),
        vec![
            Segment::line(p(-68.0, -60.0), p(68.0, -60.0)),
            Segment::line(p(68.0, -60.0), p(68.0, b)),
            arc(a, p(68.0, b), p(a, top)),
            Segment::line(p(a, top), p(-a, top)),
            arc(-a, p(-a, top), p(-68.0, b)),
            Segment::line(p(-68.0, b), p(-68.0, -60.0)),
        ],
    )
}

fn outline(x: f64, corners: &[[f64; 2]]) -> Section {
    let p = |[a, b]: [f64; 2]| Point2::new(a, b);
    let next = corners.iter().cycle().skip(1);
    let sides = corners.iter().zip(next);
    Section::new(
        across(x),
        sides.map(|(&a, &b)| Segment::line(p(a), p(b))).collect(),
    )
}

fn slot(x: f64, width: f64, h: f64) -> Section {
    let right = 6.0 + width;
    outline(
        x,
        &[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [right, 10.0],
            [right, h],
            [6.0, h],
            [6.0, 10.0],
            [0.0, 10.0],
        ],
    )
}

fn made(sections: &[Section]) -> Result<Brep, MakeError> {
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut plain.cx(&doc),
    )
    .map(|m| m.body)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut all) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-10).unwrap();
    volume(b, to, &mut s, &mut all, &Stop::new()).unwrap().value
}

/// The body made, with nothing wrong found by the full check.
fn sound(sections: &[Section]) -> Brep {
    let body = made(sections).unwrap();
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    let found = check(&body, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    body
}

fn walls_cross(sections: &[Section]) {
    let e = made(sections).unwrap_err();
    let named = matches!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::WallsCross { .. }))
    );
    assert!(named, "{e:?}");
    assert!(e.to_string().contains("loft walls cross"), "{e}");
}

/// The reported loft: its top wall is 50, 2 and 2 wide, and the quadratic through those widths
/// goes below -9 between the last two, where the two rounded walls beside it cross.
#[test]
fn rounded_rectangles_whose_top_wall_turns_round_are_refused() {
    let loft = |r: [f64; 3]| {
        [
            rounded(70.0, 97.6, r[0]),
            rounded(120.0, 182.6, r[1]),
            rounded(200.0, 357.6, r[2]),
        ]
    };
    walls_cross(&loft([43.0, 67.0, 67.0]));
    walls_cross(&loft([43.0, 67.0, 60.0]));
    // One radius keeps the top 50 wide everywhere.
    sound(&loft([43.0; 3]));
}

/// `section` with each of its lines and arcs drawn in two.
fn in_halves(section: &Section) -> Section {
    let halves = |s: &Segment| {
        let mid = |a: Point2, b: Point2| Point2::ORIGIN + ((a - b) * 0.5 + (b - Point2::ORIGIN));
        match *s {
            Segment::Line { start, end } => {
                let m = mid(start, end);
                [Segment::line(start, m), Segment::line(m, end)]
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let way = (mid(start, end) - centre).normalized().unwrap();
                let m = centre + *way * start.distance(centre);
                let arc = |a, b| Segment::arc(centre, a, b, sense);
                [arc(start, m), arc(m, end)]
            }
            _ => panic!("{s:?}"),
        }
    };
    let all = section.segments.iter().flat_map(halves).collect();
    Section::new(section.frame, all)
}

/// Where a side is drawn in two the walls have no rail, but they cross all the same: refused in the
/// words of the loft of the whole sides, capped and alone (issue 1497).
#[test]
fn crossing_walls_drawn_in_halves_are_refused_as_the_whole_ones() {
    let doc = Document::default();
    let plain = Loft::new(LoftRules::as_saved().with_whole_curves(true));
    for whole in [
        [
            (70.0, 97.6, 43.0),
            (120.0, 182.6, 67.0),
            (200.0, 357.6, 67.0),
        ]
        .map(|(x, top, r)| rounded(x, top, r)),
        [(0.0, 8.0, 5.0), (30.0, 0.2, 3.0), (60.0, 0.2, 5.0)].map(|(x, w, h)| slot(x, w, h)),
    ] {
        let halves: [Section; 3] = [0, 1, 2].map(|k| in_halves(&whole[k]));
        let [a, b] = [&whole, &halves].map(|s| {
            let cx = &mut PlainCx::new();
            loft(s, &plain, &mut cx.cx(&doc)).unwrap_err().to_string()
        });
        assert_eq!(a, b);
        assert!(a.contains("loft walls cross"), "{a}");
        let alone = |s: &[Section]| {
            loft_uncapped(s, &plain, &mut PlainCx::new().cx(&doc))
                .unwrap_err()
                .to_string()
        };
        assert_eq!(alone(&whole), alone(&halves));
    }
}

/// A slot 8, 1 and 8 wide: its middle control width is -6, but it is nowhere narrower than 1. The
/// end sections are alike, so the middle one is at a half and every measure goes as
/// `s = 4 t (1 - t)`, whose mean is 2/3 and whose square's is 8/15. The slot takes
/// `(8 - 7 s) (5 + 2 s)` out of the 20 by 10 outline.
#[test]
fn a_slot_that_only_narrows_is_built() {
    let body = sound(&[
        slot(0.0, 8.0, 5.0),
        slot(30.0, 1.0, 3.0),
        slot(60.0, 8.0, 5.0),
    ]);
    let want = 60.0 * (200.0 - (40.0 - 19.0 * 2.0 / 3.0 - 14.0 * 8.0 / 15.0));
    let got = vol(&body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
}

/// The bottom of a slot, 8, 0.2 and 0.2 wide, turns round, and both the slot's walls stand on it.
#[test]
fn a_slot_whose_walls_pass_through_each_other_is_refused() {
    walls_cross(&[
        slot(0.0, 8.0, 5.0),
        slot(30.0, 0.2, 3.0),
        slot(60.0, 0.2, 5.0),
    ]);
    // A bottom that stays in one plane is that plane by the time the loft is made.
    walls_cross(&[
        slot(0.0, 8.0, 5.0),
        slot(30.0, 0.2, 5.0),
        slot(60.0, 0.2, 5.0),
    ]);
}

/// A bottom 8, 0.16 and 4 wide is turned round over less than a sixteenth of the loft.
#[test]
fn a_slot_that_is_turned_round_for_a_short_way_is_refused() {
    walls_cross(&[
        slot(0.0, 8.0, 5.0),
        slot(30.0, 0.16, 3.0),
        slot(60.0, 4.0, 5.0),
    ]);
}

/// The same slot as walls alone: without its caps, and curve by curve, where a flat bottom that
/// turns round was refused before under another name. The last chain
/// begins with the bottom, with a wall on one side of it only.
#[test]
fn walls_alone_that_cross_have_the_same_name() {
    let at = |h: [f64; 3]| {
        [
            slot(0.0, 8.0, h[0]),
            slot(30.0, 0.2, h[1]),
            slot(60.0, 0.2, h[2]),
        ]
    };
    let doc = Document::default();
    let crossed = |e: &MakeError| {
        matches!(
            e,
            MakeError::Loft(LoftError::Refused(LoftRefusal::WallsCross { .. }))
        )
    };
    for h in [[5.0, 3.0, 5.0], [5.0; 3]] {
        let e = loft_uncapped(
            &at(h),
            &Loft::new(LoftRules::as_saved()),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap_err();
        assert!(crossed(&e), "{e:?}");
    }
    let sheet = |from: usize, count: usize| {
        let sides = [(0.0, 8.0), (30.0, 0.2), (60.0, 0.2)].map(|(x, width)| {
            let right = 6.0 + width;
            let ring = [
                [x, right, 10.0],
                [x, right, 5.0],
                [x, 6.0, 5.0],
                [x, 6.0, 10.0],
                [x, 0.0, 10.0],
                [x, 0.0, 0.0],
                [x, 20.0, 0.0],
                [x, 20.0, 10.0],
            ]
            .map(Point3::from_array);
            let side = |i: usize| {
                let (a, b) = (ring[i % 8], ring[(i + 1) % 8]);
                let line = Curve::Line(Line::new(a, b - a).unwrap());
                PatchSide::new(line, Extent1d::new(0.0, 1.0).unwrap())
            };
            (from..from + count).map(side).collect::<Vec<_>>()
        });
        loft_sheet(
            &sides,
            2,
            [Leave::default(); 2],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap_err()
    };
    for (from, count) in [(0, 8), (0, 3), (1, 3)] {
        let e = sheet(from, count);
        assert!(crossed(&e), "{from} {count}: {e:?}");
        // Closed, the walls beside the bottom are proved to cross (PF7906). Of an open one only the
        // bottom itself is looked at.
        assert_eq!(e.to_string().contains("flat wall"), count < 8, "{e}");
    }
}

/// The slot's outline turned in its plane, so that its bottom is along no axis, and with the
/// bottom drawn as two lines. Its slices are then seen to cross themselves, and the walls are made
/// again; with the walls along the axes they lie on each other there, which is not seen, and the
/// crossing found after is refused (solidcore, pin ad0b97bd24, does both alike, and this volume).
#[test]
fn a_slot_turned_in_its_plane_or_with_its_bottom_in_two_is_made_again() {
    let turned = |x: f64, width: f64, h: f64, halves: bool| {
        let right = 6.0 + width;
        let mut at = vec![
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [right, 10.0],
            [right, h],
        ];
        if halves {
            at.push([6.0 + 0.5 * width, h]);
        }
        at.extend([[6.0, h], [6.0, 10.0], [0.0, 10.0]]);
        let (s, c) = (0.6, 0.8);
        for p in &mut at {
            *p = [c * p[0] - s * p[1], s * p[0] + c * p[1]];
        }
        outline(x, &at)
    };
    for halves in [false, true] {
        let got = vol(&sound(&[
            turned(0.0, 8.0, 5.0, halves),
            turned(30.0, 0.2, 3.0, halves),
            turned(60.0, 0.2, 5.0, halves),
        ]));
        let want = 11_282.828_571_429;
        assert!((got - want).abs() < 1e-8 * want, "{halves}: {got}");
    }
}

/// A step whose corner moves past the wall below it: the step's edge turns round, but the walls at
/// its ends leave it to opposite sides, so every slice is a plain step. `w` and `h` are the
/// quadratics through the three sections, and the volume is 60 times the mean of
/// `10 h + w (10 - h)`, the sections taken as evenly spaced: exact for the first, whose ends are
/// alike, and within 0.01 for the others (solidcore's figures and tolerance).
#[test]
fn a_step_whose_corner_passes_the_wall_below_it_is_built() {
    for (w, h, want, within) in [
        ([8.0, 12.0, 8.0], [5.0, 7.0, 5.0], 6104.0, 1e-5),
        ([8.0, 11.0, 14.0], [5.0, 6.0, 5.0], 6260.0, 0.01),
        ([12.0, 8.0, 12.0], [4.0, 5.0, 5.0], 5804.0, 0.01),
    ] {
        let at = |x: f64, (w, h): (f64, f64)| {
            let step = [
                [0.0, 0.0],
                [10.0, 0.0],
                [10.0, h],
                [w, h],
                [w, 10.0],
                [0.0, 10.0],
            ];
            outline(x, &step)
        };
        let sections: Vec<Section> = [0.0, 30.0, 60.0]
            .into_iter()
            .zip(w.into_iter().zip(h))
            .map(|(x, wh)| at(x, wh))
            .collect();
        let got = vol(&sound(&sections));
        assert!((got - want).abs() < within, "{w:?} {h:?}: {got} vs {want}");
    }
}

/// The refusal names the place and how wide the slot is where it is turned round (issue 1477): the
/// least of the quadratic through the three widths. The middle section's parameter is the mean over
/// the outline's corners, the first counted again as the last, of the first step's share of both.
#[test]
fn a_slot_says_where_and_how_far_it_is_turned_round() {
    for (widths, h) in [
        ([8.0, 0.2, 0.2], [5.0, 3.0, 5.0]),
        ([8.0, 0.2, 0.2], [5.0, 5.0, 5.0]),
        ([8.0, 0.5, 1.0], [5.0, 3.0, 5.0]),
    ] {
        let sections = [0, 1, 2].map(|k| slot(30.0 * k as f64, widths[k], h[k]));
        let corner = |k: usize, i: usize| {
            let p = sections[k].segments[i % 8].start();
            Point3::new(30.0 * k as f64, p.x, p.y)
        };
        let share = |i: usize| {
            let [d0, d1] = [0, 1].map(|k| corner(k, i).distance(corner(k + 1, i)));
            d0 / (d0 + d1)
        };
        let m = (0..9).map(share).sum::<f64>() / 9.0;
        let [a, b, c] = widths;
        let wide = |t: f64| {
            a * (t - m) * (t - 1.0) / m
                + b * t * (t - 1.0) / (m * (m - 1.0))
                + c * t * (t - m) / (1.0 - m)
        };
        let want = -(0..=100_000)
            .map(|i| wide(f64::from(i) * 1e-5))
            .fold(f64::INFINITY, f64::min);
        let e = made(&sections).unwrap_err();
        let text = e.to_string();
        let MakeError::Loft(LoftError::Refused(LoftRefusal::WallsCross { place, by, .. })) = e
        else {
            panic!("{e:?}");
        };
        assert!((by - want).abs() < 1e-2 * want, "{widths:?}: {by} {want}");
        // In the slot, where the width is 0: at its one side and its other.
        assert!((place.y - 6.0).abs() < 1.0, "{place:?}");
        assert!((0.0..=60.0).contains(&place.x), "{place:?}");
        assert!(text.contains(" mm near ("), "{text}");
    }
}

/// Walls are refused for a crossing deeper than the resolution only: the middle width at which a
/// slot 8 and 0.2 wide at its ends begins to be refused turns it round for hardly more than that.
#[test]
fn a_slot_turned_round_by_less_than_the_resolution_is_not_refused_for_it() {
    let of = |middle: f64| {
        let [a, b, c] = [
            slot(0.0, 8.0, 5.0),
            slot(30.0, middle, 3.0),
            slot(60.0, 0.2, 5.0),
        ];
        made(&[a, b, c])
    };
    let (mut refused, mut built) = (0.2, 4.0);
    assert!(of(built).is_ok());
    let mut last = of(refused).unwrap_err();
    for _ in 0..50 {
        let mid = 0.5 * (refused + built);
        match of(mid) {
            Ok(_) => built = mid,
            Err(e) => (refused, last) = (mid, e),
        }
    }
    let MakeError::Loft(LoftError::Refused(
        LoftRefusal::WallsCross { by, .. } | LoftRefusal::PassesThrough { by, .. },
    )) = last
    else {
        panic!("{last:?}");
    };
    assert!((1.0e-5..3.0e-5).contains(&by), "{by}");
}
