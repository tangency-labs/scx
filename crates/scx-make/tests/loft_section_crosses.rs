// Written for solidcorex. Apache-2.0.
//! A loft of a section that crosses itself is refused by the section and the two segments
//! ([`LoftRefusal::SectionCrosses`], PF6707), whatever its ends, wherever the section stands and
//! in whatever form its sides are written; the sections just short of crossing build. The pin
//! does not look (`bug:loft-section-crosses-itself`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Outcome, PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document};
use scx_make::loft::{
    Leave, Loft, LoftEnd, LoftError, LoftRefusal, LoftRules, Section, loft, loft_piecewise,
    loft_to_point,
};
use scx_make::{Made, MakeError};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn at(z: f64, segments: Vec<Segment>) -> Section {
    let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 0.0, z), up, x).unwrap();
    Section::new(frame, segments)
}

fn circle(z: f64) -> Section {
    at(z, vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)])
}

fn lines(z: f64, c: [(f64, f64); 4]) -> Section {
    let side = |i: usize| {
        let (a, b) = (c[i], c[(i + 1) % 4]);
        Segment::line(p(a.0, a.1), p(b.0, b.1))
    };
    at(z, (0..4).map(side).collect())
}

/// How a side of [`concave`] is written.
#[derive(Debug, Clone, Copy)]
enum Form {
    Arc,
    /// The same arc as a rational quadratic.
    Conic,
    /// The cubic with the arc's ends, end tangents and middle.
    Cubic,
}

const FORMS: [Form; 3] = [Form::Arc, Form::Conic, Form::Cubic];

/// The 20 x 20 square in z = `z` whose sides sag in by `sag` at their middles, each leaving its
/// corner at `2 atan(sag / 10)`: neighbours cross exactly where that is past 45 degrees,
/// `sag > 10 (sqrt 2 - 1) = 4.142136`.
fn concave(z: f64, sag: f64, form: Form) -> Section {
    let r = (100.0 + sag * sag) / (2.0 * sag);
    let half = 2.0 * fmath::atan(sag / 10.0);
    let rise = 4.0 * sag / 3.0;
    let run = rise / fmath::tan(half);
    let turn = |k: usize, x: f64, y: f64| match k {
        0 => p(x, y),
        1 => p(-y, x),
        2 => p(-x, -y),
        _ => p(y, -x),
    };
    let side = |k: usize| {
        let (a, b) = (turn(k, -10.0, -10.0), turn(k, 10.0, -10.0));
        match form {
            Form::Arc => Segment::arc(turn(k, 0.0, -10.0 + sag - r), a, b, Sense::Reversed),
            Form::Conic => {
                let apex = turn(k, 0.0, -10.0 + 10.0 * fmath::tan(half));
                Segment::conic(a, apex, b, fmath::cos(half)).unwrap()
            }
            Form::Cubic => Segment::cubic(
                a,
                turn(k, -10.0 + run, -10.0 + rise),
                turn(k, 10.0 - run, -10.0 + rise),
                b,
            ),
        }
    };
    at(z, (0..4).map(side).collect())
}

fn leaving() -> Loft {
    let leave = |degrees: f64| {
        LoftEnd::Leave(Leave {
            angle: degrees.to_radians(),
            strength: 1.0,
        })
    };
    Loft::new(LoftRules::as_saved()).with_ends(leave(15.0), leave(30.0))
}

fn made(sections: &[Section], how: &Loft) -> Result<Brep, MakeError> {
    let doc = Document::default();
    loft(sections, how, &mut PlainCx::new().cx(&doc)).map(|m| m.body)
}

fn assert_crosses<T>(got: Result<T, MakeError>, section: usize, segments: [usize; 2], what: &str) {
    match got {
        Err(MakeError::Loft(LoftError::Refused(why))) => assert_eq!(
            why,
            LoftRefusal::SectionCrosses { section, segments },
            "{what}"
        ),
        Err(other) => panic!("{what}: {other:?}"),
        Ok(_) => panic!("{what}: built"),
    }
}

fn full(b: &Brep) -> scx_check::Findings {
    let doc = Document::default();
    scx_check::check(b, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap()
}

fn assert_clean(b: &Brep, what: &str) {
    let found = full(b);
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
}

/// PF6707's case, both sides of the sag where the sides begin to cross, in each form. Before,
/// the free loft at 4.1422 and 4.143 was a body whose fins Full finds out of order at the
/// corners, and the one at 4.2 crossed itself.
#[test]
fn a_square_whose_sides_cross_at_its_corners_is_refused_in_every_form() {
    for form in FORMS {
        let short = made(
            &[concave(0.0, 4.1, form), circle(20.0)],
            &Loft::new(LoftRules::as_saved()),
        )
        .unwrap();
        assert_clean(&short, &format!("{form:?}, sag 4.1"));
        // The corner is 0.008 degrees wide: Full finds nothing, and cannot decide the pairs of
        // faces that meet along it.
        let near = made(
            &[concave(0.0, 4.142, form), circle(20.0)],
            &Loft::new(LoftRules::as_saved()),
        )
        .unwrap();
        let found = full(&near);
        assert!(found.list.is_empty(), "{form:?}: {:?}", found.list);
        for sag in [4.1422, 4.143, 4.2, 5.0] {
            let what = format!("{form:?}, sag {sag}");
            for how in [Loft::new(LoftRules::as_saved()), leaving()] {
                let first = made(&[concave(0.0, sag, form), circle(20.0)], &how);
                assert_crosses(first, 0, [0, 1], &what);
                let last = made(&[circle(0.0), concave(20.0, sag, form)], &how);
                assert_crosses(last, 1, [0, 1], &what);
            }
        }
    }
}

/// Four corners out of order: the second side and the fourth cross, at (0, 10/3).
#[test]
fn a_bow_of_lines_is_refused_by_every_loft_through_it() {
    let bow = [(-10.0, -10.0), (10.0, -10.0), (-5.0, 10.0), (5.0, 10.0)];
    let square = [(-10.0, -10.0), (10.0, -10.0), (10.0, 10.0), (-10.0, 10.0)];
    let doc = Document::default();
    let through = [lines(0.0, square), lines(20.0, bow)];
    assert_crosses(
        made(&through, &Loft::new(LoftRules::as_saved())),
        1,
        [1, 3],
        "square to bow",
    );
    let twice = [lines(0.0, bow), lines(20.0, bow)];
    assert_crosses(
        made(&twice, &Loft::new(LoftRules::as_saved())),
        0,
        [1, 3],
        "bow to bow",
    );
    let pieces: Result<Made<_>, _> = loft_piecewise(
        &through,
        LoftRules::as_saved(),
        &mut PlainCx::new().cx(&doc),
    );
    assert_crosses(pieces, 1, [1, 3], "piecewise");
    let apex = Point3::new(0.0, 0.0, 20.0);
    let mut plain = PlainCx::new();
    let point = loft_to_point(&[lines(0.0, bow)], apex, LoftEnd::Free, &mut plain.cx(&doc));
    assert_crosses(point, 0, [1, 3], "to a point");
    let plain = made(
        &[lines(0.0, square), lines(20.0, square)],
        &Loft::new(LoftRules::as_saved()),
    )
    .unwrap();
    assert_clean(&plain, "square to square");
}

/// The gap between three circles of radius 10 that touch, on z = `z`: its corners are cusps, a
/// legal profile. Every coordinate is rounded to `digits` decimals.
fn gap(z: f64, form: Form, digits: i32) -> Section {
    let k = fmath::powi(10.0, digits);
    let at_digits = |q: Point2| p((q.x * k).round() / k, (q.y * k).round() / k);
    let centre = |i: usize| {
        let t = core::f64::consts::TAU / 3.0 * (i % 3) as f64 + 0.1;
        let r = 20.0 / 3.0_f64.sqrt();
        p(r * fmath::cos(t), r * fmath::sin(t))
    };
    let mid = |a: Point2, b: Point2| at_digits(a + (b - a) * 0.5);
    let side = |i: usize| {
        let c = centre(i);
        let (a, b) = (mid(c, centre(i + 2)), mid(c, centre(i + 1)));
        match form {
            Form::Conic => Segment::conic(a, p(0.0, 0.0), b, 3.0_f64.sqrt() / 2.0).unwrap(),
            _ => Segment::arc(at_digits(c), a, b, Sense::Reversed),
        }
    };
    at(z, (0..3).map(side).collect())
}

/// A section with cusps lofts, exact or drawn to a few digits, where its sides may stand for
/// circles that cross by as much. The prism over the gap holds
/// `20 (sqrt 3 - pi / 2) 100 = 322.508967`, and rounding by `d` moves its walls by at most `2 d`
/// over their length 31.4 and height 20.
#[test]
fn a_section_with_cusps_builds_however_it_is_rounded() {
    let truth = 2000.0 * (3.0_f64.sqrt() - core::f64::consts::FRAC_PI_2);
    for form in [Form::Arc, Form::Conic] {
        for digits in [14, 11, 9, 7, 6] {
            let what = format!("{form:?} to {digits} digits");
            let sections = [gap(0.0, form, digits), gap(20.0, form, digits)];
            let body = made(&sections, &Loft::new(LoftRules::as_saved()))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let accuracy = RelAccuracy::new(1e-10).unwrap();
            let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
            let got = volume(&body, accuracy, &mut scratch, &mut budget, &Stop::new());
            let got = got.unwrap().value;
            let within = 1e-6 + 2.0 * fmath::powi(10.0, -digits) * 31.5 * 20.0;
            assert!(
                (got - truth).abs() <= within,
                "{what}: {got} against {truth}"
            );
        }
    }
}

/// Lines of no length are left out of the match; a refusal still names the segments as given.
#[test]
fn a_refusal_counts_the_segments_left_out() {
    let point = |x: f64, y: f64| Segment::line(p(x, y), p(x, y));
    let bow = lines(
        0.0,
        [(-10.0, -10.0), (10.0, -10.0), (-5.0, 10.0), (5.0, 10.0)],
    );
    let mut drawn = bow.segments;
    drawn.insert(0, point(-10.0, -10.0));
    let up = at(20.0, drawn.clone());
    let got = made(&[circle(0.0), up], &Loft::new(LoftRules::as_saved()));
    assert_crosses(got, 1, [2, 4], "a point first");
    drawn.insert(3, point(-5.0, 10.0));
    let got = made(
        &[at(0.0, drawn), circle(20.0)],
        &Loft::new(LoftRules::as_saved()),
    );
    assert_crosses(got, 0, [2, 5], "a point between too");
}

/// An arc 2e-6 long closed over the ray it starts on is no crossing, and shorter than the
/// resolution it is no side either (issue 1477): it is left out, both ways round, as with the gap
/// the other way, and the block over the other sides is built. (It was refused for the edge that
/// short.) The section's area is the shoelace sum over the other sides, 4 to within the 7e-6 its
/// first corner is off.
#[test]
fn a_short_arc_closed_past_its_start_is_left_out() {
    for next in [-2e-6, 2e-6] {
        let c = [
            p(1.000_006, next),
            p(2.0, -0.1),
            p(2.0, -2.0),
            p(0.25, -2.0),
            p(0.25, 0.0),
            p(1.0, 0.0),
        ];
        let arc = Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(1.0, 2e-6), Sense::Forward);
        let sides = c.windows(2).map(|w| Segment::line(w[0], w[1]));
        let drawn: Vec<Segment> = [arc].into_iter().chain(sides).collect();
        let back: Vec<Segment> = drawn.iter().rev().map(Segment::reversed).collect();
        let twice: f64 = (0..5)
            .map(|i| (c[i], c[(i + 1) % 5]))
            .map(|(a, b)| a.x * b.y - a.y * b.x)
            .sum();
        for drawn in [drawn, back] {
            let body = made(
                &[at(0.0, drawn.clone()), at(20.0, drawn)],
                &Loft::new(LoftRules::as_saved()),
            )
            .unwrap();
            assert_eq!(body.faces().count(), 7, "{next}");
            let accuracy = RelAccuracy::new(1e-9).unwrap();
            let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
            let got = volume(&body, accuracy, &mut scratch, &mut budget, &Stop::new());
            let v = got.unwrap().value;
            let want = 20.0 * 0.5 * twice.abs();
            assert!((v - want).abs() < 2e-4, "{next}: {v} {want}");
        }
    }
}

fn may_cross(sections: &[Section]) -> Vec<(usize, [usize; 2])> {
    let doc = Document::default();
    let made = loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let named = |w: &scx_brep::op::Warning| match w.kind {
        WarningKind::SectionMayCross { section, segments } => Some((section, segments)),
        _ => None,
    };
    made.warnings().iter().filter_map(named).collect()
}

/// A cusp between arcs of radius 1000, its far end drawn 1e-6 off, may cross as the numbers have
/// it: the loft is built and says so, by the section and the segments as given. The same cusp
/// drawn exactly, and a corner that touches a side, say nothing.
#[test]
fn a_section_that_may_cross_is_built_with_a_warning() {
    let r = 1000.0;
    let y = r - f64::sqrt(r * r - 100.0);
    let cusp = |z: f64, d: f64, dot: bool| {
        let (o, up, down) = (p(0.0, 0.0), p(10.0, y + d), p(10.0, -y));
        let mut sides = vec![
            Segment::arc(p(0.0, r), up, o, Sense::Reversed),
            Segment::arc(p(0.0, -r), o, down, Sense::Reversed),
            Segment::line(down, up),
        ];
        if dot {
            sides.insert(1, Segment::line(o, o));
        }
        at(z, sides)
    };
    // One sign tilts the sides apart, the other across each other.
    let warned = |d: f64, dot: bool| may_cross(&[cusp(0.0, 0.0, false), cusp(20.0, d, dot)]);
    let [plus, minus] = [1e-6, -1e-6].map(|d| warned(d, false));
    let both: Vec<_> = plus.iter().chain(&minus).copied().collect();
    assert_eq!(both, [(1, [0, 1])], "{plus:?} {minus:?}");
    let d = if plus.is_empty() { -1e-6 } else { 1e-6 };
    assert_eq!(warned(d, true), [(1, [0, 2])]);
    assert_eq!(warned(0.0, false), []);
}

/// The sections the search of which did not finish, and the pairs.
fn not_checked(warnings: &[scx_brep::op::Warning]) -> Vec<(usize, [usize; 2])> {
    let named = |w: &scx_brep::op::Warning| match w.kind {
        WarningKind::SectionNotChecked { section, segments } => Some((section, segments)),
        _ => None,
    };
    warnings.iter().filter_map(named).collect()
}

/// Checks what the loft from a circle to `sides`, and the one from `sides` to a point, say was
/// not checked: the pair `want`, or nothing.
fn assert_not_checked(sides: &[Segment], want: Option<[usize; 2]>, what: &str) {
    let doc = Document::default();
    let sections = [circle(0.0), at(20.0, sides.to_vec())];
    let made = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let named: Vec<_> = want.iter().map(|&pair| (1, pair)).collect();
    assert_eq!(not_checked(&made.warnings()), named, "{what}");
    assert_eq!(may_cross(&sections), [], "{what}");
    let up = [at(0.0, sides.to_vec())];
    let apex = Point3::new(10.0, 3.0, 20.0);
    let made = loft_to_point(&up, apex, LoftEnd::Free, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{what} to a point: {e:?}"));
    let named: Vec<_> = want.iter().map(|&pair| (0, pair)).collect();
    assert_eq!(not_checked(&made.warnings()), named, "{what} to a point");
}

/// `sides` with a point drawn before them.
fn dotted(sides: &[Segment]) -> Vec<Segment> {
    let start = sides[0].start();
    let mut dotted = vec![Segment::line(start, start)];
    dotted.extend_from_slice(sides);
    dotted
}

/// Two cubics that touch at their middles, `y = -(x - 10)^2 / 100` and its mirror, are a double
/// meet no arithmetic with rounding settles, and no place where they cross is found: the loft
/// says which pair was not checked, as given, a point before them counted. 1e-7 apart they are
/// proved apart, and nothing is said.
#[test]
fn a_section_that_could_not_be_checked_is_built_with_a_warning_of_its_own() {
    let waist = |off: f64| {
        let side = |from: f64, to: f64, end: f64, middle: f64| Segment::Cubic {
            start: p(from, end),
            c1: p(from + (to - from) / 3.0, middle),
            c2: p(to - (to - from) / 3.0, middle),
            end: p(to, end),
        };
        let (low, high) = (-1.0, 1.0 + off);
        vec![
            side(0.0, 20.0, low, low + 4.0 / 3.0),
            Segment::line(p(20.0, low), p(20.0, high)),
            side(20.0, 0.0, high, high - 4.0 / 3.0),
            Segment::line(p(0.0, high), p(0.0, low)),
        ]
    };
    assert_not_checked(&waist(0.0), Some([0, 2]), "touching");
    assert_not_checked(
        &dotted(&waist(0.0)),
        Some([1, 3]),
        "touching, a point first",
    );
    assert_not_checked(&dotted(&waist(1e-7)), None, "apart");
}

/// A notch whose tip is on the side below it, or 1e-7 over it. Written as lines it is proved to
/// touch or to stop short, and nothing is said; as conics with their apexes on their chords the
/// two are a pair no search takes, and that is.
#[test]
fn a_proved_touch_is_not_said_to_be_unchecked() {
    for off in [0.0, 1e-7] {
        let notch = |conics: bool| -> Vec<Segment> {
            let c = [
                (0.0, 0.0),
                (20.0, 0.0),
                (20.0, 10.0),
                (10.0, off),
                (0.0, 10.0),
            ];
            let side = |i: usize| {
                let (a, b) = (c[i], c[(i + 1) % 5]);
                let (start, end) = (p(a.0, a.1), p(b.0, b.1));
                if conics && matches!(i, 0 | 2) {
                    // `Segment::conic` would make it a line.
                    Segment::Conic {
                        start,
                        apex: start + (end - start) * 0.5,
                        end,
                        weight: 0.5,
                    }
                } else {
                    Segment::line(start, end)
                }
            };
            (0..5).map(side).collect()
        };
        assert_not_checked(&dotted(&notch(false)), None, &format!("lines, {off}"));
        assert_not_checked(
            &dotted(&notch(true)),
            Some([1, 3]),
            &format!("conics, {off}"),
        );
    }
}
