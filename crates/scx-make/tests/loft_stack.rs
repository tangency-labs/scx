// Written for solidcorex. Apache-2.0.
//! Lofts through sections of very different size close over each other. The skin spaced by how far
//! the sections' points move runs up, down and up again there, back past the wide section, and the
//! one spaced by height shrinks through its axis; the wall is then made of cubics from section to
//! section. On sections about one axis it is one width `w` and one height `z` of the parameter, so
//! the volume is the integral of `c w^2 z'`, worked out here from the slopes.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{PI, SQRT_2, TAU};

use scx_brep::op::{LoftFault, Mm, PlainCx, Scratch, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{
    Loft, LoftError, LoftRefusal, LoftRules, Section, loft, loft_capped, loft_capped_loops,
};
use scx_make::{MakeError, PatchSide};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// The shape of the sections, each about the axis and `w` from it (a square's sides).
#[derive(Clone, Copy, PartialEq)]
enum Shape {
    Circle,
    Square,
}

fn made(shape: Shape, wide: &[f64], heights: &[f64]) -> Brep {
    let (up, x) = (
        Vec3::new(0.48, 0.0, 0.877_268_487_978_452),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let sections: Vec<Section> = wide
        .iter()
        .zip(heights)
        .map(|(&w, &z)| {
            let at = Frame::new(Point3::new(3.0, -2.0, 1.0) + up * z, up, x).unwrap();
            let p = [(w, w), (-w, w), (-w, -w), (w, -w)].map(|(x, y)| Point2::new(x, y));
            let sides = match shape {
                Shape::Circle => vec![Segment::circle(Point2::ORIGIN, w, Sense::Forward)],
                Shape::Square => (0..4)
                    .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
                    .collect(),
            };
            Section::new(at, sides)
        })
        .collect();
    let doc = Document::default();
    let body = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let found = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{wide:?} {heights:?}: {found:?}");
    body
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The value and the slope at `t` in `[0, 1]` of the cubic over a gap from `p` to `q` with the slopes
/// `a` and `b`.
fn cubic([p, q]: [f64; 2], [a, b]: [f64; 2], gap: f64, t: f64) -> [f64; 2] {
    let (a, b) = (a * gap, b * gap);
    let (c2, c3) = (3.0 * (q - p) - 2.0 * a - b, a + b - 2.0 * (q - p));
    [
        p + t * (a + t * (c2 + t * c3)),
        (a + t * (2.0 * c2 + 3.0 * t * c3)) / gap,
    ]
}

/// The volume of the wall of cubics, and that its height rises all the way and its width stays between
/// those of the sections beside it.
fn truth(shape: Shape, wide: &[f64], heights: &[f64]) -> f64 {
    let last = heights.len() - 1;
    let tall = heights[last] - heights[0];
    let gap = |i: usize| (heights[i + 1] - heights[i]) / tall;
    let step = |i: usize| (wide[i + 1] - wide[i]) / gap(i);
    // The farthest control point of either section, a corner of the square round it.
    let far = |i: usize| step(i).abs() * SQRT_2;
    let lean = |k: usize| {
        let share = far(k) / (far(k - 1) + far(k));
        step(k - 1) * share + step(k) * (1.0 - share)
    };
    let mut slopes = vec![[1.5 * step(0) - 0.5 * lean(1), tall]];
    for k in 1..last {
        let (g, h) = (far(k - 1), far(k));
        let most = 3.0 * g.min(h) / (lean(k).abs() * SQRT_2);
        let longer = (g.max(h) / tall).sqrt().min(most).clamp(1.0, 2.4);
        slopes.push([lean(k) * longer, tall * longer]);
    }
    slopes.push([1.5 * step(last - 1) - 0.5 * lean(last - 1), tall]);
    let at = |i: usize, t: f64| {
        let (a, b) = (slopes[i], slopes[i + 1]);
        let w = cubic([wide[i], wide[i + 1]], [a[0], b[0]], gap(i), t);
        let z = cubic([heights[i], heights[i + 1]], [a[1], b[1]], gap(i), t);
        (w[0], z[1])
    };
    let mut sum = 0.0;
    for i in 0..last {
        let (lo, hi) = (wide[i].min(wide[i + 1]), wide[i].max(wide[i + 1]));
        for k in 0..=200 {
            let (w, rise) = at(i, f64::from(k) / 200.0);
            assert!(
                rise * tall > 0.0 && w > lo - 1e-9 && w < hi + 1e-9,
                "{i} {k} {w} {rise}"
            );
        }
        // Degree 8: five Gauss points are exact.
        let (r, q) = (2.0 * (10.0_f64 / 7.0).sqrt(), 13.0 * 70.0_f64.sqrt());
        for (x, g) in [
            (0.0, 128.0 / 225.0),
            ((5.0 - r).sqrt() / 3.0, (322.0 + q) / 900.0),
            (-(5.0 - r).sqrt() / 3.0, (322.0 + q) / 900.0),
            ((5.0 + r).sqrt() / 3.0, (322.0 - q) / 900.0),
            (-(5.0 + r).sqrt() / 3.0, (322.0 - q) / 900.0),
        ] {
            let (w, rise) = at(i, 0.5 + 0.5 * x);
            sum += 0.5 * g * gap(i) * w * w * rise;
        }
    }
    let area = if shape == Shape::Circle { PI } else { 4.0 };
    area * sum
}

/// Each is also solidcore's body (pin ad0b97bd24), to a part in 1e9.
#[test]
fn a_wall_that_would_run_back_is_made_again() {
    use Shape::{Circle, Square};
    let lofts: [(Shape, &[f64], &[f64]); 7] = [
        // Past the narrow end and back over the wide section.
        (Circle, &[9.0, 30.0, 5.0, 10.0], &[0.0, 1.5, 3.0, 6.0]),
        (Circle, &[30.0, 5.0, 5.0, 30.0], &[0.0, 2.0, 20.0, 22.0]),
        // The same from the top down.
        (Circle, &[10.0, 5.0, 30.0, 9.0], &[6.0, 3.0, 1.5, 0.0]),
        (Square, &[7.0, 22.0, 5.0, 8.0], &[0.0, 3.0, 6.0, 12.0]),
        // Through its own axis and back.
        (Square, &[15.0, 4.0, 14.0], &[0.0, 2.0, 30.0]),
        (Circle, &[20.0, 4.0, 18.0], &[0.0, 2.0, 40.0]),
        (Square, &[20.0, 5.0, 18.0], &[0.0, 2.0, 40.0]),
    ];
    for (shape, wide, heights) in lofts {
        let (got, want) = (
            volume_of(&made(shape, wide, heights)),
            truth(shape, wide, heights),
        );
        let want = want.abs();
        assert!(
            (got - want).abs() < 1e-8 * want,
            "{wide:?} {heights:?}: {got} {want}"
        );
    }
}

/// A wall that does neither is the one it always was: evenly spaced sections, one skin at the lengths
/// and one at the heights.
#[test]
fn a_wall_that_rises_all_the_way_stays() {
    let lofts: [(&[f64], &[f64], f64); 3] = [
        (
            &[10.0, 24.0, 6.0, 10.0],
            &[0.0, 10.0, 20.0, 30.0],
            22_308.498_795,
        ),
        (&[15.0, 10.0, 15.0], &[0.0, 20.0, 40.0], 17_383.479_350),
        (
            &[5.0, 25.0, 25.0, 5.0],
            &[0.0, 2.0, 4.0, 6.0],
            8_388.052_385,
        ),
    ];
    for (wide, heights, want) in lofts {
        let got = volume_of(&made(Shape::Circle, wide, heights));
        assert!(
            (got - want).abs() < 1e-6,
            "{wide:?} {heights:?}: {got} {want}"
        );
    }
}

/// A disc 0.5 thick and ten times as wide as what it stands on, against the end: the wall made again
/// turns about its rim on a radius of 0.006, too tight for the check of a body (0.008), so the loft
/// is refused. solidcore refuses it too.
#[test]
fn a_rim_too_sharp_for_the_check_is_refused() {
    let sections = circles(&[[21.0, 0.0], [104.0, 9.5], [21.0, 10.0]]);
    let doc = Document::default();
    let refused = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_err();
    // Said of the wall it was seen on, and where: at the wide section, 104 from the axis or nearly.
    let MakeError::Loft(LoftError::Refused(LoftRefusal::NoSoundWall { place, seen })) = refused
    else {
        panic!("{refused:?}");
    };
    assert_eq!(seen, LoftFault::TooSharp);
    let wide = fmath::hypot(place.x, place.y);
    assert!(
        (wide - 104.0).abs() < 1.0 && (place.z - 9.5).abs() < 0.1,
        "{place:?}"
    );
}

/// Each `[radius, height]` a circle about the z axis.
fn circles(of: &[[f64; 2]]) -> Vec<Section> {
    let circle = |&[r, z]: &[f64; 2]| {
        let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Section::new(at, vec![Segment::circle(Point2::ORIGIN, r, Sense::Forward)])
    };
    of.iter().map(circle).collect()
}

/// The same curve by curve.
fn sides(of: &[[f64; 2]]) -> Vec<Vec<PatchSide>> {
    let side = |&[r, z]: &[f64; 2]| {
        let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let circle = Circle::new(at, Length::from_mm(r), Sense::Forward).unwrap();
        vec![PatchSide::new(
            Curve::Circle(circle),
            Extent1d::new(0.0, TAU).unwrap(),
        )]
    };
    of.iter().map(side).collect()
}

/// What samples show against the walls built, by the warnings.
fn doubts(warnings: &[Warning]) -> Vec<(LoftFault, [f64; 3])> {
    let of = |w: &Warning| match w.kind {
        WarningKind::LoftWallMayCross { seen, at } => Some((seen, at.map(Mm::mm))),
        _ => None,
    };
    warnings.iter().filter_map(of).collect()
}

/// Spaced as scx spaces curved sections (ruling D130) the wall out of the first circle runs out past
/// the last one's plane and back to it; spaced by points on the circles it does not, so it is left
/// as it is, and that is said once. The same of a hole, beside an outer wall nothing is seen of.
#[test]
fn a_wall_seen_wrong_and_kept_is_warned_of() {
    let doc = Document::default();
    let kept = [[20.0, 0.0], [18.0, 9.5], [10.0, 10.0]];
    let whole = loft(
        &circles(&kept),
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert!((volume_of(&whole.body) - 12_673.381_187_488).abs() < 1e-6);
    let said = doubts(&whole.faces.warnings);
    let [(LoftFault::PastEnd, [x, y, z])] = said[..] else {
        panic!("{said:?}");
    };
    assert!(
        z > 10.0 && z < 10.5 && fmath::hypot(x, y) < 20.0,
        "{said:?}"
    );
    let capped = loft_capped(
        &sides(&kept),
        3,
        LoftRules::as_saved(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_eq!(doubts(&capped.faces.warnings).len(), 1);
    let [outer, hole] = [&[[50.0, 0.0], [50.0, 9.5], [50.0, 10.0]], &kept].map(|s| sides(s));
    let loops: Vec<_> = outer.into_iter().zip(hole).map(|(a, b)| [a, b]).collect();
    let holed = loft_capped_loops(
        &loops,
        3,
        LoftRules::as_saved(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_eq!(doubts(&holed.faces.warnings).len(), 1);
}

/// Three polygons curve by curve: a free end that would dip leaves by a quadratic, which dips still,
/// where [`loft`]'s leaves by a cubic, which does not. The wall stays the one it was, and is warned of;
/// it is not made again as a third.
#[test]
fn a_wall_whose_end_leaves_by_a_quadratic_is_kept_and_warned_of() {
    let doc = Document::default();
    for (of, capped_holds, holds) in [
        (
            [[20.0, 0.0], [18.0, 9.5], [10.0, 10.0]],
            7_939.111_576_768,
            8_260.938_925_321,
        ),
        (
            [[20.0, 0.0], [100.0, 0.5], [10.0, 10.0]],
            106_262.552_024_657,
            117_382.223_831_798,
        ),
    ] {
        // Squares, their corners `r` from the axis on its x and y.
        let corners = |[r, z]: [f64; 2]| [[r, 0.0, z], [0.0, r, z], [-r, 0.0, z], [0.0, -r, z]];
        let ring = |at: [f64; 2]| {
            let p = corners(at).map(|[x, y, z]| Point3::new(x, y, z));
            let line = |i: usize| {
                let line = Line::new(p[i], p[(i + 1) % 4] - p[i]).unwrap();
                PatchSide::new(Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
            };
            (0..4).map(line).collect::<Vec<_>>()
        };
        let capped = loft_capped(
            &of.map(ring),
            3,
            LoftRules::as_saved(),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let got = volume_of(&capped.body);
        assert!((got - capped_holds).abs() < 1e-8 * got, "{of:?}: {got}");
        assert_eq!(doubts(&capped.faces.warnings).len(), 1, "{of:?}");
        let flat = |[r, z]: [f64; 2]| {
            let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let p = corners([r, z]).map(|[x, y, _]| Point2::new(x, y));
            let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
            Section::new(at, sides.collect())
        };
        let whole = loft(
            &of.map(flat),
            &Loft::new(LoftRules::as_saved()),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let got = volume_of(&whole.body);
        assert!((got - holds).abs() < 1e-8 * got, "{of:?}: {got}");
        assert_eq!(doubts(&whole.faces.warnings), [], "{of:?}");
    }
}

/// Of a waist that is thin and nowhere wrong, and of a wall made again, nothing is said.
#[test]
fn a_wall_not_seen_wrong_is_not_warned_of() {
    let doc = Document::default();
    for of in [
        [[20.0, 0.0], [12.0, 16.0], [20.0, 160.0]],
        [[20.0, 0.0], [10.0, 5.0], [20.0, 40.0]],
        [[20.0, 0.0], [4.0, 2.0], [18.0, 40.0]],
    ] {
        let whole = loft(
            &circles(&of),
            &Loft::new(LoftRules::as_saved()),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        assert_eq!(doubts(&whole.faces.warnings), [], "{of:?}");
        let capped = loft_capped(
            &sides(&of),
            3,
            LoftRules::as_saved(),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        assert_eq!(doubts(&capped.faces.warnings), [], "{of:?}");
    }
}
