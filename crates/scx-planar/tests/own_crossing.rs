// Written for solidcorex. Apache-2.0.
//! A sketch curve that crosses itself in a small loop is refused (issue #738). Truths: the outline
//! of the line from (0, 0) to (10, 0) and the cubic back with the handles `(-e, 10)` and
//! `(10 + e, 10)` has a loop for every `e > 0`, `30 k` tall with `k = 1.5 e / (40 + 6 e)`: about
//! its middle the curve is `x = 5 + (40 + 6 e) s^3 - 1.5 e s`, `y = 7.5 - 30 s^2`. It has none for
//! `e < 0`, and bounds `30 - 3 e` mm² then (Green's theorem over the cubic).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{Degenerate, LoopId, PlanarError, Polycurve, Region, Segment, SegmentRef};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The cubic of the outline, `scale` times as large, from (10, 0) back to (0, 0).
fn curve(e: f64, scale: f64) -> Segment {
    let [a, b, c, d] = [(10.0, 0.0), (-e, 10.0), (10.0 + e, 10.0), (0.0, 0.0)]
        .map(|(x, y)| p(x * scale, y * scale));
    Segment::cubic(a, b, c, d)
}

/// The outline: the line, then the cubic.
fn outline(e: f64, scale: f64) -> Vec<Segment> {
    let curve = curve(e, scale);
    vec![Segment::line(curve.end(), curve.start()), curve]
}

fn drawn(outline: Vec<Segment>) -> Result<Region, PlanarError> {
    Region::drawn(outline, Vec::new(), Resolution::default())?.into_region()
}

/// The refusal names segment `segment` of loop `in_loop` as both segments.
fn touches_itself(e: &PlanarError, in_loop: LoopId, segment: usize) -> bool {
    let at = SegmentRef { in_loop, segment };
    matches!(*e, PlanarError::Touching { a, b } if a == at && b == at)
}

/// The rows of the issue, 0.0011 to 5.6 mm tall. Before, those from `e = 0.05` at scale 1, 0.2 at
/// 0.1, 0.02 at 10 and 0.005 at 100 on were built.
#[test]
fn an_outline_with_a_loop_of_any_size_is_refused_by_name() {
    for (scale, sizes) in [
        (1.0, &[1.0, 0.2, 0.1, 0.05, 0.02, 0.01, 0.001][..]),
        (0.1, &[1.0, 0.5, 0.2, 0.1, 0.05]),
        (10.0, &[0.1, 0.05, 0.02, 0.01, 0.005]),
        (100.0, &[0.05, 0.01, 0.005, 0.001]),
    ] {
        for &e in sizes {
            let tall = 30.0 * scale * 1.5 * e / (40.0 + 6.0 * e);
            assert!(tall > 1e-3, "{scale} {e}");
            let got = drawn(outline(e, scale)).unwrap_err();
            assert!(
                touches_itself(&got, LoopId::Outer, 1),
                "{scale} {e}: {got:?}"
            );
        }
    }
}

/// The loop off the middle of its curve: the issue's, and the curve `(40 (x^3 - h^2 x), -30 x^2)`
/// over `x` from `-m` to `1 - m`, which passes `(0, -30 h^2)` at `m - h` and `m + h` of its length.
#[test]
fn a_loop_anywhere_on_its_curve_is_refused() {
    let issue = Segment::cubic(p(10.0, 0.0), p(-0.1, 11.0), p(10.3, 9.0), p(0.0, 0.0));
    let line = Segment::line(p(0.0, 0.0), p(10.0, 0.0));
    let got = drawn(vec![line, issue]).unwrap_err();
    assert!(touches_itself(&got, LoopId::Outer, 1), "{got:?}");

    for m in [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8] {
        for h in [0.003, 0.01, 0.05, 0.15] {
            // its control points, by its polar form
            let polar = |q: f64, r: f64, s: f64| {
                p(
                    40.0 * (q * r * s - h * h * (q + r + s) / 3.0),
                    -10.0 * (q * r + q * s + r * s),
                )
            };
            let (a, b) = (-m, 1.0 - m);
            let (start, end) = (polar(a, a, a), polar(b, b, b));
            let under = start.y.min(end.y) - 1.0;
            let (right, left) = (p(end.x, under), p(start.x, under));
            let got = drawn(vec![
                Segment::cubic(start, polar(a, a, b), polar(a, b, b), end),
                Segment::line(end, right),
                Segment::line(right, left),
                Segment::line(left, start),
            ])
            .unwrap_err();
            assert!(touches_itself(&got, LoopId::Outer, 0), "{m} {h}: {got:?}");
        }
    }
}

/// Handles that do not cross far enough for a loop: 5 high, 150.15, 151.5 and 165 mm³. And a
/// U-turn whose two sides would cross only past its ends, 60 mm².
#[test]
fn an_outline_without_a_loop_is_built_as_before() {
    for e in [-0.01, -0.1, -1.0] {
        let region = drawn(outline(e, 1.0)).unwrap();
        let want = 30.0 - 3.0 * e;
        assert!(
            (region.area() - want).abs() < 1e-12 * want,
            "{e}: {}",
            region.area()
        );
    }
    let u = Segment::cubic(p(10.0, 0.0), p(10.0, 10.0), p(0.0, 10.0), p(0.0, 0.0));
    let region = drawn(vec![Segment::line(p(0.0, 0.0), p(10.0, 0.0)), u]).unwrap();
    assert!((region.area() - 60.0).abs() < 1e-10, "{}", region.area());
}

/// Between the two, `e = 0`: the curve has a sharp tip in its middle, no loop. Refused for that, as
/// before.
#[test]
fn a_tip_in_the_middle_of_a_curve_is_no_loop() {
    let got = drawn(outline(0.0, 1.0)).unwrap_err();
    assert!(
        matches!(got, PlanarError::Degenerate { why: Degenerate::Turns, at } if at.segment == 1),
        "{got:?}"
    );
}

/// A hole's curve is named in its loop, and an open chain (the profile of a sheet) refuses the loop
/// too, naming the segment given.
#[test]
fn a_hole_and_an_open_chain_refuse_the_loop_too() {
    let res = Resolution::default();
    let corners = [p(-5.0, -5.0), p(15.0, -5.0), p(15.0, 15.0), p(-5.0, 15.0)];
    let plate: Vec<Segment> = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let got = Region::drawn(plate.clone(), vec![outline(0.05, 1.0)], res).unwrap_err();
    assert!(touches_itself(&got, LoopId::Hole(0), 1), "{got:?}");
    assert!(Region::drawn(plate, vec![outline(-0.1, 1.0)], res).is_ok());

    let lead = Segment::line(p(20.0, 0.0), p(10.0, 0.0));
    let got = Polycurve::new(vec![lead, curve(0.05, 1.0)], res).unwrap_err();
    assert!(touches_itself(&got, LoopId::Outer, 1), "{got:?}");
    assert!(Polycurve::new(vec![lead, curve(-0.1, 1.0)], res).is_ok());
}

/// A loop that is thin but long: the top side of a 10 by 5 plate, its handles past each other. It is
/// `x = 5 + 46 s^3 - 1.5 s`, `y = 5 + 0.0001 (0.75 - 3 s^2)` for `s` from -0.5 to 0.5 and crosses
/// itself at `s^2 = 1.5 / 46`. `x` turns back at `s^2 = 1.5 / 138`, so the side runs back over itself
/// for 0.2085 mm, in a strip 9.8e-6 mm thick.
#[test]
fn a_side_that_runs_back_over_itself_in_a_thin_loop_is_refused() {
    let side = Segment::cubic(p(10.0, 5.0), p(-1.0, 5.0001), p(11.0, 5.0001), p(0.0, 5.0));
    let got = drawn(vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 5.0)),
        side,
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
    ]);
    assert!(
        matches!(&got, Err(e) if touches_itself(e, LoopId::Outer, 2)),
        "{got:?}"
    );
}

/// The same plate with the top side's handles at `(-e, 5 + up)` and `(10 + e, 5 + up)`.
fn plate(e: f64, up: f64) -> Vec<Segment> {
    vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 5.0)),
        Segment::cubic(
            p(10.0, 5.0),
            p(-e, 5.0 + up),
            p(10.0 + e, 5.0 + up),
            p(0.0, 5.0),
        ),
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
    ]
}

/// Thin loops of other lengths. The side is `x = 5 + (40 + 6 e) s^3 - 1.5 e s`, so its loop reaches
/// `(40 + 6 e) (2 / 3^1.5) h^3` along the plate to each side of its crossing, `h^2 = 1.5 e / (40 + 6 e)`,
/// and `3 up h^2` across it, which is less than the resolution of 1e-5 mm in each row.
#[test]
fn a_thin_loop_is_judged_by_its_length() {
    for (e, up, along) in [
        (5.0, 0.00003, 0.9449),
        (1.0, 0.0001, 0.1043),
        (0.1, 0.0003, 0.003_509),
        (0.01, 0.001, 0.000_111_7),
        (0.003, 0.001, 0.000_018_37),
    ] {
        let h2: f64 = 1.5 * e / (40.0 + 6.0 * e);
        let reach = 1.5 * e * h2.sqrt() * 2.0 / 27.0_f64.sqrt();
        assert!((reach - along).abs() < 1e-3 * along, "{e}: {reach}");
        assert!(3.0 * up * h2 < 1e-5, "{e}");
        let got = drawn(plate(e, up)).unwrap_err();
        assert!(touches_itself(&got, LoopId::Outer, 2), "{e}: {got:?}");
    }
}

/// A loop no point of which is further than the resolution from its crossing, 3.5e-6 mm at most, is
/// one point to a region, which is built as before.
#[test]
fn a_loop_within_the_resolution_all_round_is_built() {
    let region = drawn(plate(0.001, 0.0001)).unwrap();
    assert!((region.area() - 50.0).abs() < 1e-3, "{}", region.area());
}

/// A curve with its handles 167 m out whose ends pass each other 0.001 mm apart, short of meeting: it would cross
/// itself at -1.0e-9 and 1 + 1.0e-9 of its length. No loop, so an open chain of it is built.
#[test]
fn a_curve_that_would_cross_itself_just_past_its_ends_is_built() {
    let curve = Segment::cubic(
        p(0.000_382_420_438_608_981_67, 0.000_322_109_599_351_134_8),
        p(127_473.483_268_992_01, 107_369.869_594_381_3),
        p(-127_473.912_747_451_48, -107_369.359_699_588_24),
        p(-0.000_382_421_727_044_292_53, -0.000_322_108_069_666_835_65),
    );
    let got = Polycurve::new(vec![curve], Resolution::default());
    assert!(got.is_ok(), "{got:?}");
}
