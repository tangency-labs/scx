// Written for solidcorex. Apache-2.0.
//! Loops of a drawing that touch part way along their segments (`Region::drawn`, PF10442): each
//! gets a vertex there and the region a pinch, where only vertices drawn at the touch gave one
//! before. Truths: areas in closed form, and where the point is.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{Drawn, LoopId, PlanarError, Region, Segment, SegmentRef, Sense};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn poly(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a.0, a.1), p(b.0, b.1))
        })
        .collect()
}

fn plate() -> Vec<Segment> {
    poly(&[(0.0, 0.0), (80.0, 0.0), (80.0, 50.0), (0.0, 50.0)])
}

/// The slot along y = 20 from x = 24 to 46, 8 wide with round ends; its upper side is segment 2.
fn slot() -> Vec<Segment> {
    vec![
        Segment::line(p(24.0, 16.0), p(46.0, 16.0)),
        Segment::arc(p(46.0, 20.0), p(46.0, 16.0), p(46.0, 24.0), Sense::Forward),
        Segment::line(p(46.0, 24.0), p(24.0, 24.0)),
        Segment::arc(p(24.0, 20.0), p(24.0, 24.0), p(24.0, 16.0), Sense::Forward),
    ]
}

fn circle(x: f64, y: f64, r: f64, seam: f64) -> Vec<Segment> {
    let on = p(x + r * fmath::cos(seam), y + r * fmath::sin(seam));
    vec![Segment::circle_seamed_at(p(x, y), r, on, Sense::Forward).unwrap()]
}

fn drawn(holes: Vec<Vec<Segment>>) -> Result<Drawn, PlanarError> {
    Region::drawn(plate(), holes, Resolution::default())
}

const SLOT: f64 = 22.0 * 8.0 + 16.0 * PI;

/// The circle meets the slot's side at (33, 24). The side is two pieces of the one line given, the
/// circle one piece that starts at the touch, wherever it was drawn from.
#[test]
fn a_circle_on_a_slots_side_is_pinched_to_it() {
    for seam in [0.0, 0.6131, PI / 2.0, PI, -PI / 2.0] {
        let drawn = drawn(vec![slot(), circle(33.0, 29.0, 5.0, seam)]).unwrap();
        let region = drawn.region();
        assert_eq!(region.pinches().len(), 1, "seam {seam}");
        assert!(region.pinches()[0].distance(p(33.0, 24.0)) < 1e-13);
        let area = 4000.0 - SLOT - 25.0 * PI;
        assert!((region.area() - area).abs() < 1e-10, "{}", region.area());
        assert_eq!(region.holes()[0].segments().len(), 5);
        assert_eq!(region.holes()[1].segments().len(), 1);
        let given: Vec<usize> = (0..5)
            .map(|segment| {
                let in_loop = LoopId::Hole(0);
                drawn
                    .given(SegmentRef { in_loop, segment })
                    .unwrap()
                    .segment
            })
            .collect();
        assert_eq!(given, [0, 1, 2, 2, 3]);
    }
}

/// Two circles side by side, their centres on a slant: neither has a straight side to give the
/// point, and each is still one piece.
#[test]
fn two_circles_that_touch_stay_whole() {
    for turn in [0.0, 0.3, 0.7, 1.9, -2.4] {
        let at = |d: f64| (40.0 + d * fmath::cos(turn), 25.0 + d * fmath::sin(turn));
        let (a, b) = (at(-6.0), at(5.0));
        let holes = vec![circle(a.0, a.1, 6.0, 0.0), circle(b.0, b.1, 5.0, 1.0)];
        let drawn = drawn(holes).unwrap();
        let region = drawn.region();
        assert_eq!(region.pinches().len(), 1, "turn {turn}");
        assert!(region.pinches()[0].distance(p(40.0, 25.0)) < 1e-13);
        assert!(region.holes().iter().all(|h| h.segments().len() == 1));
        assert!((region.area() - (4000.0 - 61.0 * PI)).abs() < 1e-10);
    }
}

/// A corner of one loop on another's side, a hole at the outline, and three loops at one point.
#[test]
fn corners_outlines_and_three_at_a_point() {
    let tip = |to: [(f64, f64); 2]| poly(&[(30.0, 20.0), to[0], to[1]]);
    let cases = [
        (vec![circle(7.0, 21.0, 7.0, 0.4)], 49.0 * PI),
        (vec![poly(&[(0.0, 20.0), (9.0, 15.0), (9.0, 25.0)])], 45.0),
        (
            vec![slot(), poly(&[(33.0, 24.0), (38.0, 38.0), (28.0, 38.0)])],
            SLOT + 70.0,
        ),
        (
            vec![
                circle(24.0, 20.0, 6.0, 2.0),
                tip([(40.0, 22.0), (40.0, 30.0)]),
                tip([(40.0, 10.0), (40.0, 18.0)]),
            ],
            36.0 * PI + 80.0,
        ),
    ];
    for (k, (holes, cut)) in cases.into_iter().enumerate() {
        let region = drawn(holes).unwrap().into_region().unwrap();
        assert_eq!(region.pinches().len(), 1, "case {k}");
        assert!((region.area() - (4000.0 - cut)).abs() < 1e-10, "case {k}");
    }
}

/// An outline that comes back to its own side shuts a hole off: a cavity whose mouth ends in a
/// corner on the wall opposite.
#[test]
fn an_outline_that_touches_its_own_side_shuts_a_hole_off() {
    let outline = poly(&[
        (0.0, 0.0),
        (80.0, 0.0),
        (80.0, 50.0),
        (50.0, 50.0),
        (50.0, 10.0),
        (20.0, 10.0),
        (20.0, 30.0),
        (50.0, 38.0),
        (20.0, 50.0),
        (0.0, 50.0),
    ]);
    let drawn = Region::drawn(outline, Vec::new(), Resolution::default()).unwrap();
    let region = drawn.region();
    assert_eq!(region.pinches(), &[p(50.0, 38.0)]);
    // the cavity 30 by 20 and the triangle over it, and the notch above the tip
    assert!((region.area() - (4000.0 - 600.0 - 120.0 - 180.0)).abs() < 1e-10);
    assert_eq!(region.holes().len(), 1);
}

/// A gap or an overlap the drawing has, under the resolution, is no touch: to close it would move a
/// side. Refused; a wall of exactly the resolution is a wall (D190), as one of more is, and an overlap of
/// more is two loops that cross.
#[test]
fn a_gap_under_the_resolution_is_refused() {
    let with = |gap: f64| {
        let on_slot = drawn(vec![slot(), circle(33.0, 29.0 + gap, 5.0, 0.0)]);
        let circles = drawn(vec![
            circle(36.0 + gap, 20.0, 2.0, 0.4),
            circle(24.0, 20.0, 10.0, PI),
        ]);
        [on_slot, circles]
    };
    for gap in [1e-11, 1e-9, 1e-7, 5e-6, 9.9e-6] {
        for gap in [gap, -gap] {
            for got in with(gap) {
                // an overlap can be proved to cross
                let crosses = matches!(got, Err(PlanarError::Crossing { .. })) && gap < 0.0;
                let touches = matches!(got, Err(PlanarError::Touching { .. }));
                assert!(crosses || touches, "gap {gap}: {got:?}");
            }
        }
    }
    for gap in [1e-5, 1.01e-5] {
        for got in with(gap) {
            assert!(got.unwrap().region().pinches().is_empty(), "{gap}");
        }
    }
    for got in with(-1.1e-5) {
        assert!(matches!(got, Err(PlanarError::Crossing { .. })));
    }
}

/// Neither where a circle starts nor which is given first says where the touch is, or what the
/// region bounds.
#[test]
fn a_touch_is_the_same_from_every_seam_and_order() {
    let seams = [0.0, 0.4, 0.6131, PI / 2.0, PI, -PI / 2.0];
    for a in seams {
        for b in seams {
            let (small, large) = (circle(36.0, 20.0, 2.0, a), circle(24.0, 20.0, 10.0, b));
            for holes in [vec![small.clone(), large.clone()], vec![large, small]] {
                let region = drawn(holes).unwrap().into_region().unwrap();
                assert_eq!(region.pinches(), &[p(34.0, 20.0)], "seams {a} {b}");
                let area = 4000.0 - 104.0 * PI;
                assert!((region.area() - area).abs() < 1e-11, "seams {a} {b}");
            }
        }
    }
}

/// Far from the origin the numbers are coarse, the gap between them is not: a gap across the shift
/// or along it is refused, and an exact touch is the same from both orders and either seam.
#[test]
fn a_shift_closes_no_gap() {
    let with = |to: [f64; 2], gap: f64, b: f64, swap: bool| {
        let at = |x: f64, y: f64| (x + to[0], y + to[1]);
        let (o, m, l) = (at(0.0, 0.0), at(36.0 + gap, 20.0), at(24.0, 20.0));
        let (x, y) = (at(80.0, 0.0), at(80.0, 50.0));
        let outline = poly(&[o, x, y, at(0.0, 50.0)]);
        let mut holes = vec![circle(m.0, m.1, 2.0, 0.0), circle(l.0, l.1, 10.0, b)];
        if swap {
            holes.reverse();
        }
        Region::drawn(outline, holes, Resolution::default())
    };
    let shifts = [
        [0.0, 0.0],
        [0.0, 1e6],
        [0.0, 1e8],
        [1e6, 0.0],
        [1e8, 0.0],
        [-1e8, 1e8],
    ];
    for to in shifts {
        for (b, swap) in [(0.0, false), (0.0, true), (PI, false), (PI, true)] {
            let region = with(to, 0.0, b, swap).unwrap().into_region().unwrap();
            assert_eq!(region.pinches(), &[p(34.0 + to[0], 20.0 + to[1])], "{to:?}");
            let off = region.area() - (4000.0 - 104.0 * PI);
            assert!(off.abs() < 1e-9, "{to:?}: {off}");
            for gap in [1e-9, 1e-8, 1e-7, 1e-6] {
                // a gap the numbers cannot hold there is none
                if 36.0 + gap + to[0] == 36.0 + to[0] {
                    continue;
                }
                let got = with(to, gap, b, swap);
                let refused = matches!(got, Err(PlanarError::Touching { .. }));
                assert!(refused, "{to:?} gap {gap}: {got:?}");
            }
        }
    }
}

/// A circle by the side of a long plate, the side along the whole of its length no measure of the gap.
#[test]
fn a_long_side_closes_no_gap() {
    let with = |gap: f64| {
        let outline = poly(&[(0.0, -1e8), (80.0, -1e8), (80.0, 1e8), (0.0, 1e8)]);
        let hole = circle(5.0 + gap, 0.0, 5.0, 1.0);
        Region::drawn(outline, vec![hole], Resolution::default())
    };
    assert_eq!(with(0.0).unwrap().region().pinches(), &[p(0.0, 0.0)]);
    for gap in [1e-9, 1e-7] {
        let got = with(gap);
        assert!(matches!(got, Err(PlanarError::Touching { .. })), "{got:?}");
    }
}

/// A plate about the point `(h, h)` of its lower side, which runs `long` either way along `u`, and a
/// hole of the kind asked for that touches the side there, moved by `gap` in y. The sides are split
/// away from the touch, or not. `None` where the hole has no round numbers in that direction.
fn beside_a_long_side(
    kind: &str,
    (h, long): (f64, f64),
    (u, v): ([f64; 2], [f64; 2]),
    gap: f64,
    split: bool,
) -> Option<(Vec<Segment>, Vec<Segment>)> {
    let at = |t: f64, b: f64, gap: f64| {
        let (x, y) = (t * u[0] + b * v[0], t * u[1] + b * v[1]);
        (h + x, h + y + gap)
    };
    let on = |t: f64, b: f64| at(t, b, gap);
    let point = |(x, y): (f64, f64)| p(x, y);
    let mut outline = vec![at(-long, 0.0, 0.0)];
    if split {
        outline.extend([at(-32.0, 0.0, 0.0), at(32.0, 0.0, 0.0)]);
    }
    outline.extend([(long, 0.0), (long, 24.0), (-long, 24.0)].map(|(t, b)| at(t, b, 0.0)));
    let hole = match kind {
        // 3/2 (2 s - 1)^2 off the side
        "cubic" => vec![
            Segment::cubic(
                point(on(-3.0, 1.5)),
                point(on(-1.0, -0.5)),
                point(on(1.0, -0.5)),
                point(on(3.0, 1.5)),
            ),
            Segment::line(point(on(3.0, 1.5)), point(on(-3.0, 1.5))),
        ],
        "triangle" if split => poly(&[on(0.0, 0.0), on(1.0, 1.5), on(2.0, 3.0), on(-2.0, 3.0)]),
        "triangle" => poly(&[on(0.0, 0.0), on(2.0, 3.0), on(-2.0, 3.0)]),
        _ => {
            let r = fmath::hypot(v[0], v[1]);
            let (x, y) = on(0.0, 1.0);
            return (r.fract() == 0.0).then(|| (poly(&outline), circle(x, y, r, 0.4)));
        }
    };
    Some((poly(&outline), hole))
}

/// Neither how long a side is nor how it is split says whether a hole touches it: an exact touch is
/// one and takes the hole's area alone, a gap of 2^-23 or of one stored step is none.
#[test]
fn splitting_a_side_changes_no_answer() {
    let up = |k: i32| (0..k.abs()).fold(1.0, |x, _| if k < 0 { 0.5 * x } else { 2.0 * x });
    // where, how long, and a gap
    let places = [
        (0.0, up(26), up(-23)),
        (0.0, up(26), up(-40)),
        (1e6, 2e6, up(-33)),
        (1e8, 1.5e8, up(-26)),
    ];
    let ways = [
        ([1.0, 0.0], [0.0, 1.0]),
        ([1.0, 1.0], [-1.0, 1.0]),
        ([4.0, 3.0], [-3.0, 4.0]),
        ([3.0, -4.0], [4.0, 3.0]),
    ];
    for (h, long, gap) in places {
        for (u, v) in ways {
            for (kind, cut) in [("cubic", 6.0), ("triangle", 6.0), ("circle", PI)] {
                for split in [false, true] {
                    let with = |gap: f64| {
                        let drawn = beside_a_long_side(kind, (h, long), (u, v), gap, split)?;
                        let (outline, hole) = drawn;
                        Some(Region::drawn(outline, vec![hole], Resolution::default()))
                    };
                    let what = format!("{kind} {u:?} at {h}, split {split}");
                    let Some(exact) = with(0.0) else {
                        continue;
                    };
                    let exact = exact.unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert_eq!(exact.region().pinches(), &[p(h, h)], "{what}");
                    let truth = (48.0 * long - cut) * (u[0] * v[1] - u[1] * v[0]);
                    let off = exact.region().area() / truth - 1.0;
                    assert!(off.abs() < 1e-13, "{what}: {off}");
                    for gap in [gap, 8.0 * gap] {
                        let got = with(gap).unwrap();
                        let refused = matches!(got, Err(PlanarError::Touching { .. }));
                        assert!(refused, "{what}, gap {gap}: {got:?}");
                    }
                    let got = with(-gap).unwrap();
                    let crosses = matches!(got, Err(PlanarError::Crossing { .. }));
                    let touches = matches!(got, Err(PlanarError::Touching { .. }));
                    assert!(crosses || touches, "{what}, overlap {gap}: {got:?}");
                }
            }
        }
    }
}

/// A curve that touches a slanted side where neither coordinate is a double: over the plate and the
/// hole of `(h, long)` in the directions `u` and `v`, the curve `t = -1 + 3 r + r^3`,
/// `b = (3 r - 1)^2` with its chord, which meets the side at `t = 1/27` and bounds 5.1. The sides
/// are split 32 either way or not, and each loop is drawn one way round or the other.
fn a_touch_between_doubles(
    (h, long): (f64, f64),
    (u, v): ([f64; 2], [f64; 2]),
    split: bool,
    [outer_back, hole_back]: [bool; 2],
) -> Result<Drawn, PlanarError> {
    let at = |t: f64, b: f64| (h + t * u[0] + b * v[0], h + t * u[1] + b * v[1]);
    let mut outline = vec![at(-long, 0.0)];
    if split {
        outline.extend([at(-32.0, 0.0), at(32.0, 0.0)]);
    }
    outline.extend([at(long, 0.0), at(long, 24.0), at(-long, 24.0)]);
    let mut poles = [(-1.0, 1.0), (0.0, -1.0), (1.0, 0.0), (3.0, 4.0)].map(|(t, b)| at(t, b));
    if outer_back {
        outline.reverse();
    }
    if hole_back {
        poles.reverse();
    }
    let [a, b, c, d] = poles.map(|(x, y)| p(x, y));
    let hole = vec![Segment::cubic(a, b, c, d), Segment::line(d, a)];
    Region::drawn(poly(&outline), vec![hole], Resolution::default())
}

const BOTH_WAYS: [[bool; 2]; 4] = [[false; 2], [true, false], [false, true], [true; 2]];

/// The point written into a side leaves it straight: far out the doubles beside the touch include
/// one on the side, and that one is taken, however long the side is and whichever way it runs.
#[test]
fn a_side_stays_straight_where_a_touch_is_written() {
    let up = |k: i32| (0..k).fold(1.0, |x, _| 2.0 * x);
    let way = ([4.0, 3.0], [-3.0, 4.0]);
    for (h, long) in [(1e8, up(26)), (up(28), up(25)), (0.0, up(26))] {
        for split in [false, true] {
            for back in BOTH_WAYS {
                let what = format!("at {h}, split {split}, {back:?}");
                let drawn = a_touch_between_doubles((h, long), way, split, back);
                let drawn = drawn.unwrap_or_else(|e| panic!("{what}: {e}"));
                let region = drawn.region();
                assert_eq!(region.pinches().len(), 1, "{what}");
                let at = region.pinches()[0];
                let (x, y) = (at.x - h, at.y - h);
                assert!((x - 4.0 / 27.0).abs() < 1e-6, "{what}: {x}");
                // The plate's own polygon: half the determinant of the side and the point on it.
                // The numbers are exact but at the origin, where the product rounds.
                let side = 0.5 * (2.0 * long) * (3.0 * x - 4.0 * y).abs();
                let hole = region.holes()[0].signed_area().abs();
                assert!(side < 1e-12, "{what}: the side bent by {side}");
                // the hole's curve is cut in two, its controls written to doubles again
                let cut = 127.5;
                let most = 1e-9 + 1e-14 * h;
                assert!((hole - cut).abs() < most, "{what}: hole {hole}");
                // what is left is the sum's: within the bound the outer loop gives for it
                let (plate, bound) = region.outer().signed_area_bounded();
                let off = (plate - 1200.0 * long).abs();
                assert!(off <= bound, "{what}: plate off by {off}, bound {bound}");
            }
        }
    }
}

/// Where no double near the touch lies on the side as nearly as the hole's area is known, there is
/// no vertex to write: refused, the side split or not.
#[test]
fn a_touch_that_cannot_be_written_is_refused() {
    let way = ([1021.0, 769.0], [-769.0, 1021.0]);
    for split in [false, true] {
        for back in BOTH_WAYS {
            let got = a_touch_between_doubles((1e8, 262_144.0), way, split, back);
            let refused = matches!(got, Err(PlanarError::Touching { .. }));
            assert!(refused, "split {split} {back:?}: {got:?}");
        }
    }
}

/// An ellipse, a held conic and a curve of degree 4, each touching a slanted side: found where they
/// touch, and not where a gap of 1e-9 is left.
#[test]
fn curves_of_the_other_kinds_touch_a_slanted_side() {
    let at = |t: f64, b: f64| p(40.0 + 4.0 * t - 3.0 * b, 25.0 + 3.0 * t + 4.0 * b);
    let ellipse = |b: f64| {
        // the lower half of the ellipse 2 by 1 along the side, closed by its long axis
        let axis = at(1.0, 0.0) - at(0.0, 0.0);
        let ends = [at(-1.0, 0.5 + b), at(1.0, 0.5 + b)];
        Segment::ellipse(at(0.0, 0.5 + b), axis, 0.5, ends, Sense::Forward)
    };
    let conic = |b: f64| {
        let (start, apex, end) = (at(-1.0, 1.5 + b), at(0.0, -0.5 + b), at(1.0, 1.5 + b));
        // at the middle (start + 2 w apex + end) / (2 + 2 w), the weight 3: on the side
        Segment::rational(start, apex, end, 3.0).unwrap()
    };
    let quartic = |b: f64| {
        // 3 (2 s - 1)^2 off the side, as a curve of degree 4
        let off = [3.0, 0.0, -1.0, 0.0, 3.0];
        let poles: Vec<Point2> = (0..5)
            .map(|i| at(-1.0 + 0.5 * f64::from(i), off[i as usize] + b))
            .collect();
        Segment::bezier(&poles).unwrap()
    };
    let curves: [(&str, &dyn Fn(f64) -> Segment); 3] = [
        ("ellipse", &ellipse),
        ("conic", &conic),
        ("quartic", &quartic),
    ];
    for (kind, curve) in curves {
        let with = |b: f64| {
            let s = curve(b);
            let outline = [at(-5.0, 0.0), at(5.0, 0.0), at(5.0, 4.0), at(-5.0, 4.0)];
            let outline = poly(&outline.map(|q| (q.x, q.y)));
            let hole = vec![s, Segment::line(s.end(), s.start())];
            Region::drawn(outline, vec![hole], Resolution::default())
        };
        let drawn = with(0.0).unwrap_or_else(|e| panic!("{kind}: {e}"));
        let off = drawn.region().pinches()[0].distance(p(40.0, 25.0));
        assert!(off < 1e-12, "{kind}: {off}");
        let got = with(1e-9);
        let refused = matches!(got, Err(PlanarError::Touching { .. }));
        assert!(refused, "{kind}: {got:?}");
    }
}

/// Many touches, each on its own: every one is found.
#[test]
fn many_pairs_that_touch_are_each_pinched() {
    let side = 20;
    let outline = poly(&[(0.0, 0.0), (240.0, 0.0), (240.0, 120.0), (0.0, 120.0)]);
    let holes = (0..side * side).flat_map(|k| {
        let (x, y) = (12.0 * f64::from(k % side), 6.0 * f64::from(k / side));
        [
            circle(x + 3.0, y + 3.0, 2.0, 0.4),
            circle(x + 7.0, y + 3.0, 2.0, 2.0),
        ]
    });
    let drawn = Region::drawn(outline, holes.collect(), Resolution::default()).unwrap();
    assert_eq!(drawn.region().pinches().len(), 400);
    let area = 28_800.0 - 3200.0 * PI;
    assert!((drawn.region().area() - area).abs() < 1e-8);
}

/// Hatching whose boxes all overlap has more pairs than touches are looked for among: the region is
/// still built, and one touch in it is refused as before instead of being given a vertex.
#[test]
fn a_touch_among_too_many_pairs_is_refused() {
    let outline = || poly(&[(0.0, 0.0), (200.0, 0.0), (200.0, 100.0), (0.0, 100.0)]);
    let hatch = |lines: i32| -> Vec<Vec<Segment>> {
        let line = |k: i32| {
            let x = 10.0 + 0.1 * f64::from(k);
            poly(&[
                (x, 10.0),
                (x + 0.05, 10.0),
                (x + 80.05, 90.0),
                (x + 80.0, 90.0),
            ])
        };
        (0..lines).map(line).collect()
    };
    let touch = [circle(170.0, 20.0, 5.0, 0.0), circle(180.0, 20.0, 5.0, 0.0)];
    let with = |lines: i32, touch: &[Vec<Segment>]| {
        let holes = hatch(lines).into_iter().chain(touch.iter().cloned());
        Region::drawn(outline(), holes.collect(), Resolution::default())
    };
    assert_eq!(with(20, &touch).unwrap().region().pinches().len(), 1);
    assert!(with(400, &[]).is_ok());
    let got = with(400, &touch);
    assert!(matches!(got, Err(PlanarError::Touching { .. })), "{got:?}");
}

/// A curve of another kind: a cubic whose middle meets the slot's side.
#[test]
fn a_cubic_on_a_slots_side_is_pinched_to_it() {
    let bulge = vec![
        Segment::cubic(p(27.0, 30.0), p(31.0, 22.0), p(35.0, 22.0), p(39.0, 30.0)),
        Segment::line(p(39.0, 30.0), p(27.0, 30.0)),
    ];
    let drawn = drawn(vec![slot(), bulge]).unwrap();
    assert_eq!(drawn.region().pinches().len(), 1);
    assert!(drawn.region().pinches()[0].distance(p(33.0, 24.0)) < 1e-12);
}

/// Material that meets material in a point, and holes that cut the region in two, make no one
/// region: refused as touches.
#[test]
fn a_touch_that_leaves_no_one_region_is_refused() {
    let notched = poly(&[
        (0.0, 0.0),
        (80.0, 0.0),
        (80.0, 50.0),
        (46.0, 50.0),
        (40.0, 0.0),
        (34.0, 50.0),
        (0.0, 50.0),
    ]);
    let across = drawn(vec![circle(40.0, 25.0, 25.0, 0.0)]);
    for got in [
        Region::drawn(notched, Vec::new(), Resolution::default()),
        across,
    ] {
        assert!(matches!(got, Err(PlanarError::Touching { .. })), "{got:?}");
    }
}

/// The circle about `(x, y)` as arcs, its joints at the angles `at`, which go round.
fn arcs((x, y): (f64, f64), r: f64, at: &[f64]) -> Vec<Segment> {
    let on = |k: usize| {
        let a = at[k % at.len()];
        p(x + r * fmath::cos(a), y + r * fmath::sin(a))
    };
    (0..at.len())
        .map(|k| Segment::arc(p(x, y), on(k), on(k + 1), Sense::Forward))
        .collect()
}

/// The loop run the other way.
fn back(l: &[Segment]) -> Vec<Segment> {
    l.iter().rev().map(Segment::reversed).collect()
}

/// That the region is pinched at `at` alone, to `off_by`, and has the area `area`.
fn holds_near(got: Result<Drawn, PlanarError>, at: &[Point2], area: f64, off_by: f64, what: &str) {
    let region = got
        .unwrap_or_else(|e| panic!("{what}: {e}"))
        .into_region()
        .unwrap();
    let pinches = region.pinches();
    assert_eq!(pinches.len(), at.len(), "{what}: {pinches:?}");
    for q in at {
        assert!(
            pinches.iter().any(|p| p.distance(*q) < off_by),
            "{what}: {pinches:?}"
        );
    }
    let off = region.area() - area;
    assert!(off.abs() < 1e-10, "{what}: {off}");
}

/// [`holds_near`], the pinches where they are by hand.
fn holds(got: Result<Drawn, PlanarError>, at: &[Point2], area: f64, what: &str) {
    holds_near(got, at, area, 1e-13, what);
}

/// Three holes in a row and three round a corner, each as a whole circle from any seam, and as arcs
/// with joints at its touches, beside them and away from them.
#[test]
fn three_holes_that_touch_in_turn() {
    let area = 4000.0 - 48.0 * PI;
    let row = [(12.0, 15.0), (20.0, 15.0), (28.0, 15.0)];
    let corner = [(20.0, 23.0), (20.0, 15.0), (28.0, 15.0)];
    let touches = [
        [p(16.0, 15.0), p(24.0, 15.0)],
        [p(20.0, 19.0), p(24.0, 15.0)],
    ];
    let seams = [0.0, 0.4, 0.6131, PI / 2.0, PI, -PI / 2.0, 2.9];
    for (centres, at) in [row, corner].into_iter().zip(touches) {
        for a in seams {
            let ways: [(&str, Vec<f64>); 5] = [
                ("whole", vec![a]),
                ("halves", vec![a, a + PI]),
                ("thirds", vec![a, a + 2.0, a + 4.0]),
                ("beside", vec![a, a + 1e-3, a + PI]),
                ("quarters", vec![0.0, PI / 2.0, PI, 1.5 * PI]),
            ];
            for (name, joints) in &ways {
                let one = |c: (f64, f64)| match joints.as_slice() {
                    &[a] => circle(c.0, c.1, 4.0, a),
                    _ => arcs(c, 4.0, joints),
                };
                let holes: Vec<_> = centres.map(one).into();
                let mut turned: Vec<_> = holes.iter().map(|h| back(h)).collect();
                turned.rotate_left(1);
                let what = format!("{name} from {a}, {centres:?}");
                holds(drawn(holes), &at, area, &what);
                holds(drawn(turned), &at, area, &what);
            }
        }
    }
}

/// A joint a hair off the touch in its last bits, on both loops, as a sketch stores it: one place.
#[test]
fn the_ends_at_a_joint_are_bits_apart() {
    let below = 15.0_f64.next_down();
    let above = 15.0_f64.next_up();
    let half = |x: f64, y0: f64, y1: f64, on: f64| {
        let (c, a, b) = (p(x, 15.0), p(on, y0), p(2.0 * x - on, 15.0));
        vec![
            Segment::arc(c, a, b, Sense::Forward),
            Segment::arc(c, b, p(on, y1), Sense::Forward),
        ]
    };
    let area = 4000.0 - 50.0 * PI;
    for (y0, y1, y2, y3) in [
        (15.0, below, 15.0, above),
        (below, 15.0, above, 15.0),
        (above, above, below, below),
    ] {
        let holes = vec![half(20.0, y0, y1, 25.0), half(30.0, y2, y3, 25.0)];
        let what = format!("{y0} {y1} {y2} {y3}");
        holds(drawn(holes.clone()), &[p(25.0, 15.0)], area, &what);
        let swapped = holes.into_iter().rev().collect();
        holds(drawn(swapped), &[p(25.0, 15.0)], area, &what);
    }
}

/// A joint as near the touch as is asked says nothing about it: on one of two holes of unlike size,
/// on both, on a hole that touches the plate's side from inside, and on that side.
#[test]
fn a_joint_beside_a_touch_is_none_of_its_business() {
    let near: [f64; 10] = [1e-11, 1e-8, 1e-6, 3e-6, 1.1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1.0];
    for d in near.into_iter().flat_map(|d| [d, -d]) {
        // a joint nearer than the gap it leaves can show is the touch as it is drawn
        let off = if d.abs() < 4e-7 {
            1.5 * d.abs() + 1e-13
        } else {
            1e-13
        };
        for (r, q) in [(5.0, 5.0), (4.0, 9.0), (9.0, 4.0)] {
            // an arc of length `d` between the joint and the touch
            let a = arcs((30.0 - r, 20.0), r, &[d / r, PI]);
            let area = 4000.0 - (r * r + q * q) * PI;
            let at = [p(30.0, 20.0)];
            for other in [
                circle(30.0 + q, 20.0, q, 0.6131),
                arcs((30.0 + q, 20.0), q, &[PI + 1.3 * d / q, 0.2]),
            ] {
                let what = format!("{d} on {r} beside {q}");
                holds_near(drawn(vec![a.clone(), other.clone()]), &at, area, off, &what);
                holds_near(drawn(vec![back(&other), a.clone()]), &at, area, off, &what);
            }
        }
        let area = 4000.0 - 25.0 * PI;
        let at = [p(0.0, 20.0)];
        let side = |joint: Option<f64>| {
            let mut l = plate();
            if let Some(y) = joint {
                l[3] = Segment::line(p(0.0, 50.0), p(0.0, y));
                l.push(Segment::line(p(0.0, y), p(0.0, 0.0)));
            }
            l
        };
        for (joint, hole) in [
            (None, arcs((5.0, 20.0), 5.0, &[PI + d / 5.0, 0.3])),
            (Some(20.0 + d), circle(5.0, 20.0, 5.0, 0.3)),
            (Some(20.0 + d), arcs((5.0, 20.0), 5.0, &[PI + d / 7.0, 0.3])),
        ] {
            let got = Region::drawn(side(joint), vec![hole], Resolution::default());
            holds_near(got, &at, area, off, &format!("{d} at the side, {joint:?}"));
        }
    }
}

/// A half round bite that starts on the plate's upper side and comes back to it, whichever way the
/// outline runs and wherever the bite's arc is split.
#[test]
fn a_bite_that_comes_back_to_its_side() {
    let (r, x) = (3.0, 40.0);
    let (c, top, low) = ((x, 50.0 - r), p(x, 50.0), p(x, 50.0 - 2.0 * r));
    let on = |a: f64| p(c.0 + r * fmath::cos(a), c.1 + r * fmath::sin(a));
    for d in [2e-5, 1e-4, 1e-3, 3e-3, 1e-2, 0.1, 1.0, 2.0] {
        let j = on(PI / 2.0 + d / r);
        let outline = vec![
            Segment::line(p(0.0, 0.0), p(80.0, 0.0)),
            Segment::line(p(80.0, 0.0), p(80.0, 50.0)),
            Segment::line(p(80.0, 50.0), top),
            Segment::line(top, low),
            Segment::arc(p(c.0, c.1), low, j, Sense::Reversed),
            Segment::arc(p(c.0, c.1), j, top, Sense::Reversed),
            Segment::line(top, p(0.0, 50.0)),
            Segment::line(p(0.0, 50.0), p(0.0, 0.0)),
        ];
        let area = 4000.0 - 0.5 * PI * r * r;
        for l in [back(&outline), outline] {
            let got = Region::drawn(l, Vec::new(), Resolution::default());
            holds(got, &[top], area, &format!("{d}"));
        }
    }
}

/// Joints at the touch or beside it close no gap and hide no crossing.
#[test]
fn joints_close_no_gap_and_hide_no_crossing() {
    for d in [0.0, 1e-6, 1e-4, 1e-3, 1e-2] {
        let with = |gap: f64| {
            let a = arcs((25.0, 20.0), 5.0, &[d, PI]);
            drawn(vec![a, arcs((35.0 + gap, 20.0), 5.0, &[PI + d, 0.0])])
        };
        for gap in [1e-9, 1e-7, 1e-6, 9e-6] {
            let got = with(gap);
            assert!(
                matches!(got, Err(PlanarError::Touching { .. })),
                "{d} {gap}: {got:?}"
            );
            let got = with(-gap);
            let crosses = matches!(got, Err(PlanarError::Crossing { .. }));
            let touches = matches!(got, Err(PlanarError::Touching { .. }));
            assert!(crosses || touches, "{d} overlap {gap}: {got:?}");
        }
        for gap in [2e-5, 1e-3] {
            assert!(
                with(gap).unwrap().region().pinches().is_empty(),
                "{d} {gap}"
            );
            let got = with(-gap);
            assert!(
                matches!(got, Err(PlanarError::Crossing { .. })),
                "{d} {gap}: {got:?}"
            );
        }
    }
}

/// Where a side goes on in another curve a short way past the touch, only the touch exactly at that
/// joint or well away from it is taken.
#[test]
fn a_touch_beside_the_end_of_a_slots_side() {
    let area = 4000.0 - SLOT - 25.0 * PI;
    for d in [0.0, 0.1, 1.0] {
        let hole = circle(46.0 - d, 29.0, 5.0, 0.3);
        let what = format!("{d} from the end");
        holds(drawn(vec![slot(), hole]), &[p(46.0 - d, 24.0)], area, &what);
    }
    let got = drawn(vec![slot(), circle(46.0 - 1e-3, 29.0, 5.0, 0.3)]);
    assert!(matches!(got, Err(PlanarError::Touching { .. })), "{got:?}");
}

/// A bend of a hair in a side a short way past a touch, far out along the side: it shuts in a second
/// meeting with the circle there, however little it is beside the coordinates, and is refused. A side
/// that goes straight on, or bends away, is pinched.
#[test]
fn a_bend_beside_a_touch_far_out_is_no_straight_side() {
    for (x, y) in [
        (0.0, 0.0),
        (1e6, 0.0),
        (9e6, 0.0),
        (0.0, 1e6),
        (0.0, 9e6),
        (9e6, 9e6),
    ] {
        let at = |u: f64, v: f64| (x + u, y + v);
        let outline = poly(&[
            at(-20.0, -20.0),
            at(20.0, -20.0),
            at(20.0, 20.0),
            at(-20.0, 20.0),
        ]);
        for mirrored in [false, true] {
            let with = |h: f64| {
                let m = if mirrored { -1.0 } else { 1.0 };
                let below = poly(&[
                    at(-10.0 * m, -5.0),
                    at(10.0 * m, -5.0),
                    at(10.0 * m, 0.0),
                    at(0.0004 * m, h),
                    at(0.0, 0.0),
                    at(-10.0 * m, 0.0),
                ]);
                let round = circle(x, y + 5.0, 5.0, -PI / 2.0);
                let holes = vec![
                    vec![below.clone(), round.clone()],
                    vec![round.clone(), below.clone()],
                    vec![back(&below), back(&round)],
                ];
                holes
                    .into_iter()
                    .map(|h| Region::drawn(outline.clone(), h, Resolution::default()))
                    .collect::<Vec<_>>()
            };
            for h in [1e-8, 1e-9] {
                if y + h == y {
                    continue;
                }
                for got in with(h) {
                    let refused = matches!(got, Err(PlanarError::Touching { .. }));
                    assert!(refused, "({x}, {y}) {mirrored} {h}: {got:?}");
                }
            }
            for got in with(0.0) {
                let region = got.unwrap_or_else(|e| panic!("({x}, {y}) {mirrored}: {e}"));
                assert_eq!(region.region().pinches(), &[p(x, y)], "{mirrored}");
            }
            // a bend away meets the circle nowhere else: pinched or refused, never crossing
            for got in with(-1e-8) {
                match got {
                    Ok(d) => assert_eq!(d.region().pinches(), &[p(x, y)]),
                    Err(e) => assert!(matches!(e, PlanarError::Touching { .. }), "{e}"),
                }
            }
        }
    }
}

/// The same with a hole whose arc is divided a short way past the touch, its second piece about the
/// same centre a hair wider: it reaches into the other hole beside the touch.
#[test]
fn a_wider_piece_beside_a_touch_far_out_is_no_one_circle() {
    for (x, y) in [(0.0, 0.0), (1e6, 0.0), (9e6, 0.0), (0.0, 1e6), (0.0, 9e6)] {
        let at = |u: f64, v: f64| p(x + u, y + v);
        let outline = poly(&[
            (x - 20.0, y - 20.0),
            (x + 20.0, y - 20.0),
            (x + 20.0, y + 20.0),
            (x - 20.0, y + 20.0),
        ]);
        // the lower hole's joint at `u` beside the touch, `h` off its circle
        let with = |h: f64, u: f64| {
            let j = at(u, -u * u / 10.0 + h);
            let (c, top, low) = (at(0.0, -5.0), at(0.0, 0.0), at(0.0, -10.0));
            let lower = vec![
                Segment::arc(
                    c,
                    low,
                    j,
                    if u > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                ),
                Segment::arc(
                    c,
                    j,
                    top,
                    if u > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                ),
                Segment::arc(
                    c,
                    top,
                    low,
                    if u > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                ),
            ];
            let upper = circle(x, y + 5.0, 5.0, -PI / 2.0);
            [
                vec![lower.clone(), upper.clone()],
                vec![upper, back(&lower)],
            ]
            .map(|h| Region::drawn(outline.clone(), h, Resolution::default()))
        };
        for u in [1e-3, -1e-3] {
            // 2e-7 is what the two circles are apart there
            for h in [1e-6, 3e-7] {
                for got in with(h, u) {
                    assert!(got.is_err(), "({x}, {y}) {u} {h}: {got:?}");
                }
            }
        }
    }
    let lower = arcs((25.0, 15.0), 5.0, &[PI / 2.0, PI / 2.0 + 2e-4, 1.5 * PI]);
    let got = drawn(vec![lower, circle(25.0, 25.0, 5.0, 0.3)]);
    holds(got, &[p(25.0, 20.0)], 4000.0 - 50.0 * PI, "one circle");
}

/// A side with a bend 0.1 past the touch, under a circle in two arcs whose joint is `q` along it from
/// the touch: once the joint is at the touch no side has to be followed past its piece, and a bend up
/// still takes the side into the circle a second time, 1.6e-5 deep for the first.
#[test]
fn a_bend_beside_a_shifted_joint_crosses() {
    let outline = poly(&[(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)]);
    for q in [1e-6, -1e-6] {
        for m in [1.0, -1.0] {
            let with = |h: f64| {
                let below = poly(&[
                    (-10.0 * m, -5.0),
                    (10.0 * m, -5.0),
                    (10.0 * m, 0.0),
                    (0.1 * m, h),
                    (0.0, 0.0),
                    (-10.0 * m, 0.0),
                ]);
                let near = -PI / 2.0 + q / 5.0;
                let on = p(5.0 * fmath::cos(near), 5.0 + 5.0 * fmath::sin(near));
                let (c, top) = (p(0.0, 5.0), p(0.0, 10.0));
                let round = vec![
                    Segment::arc(c, on, top, Sense::Forward),
                    Segment::arc(c, top, on, Sense::Forward),
                ];
                [
                    vec![below.clone(), round.clone()],
                    vec![round.clone(), below.clone()],
                    vec![back(&below), back(&round)],
                    vec![back(&round), below],
                ]
                .map(|h| Region::drawn(outline.clone(), h, Resolution::default()))
            };
            for h in [0.00025, 1e-6] {
                for got in with(h) {
                    let refused = matches!(
                        got,
                        Err(PlanarError::Touching { .. } | PlanarError::Crossing { .. })
                    );
                    assert!(refused, "{q} {m} {h}: {got:?}");
                }
            }
            for h in [0.0, -1e-6] {
                let area = 1500.0 - 5.0 * h - 25.0 * PI;
                for got in with(h) {
                    holds_near(got, &[p(0.0, 0.0)], area, 1e-9, &format!("{q} {m} {h}"));
                }
            }
        }
    }
}

/// Two holes with an arc of one circle each, that go opposite ways from the point they share: they
/// meet there alone, also where the two centres are bits apart.
#[test]
fn arcs_of_one_circle_go_on_from_a_touch() {
    let outline = poly(&[(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)]);
    let at = p(5.0, 0.0);
    for c in [p(0.0, 0.0), p(1e-15, 0.0), p(0.0, 1e-15), p(1e-15, 1e-15)] {
        let inside = vec![
            Segment::arc(p(0.0, 0.0), at, p(0.0, 5.0), Sense::Forward),
            Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
            Segment::line(p(0.0, 0.0), at),
        ];
        let beside = vec![
            Segment::arc(c, at, p(0.0, -5.0), Sense::Reversed),
            Segment::line(p(0.0, -5.0), p(6.0, -6.0)),
            Segment::line(p(6.0, -6.0), p(6.0, -1.0)),
            Segment::line(p(6.0, -1.0), at),
        ];
        let got = Region::drawn(outline.clone(), vec![inside, beside], Resolution::default());
        holds(got, &[at], 1567.5, &format!("{c:?}"));
    }
}

/// A round hole at a plate's side far out, in two arcs with a joint 2e-5 along it from the touch: the
/// joint is rounded onto the side, and the circle about the centre through it would reach over the
/// side by less than the numbers tell. It is a touch.
#[test]
fn a_joint_rounded_onto_a_side_far_out_is_a_touch() {
    let (x, y) = (1e8, 1e8);
    let outline = poly(&[(x, y), (x + 80.0, y), (x + 80.0, y + 50.0), (x, y + 50.0)]);
    for d in [2e-5, -2e-5, 1e-6, -1e-6] {
        let a = PI + d / 5.0;
        let c = p(x + 5.0, y + 20.0);
        let on = p(
            x + (5.0 + 5.0 * fmath::cos(a)),
            y + (20.0 + 5.0 * fmath::sin(a)),
        );
        let far = p(x + 10.0, y + 20.0);
        let round = vec![
            Segment::arc(c, on, far, Sense::Forward),
            Segment::arc(c, far, on, Sense::Forward),
        ];
        for hole in [round.clone(), back(&round)] {
            let got = Region::drawn(outline.clone(), vec![hole], Resolution::default());
            let region = got.unwrap_or_else(|e| panic!("{d}: {e}"));
            assert_eq!(region.region().pinches().len(), 1, "{d}");
            let off = region.region().area() / (4000.0 - 25.0 * PI) - 1.0;
            assert!(off.abs() < 1e-9, "{d}: {off}");
        }
    }
}

/// A circle in two arcs on a side, whose top stands `d` off it, so that the arcs are drawn at a radius
/// `d / 2` off: at a height of 10000, where `d` can be rounding, and moved back. A side with a bend up
/// reaches into the circle at every radius or by more than rounding, whatever `d` is. On a straight
/// side an arc drawn larger by more than rounding reaches over it, and a smaller one does not.
#[test]
fn an_arc_of_two_radii_hides_no_crossing() {
    let step = 1e4_f64.next_up() - 1e4;
    for y in [1e4, 0.0] {
        let at = |u: f64, v: f64| (u, y + v);
        let square = [(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)];
        let outline = poly(&square.map(|(u, v)| at(u, v)));
        // of the side, of the joint beside the touch, of the top
        let with = |h: f64, q: f64, d: f64| {
            let below = poly(&[
                at(-10.0, -5.0),
                at(10.0, -5.0),
                at(10.0, 0.0),
                at(0.1, h),
                at(0.0, 0.0),
                at(-10.0, 0.0),
            ]);
            let on = if q == 0.0 {
                p(0.0, y)
            } else {
                let a = -PI / 2.0 + q / 5.0;
                p(5.0 * fmath::cos(a), y + (5.0 + 5.0 * fmath::sin(a)))
            };
            let (c, top) = (p(0.0, y + 5.0), p(0.0, y + 10.0 + d));
            let round = vec![
                Segment::arc(c, on, top, Sense::Forward),
                Segment::arc(c, top, on, Sense::Forward),
            ];
            let mut all = Vec::new();
            for a in [below.clone(), back(&below)] {
                for b in [round.clone(), back(&round)] {
                    all.push(vec![a.clone(), b.clone()]);
                    all.push(vec![b, a.clone()]);
                }
            }
            all.into_iter()
                .map(|h| Region::drawn(outline.clone(), h, Resolution::default()))
                .collect::<Vec<_>>()
        };
        let refused = |got: &Result<Drawn, PlanarError>| {
            matches!(
                got,
                Err(PlanarError::Touching { .. } | PlanarError::Crossing { .. })
            )
        };
        let h = 10_000.000_000_129_363 - 1e4;
        for q in [0.0, 1e-6, -1e-6] {
            for size in [
                0.0,
                step,
                2.0 * step,
                3.0 * step,
                4.0 * step,
                50.0 * step,
                1e-6,
                4e-6,
                9e-6,
            ] {
                for d in [size, -size] {
                    for got in with(h, q, d) {
                        assert!(refused(&got), "{y} {q} {d}: {got:?}");
                    }
                }
            }
            // Straight sides: true touches, their numbers rounded or not. The circle through a
            // joint beside the touch reaches over the side by a hair, so the top has to say that it need
            // not: a top farther out, or nearer by more than rounding, says nothing of it.
            let rounded: &[f64] = match (y == 0.0, q == 0.0) {
                (true, true) => &[0.0, -1e-6, -4e-6],
                (true, false) => &[0.0],
                (false, true) => &[0.0, step, -step, 2.0 * step, -2.0 * step, -1e-6, -4e-6],
                (false, false) => &[0.0, -step, -2.0 * step],
            };
            for &d in rounded {
                for got in with(0.0, q, d) {
                    let region = got.unwrap_or_else(|e| panic!("{y} {q} {d}: {e}"));
                    // at the touch or at the joint beside it
                    let [at] = region.region().pinches() else {
                        panic!("{y} {q} {d}: {:?}", region.region().pinches());
                    };
                    assert!(
                        at.distance(p(0.0, y)) < q.abs() + 1e-11,
                        "{y} {q} {d}: {at:?}"
                    );
                }
            }
            for d in [1e-6, 4e-6, 9e-6] {
                for got in with(0.0, q, d) {
                    assert!(refused(&got), "{y} {q} {d}: {got:?}");
                }
            }
        }
    }
}

/// A round hole through a vertex of the side whose centre stands a hair along it reaches over the side
/// beside that vertex, by less than the resolution. Drawn so it is an overlap; of a region that an
/// operation made with its pinch there it is the one touch it stands for (#1239). A joint in the lens
/// is no way round either.
#[test]
fn an_overlap_under_the_resolution_is_a_touch_only_where_an_operation_made_it() {
    let side = |joints: &[f64]| {
        let mut at = vec![(-20.0, 0.0)];
        at.extend(joints.iter().map(|&x| (x, 0.0)));
        at.extend([(20.0, 0.0), (20.0, 20.0), (-20.0, 20.0)]);
        poly(&at)
    };
    // through the origin, `2 c` of the side under it, and c^2 / 10 deep
    let round = |c: f64| {
        let centre = p(c, (25.0 - c * c).sqrt());
        let top = p(c, centre.y + 5.0);
        vec![
            Segment::arc(centre, p(0.0, 0.0), top, Sense::Forward),
            Segment::arc(centre, top, p(0.0, 0.0), Sense::Forward),
        ]
    };
    let res = Resolution::default();
    for c in [0.0, 0.005, -0.005, 0.009] {
        for hole in [round(c), back(&round(c))] {
            let made = |joints: &[f64]| Region::with_pinches(side(joints), vec![hole.clone()], res);
            let drawn = |joints: &[f64]| Region::drawn(side(joints), vec![hole.clone()], res);
            let region = made(&[0.0]).unwrap_or_else(|e| panic!("{c}: {e}"));
            assert_eq!(region.pinches(), [p(0.0, 0.0)], "{c}");
            if c == 0.0 {
                for joints in [&[0.0][..], &[0.0, 0.002], &[-0.002, 0.0]] {
                    assert!(made(joints).is_ok(), "{joints:?}");
                    let area = 800.0 - 25.0 * PI;
                    holds(drawn(joints), &[p(0.0, 0.0)], area, "a true touch");
                }
                continue;
            }
            let refused = |got: Option<PlanarError>| {
                let named = matches!(
                    got,
                    Some(PlanarError::Touching { .. } | PlanarError::Crossing { .. })
                );
                assert!(named, "{c}: {got:?}");
            };
            refused(drawn(&[0.0]).err());
            // the hole crosses the piece past the joint, which does not end at the pinch
            let beside = if c > 0.0 { [0.0, 0.002] } else { [-0.002, 0.0] };
            refused(made(&beside).err());
            refused(drawn(&beside).err());
        }
    }
}
