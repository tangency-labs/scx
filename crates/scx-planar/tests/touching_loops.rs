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
/// side. Refused, as one of exactly the resolution is; a wall of more is a wall, and an overlap of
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
    for got in with(1e-5) {
        assert!(matches!(got, Err(PlanarError::Touching { .. })));
    }
    for got in with(1.01e-5) {
        assert!(got.unwrap().region().pinches().is_empty());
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
