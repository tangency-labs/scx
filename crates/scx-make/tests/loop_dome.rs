// Written for solidcorex. Apache-2.0.
//! The dome over a loop (solidcore #37444): the pin's `loop_dome` tests, judged against closed
//! forms (the solution of `lap phi = -1` over a circle, an equilateral triangle) and against what
//! a dome is (on its loop, touching its plane, one bend in and one out).
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;
use core::sync::atomic::{AtomicUsize, Ordering::Relaxed};

use scx_curve::Line;
use scx_make::{LoopDome, PatchError, PatchUnsupported, dome_loop};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, cos, sin};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;

/// Whether `q` is inside the polygon `rim`, by crossings of a ray.
fn inside(rim: &[[f64; 2]], q: [f64; 2]) -> bool {
    let turns = rim.iter().zip(rim.iter().cycle().skip(1)).filter(|(a, b)| {
        (a[1] > q[1]) != (b[1] > q[1])
            && q[0] < a[0] + (q[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
    });
    turns.count() % 2 == 1
}

type Side = Box<dyn Fn(f64) -> [f64; 2]>;

fn line(a: [f64; 2], b: [f64; 2]) -> Side {
    Box::new(move |t| [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t])
}

fn arc(c: [f64; 2], r: f64, from: f64, sweep: f64) -> Side {
    Box::new(move |t| {
        let a = from + sweep * t;
        [c[0] + r * cos(a), c[1] + r * sin(a)]
    })
}

fn cubic(p: [[f64; 2]; 4]) -> Side {
    Box::new(move |t| {
        let s = 1.0 - t;
        let w = [s * s * s, 3.0 * t * s * s, 3.0 * t * t * s, t * t * t];
        [0, 1].map(|d| w.iter().zip(&p).map(|(w, p)| w * p[d]).sum())
    })
}

fn polygon(corners: &[[f64; 2]]) -> Vec<Side> {
    (0..corners.len())
        .map(|k| line(corners[k], corners[(k + 1) % corners.len()]))
        .collect()
}

fn circle(r: f64) -> Vec<Side> {
    (0..4)
        .map(|k| arc([0.0, 0.0], r, f64::from(k) * PI / 2.0, PI / 2.0))
        .collect()
}

/// The dome over `sides` in the plane z = 0.
fn dome(sides: &[Side], tol: f64, crown: f64, contact: usize) -> Result<LoopDome, PatchError> {
    let point = |k: usize, t: f64| {
        let [x, y] = sides.get(k)?(t);
        Some(Point3::new(x, y, 0.0))
    };
    placed(sides.len(), &point, tol, crown, contact)
}

fn placed(
    sides: usize,
    point: &dyn Fn(usize, f64) -> Option<Point3>,
    tol: f64,
    crown: f64,
    contact: usize,
) -> Result<LoopDome, PatchError> {
    let mut budget = Budget::unlimited();
    dome_loop(sides, point, tol, crown, contact, &mut budget, &Stop::new())
}

fn at(d: &LoopDome, [u, v]: [f64; 2]) -> Point3 {
    let near = |a: ParamAxis, x: f64| {
        if x < d.surface.knot_vector(a).domain().max() {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    let side = [near(ParamAxis::U, u), near(ParamAxis::V, v)];
    let [x, y, z] = d.surface.jet::<0>([u, v], side).unwrap().get(0, 0).unwrap();
    Point3::new(x, y, z)
}

/// The dome's height over the plane point `q`.
fn over(d: &LoopDome, q: [f64; 2]) -> f64 {
    let p = Point3::new(q[0], q[1], 0.0) - d.origin;
    at(d, [p.dot(d.axes[0]), p.dot(d.axes[1])]).z
}

/// A loop's name, its sides and its spine.
type Shape = (&'static str, Vec<Side>, [[f64; 2]; 2]);

/// Loops of the shapes people draw, each with its spine: the ends of a level segment well inside
/// it (one point for a compact loop). A point of the loop is looked at from the spine's nearest.
fn shapes() -> Vec<Shape> {
    let h = atan2(7.5, 10.0);
    vec![
        ("circle", circle(50.0), [[0.0, 0.0]; 2]),
        (
            "egg",
            vec![
                cubic([[60.0, 0.0], [60.0, 22.0], [38.0, 35.0], [10.0, 35.0]]),
                cubic([[10.0, 35.0], [-18.0, 35.0], [-40.0, 20.0], [-40.0, 0.0]]),
                cubic([[-40.0, 0.0], [-40.0, -20.0], [-18.0, -35.0], [10.0, -35.0]]),
                cubic([[10.0, -35.0], [38.0, -35.0], [60.0, -22.0], [60.0, 0.0]]),
            ],
            [[10.0, 0.0]; 2],
        ),
        (
            "three curves",
            vec![
                cubic([[0.0, 0.0], [20.0, -15.0], [60.0, -10.0], [80.0, 0.0]]),
                cubic([[80.0, 0.0], [75.0, 30.0], [60.0, 50.0], [40.0, 60.0]]),
                cubic([[40.0, 60.0], [15.0, 50.0], [5.0, 25.0], [0.0, 0.0]]),
            ],
            [[40.0, 20.0]; 2],
        ),
        (
            "square",
            polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]),
            [[10.0, 10.0]; 2],
        ),
        (
            "rectangle",
            polygon(&[[0.0, 0.0], [80.0, 0.0], [80.0, 40.0], [0.0, 40.0]]),
            [[20.0, 20.0], [60.0, 20.0]],
        ),
        (
            "long",
            polygon(&[[0.0, 0.0], [200.0, 0.0], [200.0, 10.0], [0.0, 10.0]]),
            [[5.0, 5.0], [195.0, 5.0]],
        ),
        (
            "slanted",
            polygon(&[[0.0, 0.0], [90.0, 10.0], [70.0, 50.0], [10.0, 30.0]]),
            [[45.0, 25.0]; 2],
        ),
        (
            "slot",
            vec![
                line([-40.0, -10.0], [40.0, -10.0]),
                arc([40.0, 0.0], 10.0, -PI / 2.0, PI),
                line([40.0, 10.0], [-40.0, 10.0]),
                arc([-40.0, 0.0], 10.0, PI / 2.0, PI),
            ],
            [[-40.0, 0.0], [40.0, 0.0]],
        ),
        (
            "bowed top",
            vec![
                line([0.0, 0.0], [20.0, 0.0]),
                line([20.0, 0.0], [20.0, 20.0]),
                arc([10.0, 12.5], 12.5, h, PI - 2.0 * h),
                line([0.0, 20.0], [0.0, 0.0]),
            ],
            [[10.0, 11.0]; 2],
        ),
    ]
}

/// Four quarter arcs of radius 50 (#37200). The solution of lap phi = -1 that is zero on r = R is
/// (R^2 - r^2)/4, so the dome is H (1 - r^2/R^2)^(k+1), a surface of revolution: the surface agrees
/// with it as closely as the inside is fitted (1e-4 of H, where a grid allows it, and the peak's own share),
/// closest for k = 1, a polynomial the biquintic grid holds. H is the crown
/// times 1.02 times the diagonal of the circle's 100 x 100 box.
#[test]
fn a_dome_over_a_circle_of_arcs_is_a_surface_of_revolution() {
    for (contact, close) in [(1, 1e-4), (2, 4e-4), (3, 4e-4)] {
        for crown in [0.001, 0.12, 0.25, 3.0, -0.9] {
            let d = dome(&circle(50.0), 1e-4, crown, contact).unwrap();
            let h = crown * 1.02 * 100.0 * 2.0f64.sqrt();
            assert!(
                (d.height - h).abs() < 1e-9 * h.abs(),
                "{} against {h}",
                d.height
            );
            let mut worst = 0.0f64;
            for i in 0..=50 {
                for j in 0..72 {
                    let (r, a) = (f64::from(i), f64::from(j) * PI / 36.0);
                    let want = h * (0..=contact).map(|_| 1.0 - r * r / 2500.0).product::<f64>();
                    worst = worst.max((over(&d, [r * cos(a), r * sin(a)]) - want).abs());
                }
            }
            assert!(
                worst < close * h.abs(),
                "k {contact}, crown {crown}: {:e} of H off",
                worst / h.abs()
            );
        }
    }
}

/// On every shape the dome stays on the loop, touches the plane along it, rises to exactly the
/// crown's height and no higher, and has no waves: along any straight line from the inside to the
/// loop it bends down first and then, once, up into the plane (its second derivative changes sign
/// once). The bound on that derivative leaves out rounding about its zeros.
#[test]
fn a_dome_follows_its_loop_and_has_no_waves() {
    for (name, sides, [start, end]) in shapes() {
        for crown in [-0.5, 1.0] {
            let d = dome(&sides, 1e-4, crown, 1).unwrap();
            let h = d.height;
            assert!(
                d.deviation <= 1e-4,
                "{name}: {:e} off the loop",
                d.deviation
            );
            assert_eq!(crown.signum(), h.signum());
            let mut highest = 0.0f64;
            for side in &sides {
                for i in 0..24 {
                    let rim = side((f64::from(i) + 0.37) / 24.0);
                    let middle = [rim[0].clamp(start[0], end[0]), start[1]];
                    let off = over(&d, rim).abs();
                    assert!(
                        off <= 2e-4,
                        "{name}, crown {crown}: {off:e} off the loop at {rim:?}"
                    );
                    let at = |s: f64| [0, 1].map(|k| middle[k] + (rim[k] - middle[k]) * s);
                    let n = 200;
                    let heights: Vec<f64> = (0..=n)
                        .map(|s| over(&d, at(f64::from(s) / f64::from(n))) / h)
                        .collect();
                    highest = heights.iter().copied().fold(highest, f64::max);
                    // Tangent to the plane: the last two hundredths rise with the square of the
                    // distance from the loop.
                    assert!(
                        heights[196] < 0.02,
                        "{name}: {} close to the loop",
                        heights[196]
                    );
                    let bend: Vec<f64> = heights
                        .windows(3)
                        .map(|w| w[0] - 2.0 * w[1] + w[2])
                        .collect();
                    let most = bend.iter().fold(0.0f64, |m, b| m.max(b.abs()));
                    let signs: Vec<bool> = bend
                        .iter()
                        .filter(|b| b.abs() > 5e-3 * most)
                        .map(|b| *b > 0.0)
                        .collect();
                    let turns = signs.windows(2).filter(|w| w[0] != w[1]).count();
                    assert!(
                        turns == 1,
                        "{name}, crown {crown}: bends {turns} times to {rim:?}"
                    );
                }
            }
            assert!(
                highest <= 1.0 + 1e-9,
                "{name}: rises to {highest} of its height"
            );
            // Past the loop, over the rest of its box, the surface does not run away (unheld, it
            // reached 5000 times the dome's height in the slanted box's corners).
            let rim: Vec<[f64; 2]> = sides
                .iter()
                .flat_map(|side| (0..48).map(|i| side(f64::from(i) / 48.0)))
                .collect();
            let [us, vs] = [ParamAxis::U, ParamAxis::V].map(|a| d.surface.knot_vector(a).domain());
            let mut past: f64 = 0.0;
            for i in 0..=60 {
                for j in 0..=60 {
                    let f = |i: i32| f64::from(i) / 60.0;
                    let u = (us.min() + (us.max() - us.min()) * f(i)).min(us.max());
                    let v = (vs.min() + (vs.max() - vs.min()) * f(j)).min(vs.max());
                    let p = at(&d, [u, v]);
                    if !inside(&rim, [p.x, p.y]) {
                        past = past.max((p.z / h).abs());
                    }
                }
            }
            assert!(past > 0.0, "{name}: no point past the loop");
            assert!(
                past < 0.5,
                "{name}, crown {crown}: up to {past} high past the loop"
            );
        }
    }
}

/// Over a rectangle the dome is centred: 1.02 times the diagonal of the box seen along the
/// rectangle's own diagonal gives its size. For the square of side 20 that box is 20sqrt 2 each way,
/// so the size is 40.8; the highest point is over the centre, and the dome has the square's
/// symmetries.
#[test]
fn a_dome_over_a_square_is_centred_and_symmetric() {
    let square = polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]);
    let d = dome(&square, 1e-4, 0.5, 1).unwrap();
    assert!((d.height - 20.4).abs() < 1e-9);
    assert!((over(&d, [10.0, 10.0]) - 20.4).abs() < 1e-9);
    for (x, y) in [(3.0, 1.0), (7.0, 4.0), (1.0, 9.0)] {
        let here = over(&d, [10.0 + x, 10.0 + y]);
        for [a, b] in [[-x, y], [x, -y], [y, x], [-y, -x]] {
            assert!((over(&d, [10.0 + a, 10.0 + b]) - here).abs() < 1e-6 * 20.4);
        }
    }
}

/// A large triangle is a dome whichever way it is turned (#37200), whichever line it starts with and
/// whichever way round it runs: half of its box is empty, and where nothing held `phi` there,
/// rounding chose whether the finest grid could be solved.
/// The equilateral triangle's `phi` is the product of the distances to its sides, over twice its
/// height, so the dome is (27 d1 d2 d3 / t^3)^2 of its height, t the triangle's height, 1.5 R.
#[test]
fn a_large_triangle_is_a_dome_at_every_turn() {
    let r = 300.0;
    // At 30 degrees the coarser grid came out from two of the six orders.
    let orders = [(1, false), (2, false), (0, true), (1, true), (2, true)];
    let asked = [0.0, 7.0, 30.0, 60.0, 90.0]
        .map(|turn| (turn, 0.12, (0, false)))
        .into_iter()
        .chain([0.0, 30.0, 60.0].map(|turn| (turn, 0.5, (0, false))))
        .chain(orders.map(|order| (30.0, 0.12, order)));
    for (degrees, crown, (start, back)) in asked {
        let out = |k: usize| PI * (degrees / 180.0 + 2.0 * k as f64 / 3.0);
        let corner = |k: usize| {
            let k = (if back { start + 3 - k } else { start + k }) % 3;
            [r * cos(out(k)), r * sin(out(k))]
        };
        let d = dome(&polygon(&[corner(0), corner(1), corner(2)]), 6e-4, crown, 1).unwrap();
        for i in 0..12 {
            for rho in [0.0, 40.0, 90.0, 140.0] {
                let a = PI * f64::from(i) / 6.0;
                let q = [rho * cos(a), rho * sin(a)];
                // The side opposite corner k is r/2 from the centre, on the corner's far side.
                let share: f64 = (0..3)
                    .map(|k| (r / 2.0 + (q[0] * cos(out(k)) + q[1] * sin(out(k)))) / (r / 2.0))
                    .product();
                let off = (over(&d, q) / d.height - share * share).abs();
                assert!(
                    off < 1e-3,
                    "turned {degrees}, crown {crown}, from {start}, back {back}: {off:e} of the \
                     height off at {q:?}"
                );
            }
        }
    }
}

/// Over a long strip the dome is level along the middle and `(1 - (2y / w)^2)^2` of its height across
/// it, but near the ends. The grid has at most 128 cells along, so they get ever longer than wide:
/// past a point the dome rises and falls along the strip, and it is refused, not handed out.
#[test]
fn a_strip_has_a_level_dome_or_none() {
    for (width, close) in [(10.0, 1e-3), (4.0, 1e-3), (2.0, 2e-3), (1.0, 0.03)] {
        let sides = polygon(&[[0.0, 0.0], [100.0, 0.0], [100.0, width], [0.0, width]]);
        let d = dome(&sides, 1e-4, 0.1, 1).unwrap();
        for i in 0..=20 {
            let x = 30.0 + 2.0 * f64::from(i);
            for y in [-0.3, -0.15, 0.0, 0.2, 0.35] {
                let across = 1.0 - 4.0 * y * y;
                let off = (over(&d, [x, (0.5 + y) * width]) / d.height - across * across).abs();
                assert!(
                    off < close,
                    "{width} wide: {off:e} of the height off at {x}, {y}"
                );
            }
        }
    }
    // 0.64 wide, the dome is a tenth off only once it is brought to its height.
    for width in [0.64, 0.5, 0.2, 0.1] {
        let sides = polygon(&[[0.0, 0.0], [100.0, 0.0], [100.0, width], [0.0, width]]);
        let refused = dome(&sides, 1e-4, 0.1, 1).unwrap_err();
        assert!(
            matches!(
                refused,
                PatchError::Unsupported(PatchUnsupported::MatchShort { deviation, .. })
                    if deviation > 1e-4
            ),
            "{width} wide: {refused:?}"
        );
    }
}

/// The dome moves and scales with its loop, and runs of the loop the other way round give the
/// same dome.
#[test]
fn a_dome_moves_and_scales_with_its_loop() {
    let (_, sides, _) = shapes().remove(1);
    let base = dome(&sides, 1e-4, 0.25, 1).unwrap();
    let axis = Vec3::new(1.0, -2.0, 0.5).normalized().unwrap().as_vec();
    let (c, s) = (cos(0.9), sin(0.9));
    for scale in [100.0, 0.01] {
        let turn = |p: Vec3| p * c + axis.cross(p) * s + axis * (axis.dot(p) * (1.0 - c));
        let shift = Vec3::new(30.0, -12.0, 7.0);
        let place = |p: Vec3| Point3::new(0.0, 0.0, 0.0) + (turn(p) + shift) * scale;
        let point = |k: usize, t: f64| {
            let [x, y] = sides.get(3 - k)?(1.0 - t);
            Some(place(Vec3::new(x, y, 0.0)))
        };
        let moved = placed(4, &point, 1e-4 * scale, 0.25, 1).unwrap();
        let up = turn(Vec3::new(0.0, 0.0, 1.0)).dot(moved.normal).signum();
        // Run the other way, and seen from the other side where the normal turned over.
        assert_eq!(
            moved.counter_clockwise,
            base.counter_clockwise != (up > 0.0)
        );
        for q in [[10.0, 0.0], [40.0, 10.0], [-25.0, -8.0], [15.0, 30.0]] {
            let p = place(Vec3::new(q[0], q[1], 0.0)) - moved.origin;
            let there = at(&moved, [p.dot(moved.axes[0]), p.dot(moved.axes[1])]);
            let want = place(Vec3::new(q[0], q[1], up * over(&base, q)));
            let gap = (there - want).length() / scale;
            assert!(
                gap < 1e-3 * base.height,
                "scale {scale}, {q:?}: {gap:e} apart"
            );
        }
    }
}

/// A plane's frame: its origin and its two axes.
type Placed = (Point3, Vec3, Vec3);

/// The dome of crown 0.5 over the polygon `corners` on `plane`, given from its line `start`, the
/// other way round where `back`. Each line is stored once, from its first corner, and read from its
/// other end where the loop runs back, as a body's edges are: the corner two lines share then comes
/// out of either, and the two readings may differ in the last bit.
fn given(corners: &[[f64; 2]], plane: Placed, start: usize, back: bool) -> LoopDome {
    let m = corners.len();
    let (o, x, y) = plane;
    let at = |k: usize| o + x * corners[k % m][0] + y * corners[k % m][1];
    let lines: Vec<Line> = (0..m)
        .map(|k| Line::new(at(k), at(k + 1) - at(k)).unwrap())
        .collect();
    let point = |k: usize, t: f64| {
        Some(if back {
            lines[(start + 2 * m - 1 - k) % m].point(1.0 - t)
        } else {
            lines[(start + k) % m].point(t)
        })
    };
    placed(m, &point, 1e-4, 0.5, 1).unwrap()
}

/// How far the dome stands off `plane` along `up` over each of `places`.
fn heights(d: &LoopDome, (o, x, y): Placed, up: Vec3, places: &[[f64; 2]]) -> Vec<f64> {
    let stands = |q: &[f64; 2]| {
        let p = o + x * q[0] + y * q[1];
        let from = p - d.origin;
        (at(d, [from.dot(d.axes[0]), from.dot(d.axes[1])]) - p).dot(up)
    };
    places.iter().map(stands).collect()
}

/// PF14213: on a plane whose normal has two or three parts of one size the first of them decides
/// the side, not rounding: a rectangle has one dome from each of its lines, both ways round, on
/// the six planes at 45 degrees and the four with three equal parts, at two origins. Its middle
/// stands at the crown's height (the loop's size is measured along the diagonal to its farthest
/// corner), and it is the dome the rectangle has on the level plane.
#[test]
fn a_rectangle_has_one_dome_on_planes_whose_normals_parts_tie() {
    let corners = [[-17.1, -21.3], [22.9, -21.3], [22.9, 26.2], [-17.1, 26.2]];
    let places = [[2.9, 2.45], [-10.0, -12.0], [15.0, 8.0], [1.0, 20.0]];
    let level = (Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y);
    let want = heights(&given(&corners, level, 0, false), level, Vec3::Z, &places);
    let diagonal = scx_num::fmath::hypot(40.0, 47.5);
    let high = 0.5 * 1.02 * scx_num::fmath::hypot(diagonal, 2.0 * 40.0 * 47.5 / diagonal);
    assert!((want[0] - high).abs() < 1e-3 * high, "{want:?} for {high}");
    let normals = [
        [1.0, 1.0, 0.0],
        [1.0, -1.0, 0.0],
        [1.0, 0.0, 1.0],
        [1.0, 0.0, -1.0],
        [0.0, 1.0, 1.0],
        [0.0, 1.0, -1.0],
        [1.0, 1.0, 1.0],
        [1.0, 1.0, -1.0],
        [1.0, -1.0, 1.0],
        [1.0, -1.0, -1.0],
    ];
    let mut turned = Vec::new();
    for n in normals {
        let up = Vec3::new(n[0], n[1], n[2]).normalized().unwrap().as_vec();
        // Level in y where the normal allows it, as in the issue: its plane is (1, 0, -1)'s.
        let x = if n[1] == 0.0 {
            Vec3::Y
        } else {
            up.cross(Vec3::Y).normalized().unwrap().as_vec()
        };
        for o in [Point3::new(3.7, -1.3, 2.9), Point3::new(41.3, 7.9, -15.1)] {
            let plane = (o, x, up.cross(x));
            for start in 0..4 {
                for back in [false, true] {
                    let d = given(&corners, plane, start, back);
                    let got = heights(&d, plane, up, &places);
                    let apart = got.iter().zip(&want).map(|(a, b)| (a - b).abs());
                    let apart = apart.fold(0.0, f64::max);
                    if apart > 1e-6 * high || d.counter_clockwise == back {
                        turned.push(format!("{n:?} {o:?} from {start}, back {back}: {got:?}"));
                    }
                }
            }
        }
    }
    assert!(turned.is_empty(), "{} of 160: {turned:#?}", turned.len());
}

/// Parts of the normal within 1e-9 of each other, relative, count as equal, so the side changes
/// where a plane tilts past that. On either side of that edge, near the origin, far from it and
/// mirrored, a rectangle has one dome from each of its lines, both ways round.
#[test]
fn a_rectangle_has_one_dome_on_either_side_of_where_the_tie_ends() {
    let corners = [[-17.1, -21.3], [22.9, -21.3], [22.9, 26.2], [-17.1, 26.2]];
    let places = [[2.9, 2.45], [-10.0, -12.0]];
    let mut wrong = Vec::new();
    for (ox, mirror) in [(3.7, 1.0), (9e6 + 3.7, 1.0), (3.7, -1.0), (9e6 + 3.7, -1.0)] {
        for e in [0.0, 0.99999e-9, 1e-9, 1.00001e-9, 1.25e-9, 1e-8] {
            let n = Vec3::new(mirror, -1.0 - e, 0.0).normalized().unwrap();
            let n = n.as_vec();
            let plane = (
                Point3::new(mirror * ox, -1.3, 2.9),
                Vec3::Z,
                n.cross(Vec3::Z),
            );
            let first = heights(&given(&corners, plane, 0, false), plane, n, &places);
            // Near the origin rounding is far smaller than what the planes lie off the edge.
            // Mirrored, both parts have one sign, and the first is negative with the second.
            let up = mirror > 0.0 && e < 1e-9;
            if ox < 10.0 && e != 1e-9 && (first[0] > 0.0) != up {
                wrong.push(format!("{ox} {mirror} {e:e}: {first:?}"));
            }
            for (start, back) in (0..4).flat_map(|k| [(k, false), (k, true)]) {
                let got = heights(&given(&corners, plane, start, back), plane, n, &places);
                if got.iter().zip(&first).any(|(a, b)| (a - b).abs() > 1e-5) {
                    wrong.push(format!(
                        "{ox} {mirror} {e:e} from {start}, back {back}: {got:?}, not {first:?}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} of 192: {wrong:#?}", wrong.len());
}

/// The tilts on either side of where the tie ends, found for each place: the two neighbouring ones
/// between which the side changes for the loop given from its first line. From every line and both
/// ways round the side is the same at each, though the corners' readings differ by rounding.
/// The first is the tilt and place at which the loop run back rose to the other side.
#[test]
fn a_rectangle_keeps_its_side_at_the_last_tilt_that_counts_as_equal() {
    let corners = [[-17.1, -21.3], [22.9, -21.3], [22.9, 26.2], [-17.1, 26.2]];
    let middle = [[2.9, 2.45]];
    let height = |ox: f64, e: f64, start: usize, back: bool| {
        let n = Vec3::new(1.0, -1.0 - e, 0.0).normalized().unwrap();
        let n = n.as_vec();
        let plane = (Point3::new(ox, -1.3, 2.9), Vec3::Z, n.cross(Vec3::Z));
        heights(&given(&corners, plane, start, back), plane, n, &middle)[0]
    };
    let mut tilts = vec![(-66.3, 1.000_001_303_985_698e-9)];
    for ox in [-66.3, 3.7, 41.3, 812.9, -4.1e5, 9e6] {
        let (mut near, mut off) = (0.0, 1e-8);
        assert!(height(ox, near, 0, false) > 0.0 && height(ox, off, 0, false) < 0.0);
        loop {
            let e = 0.5 * (near + off);
            if e <= near || e >= off {
                break;
            }
            if height(ox, e, 0, false) > 0.0 {
                near = e;
            } else {
                off = e;
            }
        }
        tilts.extend([(ox, near), (ox, off)]);
    }
    let mut wrong = Vec::new();
    for (ox, e) in tilts {
        let first = height(ox, e, 0, false);
        for (start, back) in (0..4).flat_map(|k| [(k, false), (k, true)]) {
            let got = height(ox, e, start, back);
            if (got - first).abs() > 1e-5 {
                wrong.push(format!(
                    "{ox} {e:e} from {start}, back {back}: {got}, not {first}"
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
}

/// A triangle with no obtuse angle has three boxes of one size. One of them is taken whichever
/// line the loop starts with and whichever way round it runs, and the same grid, so the dome is
/// the same, on the level plane and on planes whose normals' parts tie. The finest grid's
/// equations once had an answer for some of the orders and none for others.
#[test]
fn a_triangle_has_one_dome_from_every_line_and_both_ways_round() {
    let root = 300.0_f64.sqrt();
    let scalene = [[0.0, 0.0], [30.0, 0.0], [11.0, 24.0]];
    let equilateral = [[20.0, 0.0], [-10.0, root], [-10.0, -root]];
    let mut wrong = Vec::new();
    for corners in [scalene, equilateral] {
        // The middle, and a place towards each corner.
        let places = [[1, 1, 1], [3, 1, 1], [1, 3, 1], [1, 1, 3]].map(|w: [i32; 3]| {
            let all = f64::from(w.iter().sum::<i32>());
            [0, 1].map(|d| (0..3).map(|k| f64::from(w[k]) * corners[k][d]).sum::<f64>() / all)
        });
        let mut level = None;
        for o in [Point3::new(0.0, 0.0, 0.0), Point3::new(3.7, -1.3, 2.9)] {
            for (n, x) in [
                (Vec3::Z, Vec3::X),
                (Vec3::X, Vec3::Y),
                (Vec3::Y, Vec3::Z),
                (Vec3::new(1.0, 0.0, 1.0), Vec3::Y),
                (Vec3::new(1.0, 1.0, 0.0), Vec3::Z),
            ] {
                let n = n.normalized().unwrap().as_vec();
                let plane = (o, x, n.cross(x));
                let mut first = None;
                for (start, back) in (0..3).flat_map(|k| [(k, false), (k, true)]) {
                    let d = given(&corners, plane, start, back);
                    let got = (d.spans, heights(&d, plane, n, &places));
                    let (spans, high) = first.get_or_insert_with(|| got.clone());
                    let level = level.get_or_insert_with(|| high.clone());
                    let apart = |from: &[f64]| {
                        got.1
                            .iter()
                            .zip(from)
                            .map(|(a, b)| (a - b).abs())
                            .fold(0.0, f64::max)
                    };
                    // From one order to the next on a plane, and against the level plane, where
                    // another of the equal boxes may be taken: two fits, each close to the dome.
                    if got.0 != *spans || apart(high) > 1e-6 || apart(level) > 5e-3 {
                        wrong.push(format!(
                            "{corners:?} {n:?} {o:?} from {start}, back {back}: {:?} {:e} {:e}",
                            got.0,
                            apart(high),
                            apart(level)
                        ));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} of 120: {wrong:#?}", wrong.len());
}

/// Loops with a corner that points inward: the pin's (#38384, #39248), one of issue #4936, and an L.
/// The angle the corner opens to inside is beside each; `a` and `b` the steps from it to its
/// neighbours, it is 360 degrees less `atan2(|a x b|, a . b)`.
fn inward_loops() -> Vec<(&'static str, Vec<[f64; 2]>)> {
    vec![
        // 199.5 degrees
        (
            "shallow",
            vec![[0.0, 0.0], [40.0, 0.0], [15.94, 17.202], [0.0, 40.0]],
        ),
        // 213.4
        (
            "narrow",
            vec![[0.0, 0.0], [47.17, -13.63], [8.04, 5.15], [-8.92, 33.42]],
        ),
        // 275.0
        (
            "arrow",
            vec![[0.0, 0.0], [60.0, 10.0], [15.0, 12.0], [20.0, 50.0]],
        ),
        // 250.0
        (
            "deep",
            vec![[0.0, 0.0], [40.0, 0.0], [6.0, 6.0], [0.0, 40.0]],
        ),
        // 231.3
        (
            "rippled",
            vec![[34.0, -4.0], [-22.0, 8.0], [-7.0, -15.0], [7.0, -1.0]],
        ),
        // 257.9
        (
            "thin",
            vec![[-19.0, 16.0], [-15.0, -12.0], [-15.5, 13.0], [12.0, 19.5]],
        ),
        // 213.7
        (
            "issue",
            vec![[-15.0, 15.0], [10.0, 10.0], [-10.0, -25.0], [-30.0, 30.0]],
        ),
        // 270
        (
            "L",
            vec![
                [0.0, 0.0],
                [40.0, 0.0],
                [40.0, 18.0],
                [18.0, 18.0],
                [18.0, 40.0],
                [0.0, 40.0],
            ],
        ),
    ]
}

/// A dome over a loop with an inward corner is one smooth rise. Along a line from its highest point
/// to the loop that stays inside, it bends down and then up: its second derivative changes sign
/// once. A line that passes close by the inward corner, or runs down a narrow arm, bends once more
/// each way, and rounding may add as much again: 5 in all (the ripples bent up to 25 times). The
/// surface never turns over, and as `phi` is above zero all over the inside, what lies below the
/// loop is what the fit is off by.
#[test]
fn a_dome_with_an_inward_corner_has_no_ripples() {
    for (name, corners) in inward_loops() {
        let sides = polygon(&corners);
        let d = dome(&sides, 5e-5, 0.05, 1).unwrap();
        assert!(d.deviation <= 5e-5, "{name}: {:e}", d.deviation);
        let h = d.height;
        let low = |k: usize| corners.iter().map(|c| c[k]).fold(f64::INFINITY, f64::min);
        let (mut top, mut lowest) = ((0.0, [0.0; 2]), 0.0f64);
        for (i, j) in (0..25_600).map(|k| (k % 160, k / 160)) {
            let q = [
                low(0) + (f64::from(i) + 0.5) * 0.4,
                low(1) + (f64::from(j) + 0.5) * 0.4,
            ];
            if inside(&corners, q) {
                let z = over(&d, q);
                lowest = lowest.min(z);
                if z > top.0 {
                    top = (z, q);
                }
            }
        }
        assert!(
            lowest > -7e-5 * h,
            "{name}: {:e} of its height below the loop",
            -lowest / h
        );
        let mut lines = 0;
        for side in &sides {
            for i in 0..24 {
                let rim = side((f64::from(i) + 0.37) / 24.0);
                let at = |s: f64| [0, 1].map(|k| top.1[k] + (rim[k] - top.1[k]) * s);
                if !(1..100).all(|s| inside(&corners, at(f64::from(s) / 100.0))) {
                    continue;
                }
                lines += 1;
                let heights: Vec<f64> = (0..=200)
                    .map(|s| over(&d, at(f64::from(s) / 200.0)) / h)
                    .collect();
                let bend: Vec<f64> = heights
                    .windows(3)
                    .map(|w| w[0] - 2.0 * w[1] + w[2])
                    .collect();
                let most = bend.iter().fold(0.0f64, |m, b| m.max(b.abs()));
                let signs: Vec<bool> = bend
                    .iter()
                    .filter(|b| b.abs() > 5e-3 * most)
                    .map(|b| *b > 0.0)
                    .collect();
                let turns = signs.windows(2).filter(|w| w[0] != w[1]).count();
                assert!(turns <= 5, "{name}: bends {turns} times to {rim:?}");
            }
        }
        assert!(lines > 24, "{name}: {lines} lines");
    }
}

/// Issue #4936: a loop with an inward corner has one dome from each of its lines, both ways round,
/// on the level plane, at 40 degrees and at 45. The last loop has points of the grid on it, which
/// rounding put inside or past it. One plane isn't compared with another: the last loop has three
/// boxes of one size, the plane's axes choose among them, and its dome differs by 7 % between them.
#[test]
fn a_loop_with_an_inward_corner_has_one_dome() {
    let mut loops = inward_loops();
    loops.retain(|(name, _)| ["issue", "L"].contains(name));
    loops.push((
        "on the grid",
        vec![[-7.1, 3.3], [32.9, 23.3], [-7.1, 43.3], [12.9, 23.3]],
    ));
    let tilted = |a: f64| {
        let o = Point3::new(3.7, -1.3, 2.9);
        (o, Vec3::Y, Vec3::new(sin(a), 0.0, cos(a)))
    };
    let level = (Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y);
    for (name, corners) in loops {
        let places: Vec<[f64; 2]> = (0..1600)
            .map(|k| (k % 40, k / 40))
            .map(|(i, j)| [-39.3 + 2.1 * f64::from(i), -39.3 + 2.1 * f64::from(j)])
            .filter(|q| inside(&corners, *q))
            .collect();
        // The smallest of the loops covers 400, 2.1 by 2.1 a place.
        assert!(places.len() > 75, "{name}: {} places", places.len());
        for (at, plane) in [level, tilted(PI * 40.0 / 180.0), tilted(PI / 4.0)]
            .into_iter()
            .enumerate()
        {
            let mut first: Option<Vec<f64>> = None;
            for (start, back) in (0..corners.len()).flat_map(|k| [(k, false), (k, true)]) {
                let d = given(&corners, plane, start, back);
                let stands = heights(&d, plane, d.normal, &places);
                let first = first.get_or_insert_with(|| stands.clone());
                let apart = stands
                    .iter()
                    .zip(first.iter())
                    .map(|(a, b)| (a - b).abs())
                    .fold(0.0, f64::max);
                assert!(
                    apart < 1e-6 * d.height,
                    "{name}, plane {at}, from {start}, back {back}: {apart:e} apart"
                );
            }
        }
    }
}

/// Where an inward corner lies on a limit that chooses the power of `phi`, the loop has one dome
/// both ways round: 1 degree past 180, where the corner begins to count, and 240 and 225 degrees,
/// where contact 1 and contact 2 take one power more. The corner was read from points that are
/// not the same to the last bit the other way round, and the dome stood 1.53 high or 2.24 over one
/// place. Each loop is turned to three positions, as the last bits differ from one to the next.
#[test]
fn a_corner_at_a_limit_has_one_dome_both_ways_round() {
    let dip = |opens: f64| -20.0 * sin(0.5 * (opens - PI)) / cos(0.5 * (opens - PI));
    for (dip, contact) in [
        (-0.174_547_356_576_658_76, 1),
        (dip(PI * 4.0 / 3.0 + 1e-6), 1),
        (dip(PI * 1.25 + 1e-6), 2),
    ] {
        for turn in [0.37, 1.0, 2.2] {
            let turned =
                |[x, y]: [f64; 2]| [x * cos(turn) - y * sin(turn), x * sin(turn) + y * cos(turn)];
            let corners = [
                [-20.0, -25.0],
                [20.0, -25.0],
                [20.0, 0.0],
                [0.0, dip],
                [-20.0, 0.0],
            ]
            .map(turned);
            let there = polygon(&corners);
            let back: Vec<Side> = polygon(&corners)
                .into_iter()
                .rev()
                .map(|side| -> Side { Box::new(move |t| side(1.0 - t)) })
                .collect();
            let [there, back] =
                [there, back].map(|sides| dome(&sides, 5e-5, 0.05, contact).unwrap());
            assert_eq!(there.spans, back.spans, "{dip}, turned by {turn}");
            for place in [[0.0, -8.0], [0.0, -16.0], [-12.0, -8.0], [9.0, -20.0]] {
                let [a, b] = [&there, &back].map(|d| over(d, turned(place)).abs());
                assert!(
                    (a - b).abs() < 1e-6 * there.height.abs(),
                    "{dip}, turned by {turn}, over {place:?}: {a} and {b}"
                );
            }
        }
    }
}

/// The corner (2, 2) leaves arms 2 wide and 40 long, under five cells of the finest grid across: no
/// dome follows that loop, and the refusal names the corner, 360 degrees less the
/// `atan2(1440, -152)` between its sides (38, -2) and (-2, 38).
#[test]
fn a_loop_no_dome_follows_for_its_inward_corner_says_so() {
    let slit = polygon(&[[0.0, 0.0], [40.0, 0.0], [2.0, 2.0], [0.0, 40.0]]);
    let refused = dome(&slit, 5e-5, 0.25, 1).unwrap_err();
    assert_eq!(refused.name(), "patch_inward_corner");
    let PatchError::Unsupported(PatchUnsupported::InwardCorner { angle, deviation }) = refused
    else {
        panic!("{refused}")
    };
    let wanted = 2.0 * PI - atan2(1440.0, -152.0);
    assert!((angle - wanted).abs() < 1e-9, "{angle} for {wanted}");
    assert!(deviation > 5e-5);
}

/// The grids a loop with an inward corner is tried on are paid for before they are made, and the
/// stop is heard at the start and while the loop is read.
#[test]
fn a_dome_with_an_inward_corner_pays_and_stops() {
    // Its corner opens to 230 degrees; it takes the grids of 48, 64 and 96 spans: 1, 4 and 16.
    let corners = [[0.0, 0.0], [12.68, 27.19], [-25.0, 2.0], [10.99, -23.56]];
    let sides = polygon(&corners);
    let read = AtomicUsize::new(0);
    let (from, stop) = (AtomicUsize::new(usize::MAX), Stop::new());
    let point = |k: usize, t: f64| {
        if read.fetch_add(1, Relaxed) + 1 >= from.load(Relaxed) {
            stop.set();
        }
        let [x, y] = sides.get(k)?(t);
        Some(Point3::new(x, y, 0.0))
    };
    let run = |budget: &mut Budget, stop: &Stop| {
        read.store(0, Relaxed);
        dome_loop(4, &point, 1e-4, 0.5, 1, budget, stop)
    };
    let mut whole = Budget::unlimited();
    run(&mut whole, &stop).unwrap();
    let (work, points) = (whole.used(), read.load(Relaxed));
    assert_eq!(work, 21);
    assert!(run(&mut Budget::new(work), &stop).is_ok());
    let short = run(&mut Budget::new(work - 1), &stop);
    assert!(matches!(short, Err(PatchError::Exhausted(_))));
    from.store(points, Relaxed);
    let stopped = run(&mut Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(PatchError::Stopped)));
    let stopped = run(&mut Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(PatchError::Stopped)));
}

#[test]
fn hostile_domes_are_refused() {
    let five = || {
        polygon(&[
            [10.0, 0.0],
            [3.0, 9.5],
            [-8.0, 5.9],
            [-8.0, -5.9],
            [3.0, -9.5],
        ])
    };
    for crown in [f64::NAN, f64::INFINITY, 3.01, -0.91] {
        assert!(dome(&five(), 1e-4, crown, 1).is_err());
    }
    for tol in [0.0, -1.0, f64::NAN] {
        assert!(dome(&five(), tol, 0.5, 1).is_err());
    }
    let one = |_: usize, _: f64| Some(Point3::new(1.0, 0.0, 0.0));
    assert!(dome(&[], 1e-4, 0.5, 1).is_err());
    assert!(placed(5, &|_, _| None, 1e-4, 0.5, 1).is_err());
    assert!(placed(5, &one, 1e-4, 0.5, 1).is_err());
    assert!(placed(1_000_000, &one, 1e-4, 0.5, 1).is_err());
    let eight = polygon(&[[0.0, 0.0], [10.0, 10.0], [10.0, 0.0], [0.0, 6.0]]);
    assert!(dome(&eight, 1e-4, 0.5, 1).is_err());
    let mut spent = Budget::new(0);
    let square = polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]);
    let point = |k: usize, t: f64| square.get(k).map(|s| Point3::new(s(t)[0], s(t)[1], 0.0));
    assert!(matches!(
        dome_loop(4, &point, 1e-4, 0.5, 1, &mut spent, &Stop::new()),
        Err(PatchError::Exhausted(_))
    ));
}
