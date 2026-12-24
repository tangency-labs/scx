// Written for solidcorex. Apache-2.0.
//! The case `two_ovals` (PF7701) against the integral of its section, worked from the two
//! ellipses' offset curves by no kernel: at the height `z` each outline stands `z tan(draft)`
//! inside its ellipse along the ellipse's normal, and the solid's section is the union of the
//! outlines still rising there.

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};
use scx_num::fmath;

const CASE: &str = include_str!("../cases/two_ovals.rhai");
const PI: f64 = core::f64::consts::PI;

/// Gauss-Legendre on `[-1, 1]`, 5 nodes: exact to degree 9.
const GAUSS: [(f64, f64); 5] = [
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

fn gauss(lo: f64, hi: f64, panels: u32, f: impl Fn(f64) -> f64) -> f64 {
    let step = (hi - lo) / f64::from(panels);
    (0..panels)
        .map(|i| {
            let mid = lo + (f64::from(i) + 0.5) * step;
            let part = |(x, w): &(f64, f64)| w * f(mid + 0.5 * step * x);
            0.5 * step * GAUSS.iter().map(part).sum::<f64>()
        })
        .sum()
}

fn halve(mut lo: f64, mut hi: f64, below: impl Fn(f64) -> bool) -> f64 {
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if below(m) { lo = m } else { hi = m }
    }
    0.5 * (lo + hi)
}

/// Half the width at `y` of the ellipse of semi-axes `a`, `b` about the origin moved in by `d`.
fn width([a, b]: [f64; 2], d: f64, y: f64) -> f64 {
    if y.abs() >= b - d {
        return 0.0;
    }
    let at = |t: f64| {
        let (s, c) = (fmath::sin(t), fmath::cos(t));
        let n = fmath::hypot(b * c, a * s);
        (a * c - d * b * c / n, b * s - d * a * s / n)
    };
    at(halve(-0.5 * PI, 0.5 * PI, |t| at(t).1 < y)).0
}

/// One solid of the case.
#[derive(Clone, Copy)]
struct Asked {
    draft: f64,
    ha: f64,
    lower: f64,
    /// A without its piece above B's top.
    cut: bool,
    /// Whether A and B are there.
    of: [bool; 2],
}

/// The section's area at `z`.
fn area(q: Asked, z: f64) -> f64 {
    let d = z * fmath::tan(q.draft.to_radians());
    let c = 7.5 - q.lower;
    let [a, b] = [q.of[0] && z < q.ha, q.of[1] && z < 20.0];
    let wa = |y: f64| width([10.0, 15.0], d, y);
    let wb = |y: f64| width([20.0, 7.5], d, y - c);
    // where the outlines cross: the sign of the widths' difference over a grid
    let apart = |y: f64| wa(y) - wb(y);
    let (lo, hi) = (-15.0 + d, 15.0 - d);
    let grid: Vec<f64> = (0..300)
        .map(|i| lo + (hi - lo) * (f64::from(i) + 0.5) / 300.0)
        .collect();
    let mut cross = Vec::new();
    for w in grid.windows(2) {
        if let &[p, q] = w
            && apart(p) * apart(q) < 0.0
        {
            let up = apart(p) < 0.0;
            cross.push(halve(p, q, |y| (apart(y) < 0.0) == up));
        }
    }
    let top = match cross.as_slice() {
        [_, top] if q.cut => *top,
        _ => f64::INFINITY,
    };
    let half = |y: f64| match (a, b) {
        (true, true) if y > top => wb(y),
        (true, true) => wa(y).max(wb(y)),
        (true, false) if y > top => wa(y).min(wb(y)),
        (true, false) => wa(y),
        (false, true) => wb(y),
        (false, false) => 0.0,
    };
    let mut ends = vec![lo, hi, c - 7.5 + d, c + 7.5 - d];
    ends.extend(cross);
    ends.sort_by(f64::total_cmp);
    let mut sum = 0.0;
    for w in ends.windows(2) {
        let &[p, q] = w else { continue };
        // y = middle - half cos t: the widths' square roots at their ends are smooth in t. An
        // oval that ends a little past the interval still bends sharply there: 12 panels hold it
        // to 1e-8 where 6 were 7e-6 off
        sum += gauss(0.0, PI, 12, |t| {
            half(0.5 * (p + q) - 0.5 * (q - p) * fmath::cos(t)) * 0.5 * (q - p) * fmath::sin(t)
        });
    }
    2.0 * sum
}

fn volume(q: Asked) -> f64 {
    let (low, high) = if q.ha < 20.0 {
        (q.ha, 20.0)
    } else {
        (20.0, q.ha)
    };
    let tops = match q.of {
        [true, true] => vec![0.0, low, high],
        [true, false] => vec![0.0, q.ha],
        _ => vec![0.0, 20.0],
    };
    tops.windows(2)
        .map(|w| match w {
            &[p, r] if r > p => gauss(p, r, 1, |z| area(q, z)),
            _ => 0.0,
        })
        .sum()
}

const DRAWN: Asked = Asked {
    draft: 0.0,
    ha: 10.0,
    lower: 0.0,
    cut: false,
    of: [true, true],
};

/// The integral against the areas with a closed form, and against the figures of the report the
/// case comes from (its own strips, and the volume of the part it was cut down from).
#[test]
fn the_integral_has_the_known_volumes() {
    let near = |q: Asked, want: f64, tol: f64| {
        let got = volume(q);
        assert!((got - want).abs() <= tol, "{got} for {want}");
    };
    near(
        Asked {
            of: [false, true],
            ..DRAWN
        },
        3000.0 * PI,
        1e-6,
    );
    near(
        Asked {
            of: [true, false],
            ..DRAWN
        },
        1500.0 * PI,
        1e-6,
    );
    near(DRAWN, 11845.9059, 1e-4);
    near(Asked { ha: 20.0, ..DRAWN }, 14267.0339, 1e-4);
    near(
        Asked {
            draft: 5.0,
            ..DRAWN
        },
        10224.0648,
        1e-4,
    );
    near(
        Asked {
            lower: 1.0,
            cut: true,
            ..DRAWN
        },
        11646.05523,
        1e-4,
    );
}

fn point(q: Asked, sketch: &str, walls: &str) -> Point {
    let show = match q.of {
        [true, true] => "both",
        [true, false] => "a",
        _ => "b",
    };
    let cap = if q.cut { "cut" } else { "whole" };
    let mut p = Point::new();
    for (k, v) in [("draft", q.draft), ("ha", q.ha), ("lower", q.lower)] {
        p.insert(k.to_string(), Value::Num(v));
    }
    for (k, v) in [
        ("sketch", sketch),
        ("show", show),
        ("cap", cap),
        ("walls", walls),
    ] {
        p.insert(k.to_string(), Value::Text(v.to_string()));
    }
    p
}

/// Every solid of the case that builds has the integral's volume: each oval alone at each lean
/// and place, cut by the other or not, and the joins.
#[test]
fn what_builds_has_the_volume_of_its_section() {
    let mut built = 0;
    for (draft, walls) in [(0.0, "each"), (0.0, "one"), (5.0, "each"), (-5.0, "each")] {
        for (lower, of, sketch) in [
            (0.0, [true, false], "one"),
            (0.0, [false, true], "one"),
            (1.0, [true, false], "two"),
            (0.0, [true, true], "one"),
            (0.0, [true, true], "two"),
        ] {
            let q = Asked {
                draft,
                lower,
                of,
                ..DRAWN
            };
            let case =
                load(CASE, &point(q, sketch, walls)).unwrap_or_else(|e| panic!("{}", e.message));
            let report = run(&case, &[Mode::Sample]);
            let Some(m) = report.modes.first() else {
                panic!("no mode");
            };
            // a refusal is the points' to record (`two_ovals.points`)
            let Some((got, _)) = m.volume else {
                assert_eq!(of, [true, true], "{m:?}");
                continue;
            };
            built += 1;
            let want = volume(q);
            // a wall's net is within a tenth of the resolution (1e-5 mm) of it, an area of at
            // most 2,500 mm^2
            assert!((got - want).abs() <= 2.5e-3, "{got} for {want}: {m:?}");
        }
    }
    assert!(built >= 16, "{built}");
}
