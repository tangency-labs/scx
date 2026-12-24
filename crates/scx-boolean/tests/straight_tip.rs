// Written for solidcorex. Apache-2.0.
//! PF7302: a slab whose top corner stands `2e-5` or `5e-5` past the line where its top crosses a rod or
//! a ball, the two straight edges at the corner crossing that line a little further on.
//!
//! The slab is 1 high, its corner at `(0, tip)`: its left edge falls from there at slope 0.1, its right
//! edge rises at 0.1 (one crossing) or falls (a wedge's tip, two). The rod, about a line along x, and the
//! ball, both of radius `r`, have undersides that pass `y = 0` at `z = 1` with the slope `lean`. The
//! corner is within the coincidence of the tool, so an edge from it was read as meeting the tool at the
//! corner alone: the section was cut `tip` off its own line (`FacesCross`) or not at all
//! (`Defect(Trace)`), where the pin has a vertex at each crossing.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude, sphere};

/// The slab's lower edge and its half width.
const DOWN: f64 = -1.5;
const HALF: f64 = 2.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The slab's outline, `rise` the slope of its right edge from the corner.
fn outline(tip: f64, rise: f64) -> [[f64; 2]; 5] {
    [
        [0.0, tip],
        [-HALF, tip - 0.1 * HALF],
        [-HALF, DOWN],
        [HALF, DOWN],
        [HALF, tip + rise * HALF],
    ]
}

fn slab(tip: f64, rise: f64, doc: Document) -> Brep {
    let at = outline(tip, rise).map(|[x, y]| Point2::new(x, y));
    let sides = (0..5)
        .map(|i| Segment::line(at[i], at[(i + 1) % 5]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::ZERO, mm(1.0));
    extrude(&region, &up, span, &doc).unwrap().body
}

/// `f` over `[a, b]` by the tanh-sinh rule, which square roots at the ends do not spoil.
fn integral(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let step = 1.0 / 32.0;
    let at = |k: i32| {
        let t = f64::from(k) * step;
        let u = FRAC_PI_2 * fmath::sinh(t);
        let weight = FRAC_PI_2 * fmath::cosh(t) / (fmath::cosh(u) * fmath::cosh(u));
        weight * f(mid + half * fmath::tanh(u))
    };
    half * step * (-128..=128).map(at).sum::<f64>()
}

/// The volume common to the slab and the tool whose middle is `(y, z)`: over each `y` of the slab's
/// top under the tool, the area between the slab's sides and under `z = 1`.
fn common(ball: bool, r: f64, [yc, zc]: [f64; 2], tip: f64, rise: f64) -> f64 {
    let deep = zc - 1.0;
    let slice = |y: f64| {
        let left = (-10.0 * (tip - y)).max(-HALF);
        let right = if rise < 0.0 {
            ((y - tip) / rise).min(HALF)
        } else {
            HALF
        };
        // The tool's section across y: a circle of this square radius, or the rod's flat underside.
        let square = r * r - (y - yc) * (y - yc);
        let above = square - deep * deep;
        if above <= 0.0 || right <= left {
            return 0.0;
        }
        if !ball {
            return (square.sqrt() - deep) * (right - left);
        }
        let (lo, hi) = (left.max(-above.sqrt()), right.min(above.sqrt()));
        let area = |x: f64| {
            let root = (square - x * x).max(0.0).sqrt();
            0.5 * (x * root + square * fmath::atan2(x, root)) - deep * x
        };
        if hi > lo { area(hi) - area(lo) } else { 0.0 }
    };
    // Where a bound of the slice changes: the slab's bends, the ball's rim on the top, and where that
    // rim meets the slab's sides, x = +-2, and its sloping edges.
    let reach = |x: f64| r * r - deep * deep - x * x;
    let mut cuts = vec![0.0, tip - 0.1 * HALF, DOWN];
    if ball && reach(HALF) > 0.0 {
        cuts.extend([yc - reach(HALF).sqrt(), yc + reach(HALF).sqrt()]);
    }
    if ball {
        // The rim `x^2 + (y - yc)^2 = reach(0)` with an edge falling from the corner, `x = 10 (tip - y)`:
        // both do on the left, and on the right where that edge falls.
        let (half, last) = (100.0 * tip + yc, 100.0 * tip * tip + yc * yc - reach(0.0));
        let root = (half * half - 101.0 * last).sqrt();
        cuts.extend([(half - root) / 101.0, (half + root) / 101.0]);
    }
    let low = DOWN.max(yc - reach(0.0).sqrt());
    cuts.push(low);
    cuts.retain(|y| (low..=0.0).contains(y));
    cuts.sort_by(f64::total_cmp);
    cuts.windows(2).map(|w| integral(&slice, w[0], w[1])).sum()
}

#[test]
fn a_corner_just_past_a_curved_face_is_cut_where_its_edges_cross_the_face() {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut wrong = Vec::new();
    for (r, lean) in [(10.0, 0.1), (40.0, 0.05)] {
        let n = (1.0_f64 + lean * lean).sqrt();
        let middle = [-r * lean / n, 1.0 + r / n];
        let along_x = |x: f64| Point3::new(x, middle[0], middle[1]);
        let rod = Frame::new(along_x(-3.0), Vec3::X, Vec3::Z).unwrap();
        let rod = cylinder(&rod, mm(r), mm(6.0), &doc).unwrap().body;
        let ball = Frame::new(along_x(0.0), Vec3::Z, Vec3::X).unwrap();
        let ball = sphere(&ball, mm(r), &doc).unwrap().body;
        for (tip, rise) in [(2e-5, 0.1), (2e-5, -0.1), (5e-5, 0.1), (5e-5, -0.1)] {
            let base = slab(tip, rise, doc);
            let p = outline(tip, rise);
            let area = 0.5
                * (0..5)
                    .map(|i| p[i][0] * p[(i + 1) % 5][1] - p[(i + 1) % 5][0] * p[i][1])
                    .sum::<f64>()
                    .abs();
            for (kind, tool, whole) in [
                ("rod", &rod, PI * r * r * 6.0),
                ("ball", &ball, 4.0 / 3.0 * PI * r * r * r),
            ] {
                let both = common(kind == "ball", r, middle, tip, rise);
                for (name, a, b, op, want) in [
                    ("common", &base, tool, BooleanOp::Intersect, both),
                    ("tool, common", tool, &base, BooleanOp::Intersect, both),
                    (
                        "slab less tool",
                        &base,
                        tool,
                        BooleanOp::Subtract,
                        area - both,
                    ),
                    (
                        "tool less slab",
                        tool,
                        &base,
                        BooleanOp::Subtract,
                        whole - both,
                    ),
                    ("union", &base, tool, BooleanOp::Union, area + whole - both),
                    (
                        "tool, union",
                        tool,
                        &base,
                        BooleanOp::Union,
                        area + whole - both,
                    ),
                ] {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let at = format!("{kind} r {r} tip {tip:e} rise {rise} {proofs:?} {name}");
                        let set = Settings::new().with_proofs(proofs);
                        let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
                        let body = match boolean(a, b, op, &mut cx) {
                            Ok(done) => done.body,
                            Err(e) => {
                                wrong.push(format!("{at}: {e:?}"));
                                continue;
                            }
                        };
                        let set = Settings::new();
                        let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
                        let full = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
                        if !(full.is_clean() && full.undecided.is_empty()) {
                            wrong.push(format!("{at}: {:?} {:?}", full.list, full.undecided));
                        }
                        let accuracy = RelAccuracy::new(1e-12).unwrap();
                        let mut budget = Budget::unlimited();
                        let got =
                            scx_mass::volume(&body, accuracy, &mut scratch, &mut budget, &stop)
                                .unwrap()
                                .value;
                        if (got - want).abs() > 1e-12 + 1e-12 * want {
                            wrong.push(format!("{at}: volume {got}, not {want}"));
                        }
                        // A vertex at each crossing of the line by the slab's edges, 10 tips from
                        // the corner; the common part does not hold the corner.
                        let has = |x: f64, y: f64| {
                            body.vertices().any(|v| {
                                let q = v.point();
                                (q - Point3::new(x, y, 1.0)).length() < 3e-6
                            })
                        };
                        let crossed = has(-10.0 * tip, 0.0) && (rise > 0.0 || has(10.0 * tip, 0.0));
                        if !crossed || (op == BooleanOp::Intersect && has(0.0, tip)) {
                            wrong.push(format!("{at}: not cut at its crossings"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
