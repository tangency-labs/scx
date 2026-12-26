// Written for solidcorex. Apache-2.0.
//! Blends that take a polygon face whole at its limit (rows `PF7618`, `PF7857`, `PF7919`, the pin's
//! #34897 and #34947): the face goes, and the blends meet along the ridge or at the apex it shrinks
//! to. Volumes are closed forms, never a kernel's answer.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::op::WarningKind;
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::blend::Section;

use crate::sc::{
    block, chamfer, common, cylinder, edges_at, extrude_xy, mm, polygon, rel, round, union, vol,
    with_cx,
};

/// Every case of a test, printed; those that went wrong said together at its end.
#[derive(Default)]
struct Cases(Vec<String>);

impl Cases {
    /// `r` built, sound, of volume `want` to `by` of it.
    fn built(&mut self, what: &str, r: Result<Brep, InsertError>, want: f64, by: f64) {
        let said = match r {
            Err(e) => Err(format!("refused: {e:.260}")),
            Ok(o) => {
                let got = vol(&o);
                let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
                let off = rel(got, want);
                if !(report.is_clean() && report.class == Class::Solid) {
                    Err(format!("volume {got}, not sound: {report:.300?}"))
                } else if off.is_finite() && off <= by {
                    Ok(format!("volume {got}, {} faces", o.faces().count()))
                } else {
                    Err(format!("volume {got}, not {want}"))
                }
            }
        };
        match said {
            Ok(s) => println!("ok    {what}: {s}"),
            Err(s) => {
                println!("WRONG {what}: {s}");
                self.0.push(format!("{what}: {s}"));
            }
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{:#?}", self.0);
    }
}

/// The middles of the four edges round a box's face at height `z`.
fn ring([l, w, _]: [f64; 3], z: f64) -> [[f64; 3]; 4] {
    [
        [l / 2.0, 0.0, z],
        [l, w / 2.0, z],
        [l / 2.0, w, z],
        [0.0, w / 2.0, z],
    ]
}

/// What a box keeps with its top edges rounded at `r <= W / 2`, rolled past sides lower than `r`:
/// at height `t` over the rounds' axes the section is `(L - 2r + 2a) (W - 2r + 2a)`,
/// `a = sqrt(r^2 - t^2)`.
fn rounded_top([l, w, h]: [f64; 3], r: f64) -> f64 {
    let low = (r - h).max(0.0);
    let root =
        PI * r * r / 4.0 - 0.5 * (low * (r * r - low * low).sqrt() + r * r * fmath::asin(low / r));
    let square = r * r * (r - low) - (fmath::powi(r, 3) - fmath::powi(low, 3)) / 3.0;
    let (long, short) = (l - 2.0 * r, w - 2.0 * r);
    l * w * (h - r).max(0.0) + long * short * (r - low) + 2.0 * (long + short) * root + 4.0 * square
}

/// The top edges of a block blended at the size that takes the top whole, a part per billion and
/// a few resolutions under it: a ridge (30 x 20) or an apex (30 x 30). Chamfers of `s` keep
/// `L W H - s^2 (L + W) + 4 s^3 / 3`, rounds [`rounded_top`].
#[test]
fn blends_that_take_a_top_whole_build_its_ridge_or_apex() {
    let mut cases = Cases::default();
    for (dims, chamfered) in [
        ([30.0, 20.0, 15.0], true),
        ([30.0, 20.0, 15.0], false),
        ([30.0, 30.0, 20.0], true),
        ([30.0, 30.0, 20.0], false),
        ([30.0, 20.0, 8.0], false),
        ([30.0, 30.0, 6.0], false),
    ] {
        let [l, w, h] = dims;
        let limit: f64 = w / 2.0;
        for off in [0.0, 1e-9 * limit, -1e-9 * limit, -1e-6, -1e-5, -3e-5] {
            let size = limit + off;
            let s = size.min(limit);
            let want = if chamfered {
                l * w * h - s * s * (l + w) + 4.0 * fmath::powi(s, 3) / 3.0
            } else {
                rounded_top(dims, s)
            };
            let b = block([0.0; 3], dims);
            let top = edges_at(&b, &ring(dims, h));
            let made = if chamfered {
                chamfer(&b, &top, size)
            } else {
                round(&b, &top, size)
            };
            let kind = if chamfered { "chamfer" } else { "round" };
            // built at the limit, a radius within the resolution of it is off by that much
            let by = 1e-8 + off.abs() * (l + w) * 2.0 * s / want;
            cases.built(&format!("{kind} {dims:?} off {off:e}"), made, want, by);
        }
    }
    cases.done();
}

/// How far in from the edge at `y = 0`, `x` about `at`, the blend's foot stands on the top at
/// `z = h`: the least `y` of a corner there past it; `None` where no corner of the top is left
/// but on the middle line `y = middle`.
fn foot(b: &Brep, at: [f64; 2], h: f64, middle: f64) -> Option<f64> {
    b.vertices()
        .map(scx_brep::Vertex::point)
        .filter(|p| (p.z - h).abs() < 1e-9 && p.x > at[0] && p.x < at[1])
        .map(|p| p.y)
        .filter(|y| (y - middle).abs() > 1e-7)
        .min_by(f64::total_cmp)
}

/// Just under the size that takes a top whole: within the edges' accuracy (`1e-5`) the ridge itself
/// is built, no strip of the top left; past it the strip is there, its sides at the size asked.
#[test]
fn a_strip_wider_than_the_accuracy_is_kept_where_it_was_asked() {
    let dims = [30.0, 20.0, 15.0];
    let mut wrong = Vec::new();
    for (off, kept) in [(0.9e-5, false), (1.2e-5, true), (3e-5, true)] {
        for chamfered in [true, false] {
            let b = block([0.0; 3], dims);
            let top = edges_at(&b, &ring(dims, 15.0));
            let size = 10.0 - off;
            let made = if chamfered {
                chamfer(&b, &top, size)
            } else {
                round(&b, &top, size)
            };
            let what = format!("chamfer {chamfered}, {off:e} under");
            match made {
                Err(e) => wrong.push(format!("{what}: refused: {e:.260}")),
                Ok(o) => {
                    let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
                    let at = foot(&o, [0.0, 30.0], 15.0, 10.0);
                    let right = match at {
                        None => !kept,
                        Some(y) => kept && (y - size).abs() <= 1e-9,
                    };
                    println!("{what}: foot at {at:?}, clean {}", report.is_clean());
                    if !right || !report.is_clean() {
                        wrong.push(format!("{what}: foot at {at:?}: {report:.300?}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A 30 x 20 top between two upright long sides and two ends that flare out by 3/4 for each unit
/// down, chamfered 10 all round. A chamfer's setback is its distance on the top whatever the wall's
/// angle, so the long sides bound it at 10 and the ridge runs from 10 to 20 at the top's height:
/// not 5, the setback of an end's chamfer with the ball of radius 10. At `z` down the section is
/// `30 - 2 max(10 - 2z, -3z/4)` by `20 - 2 max(10 - z, 0)`; over the 20 of its height
/// `6016 / 3 + 1568 + 10500`. The outline starts at each corner in turn.
#[test]
fn equal_chamfers_between_unequal_walls_meet_at_their_own_setback() {
    let mut cases = Cases::default();
    let outline = [[-15.0, 0.0], [45.0, 0.0], [30.0, 20.0], [0.0, 20.0]];
    for start in 0..4 {
        let corners: Vec<[f64; 2]> = (0..4).map(|i| outline[(i + start) % 4]).collect();
        let b = extrude_xy(polygon(&corners), vec![], 0.0, 20.0);
        let top = [
            [15.0, 20.0, 0.0],
            [15.0, 20.0, 20.0],
            [0.0, 20.0, 10.0],
            [30.0, 20.0, 10.0],
        ];
        for turn in 0..4 {
            let mut picks = top;
            picks.rotate_left(turn);
            let what = format!("outline from {start}, picks from {turn}");
            let made = chamfer(&b, &edges_at(&b, &picks), 10.0);
            if let Ok(o) = &made {
                // the ridge's ends, and where the long sides' chamfers end on them
                for p in [[10.0, 20.0, 10.0], [20.0, 20.0, 10.0]] {
                    let near = o
                        .vertices()
                        .map(scx_brep::Vertex::point)
                        .map(|v| fmath::hypot(fmath::hypot(v.x - p[0], v.y - p[1]), v.z - p[2]))
                        .fold(f64::INFINITY, f64::min);
                    if near > 1e-7 {
                        cases
                            .0
                            .push(format!("{what}: no corner at {p:?}, {near} off"));
                    }
                }
            }
            cases.built(&what, made, 6016.0 / 3.0 + 1568.0 + 10500.0, 1e-9);
        }
    }
    cases.done();
}

/// A top 40 wide between walls that lean in under it, `tan(wedge / 2)` a quarter, and 60 long
/// between upright ends, 10 high: a round's foot stands four radii in, so 5 takes the top. At 5
/// the ridge is built; `0.9e-5` under it the strip left is `7.2e-5` wide, and is kept.
#[test]
fn a_strip_between_sharp_walls_is_kept() {
    let lean = 1.875; // the walls' run in for each unit down: cot of their wedge
    let bottom = 20.0 - 10.0 * lean;
    let outline = [
        [20.0 - bottom, 0.0],
        [20.0 + bottom, 0.0],
        [40.0, 10.0],
        [0.0, 10.0],
    ];
    let b = extrude_xy(polygon(&outline), vec![], 0.0, 60.0);
    let top = edges_at(
        &b,
        &[
            [0.0, 10.0, 30.0],
            [40.0, 10.0, 30.0],
            [20.0, 10.0, 0.0],
            [20.0, 10.0, 60.0],
        ],
    );
    let mut cases = Cases::default();
    // at `z` down: across, the arc about (20, 5) as far as its foot on the wall, `20 sin(wedge)`
    // down, then the wall; along, the ends' arcs. `z = s^2` is smooth where the arcs leave the top
    let arc = |z: f64| (25.0 - (z - 5.0) * (z - 5.0)).max(0.0).sqrt();
    let end = 160.0 / 17.0;
    let section = |z: f64| {
        let half = if z < end { arc(z) } else { 20.0 - lean * z };
        let along = if z < 5.0 {
            60.0 - 2.0 * (5.0 - arc(z))
        } else {
            60.0
        };
        2.0 * half * along
    };
    let over = |a: f64, b: f64| {
        let (a, b) = (a.sqrt(), b.sqrt());
        let n = 2000;
        let step = (b - a) / f64::from(n);
        let f = |i: i32| {
            let s = a + step * (f64::from(i) + 0.5);
            // three Gauss points a step
            let d = step * 0.5 * 0.6_f64.sqrt();
            let g = |s: f64| section(s * s) * 2.0 * s;
            (5.0 * g(s - d) + 8.0 * g(s) + 5.0 * g(s + d)) / 18.0
        };
        (0..n).map(f).sum::<f64>() * step
    };
    let want = over(0.0, 5.0) + over(5.0, end) + over(end, 10.0);
    cases.built("at the limit", round(&b, &top, 5.0), want, 1e-8);
    let size = 5.0 - 0.9e-5;
    let made = round(&b, &top, size);
    if let Ok(o) = &made {
        let least = o
            .vertices()
            .map(scx_brep::Vertex::point)
            .filter(|p| (p.y - 10.0).abs() < 1e-9 && p.x < 20.0 - 1e-7)
            .map(|p| p.x)
            .min_by(f64::total_cmp);
        println!("strip from {least:?}");
        if least.is_none_or(|x| (x - 4.0 * size).abs() > 1e-9) {
            cases
                .0
                .push(format!("the strip starts at {least:?}, not {}", 4.0 * size));
        }
    }
    cases.built("under the limit", made, want, 1e-5);
    cases.done();
}

/// A 30 x 20 top at `z = 0`, 18 high, two opposite sides inside cylinders of radius 24 whose axes
/// lie in the top's plane, so square to it there: the ends (`x`), or the long sides (`y`).
fn round_sided(ends: bool) -> Brep {
    let up = block([0.0, 0.0, -18.0], [30.0, 20.0, 18.0]);
    let (dir, near, far) = if ends {
        ([0.0, 1.0, 0.0], [24.0, -5.0, 0.0], [6.0, -5.0, 0.0])
    } else {
        ([1.0, 0.0, 0.0], [-5.0, 24.0, 0.0], [-5.0, -4.0, 0.0])
    };
    let one = common(&up, &cylinder(near, dir, 24.0, 40.0));
    common(&one, &cylinder(far, dir, 24.0, 40.0))
}

/// The corner of the strip left of `b`'s top at `z = 0` that is low in `x` and in `y`.
fn strip_corner(b: &Brep) -> [f64; 2] {
    b.vertices()
        .map(scx_brep::Vertex::point)
        .filter(|p| p.z.abs() < 1e-9)
        .map(|p| [p.x, p.y])
        .min_by(|a, b| (a[0] + a[1]).total_cmp(&(b[0] + b[1])))
        .unwrap()
}

/// Half the width a side of [`round_sided`]'s top has lost `z` down, its top edge blended by `size`: the wall
/// is `24 - sqrt(576 - z^2)` in there (curved) or 0. A round's ball stands `foot` in and leaves the
/// wall on the line from its axis; a chamfer's line runs from `size` in on the top to the point
/// `size` round the wall. With it, how far down the blend reaches, and its foot on the top.
fn side(curved: bool, chamfered: bool, size: f64) -> (impl Fn(f64) -> f64, f64, f64) {
    let foot = match (curved, chamfered) {
        (true, false) => 24.0 - (576.0 - 48.0 * size).sqrt(),
        _ => size,
    };
    let down = match (curved, chamfered) {
        (true, false) => size * 24.0 / (24.0 - size),
        (true, true) => 24.0 * fmath::sin(size / 24.0),
        _ => size,
    };
    let wall = move |z: f64| {
        if curved {
            24.0 - (576.0 - z * z).sqrt()
        } else {
            0.0
        }
    };
    let at = move |z: f64| {
        if z >= down {
            wall(z)
        } else if chamfered {
            foot + (wall(down) - foot) * z / down
        } else {
            foot - (size * size - (z - size) * (z - size)).max(0.0).sqrt()
        }
    };
    (at, down, foot)
}

/// The volume of [`round_sided`] with its top's edges blended by `size`, the section over the 18 of
/// its height, and where the feet stand in `x` and `y`. Each side's blend runs along its edge, so the
/// section at any height is a rectangle. `z = s^2` is smooth where a round leaves the top.
fn round_sided_blended(ends: bool, chamfered: bool, size: f64) -> (f64, [f64; 2]) {
    let (x, down_x, foot_x) = side(ends, chamfered, size);
    let (y, down_y, foot_y) = side(!ends, chamfered, size);
    let section = |z: f64| (30.0 - 2.0 * x(z)) * (20.0 - 2.0 * y(z));
    let over = |a: f64, b: f64| {
        let (a, b) = (a.sqrt(), b.sqrt());
        let n = 2000;
        let step = (b - a) / f64::from(n);
        (0..n)
            .map(|i| {
                let s = a + step * (f64::from(i) + 0.5);
                let d = step * 0.5 * 0.6_f64.sqrt();
                let g = |s: f64| section(s * s) * 2.0 * s;
                (5.0 * g(s - d) + 8.0 * g(s) + 5.0 * g(s + d)) / 18.0
            })
            .sum::<f64>()
            * step
    };
    let (near, far) = (down_x.min(down_y), down_x.max(down_y));
    let volume = over(0.0, near) + over(near, far) + over(far, 18.0);
    (volume, [foot_x, foot_y])
}

/// A 30 x 20 top, its ends or its long sides curved, blended all round up to where its long sides'
/// bands meet. Inside a cylinder of radius 24 a round of `r` stands `d` in, `r = d - d^2 / 48`, so
/// between such long sides rounds meet at `95 / 12`; else they meet at 10, and chamfers at 10 in
/// both. Within the edges' accuracy of that the ridge itself is built, with a warning
/// where the strip that goes is wider than the zone; past it the strip stays where the size puts it.
/// Rows `PF7857` and `PF8426`: 0.9e-5 under 10 the strip's short ends closed on one vertex, a body
/// with `VertexNotManifold`, then the refusal `blend_pinched`.
#[test]
fn a_top_beside_curved_sides_closes_to_its_ridge() {
    let mut cases = Cases::default();
    let turned = 95.0 / 12.0;
    for (ends, chamfered, limit, offs) in [
        (true, false, 10.0, [-1.2e-5, -0.9e-5]),
        (true, true, 10.0, [-1.2e-5, -0.9e-5]),
        (false, true, 10.0, [-1.2e-5, -0.9e-5]),
        // the feet go 24 / 14 as fast as the radius
        (false, false, turned, [-0.9e-5, -0.5e-5]),
    ] {
        let [kept, gone] = offs;
        for (off, strip, warned) in [
            (-1.0, true, false),
            (-3e-5, true, false),
            (kept, true, false),
            (gone, false, true),
            (-1e-6, false, false),
            (-1e-9, false, false),
            (0.0, false, false),
            (0.5e-5, false, false),
        ] {
            // chamfers that leave a strip beside a curved side are refused at their corners (row
            // `BL9`): not this test's
            if chamfered && strip {
                continue;
            }
            let b = round_sided(ends);
            let top = edges_at(&b, &ring([30.0, 20.0, 0.0], 0.0));
            let size: f64 = limit + off;
            let section = if chamfered {
                Section::Chord
            } else {
                Section::Circle
            };
            let ask = BlendAsk {
                edges: top,
                size: if chamfered {
                    Size::Chamfer(Chamfer::Equal(mm(size)))
                } else {
                    Size::Radius(mm(size))
                },
                section,
            };
            let what = format!("ends curved {ends}, chamfered {chamfered}, {off:e}");
            let made = with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx));
            let (want, feet) =
                round_sided_blended(ends, chamfered, if strip { size } else { limit });
            let feet = if strip { feet } else { [feet[0], 10.0] };
            if let Ok(o) = &made {
                let at = strip_corner(&o.done.body);
                let off = (at[0] - feet[0]).abs().max((at[1] - feet[1]).abs());
                if off > 1e-7 {
                    cases
                        .0
                        .push(format!("{what}: a corner at {at:?}, not {feet:?}"));
                }
                let said = (o.done.report.warnings.iter())
                    .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
                    .count();
                // the volume the ridge takes past the size asked is within what is recorded
                let moved = (round_sided_blended(ends, chamfered, size).0 - want).abs();
                let held: f64 = o.done.body.removed().iter().map(|r| r.bound).sum();
                if warned && !(moved <= held && held <= 0.1) {
                    cases
                        .0
                        .push(format!("{what}: {moved} moved, {held} recorded"));
                }
                // so is the strip's area, a rectangle within the feet at the size asked
                let [x, y] = round_sided_blended(ends, chamfered, size).1;
                let rest = (30.0 - 2.0 * x) * (20.0 - 2.0 * y);
                let area: f64 = o.done.body.removed().iter().map(|r| r.area).sum();
                if warned && !(rest <= area * (1.0 + 1e-9) && area <= rest * (1.0 + 1e-3)) {
                    cases
                        .0
                        .push(format!("{what}: a strip of {rest}, {area} recorded"));
                }
                if said != usize::from(warned) || o.done.body.removed().len() != said {
                    let w = &o.done.report.warnings;
                    cases.0.push(format!("{what}: warned {w:.300?}"));
                }
            }
            cases.built(&what, made.map(|o| o.done.body), want, 1e-9);
        }
    }
    cases.done();
}

/// What is recorded of a top that goes is no less than what was there, on shapes a rectangle's
/// width and length do not measure: a right triangle 30, 40, 50, whose rest `d` short of its
/// inradius 10 is `6 d^2`, and a top 30 x 20 with ends that flare out by 3/4 a unit down, so its
/// blends run on past its own edges. Chamfers of `s` keep of the triangle's prism
/// `600 (20 - s) + s (600 + A + sqrt(600 A)) / 3`, `A = 6 (10 - s)^2`.
#[test]
fn what_goes_with_a_top_is_recorded_whole() {
    let mut cases = Cases::default();
    let d = 9e-6;
    let size = 10.0 - d;
    let triangle = extrude_xy(
        polygon(&[[0.0, 0.0], [30.0, 0.0], [0.0, 40.0]]),
        vec![],
        0.0,
        20.0,
    );
    let prism = |s: f64| {
        let top = 6.0 * (10.0 - s) * (10.0 - s);
        600.0 * (20.0 - s) + s * (600.0 + top + (600.0 * top).sqrt()) / 3.0
    };
    let outline = [[-15.0, 0.0], [45.0, 0.0], [30.0, 20.0], [0.0, 20.0]];
    let flared = extrude_xy(polygon(&outline), vec![], 0.0, 20.0);
    // the ends' chamfers leave their walls at `0.8 s` down, the long sides' at `s`
    let house = |s: f64| {
        let section = |z: f64| {
            let end = (s - 2.0 * z).max(-0.75 * z);
            (30.0 - 2.0 * end) * (20.0 - 2.0 * (s - z).max(0.0))
        };
        // Simpson's rule, exact on each quadratic piece
        let over = |a: f64, b: f64| {
            (b - a) * (section(a) + 4.0 * section(0.5 * (a + b)) + section(b)) / 6.0
        };
        let turn = s / 1.25;
        over(0.0, turn) + over(turn, s) + over(s, 20.0)
    };
    let tops = [
        (
            "triangle",
            triangle,
            vec![[15.0, 0.0, 20.0], [15.0, 20.0, 20.0], [0.0, 20.0, 20.0]],
            [prism(size), prism(10.0)],
            6.0 * d * d,
        ),
        (
            "flared",
            flared,
            vec![
                [15.0, 20.0, 0.0],
                [15.0, 20.0, 20.0],
                [0.0, 20.0, 10.0],
                [30.0, 20.0, 10.0],
            ],
            [house(size), house(10.0)],
            2.0 * d * (10.0 + 2.0 * d),
        ),
    ];
    for (what, b, picks, [asked, built], strip) in tops {
        let ask = BlendAsk {
            edges: edges_at(&b, &picks),
            size: Size::Chamfer(Chamfer::Equal(mm(size))),
            section: Section::Chord,
        };
        let made = with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx));
        if let Ok(o) = &made {
            let removed = o.done.body.removed();
            println!(
                "{what}: {removed:?}, a strip of {strip}, {} moved",
                (asked - built).abs()
            );
            let warned = (o.done.report.warnings.iter())
                .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
                .count();
            let [one] = removed else {
                cases.0.push(format!("{what}: {removed:?}"));
                continue;
            };
            if warned != 1
                || !(one.area >= strip && one.area <= strip * (1.0 + 1e-3))
                || !(one.bound >= (asked - built).abs() && one.bound < 0.1)
            {
                cases
                    .0
                    .push(format!("{what}: {one:?}, {strip}, {asked}, {built}"));
            }
        }
        cases.built(what, made.map(|o| o.done.body), built, 1e-9);
    }
    cases.done();
}

/// `body` with the straight edge over `at` moved to `by` beside itself, its ends' vertices and its
/// faces' surfaces where they were, and no accuracy on record.
fn drawn_beside(body: &Brep, at: [f64; 3], by: Vec3) -> Brep {
    let id = edges_at(body, &[at])[0];
    let mut draft = body.edit();
    let EdgeShape::Curve { curve, interval } = &mut draft.edge_mut(id).unwrap().shape else {
        panic!("a straight edge")
    };
    let [a, b] = [interval.min(), interval.max()];
    let ends = [a, b].map(|t| {
        let p = curve.point(t) + by;
        [p.x, p.y, p.z]
    });
    let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let net = NurbsCurve::new(knots, ends.to_vec(), None).unwrap();
    *curve = Curve::Nurbs(Arc::new(net));
    let doc = Document::with_resolution(body.resolution());
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The long side that sets a top's bound drawn 6e-6 off where its faces meet, either way, less than
/// the resolution: the top closes at the size its faces say, 10 for a 30 x 20 between planes and
/// `95 / 12` for rounds between cylinders of radius 24, and builds the same ridge there. The bound
/// was read 1.5e-3 off: a chamfer of 10 was refused, or one of 10.001 built.
#[test]
fn a_top_closes_where_its_faces_say_not_its_edges() {
    let mut cases = Cases::default();
    for (curved, chamfered, limit) in [
        (false, false, 10.0),
        (false, true, 10.0),
        (true, false, 95.0 / 12.0),
        (true, true, 10.0),
    ] {
        let whole = if curved {
            round_sided(false)
        } else {
            block([0.0, 0.0, -18.0], [30.0, 20.0, 18.0])
        };
        let want = if curved {
            round_sided_blended(false, chamfered, limit).0
        } else if chamfered {
            // `(10 + 2 z) (2 z)` over the 10 down
            600.0 * 8.0 + 1000.0 + 4000.0 / 3.0
        } else {
            rounded_top([30.0, 20.0, 18.0], 10.0)
        };
        for off in [0.0, 6e-6, -6e-6] {
            let b = drawn_beside(&whole, [15.0, 0.0, 0.0], Vec3::new(0.0, off, 0.0));
            let ring = edges_at(&b, &ring([30.0, 20.0, 0.0], 0.0));
            let at = |size: f64| {
                let ask = BlendAsk {
                    edges: ring.clone(),
                    size: if chamfered {
                        Size::Chamfer(Chamfer::Equal(mm(size)))
                    } else {
                        Size::Radius(mm(size))
                    },
                    section: if chamfered {
                        Section::Chord
                    } else {
                        Section::Circle
                    },
                };
                with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
            };
            let what = format!("curved {curved}, chamfered {chamfered}, {off:e}");
            cases.built(&what, at(limit).map(|o| o.done.body), want, 1e-9);
            // past it: the size named is the bound less the fit margin of a thousand zones
            match at(limit + 1e-3) {
                Err(InsertError::TooLarge { fits, .. }) if (fits + 0.01 - limit).abs() < 1e-9 => {}
                other => cases.0.push(format!(
                    "{what}, 1e-3 past: {:.300?}",
                    other.map(|o| vol(&o.done.body))
                )),
            }
        }
    }
    cases.done();
}

/// Past where the rounds of curved long sides meet (`95 / 12`) nothing is built, and the size named
/// is that one's: read off one ball near the edge it was 9.98.
#[test]
fn a_size_past_curved_sides_names_where_they_meet() {
    let b = round_sided(false);
    let top = edges_at(&b, &ring([30.0, 20.0, 0.0], 0.0));
    for size in [7.93, 9.0, 9.99374, 9.99375, 11.0] {
        match round(&b, &top, size) {
            Err(InsertError::TooLarge { fits, .. }) => {
                assert!(fits > 7.9 && fits < 95.0 / 12.0, "{size}: {fits}");
            }
            other => panic!("{size}: {:?}", other.map(|o| vol(&o))),
        }
    }
}

/// Two blocks in one part, their tops chamfered by two asks of one size within the accuracy of the
/// first top's bound: that one is a ridge, the other keeps the size asked. In one ask the two
/// would take two sizes: refused, naming one that fits.
#[test]
fn a_ring_beside_one_at_its_limit_keeps_its_own_size() {
    let far = block([100.0, 0.0, 0.0], [60.0, 40.0, 15.0]);
    let b = union(&block([0.0; 3], [30.0, 20.0, 15.0]), &far);
    let first = ring([30.0, 20.0, 15.0], 15.0);
    let second = [
        [130.0, 0.0, 15.0],
        [160.0, 20.0, 15.0],
        [130.0, 40.0, 15.0],
        [100.0, 20.0, 15.0],
    ];
    let size = 10.0 - 0.9e-5;
    let ask = |ps: &[[f64; 3]]| BlendAsk {
        edges: edges_at(&b, ps),
        size: Size::Chamfer(Chamfer::Equal(mm(size))),
        section: Section::Chord,
    };
    let asks = [ask(&first), ask(&second)];
    let done = with_cx(|cx| blend_with(&b, &asks, &BlendOptions::default(), cx)).unwrap();
    let o = done.done.body;
    let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(foot(&o, [0.0, 30.0], 15.0, 10.0), None);
    let kept = foot(&o, [100.0, 160.0], 15.0, 20.0).unwrap();
    assert!((kept - size).abs() <= 1e-9, "{kept}, not {size}");
    let both: Vec<[f64; 3]> = first.into_iter().chain(second).collect();
    match with_cx(|cx| blend_with(&b, &[ask(&both)], &BlendOptions::default(), cx)) {
        Err(InsertError::TooLarge { fits, .. }) => {
            // the bound, 10, less the fit margin of a thousand zones
            assert!((fits - 9.99).abs() < 1e-9, "{fits}");
        }
        other => panic!("{:?}", other.map(|_| "built")),
    }
}

/// A 40 x 10 side of a 40 x 20 x 10 plate (`20515`), its four edges blended at half its thickness: the side goes, and
/// the blends meet along a ridge. Chamfers keep `6916 2/3`, rounds the body [`rounded_top`] gives.
#[test]
fn a_side_of_a_plate_blended_at_half_its_thickness_is_a_ridge() {
    let mut cases = Cases::default();
    let b = block([0.0; 3], [40.0, 20.0, 10.0]);
    let end = edges_at(
        &b,
        &[
            [20.0, 20.0, 0.0],
            [20.0, 20.0, 10.0],
            [0.0, 20.0, 5.0],
            [40.0, 20.0, 5.0],
        ],
    );
    let want = rounded_top([40.0, 10.0, 20.0], 5.0);
    cases.built("rounds", round(&b, &end, 5.0), want, 1e-9);
    cases.built("chamfers", chamfer(&b, &end, 5.0), 20750.0 / 3.0, 1e-9);
    cases.done();
}

/// The same tops written as nets: what the exact ones give, to the nets' own accuracy.
#[test]
fn a_top_taken_whole_builds_alike_on_nets() {
    let mut cases = Cases::default();
    for dims in [[30.0, 20.0, 15.0], [30.0, 30.0, 20.0]] {
        let b = scx_bodyq::nurbs_twin(&block([0.0; 3], dims), &[])
            .unwrap()
            .body;
        let top = edges_at(&b, &ring(dims, dims[2]));
        let [l, w, h] = dims;
        for off in [0.0, -1e-9 * w, -1e-6, -1e-5] {
            let s = w / 2.0 + off;
            let cut = l * w * h - s * s * (l + w) + 4.0 * fmath::powi(s, 3) / 3.0;
            let by = 1e-8 + off.abs() * (l + w) * 2.0 * s / cut;
            cases.built(
                &format!("round {dims:?} off {off:e}"),
                round(&b, &top, s),
                rounded_top(dims, s),
                by,
            );
            cases.built(
                &format!("chamfer {dims:?} off {off:e}"),
                chamfer(&b, &top, s),
                cut,
                by,
            );
        }
    }
    cases.done();
}

/// Tops that are no rectangle: a regular hexagon of inradius 10 and a 3-4-5 triangle (inradius 10),
/// 20 high, chamfered at the inradius. The cut is `s` deep all round, so the top is a pyramid of
/// height 10 over the whole section: `A (20 - 10) + A 10 / 3`.
#[test]
fn a_hexagon_s_and_a_triangle_s_top_shrink_to_an_apex() {
    let mut cases = Cases::default();
    let side = 20.0 / 3.0_f64.sqrt();
    let hexagon: Vec<[f64; 2]> = (0..6)
        .map(|i| {
            let t = PI / 3.0 * f64::from(i);
            [side * fmath::cos(t), side * fmath::sin(t)]
        })
        .collect();
    let triangle = vec![[0.0, 0.0], [40.0, 0.0], [0.0, 30.0]];
    for (what, corners, area) in [
        ("hexagon", hexagon, 3.0 * side * 10.0),
        ("triangle", triangle, 600.0),
    ] {
        let b = extrude_xy(polygon(&corners), vec![], 0.0, 20.0);
        let n = corners.len();
        let middles: Vec<[f64; 3]> = (0..n)
            .map(|i| {
                let (p, q) = (corners[i], corners[(i + 1) % n]);
                [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0, 20.0]
            })
            .collect();
        let want = area * (10.0 + 10.0 / 3.0);
        let made = chamfer(&b, &edges_at(&b, &middles), 10.0);
        cases.built(what, made, want, 1e-9);
        // a triangle's sides are no two parallel: its nets are not read as planes yet
        if n == 3 {
            continue;
        }
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let made = chamfer(&nets, &edges_at(&nets, &middles), 10.0);
        cases.built(&format!("{what} on nets"), made, want, 1e-8);
    }
    cases.done();
}

/// The top edges of a plus, arms 10 wide and 30 across, 20 high, chamfered at 5, where the arms'
/// tops shrink to ridges: 8666.67 with the chamfers meeting at the inside corners, and never the
/// 8833.33 that keeps a wedge at each. Refused by the pin.
#[test]
fn a_plus_chamfered_at_its_limit_keeps_no_wedge() {
    let p = [
        [10.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [30.0, 10.0],
        [30.0, 20.0],
        [20.0, 20.0],
        [20.0, 30.0],
        [10.0, 30.0],
        [10.0, 20.0],
        [0.0, 20.0],
        [0.0, 10.0],
        [10.0, 10.0],
    ];
    let b = extrude_xy(polygon(&p), vec![], 0.0, 20.0);
    let top: Vec<[f64; 3]> = (0..12)
        .map(|i| {
            let (a, c) = (p[i], p[(i + 1) % 12]);
            [f64::midpoint(a[0], c[0]), f64::midpoint(a[1], c[1]), 20.0]
        })
        .collect();
    match chamfer(&b, &edges_at(&b, &top), 5.0) {
        Err(e) => println!("ok    plus: refused: {e:.260}"),
        Ok(o) => {
            let mut cases = Cases::default();
            cases.built("plus", Ok(o), 26_000.0 / 3.0, 1e-8);
            cases.done();
        }
    }
}
