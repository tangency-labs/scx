// Written for solidcorex. Apache-2.0.
//! Two upright bosses on a plate touch along a line, and a curved face cuts across them later: it
//! leaves a face on each boss (#3608), as a flat cut does ([`crate::touching_tops`]). The seams and
//! poles of the cutting surface lie in many places about the touch, as the part doesn't depend on them.
//!
//! Every area and volume is an integral over the bosses' discs, drawn from the height of the cut and
//! the slope of its surface there, summed here on its own.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::{BooleanError, BooleanOp, boolean, boolean_with};
use scx_brep::op::{MergeFaces, PlainCx};
use scx_brep::{Brep, Document, Entity, Face, FaceId, Operand, Origin, Vertex};
use scx_num::budget::Stop;
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

use crate::touching_tops::{AND, OR, R, SUB, areas, disc, op, places, prism, rect, sound};

/// A frame at `o` with the axis `z` and the seam toward `x`, all three in the axes of `f`.
fn on(f: &Frame, o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    let o = f.to_world(Point3::new(o[0], o[1], o[2]));
    Frame::new(o, f.dir_to_world(z), f.dir_to_world(x)).unwrap()
}

/// `turn` radians from `a` toward `b`.
fn between(a: Vec3, b: Vec3, turn: f64) -> Vec3 {
    a * cos(turn) + b * sin(turn)
}

/// The sum of `g` over the disc of radius `r` about `at`: Simpson along the radius, equal steps round it.
fn over_disc(at: [f64; 2], r: f64, g: impl Fn(f64, f64) -> f64) -> f64 {
    let (rings, steps) = (200_i32, 64_i32);
    let ring = |i: i32| {
        let q = r * f64::from(i) / f64::from(rings);
        let round: f64 = (0..steps)
            .map(|k| TAU * f64::from(k) / f64::from(steps))
            .map(|t| g(at[0] + q * cos(t), at[1] + q * sin(t)))
            .sum();
        q * round * TAU / f64::from(steps)
    };
    simpson(rings, ring) * r / f64::from(rings)
}

/// The sum of `g` over what two discs of radius `R` about `a` and `b` share: chords square to the way from `a`
/// to `b`, crowding to the lens's two sides as the squares of equal steps.
fn over_lens(a: [f64; 2], b: [f64; 2], g: impl Fn(f64, f64) -> f64) -> f64 {
    let (n, [dx, dy]) = (100_i32, [b[0] - a[0], b[1] - a[1]]);
    let apart = hypot(dx, dy);
    let (x, y) = (dx / apart, dy / apart);
    let wide = R - apart / 2.0;
    let step = 1.0 / f64::from(n);
    let chord = |u: f64| {
        let far = apart / 2.0 + u.abs();
        let high = (R * R - far * far).max(0.0).sqrt();
        let at = |k: i32| high * (2.0 * f64::from(k) * step - 1.0);
        let mid = [a[0] + x * (apart / 2.0 + u), a[1] + y * (apart / 2.0 + u)];
        simpson(n, |k| g(mid[0] - y * at(k), mid[1] + x * at(k))) * 2.0 * high * step
    };
    let side = |turn: f64| {
        simpson(n, |k| {
            let s = step * f64::from(k);
            chord(turn * wide * (1.0 - s * s)) * 2.0 * wide * s
        }) * step
    };
    side(1.0) + side(-1.0)
}

/// Simpson's sum of `g` at 0, 1, .. `n`, the step being 1.
fn simpson(n: i32, g: impl Fn(i32) -> f64) -> f64 {
    let weight = |i: i32| match i {
        i if i == 0 || i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    (0..=n).map(|i| weight(i) * g(i)).sum::<f64>() / 3.0
}

/// A cut across the bosses.
struct Cut {
    what: String,
    tool: Brep,
    how: BooleanOp,
    /// The areas it leaves of the tool's surface, ascending, and the part's volume.
    areas: Vec<f64>,
    volume: f64,
}

/// The cut that leaves the bosses about `discs`, `s` times as large, under the surface whose height and
/// slope (its area over its shadow's) `at` gives.
fn topped(
    (what, tool, how): (String, Brep, BooleanOp),
    discs: &[[f64; 2]],
    s: f64,
    at: impl Fn(f64, f64) -> [f64; 2],
) -> Cut {
    let sum = |k: usize| -> Vec<f64> {
        (discs.iter())
            .map(|&d| over_disc(d.map(|x| s * x), s * R, |x, y| at(x, y)[k]))
            .collect()
    };
    let mut areas = sum(1);
    areas.sort_by(f64::total_cmp);
    let volume = 800.0 * s * s * s + sum(0).iter().sum::<f64>();
    Cut {
        what,
        tool,
        how,
        areas,
        volume,
    }
}

/// The plate 20 x 20 x 2 with a boss of radius 3 about each of `discs`, from z = -1 to 5, `s` times as large.
fn part(f: &Frame, discs: &[[f64; 2]], s: f64) -> Brep {
    let plate = prism(f, rect([-10.0 * s; 2], [10.0 * s; 2]), [-2.0 * s, 0.0]);
    discs.iter().fold(plate, |b, d| {
        let boss = prism(f, disc(d.map(|x| s * x), s * R), [-s, 5.0 * s]);
        op(&b, &boss, OR)
    })
}

const TWO: [[f64; 2]; 2] = [[-R, 0.0], [R, 0.0]];

/// What is wrong with `cut` of `body`: its faces, their areas, the volume, or what the full check finds.
/// `wall` is the radius of the bosses, whose walls are not the cut's faces.
fn wrong(body: &Brep, cut: &Cut, wall: f64) -> Option<String> {
    let doc = Document::default();
    let made = match boolean(body, &cut.tool, cut.how, &mut PlainCx::new().cx(&doc)) {
        Ok(done) => done.body,
        Err(e) => return Some(format!("{}: {e:?}", cut.what)),
    };
    wrong_body(&made, cut, wall)
}

fn wrong_body(made: &Brep, cut: &Cut, wall: f64) -> Option<String> {
    let doc = Document::default();
    let of_cut = |x: &Face<'_>| match x.surface() {
        Surface::Plane(_) => false,
        Surface::Cylinder(k) => (k.radius().mm() - wall).abs() > 1e-9 * wall,
        _ => true,
    };
    let got = areas(made, of_cut);
    // a closed gap adds under 1e-5 x its width to a face, 0.011 or for a part 1000 times as large 0.35;
    // beside a pole a rim's image on the surface is known to the resolution alone, 1e-5
    let near = |(g, w): (&f64, &f64)| (g - w).abs() <= 1e-5_f64.max(1e-6 * wall) + 1e-9 * w;
    let as_drawn = got.len() == cut.areas.len() && got.iter().zip(&cut.areas).all(near);
    let v = crate::touching_tops::volume(made);
    let r = scx_check::check(made, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    let solid = r.list.is_empty() && r.class == scx_check::Class::Solid;
    let right = as_drawn && solid && (v - cut.volume).abs() <= 1e-8 * cut.volume;
    (!right).then(|| {
        let (what, want) = (&cut.what, &cut.areas);
        format!(
            "{what}: {got:?}, not {want:?}; {v}, not {}; {r:?}",
            cut.volume
        )
    })
}

/// `cuts` in place `i`: all of them in the first, and every fourth where the part stands turned.
fn there(i: usize, cuts: Vec<Cut>) -> Vec<Cut> {
    cuts.into_iter().step_by(1 + 3 * i).collect()
}

/// Every cut in `cuts` of `body` comes out as drawn.
fn all_right(body: &Brep, cuts: &[Cut], wall: f64) {
    let bad: Vec<String> = cuts.iter().filter_map(|c| wrong(body, c, wall)).collect();
    let (n, of) = (bad.len(), cuts.len());
    assert!(bad.is_empty(), "{n} of {of}:\n{}", bad.join("\n"));
}

/// A rod of radius `r` along `along` through `o`, its seam `turn` from straight up, `s` times as large.
fn rod(f: &Frame, (o, along): ([f64; 3], Vec3), r: f64, turn: f64, s: f64) -> Brep {
    let x = between(Vec3::Z, along.cross(Vec3::Z), turn);
    let foot = Point3::new(o[0], o[1], o[2]) - along * 20.0;
    let at = on(f, [s * foot.x, s * foot.y, s * foot.z], along, x);
    let [r, long] = [s * r, s * 40.0].map(Length::from_mm);
    made::cylinder(&at, r, long, &Document::default())
        .unwrap()
        .body
}

/// Where the seams of a round tool run, from the touch round the tool: through the touch, over the gap
/// beside it (half of it is 0.0055 wide), just past the gap, and far from it.
const SEAMS: [f64; 6] = [0.0, 5e-5, -1e-3, 0.01, FRAC_PI_2, 2.5];

/// A crown of radius 50 along the two bosses and across them, 4 high in the middle, and a groove of
/// radius 10 along them, down to 4.
#[test]
fn a_crown_and_a_groove_leave_a_face_on_each_boss() {
    for (i, f) in places().iter().enumerate() {
        let body = part(f, &TWO, 1.0);
        let crown = |u: f64| {
            let h = (2500.0 - u * u).sqrt();
            [h - 46.0, 50.0 / h]
        };
        let groove = |_: f64, y: f64| {
            let h = (100.0 - y * y).sqrt();
            [14.0 - h, 10.0 / h]
        };
        let mut cuts = Vec::new();
        for turn in SEAMS {
            let what = |name: &str| format!("place {i}, a {name}, its seam at {turn}");
            let low = [0.0, 0.0, -46.0];
            let along = rod(f, (low, Vec3::X), 50.0, turn, 1.0);
            cuts.push(topped(
                (what("crown along"), along, AND),
                &TWO,
                1.0,
                |_, y| crown(y),
            ));
            let across = rod(f, (low, Vec3::Y), 50.0, turn, 1.0);
            cuts.push(topped(
                (what("crown across"), across, AND),
                &TWO,
                1.0,
                |x, _| crown(x),
            ));
            let high = [0.0, 0.0, 14.0];
            let tool = rod(f, (high, Vec3::X), 10.0, turn + PI, 1.0);
            cuts.push(topped((what("groove"), tool, SUB), &TWO, 1.0, groove));
        }
        all_right(&body, &there(i, cuts), R);
    }
}

/// Holes of radius 1 at z = 3. One along both bosses through their axes leaves a wall in each of
/// `2 sqrt(9 - cos^2 t)` summed round it, 36.63. One along the touch, between the bosses, leaves each
/// `2 sqrt(6 cos t - cos^2 t)` over the half turn in it.
#[test]
fn a_hole_through_both_bosses_leaves_a_wall_in_each() {
    let round = |g: &dyn Fn(f64) -> f64| -> f64 {
        (0..64).map(|k| g(TAU * f64::from(k) / 64.0)).sum::<f64>() * TAU / 64.0
    };
    let along = round(&|t| 2.0 * (9.0 - cos(t) * cos(t)).sqrt());
    assert!((along - 36.63).abs() < 0.005, "{along}");
    let bored = over_disc([0.0; 2], 1.0, |_, y| 2.0 * (9.0 - y * y).sqrt());
    // over the quarter turn from its end, `t = q^2`, where the wall runs out
    let (n, end) = (2000, FRAC_PI_2.sqrt());
    let quarter = |g: &dyn Fn(f64) -> f64| {
        let step = end / f64::from(n);
        simpson(n, |i| g(step * f64::from(i))) * step
    };
    let wide = |q: f64| 2.0 * (6.0 * sin(q * q) - sin(q * q) * sin(q * q)).sqrt();
    let between = 2.0 * quarter(&|q| wide(q) * 2.0 * q);
    // the same wide at x = sin t, over the chord `2 cos t` of the hole
    let taken = quarter(&|q| wide(q) * 2.0 * cos(q * q) * cos(q * q) * 2.0 * q);
    for (i, f) in places().iter().enumerate() {
        let body = part(f, &TWO, 1.0);
        let solid = 800.0 + 90.0 * PI;
        let mut cuts = Vec::new();
        for turn in SEAMS.into_iter().chain([PI, PI + 1e-3]) {
            let o = [0.0, 0.0, 3.0];
            cuts.push(Cut {
                what: format!("place {i}, along both, its seam at {turn}"),
                tool: rod(f, (o, Vec3::X), 1.0, turn, 1.0),
                how: SUB,
                areas: vec![along; 2],
                volume: solid - 2.0 * bored,
            });
            cuts.push(Cut {
                what: format!("place {i}, between them, its seam at {turn}"),
                tool: rod(f, (o, Vec3::Y), 1.0, turn, 1.0),
                how: SUB,
                areas: vec![between; 2],
                volume: solid - 2.0 * taken,
            });
        }
        all_right(&body, &there(i, cuts), R);
    }
}

/// Domes of radius 50 about (0, 0, -46), 4 high at the touch, the pole of the surface over each of `poles`
/// with the seam from it in each of `turns`.
fn domed(poles: &[[f64; 2]], turns: &[f64]) {
    let doc = Document::default();
    for (i, f) in places().iter().enumerate() {
        let body = part(f, &TWO, 1.0);
        let mut cuts = Vec::new();
        for &[x, y] in poles {
            let pole = Vec3::new(x, y, (2500.0 - x * x - y * y).sqrt());
            for &turn in turns {
                let to = if x.abs() > 40.0 { Vec3::Z } else { Vec3::X };
                let to = between(to, Vec3::new(0.2, 1.0, 0.1), turn);
                let at = on(f, [0.0, 0.0, -46.0], pole, to);
                let tool = made::sphere(&at, Length::from_mm(50.0), &doc).unwrap().body;
                let what = format!("place {i}, the pole over ({x}, {y}), its seam at {turn}");
                cuts.push(topped((what, tool, AND), &TWO, 1.0, dome));
            }
        }
        all_right(&body, &there(i, cuts), R);
    }
}

#[test]
fn a_dome_leaves_a_face_on_each_boss_with_its_pole_in_the_gap() {
    let poles = [[0.0, 0.0], [0.0, 2e-3], [3e-6, 1e-3], [1e-5, 0.0]];
    domed(&poles, &[0.0, 0.6, FRAC_PI_2]);
}

#[test]
fn a_dome_leaves_a_face_on_each_boss_with_its_pole_beside_the_gap() {
    let poles = [
        [1.005e-5, 0.0],
        [2e-5, 0.0],
        [2e-3, 1e-3],
        [0.02, 0.0],
        [0.0, 0.02],
    ];
    domed(&poles, &[0.0, 0.6, FRAC_PI_2]);
}

#[test]
fn a_dome_leaves_a_face_on_each_boss_with_its_pole_far_off() {
    let poles = [
        [-0.5, 0.0],
        [1.4, 0.3],
        [1.6, 0.0],
        [0.0, 4.0],
        [50.0, 0.0],
        [0.0, 50.0],
    ];
    domed(&poles, &[0.0, FRAC_PI_2]);
}

/// A boss at a flat rib, and a rod in a bore it touches, under the dome. Beside a flat wall the gap's lines
/// lie one resolution to the side of the touch, and so of a pole on it.
#[test]
fn a_dome_leaves_a_face_on_a_boss_and_on_the_rib_or_the_bore_it_touches() {
    let (f, doc) = (&places()[0], Document::default());
    let over_rect = |lo: [f64; 2], hi: [f64; 2], k: usize| {
        let n = 100_i32;
        let [dx, dy] = [0, 1].map(|i| (hi[i] - lo[i]) / f64::from(n));
        let along = |x: f64| simpson(n, |j| dome(x, lo[1] + dy * f64::from(j))[k]) * dy;
        simpson(n, |i| along(lo[0] + dx * f64::from(i))) * dx
    };
    let round = |x: f64, r: f64, k: usize| over_disc([x, 0.0], r, |x, y| dome(x, y)[k]);
    let plate = prism(f, rect([-10.0; 2], [10.0; 2]), [-2.0, 0.0]);
    let boss = prism(f, disc([-R, 0.0], R), [-1.0, 5.0]);
    let rib = prism(f, rect([0.0, -4.0], [2.0, 4.0]), [-1.0, 5.0]);
    let ribbed = op(&op(&plate, &boss, OR), &rib, OR);
    let block = prism(f, rect([-9.0, -5.0], [1.0, 5.0]), [-1.0, 5.0]);
    let bore = prism(f, disc([-4.0, 0.0], 4.0), [0.0, 6.0]);
    let bored = op(&op(&op(&plate, &block, OR), &bore, SUB), &boss, OR);
    let beside_rib = |k: usize| over_rect([0.0, -4.0], [2.0, 4.0], k);
    let round_bore = |k: usize| over_rect([-9.0, -5.0], [1.0, 5.0], k) - round(-4.0, 4.0, k);
    let parts: [(&str, &Brep, [f64; 2]); 2] = [
        ("a rib", &ribbed, [0, 1].map(beside_rib)),
        ("a bore", &bored, [0, 1].map(round_bore)),
    ];
    for (what, body, other) in parts {
        let mut want = [round(-R, R, 1), other[1]];
        want.sort_by(f64::total_cmp);
        for x in [0.0_f64, 1e-5, -1e-5, 1e-3] {
            // a seam along the rib's wall is refused before any face is cut, with or without a gap
            let along = if x == 1e-5 { 1.5 } else { FRAC_PI_2 };
            for turn in [0.0, along] {
                let pole = Vec3::new(x, 0.0, (2500.0 - x * x).sqrt());
                let to = between(Vec3::X, Vec3::Y, turn);
                let at = on(f, [0.0, 0.0, -46.0], pole, to);
                let tool = made::sphere(&at, Length::from_mm(50.0), &doc).unwrap().body;
                let what = format!("{what}, the pole over {x}, the seam at {turn}");
                let made = boolean(body, &tool, AND, &mut PlainCx::new().cx(&doc));
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).body;
                let got = areas(&made, |x| matches!(x.surface(), Surface::Sphere(_)));
                // a seam within the resolution of the rib's wall, 8 long, is taken for its rim
                let near = got.iter().zip(&want).all(|(g, w)| (g - w).abs() < 8e-5);
                assert!(got.len() == 2 && near, "{what}: {got:?}, not {want:?}");
                sound(&made, 800.0 + round(-R, R, 0) + other[0], &what);
            }
        }
    }
}

/// The distance from a point, summed over the disc of radius `R` whose centre is at `(x, y)` from it: on a
/// line through the point, at `b` from the centre, the disc is `c = sqrt(R^2 - b^2)` to either side of `a`.
fn off_sum(x: f64, y: f64) -> f64 {
    let d = hypot(x, y);
    let steps = 40_000_i32;
    let turn = |k: i32| PI * (f64::from(k) + 0.5) / f64::from(steps);
    let cube = |z: f64| z * z * z / 3.0;
    let sum: f64 = if d <= R {
        let line = |t: f64| {
            let (a, b) = (d * cos(t), d * sin(t));
            let c = (R * R - b * b).max(0.0).sqrt();
            cube(c + a) + cube(c - a)
        };
        (0..steps).map(|k| line(turn(k))).sum()
    } else {
        // by `b = R sin t`, over the lines that meet the disc
        let line = |t: f64| {
            let (b, c) = (R * sin(t), R * cos(t));
            let a = (d * d - b * b).sqrt();
            (cube(a + c) - cube(a - c)) * c / a
        };
        (0..steps).map(|k| line(turn(k) - FRAC_PI_2)).sum()
    };
    sum * PI / f64::from(steps)
}

/// A cone that falls by a tenth from its apex, over the touch and about it.
#[test]
fn a_cone_leaves_a_face_on_each_boss() {
    let doc = Document::default();
    let mm = Length::from_mm;
    for (i, f) in places().iter().enumerate() {
        let body = part(f, &TWO, 1.0);
        let mut cuts = Vec::new();
        for [x, y] in [
            [0.0_f64, 0.0_f64],
            [0.0, 2e-3],
            [2e-3, 0.0],
            [0.5, 0.0],
            [0.0, 2.0],
            [-1.0, 7.0],
        ] {
            for turn in [0.0, 0.3, FRAC_PI_2] {
                let to = between(Vec3::X, -Vec3::Y, turn);
                let at = on(f, [x, y, 4.0], -Vec3::Z, to);
                let tool = made::cone(&at, [mm(0.0), mm(70.0)], mm(7.0), &doc)
                    .unwrap()
                    .body;
                let what = format!("place {i}, a cone about ({x}, {y}), its seam at {turn}");
                let fall: f64 = TWO.iter().map(|d| off_sum(d[0] - x, d[1] - y)).sum();
                cuts.push(Cut {
                    what,
                    tool,
                    how: AND,
                    areas: vec![1.01_f64.sqrt() * PI * R * R; 2],
                    volume: 800.0 + 8.0 * PI * R * R - 0.1 * fall,
                });
            }
        }
        all_right(&body, &there(i, cuts), R);
    }
}

/// A ring of 30 and 10 that touches the height 4 from above, lying and upright.
#[test]
fn a_ring_leaves_a_face_on_each_boss() {
    let doc = Document::default();
    let mm = Length::from_mm;
    for (i, f) in places().iter().enumerate() {
        let body = part(f, &TWO, 1.0);
        let mut cuts = Vec::new();
        for turn in [0.0, 1e-4, 0.01, 1.0] {
            let to = between(-Vec3::Y, Vec3::X, turn);
            let at = on(f, [0.0, 30.0, 14.0], Vec3::Z, to);
            let tool = made::torus(&at, mm(30.0), mm(10.0), &doc).unwrap().body;
            let what = format!("place {i}, a ring lying, its seam at {turn}");
            cuts.push(topped((what, tool, SUB), &TWO, 1.0, |x, y| {
                let off = (x * x + (y - 30.0) * (y - 30.0)).sqrt() - 30.0;
                let h = (100.0 - off * off).sqrt();
                [14.0 - h, 10.0 / h]
            }));
            let to = between(-Vec3::Z, Vec3::X, turn);
            let at = on(f, [0.0, 0.0, 44.0], Vec3::Y, to);
            let tool = made::torus(&at, mm(30.0), mm(10.0), &doc).unwrap().body;
            let what = format!("place {i}, a ring upright, its seam at {turn}");
            cuts.push(topped((what, tool, SUB), &TWO, 1.0, |x, y| {
                let tube = (100.0 - y * y).sqrt();
                let out = 30.0 + tube;
                let h = (out * out - x * x).sqrt();
                [44.0 - h, 10.0 / tube * out / h]
            }));
        }
        all_right(&body, &there(i, cuts), R);
    }
}

/// The crowns, the dome and the holes with their surfaces as spline surfaces.
#[test]
fn a_spline_surface_leaves_a_face_on_each_boss() {
    let f = &places()[0];
    let body = part(f, &TWO, 1.0);
    let net = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let crown = |u: f64| {
        let h = (2500.0 - u * u).sqrt();
        [h - 46.0, 50.0 / h]
    };
    let mut cuts = Vec::new();
    for turn in [0.0, 0.01, 1.0] {
        let low = [0.0, 0.0, -46.0];
        let along = net(&rod(f, (low, Vec3::X), 50.0, turn, 1.0));
        let what = format!("a crown along, its seam at {turn}");
        cuts.push(topped((what, along, AND), &TWO, 1.0, |_, y| crown(y)));
        let across = net(&rod(f, (low, Vec3::Y), 50.0, turn, 1.0));
        let what = format!("a crown across, its seam at {turn}");
        cuts.push(topped((what, across, AND), &TWO, 1.0, |x, _| crown(x)));
    }
    for (z, x) in [(Vec3::Z, Vec3::X), (Vec3::Y, Vec3::Z), (Vec3::X, Vec3::Z)] {
        let at = on(f, [0.0, 0.0, -46.0], z, x);
        let ball = made::sphere(&at, Length::from_mm(50.0), &Document::default());
        let what = format!("a dome, its pole toward {z:?}");
        let tool = net(&ball.unwrap().body);
        cuts.push(topped((what, tool, AND), &TWO, 1.0, dome));
    }
    all_right(&body, &cuts, R);
}

/// A ring as a spline surface, which is none of the closed forms, leaves one face over both bosses, as it
/// did: offset with its neighbours, each half of it would take a net of its own.
#[test]
fn a_free_spline_surface_leaves_one_face_over_both_bosses() {
    let (f, doc) = (&places()[0], Document::default());
    let at = on(f, [0.0, 0.0, 44.0], Vec3::X, -Vec3::Z);
    let [major, minor] = [30.0, 10.0].map(Length::from_mm);
    let ring = made::torus(&at, major, minor, &doc).unwrap().body;
    let ring = scx_bodyq::nurbs_twin(&ring, &[]).unwrap().body;
    let made = boolean(
        &part(f, &TWO, 1.0),
        &ring,
        SUB,
        &mut PlainCx::new().cx(&doc),
    );
    let got = areas(&made.unwrap().body, |x| {
        matches!(x.surface(), Surface::Nurbs(_))
    });
    assert_eq!(got.len(), 1);
}

/// Four bosses in a ring, each touching the next two, under the dome: four faces. Three in a row: three.
#[test]
fn a_dome_over_more_bosses_leaves_a_face_on_each() {
    let f = &places()[0];
    let doc = Document::default();
    let ring = [[-R, -R], [R, -R], [R, R], [-R, R]];
    let row = [[-2.0 * R, 0.0], [0.0, 0.0], [2.0 * R, 0.0]];
    for (name, discs) in [("a ring", &ring[..]), ("a row", &row[..])] {
        let body = part(f, discs, 1.0);
        let mut cuts = Vec::new();
        for (z, x) in [(Vec3::Z, Vec3::X), (Vec3::Y, Vec3::Z), (Vec3::X, Vec3::Z)] {
            let at = on(f, [0.0, 0.0, -46.0], z, x);
            let tool = made::sphere(&at, Length::from_mm(50.0), &doc).unwrap().body;
            let what = format!("{name}, the pole toward {z:?}");
            cuts.push(topped((what, tool, AND), discs, 1.0, dome));
        }
        all_right(&body, &cuts, R);
    }
}

/// Bosses a little apart, or overlapping by no more than the resolution, have two domed tops; bosses
/// that overlap by more have one. So it is for a part a thousand times as large that touches.
#[test]
fn the_gap_decides_whether_a_dome_leaves_one_face_or_two() {
    let doc = Document::default();
    let f = &places()[0];
    let dome = |s: f64| {
        move |x: f64, y: f64| {
            let h = (2500.0 * s * s - x * x - y * y).sqrt();
            [h - 46.0 * s, 50.0 * s / h]
        }
    };
    let tool = |s: f64| {
        let at = on(f, [0.0, 0.0, -46.0 * s], Vec3::Y, Vec3::Z);
        made::sphere(&at, Length::from_mm(50.0 * s), &doc)
            .unwrap()
            .body
    };
    for gap in [0.1, 1e-3, 9e-6, -5e-6] {
        let discs = [[-R - gap / 2.0, 0.0], [R + gap / 2.0, 0.0]];
        let what = format!("gap {gap}");
        let cut = topped((what, tool(1.0), AND), &discs, 1.0, dome(1.0));
        all_right(&part(f, &discs, 1.0), &[cut], R);
    }
    let body = part(f, &[[-R + 1e-3, 0.0], [R - 1e-3, 0.0]], 1.0);
    let over = op(&body, &tool(1.0), AND);
    let domed = areas(&over, |x| matches!(x.surface(), Surface::Sphere(_)));
    let slope = |x: f64, y: f64| dome(1.0)(x, y)[1];
    let lens = over_lens([-R + 1e-3, 0.0], [R - 1e-3, 0.0], slope);
    // two thirds of its width, `2e-3`, by its length, `2 sqrt(6e-3)`
    assert!(
        (lens - 8.0 / 3.0 * 1e-3 * 6e-3_f64.sqrt()).abs() < 1e-7,
        "{lens}"
    );
    let two = 2.0 * over_disc([R - 1e-3, 0.0], R, slope);
    assert!(
        domed.len() == 1 && (domed[0] - two + lens).abs() < 1e-5,
        "{domed:?}"
    );
    for s in [0.1, 1000.0] {
        let mut cuts = vec![topped(
            (format!("{s} a dome"), tool(s), AND),
            &TWO,
            s,
            dome(s),
        )];
        let low = ([0.0, 0.0, -46.0], Vec3::X);
        let crown = rod(f, low, 50.0, 0.0, s);
        cuts.push(topped(
            (format!("{s} a crown"), crown, AND),
            &TWO,
            s,
            |_, y| dome(s)(0.0, y),
        ));
        all_right(&part(f, &TWO, s), &cuts, R * s);
    }
}

/// The dome 4 high over the touch: the height and the slope, and the ball, its pole toward `z`.
fn dome(x: f64, y: f64) -> [f64; 2] {
    let h = (2500.0 - x * x - y * y).sqrt();
    [h - 46.0, 50.0 / h]
}

fn ball(f: &Frame, z: Vec3) -> Brep {
    let x = if z == Vec3::X { Vec3::Z } else { Vec3::X };
    let at = on(f, [0.0, 0.0, -46.0], z, x);
    made::sphere(&at, Length::from_mm(50.0), &Document::default())
        .unwrap()
        .body
}

/// A hole of radius 1 along x whose axis is `c` beside the touch: its wall crosses the gap's two lines
/// twice, grazes the gap from the one line back to it, or passes it. Each boss is left the integral of
/// the chord `2 sqrt(9 - y^2)` round the hole.
fn bored_beside(beside: &[f64], turns: &[f64]) {
    for (i, f) in places().iter().enumerate() {
        let body = part(f, &TWO, 1.0);
        let mut cuts = Vec::new();
        for &c in beside {
            let chord = |y: f64| 2.0 * (9.0 - y * y).sqrt();
            let step = TAU / 256.0;
            let round: f64 = (0..256).map(|k| chord(c + cos(step * f64::from(k)))).sum();
            let bored = over_disc([0.0, c], 1.0, |_, y| chord(y));
            for &turn in turns {
                cuts.push(Cut {
                    what: format!("place {i}, {c} beside the touch, its seam at {turn}"),
                    tool: rod(f, ([0.0, c, 3.0], Vec3::X), 1.0, turn, 1.0),
                    how: SUB,
                    areas: vec![round * step; 2],
                    volume: 800.0 + 90.0 * PI - 2.0 * bored,
                });
            }
        }
        all_right(&body, &there(i, cuts), R);
    }
}

#[test]
fn a_hole_beside_the_touch_leaves_a_wall_in_each_boss() {
    bored_beside(&[0.01, 0.5, 0.99, 1.01, 1.5], &[0.0, FRAC_PI_2]);
}

#[test]
fn a_hole_that_grazes_the_gap_leaves_a_wall_in_each_boss() {
    bored_beside(&[0.996, 0.9999, 1.0, 1.0001], &[0.0, FRAC_PI_2, -FRAC_PI_2]);
}

#[test]
fn a_hole_that_grazes_the_gaps_rim_leaves_a_wall_in_each_boss() {
    bored_beside(&[1.004, 1.0054, 1.0056], &[0.0, FRAC_PI_2, -FRAC_PI_2]);
}

/// The dome over a part with a round hole in a far corner, with a far corner rounded, and with a far
/// boss that touches nothing: the two tops are as they are without.
#[test]
fn what_lies_far_from_the_gap_changes_nothing() {
    let f = &places()[0];
    let body = part(f, &TWO, 1.0);
    let hole = prism(f, disc([8.0, 8.0], 1.0), [-3.0, 1.0]);
    let corner = op(
        &prism(f, rect([8.0; 2], [11.0; 2]), [-3.0, 1.0]),
        &prism(f, disc([8.0; 2], 2.0), [-4.0, 2.0]),
        SUB,
    );
    let far = prism(f, disc([-7.0, 7.0], 1.0), [-1.0, 5.0]);
    let one = topped(("far".into(), ball(f, Vec3::Y), AND), &TWO, 1.0, dome);
    let boss = over_disc([-7.0, 7.0], 1.0, |x, y| dome(x, y)[1]);
    let under = over_disc([-7.0, 7.0], 1.0, |x, y| dome(x, y)[0]);
    for (what, body, more, off) in [
        ("holed", op(&body, &hole, SUB), None, -2.0 * PI),
        ("rounded", op(&body, &corner, SUB), None, -2.0 * (4.0 - PI)),
        ("a far boss", op(&body, &far, OR), Some(boss), under),
    ] {
        let made = op(&body, &one.tool, AND);
        let round = |x: &Face<'_>| matches!(x.surface(), Surface::Sphere(_));
        let got = areas(&made, round);
        let mut want: Vec<f64> = more.into_iter().chain(one.areas.iter().copied()).collect();
        want.sort_by(f64::total_cmp);
        assert!(
            got.len() == want.len() && got.iter().zip(&want).all(|(g, w)| (g - w).abs() < 1e-6),
            "{what}: {got:?}, not {want:?}"
        );
        sound(&made, one.volume + off, what);
    }
}

/// A hole drilled down the touch: one of radius 0.05 is wider than the closed gap, and leaves each boss
/// a face less half the hole, whichever comes first. One of 0.001 lies in the gap, on the way the face
/// is cut: a face isn't cut through a hole, as in a flat top, and stays one; two cut before stay two.
#[test]
fn a_small_hole_at_the_touch_is_not_cut_through_by_a_dome() {
    let f = &places()[0];
    let body = part(f, &TWO, 1.0);
    let whole = topped((String::new(), ball(f, Vec3::Y), AND), &TWO, 1.0, dome);
    for (r, first) in [(0.05, 2), (1e-3, 1)] {
        let drill = prism(f, disc([0.0; 2], r), [-3.0, 6.0]);
        // at `y` from the touch the discs stand `y^2 / 3` apart, where that is past the closed gap
        let beside = if r > 0.01 {
            4.0 * r * r * r / 18.0
        } else {
            0.0
        };
        let gone = PI * r * r - beside;
        for (what, faces, made) in [
            (
                "drilled first",
                first,
                op(&op(&body, &drill, SUB), &whole.tool, AND),
            ),
            (
                "drilled last",
                2,
                op(&op(&body, &whole.tool, AND), &drill, SUB),
            ),
        ] {
            let got = areas(&made, |x| matches!(x.surface(), Surface::Sphere(_)));
            let (sum, want) = (
                got.iter().sum::<f64>(),
                whole.areas.iter().sum::<f64>() - gone,
            );
            assert_eq!(got.len(), faces, "{what}, {r}: {got:?}");
            assert!((sum - want).abs() < 3e-6, "{what}, {r}: {sum}, not {want}");
            let alike = got.iter().all(|a| (a - got[0]).abs() < 3e-6);
            assert!(alike, "{what}, {r}: {got:?}");
            // 4 deep in the bosses, and 2 in the plate
            sound(&made, whole.volume - 4.0 * gone - 2.0 * PI * r * r, what);
        }
    }
}

/// Bosses domed one by one before they are united, and a later union elsewhere, asked to merge faces
/// across an operand's own edges too: two domed tops. The cut's changes name both as pieces of the
/// ball's one face.
#[test]
fn the_two_faces_stay_two_and_come_from_the_tool() {
    let (f, doc) = (&places()[0], Document::default());
    let plate = prism(f, rect([-10.0; 2], [10.0; 2]), [-2.0, 0.0]);
    let tool = ball(f, Vec3::Y);
    let want = topped((String::new(), tool.clone(), AND), &TWO, 1.0, dome);
    let [left, right] = TWO.map(|d| op(&prism(f, disc(d, R), [-1.0, 5.0]), &tool, AND));
    let domed = |b: &Brep| -> Vec<FaceId> {
        (b.faces()
            .filter(|x| matches!(x.surface(), Surface::Sphere(_))))
        .map(Face::id)
        .collect()
    };
    let as_drawn = |b: &Brep, what: &str| {
        let got = areas(b, |x| matches!(x.surface(), Surface::Sphere(_)));
        let near = got
            .iter()
            .zip(&want.areas)
            .all(|(g, w)| (g - w).abs() < 1e-5);
        assert!(
            got.len() == 2 && near,
            "{what}: {got:?}, not {:?}",
            want.areas
        );
    };
    let united = op(&op(&plate, &left, OR), &right, OR);
    as_drawn(&united, "domed first");
    // each dome ends at a rim of its own beside the touch, and none of either is cut off. The full check
    // names those two rims as one place, which is not of this cut: the two are there without it too.
    let held = |b: &Brep, want: f64| (crate::touching_tops::volume(b) - want).abs() <= 1e-9 * want;
    assert!(held(&united, want.volume), "domed first");
    let mut plain = PlainCx::new();
    let cut = boolean(&part(f, &TWO, 1.0), &tool, AND, &mut plain.cx(&doc)).unwrap();
    as_drawn(&cut.body, "cut");
    sound(&cut.body, want.volume, "cut");
    let of = Origin::Operand(Operand::from_raw(1), Entity::Face(domed(&tool)[0]));
    for x in domed(&cut.body) {
        assert_eq!(cut.changes.faces.origins(x).unwrap().as_slice(), &[of]);
    }
    let far = prism(f, disc([8.0, 8.0], 1.0), [-1.0, 1.0]);
    let across = MergeFaces::AcrossOperandEdges;
    // with the pole or the seam in the gap the cut is in two pieces
    let split = [(Vec3::Z, Vec3::X), (Vec3::Z, Vec3::Y), (Vec3::Y, Vec3::Z)].map(|(z, x)| {
        let at = on(f, [0.0, 0.0, -46.0], z, x);
        let tool = made::sphere(&at, Length::from_mm(50.0), &doc).unwrap().body;
        op(&part(f, &TWO, 1.0), &tool, AND)
    });
    for body in [&united, &cut.body].into_iter().chain(&split) {
        let done = boolean_with(body, &far, OR, across, &mut PlainCx::new().cx(&doc)).unwrap();
        as_drawn(&done.body, "a later union");
        assert_eq!(domed(&done.body), domed(body));
        assert!(held(&done.body, want.volume + PI), "a later union");
    }
}

/// The cut that parts a curved face is paid for: a grant short of the work ends as spent, a set stop as
/// cancelled, and neither gives a body.
#[test]
fn a_short_grant_or_a_stop_ends_the_curved_cut() {
    let (f, doc) = (&places()[0], Document::default());
    let body = part(f, &TWO, 1.0);
    let hole = rod(f, ([0.0, 0.0, 3.0], Vec3::X), 1.0, 0.0, 1.0);
    for (tool, how) in [(ball(f, Vec3::Z), AND), (hole, SUB)] {
        let under = |units: u64| {
            let mut plain = PlainCx::with_budget(units);
            boolean(&body, &tool, how, &mut plain.cx(&doc)).map(|d| d.report.work)
        };
        let all = under(u64::MAX).unwrap();
        let step = 1 + usize::try_from(all / 40).unwrap();
        for units in (0..all).step_by(step).chain([all - 1]) {
            let spent = matches!(under(units), Err(BooleanError::Exhausted { .. }));
            assert!(spent, "{units} of {all}");
        }
        let stop = Stop::new();
        stop.set();
        let halted = boolean(
            &body,
            &tool,
            how,
            &mut PlainCx::new().cx_stopping(&doc, &stop),
        );
        assert!(matches!(halted, Err(BooleanError::Cancelled)));
    }
}

/// Four bosses in a ring, three of whose pairs overlap and one touches: the way round leaves one domed
/// face, through the seam or not. With a small boss that touches the ring outside there are two, and the
/// cut in the ring, which parts nothing, is taken out again.
#[test]
fn a_ring_open_at_one_touch_is_one_face() {
    let (f, doc) = (&places()[0], Document::default());
    let plate = prism(f, rect([-10.0; 2], [10.0; 2]), [-2.0, 0.0]);
    let with = |b: &Brep, d: [f64; 2], r: f64| op(b, &prism(f, disc(d, r), [-1.0, 5.0]), OR);
    let discs = [[-R, -R], [R, -R], [R - 0.05, R - 0.1], [-R, R - 0.1]];
    let ring = discs.iter().fold(plate, |b, &d| with(&b, d, R));
    let more = with(&ring, [R - 0.05 + R + 1.0, R - 0.1], 1.0);
    // the height over the plate and the slope, over the ring and over the small boss
    let sum = |k: usize| {
        let of = |x: f64, y: f64| dome(x, y)[k];
        let all: f64 = discs.iter().map(|&d| over_disc(d, R, of)).sum();
        let [_, b, c, d] = discs;
        all - over_lens(b, c, of) - over_lens(c, d, of) - over_lens(d, discs[0], of)
    };
    let little = |k: usize| over_disc([2.0 * R + 0.95, R - 0.1], 1.0, |x, y| dome(x, y)[k]);
    let (whole, small) = (sum(1), little(1));
    let round = |x: &Face<'_>| matches!(x.surface(), Surface::Sphere(_));
    for (z, x) in [
        (Vec3::Z, Vec3::X),
        (Vec3::Z, -Vec3::Y),
        (Vec3::X, Vec3::Z),
        (Vec3::Y, Vec3::Z),
    ] {
        let at = on(f, [0.0, 0.0, -46.0], z, x);
        let tool = made::sphere(&at, Length::from_mm(50.0), &doc).unwrap().body;
        let [one, two] = [&ring, &more].map(|b| op(b, &tool, AND));
        let (alone, both) = (areas(&one, round), areas(&two, round));
        let what = format!("the pole toward {z:?}, its seam toward {x:?}");
        assert!(
            alone.len() == 1 && both.len() == 2,
            "{what}: {alone:?}, {both:?}"
        );
        let near = [both[0] - small, both[1] - whole, alone[0] - whole];
        assert!(
            near.iter().all(|d| d.abs() < 1e-5),
            "{what}: {alone:?}, {both:?}, not {whole} and {small}"
        );
        for (b, want) in [(&one, sum(0)), (&two, sum(0) + little(0))] {
            sound(b, 800.0 + want, &what);
            // a cut left in the face would be a short edge with the face on both sides; where the seam runs
            // through the gap its piece there is one
            let short = b.edges().filter(|e| {
                let [p, q] = [e.start(), e.end()].map(Vertex::point);
                let of: BTreeSet<FaceId> = e.fins().map(|u| u.face).collect();
                let inside = of.len() == 1 && of.iter().all(|&x| round(&b.face(x).unwrap()));
                inside && p != q && p.distance(q) < 0.02
            });
            assert_eq!(short.count(), usize::from(x == -Vec3::Y), "{what}");
        }
    }
}
