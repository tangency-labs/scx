// Written for solidcorex. Apache-2.0.
//! Two upright bosses on a plate touch along a line, and a curved face cuts across them later: it
//! leaves a face on each boss (#3608), as a flat cut does ([`crate::touching_tops`]). The seams and
//! poles of the cutting surface lie in many places about the touch, as the part doesn't depend on them.
//!
//! Every area and volume is an integral over the bosses' discs, drawn from the height of the cut and
//! the slope of its surface there, summed here on its own.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{MergeFaces, PlainCx};
use scx_brep::{Brep, Document, Face};
use scx_num::budget::Stop;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

use crate::touching_tops::{AND, OR, R, SUB, areas, disc, places, prism, rect};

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
        crate::touching_tops::op(&b, &boss, OR)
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
    // a closed gap adds under 1e-5 x its width to a face, 0.011 or for a part 1000 times as large 0.35
    let near = |(g, w): (&f64, &f64)| (g - w).abs() <= 1e-6 * wall.max(1.0) + 1e-9 * w;
    let as_drawn = got.len() == cut.areas.len() && got.iter().zip(&cut.areas).all(near);
    let v = crate::touching_tops::volume(made);
    let r = scx_check::check(made, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    let solid = r.list.is_empty() && r.class == scx_check::Class::Solid;
    let right = as_drawn && solid && (v - cut.volume).abs() <= 1e-8 * cut.volume;
    (!right).then(|| {
        let (what, want) = (&cut.what, &cut.areas);
        format!("{what}: {got:?}, not {want:?}; {v}, not {}; {r:?}", cut.volume)
    })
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
    made::cylinder(&at, r, long, &Document::default()).unwrap().body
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
            cuts.push(topped((what("crown along"), along, AND), &TWO, 1.0, |_, y| crown(y)));
            let across = rod(f, (low, Vec3::Y), 50.0, turn, 1.0);
            cuts.push(topped((what("crown across"), across, AND), &TWO, 1.0, |x, _| crown(x)));
            let high = [0.0, 0.0, 14.0];
            let tool = rod(f, (high, Vec3::X), 10.0, turn + PI, 1.0);
            cuts.push(topped((what("groove"), tool, SUB), &TWO, 1.0, groove));
        }
        all_right(&body, &cuts, R);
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
        all_right(&body, &cuts, R);
    }
}

/// Domes of radius 50 about (0, 0, -46), 4 high at the touch. The pole of the surface is laid in the
/// gap's middle, in it off the middle, beside it and far off, with the seam from it in three ways.
#[test]
fn a_dome_leaves_a_face_on_each_boss_wherever_its_pole_is() {
    let doc = Document::default();
    let dome = |x: f64, y: f64| {
        let h = (2500.0 - x * x - y * y).sqrt();
        [h - 46.0, 50.0 / h]
    };
    for (i, f) in places().iter().enumerate() {
        let body = part(f, &TWO, 1.0);
        let mut cuts = Vec::new();
        for [x, y] in [
            [0.0, 0.0],
            [0.0, 2e-3],
            [3e-6, 1e-3],
            [2e-5, 0.0],
            [2e-3, 1e-3],
            [0.02, 0.0],
            [0.0, 0.02],
            [-0.5, 0.0],
            [1.4, 0.3],
            [1.6, 0.0],
            [0.0, 4.0],
            [50.0, 0.0],
            [0.0, 50.0],
        ] {
            let pole = Vec3::new(x, y, (2500.0 - x * x - y * y).sqrt());
            for turn in [0.0, 0.6, FRAC_PI_2] {
                let to = if x.abs() > 40.0 { Vec3::Z } else { Vec3::X };
                let to = between(to, Vec3::new(0.2, 1.0, 0.1), turn);
                let at = on(f, [0.0, 0.0, -46.0], pole, to);
                let tool = made::sphere(&at, Length::from_mm(50.0), &doc).unwrap().body;
                let what = format!("place {i}, the pole over ({x}, {y}), its seam at {turn}");
                cuts.push(topped((what, tool, AND), &TWO, 1.0, dome));
            }
        }
        all_right(&body, &cuts, R);
    }
}

/// A cone that falls by a tenth from its apex, over the touch and about it, and a ring of 30 and 10
/// that touches the height 4 from above, lying and upright.
#[test]
fn a_cone_and_a_ring_leave_a_face_on_each_boss() {
    let doc = Document::default();
    let mm = Length::from_mm;
    for (i, f) in places().iter().enumerate() {
        let body = part(f, &TWO, 1.0);
        let mut cuts = Vec::new();
        for [x, y] in [[0.0, 0.0], [0.0, 2e-3], [2e-3, 0.0], [0.5, 0.0], [0.0, 2.0], [-1.0, 7.0]] {
            for turn in [0.0, 0.3, FRAC_PI_2] {
                let to = between(Vec3::X, -Vec3::Y, turn);
                let at = on(f, [x, y, 4.0], -Vec3::Z, to);
                let tool = made::cone(&at, [mm(0.0), mm(70.0)], mm(7.0), &doc).unwrap().body;
                let what = format!("place {i}, a cone about ({x}, {y}), its seam at {turn}");
                let slope = 1.01_f64.sqrt();
                cuts.push(topped((what, tool, AND), &TWO, 1.0, |p, q| {
                    let off = ((p - x) * (p - x) + (q - y) * (q - y)).sqrt();
                    [4.0 - 0.1 * off, slope]
                }));
            }
        }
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
        all_right(&body, &cuts, R);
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
    all_right(&body, &cuts, R);
}

/// Four bosses in a ring, each touching the next two, under the dome: four faces. Three in a row: three.
#[test]
fn a_dome_over_more_bosses_leaves_a_face_on_each() {
    let f = &places()[0];
    let doc = Document::default();
    let dome = |x: f64, y: f64| {
        let h = (2500.0 - x * x - y * y).sqrt();
        [h - 46.0, 50.0 / h]
    };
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
        made::sphere(&at, Length::from_mm(50.0 * s), &doc).unwrap().body
    };
    for gap in [0.1, 1e-3, 9e-6, -5e-6] {
        let discs = [[-R - gap / 2.0, 0.0], [R + gap / 2.0, 0.0]];
        let what = format!("gap {gap}");
        let cut = topped((what, tool(1.0), AND), &discs, 1.0, dome(1.0));
        all_right(&part(f, &discs, 1.0), &[cut], R);
    }
    let body = part(f, &[[-R + 1e-3, 0.0], [R - 1e-3, 0.0]], 1.0);
    let over = crate::touching_tops::op(&body, &tool(1.0), AND);
    let domed = areas(&over, |x| matches!(x.surface(), Surface::Sphere(_)));
    assert_eq!(domed.len(), 1, "{domed:?}");
    for s in [0.1, 1000.0] {
        let mut cuts = vec![topped((format!("{s} a dome"), tool(s), AND), &TWO, s, dome(s))];
        let low = ([0.0, 0.0, -46.0], Vec3::X);
        let crown = rod(f, low, 50.0, 0.0, s);
        cuts.push(topped((format!("{s} a crown"), crown, AND), &TWO, s, |_, y| dome(s)(0.0, y)));
        all_right(&part(f, &TWO, s), &cuts, R * s);
    }
}
