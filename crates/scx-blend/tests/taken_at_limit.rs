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

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::Brep;
use scx_check::{Class, Scope};
use scx_num::fmath;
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

/// Beside a curved side a round's foot does not go linearly with its radius: inside a cylinder of
/// radius 24 a round of `r` stands `d` in from the edge, `r = d - d^2 / 48`. So no ring with
/// such a side is taken at a limit read from one ball: a strip that is there stays where the
/// radius puts it, however thin. The top is 30 x 20, its short sides curved (it closes at 10) or
/// its long ones (at `95 / 12`).
#[test]
fn a_ring_beside_a_curved_side_is_never_moved_to_its_limit() {
    let curved = |r: f64| 24.0 - (576.0 - 48.0 * r).sqrt();
    let mut wrong = Vec::new();
    // (the last strip of the first kind, 1.8e-5 wide, has a short side that closes on one vertex,
    // where the faces round it are not connected, `VertexNotManifold`: such a body is refused by
    // name, row PF7932)
    for (ends, size, sound) in [
        (true, 9.0, true),
        (true, 10.0 - 3e-5, true),
        (true, 10.0 - 0.9e-5, false),
        (false, 7.5, true),
        (false, 95.0 / 12.0 - 0.9e-5, true),
    ] {
        let b = round_sided(ends);
        let top = edges_at(&b, &ring([30.0, 20.0, 0.0], 0.0));
        let what = format!("ends curved {ends}, {size}");
        match round(&b, &top, size) {
            Err(InsertError::Pinched { .. }) if !sound => {}
            Err(e) => wrong.push(format!("{what}: refused: {e:.260}")),
            Ok(o) => {
                let want = if ends {
                    [curved(size), size]
                } else {
                    [size, curved(size)]
                };
                let at = strip_corner(&o);
                let off = (at[0] - want[0]).abs().max((at[1] - want[1]).abs());
                let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
                println!("{what}: {at:?}, clean {}", report.is_clean());
                if off > 1e-7 || !report.is_clean() {
                    wrong.push(format!("{what}: {at:?}, not {want:?}; {report:.200?}"));
                }
            }
        }
    }
    // past the long sides' own limit, short of the size one ball read off it (9.99375): no body
    let b = round_sided(false);
    let top = edges_at(&b, &ring([30.0, 20.0, 0.0], 0.0));
    for size in [9.0, 9.99374, 9.99375] {
        if let Ok(o) = round(&b, &top, size) {
            wrong.push(format!("{size} on the long sides: volume {}", vol(&o)));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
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
        Err(InsertError::TooLarge { fits, .. }) => assert!(fits < size && fits > 9.99, "{fits}"),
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
