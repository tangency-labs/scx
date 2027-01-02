// Written for solidcorex. Apache-2.0.
//! Sweeps reported against another kernel, built here from their sizes.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

#[path = "../../scx-make/tests/issue_kit/mod.rs"]
mod issue_kit;

use core::f64::consts::{FRAC_PI_2, PI};

use issue_kit::{
    BOTH, Kit, Wrong, X, Y, circle, edge_at, face_at, frame, misses, mm, polygon, short,
};
use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::BooleanOp;
use scx_brep::op::Proofs;
use scx_brep::{Brep, FaceId};
use scx_make::loft::LoftError;
use scx_make::{MakeError, Orientation, PathFrame, Refusal, Shape};
use scx_num::budget::Budget;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_paths::{
    Helix, PathPiece, PathSeg, PathSweepCause, PointPath, SpaceBezier, sweep_helix,
    sweep_point_path,
};
use scx_planar::Segment;

/// `outer` in the plane of `f` swept along `segs`, square to them.
fn swept(
    k: Kit,
    f: &Frame,
    outer: Vec<Segment>,
    segs: Vec<PathSeg>,
) -> Result<Brep, PathSweepCause> {
    let region = k.region(outer);
    let path = PointPath {
        pieces: vec![PathPiece::Segs(segs)],
    };
    let how = PathFrame::Shaped(Shape {
        orientation: Orientation::Perpendicular,
        twist: 0.0,
        end_scale: 1.0,
    });
    k.cx(|cx| {
        sweep_point_path(&region, f, &path, &how, cx, &mut Budget::unlimited()).map(|m| m.body)
    })
}

/// The length of the cubics `spans`: Simpson's rule on the speed.
fn length(spans: &[[[f64; 2]; 4]]) -> f64 {
    let speed = |s: &[[f64; 2]; 4], t: f64| {
        let w = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
        let part = |i: usize| -> f64 {
            s.windows(2)
                .zip(w)
                .map(|(v, w)| 3.0 * w * (v[1][i] - v[0][i]))
                .sum()
        };
        part(0).hypot_of(part(1))
    };
    let steps = 2000;
    spans
        .iter()
        .map(|s| {
            (0..=steps)
                .map(|i| {
                    let w = if i == 0 || i == steps {
                        1.0
                    } else if i % 2 == 1 {
                        4.0
                    } else {
                        2.0
                    };
                    w * speed(s, f64::from(i) / f64::from(steps)) / (3.0 * f64::from(steps))
                })
                .sum::<f64>()
        })
        .sum()
}

/// The cubics `spans` as a path in the plane `z = 0`.
fn flat(spans: &[[[f64; 2]; 4]]) -> Vec<PathSeg> {
    spans
        .iter()
        .map(|s| {
            let at = s.map(|v| Point3::new(v[0], v[1], 0.0));
            PathSeg::Bezier(SpaceBezier::cubic(at).unwrap())
        })
        .collect()
}

/// A disc swept along a spline of three spans whose tightest bend has a radius of 18.763 (#31):
/// up to that radius a tube of its section times the path's length, past it a refusal.
#[test]
fn a_disc_is_swept_up_to_the_paths_tightest_bend() {
    let q = [
        [0.0, 0.0],
        [0.0, 40.0],
        [-10.0, 60.0],
        [-40.0, 62.0],
        [-62.0, 45.0],
        [-65.0, 10.0],
    ];
    let mix =
        |a: [f64; 2], b: [f64; 2], t: f64| [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
    // the spline's spans (knots 0, 0, 0, 0, 1, 2, 3, 3, 3, 3)
    let [_, _, q2, q3, _, _] = q;
    let (a, b) = (mix(q[1], q2, 0.5), mix(q2, q3, 1.0 / 3.0));
    let (c, d) = (mix(q2, q3, 2.0 / 3.0), mix(q3, q[4], 0.5));
    let (m, n) = (mix(a, b, 0.5), mix(c, d, 0.5));
    let spans = [[q[0], q[1], a, m], [m, b, c, n], [n, d, q[4], q[5]]];
    let long = length(&spans);
    let segs = flat(&spans);
    let mut wrong = Wrong::default();
    for k in [Kit(Proofs::Sample)] {
        for (r, built) in [(18.6, true), (19.0, false)] {
            let what = format!("radius {r}");
            let o = swept(k, &frame([0.0; 3], Y, X), circle(r), segs.clone());
            if built {
                // the walls are fitted: 1e-6 over some 16000 of wall
                let o = o.map_err(|e| short(&e));
                wrong.solid((&what, k), o, (PI * r * r * long, 0.02), None);
            } else {
                match o {
                    Ok(_) => wrong.say(&what, k, "built"),
                    Err(PathSweepCause::Make(MakeError::Refused(Refusal::TightArc {
                        radius,
                        ..
                    }))) if !misses(radius, 18.763, 1e-3) => {}
                    Err(e) => wrong.say(&what, k, short(&e)),
                }
            }
        }
    }
    wrong.done();
}

trait Hypot {
    fn hypot_of(self, other: f64) -> f64;
}

impl Hypot for f64 {
    fn hypot_of(self, other: f64) -> f64 {
        (self * self + other * other).sqrt()
    }
}

/// The cubic quarter turn of #2452, tightest at both its ends, about a radius of 6.
const QUARTER: [[f64; 2]; 4] = [[0.0, 0.0], [4.0, 0.0], [8.0, 4.0], [8.0, 8.0]];

/// The corners of a rectangle from `x0` to `x1` across the path, `h` high about it. In the frames
/// here `x` runs to the left of a path that starts along the world's x.
fn tall([x0, x1]: [f64; 2], h: f64) -> Vec<[f64; 2]> {
    let y = 0.5 * h;
    vec![[x0, -y], [x1, -y], [x1, y], [x0, y]]
}

/// The area of the outline `c`, and its first moment about the path along x.
fn area_and_moment(c: &[[f64; 2]]) -> (f64, f64) {
    let ends = c.iter().zip(c.iter().cycle().skip(1));
    ends.fold((0.0, 0.0), |(a, m), (p, q)| {
        let cross = p[0] * q[1] - q[0] * p[1];
        (a + cross / 2.0, m + (p[0] + q[0]) * cross / 6.0)
    })
}

/// `c` in the plane square to the path but for `tilt` degrees about z, swept along `spans`, which
/// turn left by `turn` in all. Its volume by hand: a point `r` along the profile's x moves by
/// `T - kappa r x` per unit of path, `T` the tangent, which crosses the profile at the cosine of the
/// tilt less `kappa r`. So it is the area times the length times that cosine, less the first moment
/// times the turn (Pappus).
fn along(
    k: Kit,
    c: &[[f64; 2]],
    spans: &[[[f64; 2]; 4]],
    (turn, tilt): (f64, f64),
) -> (Result<Brep, PathSweepCause>, f64) {
    let (sn, cs) = (sin(tilt.to_radians()), cos(tilt.to_radians()));
    let f = frame([0.0; 3], [cs, sn, 0.0], [-sn, cs, 0.0]);
    let (area, moment) = area_and_moment(c);
    let want = area * length(spans) * cs - moment * turn;
    (swept(k, &f, polygon(c), flat(spans)), want)
}

/// Checks that a sweep is refused for the bend of `radius`, `reach` towards its centre.
fn too_tight(
    wrong: &mut Wrong,
    (what, k): (&str, Kit),
    r: Result<Brep, PathSweepCause>,
    [radius, reach]: [f64; 2],
) {
    match r {
        Ok(_) => wrong.say(what, k, "built"),
        Err(PathSweepCause::Make(MakeError::Refused(Refusal::TightArc {
            radius: r,
            reach: d,
            ..
        }))) if !misses(r, radius, 1e-5 * radius) && !misses(d, reach, 1e-9 * reach) => {}
        Err(e) => wrong.say(what, k, short(&e)),
    }
}

/// #2452: only what a profile reaches in the path's plane towards the inside of a bend counts, not
/// how tall it stands across it. Bars 5.7 wide each way of the path build, square to it and
/// a hundredth of a degree off, at a hundredth and a thousand times the size; one 6.2 wide is
/// refused by its half width.
#[test]
fn a_tall_bar_is_swept_round_a_flat_bend() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for (scale, tilt) in [(1.0, 0.0), (1000.0, 0.0), (0.01, 0.0), (1.0, 0.01)] {
            let span = [QUARTER.map(|p| p.map(|x| x * scale))];
            for [w, h] in [[4.0, 11.4], [4.0, 20.0], [11.4, 4.0]] {
                let what = format!("{w} x {h}, {scale} times, tilted {tilt}");
                let c = tall([-0.5 * w * scale, 0.5 * w * scale], h * scale);
                let (r, want) = along(k, &c, &span, (FRAC_PI_2, tilt));
                let r = r.map_err(|e| short(&e));
                wrong.solid((&what, k), r, (want, 1e-7 * want), Some(6));
            }
            if tilt == 0.0 {
                let c = tall([-6.2 * scale, 6.2 * scale], scale);
                let (r, _) = along(k, &c, &span, (FRAC_PI_2, tilt));
                let what = format!("12.4 x 1, {scale} times");
                too_tight(&mut wrong, (&what, k), r, [6.0 * scale, 6.2 * scale]);
            }
        }
    }
    wrong.done();
}

/// #2452: the side of a profile that faces the bend is held to its radius, the other is not. The
/// bend turns left, or right along the mirrored path; on a path that bends both ways, each side is
/// held to the bends towards it.
#[test]
fn the_side_facing_the_bend_counts() {
    let mut wrong = Wrong::default();
    let right = [QUARTER.map(|[x, y]| [x, -y])];
    // tightest radius 10.42 each way
    let both = [[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [20.0, 10.0]]];
    for k in BOTH.map(Kit) {
        for (what, spans, turn, x, reach) in [
            ("out 15", [QUARTER], FRAC_PI_2, [-15.0, 2.0], None),
            ("in 6.5", [QUARTER], FRAC_PI_2, [-1.0, 6.5], Some(6.5)),
            ("right, out 15", right, -FRAC_PI_2, [-2.0, 15.0], None),
            ("right, in 6.5", right, -FRAC_PI_2, [-6.5, 1.0], Some(6.5)),
            ("both ways, 5 to the left", both, 0.0, [-1.0, 5.0], None),
            ("both ways, 5 to the right", both, 0.0, [-5.0, 1.0], None),
        ] {
            let (r, want) = along(k, &tall(x, 20.0), &spans, (turn, 0.0));
            if let Some(reach) = reach {
                too_tight(&mut wrong, (what, k), r, [6.0, reach]);
            } else {
                let r = r.map_err(|e| short(&e));
                wrong.solid((what, k), r, (want, 1e-7 * want), Some(6));
            }
        }
        // an L, its foot 3 towards the bend at the bottom
        let ell = [
            [-1.0, -8.0],
            [3.0, -8.0],
            [3.0, -7.0],
            [0.0, -7.0],
            [0.0, 8.0],
            [-1.0, 8.0],
        ];
        let (r, want) = along(k, &ell, &[QUARTER], (FRAC_PI_2, 0.0));
        let r = r.map_err(|e| short(&e));
        wrong.solid(("L", k), r, (want, 1e-7 * want), Some(8));
    }
    wrong.done();
}

/// Four quarter cubics, a ring of half width `a` that starts along x at its lowest point, `b` high
/// below its widest place and `c` over it.
fn ring(a: f64, b: f64, c: f64) -> [[[f64; 2]; 4]; 4] {
    let k = 0.552_284_749_830_793_4;
    let up = b + c;
    [
        [[0.0, 0.0], [a * k, 0.0], [a, b - b * k], [a, b]],
        [[a, b], [a, b + c * k], [a * k, up], [0.0, up]],
        [[0.0, up], [-a * k, up], [-a, b + c * k], [-a, b]],
        [[-a, b], [-a, b - b * k], [-a * k, 0.0], [0.0, 0.0]],
    ]
}

/// #2452: a closed egg with a profile taller than its bends' radius is a ring of four walls.
#[test]
fn a_tall_bar_is_swept_round_a_closed_egg() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let (r, want) = along(
            k,
            &tall([-2.0, 2.0], 8.0),
            &ring(5.0, 6.0, 8.0),
            (2.0 * PI, 0.0),
        );
        let r = r.map_err(|e| short(&e));
        wrong.solid(("egg", k), r, (want, 1e-7 * want), Some(4));
        // tightest radius 3.17898: a hundredth short of it, low and tall
        for h in [1.0, 20.0] {
            let c = tall([-2.0, 3.169], h);
            let (r, want) = along(k, &c, &ring(5.0, 6.0, 8.0), (2.0 * PI, 0.0));
            let r = r.map_err(|e| short(&e));
            let what = format!("egg, 3.169 in, {h} high");
            wrong.solid((&what, k), r, (want, 1e-7 * want), Some(4));
        }
    }
    wrong.done();
}

/// Half a turn of radius 6 in two cubics, 14 straight before and after: its curvature starts and
/// ends at the lines all at once, and its tightest radius is 5.9523.
fn hairpin() -> Vec<PathSeg> {
    let k = 6.0 * 0.552_284_749_830_793_4;
    let line = |a: [f64; 2], b: [f64; 2]| {
        let [a, b] = [a, b].map(|[x, y]| Point3::new(x, y, 0.0));
        PathSeg::Line { a, b }
    };
    let mut segs = vec![line([0.0, 0.0], [14.0, 0.0])];
    segs.extend(flat(&[
        [[14.0, 0.0], [14.0 + k, 0.0], [20.0, 6.0 - k], [20.0, 6.0]],
        [[20.0, 6.0], [20.0, 6.0 + k], [14.0 + k, 12.0], [14.0, 12.0]],
    ]));
    segs.push(line([14.0, 12.0], [0.0, 12.0]));
    segs
}

/// A profile that almost reaches a bend's centre, its walls there turning about a few microns:
/// they run on as its sections do, to the last of them, at every height and size. With less left
/// than the fitted walls follow, it is refused for the bend, at every height too.
#[test]
fn a_bar_is_swept_almost_to_the_bend_s_centre() {
    let mut wrong = Wrong::default();
    let arc = length(&[[
        [14.0, 0.0],
        [17.313_708_498_984_76, 0.0],
        [20.0, 2.686_291_501_015_239_6],
        [20.0, 6.0],
    ]]);
    for k in BOTH.map(Kit) {
        for (left, scale) in [(0.003, 1.0), (0.003, 0.1), (0.003, 10.0), (0.0002, 1.0)] {
            for h in [1.0, 20.0] {
                let what = format!("{left} left, {h} high, {scale} times");
                let x = 6.0 - left;
                let c = tall([-x * scale, x * scale], h * scale);
                let span = [QUARTER.map(|p| p.map(|x| x * scale))];
                let (r, want) = along(k, &c, &span, (FRAC_PI_2, 0.0));
                if left > 0.001 {
                    let r = r.map_err(|e| short(&e));
                    wrong.solid((&what, k), r, (want, 1e-7 * want), Some(6));
                } else {
                    too_tight(&mut wrong, (&what, k), r, [6.0, x]);
                }
            }
        }
        // where a line runs into the bend: 5.25 to 5.9 of 5.9523 towards it
        for w in [10.5, 11.0, 11.4, 11.8] {
            for h in [1.0, 20.0] {
                let c = polygon(&tall([-0.5 * w, 0.5 * w], h));
                let r = swept(k, &frame([0.0; 3], X, Y), c, hairpin());
                let want = w * h * (28.0 + 2.0 * arc);
                let r = r.map_err(|e| short(&e));
                let what = format!("hairpin {w} x {h}");
                wrong.solid((&what, k), r, (want, 1e-7 * want), None);
            }
        }
    }
    wrong.done();
}

/// The path's plane is looked for in two passes over its points, which are paid for before: 800
/// cubics along one line, which lie in none, cost no more units than there are pieces and sides, after
/// the two for each side and two for the loop that reading the profile's numbers takes.
#[test]
fn the_look_for_the_path_s_plane_is_paid() {
    let spans: Vec<[[f64; 2]; 4]> = (0..800)
        .map(|i| [0, 1, 2, 3].map(|j| [f64::from(3 * i + j), 0.0]))
        .collect();
    let k = Kit(Proofs::Sample);
    let region = k.region(polygon(&tall([-2.0, 2.0], 2.0)));
    let path = PointPath {
        pieces: vec![PathPiece::Segs(flat(&spans))],
    };
    let how = PathFrame::Shaped(Shape {
        orientation: Orientation::Perpendicular,
        twist: 0.0,
        end_scale: 1.0,
    });
    for limit in [0, 10, 804] {
        let mut budget = Budget::new(limit);
        let r = k.cx(|cx| {
            let f = frame([0.0; 3], X, Y);
            sweep_point_path(&region, &f, &path, &how, cx, &mut budget).map(|m| m.body)
        });
        assert!(
            matches!(
                r,
                Err(PathSweepCause::Make(MakeError::Loft(LoftError::Exhausted(x)))) if x.limit == limit
            ),
            "{limit}: {}",
            short(&r.map(|_| "built"))
        );
        assert!(budget.used() <= 10 + 805, "{budget:?}");
    }
}

/// A profile that reaches out from every bend folds at none, but round one and a half turns of a
/// widening spiral it runs into the turn before: refused by name, and built where it stops short.
#[test]
fn a_bar_that_meets_its_own_next_turn_is_refused() {
    let k = 0.552_284_749_830_793_4;
    let (mut at, mut spans) = ([0.0, 0.0], Vec::new());
    for (i, r) in (0..6_u32).zip([10.0, 12.0, 14.0, 16.0, 18.0, 20.0]) {
        let t = f64::from(i) * FRAC_PI_2;
        let (u, n) = ([cos(t), sin(t)], [-sin(t), cos(t)]);
        let on = |x: f64, y: f64| [0, 1].map(|j| at[j] + r * (x * u[j] + y * n[j]));
        let end = on(1.0, 1.0);
        spans.push([at, on(k, 0.0), on(1.0, 1.0 - k), end]);
        at = end;
    }
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let turn = 3.0 * PI;
        match along(k, &tall([-14.0, 1.0], 4.0), &spans, (turn, 0.0)).0 {
            Err(PathSweepCause::Make(MakeError::Refused(Refusal::MeetsItself { .. }))) => {}
            r => wrong.say("14 out", k, short(&r.map(|_| "built"))),
        }
        let (r, want) = along(k, &tall([-3.0, 1.0], 24.0), &spans, (turn, 0.0));
        let r = r.map_err(|e| short(&e));
        wrong.solid(("3 out", k), r, (want, 1e-6 * want), None);
    }
    wrong.done();
}

/// A square swept along three tangent top edges of a box and cut from it, its inner side
/// through the middle of the rounded corner (#48), and one a tenth smaller.
#[test]
fn a_rebate_is_cut_round_a_corner_of_its_own_radius() {
    let g = |x: f64, y: f64| Point3::new(x, y, 20.0);
    let path = vec![
        PathSeg::Line {
            a: g(0.0, 0.0),
            b: g(98.0, 0.0),
        },
        PathSeg::Arc {
            a: g(98.0, 0.0),
            centre: g(98.0, 2.0),
            axis: Vec3::Z,
            angle: FRAC_PI_2,
        },
        PathSeg::Line {
            a: g(100.0, 2.0),
            b: g(100.0, 100.0),
        },
    ];
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = k.block([0.0; 3], [100.0, 100.0, 20.0]);
        let ask = BlendAsk {
            edges: vec![edge_at(&b, [100.0, 0.0, 10.0])],
            size: Size::Radius(mm(2.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let b = k.cx(|cx| blend(&b, &[ask], cx).unwrap().done.body);
        for s in [2.0, 1.9] {
            let what = format!("{s} square");
            let outer = polygon(&[[0.0, -s], [s, -s], [s, 0.0], [0.0, 0.0]]);
            match swept(k, &frame([0.0, 0.0, 20.0], X, Y), outer, path.clone()) {
                Ok(t) => {
                    let bend = 0.25 * PI * (4.0 - (2.0 - s) * (2.0 - s)) * s;
                    let want = 200000.0 - (4.0 - PI) * 20.0 - 2.0 * 98.0 * s * s - bend;
                    let r = k.join(&b, &t, BooleanOp::Subtract);
                    wrong.solid((&what, k), r, (want, 1e-5), None);
                }
                Err(e) => wrong.say(&what, k, short(&e)),
            }
        }
    }
    wrong.done();
}

/// A square section between the radii `r` and height `z`, turned up a screw about z that starts
/// at `turn` degrees and `from` high.
fn coil(
    k: Kit,
    [r0, r1, z0, z1]: [f64; 4],
    [turn, from]: [f64; 2],
    pitch: f64,
    turns: f64,
) -> Brep {
    let a = turn.to_radians();
    let out = [cos(a), sin(a), 0.0];
    let f = frame([0.0, 0.0, from], [out[1], -out[0], 0.0], out);
    let region = k.region(polygon(&[[r0, z0], [r1, z0], [r1, z1], [r0, z1]]));
    let helix = Helix {
        pitch,
        turns,
        law: &[],
    };
    k.cx(|cx| {
        sweep_helix(&region, &f, f.origin(), f.y().as_vec(), &helix, cx)
            .unwrap()
            .body
    })
}

/// A spring's outer wall moved out (#62): the spring of the wider section. One turn here, four
/// in the issue.
#[test]
fn a_springs_outer_wall_moves_out() {
    let mut wrong = Wrong::default();
    let k = Kit(Proofs::Sample);
    let turns = 1.0;
    let b = coil(k, [8.0, 12.0, 0.0, 4.0], [0.0, 0.0], 6.0, turns);
    wrong.solid(
        ("spring", k),
        Ok(b.clone()),
        (320.0 * PI * turns, 1e-4),
        None,
    );
    let mut outer: Vec<FaceId> = (0..36)
        .map(|i| {
            let a = (10.0 * f64::from(i) + 5.0) * turns;
            let t = a.to_radians();
            face_at(&b, [12.0 * cos(t), 12.0 * sin(t), 2.0 + a / 60.0])
        })
        .collect();
    outer.sort_unstable();
    outer.dedup();
    let moves: Vec<_> = outer.into_iter().map(|f| (f, mm(1.0))).collect();
    let r = k.cx(|cx| {
        offset_faces(&b, &moves, Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| short(&e))
    });
    wrong.solid(("moved out", k), r, (420.0 * PI * turns, 1e-4), None);
    wrong.done();
}

/// A coil made whole and made in two parts, their common part and their difference (#73): one
/// turn from the x axis, and three that start at 200 degrees.
#[test]
fn a_coil_in_two_parts_is_the_whole_coil() {
    coil_in_two_parts(0.0, 0.4, 1.0);
}

/// As [`a_coil_in_two_parts_is_the_whole_coil`].
#[test]
fn a_coil_of_three_turns_in_two_parts_is_the_whole_coil() {
    coil_in_two_parts(200.0, 1.4, 3.0);
}

/// `turns` turns from `start` degrees on, the first part of them `first` long.
fn coil_in_two_parts(start: f64, first: f64, turns: f64) {
    let mut wrong = Wrong::default();
    let k = Kit(Proofs::Sample);
    let s = [46.0, 54.0, -4.0, 4.0];
    let whole = coil(k, s, [start, 0.0], 20.0, turns);
    let parts = k.union(
        &coil(k, s, [start, 0.0], 20.0, first),
        &coil(
            k,
            s,
            [start + 360.0 * first, 20.0 * first],
            20.0,
            turns - first,
        ),
    );
    let want = 2.0 * PI * 50.0 * 64.0 * turns;
    let both = k.join(&whole, &parts, BooleanOp::Intersect);
    wrong.solid(("common part", k), both, (want, 1e-4), Some(6));
    match k.join(&whole, &parts, BooleanOp::Subtract) {
        Ok(b) if b.faces().count() == 0 => {}
        Ok(b) => wrong.say("difference", k, format!("{} faces left", b.faces().count())),
        Err(e) => wrong.say("difference", k, e),
    }
    wrong.done();
}
