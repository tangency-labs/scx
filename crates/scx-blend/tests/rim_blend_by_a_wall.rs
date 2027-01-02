// Written for solidcorex. Apache-2.0.
//! A blend of a hole's rim on a plate's top face where a wall stands on that face 1 mm off the
//! rim (row `PF5377`, SolidCraft's `box_tangent_circle`): the blend's contact line on the top
//! face would lie under the wall's foot. The blend users draw is the hole's, kept at its size,
//! cut off by the wall carried on down into the plate (the rule of row `PF5313`, the pin's
//! `blend_into_walls`): the wall stays whole and nothing hangs over the blend. The same for a
//! wall that is one side of a step, the side of a pocket the hole is in, or the side of a boss.
//! That is the round's rule. A chamfer keeps the owner's ruling d7 (D69 A, row PF5564): built as
//! if the wall went on below the face, the whole ring taken, the wall's foot standing over it.
//!
//! The plate is (0, 0, -10)-(40, 30, 0); the hole of radius [`HOLE`] about (20, 14) is 5 deep;
//! the wall's foot is the line y = 20, [`GAP`] off the rim.
//!
//! Where along its foot a wall stands nearest the rim makes no difference to the blend: the last
//! tests move the hole along walls up to 2000 long, straight, round and leaning ones.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::TAU;

use scx_blend::InsertError;
use scx_brep::{Brep, EdgeId};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::relations::{Map, moved};

use crate::sc::{
    SEAM_ANGLE, block, chamfer, chamfer_cut_under, cut, cylinder, edge_at, extrude_in, frame,
    polygon, rel, round, round_cut_under, sound, union, vol,
};

const HOLE: f64 = 5.0;
const GAP: f64 = 1.0;
/// The hole's centre, x and y.
const CX: f64 = 20.0;
const CY: f64 = 14.0;

/// Where the wall stands on the plate.
#[derive(Debug, Clone, Copy)]
enum Wall {
    /// A step: the wall (0, 20, 0)-(40, 30, 10) spans the plate.
    Step,
    /// A pocket (2, 2, 0)-(38, 20, 10) in a block (0, 0, 0)-(40, 30, 10) on the plate.
    Pocket,
    /// A boss (10, 20, 0)-(30, 26, 10).
    Boss,
}

/// The plate with the wall and the hole, and the faces it has.
fn part(wall: Wall) -> (Brep, usize) {
    let plate = block([0.0, 0.0, -10.0], [40.0, 30.0, 10.0]);
    let (with_wall, faces) = match wall {
        Wall::Step => (
            union(&plate, &block([0.0, 20.0, 0.0], [40.0, 10.0, 10.0])),
            8,
        ),
        Wall::Pocket => {
            let rim = cut(
                &block([0.0, 0.0, 0.0], [40.0, 30.0, 10.0]),
                &block([2.0, 2.0, 0.0], [36.0, 18.0, 10.0]),
            );
            (union(&plate, &rim), 11)
        }
        Wall::Boss => (
            union(&plate, &block([10.0, 20.0, 0.0], [20.0, 6.0, 10.0])),
            11,
        ),
    };
    let hole = cylinder([CX, CY, -5.0], [0.0, 0.0, 1.0], HOLE, 5.0);
    (cut(&with_wall, &hole), faces + 2)
}

/// What a blend of the rim takes off outside the wall carried on down: about the hole's axis
/// the blend's section is `height(rho)` deep below the top face at the distance `rho` in
/// `[HOLE, HOLE + size]`; the wall's plane y = 20 lies `a = HOLE + GAP` from the axis, and a
/// point at `rho` is outside it over the angle `TAU - 2 acos(a / rho)` for `rho > a`. The
/// integral is the midpoint rule on 400000 points (the angle has a square-root kink at `a`).
fn taken(size: f64, height: impl Fn(f64) -> f64) -> f64 {
    let a = HOLE + GAP;
    taken_of(HOLE, size, height, |rho| {
        if rho > a {
            TAU - 2.0 * fmath::acos(a / rho)
        } else {
            TAU
        }
    })
}

/// [`taken`] for a hole of radius `hole`, of which the blend takes the angle `outside(rho)` at the
/// distance `rho` from its axis.
fn taken_of(
    hole: f64,
    size: f64,
    height: impl Fn(f64) -> f64,
    outside: impl Fn(f64) -> f64,
) -> f64 {
    let n = 400_000_u32;
    let mut sum = 0.0;
    for i in 0..n {
        let rho = hole + size * (f64::from(i) + 0.5) / f64::from(n);
        sum += rho * outside(rho) * height(rho);
    }
    sum * size / f64::from(n)
}

/// The equal chamfer's taken volume in closed form: the ring's `2 pi int (R - rho) rho` less
/// twice `I = int_a^R (R - rho) rho acos(a / rho)`, by parts with `F = R rho^2 / 2 - rho^3 / 3`
/// and `s = sqrt(rho^2 - a^2)`: `I = F(R) acos(a / R) - a [R s / 2 - (rho s / 2 + a^2 / 2
/// ln(rho + s)) / 3]_a^R`.
fn chamfer_taken_closed(d: f64) -> f64 {
    let (r, a) = (HOLE, HOLE + GAP);
    let big = r + d;
    let f = |x: f64| big * x * x / 2.0 - x * x * x / 3.0;
    let g = |x: f64| {
        let s = (x * x - a * a).max(0.0).sqrt();
        big * s / 2.0 - (x * s / 2.0 + a * a / 2.0 * fmath::ln(x + s)) / 3.0
    };
    let ring = TAU * (f(big) - f(r));
    ring - 2.0 * (f(big) * fmath::acos(a / big) - a * (g(big) - g(a)))
}

/// The rim's blend on [`part`]: built, one sound solid with `faces + made` faces, and what it
/// takes off within 1e-7 relative of `expect`.
fn rim_blend_takes(wall: Wall, rounded: bool, size: f64, expect: f64, made: usize) {
    rim_blend_takes_by(wall, rounded, false, size, expect, made);
}

/// [`rim_blend_takes`], cut under the wall's foot where `under` ([`scx_blend::WallFoot`],
/// row `PF5612`).
fn rim_blend_takes_by(wall: Wall, rounded: bool, under: bool, size: f64, expect: f64, made: usize) {
    let at = format!("{wall:?} round {rounded} under {under} {size}");
    let (b, faces) = part(wall);
    assert_eq!(b.faces().count(), faces, "{at}: the part");
    let before = vol(&b);
    let rim = edge_at(&b, [CX - HOLE, CY, 0.0]);
    let made_faces = made;
    let made = match (rounded, under) {
        (true, false) => round(&b, &[rim], size),
        (false, false) => chamfer(&b, &[rim], size),
        (true, true) => round_cut_under(&b, &[rim], size),
        (false, true) => chamfer_cut_under(&b, &[rim], size),
    }
    .unwrap_or_else(|e| panic!("{at}: {e:?}"));
    sound(&at, &made);
    let got = before - vol(&made);
    assert!(
        rel(got, expect) < 1e-7,
        "{at}: took {got}, expected {expect}"
    );
    assert_eq!(made.faces().count(), faces + made_faces, "{at}: faces");
}

#[test]
fn the_closed_form_is_the_section_integral() {
    let d = 3.0;
    let closed = chamfer_taken_closed(d);
    assert!(rel(closed, 158.361_129_034) < 1e-10, "{closed}");
    assert!(rel(taken(d, |rho| HOLE + d - rho), closed) < 1e-8);
}

/// The chamfer of 3 runs 2 mm under the wall's foot. One wall-foot setting for rounds and
/// chamfers (row PF5612, Brett D69): by default ([`scx_blend::WallFoot::Stop`]) it stops on the
/// wall carried on down through the face, the material under the foot kept, as the round
/// below: [`chamfer_taken_closed`] (158.361, t2's 1218zz91 figure; the pin refuses it, largest
/// 1.004). Cut under the foot ([`scx_blend::WallFoot::CutUnder`], the owner's ruling d7 of
/// 2026-10-30, the pin's cliff overflow): the whole ring by Pappus,
/// `2 pi int_5^8 (8 - rho) rho drho = 54 pi` (169.646), the wall's foot left standing over the
/// chamfer, its face under the foot a new face (two made).
#[test]
fn a_rim_chamfer_under_a_wall_stops_on_the_wall_or_takes_the_whole_ring() {
    let d = 3.0;
    let ring = TAU * (HOLE + d) * d * d / 2.0 - TAU * d * d * d / 3.0;
    assert!(rel(ring, 54.0 * core::f64::consts::PI) < 1e-15, "{ring}");
    for wall in [Wall::Step, Wall::Pocket, Wall::Boss] {
        rim_blend_takes(wall, false, d, chamfer_taken_closed(d), 1);
        rim_blend_takes_by(wall, false, true, d, ring, 2);
    }
}

/// Row PF5612: the round of 3 cut under the wall's foot ([`scx_blend::WallFoot::CutUnder`]):
/// its whole ring by Pappus, `2 pi int_5^8 rho h(rho) drho` with `h` the section's height above
/// the ball's arc about `(HOLE + r, -r)` (68.809249795, the prototype's figure, PF5590), by the
/// midpoint rule; the wall's foot stands over it (two made).
#[test]
fn a_rim_round_cut_under_a_wall_takes_the_whole_ring() {
    let r = 3.0;
    let n = 400_000_u32;
    let ring: f64 = (0..n)
        .map(|i| {
            let rho = HOLE + r * (f64::from(i) + 0.5) / f64::from(n);
            let u = HOLE + r - rho;
            TAU * rho * (r - (r * r - u * u).max(0.0).sqrt())
        })
        .sum::<f64>()
        * r
        / f64::from(n);
    assert!(rel(ring, 68.809_249_795) < 1e-8, "{ring}");
    for wall in [Wall::Step, Wall::Pocket, Wall::Boss] {
        rim_blend_takes_by(wall, true, true, r, ring, 2);
    }
}

/// Row `PF5377`: the round of 3 at the same place, refused as too large; built stopped on the
/// wall carried down (rounds stop on a wall, PF5551; chamfers keep d7, above). Its section is the corner's square
/// less the ball's quarter disc about `(HOLE + r, -r)`.
#[test]
fn a_rim_round_under_a_wall_is_cut_off_by_the_wall() {
    let r = 3.0;
    let height = |rho: f64| {
        let u = HOLE + r - rho;
        r - (r * r - u * u).max(0.0).sqrt()
    };
    for wall in [Wall::Step, Wall::Pocket, Wall::Boss] {
        rim_blend_takes(wall, true, r, taken(r, height), 1);
    }
}

/// The small hole of the tests along a wall: its radius, and how far its rim is off the wall.
const SMALL: f64 = 3.0;
const OFF: f64 = 0.5;

/// A plate (0, 0, -10)-(`long`, 30, 0) with `wall` on it, and the hole of radius [`SMALL`], 5 deep,
/// whose axis is at `x` and [`SMALL`] + [`OFF`] before the line y = 20.
fn small_hole(long: f64, wall: &Brep, x: f64) -> Brep {
    let plate = block([0.0, 0.0, -10.0], [long, 30.0, 10.0]);
    let hole = cylinder([x, 20.0 - SMALL - OFF, -5.0], [0.0, 0.0, 1.0], SMALL, 5.0);
    cut(&union(&plate, wall), &hole)
}

/// [`small_hole`] before an upright wall along the whole plate.
fn by_long_wall(long: f64, x: f64) -> Brep {
    small_hole(long, &block([0.0, 20.0, 0.0], [long, 10.0, 10.0]), x)
}

type Blend = fn(&Brep, &[EdgeId], f64) -> Result<Brep, InsertError>;

/// The blends of 1 of the small hole's rim: each with what it takes off where its wall leaves it
/// `outside(rho)` of its ring, and the faces it makes. Cut under the wall it takes the whole ring.
fn blends(outside: impl Fn(f64) -> f64) -> [(&'static str, Blend, f64, usize); 4] {
    let flat = |rho: f64| SMALL + 1.0 - rho;
    let ball = |rho: f64| {
        let u = SMALL + 1.0 - rho;
        1.0 - (1.0 - u * u).max(0.0).sqrt()
    };
    let whole = |_: f64| TAU;
    let of = |rolled: bool, under: bool| match (rolled, under) {
        (false, false) => taken_of(SMALL, 1.0, flat, &outside),
        (true, false) => taken_of(SMALL, 1.0, ball, &outside),
        (false, true) => taken_of(SMALL, 1.0, flat, whole),
        (true, true) => taken_of(SMALL, 1.0, ball, whole),
    };
    [
        ("chamfer", chamfer, of(false, false), 1),
        ("round", round, of(true, false), 1),
        ("chamfer cut under", chamfer_cut_under, of(false, true), 2),
        ("round cut under", round_cut_under, of(true, true), 2),
    ]
}

/// The angle of the small hole's ring at `rho` before the plane y = 20.
fn before_the_wall(rho: f64) -> f64 {
    let a = SMALL + OFF;
    if rho > a {
        TAU - 2.0 * fmath::acos(a / rho)
    } else {
        TAU
    }
}

/// Each of `all` on the rim of `b` through `at` takes off what it says, within 1e-7 of it, and is
/// one sound solid. What does not hold is told for every one of them together.
fn each_takes(what: &str, b: &Brep, at: [f64; 3], all: &[(&'static str, Blend, f64, usize)]) {
    let rim = [edge_at(b, at)];
    let (before, faces) = (vol(b), b.faces().count());
    let mut wrong = Vec::new();
    for &(name, blend, want, made) in all {
        match blend(b, &rim, 1.0) {
            Ok(m) => {
                sound(&format!("{what}, {name}"), &m);
                let (took, more) = (before - vol(&m), m.faces().count() - faces);
                // (the volumes before and after are each read to 1e-12 of themselves)
                let off = (took - want).abs();
                if off > 1e-7 * want + 1e-11 * before || more != made {
                    wrong.push(format!("{name}: took {took}, not {want}; {more} faces"));
                }
            }
            Err(e) => wrong.push(format!("{name}: {e}")),
        }
    }
    assert!(wrong.is_empty(), "{what}: {wrong:#?}");
}

/// The point of the small hole's rim farthest from the wall.
fn front(x: f64) -> [f64; 3] {
    [x, 20.0 - OFF - 2.0 * SMALL, 0.0]
}

/// The rim of a hole 0.5 before a wall 200 long is blended alike wherever along the wall it lies: at the
/// middle, a 64th and a 32nd of the wall on, and between there and its ends.
#[test]
fn a_rim_beside_a_long_wall_is_blended_alike_all_along_it() {
    let all = blends(before_the_wall);
    assert!(rel(all[0].2, 10.213_795) < 1e-7 && rel(all[1].2, 4.308_531) < 1e-6);
    for x in [100.0, 103.125, 106.25, 6.0, 31.0, 56.25, 92.0, 107.0, 193.5] {
        each_takes(&format!("x = {x}"), &by_long_wall(200.0, x), front(x), &all);
    }
}

/// The same beside a wall ten times as long.
#[test]
fn a_rim_beside_a_wall_ten_times_as_long_is_blended_alike() {
    let all = blends(before_the_wall);
    for x in [1000.0, 1031.25, 1062.5, 20.0, 1700.0] {
        each_takes(
            &format!("x = {x}"),
            &by_long_wall(2000.0, x),
            front(x),
            &all,
        );
    }
}

/// The same with the part turned, mirrored and far from the origin.
#[test]
fn a_rim_beside_a_long_wall_is_blended_alike_however_the_part_lies() {
    let o = Point3::ORIGIN;
    let turned = Affine::rotation(o, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let quarter = Affine::rotation(o, Vec3::Z, 0.5 * core::f64::consts::PI).unwrap();
    let flipped = Affine::reflection(o, Vec3::X).unwrap();
    let far = Affine::translation(Vec3::new(3000.0, -2000.0, 1000.0));
    let all = blends(before_the_wall);
    for x in [100.0, 106.25] {
        let b = by_long_wall(200.0, x);
        for (name, by) in [
            ("turned", turned),
            ("a quarter round", quarter),
            ("mirrored", flipped),
            ("far", far),
            ("turned and far", far * turned),
        ] {
            let map = Map {
                name,
                affine: by,
                scale: 1.0,
            };
            let p = map.point(crate::sc::p3(front(x)));
            let b = moved(&b, &map).unwrap();
            each_takes(&format!("{name}, x = {x}"), &b, [p.x, p.y, p.z], &all);
        }
    }
}

/// The same with every face and edge of the part written as a spline.
#[test]
fn a_rim_beside_a_long_wall_is_blended_alike_on_splines() {
    let all = blends(before_the_wall);
    for x in [100.0, 106.25] {
        let twin = scx_bodyq::nurbs_twin(&by_long_wall(200.0, x), &[]).unwrap();
        assert!(twin.kept.is_empty(), "{:?}", twin.kept);
        each_takes(&format!("x = {x}"), &twin.body, front(x), &all);
    }
}

/// A wall that ends before it comes to the blend takes nothing of it: the whole ring goes. It ends
/// less than three sizes from the rim, and farther.
#[test]
fn a_wall_that_ends_short_of_the_rim_keeps_nothing_of_its_blend() {
    let all = blends(|_| TAU).map(|(name, blend, want, _)| (name, blend, want, 1));
    for (x, end) in [(106.25, 101.0), (106.25, 95.0), (53.0, 48.5)] {
        let wall = block([0.0, 20.0, 0.0], [end, 10.0, 10.0]);
        let b = small_hole(200.0, &wall, x);
        each_takes(&format!("x = {x}, to {end}"), &b, front(x), &all);
    }
}

/// A post of radius `r` and 10 high about the middle of a plate, and the small hole 0.5 off it at
/// `turn` sixteenths of a turn from where the post's foot starts.
fn by_post(r: f64, turn: f64) -> (Brep, [f64; 3]) {
    let plate = block([-80.0, -80.0, -10.0], [160.0, 160.0, 10.0]);
    let post = cylinder([0.0; 3], [0.0, 0.0, 1.0], r, 10.0);
    let angle = SEAM_ANGLE + turn * TAU / 16.0;
    let (c, s) = (fmath::cos(angle), fmath::sin(angle));
    let d = r + OFF + SMALL;
    let hole = cylinder([d * c, d * s, -5.0], [0.0, 0.0, 1.0], SMALL, 5.0);
    let out = d + SMALL;
    (cut(&union(&plate, &post), &hole), [out * c, out * s, 0.0])
}

/// The same round a post of radius 60, whose foot is a whole circle.
#[test]
fn a_rim_beside_a_wide_post_is_blended_alike_all_round_it() {
    let (r, d) = (60.0, 60.0 + OFF + SMALL);
    let all = blends(|rho| {
        let c = (rho * rho + d * d - r * r) / (2.0 * rho * d);
        TAU - 2.0 * fmath::acos(c.clamp(-1.0, 1.0))
    });
    for turn in [4.0, 4.25, 4.5, 11.5] {
        let (b, at) = by_post(r, turn);
        each_takes(&format!("turn {turn}"), &b, at, &all);
    }
}

/// What the blends of the small hole's rim on `b` take off: `None` where one is refused. Each that is
/// built is one sound solid.
fn take_off(b: &Brep, at: [f64; 3], all: &[Blend]) -> Vec<Option<f64>> {
    let rim = [edge_at(b, at)];
    let before = vol(b);
    let took = |blend: &Blend| {
        let m = blend(b, &rim, 1.0).ok()?;
        sound(&format!("the rim through {at:?}"), &m);
        Some(before - vol(&m))
    };
    all.iter().map(took).collect()
}

/// [`take_off`] at a place the old readings of the foot met, and at others: all build, and take off
/// the same there.
fn alike(what: &str, all: &[Blend], first: &(Brep, [f64; 3]), others: Vec<(f64, Brep, [f64; 3])>) {
    let want = take_off(&first.0, first.1, all);
    assert!(want.iter().all(Option::is_some), "{what}: {want:?}");
    for (place, b, at) in others {
        let got = take_off(&b, at, all);
        let same = got.iter().zip(&want).all(|(a, b)| match (a, b) {
            (Some(a), Some(b)) => rel(*a, *b) < 1e-7,
            _ => false,
        });
        assert!(same, "{what} at {place}: {got:?}, not {want:?}");
    }
}

/// The same beside a wall that leans back from the hole.
#[test]
fn a_rim_beside_a_long_leaning_wall_is_blended_alike_all_along_it() {
    let leaning = |x: f64| {
        let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let section = polygon(&[[20.0, 0.0], [30.0, 0.0], [30.0, 10.0], [22.0, 10.0]]);
        let wall = extrude_in(&f, section, Vec::new(), 0.0, 200.0);
        (small_hole(200.0, &wall, x), front(x))
    };
    let others = [103.125, 106.25, 56.25].map(|x| {
        let (b, at) = leaning(x);
        (x, b, at)
    });
    alike("leaning", &[chamfer, round], &leaning(100.0), others.into());
}

/// The same where the wall runs on into the side of a rod that lies across the plate, whose own foot
/// turns off from the wall's: the two are one run.
#[test]
fn a_rim_beside_a_long_wall_that_runs_into_a_rod_is_blended_alike_all_along_it() {
    let by_rod = |x: f64| {
        let wall = block([0.0, 20.0, 0.0], [220.0, 10.0, 15.0]);
        let rod = cylinder([190.0, 0.0, 0.0], [0.0, 1.0, 0.0], 12.0, 30.0);
        let plate_and_rod = union(&block([0.0, 0.0, -14.0], [220.0, 30.0, 14.0]), &rod);
        let hole = cylinder([x, 20.0 - SMALL - OFF, -5.0], [0.0, 0.0, 1.0], SMALL, 5.0);
        (cut(&union(&plate_and_rod, &wall), &hole), front(x))
    };
    let others = [92.0, 94.5, 50.0].map(|x| {
        let (b, at) = by_rod(x);
        (x, b, at)
    });
    alike("by a rod", &[chamfer, round], &by_rod(89.0), others.into());
}
