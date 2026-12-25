// Written for solidcorex. Apache-2.0.
//! A blend of a hole's rim on a floor where a wall standing on the floor touches the rim
//! (row `PF5378`, SolidCraft's `box_tangent_circle`): the floor narrows to a point at the touch,
//! so no blend of the floor's edge fits there and the pin refuses every size
//! (`FaceClosesToPoint`). The blend users draw is the hole's, kept at its size, cut off by the
//! wall carried on down through the floor (the rule of row `PF5313`, the pin's
//! `blend_into_walls`): the wall's face grows a lens down to the blend's depth at the touch,
//! and the blend dies out there. The same for a wall that is one side of a step (its foot runs
//! off the floor), the side of a pocket the hole is in (the wall round the floor) and the side
//! of a boss (its foot a closed loop beside the hole).
//!
//! The hole is 5 deep; the floor is z = 0.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::{block, chamfer, cut, cylinder, edge_at, rel, round, sound, union, vol};

/// Where the wall stands on the floor, and the hole's radius and centre.
#[derive(Debug, Clone, Copy)]
enum Wall {
    /// A step: plate (0, 0, -10)-(40, 30, 0), wall (0, 20, 0)-(40, 30, 10); hole r5 at (20, 15).
    Step,
    /// A pocket (5, 5, 0)-(35, 35, 10) in a block (0, 0, -10)-(40, 40, 10); hole r5 at (20, 30).
    Pocket,
    /// A boss (10, 20, 0)-(30, 30, 10) on a plate (0, 0, -10)-(40, 40, 0); hole r5 at (20, 15).
    Boss,
    /// SolidCraft's design: a pocket (5, 5, 0)-(95, 95, 15) in a block (0, 0, -10)-(100, 100,
    /// 15); hole r10 at (50, 85).
    Design,
}

impl Wall {
    fn hole(self) -> (f64, [f64; 2]) {
        match self {
            Self::Step | Self::Boss => (5.0, [20.0, 15.0]),
            Self::Pocket => (5.0, [20.0, 30.0]),
            Self::Design => (10.0, [50.0, 85.0]),
        }
    }
}

/// The part with the wall and the hole.
fn part(wall: Wall) -> Brep {
    let with_wall = match wall {
        Wall::Step => union(
            &block([0.0, 0.0, -10.0], [40.0, 30.0, 10.0]),
            &block([0.0, 20.0, 0.0], [40.0, 10.0, 10.0]),
        ),
        Wall::Pocket => cut(
            &block([0.0, 0.0, -10.0], [40.0, 40.0, 20.0]),
            &block([5.0, 5.0, 0.0], [30.0, 30.0, 10.0]),
        ),
        Wall::Boss => union(
            &block([0.0, 0.0, -10.0], [40.0, 40.0, 10.0]),
            &block([10.0, 20.0, 0.0], [20.0, 10.0, 10.0]),
        ),
        Wall::Design => cut(
            &block([0.0, 0.0, -10.0], [100.0, 100.0, 25.0]),
            &block([5.0, 5.0, 0.0], [90.0, 90.0, 15.0]),
        ),
    };
    let (r, [x, y]) = wall.hole();
    cut(&with_wall, &cylinder([x, y, -5.0], [0.0, 0.0, 1.0], r, 5.0))
}

/// What a blend of size `s` on the rim of radius `a` takes off outside the wall carried on
/// down, the wall's foot a line tangent to the rim: about the hole's axis the blend's section
/// is `h(rho)` deep at the distance `rho` in `[a, a + s]`, and a point at `rho` is on the
/// floor's side of the foot over the angle `pi + 2 asin(a / rho)`. Simpson's rule in
/// `rho = a + s t^2` (the angle has a square-root kink at `a`) on 20000 steps.
fn taken(a: f64, s: f64, rounded: bool) -> f64 {
    let h = |rho: f64| {
        if rounded {
            let u = a + s - rho;
            s - (s * s - u * u).max(0.0).sqrt()
        } else {
            a + s - rho
        }
    };
    let f = |t: f64| {
        let rho = a + s * t * t;
        h(rho) * rho * (PI + 2.0 * fmath::asin((a / rho).min(1.0))) * 2.0 * s * t
    };
    let n = 20_000_u32;
    let step = 1.0 / f64::from(n);
    let mut sum = f(0.0) + f(1.0);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(f64::from(i) * step);
    }
    sum * step / 3.0
}

/// The rim's blend on [`part`]: built, one sound solid with `faces` faces (the part's and the
/// blend's; the wall's face grows its lens with no new face), and its volume within 1e-9
/// relative of `expect`.
fn rim_blend_leaves(wall: Wall, rounded: bool, size: f64, expect: f64, faces: usize) {
    let at = format!("{wall:?} round {rounded} {size}");
    let b = part(wall);
    let (r, [x, y]) = wall.hole();
    assert!(
        rel(vol(&b) - taken(r, size, rounded), expect) < 1e-9,
        "{at}: the expected volume is the section integral"
    );
    let rim = edge_at(&b, [x - r, y, 0.0]);
    let made = if rounded {
        round(&b, &[rim], size)
    } else {
        chamfer(&b, &[rim], size)
    }
    .unwrap_or_else(|e| panic!("{at}: {e:?}"));
    sound(&at, &made);
    let got = vol(&made);
    assert!(
        rel(got, expect) < 1e-9,
        "{at}: {got}, the blend cut off by the wall {expect}"
    );
    assert_eq!(made.faces().count(), faces, "{at}: faces");
}

/// The step's volumes after the chamfer of 1, 2, 4 and the round of 1, 2, 4 (base
/// 15607.300918301); the pocket's are 7000 more, the boss's 2000 more.
const STEP: [(bool, f64, f64); 6] = [
    (false, 1.0, 15_592.314_391_792),
    (false, 2.0, 15_546.538_019_442),
    (false, 4.0, 15_352.727_014_971),
    (true, 1.0, 15_600.857_051_143),
    (true, 2.0, 15_581.424_948_297),
    (true, 4.0, 15_501.154_560_427),
];

#[test]
fn a_rim_blend_touching_a_steps_wall_is_cut_off_by_the_wall() {
    for (rounded, size, expect) in STEP {
        rim_blend_leaves(Wall::Step, rounded, size, expect, 11);
    }
}

#[test]
fn a_rim_blend_touching_its_pockets_side_is_cut_off_by_the_side() {
    for (rounded, size, expect) in STEP {
        rim_blend_leaves(Wall::Pocket, rounded, size, expect + 7000.0, 14);
    }
}

#[test]
fn a_rim_blend_touching_a_boss_along_its_straight_foot_is_cut_off_by_the_boss() {
    for (rounded, size, expect) in STEP {
        rim_blend_leaves(Wall::Boss, rounded, size, expect + 2000.0, 14);
    }
}

/// SolidCraft's design: the hole of radius 10 touching the pocket's side, chamfer 4.
#[test]
fn the_designs_rim_chamfer_touching_its_pockets_side_is_cut_off_by_the_side() {
    rim_blend_leaves(Wall::Design, false, 4.0, 126_443.100_482_333, 14);
}

/// What a blend of size `s` on the rim of radius `a` takes off where three walls square to one
/// another touch the rim, each foot a tangent line: [`taken`]'s section, a point at `rho` cut off
/// by each wall over the angle `2 acos(a / rho)` about the wall's own direction. Neighbours'
/// angles overlap past `rho = a sqrt 2` and are counted once there. Simpson's rule in `rho = a +
/// (rho_1 - a) t^2` on either side of that kink.
fn taken_by_three(a: f64, s: f64, rounded: bool) -> f64 {
    let h = |rho: f64| {
        if rounded {
            let u = a + s - rho;
            s - (s * s - u * u).max(0.0).sqrt()
        } else {
            a + s - rho
        }
    };
    let f = |rho: f64| {
        let w = 2.0 * fmath::acos((a / rho).min(1.0));
        h(rho) * rho * (2.0 * PI - 3.0 * w + 2.0 * (w - 0.5 * PI).max(0.0))
    };
    let part = |lo: f64, hi: f64| {
        let g = |t: f64| f(lo + (hi - lo) * t * t) * 2.0 * (hi - lo) * t;
        let n = 20_000_u32;
        let step = 1.0 / f64::from(n);
        let mut sum = g(0.0) + g(1.0);
        for i in 1..n {
            sum += if i % 2 == 1 { 4.0 } else { 2.0 } * g(f64::from(i) * step);
        }
        sum * step / 3.0
    };
    let corner = (a * 2.0_f64.sqrt()).min(a + s);
    part(a, corner) + part(corner, a + s)
}

/// Three walls round a hole, the rim touching the foot of each (row PF5983): a step's wall behind
/// and one on either side. The touches part the rim into three arcs, all picked, in either order.
/// The blend is the hole's cut off by every wall carried down, at any size against the radius:
/// where the back arcs' cut is far from the wall opposite, near it, and past the corners.
#[test]
fn a_rim_blend_touching_three_walls_is_cut_off_by_each() {
    // the independent quadrature's value for radius 8, chamfer 2
    let base = 19_794.690_350_851;
    assert!((base - taken_by_three(8.0, 2.0, false) - 19_724.174_27).abs() < 1e-5);
    for (r, size) in [
        (8.0, 1.0),
        (8.0, 2.0),
        (8.0, 3.5),
        (5.0, 1.0),
        (5.0, 2.0),
        (5.0, 3.0),
        (2.0, 0.5),
        (2.0, 1.5),
        (2.0, 4.5),
    ] {
        let mut b = union(
            &block([0.0, 0.0, -10.0], [40.0, 30.0, 10.0]),
            &block([0.0, 20.0, 0.0], [40.0, 10.0, 10.0]),
        );
        for x in [0.0, 20.0 + r] {
            b = union(&b, &block([x, 0.0, 0.0], [20.0 - r, 30.0, 10.0]));
        }
        let y = 20.0 - r;
        let b = cut(&b, &cylinder([20.0, y, -5.0], [0.0, 0.0, 1.0], r, 5.0));
        let d = r * 0.5_f64.sqrt();
        let mut rim = [
            edge_at(&b, [20.0 + d, y + d, 0.0]),
            edge_at(&b, [20.0 - d, y + d, 0.0]),
            edge_at(&b, [20.0, y - r, 0.0]),
        ];
        // the band past the corners leaves no floor in them
        let faces = if r + size < r * 2.0_f64.sqrt() {
            17
        } else {
            15
        };
        for rounded in [false, true] {
            let expect = vol(&b) - taken_by_three(r, size, rounded);
            for _ in 0..2 {
                rim.reverse();
                let at = format!("three walls r {r} round {rounded} {size} {rim:?}");
                let made = if rounded {
                    round(&b, &rim, size)
                } else {
                    chamfer(&b, &rim, size)
                }
                .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                sound(&at, &made);
                let got = vol(&made);
                assert!(
                    rel(got, expect) < 1e-9,
                    "{at}: {got}, cut off by the walls {expect}"
                );
                assert_eq!(made.faces().count(), faces, "{at}: faces");
            }
        }
    }
}
