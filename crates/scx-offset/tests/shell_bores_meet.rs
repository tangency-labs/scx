// Written for solidcorex. Apache-2.0.
//! Closed shells whose bores' grown walls run through each other (row PF7690): blind holes
//! drilled at a drum's axis side by side, apart in the part and meeting once the wall is on
//! them. The drum is from CAD acid test 8 (github.com/theironchef/cad-acid-tests, Apache-2.0).
//!
//! Every volume asserted is the drum's own, worked out here from its dimensions: the void is
//! the drum moved in by the wall, less each bore grown by the wall, and a pair of neighbours
//! is counted once where the two grown bores overlap.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::Brep;
use scx_num::cert::Owed;
use scx_num::fmath::{asin, cos, sin, tan};

use crate::sc_b11::{
    block, chamfer, cut, cylinder, fillet, rel, shelled, solid_shells, sound, union, vol,
};

/// The drum's radius and height, a hole's radius and depth, and the angle between neighbours.
const R: f64 = 50.0;
const H: f64 = 120.0;
const HOLE: f64 = 3.0;
const DEEP: f64 = 20.0;
const APART: f64 = 15.0;

/// The hole `deep` at `k` steps round the drum, 20 up, pointing at the axis.
fn hole_to(k: u32, deep: f64) -> Brep {
    let a = (APART * f64::from(k)).to_radians();
    let (s, c) = (sin(a), cos(a));
    cylinder([R * c, R * s, 20.0], [-c, -s, 0.0], HOLE, deep)
}

fn hole(k: u32) -> Brep {
    hole_to(k, DEEP)
}

/// The drum with the holes at `places`.
fn drum(places: impl IntoIterator<Item = u32>) -> Brep {
    let whole = cylinder([0.0; 3], [0.0, 0.0, 1.0], R, H);
    places.into_iter().fold(whole, |b, k| cut(&b, &hole(k)))
}

/// The integral of `f` over a half turn from `-pi/2` to `pi/2`, by Simpson's rule.
fn half_turn(f: impl Fn(f64) -> f64) -> f64 {
    let n = 400;
    let h = PI / f64::from(n);
    let at = |i: i32| f(f64::from(i) * h - FRAC_PI_2);
    let inner: f64 = (1..n)
        .map(|i| at(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (at(0) + inner + at(n)) * h / 3.0
}

/// What a bore of radius `r` takes from a drum of radius `out` past `from` on its axis:
/// the integral of `2 sqrt(r^2 - y^2) (sqrt(out^2 - y^2) - from)` over `y = r sin(a)`.
fn taken(r: f64, out: f64, from: f64) -> f64 {
    half_turn(|a| {
        let (y, half) = (r * sin(a), r * cos(a));
        2.0 * half * half * ((out * out - y * y).sqrt() - from)
    })
}

/// What two neighbouring bores of radius `r` from `from` out share: twice the part of one
/// past the plane half way between them, which leaves it before the drum's wall.
fn shared(r: f64, from: f64) -> f64 {
    let t = tan((0.5 * APART).to_radians());
    let y = from * t;
    let disc = |y: f64| 0.5 * (y * (r * r - y * y).sqrt() + r * r * asin(y / r));
    let left = r * r - y * y;
    let past = left * left.sqrt() / (3.0 * t) - from * (disc(r) - disc(y));
    4.0 * past
}

/// The closed shell by `wall` of the drum with `n` holes, `pairs` of them neighbours.
fn truth(n: u32, pairs: u32, wall: f64) -> f64 {
    let (n, pairs) = (f64::from(n), f64::from(pairs));
    let part = PI * R * R * H - n * taken(HOLE, R, R - DEEP);
    let (r, from) = (HOLE + wall, R - DEEP - wall);
    let void = PI * (R - wall) * (R - wall) * (H - 2.0 * wall) - n * taken(r, R - wall, from)
        + pairs * shared(r, from);
    part - void
}

fn holds(case: &str, b: &Brep, faces: usize, want: f64) {
    sound(case, b);
    assert_eq!(solid_shells(b), 2, "{case}: one skin and one void");
    assert_eq!(b.faces().count(), faces, "{case}");
    let v = vol(b);
    assert!(rel(v, want) < 1e-9, "{case}: {v} for {want}");
}

#[test]
fn neighbouring_holes_whose_grown_walls_meet() {
    for n in [2, 3, 6] {
        for wall in [2.0, 1.5] {
            let made = shelled(&drum(0..n), &[], wall).unwrap();
            let faces = usize::try_from(2 * (3 + 2 * n)).unwrap();
            let case = format!("{n} holes, wall {wall}");
            holds(&case, &made, faces, truth(n, n - 1, wall));
        }
    }
}

#[test]
fn holes_apart_keep_their_shell() {
    let one = shelled(&drum([0]), &[], 2.0).unwrap();
    holds("one hole", &one, 10, truth(1, 0, 2.0));
    let apart = shelled(&drum([0, 2]), &[], 2.0).unwrap();
    holds("30 degrees apart", &apart, 14, truth(2, 0, 2.0));
}

#[test]
fn a_full_ring_of_holes() {
    let made = shelled(&drum(0..24), &[], 2.0).unwrap();
    holds("24 holes", &made, 102, truth(24, 24, 2.0));
}

/// Two holes deep enough to meet in the part itself are one pocket, whose material is one piece,
/// beside a pair that meets only once grown. The volumes are the drum's and the void's, each
/// pair's overlap counted once.
#[test]
fn holes_that_meet_in_the_part_beside_a_pair_that_meets_once_grown() {
    let deep = 40.0;
    let part = [0, 1]
        .iter()
        .fold(drum([6, 7]), |b, &k| cut(&b, &hole_to(k, deep)));
    let made = shelled(&part, &[], 2.0).unwrap();
    let one = |r: f64, out: f64, from: f64| 2.0 * taken(r, out, from) - shared(r, from);
    let body = PI * R * R * H - 2.0 * taken(HOLE, R, R - DEEP) - one(HOLE, R, R - deep);
    let (r, out) = (HOLE + 2.0, R - 2.0);
    let near = 2.0 * taken(r, out, R - DEEP - 2.0) - shared(r, R - DEEP - 2.0);
    let void = PI * out * out * (H - 4.0) - near - one(r, out, R - deep - 2.0);
    holds("meet in the part", &made, 22, body - void);
}

/// A hole that breaks into another is one pocket with it, beside two through holes that pass
/// each other 9 apart in the part and meet once grown to 5.
#[test]
fn a_hole_that_breaks_into_another_beside_two_that_meet_once_grown() {
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let part = [
        cylinder([20.0, 20.0, 14.0], z, HOLE, 26.0),
        cylinder([0.0, 20.0, 26.0], x, HOLE, 20.0),
        cylinder([66.0, 0.0, 20.0], y, HOLE, 40.0),
        cylinder([75.0, 20.0, 0.0], z, HOLE, 40.0),
    ]
    .iter()
    .fold(block([0.0; 3], [100.0, 40.0, 40.0]), |b, t| cut(&b, t));
    let made = shelled(&part, &[], 2.0).unwrap();
    // Two equal cylinders crossing square on one point share 16 r^3 / 3, here the half of it
    // on one side of the upright one's axis.
    let pocket = |r: f64, up: f64, along: f64| PI * r * r * (up + along) - 8.0 * r * r * r / 3.0;
    // Two square to each other with their axes `d` apart share the product of their chords.
    let (r, d) = (5.0, 9.0);
    let both = half_turn(|a| {
        let s = 0.5 * d + (r - 0.5 * d) * sin(a);
        let chords = (r * r - s * s).sqrt() * (r * r - (d - s) * (d - s)).sqrt();
        4.0 * chords * (r - 0.5 * d) * cos(a)
    });
    let body = 160_000.0 - pocket(HOLE, 26.0, 20.0) - 80.0 * PI * HOLE * HOLE;
    let void = 96.0 * 36.0 * 36.0 - pocket(r, 26.0, 18.0) - (72.0 * PI * r * r - both);
    holds("breaks into", &made, 22, body - void);
}

/// A boss as wide as the wall holds no void, and does not limit the wall: the drum under it is
/// hollowed as if it were not there.
#[test]
fn a_boss_the_wall_fills_beside_holes_whose_grown_walls_meet() {
    let boss = cylinder([30.0, 0.0, H], [0.0, 0.0, 1.0], 2.0, 3.0);
    let made = shelled(&union(&drum(0..3), &boss), &[], 2.0).unwrap();
    // the boss's side and top are on the skin alone
    holds("boss", &made, 20, truth(3, 2, 2.0) + 12.0 * PI);
}

/// What a block of 40 with two bores (radius 3, 18 deep, square to each other and apart, meeting
/// once grown by the wall of 2) keeps as its closed shell of 2: `cut` is what a cut along one
/// edge takes from a square corner, on the skin's edge of 40 and on the void's of 36.
fn block_of_two(cut: [f64; 2]) -> f64 {
    let (r, deep) = (HOLE + 2.0, 18.0);
    // The first grown bore ends at 20 along x, the second's axis stands at 24, and starts at the
    // first's axis: at `y` they share a rectangle `c - 4` by `c`, `c` the half chord, for `|y| < 3`.
    let both = half_turn(|a| {
        let y = 3.0 * sin(a);
        let c = (r * r - y * y).sqrt();
        (c - 4.0) * c * 3.0 * cos(a)
    });
    let skin = 64_000.0 - 2.0 * deep * PI * HOLE * HOLE - 40.0 * cut[0];
    let void = 46_656.0 - 2.0 * deep * PI * r * r + both - 36.0 * cut[1];
    skin - void
}

/// `b` with nothing owed to a second route: the split was chosen from the body, or from the
/// cavity's source with the cut dropped, before any offset.
fn chosen(case: &str, b: &Brep) {
    let retried = b.noted().iter().any(|n| n.owed() == Some(Owed::ScxRetry));
    assert!(!retried, "{case}: ScxRetry");
}

/// An edge of the block chamfered or rounded beside the two bores (row PF7865), just under, at
/// and past the size at which the void keeps a cut of its own there. The void's round is smaller
/// by the wall; its chamfer's leg by `2 (2 - sqrt 2)`, its plane moved in by the wall with the
/// sides. With none of its own the void's corner is sharp. The split is chosen up front but
/// beside a round the void keeps, which is tangent to its sides.
#[test]
fn an_edge_cut_smaller_than_the_wall_beside_bores_whose_grown_walls_meet() {
    let bores = [
        cylinder([0.0, 20.0, 20.0], [1.0, 0.0, 0.0], HOLE, 18.0),
        cylinder([24.0, 20.0, 40.0], [0.0, 0.0, -1.0], HOLE, 18.0),
    ];
    let part = bores
        .iter()
        .fold(block([0.0; 3], [40.0; 3]), |b, t| cut(&b, t));
    let made = shelled(&part, &[], 2.0).unwrap();
    holds("sharp", &made, 20, block_of_two([0.0; 2]));
    chosen("sharp", &made);
    let edge = [[0.0, 0.0, 20.0]];
    for leg in [1.0, 1.1, 1.3, 2.0, 2.5] {
        let inner = (leg - 2.0 * (2.0 - 2.0_f64.sqrt())).max(0.0);
        let made = shelled(&chamfer(&part, &edge, leg), &[], 2.0).unwrap();
        let faces = if inner > 0.0 { 22 } else { 21 };
        let taken = [0.5 * leg * leg, 0.5 * inner * inner];
        let case = format!("chamfer {leg}");
        holds(&case, &made, faces, block_of_two(taken));
        chosen(&case, &made);
    }
    for r in [1.0, 1.9, 2.0, 2.1, 5.0] {
        let inner = (r - 2.0_f64).max(0.0);
        let made = shelled(&fillet(&part, &edge, r), &[], 2.0).unwrap();
        let faces = if inner > 0.0 { 22 } else { 21 };
        let corner = 1.0 - 0.25 * PI;
        let taken = [corner * r * r, corner * inner * inner];
        let case = format!("round {r}");
        holds(&case, &made, faces, block_of_two(taken));
        if inner <= 0.0 {
            chosen(&case, &made);
        }
    }
}

/// What the drum's bore at height 20 (radius `r`) and an upright one of its radius take
/// together from a drum of radius `out` and top `top`, the first from
/// `from` out along its axis and the second from `foot` up: at each `y` two strips of one width,
/// whose overlap is counted once.
fn crossed(r: f64, out: f64, from: f64, [foot, top]: [f64; 2]) -> f64 {
    // From its foot to the other's axis the upright one is within the other for `|y| < kink`.
    let kink = (r * r - (20.0 - foot) * (20.0 - foot)).max(0.0).sqrt();
    let past = |y: f64| {
        let c = (r * r - y * y).max(0.0).sqrt();
        2.0 * c * ((top - 20.0 - c) + ((20.0 - foot) - c).max(0.0))
    };
    let part = |a: f64, b: f64| {
        let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
        half_turn(|t| past(m + h * sin(t)) * h * cos(t))
    };
    taken(r, out, from) + 2.0 * (part(0.0, kink) + part(kink, r))
}

/// An upright bore that breaks into another of the same radius, 40 deep towards the drum's axis
/// (row PF7863). The upright one ends on the other's axis, where their two walls touch at both
/// sides and no floor is left; or below it, where its floor is left in two slivers or whole.
#[test]
fn an_upright_bore_that_ends_on_the_axis_of_another_of_its_radius() {
    // (foot, faces): the floor stands in the void 2 lower than in the part, where there is one.
    for (foot, faces) in [(20.0, 12), (19.0, 20), (17.0, 20), (14.0, 18)] {
        let part = [
            cylinder([R, 0.0, 20.0], [-1.0, 0.0, 0.0], HOLE, 40.0),
            cylinder([15.0, 0.0, H], [0.0, 0.0, -1.0], HOLE, H - foot),
        ]
        .iter()
        .fold(cylinder([0.0; 3], [0.0, 0.0, 1.0], R, H), |b, t| cut(&b, t));
        let made = shelled(&part, &[], 2.0).unwrap();
        let below = if foot < 20.0 { foot - 2.0 } else { 20.0 };
        let (r, out) = (HOLE + 2.0, R - 2.0);
        let body = PI * R * R * H - crossed(HOLE, R, R - 40.0, [foot, H]);
        let void = PI * out * out * (H - 4.0) - crossed(r, out, R - 42.0, [below, H - 2.0]);
        holds(&format!("foot at {foot}"), &made, faces, body - void);
    }
}
