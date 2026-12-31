// Written for solidcorex. Apache-2.0.
//! Bodies with closed voids cut through them, and the parts taken of the pieces
//! ([`scx_brep::Brep::part`], PF8275): a void any of whose walls goes with a removed lump is one
//! with the space that lump leaves, so each half of a hollow drum is an open cup, while a void
//! the cut misses stays closed. Volumes are closed forms; every part passes the full check
//! (but one that keeps a cut as a wall, which is no plain solid), and its voids are counted.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Sides, Tool, boolean, section, split};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, RegionId};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};
use scx_testkit::bodies::made::{block, cylinder, sphere};

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    f(&mut PlainCx::new().cx(&doc))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame(lo, Z, X), size, &Document::default())
        .unwrap()
        .body
}

fn rod(o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, h: f64) -> Brep {
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    cylinder(&frame(o, z, x), r, h, &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, op, cx)).unwrap().body
}

fn less(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

fn plane(o: [f64; 3], n: [f64; 3], x: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n, x)))
}

fn cut(body: &Brep, by: &Surface) -> Sides {
    run(|cx| split(body, &Tool::Surface(by), cx)).unwrap()
}

fn level(z: f64) -> Surface {
    plane([0.0, 0.0, z], Z, X)
}

fn across(x: f64) -> Surface {
    plane([x, 0.0, 0.0], X, Z)
}

/// The part of `regions`: a solid the full check finds nothing in.
fn part(b: &Brep, regions: &[RegionId]) -> Brep {
    let (p, _) = b.part(regions, &Document::default()).unwrap();
    run(|cx| scx_check::contract(&p, cx, Contacts::Radial)).unwrap_or_else(|e| panic!("{e:?}"));
    let found = run(|cx| scx_check::check(&p, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Solid);
    p
}

/// The part of `regions` that touch over a cut: the cut stays a wall with material on both
/// sides, which the contract holds no solid to, so its volume and voids alone are judged.
fn walled(b: &Brep, regions: &[RegionId]) -> Brep {
    b.part(regions, &Document::default()).unwrap().0
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn voids(b: &Brep) -> usize {
    b.regions()
        .filter(|r| !r.is_solid() && !r.is_outside())
        .count()
}

/// A body of volume `v` with `n` closed voids.
#[track_caller]
fn is(b: &Brep, v: f64, n: usize) {
    let got = volume(b);
    assert!((got - v).abs() <= 1e-6 * v, "volume {got}, want {v}");
    assert_eq!(voids(b), n, "closed voids");
}

/// The lump of `b` whose part has volume `v`.
#[track_caller]
fn lump_of(b: &Brep, v: f64) -> RegionId {
    let found: Vec<RegionId> = b
        .lumps()
        .filter(|&r| (volume(&part(b, &[r])) - v).abs() <= 1e-6 * v)
        .collect();
    assert_eq!(found.len(), 1, "lumps of volume {v}");
    found[0]
}

/// A drum r 50, 120 high, hollow at a wall of 2: its void is r 48 from z 2 to z 118.
fn drum() -> Brep {
    less(
        &rod([0.0; 3], Z, X, 50.0, 120.0),
        &rod([0.0, 0.0, 2.0], Z, X, 48.0, 116.0),
    )
}

/// The drum with a blind bore r 3, 20 deep, at z 20 in each direction of `at`, its wall 2 thick
/// round the bore as well: the closed shell of a bored drum.
fn bored(at: &[[f64; 3]]) -> Brep {
    let mut out = rod([0.0; 3], Z, X, 50.0, 120.0);
    let mut void = rod([0.0, 0.0, 2.0], Z, X, 48.0, 116.0);
    for d in at {
        let (mouth, inward) = ([50.0 * d[0], 50.0 * d[1], 20.0], d.map(|c| -c));
        out = less(&out, &rod(mouth, inward, Z, 3.0, 20.0));
        void = less(&void, &rod(mouth, inward, Z, 5.0, 22.0));
    }
    less(&out, &void)
}

/// The material of the drum from the floor to `z`, by the closed form.
fn below(z: f64) -> f64 {
    PI * 2500.0 * z - PI * 2304.0 * (z.min(118.0) - 2.0).max(0.0)
}

#[test]
fn both_halves_of_a_hollow_drum_are_open_cups() {
    let body = drum();
    is(&body, below(120.0), 1);
    for z in [10.0, 61.0, 117.0] {
        let s = cut(&body, &level(z));
        is(&part(&s.done.body, &s.back), below(z), 0);
        is(&part(&s.done.body, &s.front), below(120.0) - below(z), 0);
        // Both together are the drum, its void closed again.
        let both: Vec<RegionId> = s.done.body.lumps().collect();
        is(&walled(&s.done.body, &both), below(120.0), 1);
    }
}

#[test]
fn a_cut_through_the_wall_alone_leaves_the_void_closed() {
    let body = drum();
    for (z, void_below) in [(1.0, 0), (119.0, 1)] {
        let s = cut(&body, &level(z));
        is(&part(&s.done.body, &s.back), below(z), void_below);
        is(
            &part(&s.done.body, &s.front),
            below(120.0) - below(z),
            1 - void_below,
        );
    }
}

/// The cut on the void's own floor: the disc under it has the whole floor, the rest is open.
#[test]
fn a_cut_on_the_voids_floor_opens_the_rest() {
    let s = cut(&drum(), &level(2.0));
    is(&part(&s.done.body, &s.back), below(2.0), 0);
    is(&part(&s.done.body, &s.front), below(120.0) - below(2.0), 0);
}

#[test]
fn a_sheet_cuts_the_drum_as_its_plane_does() {
    let big = cuboid([-60.0, -60.0, 0.0], [60.0, 60.0, 120.0]);
    let sheet = run(|cx| section(&big, &level(61.0), cx)).unwrap().body;
    let facing = sheet.faces().next().unwrap().id();
    let tool = Tool::Sheet {
        sheet: &sheet,
        facing,
    };
    let s = run(|cx| split(&drum(), &tool, cx)).unwrap();
    let mut got = [&s.front, &s.back].map(|side| part(&s.done.body, side));
    got.sort_by(|a, b| volume(a).total_cmp(&volume(b)));
    is(&got[0], below(120.0) - below(61.0), 0);
    is(&got[1], below(61.0), 0);
}

/// One bore and two: over the bores the upper half is the plain drum's, and through their axes
/// each half has half of every bore, so the halves differ as the plain drum's do.
#[test]
fn a_bored_drum_opens_through_its_bores_and_over_them() {
    let (c, s) = (0.5 * 3.0_f64.sqrt(), 0.5);
    for at in [vec![X], vec![X, [c, s, 0.0]]] {
        let body = bored(&at);
        let whole = volume(&body);
        assert_eq!(voids(&body), 1);
        let s = cut(&body, &level(61.0));
        let upper = below(120.0) - below(61.0);
        is(&part(&s.done.body, &s.front), upper, 0);
        is(&part(&s.done.body, &s.back), whole - upper, 0);
        let s = cut(&body, &level(20.0));
        let apart = below(120.0) - 2.0 * below(20.0);
        is(&part(&s.done.body, &s.front), 0.5 * (whole + apart), 0);
        is(&part(&s.done.body, &s.back), 0.5 * (whole - apart), 0);
    }
}

#[test]
fn the_nurbs_twin_of_the_drum_opens_the_same() {
    let twin = scx_bodyq::nurbs_twin(&drum(), &[]).unwrap().body;
    for z in [10.0, 61.0] {
        let s = cut(&twin, &level(z));
        is(&part(&s.done.body, &s.back), below(z), 0);
        is(&part(&s.done.body, &s.front), below(120.0) - below(z), 0);
    }
}

/// A bar 100 x 40 x 40 with two voids of section 20 x 20: x 10 to 30 and x 40 to 90.
fn two_voids() -> Brep {
    let bar = cuboid([0.0; 3], [100.0, 40.0, 40.0]);
    let bar = less(&bar, &cuboid([10.0; 3], [30.0; 3]));
    less(&bar, &cuboid([40.0, 10.0, 10.0], [90.0, 30.0, 30.0]))
}

#[test]
fn of_two_voids_only_the_cut_one_opens() {
    let body = two_voids();
    is(&body, 160_000.0 - 28_000.0, 2);
    // Through the second void, between the two, and through the first.
    for (x, left, voids) in [
        (60.0, 96_000.0 - 16_000.0, [1, 0]),
        (35.0, 56_000.0 - 8_000.0, [1, 1]),
        (20.0, 32_000.0 - 4_000.0, [0, 1]),
    ] {
        let s = cut(&body, &across(x));
        is(&part(&s.done.body, &s.back), left, voids[0]);
        is(&part(&s.done.body, &s.front), 132_000.0 - left, voids[1]);
    }
}

/// A rod r 3 along the bar parts a plug from each wall it crosses. Without the plug between the
/// voids they are one void; without the plug at an end that end's void is open.
#[test]
fn voids_a_removed_plug_lay_between_become_one() {
    let body = two_voids();
    let core = Surface::Cylinder(
        Cylinder::new(
            frame([0.0, 20.0, 20.0], X, Z),
            Length::from_mm(3.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let s = cut(&body, &core);
    assert_eq!(s.back.len(), 3, "a plug in each wall across the rod");
    // The plug's middle in x, by its vertices: at 5, 35 and 95.
    let plug = |x: f64| {
        s.back
            .iter()
            .copied()
            .find(|&r| {
                let at = part(&s.done.body, &[r]).bounding_box().unwrap().mid();
                (at.x - x).abs() < 1.0
            })
            .unwrap()
    };
    let without = |x: f64| -> Brep {
        let gone = plug(x);
        let kept: Vec<RegionId> = s.done.body.lumps().filter(|&r| r != gone).collect();
        walled(&s.done.body, &kept)
    };
    let left = |h: f64| 132_000.0 - PI * 9.0 * h;
    is(&without(35.0), left(10.0), 1);
    is(&without(5.0), left(10.0), 1);
    is(&without(95.0), left(10.0), 1);
    is(&part(&s.done.body, &s.front), left(30.0), 0);
}

/// #2716: an 8 mm cavity in the left half of a 20 mm cube holds a loose ball.
#[test]
fn a_plane_beside_or_through_the_hollow_keeps_the_loose_ball() {
    let cube = cuboid([0.0; 3], [20.0; 3]);
    let cavity = cuboid([1.0, 6.0, 6.0], [9.0, 14.0, 14.0]);
    let ball = sphere(
        &frame([5.0, 10.0, 10.0], Z, X),
        Length::from_mm(2.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let body = op(&less(&cube, &cavity), &ball, BooleanOp::Union);
    let ball_volume = 32.0 * PI / 3.0;
    is(&body, 8000.0 - 512.0 + ball_volume, 1);

    // At x = 10 the whole cavity stays behind. At x = 8 the cut opens it,
    // leaving 7 mm of the cavity behind and 1 mm in front. Both miss the ball.
    for (x, depth, closed) in [(10.0, 8.0, 1), (8.0, 7.0, 0)] {
        let s = cut(&body, &across(x));
        let b = &s.done.body;
        assert_eq!(b.lumps().count(), 3);
        assert_eq!((s.front.len(), s.back.len()), (1, 2));
        let front = part(b, &s.front);
        let mut back = [s.back[0], s.back[1]].map(|r| part(b, &[r]));
        back.sort_by(|a, b| volume(a).total_cmp(&volume(b)));
        is(&back[0], ball_volume, 0);
        is(&back[1], 400.0 * x - 64.0 * depth, closed);
        is(&front, 400.0 * (20.0 - x) - 64.0 * (8.0 - depth), 0);
        let sum = volume(&front) + volume(&back[0]) + volume(&back[1]);
        is(&body, sum, 1);
    }
}

/// A hollow block (half sides 50 and 40) with a hollow block (20 and 10) in its void.
#[test]
fn a_lump_in_the_void_keeps_or_loses_its_own() {
    let about = |h: f64| cuboid([-h; 3], [h; 3]);
    let island = less(&about(20.0), &about(10.0));
    let shell = less(&about(50.0), &about(40.0));
    let body = op(&shell, &island, BooleanOp::Union);
    is(&body, 488_000.0 + 56_000.0, 2);

    // Beside the island: it stays whole, in the open, its own void closed.
    let s = cut(&body, &across(30.0));
    let cap = 20.0 * 10_000.0 - 10.0 * 6_400.0;
    is(&part(&s.done.body, &s.front), cap, 0);
    is(&part(&s.done.body, &s.back), 544_000.0 - cap, 1);

    // Through the island: every piece is open, alone and with its side's other.
    let s = cut(&body, &across(0.0));
    let b = &s.done.body;
    is(&part(b, &s.front), 272_000.0, 0);
    is(&part(b, &s.back), 272_000.0, 0);
    let pieces = |v: f64| -> Vec<RegionId> {
        b.lumps()
            .filter(|&r| (volume(&part(b, &[r])) - v).abs() < 1.0)
            .collect()
    };
    let (walls, islands) = (pieces(244_000.0), pieces(28_000.0));
    assert_eq!((walls.len(), islands.len()), (2, 2));
    // The whole shell without the island, and the whole island without the shell, are closed.
    is(&walled(b, &walls), 488_000.0, 1);
    is(&walled(b, &islands), 56_000.0, 1);
    // Half the island in the whole shell: its void is one with the shell's.
    is(&walled(b, &[walls[0], walls[1], islands[0]]), 516_000.0, 1);
    // The whole island in half the shell: its own void alone is closed.
    is(
        &walled(b, &[walls[0], islands[0], islands[1]]),
        300_000.0,
        1,
    );
}

/// Two blocks that share an edge, one hollow: the hollow one only touches the removed one, on an
/// edge, and keeps its void closed.
#[test]
fn a_void_in_a_lump_that_only_touches_the_removed_one_stays_closed() {
    let hollow = less(&cuboid([0.0; 3], [10.0; 3]), &cuboid([2.0; 3], [8.0; 3]));
    let beside = cuboid([10.0, 10.0, 0.0], [20.0, 20.0, 10.0]);
    let body = op(&hollow, &beside, BooleanOp::Union);
    is(&body, 1784.0, 1);
    is(&part(&body, &[lump_of(&body, 784.0)]), 784.0, 1);
    is(&part(&body, &[lump_of(&body, 1000.0)]), 1000.0, 0);
}
