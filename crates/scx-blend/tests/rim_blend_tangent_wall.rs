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
//! On a body all of whose faces are nets, geometry promotion disabled, the same blends are built on
//! the nets of the floor and the wall (#1085): also where the rim is near the wall, not at it.
//!
//! The hole is 5 deep; the floor is z = 0.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_bodyq::nurbs_twin;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_check::{Scope, Undecided, Why};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{
    SEAM_ANGLE, block, chamfer, cut, cylinder, edge_at, extrude_in, frame, mm, polygon, rel, round,
    sound, union, vol, with_cx,
};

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

/// `f` under `proofs`, geometry promotion disabled.
fn unpromoted<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The edges of `b` on the floor every point of which is `on` the rim.
fn on_floor(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let q = curve.point(interval.evaluate(f64::from(i) / 8.0));
                q.z.abs() < 1e-9 && on(q)
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Whether a point is on the circle of radius `r` about `[x, y]`.
fn on_circle([x, y]: [f64; 2], r: f64) -> impl Fn(Point3) -> bool {
    move |q| (fmath::hypot(q.x - x, q.y - y) - r).abs() < 1e-7
}

/// The rim blended on the twin of `b` with every face a net, geometry promotion disabled.
fn blended_on_nets(
    b: &Brep,
    rim: impl Fn(Point3) -> bool,
    (rounded, size): (bool, f64),
    proofs: Proofs,
) -> Result<(Brep, Brep), InsertError> {
    let nets = nurbs_twin(b, &[]).unwrap().body;
    let edges = on_floor(&nets, rim);
    assert!(!edges.is_empty());
    let (size, section) = if rounded {
        (Size::Radius(mm(size)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(size))), Section::Chord)
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let made = unpromoted(proofs, |cx| blend(&nets, &[ask], cx))?;
    Ok((nets, made.done.body))
}

/// [`blended_on_nets`] under both proofs takes `want` off, to `near`: one solid the full check
/// finds nothing on, every face still a net or the blend's own, and as many of them as the same blend
/// of `b` itself has: a seam under the blend parts none of its faces.
///
/// The check may leave open how a round stands to a wall it touches, that one pair and no other: the
/// round's face then meets itself at the touch, at either end of a net that records no period, and the
/// check reads a face there on one sheet only (`scx-check`, "One chart for both passes"). A chamfer crosses the wall there.
fn nets_leave(
    at: &str,
    b: &Brep,
    rim: impl Fn(Point3) -> bool,
    blend: (bool, f64),
    took: (f64, f64),
) {
    nets_leave_with(0, at, b, rim, blend, took);
}

/// [`nets_leave`], with `more` faces than the same blend of `b` itself has.
fn nets_leave_with(
    more: usize,
    at: &str,
    b: &Brep,
    rim: impl Fn(Point3) -> bool,
    blend: (bool, f64),
    (want, near): (f64, f64),
) {
    let (rounded, size) = blend;
    let edges = on_floor(b, &rim);
    let plain = if rounded {
        round(b, &edges, size)
    } else {
        chamfer(b, &edges, size)
    };
    let plain = plain.unwrap_or_else(|e| panic!("{at}, {blend:?}: {e:?}"));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let at = format!("{at}, {blend:?}, {proofs:?}");
        let (nets, made) =
            blended_on_nets(b, &rim, blend, proofs).unwrap_or_else(|e| panic!("{at}: {e:?}"));
        assert_eq!(
            made.faces().len(),
            plain.faces().len() + more,
            "{at}: faces"
        );
        let report = unpromoted(proofs, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "{at}: {report:?}");
        let open = |u: &Undecided| {
            let Undecided::FacesCross { a, b, why, .. } = u else {
                return false;
            };
            let own = |f: &FaceId| {
                made.face(*f)
                    .is_some_and(|f| matches!(f.surface(), Surface::Procedural(_)))
            };
            rounded && (own(a) || own(b)) && *why == Why::AtAllowance
        };
        assert!(report.undecided.iter().all(open), "{at}: {report:?}");
        assert!(report.undecided.len() <= 1, "{at}: {report:?}");
        if proofs == Proofs::Prove {
            assert!(report.unchecked.is_empty(), "{at}: {report:?}");
        }
        let took = vol(&nets) - vol(&made);
        assert!((took - want).abs() <= near, "{at}: took {took}, not {want}");
        let read = |s: &Surface| {
            matches!(
                s,
                Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Torus(_)
            )
        };
        assert!(
            !made.faces().any(|f| read(f.surface())),
            "{at}: a face is no net"
        );
    }
}

/// What a blend of size `s` on a rim of radius `a` takes off where a wall square to the floor
/// covers the angle `covered` about the hole's axis at a distance past `from` of it, and nothing
/// nearer: [`taken`]'s section, by Simpson's rule in `rho = lo + (hi - lo) t^2` on either side
/// of `from` (the root of the round's section at the rim, and of the angle at `from`).
fn taken_beside(a: f64, s: f64, rounded: bool, from: f64, covered: impl Fn(f64) -> f64) -> f64 {
    let h = |rho: f64| {
        if rounded {
            let u = a + s - rho;
            s - (s * s - u * u).max(0.0).sqrt()
        } else {
            a + s - rho
        }
    };
    let part = |lo: f64, hi: f64, behind: bool| {
        let g = |t: f64| {
            let rho = lo + (hi - lo) * t * t;
            let open = 2.0 * PI - if behind { covered(rho) } else { 0.0 };
            h(rho) * rho * open * 2.0 * (hi - lo) * t
        };
        let n = 20_000_u32;
        let step = 1.0 / f64::from(n);
        let mut sum = g(0.0) + g(1.0);
        for i in 1..n {
            sum += if i % 2 == 1 { 4.0 } else { 2.0 } * g(f64::from(i) * step);
        }
        sum * step / 3.0
    };
    part(a, from, false) + part(from, a + s, true)
}

/// [`taken_beside`] a flat wall `from` off the hole's axis.
fn taken_beside_flat(a: f64, s: f64, rounded: bool, from: f64) -> f64 {
    let covered = |rho: f64| 2.0 * fmath::acos((from / rho).min(1.0));
    taken_beside(a, s, rounded, from, covered)
}

/// The step's part ([`Wall::Step`]) with its hole at (20, `y`), the hole's seam towards `seam`.
fn step(y: f64, seam: [f64; 2]) -> Brep {
    let with_wall = union(
        &block([0.0, 0.0, -10.0], [40.0, 30.0, 10.0]),
        &block([0.0, 20.0, 0.0], [40.0, 10.0, 10.0]),
    );
    cut(&with_wall, &hole([20.0, y], seam))
}

/// A hole's tool, radius 5 and 5 deep, its seam towards `seam`.
fn hole([x, y]: [f64; 2], seam: [f64; 2]) -> Brep {
    let at = frame([x, y, -5.0], [0.0, 0.0, 1.0], [seam[0], seam[1], 0.0]);
    with_cx(|cx| scx_make::cylinder(&at, mm(5.0), mm(5.0), cx).unwrap().body)
}

/// The rim of the step's hole at (20, `y`) blended on nets with geometry promotion disabled
/// (#1085), refused before (`FaceClosesToPoint` where it touches the wall's foot, `IntoMaterial` 1
/// off it), as the blend cut off by the wall was built from the floor's plane and the wall's
/// ruling only. It leaves `left`, as on the plain part, with the hole's seam in the open, where
/// [`cylinder`] puts it, at the touch, across from it and 30 degrees to either side of both.
fn the_steps_rim_on_nets_leaves(y: f64, blend: (bool, f64), left: f64) {
    let (rounded, size) = blend;
    let want = taken_beside_flat(5.0, size, rounded, 20.0 - y);
    // the block, the wall and the hole
    let base = 12_000.0 + 4000.0 - 125.0 * PI;
    assert!((base - want - left).abs() < 1e-6, "{y} {blend:?}: {want}");
    let turned = |degrees: f64| {
        let a = degrees.to_radians();
        [fmath::cos(a), fmath::sin(a)]
    };
    for seam in [
        [1.0, 0.0],
        turned(SEAM_ANGLE.to_degrees()),
        [0.0, 1.0],
        [0.0, -1.0],
        turned(60.0),
        turned(120.0),
        turned(240.0),
        turned(300.0),
    ] {
        let at = format!("hole at {y}, seam {seam:?}");
        let rim = on_circle([20.0, y], 5.0);
        nets_leave(&at, &step(y, seam), rim, blend, (want, 1e-4));
    }
}

#[test]
fn a_rim_chamfer_touching_a_wall_on_nets_is_cut_off_by_the_wall() {
    the_steps_rim_on_nets_leaves(15.0, (false, 2.0), 15_546.538_019);
}

#[test]
fn a_wide_rim_chamfer_touching_a_wall_on_nets_is_cut_off_by_the_wall() {
    the_steps_rim_on_nets_leaves(15.0, (false, 4.0), 15_352.727_015);
}

#[test]
fn a_rim_round_touching_a_wall_on_nets_is_cut_off_by_the_wall() {
    the_steps_rim_on_nets_leaves(15.0, (true, 2.0), 15_581.424_948);
}

#[test]
fn a_rim_chamfer_near_a_wall_on_nets_is_cut_off_by_the_wall() {
    the_steps_rim_on_nets_leaves(14.0, (false, 3.0), 15_448.939_789);
}

/// The same in a pocket whose side the rim touches and beside a boss it touches, a rim clear of
/// every wall, and a rim in the corner of two walls, near both and touching both.
#[test]
fn a_rim_blend_on_nets_is_cut_off_by_a_pockets_side_a_boss_and_two_walls() {
    for blend in [(false, 2.0), (true, 2.0)] {
        let (rounded, size) = blend;
        let at_touch = taken(5.0, size, rounded);
        for wall in [Wall::Pocket, Wall::Boss] {
            let (r, c) = wall.hole();
            let rim = on_circle(c, r);
            let at = format!("{wall:?}");
            nets_leave(&at, &part(wall), rim, blend, (at_touch, 1e-4));
        }
        let clear = taken_beside(5.0, size, rounded, 5.0 + size, |_| 0.0);
        let b = step(10.0, [0.6, 0.31]);
        nets_leave(
            "clear",
            &b,
            on_circle([20.0, 10.0], 5.0),
            blend,
            (clear, 1e-4),
        );
    }
    let corner = union(
        &union(
            &block([0.0, 0.0, -10.0], [40.0, 30.0, 10.0]),
            &block([0.0, 20.0, 0.0], [40.0, 10.0, 10.0]),
        ),
        &block([25.0, 0.0, 0.0], [15.0, 30.0, 10.0]),
    );
    // the seam in the open, at either touch and across from one
    let open = [0.6, 0.31];
    let at_touch = [open, [0.0, 1.0], [1.0, 0.0], [-1.0, 0.0]];
    for (c, size, seams) in [
        ([19.0, 14.0], 3.0, &at_touch[..1]),
        ([20.0, 15.0], 2.0, &at_touch[..]),
        // past the corner of the feet at the floor, where a round is refused
        ([20.0, 15.0], 4.0, &at_touch[..1]),
    ] {
        // the two walls' angles meet from the corner of their feet on, a root of two times as far
        let from = 20.0 - c[1];
        let covered = |rho: f64| {
            let w = 2.0 * fmath::acos((from / rho).min(1.0));
            2.0 * w - (w - 0.5 * PI).max(0.0)
        };
        for rounded in [false, true] {
            if rounded && 5.0 + size > from * 2.0_f64.sqrt() {
                continue;
            }
            let want = taken_beside(5.0, size, rounded, from, covered);
            for &seam in seams {
                let b = cut(&corner, &hole(c, seam));
                let at = format!("corner {c:?}, seam {seam:?}");
                nets_leave(&at, &b, on_circle(c, 5.0), (rounded, size), (want, 1e-4));
            }
        }
    }
}

/// The pocket with a hole of 4 whose rim touches its side, rounded by 2.6. The hole's seam ends on the
/// round, and its last place beside it was a rounding past the coincidence from the round's corner: refused
/// under exact proofs in 0.10.0 (`UndecidedSpan`), as were 8 more of 72 answers, 36 such pockets in both
/// modes.
#[test]
fn a_rim_round_on_nets_beside_a_pocket_does_not_hang_on_a_rounding() {
    let pocket = cut(
        &block([0.0, 0.0, -10.0], [40.0, 40.0, 20.0]),
        &block([5.0, 5.0, 0.0], [30.0, 30.0, 10.0]),
    );
    let c = [20.0, 31.0];
    let b = cut(
        &pocket,
        &cylinder([c[0], c[1], -5.0], [0.0, 0.0, 1.0], 4.0, 5.0),
    );
    let want = taken(4.0, 2.6, true);
    nets_leave(
        "hole of 4",
        &b,
        on_circle(c, 4.0),
        (true, 2.6),
        (want, 1e-4),
    );
}

/// Beside a round boss of radius 6, its foot 0.5 off the rim and touching it: the wall is a
/// cylinder's net, carried on along itself alone.
#[test]
fn a_rim_blend_on_nets_is_cut_off_by_a_round_boss() {
    let plate = block([0.0, 0.0, -10.0], [40.0, 30.0, 10.0]);
    let with_boss = union(
        &plate,
        &cylinder([20.0, 20.0, 0.0], [0.0, 0.0, 1.0], 6.0, 8.0),
    );
    for y in [8.5, 9.0] {
        let apart = 20.0 - y;
        let covered = |rho: f64| {
            let cos = (rho * rho + apart * apart - 36.0) / (2.0 * rho * apart);
            2.0 * fmath::acos(cos.min(1.0))
        };
        for rounded in [false, true] {
            let want = taken_beside(5.0, 2.0, rounded, apart - 6.0, covered);
            let b = cut(&with_boss, &hole([20.0, y], [0.6, 0.31]));
            let rim = on_circle([20.0, y], 5.0);
            nets_leave(&format!("boss {y}"), &b, rim, (rounded, 2.0), (want, 1e-4));
        }
    }
}

/// What a blend of `s` on the rim of radius `a` takes off in front of a wall `from` off the hole's
/// axis at the floor, `lean` nearer for each unit down: level by level, the ring between the hole
/// and the blend less its parts past the wall. The midpoint rule on 200000 levels, each `s t^2`
/// down (the root of the round's section at the floor).
fn taken_under(a: f64, (rounded, s): (bool, f64), from: f64, lean: f64) -> f64 {
    // a disc of radius `r` this side of a line `w` off its centre
    let disc = |r: f64, w: f64| {
        let whole = PI * r * r;
        if w >= r {
            return whole;
        }
        whole - (r * r * fmath::acos(w / r) - w * (r * r - w * w).sqrt())
    };
    let n = 200_000_u32;
    (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) / f64::from(n);
            let down = s * t * t;
            let w = from - lean * down;
            let out = if rounded {
                a + s - (s * s - (s - down) * (s - down)).max(0.0).sqrt()
            } else {
                a + s - down
            };
            (disc(out, w) - disc(a, w)) * 2.0 * s * t / f64::from(n)
        })
        .sum()
}

/// A plate and a wall on it whose foot is the line y = 20 and whose front goes back by `lean` for each
/// unit up, 8 high.
fn leaning_step(lean: f64) -> Brep {
    let side = [
        [0.0, -10.0],
        [40.0, -10.0],
        [40.0, 8.0],
        [20.0 + 8.0 * lean, 8.0],
        [20.0, 0.0],
        [0.0, 0.0],
    ];
    let across = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    extrude_in(&across, polygon(&side), vec![], 0.0, 40.0)
}

/// Whether the round on the rim of `b` is refused on nets, with exact and with sampled proofs, for
/// its room at the wall.
fn round_is_refused(at: &str, b: &Brep, rim: impl Fn(Point3) -> bool, size: f64) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = blended_on_nets(b, &rim, (true, size), proofs);
        let e = made.map(|_| ()).unwrap_err();
        let named = matches!(
            e,
            InsertError::FaceClosesToPoint { .. }
                | InsertError::Unrolled { .. }
                | InsertError::TooLarge { .. }
        );
        assert!(named, "{at}, {proofs:?}: {e:?}");
    }
}

/// A wall that leans over the hole, and one that leans away from it: this one, carried on through
/// the floor, comes back under it and ends on the hole's side. Both blended with the rim 1 off its
/// foot.
///
/// The second takes the whole width of the blend where the rim has no vertex. The blend's face is
/// still in two parts there, met at the hole's seam, where the plain part's is one: only at a vertex of
/// the rim is it ended yet (#1085).
#[test]
fn a_rim_chamfer_on_nets_is_cut_off_by_a_leaning_wall() {
    for (top, lean) in [(17.0, -0.3), (24.0, 0.4)] {
        let side = [
            [0.0, -10.0],
            [30.0, -10.0],
            [30.0, 10.0],
            [top, 10.0],
            [20.0, 0.0],
            [0.0, 0.0],
        ];
        let across = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let with_wall = extrude_in(&across, polygon(&side), vec![], 0.0, 40.0);
        let b = cut(&with_wall, &hole([20.0, 14.0], [0.6, 0.31]));
        let want = taken_under(5.0, (false, 3.0), 6.0, lean);
        let rim = on_circle([20.0, 14.0], 5.0);
        let (at, more) = (format!("top {top}"), usize::from(lean > 0.0));
        nets_leave_with(more, &at, &b, rim, (false, 3.0), (want, 1e-4));
    }
}

/// A plate 40 wide with `holes` square holes through it in rows of 38 in front of the hole at (20, `y`), and
/// a wall behind its foot at y = 20 that leans away by `lean`.
fn beside_holes(holes: u32, y: f64, lean: f64) -> Brep {
    cut(&plate_and_wall(holes, lean), &hole([20.0, y], [0.6, 0.31]))
}

/// [`beside_holes`] without the hole beside the wall.
fn plate_and_wall(holes: u32, lean: f64) -> Brep {
    let rows = f64::from(holes.div_ceil(38));
    let holes = (0..holes).map(|k| {
        let (x, y) = (2.0 + f64::from(k % 38), -30.0 - 2.0 * f64::from(k / 38));
        polygon(&[[x, y], [x + 0.5, y], [x + 0.5, y + 0.5], [x, y + 0.5]])
    });
    let front = -32.0 - 2.0 * rows;
    let outline = polygon(&[[0.0, front], [40.0, front], [40.0, 30.0], [0.0, 30.0]]);
    let up = frame([0.0, 0.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plate = extrude_in(&up, outline, holes.collect(), 0.0, 10.0);
    let across = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let side = polygon(&[
        [20.0, 0.0],
        [30.0, 0.0],
        [30.0, 8.0],
        [20.0 + 8.0 * lean, 8.0],
    ]);
    let wall = extrude_in(&across, side, vec![], 0.0, 40.0);
    union(&plate, &wall)
}

/// On a part with many faces far from the rim the blend is as on the part without them, built and
/// refused, and a refused one does not cost more than its share of them: it was read off the whole part
/// twice, face on face, and with four times the holes it took over six times the work.
#[test]
fn a_rim_blend_on_nets_beside_a_wall_does_not_go_by_what_stands_far_off() {
    let rim = |y| on_circle([20.0, y], 5.0);
    let b = beside_holes(40, 15.0, 0.0);
    let want = taken_beside_flat(5.0, 4.0, true, 5.0);
    nets_leave("touching", &b, rim(15.0), (true, 4.0), (want, 1e-4));
    let b = beside_holes(40, 14.0, 0.0);
    let want = taken_beside_flat(5.0, 3.0, false, 6.0);
    nets_leave("1 off", &b, rim(14.0), (false, 3.0), (want, 1e-4));
    let [few, many] = [100, 400].map(|holes| {
        let b = beside_holes(holes, 15.0, 0.4);
        let nets = nurbs_twin(&b, &[]).unwrap().body;
        let ask = BlendAsk {
            edges: on_floor(&nets, rim(15.0)),
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let (made, work) = unpromoted(Proofs::Sample, |cx| {
            (blend(&nets, &[ask], cx), cx.scratch.charged())
        });
        let e = made.map(|_| ()).unwrap_err();
        assert!(matches!(e, InsertError::FaceClosesToPoint { .. }), "{e:?}");
        work
    });
    assert!(many < 4 * few, "{few} units, then {many}");
}

/// The blend `ask` gives for the edges of `b` on the floor that are `on`, on nets, leaves `want` less, to
/// 1e-4, and nothing for the full check to find or leave open.
fn nets_lose(
    at: &str,
    b: &Brep,
    on: impl Fn(Point3) -> bool,
    ask: impl Fn(&Brep, Vec<EdgeId>) -> BlendAsk,
    want: f64,
) {
    let nets = nurbs_twin(b, &[]).unwrap().body;
    let edges = on_floor(&nets, on);
    assert!(!edges.is_empty(), "{at}");
    let ask = [ask(&nets, edges)];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = unpromoted(proofs, |cx| blend(&nets, &ask, cx));
        let made = made.unwrap_or_else(|e| panic!("{at}, {proofs:?}: {e:?}"));
        let body = made.done.body;
        let report = unpromoted(proofs, |cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
        let clean = report.list.is_empty() && report.undecided.is_empty();
        assert!(clean, "{at}, {proofs:?}: {report:?}");
        let took = vol(&nets) - vol(&body);
        let near = (took - want).abs() <= 1e-4;
        assert!(near, "{at}, {proofs:?}: took {took}, not {want}");
    }
}

/// A chamfer of a distance on the floor and an angle goes as far down the hole as the angle takes it,
/// past four times its distance too, and far holes change nothing of it: where the part was cut down to
/// four distances round the rim, those from 2.8 down were refused beside ten holes.
#[test]
fn far_holes_do_not_refuse_a_rim_chamfer_of_a_distance_and_an_angle_on_nets() {
    for holes in [0, 10] {
        let b = beside_holes(holes, 14.6, 0.0);
        for (down, first_on_floor) in [(2.5, true), (2.9, true), (3.6, true), (3.6, false)] {
            let ask = |nets: &Brep, edges: Vec<EdgeId>| {
                let level = |f: &FaceId| {
                    let held = nets.face(*f).unwrap().bounding_box().unwrap();
                    held.max().z - held.min().z < 1e-3
                };
                let e = nets.edge(edges[0]).unwrap();
                let mut beside = e.fins().map(|f| f.face);
                let along = beside.find(|f| level(f) == first_on_floor).unwrap();
                let (first, second) = if first_on_floor {
                    (0.7, down)
                } else {
                    (down, 0.7)
                };
                let size = Chamfer::DistanceAngle {
                    distance: mm(first),
                    angle: fmath::atan2(second, first),
                    along,
                };
                BlendAsk {
                    edges,
                    size: Size::Chamfer(size),
                    section: Section::Chord,
                }
            };
            let want = taken_beside_flat(5.0, 0.7, false, 5.4) * down / 0.7;
            let at = format!("{holes} holes, {down} down, floor first {first_on_floor}");
            nets_lose(&at, &b, on_circle([20.0, 14.6], 5.0), ask, want);
        }
    }
}

/// Blends by a radius on the sharp rim of a hole that widens downwards, whose feet are `r cot(w/2)` from
/// a rim of wedge `w`: the chamfer across the feet of a ball at 20 degrees, 5.7 radii, and a
/// round at 45 degrees. (A round at a sharper rim takes all of the wedge out to past two radii, so a wall
/// near enough to cut it off ends on the hole's side, and it is refused.) The same beside ten far holes.
#[test]
fn far_holes_do_not_refuse_a_blend_by_a_radius_on_a_sharp_rim_on_nets() {
    for (rounded, a, r, wedge, gap) in [(false, 1.0, 0.7, 20.0, 1.2), (true, 5.0, 1.0, 45.0, 1.9)] {
        let (wedge, deep) = (wedge * PI / 180.0, 2.0);
        let (slope, foot) = (fmath::tan(wedge), r / fmath::tan(0.5 * wedge));
        // how much of the height goes at `x` from the rim: all of the wedge as far as the foot on the
        // hole's side, but for what the ball keeps, then what is over the chord or the ball
        let down = |x: f64| {
            let side = x < foot * fmath::cos(wedge);
            if !rounded {
                let chord = (foot - x) / fmath::tan(0.5 * wedge);
                return if side { x * slope } else { chord };
            }
            if x < foot - r {
                return x * slope;
            }
            let ball = (r * r - (foot - x) * (foot - x)).max(0.0).sqrt();
            let under = if side { x * slope - r - ball } else { 0.0 };
            r - ball + under.max(0.0)
        };
        let n = 400_000_u32;
        let step = foot / f64::from(n);
        let want: f64 = (0..n)
            .map(|i| {
                let x = (f64::from(i) + 0.5) * step;
                let rho = a + x;
                let open = 2.0 * PI - 2.0 * fmath::acos(((a + gap) / rho).min(1.0));
                down(x) * rho * open * step
            })
            .sum();
        let y = 20.0 - a - gap;
        let at = frame([20.0, y, -deep], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let radii = [mm(a + deep / slope), mm(a)];
        let tool = with_cx(|cx| scx_make::cone(&at, radii, mm(deep), cx).unwrap().body);
        for holes in [0, 10] {
            let b = cut(&plate_and_wall(holes, 0.0), &tool);
            let ask = |_: &Brep, edges| BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: if rounded {
                    Section::Circle
                } else {
                    Section::Chord
                },
            };
            let at = format!("{holes} holes, rounded {rounded}");
            nets_lose(&at, &b, on_circle([20.0, y], a), ask, want);
        }
    }
}

/// A chamfer of 1 along a plate's front edge, cut off over part of its length by a wall that comes
/// near it at one end, and ended at the other by a face that goes out by 5 for each unit down: the
/// chamfer runs 5 on past the edge's end there. The same with ten holes far behind it.
#[test]
fn far_holes_do_not_refuse_a_chamfer_that_ends_on_a_leaning_face_on_nets() {
    let side = [[0.0, 0.0], [0.0, -10.0], [90.0, -10.0], [40.0, 0.0]];
    let front = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let plate = extrude_in(&front, polygon(&side), vec![], -30.0, 0.0);
    let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let foot = [[0.0, 0.4], [40.0, 4.0], [40.0, 30.0], [0.0, 30.0]];
    let part = union(&plate, &extrude_in(&up, polygon(&foot), vec![], 0.0, 8.0));
    // at `y` behind the edge the chamfer goes `1 - y` down, from the wall to the leaning face
    let n = 200_000_u32;
    let want: f64 = (0..n)
        .map(|i| {
            let y = (f64::from(i) + 0.5) / f64::from(n);
            let (down, from) = (1.0 - y, ((y - 0.4) / 0.09).max(0.0));
            ((40.0 - from) * down + 2.5 * down * down) / f64::from(n)
        })
        .sum();
    let mut b = part;
    for holes in [0, 10] {
        for k in 0..holes {
            let x = 2.0 + 3.0 * f64::from(k);
            b = cut(&b, &block([x, 20.0, -11.0], [1.0, 1.0, 20.0]));
        }
        let ask = |_: &Brep, edges| BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
            section: Section::Chord,
        };
        nets_lose(
            &format!("{holes} holes"),
            &b,
            |q| q.y.abs() < 1e-7,
            ask,
            want,
        );
    }
}

/// What the full check leaves open of a round of 4 on the rim that touches the upright wall, built with
/// exact proofs: whether its face crosses the wall by more than their records allow, one pair and no
/// other. The volume is right. The result says of the round's face that it was built on a second try; no warning
/// is of the pair.
#[test]
fn a_rim_round_touching_a_wall_on_nets_leaves_one_pair_undecided() {
    let nets = nurbs_twin(&step(15.0, [1.0, 0.0]), &[]).unwrap().body;
    let ask = BlendAsk {
        edges: on_floor(&nets, on_circle([20.0, 15.0], 5.0)),
        size: Size::Radius(mm(4.0)),
        section: Section::Circle,
    };
    let made = unpromoted(Proofs::Prove, |cx| blend(&nets, &[ask], cx)).unwrap();
    let body = &made.done.body;
    let took = vol(&nets) - vol(body);
    let want = taken_beside_flat(5.0, 4.0, true, 5.0);
    assert!((took - want).abs() < 1e-4, "took {took}, not {want}");
    // one face, though the rim is two edges
    let round = made.made.first().unwrap().face();
    assert!(made.made.iter().all(|m| m.face() == round));
    let report = unpromoted(Proofs::Prove, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    let [Undecided::FacesCross { a, b, why, .. }] = report.undecided.as_slice() else {
        panic!("{:?}", report.undecided);
    };
    assert_eq!(*why, Why::AtAllowance);
    let other = if *a == round { *b } else { *a };
    assert!([*a, *b].contains(&round), "{:?}", report.undecided);
    // the wall, all of it at y = 20
    let held = body.face(other).unwrap().bounding_box().unwrap();
    assert!(
        (held.min().y - 20.0).abs() < 1e-4 && (held.max().y - 20.0).abs() < 1e-4,
        "{held:?}"
    );
    let owed = Owed::ScxRetry;
    let of_round = |w: &Warning| {
        let edges = body.face(round).unwrap().uses().map(|u| u.edge().id());
        w.kind == WarningKind::Sampled { owed } && edges.map(Entity::Edge).any(|e| e == w.entity)
    };
    assert!(made.done.report.warnings.iter().any(of_round));
}

/// A round on a rim that touches a wall leaning away from it: the wall, carried on through the floor,
/// comes back under the rim and would end on the hole's side where the round runs out tangent on it.
/// Refused wherever the hole's seam is: built at some places of the seam, two edges of the hole's side
/// crossed there by 4e-5. (The plain part's is built with the seam at the touch alone.) The chamfer of
/// the same rim is built.
#[test]
fn a_rim_round_on_nets_over_a_wall_that_comes_back_under_it_is_refused() {
    for (lean, size) in [(0.003, 3.0), (0.01, 1.0), (0.03, 0.5), (0.4, 2.0)] {
        let with_wall = leaning_step(lean);
        let rim = || on_circle([20.0, 15.0], 5.0);
        for a in [SEAM_ANGLE, 0.5 * PI, 1.9] {
            let b = cut(
                &with_wall,
                &hole([20.0, 15.0], [fmath::cos(a), fmath::sin(a)]),
            );
            round_is_refused(&format!("lean {lean}, seam {a}"), &b, rim(), size);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                blended_on_nets(&b, rim(), (false, size), proofs).unwrap();
            }
        }
    }
}

/// A rim of radius 4 blended by 1.5, `gap` off the foot of a wall that leans away by `lean`: carried on
/// down it is `gap - lean d` off the hole at the depth `d`, so it comes back under the rim inside the
/// blend where `gap` is less than `1.5 lean`. The round is refused there and built elsewhere, the
/// chamfer always built, with the volume of the levels ([`taken_under`]).
#[test]
fn a_rim_blend_on_nets_beside_a_leaning_wall_goes_by_whether_the_wall_comes_back() {
    for (lean, gap) in [
        (0.0, 0.0),
        (0.02, 0.0),
        (0.02, 0.02),
        (0.02, 0.032),
        (0.025, 0.04),
    ] {
        let at = [18.0, 16.0 - gap];
        let tool = frame([at[0], at[1], -5.0], [0.0, 0.0, 1.0], [0.8, 0.6, 0.0]);
        let tool = with_cx(|cx| {
            scx_make::cylinder(&tool, mm(4.0), mm(5.0), cx)
                .unwrap()
                .body
        });
        let b = cut(&leaning_step(lean), &tool);
        for rounded in [true, false] {
            let name = format!("lean {lean}, gap {gap}, round {rounded}");
            let blend = (rounded, 1.5);
            if rounded && gap < 1.5 * lean {
                round_is_refused(&name, &b, on_circle(at, 4.0), 1.5);
                continue;
            }
            let want = taken_under(4.0, blend, 4.0 + gap, lean);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let made = blended_on_nets(&b, on_circle(at, 4.0), blend, proofs);
                let (nets, made) = made.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                let found =
                    unpromoted(proofs, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
                assert!(found.list.is_empty(), "{name}: {found:?}");
                let took = vol(&nets) - vol(&made);
                assert!(
                    (took - want).abs() < 1e-4,
                    "{name}: took {took}, not {want}"
                );
            }
        }
    }
}

/// The hole's side with a line drawn on it where a wall that leans away comes back under the rim: the
/// line on which the wall itself would end, and one across the hole above that and above the round's
/// contact. The wall would then end on an old line, or on a face the rim is no edge of. The round is
/// refused as without the line: with the second it was built, and left undecided by the full check.
/// Where the wall stays clear of the hole down to the round's contact the line changes nothing.
#[test]
fn a_line_drawn_on_the_holes_side_does_not_hide_a_wall_that_comes_back() {
    let size = 2.0;
    let level = || {
        Surface::Plane(scx_surface::Plane::new(frame(
            [0.0, 0.0, -0.5],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        )))
    };
    let front = |b: &Brep| {
        let leans = |s: &Surface| match s {
            Surface::Plane(p) => p.frame().z().y.abs() > 0.9 && p.frame().z().z.abs() > 1e-3,
            _ => false,
        };
        let front = b.faces().find(|f| leans(f.surface())).unwrap();
        front.surface().clone()
    };
    for (lean, gap, own) in [(0.03, 0.03, true), (0.03, 0.03, false), (0.02, 0.05, false)] {
        let name = format!("lean {lean}, gap {gap}, the wall's own line {own}");
        let at = [20.0, 15.0 - gap];
        let b = cut(&leaning_step(lean), &hole(at, [0.6, 0.31]));
        let by = if own { front(&b) } else { level() };
        let faces: Vec<FaceId> = (b.faces())
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect();
        let tools = [scx_boolean::Tool::Surface(&by)];
        let drawn = with_cx(|cx| scx_boolean::split_faces(&b, &faces, &tools, cx).unwrap());
        assert!(drawn.body.faces().len() > b.faces().len(), "{name}");
        let want = taken_under(5.0, (true, size), 5.0 + gap, lean);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = blended_on_nets(&drawn.body, on_circle(at, 5.0), (true, size), proofs);
            if gap < size * lean {
                let kind = made.map(|_| ()).unwrap_err().kind();
                let refused = matches!(kind, ErrorKind::Refused | ErrorKind::Unsupported);
                assert!(refused, "{name}, {proofs:?}: {kind:?}");
            } else {
                let (nets, made) = made.unwrap_or_else(|e| panic!("{name}, {proofs:?}: {e:?}"));
                let took = vol(&nets) - vol(&made);
                assert!(
                    (took - want).abs() < 1e-4,
                    "{name}: took {took}, not {want}"
                );
            }
        }
    }
}

/// The rim of a pocket 16 x 10 beside the wall, 1 off it, chamfered 2 all round: the ring of the
/// chamfer, `52 t + 4 t^2` wide at the level where it is `t` past the pocket, less the strip
/// `(t - 1) (16 + 2 t)` of it past the wall.
#[test]
fn a_pockets_rim_chamfer_on_nets_is_cut_off_by_the_wall_beside_it() {
    let with_wall = union(
        &block([0.0, 0.0, -10.0], [40.0, 30.0, 10.0]),
        &block([0.0, 20.0, 0.0], [40.0, 10.0, 10.0]),
    );
    let b = cut(&with_wall, &block([12.0, 9.0, -5.0], [16.0, 10.0, 5.0]));
    let rim = |q: Point3| (11.9..28.1).contains(&q.x) && (8.9..19.1).contains(&q.y);
    let want: f64 = (52.0 * 2.0 + 4.0 * 8.0 / 3.0) - (7.0 * 3.0 + 2.0 * 7.0 / 3.0 - 16.0);
    assert!((want - 105.0).abs() < 1e-12);
    nets_leave("pocket", &b, rim, (false, 2.0), (want, 1e-4));
}

/// A wall that ends inside the blend, its end face square to it: the part of the blend past that
/// end would go on behind the wall's front. Not built on nets yet, and never cut off there by the
/// wall's front carried on past its end: the refusal of the blend into the wall stands.
#[test]
fn a_rim_blend_on_nets_past_the_end_of_its_wall_is_refused() {
    let plate = block([0.0, 0.0, -10.0], [40.0, 30.0, 10.0]);
    let with_wall = union(&plate, &block([0.0, 20.0, 0.0], [21.0, 10.0, 10.0]));
    let b = cut(&with_wall, &hole([20.0, 14.0], [0.6, 0.31]));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = blended_on_nets(&b, on_circle([20.0, 14.0], 5.0), (false, 3.0), proofs);
        let e = made.map(|_| ()).unwrap_err();
        assert!(matches!(e, InsertError::IntoMaterial { .. }), "{e:?}");
    }
}
