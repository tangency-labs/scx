// Written for solidcorex. Apache-2.0.
//! A pipe or a wall moved beside the round between them where that round runs over the line two
//! smooth pieces of the wall share, so that it is a face for each (issue 2829).
//!
//! - **The oval**: half axes 18 and 11, z 0 to 36, its outline four conic arcs that meet on the
//!   axes; a pipe of radius 6 at z 18 from its axis out to 32, toward +x, +y or the diagonal, or
//!   right through along x; the foot rounded.
//! - **The egg**: half the ellipse 16 by 24 turned about its long axis z, its profile two arcs that
//!   meet at z 0, cut by the plane through (0, 0, 9) with the normal (1/2, 0, sqrt(3)/2), the edge
//!   rounded.
//! - **Two eggs**: 12 by 24 along z and 11 by 24 along x, joined, their edge rounded.
//!
//! **Volumes.** By quadrature, without the kernel.
//! - The oval: `foot_over_a_seam`'s way, the wall a point of the ellipse for each point of the
//!   pipe's section. A shell is the solid less the one inside it, or the one outside it less the
//!   solid: the ellipse moved along its normal, the pipe's radius, the ends and the round's radius
//!   all changed by the wall.
//! - The egg is the body inside it moved in by the round's radius, and grown by it again: with `V`,
//!   `S` and `M` that body's volume, area and integral of the mean curvature (its edge counted by
//!   the angle its normals turn through), a body `p` outside it holds
//!   `V + S p + M p^2 + 4 pi p^3 / 3`.
//! - Two eggs: a third of the cube of the farther of the two surfaces over all directions from the
//!   middle, and the round as at the post.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::OnceLock;

use scx_brep::op::Proofs;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::vector2d::Point2;
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};

use crate::foot_over_a_seam::{holds, moved, moved_twice, rounds, stands, under};
use crate::sc_b11::{
    cut, cylinder, extrude_xy, face_at, fillet, frame, mm, rel, solid_shells, union, vol, with_cx,
};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// A quarter of the ellipse of half axes `a` and `b`, the `k`th from +x.
fn quarter(a: f64, b: f64, k: usize) -> Segment {
    let (s, e) = match k {
        0 => ([a, 0.0], [0.0, b]),
        1 => ([0.0, b], [-a, 0.0]),
        2 => ([-a, 0.0], [0.0, -b]),
        _ => ([0.0, -b], [a, 0.0]),
    };
    let p = |x: f64, y: f64| Point2::new(x, y);
    let mid = p(s[0] + e[0], s[1] + e[1]);
    Segment::conic(
        p(s[0], s[1]),
        mid,
        p(e[0], e[1]),
        std::f64::consts::FRAC_1_SQRT_2,
    )
    .unwrap()
}

/// The point at the pipe's side where a pipe toward (`x`, `y`) meets the oval, clear of the divisions.
fn beside([x, y]: [f64; 2]) -> [f64; 3] {
    let (u, v) = ([x / 18.0, y / 11.0], [-6.0 * y / 18.0, 6.0 * x / 11.0]);
    let (a, b) = (u[0] * u[0] + u[1] * u[1], u[0] * v[0] + u[1] * v[1]);
    let c = v[0] * v[0] + v[1] * v[1] - 1.0;
    let t = ((b * b - a * c).sqrt() - b) / a;
    [t * x - 6.0 * y, t * y + 6.0 * x, 18.0]
}

/// The oval post with a pipe toward (`x`, `y`) from its axis, the foot rounded `foot`.
fn oval_to([x, y]: [f64; 2], foot: f64) -> Brep {
    let wall = extrude_xy((0..4).map(|k| quarter(18.0, 11.0, k)).collect(), 0.0, 36.0);
    let body = union(&wall, &cylinder([0.0, 0.0, 18.0], [x, y, 0.0], 6.0, 32.0));
    fillet(&body, &[beside([x, y])], foot)
}

/// A pipe on a quarter's end, at +x and at +y, moves out by 0.5, alone and with its round.
#[test]
fn a_pipe_on_an_oval_s_division_is_moved_with_its_foot() {
    for (to, foot, want) in [
        (
            [1.0, 0.0],
            2.0,
            [24_070.318_792, 24_376.457_896, 24_385.098_283],
        ),
        (
            [0.0, 1.0],
            2.0,
            [24_811.967_300, 25_232.470_461, 25_248.128_741],
        ),
        (
            [1.0, 0.0],
            1.0,
            [24_059.203_478, 24_364.851_051, 24_369.701_963],
        ),
    ] {
        let body = oval_to(to, foot);
        assert!(rel(vol(&body), want[0]) < 1e-9, "{to:?}");
        let wall = face_at(&body, [28.0 * to[0], 28.0 * to[1], 24.0]);
        for proofs in BOTH {
            let tag = format!("{to:?}, {foot}, {proofs:?}");
            holds(&moved(&body, &[wall], 0.5, proofs, &tag), want[1], &tag);
        }
        let mut walls = rounds(&body);
        assert_eq!(walls.len(), 2, "{to:?}");
        walls.push(wall);
        let tag = format!("{to:?}, {foot}, with its round");
        let made = moved(&body, &walls, 0.5, Proofs::Prove, &tag);
        holds(&made, want[2], &tag);
    }
}

/// A post moved twice has its walls rounded twice and the walls its round rolls on placed once: they
/// are one wall still, over a division of the oval and clear of it.
#[test]
fn an_oval_post_moved_twice_is_moved_beside_its_foot() {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    for (to, foot, want) in [
        ([1.0, 0.0], 2.0, 24_376.457_896),
        ([s, s], 1.0, 24_928.939_214),
    ] {
        let body = oval_to(to, foot);
        let wall = face_at(&body, [28.0 * to[0], 28.0 * to[1], 24.0]);
        let tag = format!("{to:?}");
        let made = moved(&moved_twice(&body), &[wall], 0.5, Proofs::Sample, &tag);
        holds(&made, want, &tag);
    }
}

/// Clear of the divisions, on the diagonal, the round is one face, and moves as it always has.
#[test]
fn a_pipe_clear_of_an_oval_s_divisions_is_moved_as_before() {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let body = oval_to([s, s], 1.0);
    assert_eq!(rounds(&body).len(), 1);
    let wall = face_at(&body, [28.0 * s, 28.0 * s, 24.0]);
    for proofs in BOTH {
        let tag = format!("{proofs:?}");
        holds(
            &moved(&body, &[wall], 0.5, proofs, &tag),
            24_928.939_214,
            &tag,
        );
    }
}

/// The oval post with the pipe right through, both feet rounded `foot` (sharp at zero).
fn through(foot: f64) -> Brep {
    let wall = extrude_xy((0..4).map(|k| quarter(18.0, 11.0, k)).collect(), 0.0, 36.0);
    let body = union(
        &wall,
        &cylinder([-32.0, 0.0, 18.0], [1.0, 0.0, 0.0], 6.0, 64.0),
    );
    if foot > 0.0 {
        fillet(&body, &[beside([1.0, 0.0]), beside([-1.0, 0.0])], foot)
    } else {
        body
    }
}

/// The pipe's two walls move out by 0.5 beside their feet.
#[test]
fn a_pipe_through_an_oval_is_moved_with_both_feet() {
    for (foot, want) in [
        (0.0, 26_328.619_448),
        (0.3, 26_329.325_774),
        (2.1, 26_362.799_321),
    ] {
        let body = through(foot);
        let walls = [28.0, -28.0].map(|x| face_at(&body, [x, 0.0, 24.0]));
        for proofs in BOTH {
            let tag = format!("{foot}, {proofs:?}");
            holds(&moved(&body, &walls, 0.5, proofs, &tag), want, &tag);
        }
    }
}

/// `body` hollowed to `wall` (outside it above zero), the faces `open` left open.
fn hollowed(body: &Brep, open: &[FaceId], wall: f64, proofs: Proofs, tag: &str) -> Brep {
    under(proofs, |cx| shell(body, open, mm(wall), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
        .body
}

/// Hollowed to 1.5 with its bottom open, inward and outward. The ellipse moved in is no ellipse, and
/// its wall is fitted within the resolution: so much the sharp shell is off too, which has always
/// been built.
#[test]
fn an_oval_with_a_pipe_through_is_hollowed_with_both_feet() {
    for (foot, wants) in [
        (0.0, [6_952.957_640, 8_340.753_443]),
        (2.1, [6_912.379_923, 8_311.325_436]),
    ] {
        let body = through(foot);
        let bottom = face_at(&body, [0.0, 0.0, 0.0]);
        for (wall, want) in [-1.5, 1.5].into_iter().zip(wants) {
            let proofs = if wall < 0.0 {
                Proofs::Prove
            } else {
                Proofs::Sample
            };
            let tag = format!("{foot}, {wall}, {proofs:?}");
            let made = hollowed(&body, &[bottom], wall, proofs, &tag);
            assert!(stands(&made, want, 5e-7, &tag).is_clean(), "{tag}");
            assert_eq!(solid_shells(&made), 1, "{tag}");
        }
    }
}

/// An egg of `a` across and `b` along its axis, about `axis` through the origin.
fn egg(a: f64, b: f64, axis: [f64; 3], x: [f64; 3]) -> Brep {
    let profile = vec![
        quarter(a, b, 3),
        quarter(a, b, 0),
        Segment::line(Point2::new(0.0, b), Point2::new(0.0, -b)),
    ];
    // the region's y is the axis
    let z = [
        x[1] * axis[2] - x[2] * axis[1],
        x[2] * axis[0] - x[0] * axis[2],
        x[0] * axis[1] - x[1] * axis[0],
    ];
    with_cx(|cx| {
        let region = Region::new(profile, vec![], cx.doc.resolution()).unwrap();
        let on = frame([0.0; 3], z, x);
        scx_make::revolve(&region, &on, scx_make::Turn::Full, cx)
            .unwrap()
            .body
    })
}

/// The edges of `b` every point of which `on` takes.
fn edges_on(b: &Brep, on: impl Fn([f64; 3]) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=6).all(|k| {
                let p = curve.point(interval.min() + interval.length() * f64::from(k) / 6.0);
                on([p.x, p.y, p.z])
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The egg cut by the plane through (0, 0, 9), square to z where `level`, its edge rounded `r`.
fn cut_egg(level: bool, r: f64) -> Brep {
    let whole = egg(16.0, 24.0, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let n = if level {
        [0.0, 0.0, 1.0]
    } else {
        [0.5, 0.0, 0.75_f64.sqrt()]
    };
    let body = cut(&whole, &cylinder([0.0, 0.0, 9.0], n, 80.0, 60.0));
    let rim = edges_on(&body, |p| (p[0] * n[0] + (p[2] - 9.0) * n[2]).abs() < 1e-6);
    crate::sc_b11::blended(
        &body,
        rim,
        scx_blend::Size::Radius(mm(r)),
        scx_surface::blend::Section::Circle,
    )
}

/// The rim of an egg cut askew runs over the line its two arcs meet in and over its seam. Outward by 1
/// and inward by 1. The full check finds nothing; what it leaves undecided it leaves on the egg as it
/// was given.
#[test]
fn an_egg_cut_askew_is_hollowed_with_its_rim() {
    let body = cut_egg(false, 2.0);
    assert!(rel(vol(&body), 19_294.829_362) < 2e-9);
    for (wall, want) in [(1.0, 3_917.090_666), (-1.0, 3_478.216_712)] {
        for proofs in BOTH {
            let tag = format!("{wall}, {proofs:?}");
            stands(&hollowed(&body, &[], wall, proofs, &tag), want, 2e-8, &tag);
        }
    }
}

/// A rim wide beside the wall, 8.2 round and moved in by 1.5: the two rounds are proved apart
/// although the box of an arc of the one holds the arc of the other.
#[test]
fn an_egg_with_a_wide_rim_is_hollowed() {
    let body = cut_egg(false, 8.2);
    assert!(rel(vol(&body), 18_121.192_725) < 3e-9);
    // (what it takes to prove them apart is what `Sample` never asked)
    let made = hollowed(&body, &[], -1.5, Proofs::Prove, "wide");
    stands(&made, 4_671.999_720, 2e-8, "wide");
}

/// Cut level its rim is one ring torus's, and it is hollowed as it always has been.
#[test]
fn an_egg_cut_level_is_hollowed_as_before() {
    let made = hollowed(&cut_egg(true, 2.0), &[], 1.0, Proofs::Prove, "level");
    stands(&made, 3_926.789_747, 2e-8, "level");
}

/// Two eggs joined, their edge rounded 4.8: a round for each half of the edge, each over the
/// divisions of both eggs.
fn two_eggs() -> &'static Brep {
    static BODY: OnceLock<Brep> = OnceLock::new();
    BODY.get_or_init(|| {
        let up = egg(12.0, 24.0, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let along = egg(11.0, 24.0, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let body = union(&up, &along);
        // `x` and `y` across an egg of `a`, `z` along it
        let on = |a: f64, x: f64, y: f64, z: f64| {
            ((x * x + y * y) / (a * a) + z * z / 576.0 - 1.0).abs() < 1e-5
        };
        let edge = edges_on(&body, |[x, y, z]| on(12.0, x, y, z) && on(11.0, y, z, x));
        crate::sc_b11::blended(
            &body,
            edge,
            scx_blend::Size::Radius(mm(4.8)),
            scx_surface::blend::Section::Circle,
        )
    })
}

/// One egg's walls out by 0.5: the round comes off both eggs over their divisions and goes back on
/// between the grown egg and the other. The full check as at the cut egg.
#[test]
fn one_of_two_eggs_is_moved_with_the_round_between_them() {
    let body = two_eggs();
    assert!(rel(vol(body), 19_251.231_740) < 1e-9);
    let walls = [24.0, -24.0].map(|z| face_at(body, [0.0, 0.0, z]));
    for proofs in BOTH {
        let tag = format!("{proofs:?}");
        let made = moved(body, &walls, 0.5, proofs, &tag);
        stands(&made, 20_475.430_526, 3e-9, &tag);
    }
}
