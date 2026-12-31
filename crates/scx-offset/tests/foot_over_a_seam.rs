// Written for solidcorex. Apache-2.0.
//! The wall of a pipe moved beside the round at its foot where the round runs over the seam of the
//! wall it stands on (issue 2829): the same solid wherever that seam is, and the seam stays there.
//!
//! - **The post**: radius 16, z 0 to 36; the pipe of radius 6 from its axis along +x at z 18 to
//!   x 32; the foot rounded 2; the pipe's wall out by 0.5.
//! - **The hollow**: a block 50 x 50 x 40 about the origin with a ring (14 and 5) hollowed out, and
//!   a hole of radius 3.5 from the hollow's middle up to the top at (14, 0); the edge between the
//!   two rounded 1; the hole's wall in by 0.541266.
//!
//! The seam's azimuth is where the wall of the post, or of the hollow, starts. Seen from the
//! pipe's axis at 0 degrees, a circle that reaches `y` to the side on the radius `r` touches the
//! seam at `asin(y / r)`: the pipe's edge at 22.02 degrees before the move and at 23.97 after it,
//! the round's rail on the post at `asin(8 / 18)`, 26.39.
//!
//! **Volumes.** By quadrature, without the kernel.
//! - The post: `16^2 pi 36`; the pipe outside it, `32 - sqrt(16^2 - y^2)` over the pipe's section;
//!   the round, whose ball's centre runs where the wall and the pipe moved out by the round's
//!   radius meet: in the plane square to that curve it fills what is between the ball and the
//!   first of wall and pipe on each ray from the centre, a slice at distance `s` weighing
//!   `s (1 - k s)`, `k` the curve's curvature toward the ray.
//! - The hollow, sharp: `100000 - 2 pi^2 14 5^2` less `20 - sqrt(5^2 - (rho - 14)^2)` over the
//!   hole's section, `rho` the distance from the ring's axis. Rounded: the volume the issue gives,
//!   which the seam clear of the round has always built.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Findings, Scope};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::{Definition, Surface};

use crate::sc_b11::{
    at, cut, cylinder, face_at, fillet, mm, rel, solid_shells, union, vol, with_cx,
};

/// `f` on the default document under `proofs`.
pub(crate) fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The one closed solid `body` holds `want`, with nothing found by the full check and nothing left
/// undecided.
pub(crate) fn holds(body: &Brep, want: f64, tag: &str) {
    let report = stands(body, want, 2e-9, tag);
    assert!(report.is_clean(), "{tag}: {report:?}");
    assert_eq!(solid_shells(body), 1, "{tag}");
}

/// The solid `body` holds `want` within the part `within` of it, with nothing found by the
/// full check, whose report is returned: it may leave something undecided.
pub(crate) fn stands(body: &Brep, want: f64, within: f64, tag: &str) -> Findings {
    let got = vol(body);
    assert!(rel(got, want) < within, "{tag}: {got}, {want}");
    let report = under(Proofs::Prove, |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap()
    });
    assert!(report.list.is_empty(), "{tag}: {report:?}");
    assert_eq!(report.class, Class::Solid, "{tag}");
    report
}

/// `body` with the faces `walls` moved by `d`.
pub(crate) fn moved(body: &Brep, walls: &[FaceId], d: f64, proofs: Proofs, tag: &str) -> Brep {
    let asks: Vec<_> = walls.iter().map(|&f| (f, mm(d))).collect();
    under(proofs, |cx| offset_faces(body, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
        .body
}

/// `body` moved along and moved along again, its ids kept.
pub(crate) fn moved_twice(body: &Brep) -> Brep {
    let doc = Document::default();
    let mut placed = body.clone();
    for by in [Vec3::new(0.1, 0.7, -13.3), Vec3::new(11.1, 5.3, 0.9)] {
        let mut draft = placed.edit();
        draft.transform(&Affine::translation(by), &doc).unwrap();
        placed = draft.finish(&doc).unwrap().0;
    }
    placed
}

/// The rounds of `body` stored as such.
pub(crate) fn rounds(body: &Brep) -> Vec<FaceId> {
    body.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Procedural(p)
                if matches!(p.definition(), Definition::Blend(_)))
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The upright frame at `z` whose x axis stands `deg` degrees from +x.
fn turned(z: f64, deg: f64) -> Frame {
    let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap()
}

/// The post with its pipe, its seam at `seam` degrees, the foot rounded `foot` (sharp at zero).
fn post(seam: f64, foot: f64) -> Brep {
    let wall = with_cx(|cx| {
        scx_make::cylinder(&turned(0.0, seam), mm(16.0), mm(36.0), cx)
            .unwrap()
            .body
    });
    let body = union(
        &wall,
        &cylinder([0.0, 0.0, 18.0], [1.0, 0.0, 0.0], 6.0, 32.0),
    );
    if foot > 0.0 {
        fillet(&body, &[[220.0_f64.sqrt(), 6.0, 18.0]], foot)
    } else {
        body
    }
}

/// The seam of the wall the foot stands on, turned about z, is in `made` where it is in `body`: at the
/// azimuth `seam`, or across from it where making `body` put it there.
fn stands_still(body: &Brep, made: &Brep, seam: f64, tag: &str) {
    // how far off `seam` a point stands about z, in degrees
    let off = |p: Point3| {
        let d = scx_num::fmath::atan2(p.y, p.x).to_degrees() - seam;
        (d - 360.0 * (d / 360.0).round()).abs()
    };
    let of = |b: &Brep| {
        let wall = |f: FaceId| match b.face(f).unwrap().surface() {
            Surface::Cylinder(c) => c.frame().z().as_vec().z.abs() > 0.5 && c.radius().mm() > 5.0,
            Surface::Torus(_) => true,
            _ => false,
        };
        let mut all = Vec::new();
        for e in b.edges() {
            let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            let (&[f, g], EdgeShape::Curve { curve, interval }) = (&faces[..], e.shape()) else {
                continue;
            };
            let [p, q] = [0.1, 0.9].map(|t| curve.point(interval.evaluate(t)));
            // (a ring's other seam is level)
            if f == g && wall(f) && (p.z - q.z).abs() > 1e-3 {
                all.extend([off(p), off(q)]);
            }
        }
        all
    };
    let (was, now) = (of(body), of(made));
    let far = |all: &[f64]| all.iter().fold(0.0, |m: f64, d| m.max(*d));
    assert!(!was.is_empty() && !now.is_empty(), "{tag}: no seam");
    assert!(
        (far(&was) - far(&now)).abs() < 1e-9,
        "{tag}: {was:?} {now:?}"
    );
}

/// A point on the pipe's wall.
const PIPE: [f64; 3] = [28.0, 6.0, 18.0];

/// The post, sharp and rounded 2, and both with the pipe's wall out by 0.5.
const SHARP: [f64; 2] = [30_794.869_230, 31_121.400_696];
const ROUNDED: [f64; 2] = [30_816.426_252, 31_143.980_600];

/// The azimuth where a circle that reaches `y` to the side at the radius `r` touches the seam.
fn touch(y: f64, r: f64) -> f64 {
    scx_num::fmath::atan2(y, (r * r - y * y).sqrt()).to_degrees()
}

/// The seams that run through the foot, touch it, stand at its side and are clear of it.
fn post_seams() -> [f64; 12] {
    [
        0.0,
        7.0,
        20.0,
        -20.0,
        // the pipe's edge touches it before the move, crosses it only after, touches it after
        touch(6.0, 16.0),
        23.0,
        touch(6.5, 16.0),
        // only the round reaches it, its rail touches it
        24.5,
        touch(8.0, 18.0),
        -touch(8.0, 18.0),
        27.0,
        90.0,
    ]
}

/// The post is one solid with its seam anywhere.
#[test]
fn a_pipe_is_moved_with_its_foot_over_the_post_s_seam() {
    for seam in post_seams() {
        let body = post(seam, 2.0);
        assert!(rel(vol(&body), ROUNDED[0]) < 1e-9, "{seam}");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let tag = format!("seam {seam}, {proofs:?}");
            let made = moved(&body, &[face_at(&body, PIPE)], 0.5, proofs, &tag);
            holds(&made, ROUNDED[1], &tag);
            stands_still(&body, &made, seam, &tag);
        }
    }
}

/// The seam as near the foot as the resolution, and half as near: beside the pipe's edge and beside the
/// round's rail, on either side of each.
#[test]
fn a_pipe_is_moved_with_the_post_s_seam_a_resolution_from_its_foot() {
    for at in [touch(6.0, 16.0), touch(8.0, 18.0)] {
        for off in [-1e-5, -5e-6, 5e-6, 1e-5] {
            let seam = at + f64::to_degrees(off / 16.0);
            let body = post(seam, 2.0);
            let tag = format!("{at} and {off}");
            let made = moved(&body, &[face_at(&body, PIPE)], 0.5, Proofs::Sample, &tag);
            holds(&made, ROUNDED[1], &tag);
            stands_still(&body, &made, seam, &tag);
        }
    }
}

/// The round comes off over the seam: the sharp post, which then moves as it does.
#[test]
fn the_foot_comes_off_over_the_post_s_seam() {
    for seam in post_seams() {
        let body = post(seam, 2.0);
        let tag = format!("seam {seam}");
        let gone = under(Proofs::Prove, |cx| {
            scx_local::delete_faces(&body, &rounds(&body), cx)
        })
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
        .body;
        holds(&gone, SHARP[0], &tag);
        stands_still(&body, &gone, seam, &tag);
        let made = moved(&gone, &[face_at(&gone, PIPE)], 0.5, Proofs::Prove, &tag);
        holds(&made, SHARP[1], &tag);
        stands_still(&body, &made, seam, &tag);
    }
}

/// The round asked with the pipe's wall is one of 2.5.
#[test]
fn a_foot_asked_with_the_pipe_grows_over_the_seam() {
    for seam in [0.0, 20.0, 90.0] {
        let body = post(seam, 2.0);
        let mut walls = rounds(&body);
        walls.push(face_at(&body, PIPE));
        let tag = format!("seam {seam}");
        let made = moved(&body, &walls, 0.5, Proofs::Prove, &tag);
        holds(&made, 31_156.637_614, &tag);
    }
}

/// The block with its hollow and hole, the hollow's seam at `seam` degrees, their edge rounded
/// `foot` (sharp at zero).
fn hollow(seam: f64, foot: f64) -> Brep {
    let block = with_cx(|cx| {
        scx_make::block(
            &at([-25.0, -25.0, -20.0]),
            [mm(50.0), mm(50.0), mm(40.0)],
            cx,
        )
        .unwrap()
        .body
    });
    let ring = with_cx(|cx| {
        scx_make::torus(&turned(0.0, seam), mm(14.0), mm(5.0), cx)
            .unwrap()
            .body
    });
    let body = with_cx(|cx| {
        boolean(&block, &ring, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let body = cut(
        &body,
        &cylinder([14.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.5, 30.0),
    );
    if foot > 0.0 {
        let out = scx_num::fmath::hypot(14.0, 3.5) - 14.0;
        fillet(&body, &[[14.0, 3.5, (25.0 - out * out).sqrt()]], foot)
    } else {
        body
    }
}

/// How far the hole's wall moves in, and a point on it.
const IN: f64 = 0.541_266;
const HOLE: [f64; 3] = [14.0, 3.5, 12.0];

/// A hollow ring's hole moved in at the seams `at`, sharp and rounded.
fn holed(at: &[f64], proofs: &[Proofs]) {
    for &seam in at {
        for (foot, want) in [
            (0.0, [92_501.393_197, 92_672.444_936]),
            (1.0, [92_499.063_356, 92_670.294_666]),
        ] {
            let body = hollow(seam, foot);
            assert!(rel(vol(&body), want[0]) < 1e-9, "{seam}, {foot}");
            for &p in proofs {
                let tag = format!("seam {seam}, foot {foot}, {p:?}");
                let made = moved(&body, &[face_at(&body, HOLE)], IN, p, &tag);
                holds(&made, want[1], &tag);
                stands_still(&body, &made, seam, &tag);
            }
        }
    }
}

/// Through the edge, at its side and clear of it.
#[test]
fn a_hole_into_a_hollow_ring_is_moved_with_its_edge_over_the_ring_s_seam() {
    holed(&[0.0, 16.0, 90.0], &[Proofs::Prove, Proofs::Sample]);
}

/// Where the hole's edge leaves the seam as the hole draws in, and where it touches the seam,
/// before the move and after it.
#[test]
fn a_hole_that_leaves_the_ring_s_seam_is_moved() {
    holed(
        &[touch(3.5, 14.0), 13.0, touch(3.5 - IN, 14.0)],
        &[Proofs::Prove],
    );
}

/// Where only the round reaches the seam, and where its rail touches it.
#[test]
fn a_hole_whose_round_alone_reaches_the_ring_s_seam_is_moved() {
    holed(
        &[-touch(4.5, 14.0), touch(4.5 - IN, 14.0)],
        &[Proofs::Prove],
    );
}
