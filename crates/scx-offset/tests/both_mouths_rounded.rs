// Written for solidcorex. Apache-2.0.
//! A wall moved, or the part hollowed, beside two rounds that lie between the same two faces, each
//! going all the way round: both mouths of a cross hole, both edges of a ring (issue 2828). Nothing
//! else stands beside either round, so which edge a round left is told by the seam that ended at it.
//!
//! - **The bar**: radius 14 along x, 60 long, less a hole of radius 5 along z right through it; the
//!   upper mouth rounded 2, the lower one 2, 1.7 or 1.5.
//! - **The ring**: 16 and 8 about z, what of it lies in a ball of radius 19 about its centre; both
//!   edges rounded 1.65 or 0.3.
//! - **The cut ring**: 18 and 7 about z, what of it lies under a plane 3 above its centre that leans
//!   12 or 5 degrees; both edges rounded 1.8. The flat and the ring's wall are the only other faces.
//!
//! **Volumes.** The bar's by quadrature, without the kernel: `14^2 pi 60` less the chords of the bar
//! over the hole's section, less at each mouth what its round takes off, which is what lies between
//! the ball and the first of hole and bar on each ray from the ball's centre, in the plane square to
//! the centre's path; a slice at the distance `s` weighs `s (1 - k s)`, `k` the path's curvature toward
//! the ray. A shell is the solid less the one inside it, or the one outside it less the solid. Those of
//! the rings by building them at the new size and rounding them there.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_surface::Surface;

use crate::foot_over_a_seam::{moved, stands, under};
use crate::sc_b11::{face_at, fillet, mm, vol, with_cx};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// How far a volume may be off, as a part of it: the stored rounds' own fits.
const FIT: f64 = 2e-8;

/// The bar with its cross hole, the seam of each turned by so many degrees about its axis.
fn drilled(seams: [f64; 2]) -> Brep {
    let [(bs, bc), (hs, hc)] = seams.map(|d| scx_num::fmath::sin_cos(d.to_radians()));
    with_cx(|cx| {
        let along = Frame::new(
            Point3::new(-30.0, 0.0, 0.0),
            Vec3::X,
            Vec3::new(0.0, bc, bs),
        );
        let up = Frame::new(
            Point3::new(0.0, 0.0, -20.0),
            Vec3::Z,
            Vec3::new(hc, hs, 0.0),
        );
        let bar = scx_make::cylinder(&along.unwrap(), mm(14.0), mm(60.0), cx).unwrap();
        let hole = scx_make::cylinder(&up.unwrap(), mm(5.0), mm(40.0), cx).unwrap();
        boolean(&bar.body, &hole.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// A point of the mouth above (`side` 1) or below (-1), clear of both seams used here.
fn mouth(side: f64) -> [f64; 3] {
    let y = 5.0 * scx_num::fmath::sin(0.7);
    let x = 5.0 * scx_num::fmath::cos(0.7);
    [x, y, side * (196.0 - y * y).sqrt()]
}

/// The bar with its upper mouth rounded `above` and its lower one `below`, the upper first.
fn part(seams: [f64; 2], above: f64, below: f64) -> Brep {
    let one = fillet(&drilled(seams), &[mouth(1.0)], above);
    fillet(&one, &[mouth(-1.0)], below)
}

/// A point of the hole's wall, and one of the bar's.
const WALLS: [[f64; 3]; 2] = [[5.0, 0.0, 0.0], [20.0, 14.0, 0.0]];

fn shelled(body: &Brep, by: f64, proofs: Proofs, tag: &str) -> Brep {
    under(proofs, |cx| shell(body, &[], mm(by), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
        .body
}

#[test]
fn a_bar_is_shelled_with_both_mouths_rounded() {
    for (below, by, want) in [
        (2.0, -1.5, 9_896.057_557),
        (2.0, 1.0, 7_449.443_152),
        (1.7, -1.5, 9_910.479_158),
    ] {
        let body = part([0.0, 0.0], 2.0, below);
        // (proved shells are slow: one is enough)
        let proved = by > 0.0;
        for proofs in BOTH.into_iter().skip(usize::from(!proved)) {
            let tag = format!("{below} by {by} {proofs:?}");
            let made = shelled(&body, by, proofs, &tag);
            stands(&made, want, FIT, &tag);
            assert_eq!(made.faces().count(), 12, "{tag}");
        }
    }
}

#[test]
fn a_wall_moves_and_each_mouth_keeps_its_round() {
    let [hole, bar] = WALLS;
    for (below, wall, by, want) in [
        (2.0, hole, -0.5, 34_199.691_008),
        (2.0, hole, 0.5, 35_086.855_266),
        (1.5, hole, -0.5, 34_233.002_387),
        (2.0, bar, -0.5, 32_148.101_330),
        (1.5, bar, 0.5, 37_301.541_818),
    ] {
        let body = part([0.0, 0.0], 2.0, below);
        for proofs in BOTH {
            let tag = format!("{below} {wall:?} by {by} {proofs:?}");
            let made = moved(&body, &[face_at(&body, wall)], by, proofs, &tag);
            stands(&made, want, FIT, &tag);
            // the larger round is still the upper one: its rail reaches farther along the hole
            assert_eq!(
                rail_depths(&made).map(|d| d[0] > d[1] + 0.1),
                Some(below < 2.0),
                "{tag}"
            );
        }
    }
}

/// How far from the bar's top, and from its bottom, the hole's wall begins.
fn rail_depths(b: &Brep) -> Option<[f64; 2]> {
    let hole = b.faces().find(
        |f| matches!(f.surface(), Surface::Cylinder(c) if c.frame().z().as_vec().z.abs() > 0.5),
    )?;
    let z = |e: EdgeId| Some(b.vertex(b.edge(e)?.ends()[0])?.point().z);
    let all: Vec<f64> = hole.uses().filter_map(|u| z(u.edge().id())).collect();
    let most = all.iter().copied().fold(f64::MIN, f64::max);
    let least = all.iter().copied().fold(f64::MAX, f64::min);
    Some([20.0 - most, 20.0 + least])
}

/// Wherever the seams are, the answer is the same: beside a mouth, through it, at the default places of a
/// cylinder and a hole, and where the mouth shrinks clear of the bar's seam. (Where both seams end at one
/// point of a mouth, bar 90 and hole 0, even one round alone is not taken off.)
#[test]
fn the_seams_may_stand_anywhere() {
    for seams in [
        [90.0, 30.0],
        [90.0, 90.0],
        [35.128, 35.128],
        [35.128, 70.244],
        [-90.0, 217.0],
        [70.0, 180.0],
    ] {
        let body = part(seams, 2.0, 1.5);
        let tag = format!("{seams:?}");
        let made = moved(
            &body,
            &[face_at(&body, WALLS[0])],
            -0.5,
            Proofs::Sample,
            &tag,
        );
        stands(&made, 34_233.002_387, FIT, &tag);
    }
}

/// The ring in its ball, both edges rounded `r`, sharp at zero.
fn ring(tube: f64, ball: f64, r: f64) -> Brep {
    let body = with_cx(|cx| {
        let torus = scx_make::torus(&Frame::WORLD, mm(16.0), mm(tube), cx).unwrap();
        let ball = scx_make::sphere(&Frame::WORLD, mm(ball), cx).unwrap();
        boolean(&torus.body, &ball.body, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    });
    // where the circle of the tube meets the ball's: `rho^2 + z^2 = R^2`, `(rho - 16)^2 + z^2 = t^2`
    let rho = (ball * ball - tube * tube + 256.0) / 32.0;
    let z = (ball * ball - rho * rho).sqrt();
    let at = |z: f64| [rho * 0.6, rho * 0.8, z];
    fillet(&body, &[at(z), at(-z)], r)
}

#[test]
fn both_edges_of_a_ring_in_a_ball_keep_their_rounds() {
    for r in [0.3, 1.65] {
        let body = ring(8.0, 19.0, r);
        let of = |ball: bool| -> Vec<FaceId> {
            body.faces()
                .filter(|f| match f.surface() {
                    Surface::Sphere(_) => ball,
                    Surface::Torus(t) => !ball && t.minor() == mm(8.0),
                    _ => false,
                })
                .map(scx_brep::Face::id)
                .collect()
        };
        for (ball, by) in [(true, 0.5), (true, -0.5), (false, 0.5), (false, -0.5)] {
            let (t, b) = if ball { (0.0, by) } else { (by, 0.0) };
            let want = vol(&ring(8.0 + t, 19.0 + b, r));
            for proofs in BOTH {
                let tag = format!("{r} ball {ball} by {by} {proofs:?}");
                let made = moved(&body, &of(ball), by, proofs, &tag);
                stands(&made, want, 1e-9, &tag);
            }
        }
    }
}

/// The ring of tube `tube` cut by its leaning plane, moved out by `up`, both edges rounded `r`; the outer
/// edge first or the inner one.
fn cut_ring(tube: f64, up: f64, lean: f64, r: f64, outer_first: bool) -> Brep {
    let (sin, cos) = scx_num::fmath::sin_cos(lean.to_radians());
    let (n, x) = (Vec3::new(sin, 0.0, cos), Vec3::new(cos, 0.0, -sin));
    let body = with_cx(|cx| {
        let ring = scx_make::torus(&Frame::WORLD, mm(18.0), mm(tube), cx).unwrap();
        let at = Point3::new(0.0, 0.0, 3.0) + n * up - x * 100.0 - Vec3::Y * 100.0;
        let over = Frame::new(at, n, x).unwrap();
        let over = scx_make::block(&over, [mm(200.0), mm(200.0), mm(50.0)], cx).unwrap();
        boolean(&ring.body, &over.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    // straight out along y the plane is as high as on the axis
    let z = 3.0 + up / cos;
    let reach = (tube * tube - z * z).sqrt();
    let [first, then] = if outer_first {
        [18.0 + reach, 18.0 - reach]
    } else {
        [18.0 - reach, 18.0 + reach]
    };
    let one = fillet(&body, &[[0.0, first, z]], r);
    fillet(&one, &[[0.0, then, z]], r)
}

#[test]
fn a_ring_cut_by_a_leaning_plane_is_shelled() {
    for (lean, by, outer_first) in [(12.0, 1.0, true), (5.0, -1.0, false)] {
        let body = cut_ring(7.0, 0.0, lean, 1.8, outer_first);
        let other = vol(&cut_ring(7.0 + by, by, lean, 1.8 + by, true));
        let want = (other - vol(&body)).abs();
        let tag = format!("{lean} by {by}, outer first {outer_first}");
        let made = shelled(&body, by, Proofs::Sample, &tag);
        // four stored rounds of a thin wall: their fits weigh more in it
        stands(&made, want, 2e-7, &tag);
        assert_eq!(made.faces().count(), 8, "{tag}");
    }
}

/// A stop, or a budget that ends too soon, comes out as itself and never as another refusal.
#[test]
fn a_stop_and_a_short_budget_come_out_as_themselves() {
    let body = ring(8.0, 19.0, 0.3);
    let ball: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(|f| (f.id(), mm(0.5)))
        .collect();
    let run = |limit: Option<u64>, stopped: bool| {
        let doc = Document::default();
        let mut settings = Settings::new().with_proofs(Proofs::Sample);
        if let Some(limit) = limit {
            settings = settings.with_budget(limit);
        }
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        offset_faces(&body, &ball, Join::Extend, &mut cx).map_err(|e| e.kind())
    };
    assert_eq!(run(None, true).unwrap_err(), ErrorKind::Cancelled);
    let mut limit = 1;
    loop {
        match run(Some(limit), false) {
            Err(kind) => assert_eq!(kind, ErrorKind::Exhausted, "at {limit}"),
            Ok(_) => break,
        }
        limit += 1 + limit / 7;
        assert!(limit < 1 << 40, "never enough");
    }
}
