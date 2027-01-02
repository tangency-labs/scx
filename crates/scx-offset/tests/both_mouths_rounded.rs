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
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_local::{LocalCause, LocalError, ReplaceUnsupported};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, shell};
use scx_surface::Surface;

use crate::foot_over_a_seam::{moved, stands, under};
use crate::sc_b11::{face_at, fillet, mm, vol, with_cx};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// How far a volume may be off, as a part of it: the stored rounds' own fits.
const FIT: f64 = 2e-8;

/// The bar with its cross hole, the seam of each turned by so many degrees about its axis.
fn drilled(seams: [f64; 2]) -> Brep {
    leaning(seams, 0.0, 60.0)
}

/// The same with the hole's axis leaning by `lean` degrees to +x and the bar `long`.
fn leaning(seams: [f64; 2], lean: f64, long: f64) -> Brep {
    let [(bs, bc), (hs, hc), (ls, lc)] =
        [seams[0], seams[1], lean].map(|d| scx_num::fmath::sin_cos(d.to_radians()));
    let axis = Vec3::new(ls, 0.0, lc);
    with_cx(|cx| {
        let along = Frame::new(
            Point3::new(-0.5 * long, 0.0, 0.0),
            Vec3::X,
            Vec3::new(0.0, bc, bs),
        );
        let up = Frame::new(
            Point3::ORIGIN - axis * 30.0,
            axis,
            Vec3::new(hc * lc, hs, -hc * ls),
        );
        let bar = scx_make::cylinder(&along.unwrap(), mm(14.0), mm(long), cx).unwrap();
        let hole = scx_make::cylinder(&up.unwrap(), mm(5.0), mm(60.0), cx).unwrap();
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

/// How far from the bar's top, and from its bottom, the hole's wall begins where it reaches farthest, read at
/// 65 points of each edge: a vertex may stand anywhere on a rail.
fn rail_depths(b: &Brep) -> Option<[f64; 2]> {
    let hole = b.faces().find(
        |f| matches!(f.surface(), Surface::Cylinder(c) if c.frame().z().as_vec().z.abs() > 0.5),
    )?;
    let mut all: Vec<f64> = Vec::new();
    for u in hole.uses() {
        if let EdgeShape::Curve { curve, interval } = b.edge(u.edge().id())?.shape() {
            all.extend((0..=64).map(|k| curve.point(interval.evaluate(f64::from(k) / 64.0)).z));
        }
    }
    let most = all.iter().copied().fold(f64::MIN, f64::max);
    let least = all.iter().copied().fold(f64::MAX, f64::min);
    Some([20.0 - most, 20.0 + least])
}

/// Wherever the seams are, the answer is the same: beside a mouth, through it, at the default places of a
/// cylinder and a hole, where the mouth shrinks clear of the bar's seam, and where the seams of bar and hole
/// end at one point of the sharp mouth, above or below, on either side of the hole.
#[test]
fn the_seams_may_stand_anywhere() {
    for seams in [
        [90.0, 30.0],
        [90.0, 90.0],
        [35.128, 35.128],
        [35.128, 70.244],
        [-90.0, 217.0],
        [70.0, 180.0],
        [90.0, 0.0],
        [90.0, 180.0],
        [-90.0, 180.0],
    ] {
        // the larger round above, then below: the volume is one, so the rails tell them apart
        for (above, below) in [(2.0, 1.5), (1.5, 2.0)] {
            let body = part(seams, above, below);
            let tag = format!("{seams:?} {above} {below}");
            let walls = [face_at(&body, WALLS[0])];
            let made = moved(&body, &walls, -0.5, Proofs::Sample, &tag);
            stands(&made, 34_233.002_387, FIT, &tag);
            let [top, bottom] = rail_depths(&made).unwrap();
            assert!(
                (top - bottom) * (above - below) > 0.05,
                "{tag}: {top} {bottom}"
            );
        }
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
/// edge first or the inner one. The ring's own seams are turned by `seam` degrees about z.
fn cut_ring(tube: f64, up: f64, (lean, seam): (f64, f64), r: [f64; 2], outer_first: bool) -> Brep {
    let (sin, cos) = scx_num::fmath::sin_cos(lean.to_radians());
    let (n, x) = (Vec3::new(sin, 0.0, cos), Vec3::new(cos, 0.0, -sin));
    let (along, across) = scx_num::fmath::sin_cos(seam.to_radians());
    let turned = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(across, along, 0.0)).unwrap();
    let body = with_cx(|cx| {
        let ring = scx_make::torus(&turned, mm(18.0), mm(tube), cx).unwrap();
        let at = Point3::new(0.0, 0.0, 3.0) + n * up - x * 100.0 - Vec3::Y * 100.0;
        let over = Frame::new(at, n, x).unwrap();
        let over = scx_make::block(&over, [mm(200.0), mm(200.0), mm(50.0)], cx).unwrap();
        boolean(&ring.body, &over.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    // where the plane meets the tube's circle 65 degrees round from x, beside every seam used here
    let (y, x) = scx_num::fmath::sin_cos(65.0_f64.to_radians());
    let at = |side: f64| {
        let mut p = [18.0, 0.0];
        for _ in 0..80 {
            p[1] = 3.0 + (up - p[0] * x * sin) / cos;
            p[0] = 18.0 + side * (tube * tube - p[1] * p[1]).sqrt();
        }
        [p[0] * x, p[0] * y, p[1]]
    };
    let mut picks = vec![(at(1.0), r[0]), (at(-1.0), r[1])];
    if !outer_first {
        picks.reverse();
    }
    picks.retain(|(_, r)| *r > 0.0);
    picks
        .into_iter()
        .fold(body, |body, (p, r)| fillet(&body, &[p], r))
}

/// How far along y each closed line of edges round a flat reaches, by points of its edges.
fn flat_ends(b: &Brep) -> Vec<f64> {
    let flats = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)));
    let reach = |l: scx_brep::Loop<'_>| {
        l.uses()
            .filter_map(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => {
                    let at = |i: i32| curve.point(interval.evaluate(f64::from(i) / 400.0)).y;
                    Some((0..=400).map(at).fold(f64::MIN, f64::max))
                }
                EdgeShape::Collapsed => None,
            })
            .fold(f64::MIN, f64::max)
    };
    flats
        .flat_map(|f| f.loops().map(reach).collect::<Vec<_>>())
        .collect()
}

/// Its shell by `by`, and what that holds: the ring less the one inside it, or the one outside it less
/// the ring.
fn cut_ring_shelled(at: (f64, f64), by: f64, r: [f64; 2], outer_first: bool, proofs: Proofs) {
    let body = cut_ring(7.0, 0.0, at, r, outer_first);
    let grown = r.map(|r| if r > 0.0 { r + by } else { 0.0 });
    let other = cut_ring(7.0 + by, by, at, grown, true);
    let want = (vol(&other) - vol(&body)).abs();
    let tag = format!("{at:?} {r:?} by {by}, outer first {outer_first} {proofs:?}");
    let made = shelled(&body, by, proofs, &tag);
    // each round of the other skin is on its own edge: the flats end where they should
    let (ends, all) = (flat_ends(&other), flat_ends(&made));
    for y in ends {
        assert!(
            all.iter().any(|a| (a - y).abs() < 1e-3),
            "{tag}: {y} {all:?}"
        );
    }
    // stored rounds of a thin wall: their fits weigh more in it
    stands(&made, want, 2e-7, &tag);
}

#[test]
fn a_ring_cut_by_a_leaning_plane_is_shelled() {
    for (lean, by, outer_first) in [(12.0, 1.0, true), (5.0, -1.0, false)] {
        cut_ring_shelled((lean, 0.0), by, [1.8; 2], outer_first, Proofs::Sample);
    }
}

/// The section of flat and wall comes cut where a seam of the ring crosses it: its pieces are one loop.
#[test]
fn a_cut_rings_seams_may_cross_its_edges() {
    for (seam, by, r) in [
        (90.0, 1.0, [1.0, 1.8]),
        (37.0, -1.0, [1.8, 0.0]),
        (0.0, -1.0, [0.0, 1.8]),
        (0.0, -1.0, [1.8, 0.0]),
    ] {
        cut_ring_shelled((12.0, seam), by, r, true, Proofs::Sample);
    }
    cut_ring_shelled((12.0, 90.0), 1.0, [1.8; 2], true, Proofs::Prove);
}

/// Moved up by half a millimetre the plane clears the ring's low side: the two circles it cut became
/// one loop, which is neither edge's.
#[test]
fn a_plane_that_leaves_the_ring_on_one_side_is_refused() {
    let rounds = [[1.8, 1.8], [0.0, 0.0], [0.0, 0.5], [0.5, 0.0]];
    for (seam, r) in [0.0, 37.0, 90.0]
        .into_iter()
        .flat_map(|s| rounds.map(|r| (s, r)))
    {
        let body = cut_ring(7.0, 0.0, (12.0, seam), r, true);
        let flat = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
        let top = body.faces().find(flat).unwrap().id();
        for proofs in BOTH {
            let e = under(proofs, |cx| {
                offset_faces(&body, &[(top, mm(0.5))], Join::Extend, cx)
            })
            .unwrap_err();
            assert_eq!(
                e.kind(),
                ErrorKind::Unsupported,
                "{seam} {r:?} {proofs:?}: {e:?}"
            );
            // by its name, where the loop is of two sharp edges: one in pieces or both whole
            if r == [0.0; 2] {
                let OffsetError::Local(LocalError::Unsupported(LocalCause::Replace(why))) = &e
                else {
                    panic!("{seam} {proofs:?}: {e:?}");
                };
                let named = matches!(why, ReplaceUnsupported::ClosedTraced { .. });
                assert!(named, "{seam} {proofs:?}: {why:?}");
            }
        }
    }
}

/// A mouth alone rounded, the seams of bar and hole ending at one point of its edge: the round comes off
/// and goes back, and the hole's wall keeps its seam whole.
#[test]
fn one_mouth_is_taken_off_where_two_seams_end_at_one_point() {
    for (hole, by) in [(0.0, -0.5), (180.0, 0.5)] {
        let body = fillet(&drilled([90.0, hole]), &[mouth(1.0)], 2.0);
        // what the same part holds with its seams apart
        let clear = fillet(&drilled([30.0, 75.0]), &[mouth(1.0)], 2.0);
        for proofs in BOTH {
            let tag = format!("hole {hole} by {by} {proofs:?}");
            let [made, want] = [&body, &clear].map(|b| {
                let walls = [face_at(b, WALLS[0])];
                moved(b, &walls, by, proofs, &tag)
            });
            stands(&made, vol(&want), FIT, &tag);
            assert_eq!(made.faces().count(), want.faces().count(), "{tag}");
        }
    }
}

/// Both mouths at one radius, the seams of bar and hole ending at one point of the upper one or both cutting
/// it apart: each of its two pieces has the bar's ends on the other side, and both get the round back.
#[test]
fn both_mouths_alike_keep_their_rounds_where_two_seams_end() {
    for seams in [[90.0, 0.0], [-90.0, 180.0], [90.0, 30.0]] {
        let body = part(seams, 2.0, 2.0);
        for (by, want) in [(-0.5, 34_199.691_008), (0.5, 35_086.855_266)] {
            let tag = format!("{seams:?} by {by}");
            let walls = [face_at(&body, WALLS[0])];
            let made = moved(&body, &walls, by, Proofs::Sample, &tag);
            stands(&made, want, FIT, &tag);
        }
    }
}

/// The hole leaning by 30 degrees, its upper mouth alone rounded, the bar's seam through that mouth: the
/// same volume as with the seam clear of it.
#[test]
fn a_leaning_mouth_keeps_its_round_where_the_seam_cuts_it() {
    let y = 5.0 * scx_num::fmath::sin(0.7);
    let z = (196.0 - y * y).sqrt();
    let (sin, cos) = scx_num::fmath::sin_cos(30_f64.to_radians());
    let at = [z * sin / cos + 5.0 * scx_num::fmath::cos(0.7) / cos, y, z];
    let [cut, clear] = [[90.0, 0.0], [0.0, 75.0]].map(|seams| {
        let body = fillet(&leaning(seams, 30.0, 80.0), &[at], 2.0);
        let wall = face_at(&body, [5.0 * cos, 0.0, -5.0 * sin]);
        moved(&body, &[wall], -0.5, Proofs::Sample, "leaning")
    });
    stands(&cut, vol(&clear), FIT, "leaning");
    assert_eq!(cut.faces().count(), clear.faces().count());
}

/// A block 50 by 50 by 40 with a ball of radius 13 hollowed out about its middle, its seam turned by so many
/// degrees about z, and a square duct 9 by 9 from there to the top, the four edges between the two rounded 1.
fn ball_and_duct(seam: f64) -> Brep {
    let cuboid = |half: [f64; 2], z: [f64; 2], cx: &mut Cx<'_>| {
        let at = Point3::new(-half[0], -half[1], z[0]);
        let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let size = [2.0 * half[0], 2.0 * half[1], z[1] - z[0]].map(mm);
        scx_make::block(&frame, size, cx).unwrap().body
    };
    let (sin, cos) = scx_num::fmath::sin_cos(seam.to_radians());
    let turned = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(cos, sin, 0.0)).unwrap();
    let body = with_cx(|cx| {
        let block = cuboid([25.0; 2], [-20.0, 20.0], cx);
        let ball = scx_make::sphere(&turned, mm(13.0), cx).unwrap();
        let duct = cuboid([4.5; 2], [2.0, 32.0], cx);
        let hollow = boolean(&block, &ball.body, BooleanOp::Subtract, cx).unwrap();
        boolean(&hollow.body, &duct, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    // beside the edges' middles, clear of every seam used here
    let (w, y): (f64, f64) = (4.5, 1.3);
    let z = (169.0 - w * w - y * y).sqrt();
    let picks = [[w, y, z], [-y, w, z], [-w, -y, z], [y, -w, z]];
    fillet(&body, &picks, 1.0)
}

/// What its shells hold: the solid less the one inside it, or the one outside it less the solid. Each by
/// quadrature, without the kernel: the block less the ball and the duct's part past it, less four times
/// what a round takes off one wall, the integral of `2 s asin(x / s)` over the piece of the plane through
/// the x axis between the rolling ball's circle, the wall and the cavity, `s` the distance from that axis
/// (the mitres lie in the planes `y = x` and `y = -x`).
const DUCT: [(f64, f64); 4] = [
    (-0.5, 7_515.542_002),
    (-0.9, 13_376.854_407),
    (-1.5, 21_921.361_860),
    (1.0, 15_677.538_398),
];

/// Rounds wider than the wall beside a ball: moved in place two of them only touch where they end on it,
/// so they come off together. The ball's seam may cut a round's edge anywhere.
#[test]
fn rounds_wider_than_the_wall_beside_a_ball_are_shelled() {
    for seam in [0.0, 30.0, 137.0, -90.0] {
        let body = ball_and_duct(seam);
        for (by, want) in DUCT {
            for proofs in BOTH {
                let tag = format!("seam {seam} by {by} {proofs:?}");
                let made = shelled(&body, by, proofs, &tag);
                stands(&made, want, 1e-7, &tag);
            }
        }
    }
}

/// The same with every face a net.
#[test]
fn rounds_on_a_spline_copy_of_ball_and_duct_are_shelled() {
    for (seam, k) in [(0.0, 0), (30.0, 1)] {
        let body = scx_bodyq::nurbs_twin(&ball_and_duct(seam), &[])
            .unwrap()
            .body;
        let (by, want) = DUCT[k];
        let tag = format!("copy, seam {seam} by {by}");
        let made = shelled(&body, by, Proofs::Sample, &tag);
        stands(&made, want, 1e-7, &tag);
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
