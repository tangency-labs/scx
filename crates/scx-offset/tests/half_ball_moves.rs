// Written for solidcorex. Apache-2.0.
//! Half a ball moved, its other half left: the cut may run through the ball's poles (#4692).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Every curved face of `b` cut by the planes through `at` square to each of `normals`.
fn cut(b: &Brep, at: Point3, normals: &[[f64; 3]]) -> Brep {
    let mut b = b.clone();
    for n in normals {
        let n = Vec3::new(n[0], n[1], n[2]);
        let x = if n.x.abs() > 0.9 { Vec3::Y } else { Vec3::X };
        let plane = Surface::Plane(Plane::new(Frame::new(at, n, x).unwrap()));
        let faces: Vec<FaceId> = b
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        b = run(Proofs::Prove, |cx| {
            split_faces(&b, &faces, &[Tool::Surface(&plane)], cx)
        })
        .unwrap()
        .body;
    }
    b
}

/// `b` ([`cut`]) with the seam taken out of the pieces it parts, as a modeller joins them: only the
/// edges in the planes stay.
fn joined(b: &Brep, at: Point3, normals: &[[f64; 3]]) -> Brep {
    let doc = Document::default();
    let on = |p: Point3| {
        let flat = |n: &[f64; 3]| (p - at).dot(Vec3::new(n[0], n[1], n[2])).abs() < 1e-9;
        normals.iter().any(flat)
    };
    let cuts: BTreeSet<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [0.3, 0.6].map(|s| on(curve.point(interval.min() + s * interval.length())))
                    == [true; 2]
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let mut draft = b.edit();
    draft.heal(&cuts, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

fn ball() -> Brep {
    run(Proofs::Prove, |cx| {
        scx_make::sphere(&Frame::WORLD, mm(10.0), cx)
    })
    .unwrap()
    .body
}

fn placed(b: &Brep, by: &Affine) -> Brep {
    let doc = Document::default();
    let mut draft = b.edit();
    draft.transform(by, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The area of the face `f`.
fn area(b: &Brep, f: FaceId) -> f64 {
    scx_mass::face_area(
        b.face(f).unwrap(),
        scx_mass::RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The faces of `b` on a curved surface whose middle is on the side `-n` of the plane through
/// `at` square to `n`.
fn behind(b: &Brep, at: Point3, n: [f64; 3]) -> Vec<FaceId> {
    let n = Vec3::new(n[0], n[1], n[2]);
    curved(b)
        .into_iter()
        .filter(|&f| (middle(b, f) - at).dot(n) < 0.0)
        .collect()
}

fn curved(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// The centroid of the face `f`, which for a piece of a ball cut by planes lies on the piece's side
/// of each.
fn middle(b: &Brep, f: FaceId) -> Point3 {
    let seen = scx_mass::face_area_moment(
        b.face(f).unwrap(),
        Point3::ORIGIN,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    Point3::ORIGIN + seen.first / seen.area.value
}

const MOVES: [f64; 3] = [0.5, 2.0, -0.5];

fn ball_of(r: f64) -> f64 {
    4.0 / 3.0 * PI * r * r * r
}

/// `faces` of `b` moved by `d` under both proof modes.
fn moved(b: &Brep, faces: &[FaceId], d: f64) -> [Result<Brep, OffsetError>; 2] {
    let asks: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
    [Proofs::Prove, Proofs::Sample].map(|proofs| {
        run(proofs, |cx| offset_faces(b, &asks, Join::Extend, cx)).map(|done| done.body)
    })
}

/// `faces` of `b` moved by `d`: one solid of the volume `want`, clean in the full check, the faces
/// of it counted.
fn builds(b: &Brep, faces: &[FaceId], d: f64, want: f64, what: &str) -> usize {
    let [prove, sample] = moved(b, faces, d).map(|got| {
        let got = got.unwrap_or_else(|e| panic!("{what} by {d}: {e}"));
        let v = volume(&got);
        assert!(
            (v - want).abs() <= 1e-8 * want,
            "{what} by {d}: {v} for {want}"
        );
        let check = run(Proofs::Prove, |cx| {
            scx_check::check(&got, cx, Scope::Full).unwrap()
        });
        assert_eq!(check.class, Class::Solid, "{what} by {d}");
        assert!(
            check.list.is_empty() && check.carried.is_empty() && check.undecided.is_empty(),
            "{what} by {d}: {:?} {:?}",
            check.list,
            check.undecided
        );
        got.faces().count()
    });
    assert_eq!(prove, sample, "{what} by {d}");
    prove
}

/// A ball of 10 cut in half, the seam left in one half or taken out, each half in turn moved by 0.5, 2 and -0.5: two half balls,
/// `2/3 pi (10^3 + (10 + d)^3)`, wherever the cut runs: through both poles across the seam or
/// along it, or past them. At the origin, and turned and far out.
#[test]
fn half_a_ball_moves_wherever_its_poles_are() {
    let turn = Affine::rotation(Point3::new(3., -7., 11.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    let far = Affine::translation(Vec3::new(3000.0, -2000.0, 700.0));
    let pushed = |b: &Brep| placed(&placed(b, &turn), &far);
    for n in [
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 2.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 0.0, 0.1],
        [1.0, 0.0, 0.01],
    ] {
        let parted = cut(&ball(), Point3::ORIGIN, &[n]);
        let whole = joined(&parted, Point3::ORIGIN, &[n]);
        assert_eq!(whole.faces().count(), 2, "{n:?}");
        for b in [parted, whole] {
            let away = pushed(&b);
            let back = behind(&b, Point3::ORIGIN, n);
            let front = behind(&b, Point3::ORIGIN, n.map(|x| -x));
            assert_eq!(back.len() + front.len(), b.faces().count());
            for d in MOVES {
                let want = 0.5 * (ball_of(10.0) + ball_of(10.0 + d));
                for (half, faces) in [("back", &back), ("front", &front)] {
                    let what = format!("the {half} half of the cut {n:?}");
                    builds(&b, faces, d, want, &what);
                    builds(&away, faces, d, want, &format!("{what}, far out"));
                }
            }
        }
    }
}

/// The same halves of a ball that is a hole in a block: the faces look inwards, so a move out of
/// the material makes the hole smaller.
#[test]
fn half_a_hollow_ball_moves() {
    let at = Frame::new(Point3::new(-15., -15., -15.), Vec3::Z, Vec3::X).unwrap();
    let hollow = run(Proofs::Prove, |cx| {
        let solid = scx_make::block(&at, [mm(30.0); 3], cx).unwrap().body;
        boolean(&solid, &ball(), BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    for n in [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0]] {
        let b = cut(&hollow, Point3::ORIGIN, &[n]);
        let back = behind(&b, Point3::ORIGIN, n);
        for d in MOVES {
            let want = 27000.0 - 0.5 * (ball_of(10.0) + ball_of(10.0 - d));
            builds(&b, &back, d, want, &format!("a hollow half {n:?}"));
        }
    }
}

/// A ball's cuts by name: the planes' normals and the share of the ball each piece has.
type Pieces = (&'static str, Vec<[f64; 3]>, Vec<f64>);

/// A ball cut along two or three planes, each piece moved alone. A wall stands on every plane, and
/// all planes run through the centre, so a piece that is the share `t` of the ball adds
/// `t (ball(10 + d) - ball(10))`. The shares by hand: the angles between the cuts and the seam, and
/// half of them where a third plane lies across.
#[test]
fn a_piece_of_a_ball_cut_more_than_once_moves() {
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    // the cuts at 45 and 153.43 degrees and the seam at 0
    let low = scx_num::fmath::atan(0.5) / (2.0 * PI);
    let (eighth, wide) = (0.125, 0.375 - low);
    let cases: [Pieces; 5] = [
        ("through the poles", vec![x, y], vec![0.25; 4]),
        (
            "leaning, through the poles",
            vec![[1.0, 2.0, 0.0], [1.0, -1.0, 0.0]],
            vec![eighth, low, wide, 0.5 - wide, wide],
        ),
        (
            "one through the poles",
            vec![x, z],
            vec![0.125, 0.125, 0.125, 0.125, 0.25, 0.25],
        ),
        (
            "both across the seam where they cross",
            vec![[0.0, 1.0, 1.0], [0.0, 1.0, -1.0]],
            vec![0.25; 4],
        ),
        ("in eighths", vec![x, y, z], vec![0.125; 8]),
    ];
    for (name, planes, mut shares) in cases {
        let b = cut(&ball(), Point3::ORIGIN, &planes);
        let pieces = curved(&b);
        shares.sort_by(f64::total_cmp);
        let whole = 4.0 * PI * 100.0;
        let mut of: Vec<(f64, FaceId)> = pieces.iter().map(|&f| (area(&b, f) / whole, f)).collect();
        of.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert_eq!(of.len(), shares.len(), "{name}");
        for (&(seen, f), &t) in of.iter().zip(&shares) {
            assert!((seen - t).abs() < 1e-9, "{name}: {seen} for {t}");
            for d in MOVES {
                let want = ball_of(10.0) + t * (ball_of(10.0 + d) - ball_of(10.0));
                builds(&b, &[f], d, want, &format!("{name}, {f:?}"));
            }
        }
    }
}

/// Several pieces moved together, in both orders of the list: neighbours are one run round each
/// vertex. Two that only touch along the line between the poles would leave the walls between
/// them one edge with four faces: refused.
#[test]
fn neighbours_of_a_cut_ball_move_together() {
    let b = cut(&ball(), Point3::ORIGIN, &[[1., 0., 0.], [0., 1., 0.]]);
    let at = |x: f64, y: f64| {
        let on = |f: &FaceId| {
            let c = middle(&b, *f);
            c.x * x > 0.0 && c.y * y > 0.0
        };
        curved(&b).into_iter().find(on).unwrap()
    };
    let round = [at(1., 1.), at(-1., 1.), at(-1., -1.), at(1., -1.)];
    for k in 0..4 {
        for (n, t) in [(2, 0.5), (3, 0.75)] {
            let mut run: Vec<FaceId> = (0..n).map(|i| round[(k + i) % 4]).collect();
            for d in MOVES {
                let want = ball_of(10.0) + t * (ball_of(10.0 + d) - ball_of(10.0));
                let what = format!("{n} quarters from {k}");
                let faces = builds(&b, &run, d, want, &what);
                run.reverse();
                assert_eq!(builds(&b, &run, d, want, &what), faces);
            }
        }
        for d in MOVES {
            for got in moved(&b, &[round[k], round[(k + 2) % 4]], d) {
                assert!(got.is_err(), "opposite quarters by {d}");
            }
        }
    }
}

/// A cut that runs through one pole only, across the seam and along it: the cap past the plane
/// `10 / sqrt 2` from the centre is `(1 - 1 / sqrt 2) / 2` of the ball, and the wall is a cone from
/// the centre, so the moved share adds as a piece's does.
#[test]
fn a_cap_cut_through_one_pole_moves() {
    let pole = Point3::new(0.0, 0.0, 10.0);
    let cap = 0.5 * (1.0 - 0.5_f64.sqrt());
    for n in [
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
        [-1.0, 2.0, 5.0_f64.sqrt()],
    ] {
        let b = cut(&ball(), pole, &[n]);
        let below = behind(&b, pole, n);
        let above = behind(&b, pole, n.map(|x| -x));
        for d in MOVES {
            let more = ball_of(10.0 + d) - ball_of(10.0);
            let what = format!("cut {n:?} through one pole");
            builds(&b, &above, d, ball_of(10.0) + cap * more, &what);
            builds(&b, &below, d, ball_of(10.0) + (1.0 - cap) * more, &what);
        }
    }
}

/// The two halves of a ball moved in one call, one by 0.5 and the other by 1, listed in either order.
#[test]
fn both_halves_of_a_ball_move_by_their_own_distance() {
    for n in [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0]] {
        let b = joined(&cut(&ball(), Point3::ORIGIN, &[n]), Point3::ORIGIN, &[n]);
        let &[f, g] = &curved(&b)[..] else {
            panic!("two halves")
        };
        let want = 0.5 * (ball_of(10.5) + ball_of(11.0));
        for asks in [
            [(f, 0.5), (g, 1.0)],
            [(g, 1.0), (f, 0.5)],
            [(f, 1.0), (g, 0.5)],
            [(g, 0.5), (f, 1.0)],
        ] {
            let asks = asks.map(|(f, d)| (f, mm(d)));
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = run(proofs, |cx| offset_faces(&b, &asks, Join::Extend, cx));
                let got = got.unwrap_or_else(|e| panic!("{n:?} {asks:?}: {e}")).body;
                let v = volume(&got);
                assert!((v - want).abs() <= 1e-8 * want, "{n:?} {asks:?}: {v}");
                let check = run(Proofs::Prove, |cx| {
                    scx_check::check(&got, cx, Scope::Full).unwrap()
                });
                assert_eq!(check.class, Class::Solid, "{n:?} {asks:?}");
                assert!(check.list.is_empty() && check.undecided.is_empty());
            }
        }
    }
}

/// A ball cut by two planes through its axis, 0.000002 radians apart to a right angle: one of the
/// narrow pieces moved out by 0.5, one of the wide ones in by it.
#[test]
fn a_narrow_piece_of_a_ball_moves() {
    for turn in [2e-6, 1e-4, 1e-2, 0.5, 0.5 * PI] {
        let (sin, cos) = (scx_num::fmath::sin(turn), scx_num::fmath::cos(turn));
        let cuts = [[0.0, 1.0, 0.0], [-sin, cos, 0.0]];
        let b = joined(&cut(&ball(), Point3::ORIGIN, &cuts), Point3::ORIGIN, &cuts);
        let mut pieces: Vec<(f64, FaceId)> =
            (curved(&b).into_iter().map(|f| (area(&b, f), f))).collect();
        pieces.sort_by(|a, b| a.0.total_cmp(&b.0));
        let &[(_, narrow), _, _, (_, wide)] = &pieces[..] else {
            panic!("four pieces at {turn}")
        };
        for (f, part, d) in [
            (narrow, turn / (2.0 * PI), 0.5),
            (wide, 0.5 - turn / (2.0 * PI), -0.5),
        ] {
            let want = ball_of(10.0) + part * (ball_of(10.0 + d) - ball_of(10.0));
            builds(&b, &[f], d, want, &format!("a piece of {part} turns"));
        }
    }
}

/// Half a cone (radius 6, 8 high), cut through its apex across the seam or along it: its side moved
/// by `d` is half the cone of radius `6 + d / 0.8` and height `8 + d / 0.6` on the same foot.
#[test]
fn half_a_cone_moves_with_its_apex() {
    let cone = run(Proofs::Prove, |cx| {
        scx_make::cone(&Frame::WORLD, [mm(6.0), mm(0.0)], mm(8.0), cx)
    })
    .unwrap()
    .body;
    for n in [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]] {
        let b = joined(&cut(&cone, Point3::ORIGIN, &[n]), Point3::ORIGIN, &[n]);
        let halves = [n, n.map(|x| -x)].map(|n| behind(&b, Point3::ORIGIN, n));
        for (half, d) in halves.iter().flat_map(|h| MOVES.map(|d| (h, d))) {
            let (r, h) = (6.0 + d / 0.8, 8.0 + d / 0.6);
            let want = PI / 6.0 * (6.0 * 6.0 * 8.0 + r * r * h);
            builds(&b, half, d, want, &format!("half a cone {n:?}"));
        }
    }
}

/// The same cone, its halves meeting at the apex in sixteen collapsed edges, each in both loops: all
/// of them part with the halves.
#[test]
fn half_a_cone_moves_with_many_edges_at_its_apex() {
    let doc = Document::default();
    let n = [0.0, 1.0, 0.0];
    let cone = run(Proofs::Prove, |cx| {
        scx_make::cone(&Frame::WORLD, [mm(6.0), mm(0.0)], mm(8.0), cx)
    })
    .unwrap()
    .body;
    let b = joined(&cut(&cone, Point3::ORIGIN, &[n]), Point3::ORIGIN, &[n]);
    let pole = |e: &scx_brep::Edge<'_>| matches!(e.shape(), EdgeShape::Collapsed);
    let old: Vec<_> = b.edges().filter(pole).collect();
    let [old] = old[..] else {
        panic!("one pole for both halves")
    };
    let mut draft = b.edit();
    let many: Vec<EdgeId> = core::iter::once(old.id())
        .chain((1..16).map(|_| draft.add_edge(old.geometry().clone()).unwrap()))
        .collect();
    for f in curved(&b) {
        let face = b.face(f).unwrap();
        let rings: Vec<Vec<_>> = (face.loops())
            .map(|l| {
                let uses = l.uses().flat_map(|u| {
                    let (e, sense) = (u.edge().id(), u.sense());
                    let all = if e == old.id() { &many[..] } else { &[] };
                    let one = (e != old.id()).then_some(e);
                    one.into_iter()
                        .chain(all.iter().copied())
                        .map(move |e| (e, sense))
                });
                uses.collect()
            })
            .collect();
        let loops = draft.exact_loops(face.surface(), &rings, &doc).unwrap();
        draft.edit_face(f, |f| f.loops = loops).unwrap();
    }
    let b = draft.finish(&doc).unwrap().0;
    for (half, d) in [n, n.map(|x| -x)]
        .iter()
        .flat_map(|n| MOVES.map(|d| (behind(&b, Point3::ORIGIN, *n), d)))
    {
        let (r, h) = (6.0 + d / 0.8, 8.0 + d / 0.6);
        let want = PI / 6.0 * (6.0 * 6.0 * 8.0 + r * r * h);
        builds(&b, &half, d, want, "half a cone, sixteen poles");
    }
}

/// Half a ball of splines is refused (the step between two nets is not built) or right.
#[test]
fn half_a_ball_of_splines_is_refused_or_right() {
    for n in [[1.0, 1.0, 0.0], [1.0, 0.0, 0.1]] {
        let b = cut(&ball(), Point3::ORIGIN, &[n]);
        let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let back = behind(&b, Point3::ORIGIN, n);
        for d in MOVES {
            let want = 0.5 * (ball_of(10.0) + ball_of(10.0 + d));
            for got in moved(&b, &back, d).into_iter().flatten() {
                let v = volume(&got);
                assert!((v - want).abs() <= 1e-8 * want, "{n:?} by {d}: {v}");
            }
        }
    }
}
