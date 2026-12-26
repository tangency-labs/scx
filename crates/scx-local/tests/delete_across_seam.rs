// Written for solidcorex. Apache-2.0.
//! A flat on a ball, or a blind hole in a round part, deleted wherever the part's own seam or a
//! pole meets it: across it, along it, touching it, through the pole, or clear of it. The part
//! comes back whole, with the edges it was made with.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use std::sync::Arc;

use common::{doc, mm, plain, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{LocalError, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

const R: f64 = 11.0;

/// Runs `f` with a context under `proofs`, geometry promoted or not.
fn under<X>(proofs: Proofs, promoted: bool, f: impl FnOnce(&mut Cx<'_>) -> X) -> X {
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promoted);
    let (d, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

fn vol(b: &Brep) -> f64 {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let rel = RelAccuracy::new(1e-12).unwrap();
    let v = volume(b, rel, &mut Scratch::new(), &mut budget, &stop);
    v.unwrap().value
}

/// A solid with nothing found by the full check, every edge used twice (a pole's once), and
/// `want` mm3.
fn sound(b: &Brep, want: f64, of: &str) {
    for e in b.edges() {
        let uses = if matches!(e.shape(), EdgeShape::Collapsed) {
            1
        } else {
            2
        };
        assert_eq!(e.fins().len(), uses, "{of}");
    }
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(
        found.is_clean() && found.class == Class::Solid,
        "{of}: {:?} {:?}",
        found.class,
        found.list
    );
    let v = vol(b);
    assert!((v - want).abs() <= 1e-9 * want, "{of}: {v}, not {want}");
}

/// The direction at `lon` degrees about z from +x, where the seam stands, and `colat` from +z,
/// where the ball's pole is.
fn dir(lon: f64, colat: f64) -> Vec3 {
    let (sa, ca) = fmath::sin_cos(lon.to_radians());
    let (sc, cc) = fmath::sin_cos(colat.to_radians());
    Vec3::new(sc * ca, sc * sa, cc)
}

/// A frame at `o` with its z along `n`.
fn along(o: Point3, n: Vec3) -> Frame {
    let x = if n.z.abs() < 0.9 { Vec3::Z } else { Vec3::X };
    Frame::new(o, n, n.cross(x)).unwrap()
}

/// `b` less what lies past `d` from the origin along `n`.
fn flat(b: &Brep, n: Vec3, d: f64) -> Brep {
    let f = along(Point3::ORIGIN + n * d, n);
    let o = f.origin() - f.x().as_vec() * 40.0 - f.y().as_vec() * 40.0;
    let f = Frame::new(o, n, f.x().as_vec()).unwrap();
    let tool = with_cx(|cx| scx_make::block(&f, [80.0, 80.0, 40.0].map(mm), cx));
    let tool = tool.unwrap().body;
    let cut = with_cx(|cx| boolean(b, &tool, BooleanOp::Subtract, cx));
    cut.unwrap().body
}

/// The plane face of `b` at `d` from `o` along `n`.
fn flat_at(b: &Brep, o: Point3, n: Vec3, d: f64) -> FaceId {
    let found = b.faces().find(|f| {
        matches!(f.surface(), Surface::Plane(p)
            if p.frame().z().as_vec().dot(n).abs() > 1.0 - 1e-9
                && ((p.frame().origin() - o).dot(n) - d).abs() < 1e-6)
    });
    found.unwrap().id()
}

/// `b` turned about a skew axis, then moved.
fn placed(b: &Brep, angle: f64, by: f64) -> Brep {
    let mut draft = b.edit();
    for map in [
        Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), angle).unwrap(),
        Affine::translation(Vec3::new(by, -0.35 * by, 1.1 * by)),
    ] {
        draft.transform(&map, &doc()).unwrap();
    }
    draft.finish(&doc()).unwrap().0
}

/// `gone` deleted from `cut` at home, turned, and far off, in both modes: `volume` and `want`
/// faces, edges and vertices each time.
fn comes_back(of: &str, cut: &Brep, gone: &[FaceId], volume: f64, want: &[[usize; 3]]) {
    for (angle, by) in [(0.0, 0.0), (0.23, 0.0), (1.9, 630_000.0)] {
        let b = placed(cut, angle, by);
        for proofs in BOTH {
            let of = format!("{of}, turned {angle} moved {by} {proofs:?}");
            let made = under(proofs, true, |cx| delete_faces(&b, gone, cx));
            let made = made.unwrap_or_else(|e| panic!("{of}: {e:?}")).body;
            sound(&made, volume, &of);
            assert!(
                want.contains(&counts(&made)),
                "{of}: {:?}, not {want:?}",
                counts(&made)
            );
        }
    }
}

fn ball() -> Brep {
    with_cx(|cx| scx_make::sphere(&plain(), mm(R), cx))
        .unwrap()
        .body
}

const BALL: f64 = 4.0 / 3.0 * PI * R * R * R;

/// The angle a flat `d` from the centre takes off the ball, in degrees from its middle.
fn half_angle(d: f64) -> f64 {
    fmath::acos(d / R).to_degrees()
}

/// The ball's flat `d` from its centre at each of `places` (longitude, colatitude), deleted.
fn balls(d: f64, places: &[(f64, f64)]) {
    // One face, the seam and the two poles; where the flat held a pole, the seam keeps the
    // vertex the rim crossed it at.
    let want = [[1, 3, 2], [1, 4, 3]];
    for &(lon, colat) in places {
        let n = dir(lon, colat);
        let cut = flat(&ball(), n, d);
        let gone = flat_at(&cut, Point3::ORIGIN, n, d);
        comes_back(&format!("{d} at {lon} {colat}"), &cut, &[gone], BALL, &want);
    }
}

/// PF7951: `x > 9.5` off a ball of radius 11 whose seam runs down the middle of the flat, then
/// off its middle, leaning, and clear of it.
#[test]
fn a_ball_s_flat_across_its_seam_deleted_gives_the_ball() {
    balls(
        9.5,
        &[
            (0.0, 90.0),
            (10.0, 90.0),
            (-20.0, 90.0),
            (0.0, 40.0),
            (5.0, 140.0),
            (90.0, 90.0),
        ],
    );
}

/// The rim touching the seam, and within a hair of it on either side.
#[test]
fn a_ball_s_flat_that_touches_its_seam_deleted_gives_the_ball() {
    let a = half_angle(9.5);
    balls(
        9.5,
        &[0.0, 1e-7, 1e-5, -1e-5, 1e-3, -1e-3].map(|e| (a + e, 90.0)),
    );
}

/// The rim through the ball's pole, the seam in the flat, beside it and opposite it, and the
/// pole a hair in or out of the flat.
#[test]
fn a_ball_s_flat_through_its_pole_deleted_gives_the_ball() {
    let a = half_angle(9.5);
    for e in [0.0, 1e-5, -1e-5, 1e-3, -1e-3] {
        balls(9.5, &[0.0, 90.0, 180.0, 37.0].map(|lon| (lon, a + e)));
    }
    balls(9.5, &[(20.0, 180.0 - a)]);
}

/// Half a ball, cut through both poles (its rim along the seam at 90 degrees), and a ball cut
/// past its middle, down to a cap that holds no seam.
#[test]
fn half_a_ball_or_less_gives_the_ball() {
    let round = [0.0, 90.0, 180.0, 37.0].map(|lon| (lon, 90.0));
    balls(0.0, &round);
    balls(-5.0, &round);
    // the cap's rim through a pole
    let a = half_angle(-5.0);
    balls(-5.0, &[(0.0, a), (180.0, a), (37.0, 180.0 - a)]);
}

/// A ball kept from longitude 0 to 90 degrees up to 60 degrees of latitude and to 270 above: the
/// one side of its face runs from pole to pole along two meridians and the parallel between them,
/// so what the face leaves open of the turn is not the same at every height. Its four flats
/// deleted give the ball. A cube of its own stands in the part cut away, in none of the longitudes
/// open at every height nor in the flats' boxes: the ball would grow over it, so it is refused.
#[test]
fn a_ball_s_side_that_steps_from_one_meridian_to_another_is_filled_whole() {
    let high = R * fmath::sin(PI / 3.0);
    let block = |f: &Frame, [x, y, z]: [f64; 3], size: [f64; 3]| {
        let o = f.origin() + f.x().as_vec() * x + f.y().as_vec() * y + f.z().as_vec() * z;
        let f = Frame::new(o, f.z().as_vec(), f.x().as_vec()).unwrap();
        with_cx(|cx| scx_make::block(&f, size.map(mm), cx))
            .unwrap()
            .body
    };
    let op = |a: &Brep, b: &Brep, op| with_cx(|cx| boolean(a, b, op, cx)).unwrap().body;
    // the ball's own seam on the straight side, then in the part cut away
    for lon in [0.0, 20.0] {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, dir(lon, 90.0)).unwrap();
        let low = block(&f, [-40.0, -40.0, -40.0], [40.0, 80.0, 40.0 + high]);
        let quarter = block(&f, [0.0, -40.0, -40.0], [40.0, 40.0, 80.0]);
        let part = op(&ball(), &low, BooleanOp::Subtract);
        let part = op(&part, &quarter, BooleanOp::Subtract);
        let cube = block(&f, [-9.5, -1.0, -1.0], [2.0; 3]);
        let two = op(&part, &cube, BooleanOp::Union);
        let flats = |b: &Brep| -> Vec<FaceId> {
            // the cube's own faces are 2 mm wide
            let wide = |f: &scx_brep::Face<'_>| {
                let size = f.bounding_box().unwrap().size();
                size.x.max(size.y).max(size.z) > 4.0
            };
            b.faces()
                .filter(|f| matches!(f.surface(), Surface::Plane(_)) && wide(f))
                .map(scx_brep::Face::id)
                .collect()
        };
        assert_eq!((flats(&part).len(), flats(&two).len()), (4, 4));
        for proofs in BOTH {
            let of = format!("from {lon} {proofs:?}");
            let made = under(proofs, true, |cx| delete_faces(&part, &flats(&part), cx));
            let made = made.unwrap_or_else(|e| panic!("{of}: {e:?}")).body;
            sound(&made, BALL, &of);
            assert_eq!(made.faces().len(), 1, "{of}");
            let over = under(proofs, true, |cx| delete_faces(&two, &flats(&two), cx));
            let why = over.map(|r| vol(&r.body)).unwrap_err();
            assert!(
                format!("{why:?}").contains("PatchEnclosesFace"),
                "{of}: {why:?}"
            );
        }
    }
}

/// A rim close to a pole is enclosed far past it in uv, which left no box over its flat
/// (`NoBox`, PF7954): two flats, the ball turned before the second is cut.
#[test]
fn one_of_two_flats_on_a_turned_ball_deleted_leaves_the_other() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.37).unwrap();
    for (d0, d1, lean, past) in [
        (8.0, 9.5, 0.0, 0.3),
        (8.0, 9.5, 57.0, 0.1),
        (8.0, 9.5, 90.0, 0.01),
        (9.75, 9.5, 57.0, 0.01),
        (0.0, 10.0, 57.0, 0.3),
        // the second flat cuts the seam the first one's pole is on
        (10.9, 9.0, 0.0, 0.01),
    ] {
        let (sn, cs) = fmath::sin_cos(f64::to_radians(lean));
        let apart = fmath::acos(d0 / R) + fmath::acos(d1 / R) + past;
        let n0 = Vec3::new(sn, 0.0, cs);
        let n1 = n0 * fmath::cos(apart) + Vec3::new(cs * 0.6, 0.8, -sn * 0.6) * fmath::sin(apart);
        for turned in [false, true] {
            let mut one = flat(&ball(), n0, d0);
            let (mut a, mut b) = (n0, n1);
            if turned {
                let mut d = one.edit();
                d.transform(&turn, &doc()).unwrap();
                one = d.finish(&doc()).unwrap().0;
                (a, b) = (turn.apply_vec(n0), turn.apply_vec(n1));
            }
            let two = flat(&one, b, d1);
            for (n, d, left) in [(a, d0, d1), (b, d1, d0)] {
                let gone = flat_at(&two, Point3::ORIGIN, n, d);
                for proofs in BOTH {
                    let of = format!("{d} of {d0} {d1} lean {lean} turned {turned} {proofs:?}");
                    let made = under(proofs, true, |cx| delete_faces(&two, &[gone], cx));
                    let made = made.unwrap_or_else(|e| panic!("{of}: {e:?}"));
                    sound(&made.body, BALL - cap(left), &of);
                    assert_eq!(made.body.faces().len(), 2, "{of}");
                }
            }
        }
    }
}

/// The volume a flat `d` from the centre takes off the ball.
fn cap(d: f64) -> f64 {
    PI * (R - d) * (R - d) * (2.0 * R + d) / 3.0
}

/// Two flats that cross: the first leans `lean` degrees off the pole toward the seam, the second
/// stands `phi` degrees round it from there, `by` radians nearer than touching. Each deleted
/// leaves the ball less the other's cap, two faces, at home, turned and far off, in both modes.
fn crossing(d0: f64, d1: f64, lean: f64, phi: f64, by: f64) {
    let (sn, cs) = fmath::sin_cos(lean.to_radians());
    let (sp, cp) = fmath::sin_cos(phi.to_radians());
    let apart = fmath::acos(d0 / R) + fmath::acos(d1 / R) - by;
    let a = Vec3::new(sn, 0.0, cs);
    let b = a * fmath::cos(apart) + Vec3::new(cs * cp, sp, -sn * cp) * fmath::sin(apart);
    let of = format!("{d0} {d1} lean {lean} phi {phi} by {by}");
    each_of_two(&of, (a, d0), (b, d1));
}

/// Of the ball's two flats, each along its direction at its distance, each deleted leaves the ball
/// less the other's cap.
fn each_of_two(of: &str, (a, d0): (Vec3, f64), (b, d1): (Vec3, f64)) {
    let two = flat(&flat(&ball(), a, d0), b, d1);
    for (n, d, left) in [(a, d0, d1), (b, d1, d0)] {
        let gone = flat_at(&two, Point3::ORIGIN, n, d);
        for (angle, far) in [(0.0, 0.0), (0.23, 0.0), (1.9, 2300.0)] {
            let two = placed(&two, angle, far);
            for proofs in BOTH {
                let of = format!("{d} of {of}, turned {angle} {proofs:?}");
                let made = under(proofs, true, |cx| delete_faces(&two, &[gone], cx));
                let made = made.unwrap_or_else(|e| panic!("{of}: {e:?}")).body;
                sound(&made, BALL - cap(left), &of);
                assert_eq!(made.faces().len(), 2, "{of}");
            }
        }
    }
}

/// PF8300: the gap holds the ball's pole, and the seam that ends on its rim has already met the
/// other flat behind it. The seam was run back onto that, and the pole never put back.
#[test]
fn one_of_two_crossing_flats_round_a_pole_deleted_leaves_the_other() {
    crossing(10.9999, 9.0, 0.0, 53.0, 1e-3);
    // the seam from the rim to the pole clear of the other flat, then cut by it
    crossing(8.0, 9.5, 0.0, 53.0, 0.3);
    crossing(8.0, 9.5, 3.0, 180.0, 0.7);
    // no seam at the rim: the other flat has it
    crossing(8.0, 9.5, 3.0, 0.0, 0.3);
}

/// The first flat's middle on the seam, which crosses its rim twice, and the other flat clear of
/// the seam, on it, and across it.
#[test]
fn one_of_two_crossing_flats_across_the_seam_deleted_leaves_the_other() {
    for phi in [0.0, 53.0, 90.0, 171.0] {
        crossing(8.0, 9.5, 57.0, phi, 0.1);
        crossing(10.9999, 9.0, 57.0, phi, 1e-3);
    }
}

/// Past the ball's middle, both poles are in the gap; what is left of the ball before may have no
/// seam at all.
#[test]
fn one_of_two_crossing_flats_round_both_poles_deleted_leaves_the_other() {
    for (lean, phi) in [(90.0, 53.0), (90.0, 0.0), (270.0, 53.0), (270.0, 180.0)] {
        crossing(-3.0, 10.0, lean, phi, 0.1);
    }
    crossing(0.0, 10.0, 90.0, 90.0, 0.3);
}

/// The other flat's rim goes through the pole that the gap holds: a vertex stands there.
#[test]
fn one_of_two_crossing_flats_whose_rim_meets_the_pole_deleted_leaves_the_other() {
    let a0 = half_angle(8.0).to_radians();
    // the first flat round the pole, the second as far from it as its own rim
    for phi in [0.0, 53.0, 180.0] {
        crossing(8.0, 9.5, 0.0, phi, a0);
    }
}

/// The ball's seam touches the second flat's rim in one point and runs through the first's: a
/// vertex stands at the touch, and the seam goes on from it on the ball's side. The second deleted
/// left 74 mm3 too little.
#[test]
fn one_of_two_crossing_flats_that_touches_the_seam_deleted_leaves_the_other() {
    let a = half_angle(9.5).to_radians();
    let (sn, cs) = fmath::sin_cos(a);
    let b = Vec3::new(cs, sn, 0.0);
    let y = Vec3::new(-sn, cs, 0.0);
    let (st, ct) = fmath::sin_cos(1.2);
    let (s, c) = fmath::sin_cos(2.0 * a - 1e-3);
    let n = b * c + (y * -ct + b.cross(y) * st) * s;
    each_of_two("9.5 9.5 at a touch", (n, 9.5), (b, 9.5));
}

/// The vertices, each with how many edges end there, and the faces' loops by their lengths.
fn incidence(b: &Brep) -> (Vec<(Point3, usize)>, Vec<Vec<usize>>) {
    let vertices = b.vertices().map(|v| (v.point(), v.edges().count()));
    let mut faces: Vec<Vec<usize>> = b
        .faces()
        .map(|f| {
            let mut loops: Vec<usize> = f.record().loops.iter().map(|l| l.uses.len()).collect();
            loops.sort_unstable();
            loops
        })
        .collect();
    faces.sort();
    (vertices.collect(), faces)
}

/// `made` has the same vertices, edges and loops as `cut`. A whole circle's one vertex may stand
/// anywhere on it.
fn same_incidence(made: &Brep, cut: &Brep, of: &str) {
    assert_eq!(counts(made), counts(cut), "{of}");
    let ((vertices, faces), (mut others, want)) = (incidence(made), incidence(cut));
    assert_eq!(faces, want, "{of}");
    for (p, edges) in vertices {
        let k = others
            .iter()
            .position(|(q, n)| *n == edges && (edges == 1 || p.distance(*q) <= 1e-4));
        let k = k.unwrap_or_else(|| panic!("{of}: {p:?} with {edges} edges, not in {others:?}"));
        others.swap_remove(k);
    }
}

/// The seam the ball gets back touches the rim of the flat that stays, or passes it by less than
/// the tolerance or a little more, to either side. The body is the one the flat alone cuts, with
/// a vertex where they touch and two where they cross. The touch had none, and two roots 0.016 mm
/// apart were passed over. `k` is the depth in half tolerances: past 2 the two cross, or miss each
/// other (PF8530).
#[test]
fn a_seam_that_touches_the_other_flat_s_rim_in_the_gap_is_cut_as_by_that_flat_alone() {
    let a = half_angle(9.5).to_radians();
    for k in [
        -40.0, -3.0, -2.1, -1.0, -0.1, 0.0, 0.1, 1.0, 2.0, 2.1, 3.0, 40.0,
    ] {
        let (sn, cs) = fmath::sin_cos(a - k * 1e-5 / (2.0 * R));
        for side in [1.0, -1.0] {
            for tilt in [0.0, 0.6] {
                // turned about y, the touch goes up the seam
                let (st, ct) = fmath::sin_cos(tilt);
                let keep = Vec3::new(cs * ct, side * sn, cs * st);
                let go = Vec3::new(ct, 0.0, st);
                let one = flat(&ball(), keep, 9.5);
                for (order, two) in [
                    flat(&flat(&ball(), go, 9.5), keep, 9.5),
                    flat(&one, go, 9.5),
                ]
                .iter()
                .enumerate()
                {
                    let gone = flat_at(two, Point3::ORIGIN, go, 9.5);
                    for proofs in BOTH {
                        let of = format!("{k} side {side} tilt {tilt} order {order} {proofs:?}");
                        let made = under(proofs, true, |cx| delete_faces(two, &[gone], cx));
                        let made = made.unwrap_or_else(|e| panic!("{of}: {e:?}")).body;
                        sound(&made, BALL - cap(9.5), &of);
                        same_incidence(&made, &one, &of);
                    }
                }
            }
        }
    }
}

/// Three flats, each across the other two, round the ball's pole. The gap one leaves holds the
/// pole and has the ball and two flats round it, which no closure takes: refused by name, where it
/// ended in an internal error (`LoopOrientation`).
#[test]
fn one_of_three_crossing_flats_round_a_pole_is_refused_by_name() {
    let to = |turn: f64| {
        let (s, c) = fmath::sin_cos(0.5 + turn);
        let (sw, cw) = fmath::sin_cos(0.5);
        let v = Vec3::new(sw * c, sw * s, cw);
        let (sl, cl) = fmath::sin_cos(0.4);
        Vec3::new(v.x * cl + v.z * sl, v.y, v.z * cl - v.x * sl)
    };
    let n = [0.0, 2.1, 4.2].map(to);
    let three = n.iter().fold(ball(), |b, n| flat(&b, *n, 9.5));
    let gone = flat_at(&three, Point3::ORIGIN, n[1], 9.5);
    for proofs in BOTH {
        let made = under(proofs, true, |cx| delete_faces(&three, &[gone], cx));
        let why = format!("{:?}", made.map(|r| vol(&r.body)).unwrap_err());
        assert!(
            why.contains("NeighbourCount") && why.contains("count: 3"),
            "{why}"
        );
    }
}

/// The ball as a NURBS surface.
fn nurbs_ball() -> Brep {
    let b = ball();
    let f = b.faces().next().unwrap().id();
    let whole = Extent2d::from_corners(Point2::ORIGIN, Point2::new(1.0, 1.0)).unwrap();
    let image = b.face(f).unwrap().surface().to_nurbs(&whole).unwrap();
    let mut d = b.edit();
    d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    d.write_pcurves_fitting(f, &doc(), Proofs::Prove, &mut budget, &stop)
        .unwrap();
    d.finish(&doc()).map_err(|u| u.cause).unwrap().0
}

/// The same on a NURBS ball: the rims there are no circles, and the gap with the pole in it is
/// refused by name, where it ended in an internal error (`CrossesPole`).
#[test]
fn one_of_two_crossing_flats_round_a_nurbs_ball_s_pole_is_refused_by_name() {
    let (sp, cp) = fmath::sin_cos(3.0);
    for (d1, by) in [(0.0, 1e-3), (-3.0, 0.3)] {
        let (s, c) = fmath::sin_cos(fmath::acos(9.5 / R) + fmath::acos(d1 / R) - by);
        let two = flat(&nurbs_ball(), Vec3::Z, 9.5);
        let two = flat(&two, Vec3::new(s * cp, s * sp, c), d1);
        let gone = flat_at(&two, Point3::ORIGIN, Vec3::Z, 9.5);
        for proofs in BOTH {
            let made = under(proofs, false, |cx| delete_faces(&two, &[gone], cx));
            let why = format!("{:?}", made.map(|r| vol(&r.body)).unwrap_err());
            assert!(
                why.contains("NeighbourCount"),
                "{d1} by {by} {proofs:?}: {why}"
            );
        }
    }
}

/// PF8531: the seam of the NURBS ball ends on the rim of the flat that stays, inside the gap: the
/// ball stands twice round it, and the edge between the ball and that flat was asked where it
/// meets the ball it lies on. That is no point, and the gap is refused by name, where it ended in
/// an internal error (`Undecided`).
#[test]
fn one_of_two_crossing_flats_whose_rim_ends_a_nurbs_ball_s_seam_is_refused_by_name() {
    let a = fmath::acos(9.5 / R);
    for (by, over) in [(1e-3, 0.0), (0.1, 1e-9), (0.5, 0.0)] {
        let (sn, cs) = fmath::sin_cos(a + over);
        let (st, ct) = fmath::sin_cos(2.0 * a - by);
        let (sr, cr) = fmath::sin_cos(1.2);
        for up in [0.0, 0.6] {
            let (su, cu) = fmath::sin_cos(up);
            let keep = Vec3::new(cs * cu, sn, cs * su);
            let y = Vec3::new(-sn * cu, cs, -sn * su);
            let go = keep * ct + (y * -cr + keep.cross(y) * sr) * st;
            let two = flat(&flat(&nurbs_ball(), go, 9.5), keep, 9.5);
            for gone in [go, keep] {
                let gone = flat_at(&two, Point3::ORIGIN, gone, 9.5);
                for proofs in BOTH {
                    let of = format!("by {by} over {over} up {up} {proofs:?}");
                    let made = under(proofs, false, |cx| delete_faces(&two, &[gone], cx));
                    let why = made.map(|r| vol(&r.body)).unwrap_err();
                    assert!(
                        matches!(why, LocalError::Unsupported(_) | LocalError::Refused(_)),
                        "{of}: {why:?}"
                    );
                }
            }
        }
    }
}

/// The ball as a NURBS surface, its geometry promoted or left as it is.
#[test]
fn a_nurbs_ball_s_flat_deleted_gives_the_ball() {
    let b = nurbs_ball();
    for (lon, colat) in [
        (0.0, 90.0),
        (10.0, 60.0),
        (90.0, 90.0),
        (77.0, 25.0),
        (0.0, 180.0),
    ] {
        let n = dir(lon, colat);
        let cut = flat(&b, n, 9.5);
        let gone = flat_at(&cut, Point3::ORIGIN, n, 9.5);
        for proofs in BOTH {
            for promoted in [true, false] {
                let of = format!("at {lon} {colat} {proofs:?}, promoted {promoted}");
                let made = under(proofs, promoted, |cx| delete_faces(&cut, &[gone], cx));
                sound(
                    &made.unwrap_or_else(|e| panic!("{of}: {e:?}")).body,
                    BALL,
                    &of,
                );
            }
        }
    }
}

/// A hole of radius 3 bored into `whole` at height `z` from `from` along `lon` outwards, deleted.
fn bored(of: &str, whole: &Brep, (z, from): (f64, f64), lons: &[f64]) {
    for &lon in lons {
        let n = dir(lon, 90.0);
        let f = along(Point3::ORIGIN + Vec3::Z * z + n * from, n);
        let tool = with_cx(|cx| scx_make::cylinder(&f, mm(3.0), mm(120.0), cx));
        let tool = tool.unwrap().body;
        let cut = with_cx(|cx| boolean(whole, &tool, BooleanOp::Subtract, cx));
        let cut = cut.unwrap().body;
        let of = format!("{of} bored from {from} at {lon}");
        let gone: Vec<FaceId> = cut
            .faces()
            .filter(|f| match f.surface() {
                Surface::Cylinder(c) => (c.radius().mm() - 3.0).abs() < 1e-9,
                Surface::Plane(p) => p.frame().z().as_vec().z.abs() < 0.5,
                _ => false,
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(gone.len(), if from > 0.0 { 2 } else { 1 }, "{of}");
        comes_back(&of, &cut, &gone, vol(whole), &[counts(whole)]);
    }
}

/// Blind and through, on the seam, across it off the hole's middle, and opposite it (where the
/// through hole's other mouth is on it).
#[test]
fn a_hole_in_a_shaft_or_a_taper_across_its_seam_deleted_gives_the_part() {
    let shaft = with_cx(|cx| scx_make::cylinder(&plain(), mm(11.0), mm(40.0), cx));
    let taper = with_cx(|cx| scx_make::cone(&plain(), [mm(12.0), mm(9.0)], mm(40.0), cx));
    for (of, whole) in [
        ("shaft", shaft.unwrap().body),
        ("taper", taper.unwrap().body),
    ] {
        bored(of, &whole, (20.0, 5.0), &[0.0, 5.0, 90.0]);
        bored(of, &whole, (20.0, -60.0), &[0.0, 5.0, 180.0]);
    }
    bored("ball", &ball(), (0.0, 5.0), &[0.0, 5.0]);
}

/// A ring torus's two seams cross at its outermost point: a hole there holds the crossing, a
/// hole beside it one seam, as does one on its other side.
#[test]
fn a_hole_in_a_ring_over_both_its_seams_deleted_gives_the_ring() {
    let ring = with_cx(|cx| scx_make::torus(&plain(), mm(20.0), mm(6.0), cx));
    bored("ring", &ring.unwrap().body, (0.0, 19.0), &[0.0, 3.0, 90.0]);
}
