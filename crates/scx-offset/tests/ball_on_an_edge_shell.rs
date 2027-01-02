// Written for solidcorex. Apache-2.0.
//! A ball standing on an edge or a corner of a block, joined and shelled: its rim is arcs on two or
//! three planes, about no one axis, and the walls move over the ball, past its poles and its seam
//! (row `PF12021`, tangency-labs/scx#1741). The ball is made with its poles and its seam in several
//! places; they are its parameters, not the solid's, so the answer is one.
//!
//! The volume is found by hand. The wall in, the cavity is the block w smaller on every side, joined
//! to the ball of radius r - w about the same centre; the wall out, the outside is the block w larger
//! and the ball of radius r + w. A block joined to a ball is the two less what they share, which is
//! summed over the height from the area a disc shares with a rectangle ([`shared`]).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{atan2, cosh, hypot, sinh, tanh};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;

/// The block's sides.
const BLOCK: [f64; 3] = [40.0, 40.0, 20.0];

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The area the disc of radius `r` about the origin shares with the triangle to it from `p` to `q`,
/// signed by the way round.
fn beside(p: [f64; 2], q: [f64; 2], r: f64) -> f64 {
    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    let dot = |a: [f64; 2], b: [f64; 2]| a[0] * b[0] + a[1] * b[1];
    let sector = |a, b| 0.5 * r * r * atan2(cross(a, b), dot(a, b));
    let d = [q[0] - p[0], q[1] - p[1]];
    let (a, b) = (dot(d, d), dot(p, d));
    let left = b * b - a * (dot(p, p) - r * r);
    if left <= 0.0 {
        return sector(p, q);
    }
    let at = |t: f64| [p[0] + d[0] * t, p[1] + d[1] * t];
    let into = ((-b - left.sqrt()) / a).clamp(0.0, 1.0);
    let out = ((-b + left.sqrt()) / a).clamp(0.0, 1.0);
    if into >= out {
        return sector(p, q);
    }
    let (u, v) = (at(into), at(out));
    sector(p, u) + 0.5 * cross(u, v) + sector(v, q)
}

/// What the block from `lo` to `hi` shares with the ball of radius `r` about `c`.
fn shared(lo: [f64; 3], hi: [f64; 3], c: [f64; 3], r: f64) -> f64 {
    let (x, y) = ([lo[0] - c[0], hi[0] - c[0]], [lo[1] - c[1], hi[1] - c[1]]);
    let area = |z: f64| {
        let rho = (r * r - z * z).max(0.0).sqrt();
        let round = [[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]];
        (0..4)
            .map(|i| beside(round[i], round[(i + 1) % 4], rho))
            .sum::<f64>()
    };
    let (from, to) = ((lo[2] - c[2]).max(-r), (hi[2] - c[2]).min(r));
    // the heights at which the disc reaches another side or corner of the rectangle
    let mut at = vec![from, 0.0_f64.clamp(from, to), to];
    let far = [x[0], x[1], y[0], y[1]].into_iter().map(f64::abs);
    let corners = x.iter().flat_map(|a| y.iter().map(|b| hypot(*a, *b)));
    for d in far.chain(corners).filter(|d| *d < r) {
        let z = (r * r - d * d).sqrt();
        at.extend([z, -z].into_iter().filter(|z| *z > from && *z < to));
    }
    at.sort_by(f64::total_cmp);
    // each stretch by the double exponential rule: its ends may be steep
    let stretch = |a: f64, b: f64| {
        let h = 1.0 / 32.0;
        let term = |k: i32| {
            let t = f64::from(k) * h;
            let g = FRAC_PI_2 * sinh(t);
            let weight = FRAC_PI_2 * cosh(t) / (cosh(g) * cosh(g));
            weight * area(0.5 * (a + b) + 0.5 * (b - a) * tanh(g))
        };
        0.5 * (b - a) * h * (-120..=120).map(term).sum::<f64>()
    };
    at.windows(2).map(|w| stretch(w[0], w[1])).sum()
}

/// The block w smaller on every side joined to the ball `r - w` about `c`; open below, as deep as
/// the block itself.
fn joined(w: f64, open: bool, c: [f64; 3], r: f64) -> f64 {
    let lo = [w, w, if open { 0.0 } else { w }];
    let hi = BLOCK.map(|s| s - w);
    let block: f64 = (0..3).map(|i| hi[i] - lo[i]).product();
    let r = r - w;
    block + 4.0 / 3.0 * PI * r * r * r - shared(lo, hi, c, r)
}

/// Where the ball's upper pole and the start of its seam point.
type Turned = ([f64; 3], [f64; 3]);

/// Its poles along the block's three axes and aslant, its seam where the rim runs and off it, and at
/// the angles at which a design's round bodies have theirs.
const TURNS: [Turned; 12] = [
    ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
    ([0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
    ([0.0, 0.0, 1.0], [0.0, -1.0, 0.0]),
    ([0.0, 0.0, 1.0], [0.8178, 0.5755, 0.0]),
    ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    ([1.0, 0.0, 0.0], [0.0, 1.0, 1.0]),
    ([1.0, 0.0, 0.0], [0.0, -1.0, 1.0]),
    ([1.0, 0.0, 0.0], [0.0, 0.0, -1.0]),
    ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
    ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
    ([1.0, 2.0, 3.0], [1.0, 0.0, 0.3]),
    ([1.0, 2.0, 3.0], [-0.17, 0.98, 0.3]),
];

fn part(c: [f64; 3], r: f64, turned: Turned, cx: &mut Cx<'_>) -> Brep {
    part_at(0.0, c, r, turned, cx)
}

/// [`part`], all of it moved by `far` along x.
fn part_at(far: f64, c: [f64; 3], r: f64, (z, x): Turned, cx: &mut Cx<'_>) -> Brep {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    let at = Frame::new(Point3::new(far, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&at, BLOCK.map(Length::from_mm), cx).unwrap();
    let at = Frame::new(Point3::new(far + c[0], c[1], c[2]), v(z), v(x)).unwrap();
    let ball = scx_make::sphere(&at, Length::from_mm(r), cx).unwrap();
    boolean(&block.body, &ball.body, BooleanOp::Union, cx)
        .unwrap()
        .body
}

fn floor(b: &Brep) -> Vec<FaceId> {
    let below = |f: &scx_brep::Face<'_>| {
        matches!(f.surface(), Surface::Plane(p)
            if p.frame().z().as_vec().cross(Vec3::Z).length() < 1e-12
                && p.frame().origin().z.abs() < 1e-9)
    };
    b.faces()
        .filter(below)
        .map(|f: scx_brep::Face<'_>| f.id())
        .collect()
}

/// Each arc of the ball's rim cut in `n`.
fn divided(b: &Brep, n: usize) -> Brep {
    let ball = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Sphere(_));
    let mut draft = b.edit();
    for u in b.faces().find(ball).unwrap().uses() {
        let e = u.edge();
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        if let EdgeShape::Curve { interval, .. } = &e.geometry().shape
            && faces[0] != faces[1]
        {
            let step = interval.length() / n as f64;
            let at: Vec<f64> = (1..n).map(|i| interval.min() + step * i as f64).collect();
            draft.split_edge_at(e.id(), &at).unwrap();
        }
    }
    draft.finish(&Document::default()).unwrap().0
}

/// The corners of the ball's rim pass the vertices that only divide its arcs, and the shell is the
/// undivided part's.
#[test]
fn a_divided_rim_is_shelled_past_its_vertices() {
    let (c, r) = ([39.0, 1.0, 19.0], 8.0);
    for turned in [TURNS[2], TURNS[3], TURNS[5]] {
        for w in [1.0, 1.000_001] {
            with_cx(Proofs::Sample, |cx| {
                let b = divided(&part(c, r, turned, cx), 3);
                let what = format!("turned {turned:?}, wall {w}");
                let done = shell(&b, &[], Length::from_mm(-w), Join::Extend, cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let want = joined(0.0, false, c, r) - joined(w, false, c, r);
                let (tol, stop) = (RelAccuracy::new(1e-12).unwrap(), Stop::new());
                let v = volume(
                    &done.body,
                    tol,
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &stop,
                );
                let v = v.unwrap().value;
                assert!(((v - want) / want).abs() < 1e-9, "{what}: {v} {want}");
                let class = scx_check::check(&done.body, cx, Scope::Full).unwrap().class;
                assert_eq!(class, Class::Solid, "{what}");
            });
        }
    }
}

/// The part shelled by `w`, inwards where it is above 0: its volume by hand, a solid under the full
/// check with nothing left out, the seven faces of the block and the ball twice, and each pole edge
/// used once.
fn shells(c: [f64; 3], r: f64, turned: Turned, w: f64, open: bool, proofs: Proofs) {
    let what = format!("ball {r} at {c:?} turned {turned:?}, wall {w}, open {open}, {proofs:?}");
    let want = (joined(0.0, false, c, r) - joined(w, open, c, r)).abs();
    with_cx(proofs, |cx| {
        let b = part(c, r, turned, cx);
        let opened = if open { floor(&b) } else { Vec::new() };
        let done = shell(&b, &opened, Length::from_mm(-w), Join::Extend, cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let v = volume(
            &done.body,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(((v - want) / want).abs() < 1e-9, "{what}: {v} {want}");
        let class = scx_check::check(&done.body, cx, Scope::Full).unwrap().class;
        assert_eq!(class, Class::Solid, "{what}");
        assert!(done.report.warnings.is_empty(), "{what}");
        // open, one ring floor stands for the two floors
        let faces = if open { 13 } else { 14 };
        assert_eq!(done.body.faces().count(), faces, "{what}");
        for e in done.body.edges() {
            if matches!(e.geometry().shape, EdgeShape::Collapsed) {
                assert_eq!(e.fins().len(), 1, "{what}");
            }
        }
    });
}

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// The reported part: a ball of 10 about the middle of the top edge, wall 1, 6623.8755.
#[test]
fn a_ball_on_the_middle_of_an_edge_is_shelled() {
    let c = [20.0, 0.0, 20.0];
    let by_hand = joined(0.0, false, c, 10.0) - joined(1.0, false, c, 10.0);
    assert!((by_hand - 6623.8755).abs() < 1e-4, "{by_hand}");
    for proofs in BOTH {
        for w in [0.5, 1.0, 2.0, 3.0, -0.5, -1.0, -3.0] {
            shells(c, 10.0, TURNS[0], w, false, proofs);
        }
        shells(c, 10.0, TURNS[0], 1.0, true, proofs);
    }
}

/// Wherever the ball's poles and its seam stand.
#[test]
fn its_poles_and_seam_may_stand_anywhere() {
    for turned in TURNS {
        for c in [[20.0, 0.0, 20.0], [40.0, 0.0, 20.0]] {
            for w in [1.0, -1.0] {
                shells(c, 10.0, turned, w, false, Proofs::Sample);
            }
        }
    }
}

/// Its middle a little off the edge to every side, the walls passing over the ball's middle or not.
#[test]
fn its_middle_may_stand_beside_the_edge() {
    let beside = [
        [20.0, -1.0, 20.0],
        [20.0, 1.0, 20.0],
        [20.0, 0.0, 21.0],
        [20.0, 0.0, 19.0],
        [20.0, 0.01, 19.99],
        [20.0, -3.0, 22.0],
        [20.0, 2.0, 18.0],
    ];
    for c in beside {
        for w in [0.5, 1.0, 2.5, -1.0] {
            shells(c, 10.0, TURNS[0], w, false, Proofs::Sample);
            shells(c, 10.0, TURNS[10], w, false, Proofs::Sample);
        }
    }
}

/// At a corner, and inside it by less and by more than the wall: the public issue's table.
#[test]
fn a_ball_on_a_corner_is_shelled() {
    for c in [[40.0, 0.0, 20.0], [39.0, 1.0, 18.0], [38.0, 2.0, 17.0]] {
        for w in [0.5, 0.99, 1.0, 1.01, 1.5, 2.0, 3.0] {
            shells(c, 10.0, TURNS[0], w, false, Proofs::Sample);
            shells(c, 10.0, TURNS[0], w, true, Proofs::Sample);
        }
    }
    shells([40.0, 0.0, 20.0], 10.0, TURNS[0], 1.0, false, Proofs::Prove);
}

/// What the ball loses to a flat of height `h`.
fn cap(r: f64, h: f64) -> f64 {
    PI * h * h * (3.0 * r - h) / 3.0
}

/// A flat cut off the ball beside its pole, a second rim of the ball's face: the seam ends on it or
/// passes it, and each end is put on the rim it was read from.
#[test]
fn a_flat_beside_the_pole_keeps_its_own_rim() {
    let c = [20.0, 1.0, 19.0];
    let (r, h) = (10.0, 0.1);
    // the flat's normal, 20 degrees from the ball's upper pole at +x and off the block
    let out = Vec3::new(0.939_692_620_785_908_4, -0.342_020_143_325_668_7, 0.0);
    for turned in [TURNS[4], TURNS[5], TURNS[6], TURNS[0]] {
        for w in [0.5, 0.99999, 1.0, 1.5, -1.0] {
            let what = format!("turned {turned:?}, wall {w}");
            with_cx(Proofs::Sample, |cx| {
                let whole = part(c, r, turned, cx);
                let at = Point3::new(c[0], c[1], c[2]) + out * (r - h);
                let side = Vec3::Z.cross(out);
                let at = Frame::new(at - side * 1.5 - Vec3::Z * 1.5, out, side).unwrap();
                let off = scx_make::block(&at, [3.0; 3].map(Length::from_mm), cx).unwrap();
                let b = boolean(&whole, &off.body, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body;
                // wall in, the flat's plane and the ball both come in by w: the same height is lost
                let cavity = joined(w, false, c, r) - cap(r - w, h);
                let want = (joined(0.0, false, c, r) - cap(r, h) - cavity).abs();
                let done = shell(&b, &[], Length::from_mm(-w), Join::Extend, cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let v = volume(
                    &done.body,
                    RelAccuracy::new(1e-12).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                assert!(((v - want) / want).abs() < 1e-9, "{what}: {v} {want}");
                let class = scx_check::check(&done.body, cx, Scope::Full).unwrap().class;
                assert_eq!(class, Class::Solid, "{what}");
                assert_eq!(done.body.faces().count(), 16, "{what}");
            });
        }
    }
}

/// The wall brings a corner of the ball's rim to within `e` of its seam, from a corner at it to one well
/// clear: an end of the seam there is the corner, or cuts the arc beside it. Where the piece between the
/// two would be too short the cavity is put together from its parts, or refused by name; near the origin
/// and far from it alike.
#[test]
fn a_corner_beside_the_seam_is_shelled_or_refused_by_name() {
    let (c, r, w) = ([20.0, 0.0, 20.0], 10.0, 1.0);
    let want = joined(0.0, false, c, r) - joined(w, false, c, r);
    for proofs in BOTH {
        for e in [0.0, 1e-6, 4.9e-6, 5.1e-6, 6e-6, 9.9e-6, 1e-5, 1.01e-5, 2e-5] {
            let turned = ([0.0, 1.0, -2.0], [79.0_f64.sqrt(), 1.0 + e, -1.0]);
            let made = [0.0, 5000.0].map(|far| {
                let what = format!("{e} at {far}, {proofs:?}");
                with_cx(proofs, |cx| {
                    let b = part_at(far, c, r, turned, cx);
                    let done = shell(&b, &[], Length::from_mm(-w), Join::Extend, cx);
                    let done = match done {
                        Ok(done) => done,
                        Err(why) => {
                            assert!((5e-6..=1e-5).contains(&e), "{what}: {why:?}");
                            assert!(
                                matches!(why, scx_offset::OffsetError::Unsupported(_)),
                                "{what}: {why:?}"
                            );
                            return None;
                        }
                    };
                    let v = volume(
                        &done.body,
                        RelAccuracy::new(1e-12).unwrap(),
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    );
                    let v = v.unwrap().value;
                    assert!(((v - want) / want).abs() < 1e-9, "{what}: {v} {want}");
                    let class = scx_check::check(&done.body, cx, Scope::Full).unwrap().class;
                    assert_eq!(class, Class::Solid, "{what}");
                    Some(done.body.edges().count())
                })
            });
            assert_eq!(made[0], made[1], "{e}, {proofs:?}");
        }
    }
}

/// The ball's lower pole beside the wall's new circle, from on it to well clear. Where that is not told,
/// 5e-6 off, the section tolerance itself, the shell is refused by name: no body, and no defect found in
/// one.
#[test]
fn a_pole_beside_a_rim_is_shelled_or_refused_by_name() {
    let edge = [20.0, 1.0, 20.0];
    let corner = [39.0, 1.0, 18.0];
    for (c, r, turned, far, w, built) in [
        (0.0, 0.99999, true),
        (0.0, 1.0, true),
        (0.0, 1.000_005, false),
        (0.0, 1.00001, true),
        (0.0, 1.00002, true),
        (0.0, 1.0001, true),
        (5000.0, 0.99999, true),
        (5000.0, 1.0, true),
        (5000.0, 1.00001, true),
        (5000.0, 1.00002, true),
        (5000.0, 1.0001, true),
    ]
    .map(|(far, w, built)| (edge, 10.0, TURNS[0], far, w, built))
    .into_iter()
    // a corner of the rim beside the pole as well, the seam where it was
    .chain([0.0, 5000.0].map(|far| (corner, 10.0, TURNS[0], far, 0.99999, true)))
    // a smaller ball with its axis along the block's edge: its pole is as near to one wall as to
    // another, and the way straight off the one runs along the other
    .chain([0.0, 5000.0].map(|far| ([39.0, 1.0, 19.0], 8.0, TURNS[6], far, 0.99999, true)))
    {
        for proofs in BOTH {
            let what = format!("ball {r} about {c:?}, wall {w} at {far}, {proofs:?}");
            let want = joined(0.0, false, c, r) - joined(w, false, c, r);
            with_cx(proofs, |cx| {
                let b = part_at(far, c, r, turned, cx);
                let done = match shell(&b, &[], Length::from_mm(-w), Join::Extend, cx) {
                    Ok(done) => done,
                    Err(why) => {
                        assert!(!built, "{what}: {why:?}");
                        assert!(!format!("{why:?}").contains("Defect"), "{what}: {why:?}");
                        return;
                    }
                };
                assert!(built, "{what}: built now, which is better: say so here");
                let v = volume(
                    &done.body,
                    RelAccuracy::new(1e-12).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                let v = v.unwrap().value;
                assert!(((v - want) / want).abs() < 1e-9, "{what}: {v} {want}");
                let class = scx_check::check(&done.body, cx, Scope::Full).unwrap().class;
                assert_eq!(class, Class::Solid, "{what}");
            });
        }
    }
}

/// The history of a seam laid again: the ball's face and the corners of its rim keep their ids, one
/// that a pole stood at too; the old poles that nothing else ended at are gone, and the new ones are
/// new vertices that name no old one, where they were too.
#[test]
fn a_pole_laid_again_is_a_new_vertex() {
    let up = |f: &scx_brep::Face<'_>| {
        matches!(f.surface(), Surface::Plane(p)
            if p.frame().z().as_vec().cross(Vec3::Z).length() < 1e-12
                && (p.frame().origin().z - 20.0).abs() < 1e-9)
    };
    // its axis along the edge, both poles at the rim's two corners; and square to it, one pole on the
    // top's arc, which the top leaves, and the other clear of the block
    for (turned, at_corners) in [(TURNS[4], true), (TURNS[8], false)] {
        with_cx(Proofs::Sample, |cx| {
            let b = part([20.0, 0.0, 20.0], 10.0, turned, cx);
            let ball = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Sphere(_));
            let g = b.faces().find(ball).unwrap();
            let poles: Vec<_> = (g.uses().map(scx_brep::Use::edge))
                .filter(|e| matches!(e.geometry().shape, EdgeShape::Collapsed))
                .map(|e| e.geometry().ends[0])
                .collect();
            let corners: Vec<_> = (b.vertices())
                .filter(|v| {
                    let p = v.point();
                    p.y.abs() < 1e-9 && (p.z - 20.0).abs() < 1e-9 && (p.x - 20.0).abs() < 11.0
                })
                .map(scx_brep::Vertex::id)
                .collect();
            assert_eq!(corners.len(), 2);
            let top: Vec<_> = (b.faces().filter(up))
                .map(|f| (f.id(), Length::from_mm(2.0)))
                .collect();
            let done = scx_offset::offset_faces(&b, &top, Join::Extend, cx).unwrap();
            assert!(done.body.face(g.id()).is_some());
            for v in &corners {
                assert!(done.body.vertex(*v).is_some());
                assert_eq!(done.changes.vertices.kept(*v), [*v]);
                assert_eq!(poles.contains(v), at_corners);
            }
            for v in poles.iter().filter(|v| !corners.contains(v)) {
                assert!(done.changes.vertices.kept(*v).is_empty());
                assert!(done.changes.vertices.removed.contains(v));
            }
            let g = done.body.face(g.id()).unwrap();
            let now = (g.uses().map(scx_brep::Use::edge))
                .filter(|e| matches!(e.geometry().shape, EdgeShape::Collapsed))
                .map(|e| e.geometry().ends[0]);
            for v in now.filter(|v| b.vertex(*v).is_none()) {
                // one laid inside an arc of the rim comes from the arc
                let from = done.changes.vertices.origins(v);
                let mut from = from.into_iter().flat_map(|o| o.iter());
                assert!(!from.any(|o| matches!(o, scx_brep::Origin::Vertex(_))));
            }
        });
    }
}

/// A wall one resolution from the size at which a wall runs through the ball's middle: a pole or the
/// seam is then that near the cavity's rim, or that near a corner of it, on either side.
#[test]
fn a_wall_one_resolution_from_the_balls_middle_is_shelled() {
    for (c, r, w) in [
        ([20.0, 1.0, 19.0], 10.0, 0.99999),
        ([20.0, 1.0, 20.0], 10.0, 0.99999),
        ([20.0, 1.0, 20.0], 10.0, 1.00001),
        ([39.0, 1.0, 19.0], 8.0, 1.00001),
    ] {
        for turned in TURNS {
            shells(c, r, turned, w, false, Proofs::Sample);
        }
    }
}
