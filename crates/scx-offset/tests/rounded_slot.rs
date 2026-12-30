// Written for solidcorex. Apache-2.0.
//! A slot or a pocket in a block, a ball or a round bar, its edges with the body rounded: shelled,
//! and its walls and floor moved together (row `PF12378`).
//!
//! Where the slot's floor and wall meet, the edge between them stands on the body's end and stays
//! sharp, and the two rounds turn about its last point in a patch. That patch comes off with the
//! rounds and is made again with them.
//!
//! The volumes are by hand. A round of radius `r` takes `(1 - pi/4) r^2` for its length. Two that
//! meet over a sharp edge of the block take `C = (5/3 - pi/2) r^3` twice; the patch about a sharp
//! edge of the slot takes `(pi/4) C` more. On a ball and a bar the body is held against the slot
//! made at its new size and rounded then.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_4, PI};
use std::sync::Arc;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_offset::{Join, offset_faces, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    scx_mass::volume(b, acc, cx.scratch, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .value
}

/// The body's volume, a solid with nothing found.
fn clean(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let found = scx_check::check(b, cx, Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    volume(b, cx)
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() < 1e-8 * want.abs(),
        "{what}: {got} {want}"
    );
}

/// The body the slot is cut in, 18 to each side, every face in by `t`.
#[derive(Clone, Copy, Debug)]
enum Part {
    Block,
    /// Its poles along the axis given.
    Ball(Vec3),
    /// Along the slot.
    Bar,
    /// Across the slot.
    Post,
}

impl Part {
    fn made(self, t: f64, cx: &mut Cx<'_>) -> Brep {
        let h = 18. - t;
        let low = |z: Vec3| Frame::new(Point3::ORIGIN - z * h, z, Vec3::X).unwrap();
        match self {
            Self::Block => {
                let at = Frame::new(Point3::new(-h, -h, -h), Vec3::Z, Vec3::X).unwrap();
                let made = scx_make::block(&at, [mm(2. * h); 3], cx);
                made.unwrap().body
            }
            Self::Ball(z) => {
                let x = if z == Vec3::X { Vec3::Y } else { Vec3::X };
                let at = Frame::new(Point3::ORIGIN, z, x).unwrap();
                scx_make::sphere(&at, mm(h), cx).unwrap().body
            }
            Self::Bar => {
                let made = scx_make::cylinder(&low(Vec3::Y), mm(h), mm(2. * h), cx);
                made.unwrap().body
            }
            Self::Post => {
                let made = scx_make::cylinder(&low(Vec3::Z), mm(h), mm(2. * h), cx);
                made.unwrap().body
            }
        }
    }
}

/// How far the slot, 9 wide with its floor at 6, runs along y: right through, from one end to 5, or
/// from -5 to 5.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Runs {
    Through,
    Blind,
    Pocket,
}

/// `part` in by `t` with the slot's faces out into it by `d`.
fn slotted((part, runs): (Part, Runs), t: f64, d: f64, cx: &mut Cx<'_>) -> Brep {
    let y0 = if runs == Runs::Pocket { -5. - d } else { -30. };
    let y1 = if runs == Runs::Through { 30. } else { 5. + d };
    let at = Frame::new(Point3::new(-4.5 - d, y0, 6. - d), Vec3::Z, Vec3::X).unwrap();
    let size = [mm(9. + 2. * d), mm(y1 - y0), mm(30.)];
    let tool = scx_make::block(&at, size, cx).unwrap().body;
    let body = part.made(t, cx);
    boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body
}

/// The slot's faces, moved into the part by `d`.
fn faces(b: &Brep, d: f64) -> Vec<FaceId> {
    let on = |x: f64, at: f64| (x.abs() - at).abs() < 1e-9;
    let of = |s: &Surface| {
        let Surface::Plane(p) = s else { return false };
        let (n, o) = (p.frame().z().as_vec(), p.frame().origin());
        (n.x.abs() > 0.9 && on(o.x, 4.5 + d))
            || (n.y.abs() > 0.9 && on(o.y, 5. + d))
            || (n.z.abs() > 0.9 && on(o.z, 6. - d))
    };
    b.faces()
        .filter(|f| of(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// `b` with the slot's edges against the part rounded, those `which` takes by their ends.
fn rounded(b: &Brep, d: f64, r: f64, which: fn([Point3; 2]) -> bool, cx: &mut Cx<'_>) -> Brep {
    let slot = faces(b, d);
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| e.fins().filter(|f| slot.contains(&f.face)).count() == 1)
        .filter(|e| which([e.start().point(), e.end().point()]))
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: AskSize::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], cx).unwrap().done.body
}

/// The block of side `a` less the slot `w` wide, `h` deep and `l` long, its edges rounded by `r`.
fn by_hand(runs: Runs, a: f64, [w, h, l]: [f64; 3], r: f64) -> f64 {
    let c = (5. / 3. - PI / 2.) * r * r * r;
    let (length, over, patches) = match runs {
        Runs::Through => (2. * l + 4. * h + 2. * w, 4., 4.),
        Runs::Blind => (2. * l + 2. * h + 2. * w, 2., 4.),
        Runs::Pocket => (2. * l + 2. * w, 0., 4.),
    };
    a * a * a - w * h * l - (1. - FRAC_PI_4) * r * r * length + (over - FRAC_PI_4 * patches) * c
}

/// [`by_hand`] with the block in by `t` and the slot's faces into it by `d`.
fn block_by_hand(runs: Runs, t: f64, d: f64, r: f64) -> f64 {
    let l = match runs {
        Runs::Through => 36. - 2. * t,
        Runs::Blind => 23. - t + d,
        Runs::Pocket => 10. + 2. * d,
    };
    let slot = [9. + 2. * d, 12. - t + d, l];
    by_hand(runs, 36. - 2. * t, slot, r)
}

fn all(_: [Point3; 2]) -> bool {
    true
}

const R: f64 = 0.75;

#[test]
fn a_rounded_slots_walls_and_floor_move_together() {
    for proofs in BOTH {
        for runs in [Runs::Through, Runs::Blind, Runs::Pocket] {
            run(proofs, |cx| {
                let sharp = slotted((Part::Block, runs), 0., 0., cx);
                let b = rounded(&sharp, 0., R, all, cx);
                near(clean(&b, cx), block_by_hand(runs, 0., 0., R), "start");
                for d in [0.5, -0.5] {
                    let asks: Vec<_> = faces(&b, 0.).iter().map(|&f| (f, mm(d))).collect();
                    let made = offset_faces(&b, &asks, Join::Extend, cx).unwrap().body;
                    let want = block_by_hand(runs, 0., -d, R);
                    near(clean(&made, cx), want, &format!("{proofs:?} {runs:?} {d}"));
                    assert_eq!(made.faces().count(), b.faces().count());
                }
            });
        }
    }
}

/// One wall, or the floor, with its rounds: the rounds across the patches go along.
#[test]
fn one_face_of_a_rounded_slot_moves() {
    run(Proofs::Prove, |cx| {
        let sharp = slotted((Part::Block, Runs::Through), 0., 0., cx);
        let b = rounded(&sharp, 0., R, all, cx);
        let slot = faces(&b, 0.);
        assert_eq!(slot.len(), 3);
        for f in slot {
            let z = match b.face(f).unwrap().surface() {
                Surface::Plane(p) => p.frame().z().as_vec().z,
                other => panic!("{other:?}"),
            };
            let size = if z.abs() > 0.9 {
                [9., 11.5, 36.]
            } else {
                [8.5, 12., 36.]
            };
            let made = offset_faces(&b, &[(f, mm(0.5))], Join::Extend, cx);
            let want = by_hand(Runs::Through, 36., size, R);
            near(clean(&made.unwrap().body, cx), want, &format!("{size:?}"));
        }
    });
}

/// Past the rounds the room is sharp; short of them, and outwards, it is rounded by what is left.
#[test]
fn a_block_with_a_rounded_slot_shells() {
    for proofs in BOTH {
        for runs in [Runs::Through, Runs::Blind, Runs::Pocket] {
            run(proofs, |cx| {
                let sharp = slotted((Part::Block, runs), 0., 0., cx);
                let b = rounded(&sharp, 0., R, all, cx);
                let whole = block_by_hand(runs, 0., 0., R);
                for wall in [1.5, 0.75, 0.5, -0.5] {
                    let made = shell(&b, &[], mm(-wall), Join::Extend, cx).unwrap().body;
                    let room = block_by_hand(runs, wall, wall, (R - wall).max(0.));
                    let want = (whole - room).abs();
                    near(
                        clean(&made, cx),
                        want,
                        &format!("{proofs:?} {runs:?} {wall}"),
                    );
                }
            });
        }
    }
}

/// A wall thinner than the rounds: the patch is made again at what is left of the radius, about the edge where
/// the moved floor and wall meet, and not moved to its parallel about the old one.
#[test]
fn a_thin_shell_makes_the_corner_again() {
    run(Proofs::Sample, |cx| {
        let sharp = slotted((Part::Block, Runs::Through), 0., 0., cx);
        let b = rounded(&sharp, 0., 2., all, cx);
        let made = shell(&b, &[], mm(-0.3), Join::Extend, cx).unwrap().body;
        let room = block_by_hand(Runs::Through, 0.3, 0.3, 1.7);
        let want = block_by_hand(Runs::Through, 0., 0., 2.) - room;
        near(clean(&made, cx), want, "wall 0.3");
    });
}

/// `b` with the turn's patch at negative x and positive y written as a net of two spans, its corner points
/// each one point, and one inner pole aside by `h`: the same edges, the same tangent planes there.
fn with_a_net(b: &Brep, h: f64, cx: &mut Cx<'_>) -> Brep {
    let there = |f: &scx_brep::Face<'_>| {
        let at = f.uses().next().unwrap().edge().start().point();
        matches!(f.surface(), Surface::Torus(_)) && at.x < 0. && at.y > 0.
    };
    let patch = b.faces().find(there).unwrap();
    let over = Extent2d::from_bounds(0.375, 0.25, 0.625, 0.5).unwrap();
    let n = patch.surface().to_nurbs(&over).unwrap();
    let n = n
        .elevate(ParamAxis::U, 2)
        .unwrap()
        .elevate(ParamAxis::V, 2)
        .unwrap();
    let mut points = n.points().clone();
    points.row_mut(2).unwrap()[2][1] += h;
    let mut weights = n.weights().unwrap().clone();
    for j in 0..5 {
        let (p, w) = (*points.get(0, j).unwrap(), *weights.get(0, j).unwrap());
        let a = (w / weights.get(4, j).unwrap()).sqrt().sqrt();
        for i in 1..9 {
            if j > 2 {
                points.row_mut(i).unwrap()[j] = p;
            }
            let k = i.min(8 - i);
            let one = &mut weights.row_mut(i).unwrap()[j];
            *one = if k % 4 == 0 {
                w
            } else {
                (0..k).fold(*one, |w, _| w * a)
            };
        }
    }
    let knots = |axis| n.knot_vector(axis).clone();
    let net = NurbsSurface::new(
        knots(ParamAxis::U),
        knots(ParamAxis::V),
        points,
        Some(weights),
    );
    let mut draft = b.edit();
    draft.face_mut(patch.id()).unwrap().surface = Surface::Nurbs(Arc::new(net.unwrap()));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    draft
        .write_pcurves_fitting(patch.id(), cx.doc, Proofs::Prove, &mut budget, &stop)
        .unwrap();
    draft.finish(cx.doc).map_err(|u| u.cause).unwrap().0
}

/// A patch with a shape of its own is no turn, though its edges and its tangent planes are one's: made again
/// it would lose that shape without a word (two that bulge opposite ways came back as one body). Neither the
/// move nor a shell takes it for one. The same body with the turn itself moves and shells.
#[test]
fn a_patch_that_is_not_the_turn_is_not_made_again() {
    run(Proofs::Prove, |cx| {
        let sharp = slotted((Part::Block, Runs::Through), 0., 0., cx);
        let b = rounded(&sharp, 0., 2., all, cx);
        let whole = clean(&b, cx);
        let ask =
            |b: &Brep, d: f64| -> Vec<_> { faces(b, 0.).iter().map(|&f| (f, mm(d))).collect() };
        let made = offset_faces(&b, &ask(&b, 0.5), Join::Extend, cx)
            .unwrap()
            .body;
        near(
            clean(&made, cx),
            block_by_hand(Runs::Through, 0., -0.5, 2.),
            "the turn moved",
        );
        let made = shell(&b, &[], mm(-2.5), Join::Extend, cx).unwrap().body;
        let room = block_by_hand(Runs::Through, 2.5, 2.5, 0.);
        near(clean(&made, cx), whole - room, "the turn shelled");
        let own = [-0.08, 0.08].map(|h| {
            let net = with_a_net(&b, h, cx);
            let v = clean(&net, cx);
            for d in [0.5, 0.0001] {
                let made = offset_faces(&net, &ask(&net, d), Join::Extend, cx);
                assert!(made.is_err(), "{h} moved {d}");
            }
            for wall in [0.3, 2.5] {
                let made = shell(&net, &[], mm(-wall), Join::Extend, cx);
                assert!(made.is_err(), "{h} wall {wall}");
            }
            v
        });
        assert!(own[1] - own[0] > 0.007, "{own:?}");
    });
}

/// Not every edge rounded: those at the ends alone, at one end alone, or all but the one along a
/// blind slot's far wall, where the chain of rounds stops on that wall at both its ends.
#[test]
fn a_slot_rounded_in_part_moves_and_shells() {
    type Which = fn([Point3; 2]) -> bool;
    let top: Which = |[p, q]| p.z > 16. && q.z > 16.;
    let ends: Which = |[p, q]| p.z < 16. || q.z < 16.;
    let one: Which = |[p, q]| (p.z < 16. || q.z < 16.) && p.y < 0.;
    let not_far: Which = |[p, q]| p.y + q.y < 9.;
    let picks = [
        (Runs::Through, top),
        (Runs::Through, ends),
        (Runs::Through, one),
        (Runs::Blind, top),
        (Runs::Blind, not_far),
    ];
    for (i, (runs, which)) in picks.into_iter().enumerate() {
        run(Proofs::Prove, |cx| {
            let sharp = slotted((Part::Block, runs), 0., 0., cx);
            let b = rounded(&sharp, 0., R, which, cx);
            let whole = volume(&b, cx);
            for d in [0.5, -0.5] {
                let asks: Vec<_> = faces(&b, 0.).iter().map(|&f| (f, mm(d))).collect();
                let made = offset_faces(&b, &asks, Join::Extend, cx).unwrap().body;
                let anew = slotted((Part::Block, runs), 0., -d, cx);
                let anew = rounded(&anew, -d, R, which, cx);
                near(clean(&made, cx), volume(&anew, cx), &format!("{i} {d}"));
            }
            for wall in [1.5, 0.5] {
                let made = shell(&b, &[], mm(-wall), Join::Extend, cx).unwrap().body;
                let mut room = slotted((Part::Block, runs), wall, wall, cx);
                if wall < R {
                    room = rounded(&room, wall, R - wall, which, cx);
                }
                let want = whole - volume(&room, cx);
                near(clean(&made, cx), want, &format!("{i} wall {wall}"));
            }
        });
    }
}

/// On a ball or a round bar the two rounds do not come to the slot's edge together: the wall's runs on
/// over the floor until it meets the floor's.
#[test]
fn a_rounded_slot_in_a_round_body_moves_and_shells() {
    let parts = [
        Part::Ball(Vec3::X),
        Part::Ball(Vec3::Y),
        Part::Ball(Vec3::Z),
        Part::Bar,
        Part::Post,
    ];
    for part in parts {
        run(Proofs::Sample, |cx| {
            let sharp = slotted((part, Runs::Through), 0., 0., cx);
            let b = rounded(&sharp, 0., R, all, cx);
            for d in [0.5, -0.5] {
                let asks: Vec<_> = faces(&b, 0.).iter().map(|&f| (f, mm(d))).collect();
                let made = offset_faces(&b, &asks, Join::Extend, cx).unwrap().body;
                let anew = slotted((part, Runs::Through), 0., -d, cx);
                let anew = rounded(&anew, -d, R, all, cx);
                near(
                    clean(&made, cx),
                    volume(&anew, cx),
                    &format!("{part:?} {d}"),
                );
            }
            let made = shell(&b, &[], mm(-1.5), Join::Extend, cx).unwrap().body;
            let room = slotted((part, Runs::Through), 1.5, 1.5, cx);
            let want = volume(&b, cx) - volume(&room, cx);
            near(clean(&made, cx), want, &format!("{part:?} wall"));
        });
    }
}
