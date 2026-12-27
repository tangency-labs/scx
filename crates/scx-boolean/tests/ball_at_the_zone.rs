// Written for solidcorex. Apache-2.0.
//! A ball sunk into a flat face by about the document's zone (PF7694, acid test 4).
//!
//! The pair is one touch only where the cap between them is proved thinner than the zone; at the
//! zone and past it they cross in their circle: a union is one solid through it, a subtraction has
//! the dent and an intersection is the closed cap. One decision for all three operations, so none
//! says of the pair what another denies. The cap at the zone is 1.6e-9 of volume, far under what any
//! volume of the whole tells, so the circle, the dent and the cap are read themselves.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, Entity};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, sphere};

const R: f64 = 5.0;
const ZONE: f64 = 1e-5;

/// Where the ball stands: its lowest point over the block's top by `aside` from the top's middle, its
/// own axis and its seam's side, and the whole pair moved by `moved`.
#[derive(Clone, Copy, Debug)]
struct Place {
    aside: [f64; 2],
    axis: [f64; 3],
    seam: [f64; 3],
    moved: f64,
}

/// The axis square to the top: a pole at the deepest point, the seam running to it.
const POLE: Place = Place {
    aside: [0.0; 2],
    axis: [0.0, 0.0, 1.0],
    seam: [1.0, 0.0, 0.0],
    moved: 0.0,
};
/// The axis along the top, the seam through the deepest point.
const SEAM: Place = Place {
    axis: [1.0, 0.0, 0.0],
    seam: [0.0, 0.0, -1.0],
    ..POLE
};
/// The axis along the top, the seam away from it.
const PLAIN: Place = Place {
    axis: [1.0, 0.0, 0.0],
    seam: [0.0, 0.0, 1.0],
    ..POLE
};
/// The pole stands inside the circle, a third of its radius from the middle.
const POLE_BESIDE: Place = Place {
    axis: [0.000_7, 0.0, 1.0],
    ..POLE
};
/// The seam turned out of the way of the block's own directions.
const TURNED: Place = Place {
    seam: [0.6, 0.8, 0.0],
    ..POLE
};

/// The block (20 by 20 by 10 under its top) and the ball `deep` into the top, with the depth the
/// stored numbers hold: the differences below are exact.
fn pair(p: Place, deep: f64) -> (Brep, Brep, f64) {
    let doc = Document::default();
    let m = p.moved;
    let mm = Length::from_mm;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let corner = Point3::new(m - 10.0, m - 10.0, m - 10.0);
    let flat = Frame::new(corner, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let block = block(&flat, [mm(20.0), mm(20.0), mm(10.0)], &doc).unwrap();
    let z = m + (R - deep);
    let [x, y] = p.aside;
    let [axis, seam] = [p.axis, p.seam].map(|[x, y, z]| Vec3::new(x, y, z));
    let round = Frame::new(Point3::new(m + x, m + y, z), axis, seam).unwrap();
    let ball = sphere(&round, mm(R), &doc).unwrap();
    (block.body, ball.body, R - (z - m))
}

/// The body `op` makes, `None` for an empty one, with what is wrong with it under the full check.
fn made(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Option<Brep>, String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).map_err(|e| format!("{e:?}"))?;
    if done.body.faces().next().is_none() {
        return Ok(None);
    }
    let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full)
        .map_err(|e| format!("check {e:?}"))?;
    if !found.is_clean() {
        return Err(format!("unclean {:?} {:?}", found.list, found.undecided));
    }
    Ok(Some(done.body))
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, acc, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// How long the edges on the circle of radius `rho` about the deepest point are together, none
/// where an edge near it is any other.
fn rim(b: &Brep, rho: f64, tight: f64) -> f64 {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } if (c.radius().mm() - rho).abs() <= tight => Some(rho * interval.length()),
            _ => None,
        })
        .sum()
}

/// How many faces on the ball, and how many on planes, lie within `rho` of the deepest point `at`.
fn small(b: &Brep, at: Point3, rho: f64) -> [usize; 2] {
    let mut out = [0; 2];
    for f in b.faces() {
        // by its edges: a face's box is looser, and the rest of the ball has its seam far off
        let near = f
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .all(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => {
                    [interval.min(), interval.mid(), interval.max()]
                        .iter()
                        .all(|&t| (curve.point(t) - at).length() <= 1.01 * rho + 1e-7)
                }
                EdgeShape::Collapsed => true,
            });
        match f.surface() {
            Surface::Sphere(_) if near => out[0] += 1,
            Surface::Plane(_) if near => out[1] += 1,
            _ => {}
        }
    }
    out
}

/// How much of the circle of radius `rho` lies in the block, as a part of its turn, and how much of
/// the cap `h` deep, by volume: the rim runs `10 - x` from the circle's middle. Over a corner, both
/// rims run through the middle.
fn share(p: Place, rho: f64, h: f64) -> [f64; 2] {
    let corner = if p.aside[1] > 9.0 { 0.5 } else { 1.0 };
    let off = 10.0 - p.aside[0];
    // the angle from the middle of the part past the rim to its end
    let past = |r: f64| {
        if off < r {
            (off / r).max(-1.0).acos()
        } else {
            0.0
        }
    };
    let turn = 1.0 - past(rho) / PI;
    // slices of the cap across the axis, their depth as the square of an even step
    let steps = 4000;
    let slices = (0..steps).map(|i| {
        let [lo, mid, hi] =
            [0.0, 0.5, 1.0].map(|x| h * ((f64::from(i) + x) / f64::from(steps)).powi(2));
        let r = (mid * (2.0 * R - mid)).sqrt();
        let a = past(r);
        (PI * r * r - r * r * (a - a.sin() * a.cos())) * (hi - lo)
    });
    [corner * turn, corner * slices.sum::<f64>()]
}

/// What is wrong with the six results at `p`, `deep` into the top; nothing where all are right.
fn wrong(p: Place, deep: f64, proofs: Proofs) -> Vec<String> {
    let (block, ball, h) = pair(p, deep);
    let (block_v, ball_v, sunk) = (4000.0, 4.0 / 3.0 * PI * R * R * R, h.max(0.0));
    let rho = (sunk * (2.0 * R - sunk)).sqrt();
    let [turn, cap] = share(p, rho, sunk);
    let round = turn * 2.0 * PI * rho;
    // the circle's plane is the top's, stored to a rounding of the coordinates
    let tight = 1e-3 * rho;
    let at = Point3::new(p.moved + p.aside[0], p.moved + p.aside[1], p.moved);
    // the depth is enclosed to a few units in the last place of the radius: one that straddles the
    // zone is a crossing, and 1e-5 is stored a hair under it here
    let crosses = h > ZONE - 1e-14;
    let near = |x: f64, want: f64, by: f64| (x - want).abs() <= by * want;
    let mut out = Vec::new();
    for (op, x, y, name) in [
        (BooleanOp::Union, &block, &ball, "join"),
        (BooleanOp::Union, &ball, &block, "join, ball first"),
        (BooleanOp::Subtract, &block, &ball, "cut"),
        (BooleanOp::Subtract, &ball, &block, "cut, ball first"),
        (BooleanOp::Intersect, &block, &ball, "common"),
        (BooleanOp::Intersect, &ball, &block, "common, ball first"),
    ] {
        let mut say = |what: String| {
            out.push(format!("{p:?} {deep:e} {proofs:?} {name}: {what}"));
        };
        let got = match made(x, y, op, proofs) {
            Ok(got) => got,
            Err(e) => {
                say(e);
                continue;
            }
        };
        let Some(got) = got else {
            if op != BooleanOp::Intersect || crosses {
                say("empty".into());
            }
            continue;
        };
        let (n, v, edge) = (solids(&got), volume(&got), rim(&got, rho, tight));
        let [caps, disks] = small(&got, at, rho);
        if crosses && !near(edge, round, 1e-2) {
            say(format!("{edge:e} of the circle, not {round:e}"));
        }
        let (solid, whole) = match op {
            BooleanOp::Union => (if h > 0.0 { 1 } else { 2 }, block_v + ball_v - cap),
            BooleanOp::Subtract if name == "cut" => (1, block_v - cap),
            BooleanOp::Subtract => (1, ball_v - cap),
            BooleanOp::Intersect => (1, cap),
        };
        if n != solid {
            say(format!("{n} solids"));
        }
        let by = if op == BooleanOp::Intersect {
            1e-3
        } else {
            1e-9
        };
        if !near(v, whole, by) {
            say(format!("volume {v}, not {whole}"));
        }
        // the dent and the cap are faces of the ball inside the circle, the flat a disk inside it
        let (dent, flat) = match op {
            BooleanOp::Union => (false, false),
            BooleanOp::Subtract => {
                let first = name == "cut";
                (first, !first)
            }
            BooleanOp::Intersect => (true, true),
        };
        if crosses && [caps > 0, disks > 0] != [dent, flat] {
            say(format!("{caps} faces of the dent, {disks} of the flat"));
        }
        if op == BooleanOp::Intersect && !crosses {
            say("a cap thinner than the zone".into());
        }
    }
    out
}

fn all_right(places: &[Place], depths: &[f64]) {
    let mut out = Vec::new();
    for &p in places {
        for &deep in depths {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                out.extend(wrong(p, deep, proofs));
            }
        }
    }
    assert!(out.is_empty(), "{} wrong:\n{}", out.len(), out.join("\n"));
}

/// A hair under the zone, the zone as stored a hair to either side of it, a hair over it, and clear
/// of it, wherever the ball's pole and seam lie.
const ABOUT: [f64; 6] = [9e-6, 1e-5 - 1e-13, 1e-5, 1e-5 + 1e-13, 1.1e-5, 1e-3];

#[test]
fn a_ball_the_zone_deep_in_a_flat_face_crosses_it_with_its_pole_inside_the_circle() {
    all_right(&[POLE, POLE_BESIDE, TURNED], &ABOUT);
}

#[test]
fn a_ball_the_zone_deep_in_a_flat_face_crosses_it_with_its_seam_across_the_circle() {
    all_right(&[SEAM, PLAIN], &ABOUT);
}

/// Far out the tolerance grows with the coordinates' rounding and the depth, read from the
/// difference of the origins, does not: the same decision.
#[test]
fn the_zone_is_the_same_far_from_the_origin() {
    let far = |p: Place| Place { moved: 1e5, ..p };
    all_right(
        &[far(POLE), far(SEAM)],
        &[9e-6, 1e-5 - 1e-10, 1e-5, 1e-5 + 1e-10, 1.1e-5],
    );
}

/// The circle runs over the block's edge, or round its corner: half of the cap is in the block, or a
/// quarter.
#[test]
fn a_circle_cut_by_the_faces_rim_is_kept_as_far_as_it_is_in_the_face() {
    let mut places = Vec::new();
    for p in [POLE, SEAM, TURNED] {
        for aside in [[10.0, 0.0], [10.0, 10.0]] {
            places.push(Place { aside, ..p });
        }
    }
    all_right(&places, &[1e-5, 1.1e-5]);
}

/// The rim beside the middle, the circle past it by far more than the reach though the edge dips into
/// the ball by less: the arc the ball cuts in the side is one place with the edge.
#[test]
fn a_rim_that_dips_into_the_ball_by_less_than_the_reach_still_ends_the_circle() {
    let beside = |p: Place| Place {
        aside: [9.995, 0.0],
        ..p
    };
    all_right(
        &[beside(POLE), beside(PLAIN), beside(TURNED)],
        &[1e-5, 1.1e-5],
    );
}

/// The middle of the circle past the rim, with the ball's pole or seam at it, and a part of the circle
/// still in the face: the seam crosses the face there, though it comes nearest to it outside.
#[test]
fn a_circle_whose_middle_is_past_the_rim_is_kept_in_the_face() {
    let past = |p: Place| Place {
        aside: [10.005, 0.0],
        ..p
    };
    all_right(
        &[past(POLE), past(SEAM), past(PLAIN), past(TURNED)],
        &[1e-5, 1.1e-5],
    );
}

/// The ball inside the block but for a cap about the zone high above its top, and what the side cuts
/// off: here the ball covers the side's rim, and the arc past it is outside the side's face. Each result
/// is one solid, and the volumes add up.
#[test]
fn a_ball_that_rises_out_of_a_face_by_the_zone_crosses_it_beside_the_rim_too() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let flat = Frame::new(Point3::new(-10.0, -10.0, -20.0), up, x).unwrap();
    let block = block(&flat, [mm(20.0); 3], &doc).unwrap().body;
    let ball_v = 4.0 / 3.0 * PI * R * R * R;
    let mut out = Vec::new();
    for p in [POLE, SEAM, PLAIN, TURNED] {
        for (x, deep) in [0.0, 9.995, 10.0, 10.005]
            .into_iter()
            .flat_map(|x| [1e-5, 1.1e-5].map(|deep| (x, deep)))
        {
            let [axis, seam] = [p.axis, p.seam].map(|[x, y, z]| -Vec3::new(x, y, z));
            let at = Frame::new(Point3::new(x, 0.0, deep - R), axis, seam).unwrap();
            let ball = sphere(&at, mm(R), &doc).unwrap().body;
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let mut run = |a: &Brep, b: &Brep, op: BooleanOp| {
                    let got = made(a, b, op, proofs);
                    let one = matches!(&got, Ok(Some(b)) if solids(b) == 1);
                    if !one {
                        let why = got.as_ref().err();
                        out.push(format!("{p:?} at {x}, {deep:e} {proofs:?} {op:?}: {why:?}"));
                    }
                    got.ok().flatten().map_or(0.0, |b| volume(&b))
                };
                let join = run(&block, &ball, BooleanOp::Union);
                let common = run(&block, &ball, BooleanOp::Intersect);
                let cut = run(&block, &ball, BooleanOp::Subtract);
                let rest = run(&ball, &block, BooleanOp::Subtract);
                let sums = [
                    join + common - 8000.0 - ball_v,
                    cut + common - 8000.0,
                    rest + common - ball_v,
                ];
                if !sums.iter().all(|v| v.abs() <= 1e-8) {
                    out.push(format!("{p:?} at {x}, {deep:e} {proofs:?}: {sums:?}"));
                }
            }
        }
    }
    assert!(out.is_empty(), "{} wrong:\n{}", out.len(), out.join("\n"));
}

/// A true touch and a gap have no cap: two solids, and nothing cut or shared.
#[test]
fn a_ball_that_only_touches_a_flat_face_or_stands_clear_of_it_takes_nothing() {
    all_right(&[POLE, SEAM], &[0.0, -9e-6, -1e-3]);
}

/// A small ball whose circle ends 5e-4 short of the rim: it passes 2.5e-6 over the rim, under the
/// resolution, so there the two touch in one point more, the rim's two pieces and the inside of the
/// ball's face. That is what the union warns of, and all; where the ball passes the rim by more than
/// the resolution it warns of nothing.
#[test]
fn a_ball_that_passes_the_rim_within_the_resolution_is_said_to_touch_it() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let flat = Frame::new(Point3::new(-10.0, -10.0, -10.0), up, x).unwrap();
    let block = block(&flat, [mm(20.0), mm(20.0), mm(10.0)], &doc)
        .unwrap()
        .body;
    for (p, short, touches) in [PLAIN, TURNED]
        .into_iter()
        .flat_map(|p| [(p, 0.005, true), (p, 0.007, false)])
    {
        let middle = Point3::new(10.0 - short, 0.0, 1.0 - ZONE);
        let [axis, seam] = [p.axis, p.seam].map(|[x, y, z]| Vec3::new(x, y, z));
        let round = Frame::new(middle, axis, seam).unwrap();
        let ball = sphere(&round, mm(1.0), &doc).unwrap().body;
        // how high the ball passes over the rim: 1.25e-5 or 2.45e-5, less the zone
        let over = (Point3::new(10.0, 0.0, 0.0) - middle).length() - 1.0;
        assert_eq!(over < ZONE, touches);
        for (a, b) in [(&block, &ball), (&ball, &block)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = boolean(a, b, BooleanOp::Union, &mut cx).unwrap();
                assert_eq!(solids(&done.body), 1);
                let said: Vec<_> = (done.report.warnings.iter())
                    .filter(|w| matches!(w.kind, WarningKind::Pinched { .. }))
                    .map(|w| w.entity)
                    .collect();
                if !touches {
                    assert!(said.is_empty(), "{p:?} {proofs:?}: {said:?}");
                    continue;
                }
                let [Entity::Vertex(v)] = said[..] else {
                    panic!("{p:?} {proofs:?}: {said:?}");
                };
                let at = done.body.vertex(v).unwrap().point();
                assert!((at - Point3::new(10.0, 0.0, 0.0)).length() < ZONE, "{at:?}");
                // the rim, straight, runs through it, and one face of the ball holds it inside
                let rim = done.body.edges().filter(|e| e.ends().contains(&v));
                let rim: Vec<_> = rim
                    .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed))
                    .map(|e| match e.shape() {
                        EdgeShape::Curve { curve, .. } => matches!(curve, Curve::Line(_)),
                        EdgeShape::Collapsed => false,
                    })
                    .collect();
                assert_eq!(rim, [true, true], "{p:?} {proofs:?}");
                let inside = done.body.faces().filter(|f| {
                    f.loops().any(|l| {
                        let mut uses = l.uses();
                        uses.next().is_some_and(|u| u.end().id() == v) && uses.next().is_none()
                    })
                });
                let inside: Vec<_> = inside
                    .map(|f| matches!(f.surface(), Surface::Sphere(_)))
                    .collect();
                assert_eq!(inside, [true], "{p:?} {proofs:?}");
            }
        }
    }
}
