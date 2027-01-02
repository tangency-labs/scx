// Written for solidcorex. Apache-2.0.
//! A cap beside a bevel, one corner of it round, moved in until the bevel is a hair wide, and then on past
//! where the bevel closes (row `PF12182`). The hair is a face (D190), and the second move takes it as it
//! takes a wide one.
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::in_plane as direct;
use crate::in_plane::offset_faces;
use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId, UseGeom};
use scx_check::{Class, Scope};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError};
use scx_surface::blend::Section;

const LONG: f64 = 26.0;
const WIDE: f64 = 17.0;
const HIGH: f64 = 13.0;
const ROUND: f64 = 2.5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block `LONG` by `WIDE` by `HIGH`, round along its upper far edge, its end at `x = LONG` bevelled
/// `a` along the top and `b` down the end.
fn part(a: f64, b: f64) -> Brep {
    with_cx(Proofs::Prove, |cx| {
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&at, [LONG, WIDE, HIGH].map(mm), cx)
            .unwrap()
            .body;
        let far = |p: Point3| p.y > WIDE - 0.1 && p.z > HIGH - 0.1;
        let edge = |e: &scx_brep::Edge<'_>| far(e.start().point()) && far(e.end().point());
        let ask = BlendAsk {
            edges: vec![block.edges().find(edge).unwrap().id()],
            size: Size::Radius(mm(ROUND)),
            section: Section::Circle,
        };
        let round = blend_with(&block, &[ask], &BlendOptions::default(), cx).unwrap();
        // A slab whose underside is the bevel's plane: `z` out of the bevel, `x` down it.
        let out = Vec3::new(b, 0.0, a).normalized().unwrap().as_vec();
        let down = Vec3::new(a, 0.0, -b).normalized().unwrap().as_vec();
        let from = Point3::new(LONG - a, -40.0, HIGH) - down * 40.0;
        let slab = Frame::new(from, out, down).unwrap();
        let slab = scx_make::block(&slab, [mm(80.0), mm(97.0), mm(40.0)], cx).unwrap();
        boolean(&round.done.body, &slab.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The flat face square to `n` at `h` along it.
fn cap(b: &Brep, n: Vec3, at: Point3) -> FaceId {
    let is = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(o, m)| m.dot(n) > 1.0 - 1e-12 && (o - at).dot(n).abs() < 1e-7)
    };
    b.faces().find(is).unwrap().id()
}

fn measured(b: &Brep) -> f64 {
    let checked = with_cx(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(checked.is_clean() && checked.class == Class::Solid);
    let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
    let rel = RelAccuracy::new(1e-12).unwrap();
    volume(b, rel, &mut s, &mut n, &Stop::new()).unwrap().value
}

/// The body without its bevel, `long` from end to end: the section less what the round takes off it.
fn bare(long: f64) -> f64 {
    let corner = (1.0 - std::f64::consts::FRAC_PI_4) * ROUND * ROUND;
    (WIDE * HIGH - corner) * long
}

fn turned(b: Brep, by: &Affine) -> Brep {
    let (mut d, doc) = (b.into_draft(), Document::default());
    d.transform(by, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

#[test]
fn a_bevel_left_a_hair_wide_closes_in_the_next_move() {
    let same = Affine::from_axes(Vec3::X, Vec3::Y, Vec3::Z, Point3::ORIGIN);
    let lean = Affine::rotation(Point3::ORIGIN, Vec3::new(0.4, 0.7, -0.9), 0.83).unwrap();
    for (a, b) in [(1.0, 1.0), (3.0, 1.0), (1.0, 3.0), (3.0, 0.25)] {
        for place in [same, lean] {
            let start = turned(part(a, b), &place);
            let n = place.apply_vec(Vec3::X);
            let end = |x: f64| place.apply(Point3::new(x, 0.0, 0.0));
            // How far the cap stops short of closing the bevel. The flattest bevel's width there is its own.
            // A thinner hair than that is built on every body only beside the steep bevel.
            let least = if a < b { 1.2e-5 } else { 2e-5 };
            for short in [least, 3e-5, 1e-4, 1e-3] {
                let x = LONG - a + short;
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let name = format!("{a} by {b}, {short}, {proofs:?}");
                    let offset = |b: &Brep, at: f64, by: f64| {
                        let asks = [(cap(b, n, end(at)), mm(by))];
                        with_cx(proofs, |cx| offset_faces(b, &asks, Join::Extend, cx))
                            .unwrap_or_else(|e| panic!("{name}, by {by}: {e}"))
                            .body
                    };
                    let first = offset(&start, LONG, short - a);
                    assert_eq!(first.faces().len(), 8, "{name}");
                    // What the hair takes off is under `short` squared over a slope of 1/3, for 17 mm.
                    let off = measured(&first) - bare(x);
                    assert!(off.abs() < 30.0 * short * short + 1e-8, "{name}: {off:e}");
                    let on = offset(&first, x, -0.1);
                    let moved = with_cx(proofs, |cx| {
                        let motion = Motion::Offset(mm(-0.1));
                        direct::move_faces(&first, &[cap(&first, n, end(x))], motion, cx)
                    })
                    .unwrap_or_else(|e| panic!("{name}, moved: {e}"));
                    for made in [on, moved.body] {
                        assert_eq!(made.faces().len(), 7, "{name}");
                        let off = measured(&made) - bare(x - 0.1);
                        assert!(off.abs() < 1e-8, "{name}: {off:e}");
                    }
                }
            }
        }
    }
}

/// The same cap, stopped a hair short, moved back out to where it began: the bevel is as it was. The body is
/// turned, so that the faces beside the way are not square to its box. A stop of the resolution itself may round
/// to a hair less and be refused; what is built there moves back out as any other.
#[test]
fn a_bevel_left_a_hair_wide_opens_again_as_the_cap_moves_back() {
    let lean = Affine::rotation(Point3::ORIGIN, Vec3::new(0.4, 0.7, -0.9), 0.83).unwrap();
    let n = lean.apply_vec(Vec3::X);
    let end = |x: f64| lean.apply(Point3::new(x, 0.0, 0.0));
    let mut bad: Vec<String> = Vec::new();
    for (a, b) in [(1.0, 1.0), (3.0, 1.0), (1.0, 3.0), (3.0, 0.25)] {
        let start = turned(part(a, b), &lean);
        let whole = measured(&start);
        for short in [1e-5, 2e-5, 1e-4] {
            for (proofs, direct) in [
                (Proofs::Prove, false),
                (Proofs::Prove, true),
                (Proofs::Sample, false),
                (Proofs::Sample, true),
            ] {
                let step = |b: &Brep, at: f64, by: f64| {
                    let f = cap(b, n, end(at));
                    with_cx(proofs, |cx| {
                        if direct {
                            let motion = Motion::Offset(mm(by));
                            direct::move_faces(b, &[f], motion, cx).map(|d| d.body)
                        } else {
                            offset_faces(b, &[(f, mm(by))], Join::Extend, cx).map(|d| d.body)
                        }
                    })
                };
                let name = format!("{a} by {b}, {short}, {proofs:?}, direct {direct}");
                let first = match step(&start, LONG, short - a) {
                    Ok(first) => first,
                    Err(e) => {
                        if short > 1e-5 {
                            bad.push(format!("{name}, in: {e}"));
                        }
                        continue;
                    }
                };
                match step(&first, LONG - a + short, a - short) {
                    Ok(back) => {
                        let off = measured(&back) - whole;
                        if back.faces().len() != 8 || off.abs() > 1e-8 {
                            bad.push(format!("{name}: {off:e}"));
                        }
                    }
                    Err(e) => bad.push(format!("{name}, back: {e}")),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The cube of 20 about the origin, its half `y > 0` higher by `step`, less all that is above the planes `off`,
/// each given by its outward normal and a point on it.
fn cube_cut(step: f64, off: &[(Vec3, Point3)]) -> Brep {
    with_cx(Proofs::Prove, |cx| {
        let boxed = |low: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
            let [x, y, z] = low;
            let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(mm), cx).unwrap().body
        };
        let mut body = boxed([-10.0; 3], [20.0, 20.0, 20.0 + step], cx);
        if step > 0.0 {
            let over = boxed([-20.0, -20.0, 10.0], [40.0, 20.0, 20.0], cx);
            body = boolean(&body, &over, BooleanOp::Subtract, cx).unwrap().body;
        }
        for &(n, p) in off {
            let out = n.normalized().unwrap().as_vec();
            let along = Vec3::Y.cross(out);
            let from = p - along * 40.0 - Vec3::Y * 40.0;
            let slab = Frame::new(from, out, along).unwrap();
            let slab = scx_make::block(&slab, [80.0, 80.0, 40.0].map(mm), cx).unwrap();
            body = boolean(&body, &slab.body, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        body
    })
}

/// `b` with its face square to `n` at `at` moved out by `by`, by the plain move.
fn moved(b: &Brep, n: Vec3, at: Point3, by: f64, proofs: Proofs) -> Brep {
    let f = cap(b, n, at);
    with_cx(proofs, |cx| {
        direct::move_faces(b, &[f], Motion::Offset(mm(by)), cx)
    })
    .unwrap_or_else(|e| panic!("by {by}, {proofs:?}: {e}"))
    .body
}

/// A cap below a bevel over two heights, moved in to `1e-5` past where the bevel leaves the lower one, and then
/// on, twice (row `PF12106`): it is past the lower height's end and goes on up to the bevel.
#[test]
fn a_cap_a_hair_past_a_bevels_foot_goes_on_under_its_higher_part() {
    let bevel = (Vec3::new(3.0, 0.0, 1.0), Point3::new(9.0, 0.0, 10.0));
    let lean = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 1.1), 1.234).unwrap();
    let same = Affine::from_axes(Vec3::X, Vec3::Y, Vec3::Z, Point3::ORIGIN);
    // The two halves up to z = 10, and what stands over that under z = 12 and the bevel.
    let want = |x: f64| {
        let left = (9.0 - x).clamp(0.0, 2.0 / 3.0);
        let bevelled = 1.5 * (4.0 / 9.0 - left * left);
        let level = x.min(9.0 - 2.0 / 3.0) + 10.0;
        400.0 * (x + 10.0) + 10.0 * (2.0 * level + bevelled)
    };
    for place in [same, lean] {
        let start = turned(cube_cut(2.0, &[bevel]), &place);
        let n = place.apply_vec(Vec3::X);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (mut body, mut x) = (start.clone(), 10.0);
            for by in [-1.0 - 1e-5, -0.1, -0.7] {
                body = moved(&body, n, place.apply(Point3::new(x, 0.0, 0.0)), by, proofs);
                x += by;
                let off = measured(&body) - want(x);
                assert!(off.abs() < 1e-7, "{proofs:?}, to {x}: {off:e}");
            }
        }
    }
}

/// A turned cube bevelled above and below its cap. The cap moves in past the lower bevel and stops `1e-5` short of
/// closing the upper one; back where it began it has the upper one alone, for the lower was used up.
#[test]
fn a_turned_cap_moves_back_out_from_a_hair_short_of_its_bevels_end() {
    let upper = (Vec3::new(1.0, 0.0, 1.0), Point3::new(9.0, 0.0, 10.0));
    let lower = (Vec3::new(1.0, 0.0, -1.0), Point3::new(9.3, 0.0, -10.0));
    let lean = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 1.1), 1.234).unwrap();
    let start = turned(cube_cut(0.0, &[upper, lower]), &lean);
    let n = lean.apply_vec(Vec3::X);
    let end = |x: f64| lean.apply(Point3::new(x, 0.0, 0.0));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let by = 1e-5 - 1.0;
        let first = moved(&start, n, end(10.0), by, proofs);
        let back = moved(&first, n, end(10.0 + by), -by, proofs);
        assert_eq!(back.faces().len(), 7, "{proofs:?}");
        let off = measured(&back) - (8000.0 - 10.0);
        assert!(off.abs() < 1e-7, "{proofs:?}: {off:e}");
    }
}

/// A plate of 12 by 5 by 1.503, its end at `x = 12` bevelled from `z = 0.003` up, so that the end is a strip 0.003
/// high. The upright edge of that strip at `y = 0` has its ends off by `off` along the plate, first the one it
/// starts from as built. With `back` it is stored the other way round.
fn strip_end(off: [f64; 2], back: bool, place: &Affine) -> Brep {
    let body = with_cx(Proofs::Prove, |cx| {
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let plate = scx_make::block(&at, [12.0, 5.0, 1.503].map(mm), cx).unwrap();
        let out = Vec3::new(1.0, 0.0, 1.0).normalized().unwrap().as_vec();
        let along = Vec3::Y.cross(out);
        let from = Point3::new(12.0, -10.0, 0.003) - along * 10.0;
        let slab = Frame::new(from, out, along).unwrap();
        let slab = scx_make::block(&slab, [20.0; 3].map(mm), cx).unwrap();
        boolean(&plate.body, &slab.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let near = |p: Point3| p.x > 11.9 && p.y < 0.1;
    let e = |e: &scx_brep::Edge<'_>| near(e.start().point()) && near(e.end().point());
    let e = body.edges().find(e).unwrap().id();
    let ends = body.edge(e).unwrap().ends();
    let faces: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    let mut d = body.edit();
    for (v, off) in ends.into_iter().zip(off) {
        d.vertex_mut(v).unwrap().point += Vec3::X * off;
    }
    if back {
        let edge = d.edge_mut(e).unwrap();
        edge.ends.reverse();
        let EdgeShape::Curve { curve, interval } = &mut edge.shape else {
            panic!("no curve")
        };
        *curve = curve.reversed();
        *interval = interval.negated();
        for fin in &mut d.adjacency_mut(e).unwrap().fins {
            fin.sense = fin.sense.reversed();
        }
        for &f in &faces {
            let loops = d.face_mut(f).unwrap().loops.iter_mut();
            for u in loops.flat_map(|l| &mut l.uses).filter(|u| u.edge == e) {
                u.sense = u.sense.reversed();
                if let UseGeom::Pcurve { curve, interval } = &mut u.geom {
                    *curve = curve.reversed();
                    *interval = interval.negated();
                }
            }
        }
    }
    let made = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let [p, q] = ends;
    let stored = if back { [q, p] } else { [p, q] };
    assert_eq!(made.edge(e).unwrap().ends(), stored);
    turned(made, place)
}

/// The end of the plate moves in under its bevel where an edge of it stands aslant within the resolution. It is past
/// the bevel's foot only if one end of that edge lies further behind it than the other lies ahead. As far behind as
/// ahead says neither, and is refused. Which end the edge starts from does not matter.
#[test]
fn an_edge_as_far_behind_as_ahead_is_refused_however_it_is_stored() {
    const UNIT: f64 = 1.0 / 262_144.0;
    let want = 5.0 * (10.5 * 1.503 + 1.2 * 0.5 * (1.503 + 0.303));
    let same = Affine::from_axes(Vec3::X, Vec3::Y, Vec3::Z, Point3::ORIGIN);
    let lean = Affine::rotation(Point3::ORIGIN, Vec3::new(0.4, 0.7, -0.9), 0.83).unwrap();
    let mut bad: Vec<String> = Vec::new();
    // The end moves toward -X, so what is off by more than nothing lies behind it.
    for (off, builds) in [
        ([0.0, 0.0], true),
        ([1.0, -1.0], false),
        ([1.0, -1.01], false),
        ([1.01, -1.0], true),
        ([1.0, -0.99], true),
        ([0.99, -1.0], false),
        ([1.0, 0.0], true),
        ([-1.0, 0.0], false),
    ] {
        for (place, swapped, back) in [same, lean].into_iter().flat_map(|p| {
            [
                (p, false, false),
                (p, false, true),
                (p, true, false),
                (p, true, true),
            ]
        }) {
            let mut ends = off.map(|x: f64| x * UNIT);
            if swapped {
                ends.reverse();
            }
            let start = strip_end(ends, back, &place);
            measured(&start);
            let f = cap(
                &start,
                place.apply_vec(Vec3::X),
                place.apply(Point3::new(12.0, 0.0, 0.0)),
            );
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let turn = place.x_axis().x;
                let name = format!("{off:?}, {turn}, {swapped}, {back}, {proofs:?}");
                let made = with_cx(proofs, |cx| {
                    direct::move_faces(&start, &[f], Motion::Offset(mm(-0.3)), cx)
                });
                match made {
                    Ok(made) if builds => {
                        let off = measured(&made.body) - want;
                        if off.abs() > 1e-7 {
                            bad.push(format!("{name}: {off:e}"));
                        }
                    }
                    Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                        MoveRefusal::PassesEnd { faces },
                    )))) if !builds && faces == [f] => {}
                    other => bad.push(format!("{name}: {:?}", other.map(|m| m.body.faces().len()))),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
