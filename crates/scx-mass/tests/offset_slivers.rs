// Written for solidcorex. Apache-2.0.
//! A face on an exact offset whose base net ends in a span of 2e-6 of its length (PF12303, #2691),
//! as the walls of a shelled panel do where their net is carried on past its end. An offset's first
//! partials are read from its base's second ones, and those round at the net's size over the span
//! twice: far above what a piece of an integral is held to. An inner integral there halved until its
//! 100,000 pieces were used up, the face was given up, and it was integrated again.
//!
//! The base here is an arc of a circle drawn along a leaning line, a rational net, so its offset is
//! an arc of another radius and the area is a closed form.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2};
use scx_mass::{Estimate, MassError, RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Offset, Procedural, Surface};

const RADIUS: f64 = 37.0;
/// The arc's angle, and where it starts.
const ANGLE: f64 = 1.1;
const FROM: f64 = 0.6131;
const LONG: f64 = 53.0;
/// The last span of the net along the line.
const SLIVER: f64 = 2e-6;

/// How the face lies: the arc along `v` and not `u`; the short span at the line's start and not its
/// end; the offset's distance; how much of the short span the face takes; the equal spans the rest
/// of the line is cut in; how far along each axis the face is from the origin.
#[derive(Debug, Clone, Copy)]
struct Lie {
    swapped: bool,
    first: bool,
    by: f64,
    part: f64,
    spans: usize,
    out: f64,
}

/// The place at the angle `a` on the circle of radius `r`, `h` along the leaning line, moved `out`
/// along each axis.
fn place(r: f64, a: f64, h: f64, out: f64) -> Vec3 {
    let (x, y, z) = (
        Vec3::new(2.0, -2.0, 1.0) / 3.0,
        Vec3::new(1.0, 2.0, 2.0) / 3.0,
        Vec3::new(-2.0, -1.0, 2.0) / 3.0,
    );
    let (sin, cos) = fmath::sin_cos(a);
    x * (r * cos) + y * (r * sin) + z * h + Vec3::new(out, out, out)
}

/// The arc's three points at `h` along the line, and their weights.
fn arc(r: f64, h: f64, out: f64) -> [([f64; 3], f64); 3] {
    let half = 0.5 * ANGLE;
    let w = fmath::cos(half);
    let on = |r: f64, a: f64, w: f64| {
        let p = place(r, FROM + a, h, out);
        ([p.x, p.y, p.z], w)
    };
    [on(r, 0.0, 1.0), on(r / w, half, w), on(r, ANGLE, 1.0)]
}

/// The line's knots: cubic, with the short span at one end, or none.
fn along(lie: Lie, sliver: f64) -> Vec<f64> {
    let (lo, hi) = if lie.first {
        (-sliver, 1.0)
    } else {
        (0.0, 1.0 + sliver)
    };
    let mut k = vec![lo; 4];
    if sliver > 0.0 {
        k.extend([if lie.first { 0.0 } else { 1.0 }; 3]);
    }
    k.extend((1..lie.spans).map(|i| i as f64 / lie.spans as f64));
    k.sort_by(f64::total_cmp);
    k.extend([hi; 4]);
    k
}

/// The net of the arc of radius `r` drawn over `knots`.
fn net(r: f64, knots: &[f64], Lie { swapped, out, .. }: Lie) -> NurbsSurface<3> {
    let n = knots.len() - 4;
    let rows: Vec<_> = (0..n)
        .map(|i| arc(r, LONG * knots[i + 1..i + 4].iter().sum::<f64>() / 3.0, out))
        .collect();
    let round = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let line = KnotVector::new(3, knots.to_vec()).unwrap();
    let ordered: Vec<([f64; 3], f64)> = if swapped {
        rows.iter().flatten().copied().collect()
    } else {
        (0..3)
            .flat_map(|i| rows.iter().map(move |r| r[i]))
            .collect()
    };
    let (a, b) = if swapped { (n, 3) } else { (3, n) };
    let points = Net::new(a, b, ordered.iter().map(|p| p.0).collect()).unwrap();
    let weights = Net::new(a, b, ordered.iter().map(|p| p.1).collect()).unwrap();
    let (u, v) = if swapped {
        (line, round)
    } else {
        (round, line)
    };
    NurbsSurface::new(u, v, points, Some(weights)).unwrap()
}

/// The face of the offset over the whole arc, and along the line over `[0, 1]` and `part` of the
/// short span; and its area.
fn face(lie: Lie, sliver: f64) -> (Brep, f64) {
    let knots = along(lie, sliver);
    // the net's normal is `S_u x S_v`: outward as it is, inward with the parameters swapped
    let r = RADIUS + if lie.swapped { -lie.by } else { lie.by };
    let offset = Offset::from_net(
        Surface::Nurbs(Arc::new(net(RADIUS, &knots, lie))),
        Length::from_mm(lie.by),
        net(r, &knots, lie),
        1e-6,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let past = lie.part * sliver;
    let (lo, hi) = if lie.first {
        (-past, 1.0)
    } else {
        (0.0, 1.0 + past)
    };
    let turned = |p: [f64; 2]| if lie.swapped { [p[1], p[0]] } else { p };

    let mut d = Draft::new();
    let corners = [(0.0, lo), (1.0, lo), (1.0, hi), (0.0, hi)];
    let vertices = corners.map(|(a, h)| {
        let p = place(r, FROM + a * ANGLE, LONG * h, lie.out);
        d.add_vertex(VertexRecord::new(Point3::new(p.x, p.y, p.z)))
            .unwrap()
    });
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut uses = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let ends = [vertices[i], vertices[(i + 1) % 4]];
        let edge = if a.1 == b.1 {
            let mut p = arc(r, LONG * a.1, lie.out);
            if a.0 > b.0 {
                p.reverse();
            }
            let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let (points, weights) = (p.map(|p| p.0).to_vec(), p.map(|p| p.1).to_vec());
            NurbsCurve::new(k, points, Some(weights)).unwrap()
        } else {
            let at = |(a, h): (f64, f64)| {
                let p = place(r, FROM + a * ANGLE, LONG * h, lie.out);
                [p.x, p.y, p.z]
            };
            NurbsCurve::new(line(), vec![at(a), at(b)], None).unwrap()
        };
        let trim = vec![turned([a.0, a.1]), turned([b.0, b.1])];
        let trim = NurbsCurve::new(line(), trim, None).unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(edge)),
            interval: unit,
        };
        let edge = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(trim)),
            interval: unit,
        };
        uses.push(EdgeUse::new(edge, Sense::Forward, geom));
    }
    if lie.swapped {
        // Mirrored: the loop runs the other way about the face.
        uses.reverse();
        for u in &mut uses {
            u.sense = u.sense.reversed();
        }
    }
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let surface = Surface::Procedural(Arc::new(Procedural::new(offset).unwrap()));
    d.add_face(FaceRecord::new(
        surface,
        [shell, shell],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    let body = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    (body, r * ANGLE * LONG * (hi - lo))
}

fn lies() -> Vec<Lie> {
    let mut all = Vec::new();
    for swapped in [false, true] {
        for first in [false, true] {
            for (by, part) in [(0.5, 0.5), (-0.5, 1.0), (4.0, 0.02), (-4.0, 0.5)] {
                all.push(Lie {
                    swapped,
                    first,
                    by,
                    part,
                    spans: 1,
                    out: 0.0,
                });
            }
        }
    }
    all
}

fn measure(
    b: &Brep,
    accuracy: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Estimate, MassError> {
    face_area(
        b.faces().next().unwrap(),
        RelAccuracy::new(accuracy).unwrap(),
        &mut Scratch::new(),
        budget,
        stop,
    )
}

/// The area holds the closed form within its error, and no attempt is given up. The error is that
/// of the face without a short span and what the samples in the span round by: that goes with the
/// offset's distance and the part of the span taken, and halving takes nothing off it.
#[test]
fn a_face_in_a_short_span_of_its_base_is_measured_once() {
    let mut wrong = Vec::new();
    for lie in lies() {
        for accuracy in [1e-6, 1e-9, 1e-11] {
            let measured = |sliver: f64| {
                let (body, want) = face(lie, sliver);
                let mut budget = Budget::unlimited();
                let a = measure(&body, accuracy, &mut budget, &Stop::new()).unwrap();
                (a, want, budget.used())
            };
            let ((a, want, work), (plain, ..)) = (measured(SLIVER), measured(0.0));
            let miss = (a.value - want).abs();
            let rounds = 1e-4 * lie.by.abs() * lie.part;
            let line = format!(
                "{lie:?} at {accuracy:e}: work {work}, off {miss:e}, stated {:e}, {:e} without the \
                 span, owed {:?}",
                a.error, plain.error, a.owed
            );
            println!("{line}");
            if miss > a.error
                || a.error > 1.1 * plain.error + rounds
                || a.owed.is_some()
                || work > 13_000
            {
                wrong.push(line);
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The same face on a base with no short span. A piece of the short one that misses its accuracy
/// reads 15 enclosures at 8 units each, once, as it is not halved: that is at most 77 pieces here,
/// and about six times the work in all. Halved instead, one face took 1,501,806 units.
#[test]
fn the_short_span_costs_no_more_than_another_one() {
    for lie in lies() {
        let work = |sliver: f64| {
            let mut budget = Budget::unlimited();
            measure(&face(lie, sliver).0, 1e-9, &mut budget, &Stop::new()).unwrap();
            budget.used()
        };
        let (plain, short) = (work(0.0), work(SLIVER));
        println!("{lie:?}: {plain} without, {short} with");
        assert!(
            short <= 6 * plain + 1000,
            "{lie:?}: {plain} without, {short} with"
        );
    }
}

/// Away from the origin every span of a base rounds at the coordinates' size, and the more the
/// shorter its spans are, with none that stands out. Such a face is measured as one in place is: it
/// states no more than a tenth of the accuracy, which its pieces are held to. Read as if its spans
/// were short ones it stated over 2,000 times as much.
#[test]
fn a_face_far_out_states_no_more_for_its_place() {
    let mut wrong = Vec::new();
    for out in [0.0, 1e3, 1e5] {
        for spans in [1, 8, 48, 96] {
            for swapped in [false, true] {
                for by in [0.5, 4.0] {
                    let lie = Lie {
                        swapped,
                        first: false,
                        by,
                        part: 0.5,
                        spans,
                        out,
                    };
                    let (body, want) = face(lie, 0.0);
                    let mut budget = Budget::unlimited();
                    let a = measure(&body, 1e-9, &mut budget, &Stop::new()).unwrap();
                    let miss = (a.value - want).abs();
                    let line = format!(
                        "{lie:?}: work {}, off {miss:e}, stated {:e}, owed {:?}",
                        budget.used(),
                        a.error,
                        a.owed
                    );
                    println!("{line}");
                    if miss > a.error || a.error > 1e-10 * want || a.owed.is_some() {
                        wrong.push(line);
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The work is paid for: the exact grant gives the same bits, any smaller one runs out as itself,
/// and a stop set at the start is told as a stop.
#[test]
fn the_short_span_is_paid_for_and_hears_the_stop() {
    let lie = Lie {
        swapped: false,
        first: false,
        by: 0.5,
        part: 0.5,
        spans: 1,
        out: 0.0,
    };
    let (body, _) = face(lie, SLIVER);
    let mut budget = Budget::unlimited();
    let want = measure(&body, 1e-9, &mut budget, &Stop::new()).unwrap();
    let used = budget.used();
    let again = measure(&body, 1e-9, &mut Budget::new(used), &Stop::new()).unwrap();
    assert_eq!(again.value.to_bits(), want.value.to_bits());
    assert_eq!(again.error.to_bits(), want.error.to_bits());
    for less in [0, 1, 40, used / 2, used - 1] {
        let short = measure(&body, 1e-9, &mut Budget::new(less), &Stop::new());
        assert!(
            matches!(short, Err(MassError::Exhausted { .. })),
            "{less} of {used}: {short:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let stopped = measure(&body, 1e-9, &mut Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(MassError::Cancelled)), "{stopped:?}");
}
