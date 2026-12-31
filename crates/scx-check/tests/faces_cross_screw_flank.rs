// Written for solidcorex. Apache-2.0.
//! Row `PF10904` (#742): two walls of a groove whose radius moves, on the helix they share, stated
//! so far off it that neither net has room under the allowance and both walls are read by their
//! definition there.
//!
//! In the half plane `(r, z)` the walls start at the corner `(5.2, 2)`, are carried round z and
//! move outward by 0.9 over the turns made. The flank is the straight line to `flank`, the other
//! wall runs over `wall`. Two straight lines from one corner meet nowhere else in their own half
//! plane, so a square corner is clear. The two sides of a vee, `0.6` up or down over `1.2`, meet
//! one turn on where `pitch = 2 (0.5 x) - 0.5 (0.9 / turns)` for some `x` both hold: at a pitch of
//! 0.9 at `x = 1.1`, at 1.3 nowhere. A hook goes down through the flank's side and back up through
//! it a distance `h` from the corner.

#![allow(missing_docs, clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, Face, FaceId, FaceRecord, Given, RegionId,
    ShellRecord, VertexRecord,
};
use scx_check::{CheckError, Findings, faces_cross, faces_cross_each, faces_cross_of_capped};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Procedural, RadialLaw, Screw, Surface, Sweep};

use crate::faces_cross_flat_net::{clear, crossed};

/// What the shared edge's uses state: with twice a net's bound past the resolution, below it alone.
const STATED: f64 = 8.5e-6;
/// How far the walls move outward.
const OUT: f64 = 0.9;

struct Walls {
    flank: [f64; 2],
    /// The other wall from the corner outward, and its knots.
    wall: Vec<[f64; 2]>,
    knots: Vec<f64>,
    pitch: f64,
    turns: f64,
}

fn straight(flank: [f64; 2], wall: [f64; 2], pitch: f64, turns: f64) -> Walls {
    Walls {
        flank,
        wall: vec![[0.0; 2], wall],
        knots: vec![0.0, 0.0, 1.0, 1.0],
        pitch,
        turns,
    }
}

/// The wall that dips under the flank and comes up through it `h` from the corner.
fn hooked(h: f64) -> Walls {
    let k = h / (0.6 + h);
    Walls {
        wall: vec![[0.0; 2], [0.5 * h, -0.5 * h], [h + 0.3, 0.3], [0.5, 0.9]],
        knots: vec![0.0, 0.0, 0.0, k, 1.0, 1.0, 1.0],
        ..straight([0.8, 0.0], [0.0; 2], 2.0, 1.25)
    }
}

fn along(at: [f64; 2], by: [f64; 2]) -> Curve2 {
    let line = Line2::new(Point2::new(at[0], at[1]), Vec2::new(by[0], by[1]));
    Curve2::Line(line.unwrap())
}

/// The two walls as a sheet, turned about the origin by `m`.
fn sheet(s: &Walls, m: &Affine) -> Brep {
    let doc = Document::default();
    let t = s.turns * TAU;
    let (turn, unit) = (
        Extent1d::new(0.0, t).unwrap(),
        Extent1d::new(0.0, 1.0).unwrap(),
    );
    let way = |v: Vec3| m.apply(Point3::ORIGIN + v) - Point3::ORIGIN;
    let law = RadialLaw::new(way(Vec3::X), vec![0.0, t], vec![0.0, OUT]).unwrap();
    let screw = Screw::new(
        Point3::ORIGIN,
        way(Vec3::Z),
        s.pitch,
        turn,
        Some(law),
        doc.resolution(),
    )
    .unwrap();
    // The place of `p` at the angle `u`, and at the profile's, before any law.
    let at = |[x, z]: [f64; 2], u: f64| {
        let (sin, cos) = fmath::sin_cos(u);
        let r = 5.2 + x + OUT * u / t;
        m.apply(Point3::new(r * cos, r * sin, 2.0 + z + s.pitch * u / TAU))
    };
    let curve = |points: Vec<Point3>, knots: &[f64]| {
        let knots = KnotVector::new(knots.len() - points.len() - 1, knots.to_vec()).unwrap();
        let points = points.iter().map(|p| p.to_array()).collect();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    };
    let flank = [[0.0; 2], s.flank];
    // The wall's chart runs from its far side to the shared edge.
    let wall: Vec<_> = s.wall.iter().rev().copied().collect();
    let back: Vec<_> = s.knots.iter().rev().map(|k| 1.0 - k).collect();
    let flank_at = |u: f64| {
        let [p, q] = flank.map(|p| at(p, u));
        Curve::Line(scx_curve::Line::new(p, q - p).unwrap())
    };
    let wall_at = |u: f64| {
        let points: Vec<_> = wall.iter().map(|&p| at(p, u)).collect();
        match points[..] {
            [p, q] => Curve::Line(scx_curve::Line::new(p, q - p).unwrap()),
            _ => curve(points, &back),
        }
    };

    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let rows = [[0.0; 2], s.flank, wall[0]];
    let v = rows.map(|p| [0.0, t].map(|u| d.add_vertex(VertexRecord::new(at(p, u))).unwrap()));
    let mut edge = |curve: Curve, interval: Extent1d, ends| {
        let shape = EdgeShape::Curve { curve, interval };
        d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    };
    let [shared, far_flank, far_wall] = [0, 1, 2].map(|k| {
        let path = screw.path(at(rows[k], 0.0)).unwrap();
        edge(Curve::Nurbs(Arc::new(path)), turn, v[k])
    });
    let [flank_0, flank_1] = [0, 1].map(|k| edge(flank_at([0.0, t][k]), unit, [v[0][k], v[1][k]]));
    let [wall_0, wall_1] = [0, 1].map(|k| edge(wall_at([0.0, t][k]), unit, [v[2][k], v[0][k]]));
    let round = |low, right, high, left| {
        vec![
            (low, Sense::Forward, along([0.0, 0.0], [1.0, 0.0]), turn),
            (right, Sense::Forward, along([t, 0.0], [0.0, 1.0]), unit),
            (high, Sense::Reversed, along([0.0, 1.0], [1.0, 0.0]), turn),
            (left, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0]), unit),
        ]
    };
    for (generator, uses) in [
        (flank_at(0.0), round(shared, flank_1, far_flank, flank_0)),
        (wall_at(0.0), round(far_wall, wall_1, shared, wall_0)),
    ] {
        let sweep = Sweep::new(&generator, unit, screw.clone()).unwrap();
        let surface = Surface::from(Procedural::new(sweep).unwrap());
        let ring = uses.iter().map(|u| (u.0, u.1)).collect();
        let given: Vec<_> = uses
            .into_iter()
            .map(|(edge, sense, pcurve, interval)| Given {
                edge,
                sense,
                pcurve,
                interval,
                bound: None,
            })
            .collect();
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let (mut loops, _) = d
            .fitted_loops(
                &surface,
                &[ring],
                &given,
                &doc,
                Proofs::Prove,
                budget,
                &stop,
            )
            .unwrap();
        for u in loops.iter_mut().flat_map(|l| &mut l.uses) {
            if u.edge == shared {
                u.bound = Some(Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(STATED)).unwrap(),
                    basis: Basis::Measured,
                }));
            }
        }
        d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    d.finish(&doc).unwrap().0
}

fn each(s: &Walls, read: impl Fn(&str, &Findings)) {
    let turned = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    for (place, m) in [("in place", Affine::IDENTITY), ("turned", turned)] {
        let b = sheet(s, &m);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let doc = Document::with_resolution(b.resolution());
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::default(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let found = faces_cross(&b, &mut cx).unwrap();
            read(&format!("{place}, {proofs:?}"), &found);
        }
    }
}

/// The wall along the axis is in a plane through it however the groove is turned: read from the
/// common normal of the two lines, which is rounding there, it was a skew line when turned.
#[test]
fn a_flank_and_a_floor_along_the_axis_are_clear_however_they_are_turned() {
    each(&straight([0.8, 0.0], [0.0, 1.0], 2.0, 1.25), clear);
}

#[test]
fn a_vees_sides_are_clear_where_its_turns_stand_apart() {
    each(&straight([1.2, -0.6], [1.2, 0.6], 1.3, 2.25), clear);
}

#[test]
fn a_vees_sides_that_cross_one_turn_on_are_found() {
    each(&straight([1.2, -0.6], [1.2, 0.6], 0.9, 2.25), crossed);
}

/// Never taken for clear, near the edge or away from it.
#[test]
fn a_wall_that_comes_back_through_the_flank_is_never_clear() {
    for h in [1e-4, 1e-3, 0.1] {
        each(&hooked(h), |name, f| {
            let quiet = f.list.is_empty() && f.undecided.is_empty();
            assert!(!quiet, "h {h}, {name}: {f:?}");
        });
    }
}

/// Row PF10904: with less than it takes the pair stays open for its ceiling, whatever the walls'
/// definitions read before the bands; with enough it is clear.
#[test]
fn a_flank_and_a_floor_short_of_work_are_open_never_clear() {
    let b = sheet(
        &straight([0.8, 0.0], [0.0, 1.0], 2.0, 1.25),
        &Affine::IDENTITY,
    );
    let faces: Vec<_> = b.faces().map(Face::id).collect();
    let pair = [(faces[0].min(faces[1]), faces[0].max(faces[1]))].into();
    let doc = Document::with_resolution(b.resolution());
    let read = |cap: u64| {
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let (mut scratch, stop) = (Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        faces_cross_of_capped(&b, &pair, cap, &mut cx).unwrap()
    };
    let enough = read(1 << 24);
    clear("enough", &enough);
    let work = enough.spent.work;
    for cap in [0, 1, 10, 100, 300, 600, 1000, 2000, 3000, work - 1] {
        let f = read(cap.min(work - 1));
        assert!(
            f.list.is_empty() && f.undecided.len() == 1,
            "{cap} of {work}: {f:?}"
        );
        assert!(
            format!("{:?}", f.undecided[0]).contains("why: Ceiling"),
            "{cap} of {work}: {f:?}"
        );
    }
}

/// A pair given its own units is told the same on every budget that pays for it, and on one that does
/// not the ask ends as the budget's: what the pair may take, and what the caller has, are two limits.
#[test]
fn a_pair_with_units_of_its_own_says_the_same_on_every_budget_or_nothing() {
    let b = sheet(
        &straight([0.8, 0.0], [0.0, 1.0], 2.0, 1.25),
        &Affine::IDENTITY,
    );
    let faces: Vec<_> = b.faces().map(Face::id).collect();
    let pairs = [(faces[0].min(faces[1]), faces[0].max(faces[1]))].into();
    let ask = |each: u64, limit: u64| {
        let mut budget = Budget::new(limit);
        let told = faces_cross_each(&b, &pairs, each, &mut budget, &Stop::new());
        (told, budget.used())
    };
    let (told, whole) = ask(1 << 20, u64::MAX);
    let clean = (vec![], vec![], vec![]);
    assert_eq!(told, Ok(clean));
    // a limit of the pair's own that is too low leaves it open, however much the caller has
    for each in [0, 10, 300, whole / 2] {
        let (told, work) = ask(each, u64::MAX);
        let (list, open, _) = told.clone().unwrap();
        assert!(list.is_empty() && open.len() == 1, "{each}: {open:?}");
        assert!(format!("{open:?}").contains("why: Ceiling"), "{open:?}");
        assert_eq!(ask(each, work), (told, work), "{each}");
        let (short, _) = ask(each, work - 1);
        assert!(matches!(short, Err(CheckError::Exhausted { .. })));
    }
    // and one of the caller's says nothing of the pair, whichever step it ends in
    assert_eq!(ask(1 << 20, whole).0, ask(1 << 20, u64::MAX).0);
    for k in 0..200 {
        let limit = (whole - 1) * k / 199;
        let (told, used) = ask(1 << 20, limit);
        let ended = matches!(told, Err(CheckError::Exhausted { .. }));
        assert!(ended, "{limit} of {whole}: {told:?}");
        // it ended on the way: past the limit stands the charge refused, which counts as used
        assert!(used <= limit + (1 << 14), "{limit}: {used} of {whole}");
    }
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    let told = faces_cross_each(&b, &pairs, 1 << 20, &mut budget, &stop);
    assert_eq!((told, budget.used()), (Err(CheckError::Cancelled), 0));
    // pairs of faces that aren't there cost two units each, and a short budget ends in the copy
    let gone = |k: u32| (FaceId::from_raw(1000 + k), FaceId::from_raw(9000));
    let gone = (0..500).map(gone).collect();
    let mut budget = Budget::unlimited();
    let told = faces_cross_each(&b, &gone, 1 << 20, &mut budget, &Stop::new());
    assert_eq!((told, budget.used()), (Ok((vec![], vec![], vec![])), 1000));
    let mut budget = Budget::new(10);
    let told = faces_cross_each(&b, &gone, 1 << 20, &mut budget, &Stop::new());
    let ended = Err(CheckError::Exhausted { limit: 10 });
    assert_eq!((told, budget.used()), (ended, 11));
}
