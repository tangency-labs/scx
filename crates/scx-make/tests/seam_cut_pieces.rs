// Written for solidcorex. Apache-2.0.
//! A ring's face with the seam round its tube in many pieces, cut across its holes by the entry that
//! pays for the whole of it (`scx_brep::seam::cut_across_holes_paid`): the work grows with the pieces,
//! not with their square, whether a hole stands across the seam or none; a short grant and a stop end
//! it, the draft as it was. The look whether there is anything to cut
//! (`scx_brep::seam::crossed_by_holes`) is paid for by the same reading.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::record::{EdgeGeom, EdgeShape, EdgeUse, LoopRecord, UseGeom, VertexRecord};
use scx_brep::seam::{SeamCut, SeamError, crossed_by_holes, cut_across_holes_paid, seam_edges};
use scx_brep::{Document, Draft, FaceId};
use scx_curve::{Circle, Curve, Curve2};
use scx_make::{cylinder, torus};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::pcurve_of;

/// The ring 20 and 6 about z, at the angle `u` about its axis and `v` about its tube.
fn on(u: f64, v: f64) -> Point3 {
    let ((s, c), (h, w)) = (fmath::sin_cos(u), fmath::sin_cos(v));
    let r = 20.0 + 6.0 * w;
    Point3::new(r * c, r * s, 6.0 * h)
}

/// The ring's face, the seam round its tube at u = 0 in `pieces`; with `hole`, a window across that
/// seam, 0.2 to each side of it and from 1 to 1.5 about the tube.
fn ring(pieces: usize, hole: bool) -> (Draft, FaceId) {
    let doc = Document::default();
    let mm = Length::from_mm;
    let made = torus(
        &Frame::WORLD,
        mm(20.0),
        mm(6.0),
        &mut PlainCx::new().cx(&doc),
    );
    let mut d = made.unwrap().body.edit();
    let face = d.faces().next().unwrap().id();
    let zone = doc.resolution().zone().mm();
    let seams = seam_edges(&d, face, zone).unwrap();
    // the other seam, round the rim, is level
    let span = |s: &scx_brep::seam::SeamEdge| {
        let its = s.piece.interval();
        let z = |k: f64| s.piece.curve().point(its.min() + k * its.length()).z;
        (z(0.2) - z(0.7)).abs()
    };
    let tube = seams.iter().find(|s| span(s) > 1.0).unwrap();
    let its = tube.piece.interval();
    let at: Vec<f64> = (1..pieces)
        .map(|i| its.min() + its.length() * i as f64 / pieces as f64)
        .collect();
    d.split_edge_at(tube.edge, &at).unwrap();
    if !hole {
        return (d, face);
    }
    let surface = d.face(face).unwrap().record().surface.clone();
    let (us, vs) = ([-0.2, 0.2], [1.0, 1.5]);
    let corners = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(i, j)| on(us[i], vs[j]));
    let ids = corners.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    // round the ring's axis at a height, and round the tube at an angle, both with the angle growing
    let level = |v: f64| {
        let (s, c) = fmath::sin_cos(v);
        let x = on(us[0], v) - Point3::new(0.0, 0.0, 6.0 * s);
        let at = Frame::new(Point3::new(0.0, 0.0, 6.0 * s), Vec3::Z, x).unwrap();
        Circle::new(at, mm(20.0 + 6.0 * c), Sense::Forward).unwrap()
    };
    let round = |u: f64| {
        let (s, c) = fmath::sin_cos(u);
        let out = Vec3::new(c, s, 0.0);
        let at = Point3::new(20.0 * c, 20.0 * s, 0.0);
        let at = Frame::new(at, Vec3::new(s, -c, 0.0), out).unwrap();
        Circle::new(at, mm(6.0), Sense::Forward).unwrap()
    };
    let sides = [
        (level(vs[0]), [0.0, 0.4], [0, 1], Sense::Forward),
        (round(us[1]), vs, [1, 2], Sense::Forward),
        (level(vs[1]), [0.0, 0.4], [3, 2], Sense::Reversed),
        (round(us[0]), vs, [0, 3], Sense::Reversed),
    ];
    let mut uses: Vec<EdgeUse> = sides
        .into_iter()
        .map(|(circle, over, [a, b], sense)| {
            let curve = Curve::Circle(circle);
            let interval = Extent1d::new(over[0], over[1]).unwrap();
            for (t, k) in over.into_iter().zip([a, b]) {
                assert!(curve.point(t).distance(corners[k]) < 1e-9);
            }
            let pcurve = pcurve_of(&curve, &surface, interval, doc.resolution()).unwrap();
            let shape = EdgeShape::Curve { curve, interval };
            let e = d.add_edge(EdgeGeom::new(shape, [ids[a], ids[b]])).unwrap();
            let geom = UseGeom::Pcurve {
                curve: pcurve,
                interval,
            };
            // a hole runs against the way its corners go
            let against = if sense == Sense::Forward {
                Sense::Reversed
            } else {
                Sense::Forward
            };
            EdgeUse::new(e, against, geom)
        })
        .collect();
    uses.reverse();
    d.edit_face(face, |f| f.loops.push(LoopRecord::new(uses)))
        .unwrap();
    (d, face)
}

fn cut(d: &mut Draft, face: FaceId, grant: u64, stop: &Stop) -> (Result<SeamCut, SeamError>, u64) {
    let mut budget = Budget::new(grant);
    let got = cut_across_holes_paid(d, face, &Document::default(), &mut budget, stop);
    (got, budget.used())
}

/// The length of the seams the face still has, and how many loops.
fn left(d: &Draft, face: FaceId) -> (f64, usize) {
    let seams = seam_edges(d, face, 1e-5).unwrap();
    let mut length = 0.0;
    for s in &seams {
        let its = s.piece.interval();
        // the seam round the rim is the level circle of 26, the one round the tube one of 6
        let level = |k: f64| s.piece.curve().point(its.min() + k * its.length()).z.abs() < 1e-9;
        let r = if level(0.3) && level(0.6) { 26.0 } else { 6.0 };
        length += r * its.length();
    }
    (length, d.face(face).unwrap().record().loops.len())
}

#[test]
fn the_work_grows_with_the_pieces_of_the_seam() {
    let go = Stop::new();
    for hole in [false, true] {
        let mut work = Vec::new();
        for pieces in [1, 256, 512] {
            let (mut d, face) = ring(pieces, hole);
            let before = left(&d, face);
            assert_eq!(before.1, 1 + usize::from(hole));
            let (got, used) = cut(&mut d, face, u64::MAX, &go);
            assert_eq!(got.unwrap().cut, hole, "{pieces}");
            // the window takes half a radian of the tube's seam, and its loop joins the seam's
            let gone = if hole { 3.0 } else { 0.0 };
            let after = left(&d, face);
            assert!(
                (before.0 - after.0 - gone).abs() < 1e-6,
                "{pieces}: {after:?}"
            );
            assert_eq!(after.1, 1, "{pieces}");
            work.push(used);
        }
        assert!(work[2] < work[1] * 21 / 10, "{hole}: {work:?}");
        assert!(
            work[1] > 256 && work[2] * 10 > work[1] * 19,
            "{hole}: {work:?}"
        );
    }
}

#[test]
fn a_short_grant_and_a_stop_leave_the_seam_as_it_was() {
    for hole in [false, true] {
        let (d, face) = ring(256, hole);
        let (_, all) = cut(&mut d.clone(), face, u64::MAX, &Stop::new());
        let stop = Stop::new();
        stop.set();
        let mut runs: Vec<_> = (0..12)
            .map(|k| (all * k / 12, Stop::new(), false))
            .collect();
        runs.push((all - 1, Stop::new(), false));
        runs.push((u64::MAX, stop, true));
        for (grant, stop, stopped) in runs {
            let mut d = d.clone();
            let got = cut(&mut d, face, grant, &stop).0;
            assert_eq!(
                got,
                Err(SeamError::Unread { face, stopped }),
                "{grant} of {all}"
            );
            assert_eq!(d.edge_slots(), ring(256, hole).0.edge_slots());
        }
    }
}

/// The side of a cylinder of radius 10 and height 12, both trims of its seam each a clamped linear
/// spline of `n` spans through its own points.
fn long_trims(n: usize) -> (Draft, FaceId) {
    let mm = Length::from_mm;
    let doc = Document::default();
    let made = cylinder(
        &Frame::WORLD,
        mm(10.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    );
    let mut d = made.unwrap().body.edit();
    let zone = doc.resolution().zone().mm();
    let sides: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    let on = |f: &FaceId| seam_edges(&d, *f, zone).unwrap().first().map(|s| s.edge);
    let (face, seam) = (sides.iter().find_map(|f| Some((*f, on(f)?)))).unwrap();
    let mut long = 0;
    d.edit_face(face, |f| {
        for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if u.edge != seam {
                continue;
            }
            let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                panic!("a trim");
            };
            let at = |i: usize| interval.min() + interval.length() * i as f64 / n as f64;
            let points = (0..=n).map(|i| curve.point(at(i))).map(|p| [p.x, p.y]);
            let ends = [interval.min(), interval.max()];
            let knots = (core::iter::once(ends[0]).chain((0..=n).map(at))).chain([ends[1]]);
            let mut knots: Vec<f64> = knots.collect();
            // the last inner one is the end itself
            knots[n + 1] = ends[1];
            let of = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.collect(), None);
            *curve = Curve2::Nurbs(std::sync::Arc::new(of.unwrap()));
            long += 1;
        }
    })
    .unwrap();
    assert_eq!(long, 2);
    (d, face)
}

fn look(d: &Draft, face: FaceId, grant: u64, stop: &Stop) -> (Result<bool, SeamError>, u64) {
    let mut budget = Budget::new(grant);
    let got = crossed_by_holes(d, face, &Document::default(), &mut budget, stop);
    (got.map(|x| x.0), budget.used())
}

/// Trims of many poles are walked only once paid for, by the look and by the cut alike: both take the
/// same units, as many as the trims are long. A stop set before and a grant of nothing end both before
/// the seam is read at all: with its trims spoiled the free reading says so, and these still say that
/// they did not read.
#[test]
fn long_trims_are_paid_for_before_they_are_walked() {
    let go = Stop::new();
    let set = Stop::new();
    set.set();
    let mut work = Vec::new();
    for n in [8, 256, 32768] {
        let (d, face) = long_trims(n);
        let (crossed, used) = look(&d, face, u64::MAX, &go);
        assert_eq!(crossed, Ok(false), "{n}");
        let (whole, by_cut) = cut(&mut d.clone(), face, u64::MAX, &go);
        assert!(!whole.unwrap().cut, "{n}");
        assert_eq!(used, by_cut, "{n}");
        work.push(used);

        let mut spoiled = d.clone();
        spoiled
            .edit_face(face, |f| {
                for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    u.geom = UseGeom::Point(Point2::new(0.0, 0.0));
                }
            })
            .unwrap();
        let free = seam_edges(&spoiled, face, 1e-5).map(|s| s.len());
        assert!(matches!(free, Err(SeamError::Undecided { .. })), "{free:?}");
        for d in [&d, &spoiled] {
            // the budget counts the charge it refuses: the first, for the face's one loop
            for (grant, stop, stopped, asks) in [(u64::MAX, &set, true, 0), (0, &go, false, 1)] {
                let unread = SeamError::Unread { face, stopped };
                let asked = look(d, face, grant, stop);
                assert_eq!(asked, (Err(unread.clone()), asks), "{n}");
                let (asked, used) = cut(&mut d.clone(), face, grant, stop);
                assert_eq!((asked.map(|c| c.cut), used), (Err(unread), asks), "{n}");
            }
        }
        // short of the whole it ends in the reading, not after it
        for part in 1..8 {
            let grant = used * part / 8;
            let (short, spent) = look(&d, face, grant, &go);
            let unread = SeamError::Unread {
                face,
                stopped: false,
            };
            assert_eq!(short, Err(unread), "{n}: {grant}");
            assert!(grant < spent && spent <= used, "{n}: {spent} of {grant}");
        }
    }
    assert!(work[2] > 32768 && work[2] > 50 * work[1], "{work:?}");
}
