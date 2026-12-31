// Written for solidcorex. Apache-2.0.
//! A pin or a bore through the outer side of a ring, the edge between them rounded or chamfered,
//! where the ring's two seams cross inside that edge or beside it in the blend's band (row PF12387,
//! issue #2891). Both seams then end on the edge at both their ends, or the point they cross at
//! goes with the band.
//!
//! The ring is 20 and 6 about z, the pin of radius 4 along x from the ring's axis out to 34. A seam
//! is no feature: at every turn of the ring about its axis the body is the one with the seam on the
//! far side, where no seam comes near but the rim's. Every body checks Full clean.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{cylinder, torus};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

#[derive(Clone, Copy)]
enum Tool {
    Pin,
    Bore,
}

/// Where the pin stands: its axis `lean` degrees out of the ring's plane about the middle of the
/// tube at +x, and `up` above that. `inner`: what it meets the ring in on the inner side is blended
/// with the outer side.
#[derive(Clone, Copy, Debug)]
struct Pose {
    lean: f64,
    up: f64,
    inner: bool,
}

const FLAT: Pose = Pose {
    lean: 0.0,
    up: 0.0,
    inner: false,
};

/// The ring with its seam round the tube at `seam` degrees, joined with the pin or cut by it.
fn ring(tool: Tool, seam: f64, pose: Pose, cx: &mut Cx<'_>) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let ring = torus(&at, mm(20.0), mm(6.0), cx).unwrap().body;
    let (s, c) = fmath::sin_cos(pose.lean.to_radians());
    let from = Point3::new(20.0 - 20.0 * c, 0.0, pose.up - 20.0 * s);
    let along = Frame::new(from, Vec3::new(c, 0.0, s), Vec3::Y).unwrap();
    let pin = cylinder(&along, mm(4.0), mm(34.0), cx).unwrap().body;
    let op = match tool {
        Tool::Pin => BooleanOp::Union,
        Tool::Bore => BooleanOp::Subtract,
    };
    boolean(&ring, &pin, op, cx).unwrap().body
}

/// The ask for `b`'s edge on the ring's outer side between ring and pin (and the inner one, as `pose`
/// says), in however many pieces the seams part it, blended by `size`.
fn outer(b: &Brep, pose: Pose, size: &Size) -> BlendAsk {
    let (s, c) = fmath::sin_cos(pose.lean.to_radians());
    let axis = Vec3::new(c, 0.0, s);
    let edges: Vec<_> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            // on the pin's wall and on the ring, past the middle of the tube
            [0.31, 0.77].iter().all(|k| {
                let p = curve.point(interval.min() + k * interval.length());
                let from = p - Point3::new(20.0, 0.0, pose.up);
                let along = from.dot(axis);
                let off = (from - axis * along).length();
                let tube = fmath::hypot(fmath::hypot(p.x, p.y) - 20.0, p.z);
                (pose.inner || along > 0.0) && (off - 4.0).abs() < 1e-4 && (tube - 6.0).abs() < 1e-4
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    BlendAsk {
        edges,
        size: size.clone(),
        section,
    }
}

/// `b` with [`outer`] blended; the volume of the body, checked Full clean.
fn outer_blended(b: &Brep, pose: Pose, size: &Size, what: &str, cx: &mut Cx<'_>) -> f64 {
    blended(b, &[outer(b, pose, size)], what, cx)
}

/// `b` blended as `asks` say; the volume of the body, checked Full clean.
fn blended(b: &Brep, asks: &[BlendAsk], what: &str, cx: &mut Cx<'_>) -> f64 {
    let out = blend_with(b, asks, &BlendOptions::default(), cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body;
    let report = scx_check::check(&out, cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    assert!(
        report.undecided.is_empty(),
        "{what}: {:?}",
        report.undecided
    );
    let acc = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(&out, acc, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn volume_at(proofs: Proofs, tool: Tool, seam: f64, pose: Pose, size: &Size) -> f64 {
    let what = format!("{proofs:?}, seam {seam}, {pose:?}");
    run(proofs, |cx| {
        let b = ring(tool, seam, pose, cx);
        outer_blended(&b, pose, size, &what, cx)
    })
}

/// The turned ring's body is the one with the seam at 90 degrees.
fn same_at(tool: Tool, pose: Pose, size: &Size, seams: &[f64]) {
    // a sampled strip, at most 60 mm^2, is known to the resolution of 1e-5 mm across it
    for (proofs, within) in [(Proofs::Prove, 1e-5), (Proofs::Sample, 6e-4)] {
        let away = volume_at(proofs, tool, 90.0, pose, size);
        for &seam in seams {
            let v = volume_at(proofs, tool, seam, pose, size);
            assert!(
                (v - away).abs() < within,
                "{proofs:?}, seam {seam}, {pose:?}: {v} for {away}"
            );
        }
    }
}

/// The edge is a circle about 8.8 degrees to each side, its round's rail about 12: both seams part
/// the edge up to 8 degrees, and from 9 to 11 the point they cross at lies in the band.
#[test]
fn a_round_goes_on_over_the_point_where_the_rings_seams_cross() {
    let seams = [0.0, 5.0, -8.0, 10.0];
    same_at(Tool::Pin, FLAT, &Size::Radius(mm(1.5)), &seams);
}

/// At 12 degrees the point lies just inside the chamfer's rail
/// (bug:ring-pin-chamfer-beside-where-the-seams-cross).
#[test]
fn a_chamfer_goes_on_over_the_point_where_the_rings_seams_cross() {
    let size = Size::Chamfer(Chamfer::Equal(mm(1.5)));
    same_at(Tool::Pin, FLAT, &size, &[0.0, -5.0, 12.0]);
}

#[test]
fn a_bores_mouth_goes_on_over_the_point_where_the_rings_seams_cross() {
    same_at(Tool::Bore, FLAT, &Size::Radius(mm(0.8)), &[0.0, 5.0, -9.0]);
}

/// The pin leaned: the rim's seam no longer runs through the middle of the edge.
#[test]
fn a_leaned_pins_round_goes_on_over_the_point_where_the_rings_seams_cross() {
    let pose = Pose { lean: 15.0, ..FLAT };
    let size = Size::Radius(mm(1.5));
    same_at(Tool::Pin, pose, &size, &[0.0, 5.0, -10.0]);
}

/// Both edges: the inner one's rail crosses the tube's seam twice, each time in the loop the seam
/// that goes with the outer band still holds together.
#[test]
fn both_rounds_go_on_where_the_outer_band_takes_the_point_the_rings_seams_cross_at() {
    let pose = Pose {
        inner: true,
        ..FLAT
    };
    same_at(Tool::Pin, pose, &Size::Radius(mm(1.5)), &[10.0]);
}

/// The inner and the outer edge asked for apart, whichever first, where the outer band takes the point
/// the seams cross at and where that point is inside the outer edge.
#[test]
fn both_edges_are_rounded_in_either_order() {
    let both = Pose {
        inner: true,
        ..FLAT
    };
    let size = Size::Radius(mm(1.5));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let away = volume_at(proofs, Tool::Pin, 90.0, both, &size);
        for seam in [0.0, 5.0, 10.0] {
            run(proofs, |cx| {
                let b = ring(Tool::Pin, seam, FLAT, cx);
                let far = outer(&b, FLAT, &size);
                let mut near = outer(&b, both, &size);
                near.edges.retain(|e| !far.edges.contains(e));
                assert!(!near.edges.is_empty() && !far.edges.is_empty());
                let mut asks = [far, near];
                for _ in 0..2 {
                    let v = blended(&b, &asks, &format!("{proofs:?}, seam {seam}"), cx);
                    assert!((v - away).abs() < 6e-4, "{seam}: {v} for {away}");
                    asks.reverse();
                }
            });
        }
    }
}

/// The ring's seams each in three pieces, a vertex of the seam alone near each end or well inside: a
/// seam in pieces whose far end is in the band too isn't one to keep from that end, and ends where the
/// one in one piece does. At 10 degrees the short piece that goes with the band is in pieces as well.
#[test]
fn a_ring_s_seams_in_pieces_change_nothing() {
    let size = Size::Radius(mm(1.5));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let away = volume_at(proofs, Tool::Pin, 90.0, FLAT, &size);
        for seam in [0.0, 5.0, 10.0] {
            for part in [0.004, 0.3] {
                run(proofs, |cx| {
                    let mut b = ring(Tool::Pin, seam, FLAT, cx);
                    let seams = open_seams(&b);
                    assert!(seams.len() >= 2, "{seam}: {seams:?}");
                    for e in seams {
                        let EdgeShape::Curve { interval, .. } = b.edge(e).unwrap().shape() else {
                            panic!("{e:?}");
                        };
                        let [lo, hi] =
                            [part, 1.0 - part].map(|k| interval.min() + k * interval.length());
                        // the later one first: the edge keeps its start and its name
                        let once = scx_local::split_edge(&b, e, hi, cx).unwrap().done.body;
                        b = scx_local::split_edge(&once, e, lo, cx).unwrap().done.body;
                    }
                    let what = format!("{proofs:?}, seam {seam}, split at {part}");
                    let v = outer_blended(&b, FLAT, &size, &what, cx);
                    assert!((v - away).abs() < 6e-4, "{what}: {v} for {away}");
                });
            }
        }
    }
}

/// The seams of the ring that run from one vertex to another.
fn open_seams(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let on: Vec<_> = e.fins().map(|f| f.face).collect();
            let ring = |f| {
                let of = b.face(f).unwrap();
                matches!(of.surface(), scx_surface::Surface::Torus(_))
            };
            e.ends()[0] != e.ends()[1] && matches!(on[..], [a, b] if a == b && ring(a))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The pin 5 up, which meets the ring in one edge over the tube's top: both seams run into the
/// band, and at 5 degrees the point they cross at stays just outside it. All four of the seams' ways
/// from there to the band would part the ring's face in two: one is left out.
#[test]
fn a_raised_pins_round_goes_on_beside_the_point_where_the_rings_seams_cross() {
    let pose = Pose {
        up: 5.0,
        inner: true,
        ..FLAT
    };
    let size = Size::Radius(mm(1.5));
    same_at(Tool::Pin, pose, &size, &[0.0, 5.0, -10.0]);
}

/// The point in the band, where a piece goes whole and what is left is cut across the band: a balance
/// too short for it says so, wherever it ends, and is never told as a seam that is not decided. A stop
/// is told as one.
#[test]
fn a_short_balance_over_the_point_where_the_rings_seams_cross_is_told_as_one() {
    let (doc, size) = (Document::default(), Size::Radius(mm(1.5)));
    let run = |body: Option<&Brep>, limit: u64, stop: &Stop| {
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_budget(limit);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let Some(b) = body else {
            return Ok((ring(Tool::Pin, 10.0, FLAT, &mut cx), 0));
        };
        let ask = [outer(b, FLAT, &size)];
        blend_with(b, &ask, &BlendOptions::default(), &mut cx)
            .map(|b| (b.done.body, b.done.report.work))
            .map_err(|e| e.kind())
    };
    let go = Stop::new();
    let (body, _) = run(None, u64::MAX, &go).unwrap();
    let (_, work) = run(Some(&body), u64::MAX, &go).unwrap();
    for k in 0..12 {
        let short = run(Some(&body), work * k / 12, &go).map(|b| b.1);
        assert_eq!(short, Err(ErrorKind::Exhausted), "{k} of 12 of {work}");
    }
    let stop = Stop::new();
    stop.set();
    let stopped = run(Some(&body), u64::MAX, &stop).map(|b| b.1);
    assert_eq!(stopped, Err(ErrorKind::Cancelled));
}
