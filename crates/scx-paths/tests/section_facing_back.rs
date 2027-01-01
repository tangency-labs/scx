// Written for solidcorex. Apache-2.0.
//! A section that reaches past the centre of a bend is swept alike whichever way its plane faces:
//! the legs and the bends keep its height.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{PathFrame, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSeg, PointPath, sweep_point_path};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn p(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

fn line(a: Point3, b: Point3) -> PathSeg {
    PathSeg::Line { a, b }
}

fn half(a: Point3, centre: Point3) -> PathSeg {
    PathSeg::Arc {
        a,
        centre,
        axis: Vec3::Z,
        angle: PI,
    }
}

/// Lines 40 long at y = 0 and y = 30, half circles of radius 15 between them.
fn slot() -> Vec<PathSeg> {
    vec![
        line(p(0.0, 0.0), p(40.0, 0.0)),
        half(p(40.0, 0.0), p(40.0, 15.0)),
        line(p(40.0, 30.0), p(0.0, 30.0)),
        half(p(0.0, 30.0), p(0.0, 15.0)),
    ]
}

/// `segs` from each of their starts, forward and then backward.
fn listings(segs: &[PathSeg]) -> Vec<Vec<PathSeg>> {
    let back: Vec<PathSeg> = segs.iter().rev().map(PathSeg::reversed).collect();
    let mut out = Vec::new();
    for way in [segs.to_vec(), back] {
        for k in 0..way.len() {
            let mut w = way.clone();
            w.rotate_left(k);
            out.push(w);
        }
    }
    out
}

/// The corners of the section: y from `lo` to `hi`, a step in it, so that no mirror maps it onto
/// itself: full width up to z = 1, its half nearer `lo` up to z = 4.
fn stepped(lo: f64, hi: f64) -> Vec<[f64; 2]> {
    let mid = 0.5 * (lo + hi);
    vec![
        [lo, 0.0],
        [hi, 0.0],
        [hi, 1.0],
        [mid, 1.0],
        [mid, 4.0],
        [lo, 4.0],
    ]
}

fn bar(lo: f64, hi: f64) -> Vec<[f64; 2]> {
    vec![[lo, 0.0], [hi, 0.0], [hi, 4.0], [lo, 4.0]]
}

/// The section with corners `(y, z)` in the plane `x = at`, facing along +x or -x, swept along
/// `segs`.
fn swept(
    segs: &[PathSeg],
    yz: &[[f64; 2]],
    (at, on): (f64, bool),
    proofs: Proofs,
) -> Result<Brep, String> {
    let doc = Document::default();
    // facing on: x along +y, y along +z; facing back: x along -y
    let side = if on { 1.0 } else { -1.0 };
    let plane = Frame::new(p(at, 0.0), Vec3::X * side, Vec3::Y * side).unwrap();
    let mut c: Vec<Point2> = yz.iter().map(|q| Point2::new(q[0] * side, q[1])).collect();
    if !on {
        c.reverse();
    }
    let outline = c
        .iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let path = PointPath {
        pieces: vec![PathPiece::Segs(segs.to_vec())],
    };
    let frame = PathFrame::Shaped(Shape::PLAIN);
    sweep_point_path(
        &region,
        &plane,
        &path,
        &frame,
        &mut cx,
        &mut Budget::unlimited(),
    )
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"))
}

/// The body's volume and the least and greatest height of its corners, its full check clean.
fn measured(b: &Brep) -> (f64, [f64; 2]) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let found = scx_check::check(b, &mut plain.cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    loose(b)
}

fn loose(b: &Brep) -> (f64, [f64; 2]) {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let z = b.vertices().fold([f64::MAX, f64::MIN], |[lo, hi], v| {
        let z = v.point().z;
        [lo.min(z), hi.max(z)]
    });
    (m.volume, z)
}

fn close(what: &str, (v, z): (f64, [f64; 2]), want: f64) {
    assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} for {want}");
    assert!(
        z[0].abs() <= 1e-9 && (z[1] - 4.0).abs() <= 1e-9,
        "{what}: heights {z:?}"
    );
}

/// The bar stands nearer the side y = 30, 30 - hi to 30 - lo in from it: the strip it sweeps along
/// both sides, and beyond each end a half disc round the centre. Forward the path runs to -x
/// there, so the bar's plane faces back along it.
#[test]
fn a_bar_past_a_slots_middle_is_swept_alike_both_ways_round() {
    for (lo, hi) in [(12.0, 20.0), (14.0, 22.0)] {
        let r: f64 = hi - 15.0;
        let want = 4.0 * (40.0 * 2.0 * r + PI * r * r);
        for (k, segs) in listings(&slot()).iter().enumerate() {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for on in [true, false] {
                    let b = swept(segs, &bar(lo, hi), (12.0, on), proofs).unwrap();
                    close(
                        &format!("{lo}..{hi} listing {k} {proofs:?} {on}"),
                        measured(&b),
                        want,
                    );
                }
            }
        }
    }
}

/// The path mirrored in y, so that its arcs turn the other way.
fn mirrored(segs: &[PathSeg]) -> Vec<PathSeg> {
    let m = |q: Point3| Point3::new(q.x, -q.y, q.z);
    segs.iter()
        .map(|s| match s {
            PathSeg::Line { a, b } => line(m(*a), m(*b)),
            PathSeg::Arc {
                a,
                centre,
                axis,
                angle,
            } => PathSeg::Arc {
                a: m(*a),
                centre: m(*centre),
                axis: *axis,
                angle: -*angle,
            },
            _ => panic!("lines and arcs only"),
        })
        .collect()
}

/// What a path of the table is.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    /// A line into a half turn.
    Open,
    /// That, with a line 20 long before it round a square corner.
    Cornered,
    /// The slot.
    Closed,
}

/// What a layer of the section from `lo` to `hi` in from the line y = 0 sweeps, by hand: along the
/// line (both lines, as one strip where theirs overlap) and, by Pappus, round each half turn the
/// part of it short of the centre. What is past the centre turns back within the strips.
fn layer(lo: f64, hi: f64, kind: Kind) -> f64 {
    assert!(lo + hi <= 30.0, "the far part turns within the strips");
    let (out, inner) = (15.0 - lo, (15.0 - hi).max(0.0));
    let half_ring = 0.5 * PI * (out * out - inner * inner);
    match kind {
        Kind::Closed => 2.0 * (40.0 * (hi.min(15.0) - lo) + half_ring),
        Kind::Open => 40.0 * (hi - lo) + half_ring,
        // at the corner both lines run on by as much as they stand out from it
        Kind::Cornered => 60.0 * (hi - lo) + (hi * hi - lo * lo) + half_ring,
    }
}

/// The least and greatest height of each face round a bend, by its corners.
fn round_the_bends(b: &Brep) -> Vec<[f64; 2]> {
    b.faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .fold([f64::MAX, f64::MIN], |[lo, hi], u| {
                    let z = u.start().point().z;
                    [lo.min(z), hi.max(z)]
                })
        })
        .collect()
}

/// Every path of the table, both ways along it, its arcs turning both ways, the last flag saying
/// so.
fn paths() -> Vec<(String, Vec<PathSeg>, Kind, bool)> {
    let open: Vec<PathSeg> = slot().into_iter().take(2).collect();
    let mut cornered = vec![line(p(0.0, -20.0), p(0.0, 0.0))];
    cornered.extend(open.clone());
    let mut out = Vec::new();
    for (name, segs, kind) in [
        ("open", open, Kind::Open),
        ("cornered", cornered, Kind::Cornered),
        ("closed", slot(), Kind::Closed),
    ] {
        for turned in [false, true] {
            let way = if turned {
                mirrored(&segs)
            } else {
                segs.clone()
            };
            let back: Vec<PathSeg> = way.iter().rev().map(PathSeg::reversed).collect();
            out.push((format!("{name} turned {turned} forward"), way, kind, turned));
            out.push((
                format!("{name} turned {turned} backward"),
                back,
                kind,
                turned,
            ));
        }
    }
    out
}

/// Outside the path, inside it short of the bends' centre, and past the centre by 3 up to z = 1
/// and short of it above.
const PLACES: [(f64, f64); 3] = [(-6.0, -1.0), (2.0, 10.0), (9.0, 18.0)];

/// A section 12 along the line, facing along the path or back, on either side of it, reaching past
/// the bends' centre or not: one body, its volume the pieces' by hand, each face round a bend
/// between the heights the section has there.
#[test]
fn a_section_facing_back_sweeps_what_it_sweeps_facing_on() {
    for (name, segs, kind, turned) in paths() {
        for (lo, hi) in PLACES {
            let mid = 0.5 * (lo + hi);
            let want = layer(lo, hi, kind) + 3.0 * layer(lo, mid, kind);
            let mut yz = stepped(lo, hi);
            if turned {
                yz = yz.iter().rev().map(|q| [-q[0], q[1]]).collect();
            }
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for on in [true, false] {
                    let what = format!("{name} {lo}..{hi} {proofs:?} along +x {on}");
                    let made = swept(&segs, &yz, (12.0, on), proofs);
                    // the gap left: along a smooth open path a section facing back takes the
                    // procedural walls, which refuse one past a bend's centre by name
                    let back = name.ends_with("forward") != on;
                    if kind == Kind::Open && back && hi > 15.0 {
                        let e = made.err().unwrap_or_default();
                        assert!(e.contains("Crossing"), "{what}: {e}");
                        continue;
                    }
                    let b = made.unwrap_or_else(|e| {
                        panic!("{what}: {e}");
                    });
                    // the procedural walls are not what is tested here, and their full check is slow
                    let sizes = if kind == Kind::Open && back {
                        loose(&b)
                    } else {
                        measured(&b)
                    };
                    close(&what, sizes, want);
                    let round = round_the_bends(&b);
                    assert!(!round.is_empty(), "{what}");
                    for [z0, z1] in round {
                        let of = |a: f64, b: f64| (z0 - a).abs() <= 1e-9 && (z1 - b).abs() <= 1e-9;
                        assert!(
                            of(0.0, 1.0)
                                || of(1.0, 4.0)
                                || of(0.0, 4.0)
                                || [0.0, 1.0, 4.0].iter().any(|&h| of(h, h)),
                            "{what}: a face round a bend from z = {z0} to {z1}"
                        );
                    }
                }
            }
        }
    }
}
