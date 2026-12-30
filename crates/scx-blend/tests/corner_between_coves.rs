// Written for solidcorex. Apache-2.0.
//! The upright inner corner of a drum and a pad on it, rounded between two coves (issue 2599). The
//! drum is 20 high, the pad stands on it from 5 to 15, and coves of radius 5 on the pad's top and
//! bottom edge reach the drum's own rims at 0 and 20. The round in the corner takes the pad's end
//! face up to the coves, so each rim runs on over its cove past the corner it ended at, to the
//! round's own rail.
//!
//! The rim's image on a spline drum's cove is a cubic fitted up to the corner. Read on past it, it
//! left the rim, 1.1e-5 at radius 3 and 9e-5 at 6, and those were refused; below that it was off by
//! up to 6.8e-6 and built. It is fitted again over the longer rim.
//!
//! **Truth.** The ball's centre is the round's radius from both walls, so the round's section is the
//! same at every height: what the drum, the pad's wall and the ball's circle leave between them. A
//! cove leaves free of it, at the distance `s` from the drum, all but the last
//! `sqrt(25 - (5 - s)^2)` next to its rim, so the volume added is `h(s) = 20 - 2 sqrt(10 s - s^2)`
//! over the section: Gauss-Legendre along the drum and its normals, outside the kernel.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::Curve2;
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The drum's outline: cubic pieces, points `3k` to `3k + 3`, closed.
const DRUM: [[f64; 2]; 19] = [
    [0.0, 21.0],
    [-6.082401835863912, 20.863968180721056],
    [-11.752001846999498, 15.605437899912292],
    [-14.0, 9.0],
    [-17.239357217149237, -0.5184121503623],
    [-13.37385881122974, -12.833638356863108],
    [-5.0, -16.0],
    [1.5700639443264803, -18.484302510375976],
    [10.915406262885213, -15.336702579772098],
    [15.925246586984652, -9.557662088233311],
    [17.36368525494547, -7.898368623978045],
    [18.44470765089786, -6.022140724793899],
    [19.0, -4.0],
    [21.079145146075202, 3.5713704311508643],
    [15.787924598378646, 13.188336107615406],
    [8.82211000282008, 17.989618383579216],
    [6.02829194268379, 19.915295409630517],
    [2.965095983001432, 21.066313836505525],
    [0.0, 21.0],
];

/// The pad's outer outline, from one corner on the drum to the other.
const PAD: [[f64; 2]; 10] = [
    [15.925246586984652, -9.557662088233311],
    [22.336631872359902, -7.860717903106769],
    [30.79735266425467, -2.089038941669896],
    [32.609865324267766, 3.150435316003558],
    [35.41203497798027, 11.25073502158151],
    [22.323931548031304, 18.078980978021455],
    [10.868396966527197, 18.066324529285236],
    [10.176883019324636, 18.065560522091953],
    [9.491318054352107, 18.03986867991975],
    [8.82211000282008, 17.989618383579216],
];

/// The cubic pieces on the points `p`, three to a piece and the last.
fn cubics(p: &[[f64; 2]]) -> Vec<Segment> {
    (0..p.len() / 3)
        .map(|k| {
            let q = |i: usize| Point2::from(p[3 * k + i]);
            Segment::cubic(q(0), q(1), q(2), q(3))
        })
        .collect()
}

/// The prism on `segs` between two heights, one wall from each of `corners` to the next.
fn prism(segs: Vec<Segment>, corners: &[usize], [lo, hi]: [f64; 2]) -> Brep {
    let joins = vec![(0..segs.len()).map(|i| !corners.contains(&i)).collect()];
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    let up = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(Proofs::Prove, |cx| {
        scx_make::extrude_joined(&region, &joins, &up, Span::new(mm(lo), mm(hi)), cx)
    })
    .unwrap()
    .body
}

/// The edge of `b` nearest to `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::from_array(p);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for i in 0..=2000 {
            let q = curve.point(interval.min() + interval.length() * f64::from(i) / 2000.0);
            let d = (q - p).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 0.05, "nearest {best:?}");
    best.1.unwrap()
}

/// `b` with the edges nearest to `at` rounded by `r`.
fn round(b: &Brep, at: &[[f64; 3]], r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: at.iter().map(|&p| edge_at(b, p)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(proofs, |cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

/// The closed outline `segs` begun at its segment `i`, or where that one is `t` of the way along.
fn begun_at(mut segs: Vec<Segment>, (i, t): (usize, f64)) -> Vec<Segment> {
    if t > 0.0 {
        let Segment::Cubic { start, c1, c2, end } = segs[i] else {
            panic!("a cubic outline");
        };
        let mix = |a: Point2, b: Point2| Point2::new(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y));
        let (a, b, c) = (mix(start, c1), mix(c1, c2), mix(c2, end));
        let (d, e) = (mix(a, b), mix(b, c));
        let m = mix(d, e);
        segs[i] = Segment::cubic(m, e, c, end);
        segs.insert(i, Segment::cubic(start, a, d, m));
        segs.rotate_left(i + 1);
    } else {
        segs.rotate_left(i);
    }
    segs
}

/// The spline drum, its seam at `seam` of its outline, with the pad on it.
fn joined(proofs: Proofs, seam: (usize, f64)) -> Brep {
    let drum = prism(begun_at(cubics(&DRUM), seam), &[0], [0.0, 20.0]);
    let mut outline = cubics(&PAD);
    let mut back = DRUM[9..=15].to_vec();
    back.reverse();
    outline.extend(cubics(&back));
    let pad = prism(outline, &[0, 3], [5.0, 15.0]);
    with_cx(proofs, |cx| {
        scx_boolean::boolean(&drum, &pad, scx_boolean::BooleanOp::Union, cx)
    })
    .unwrap()
    .body
}

/// The points the rounded edges are found by: on the pad's bottom and top edge along the drum, and on
/// the corner.
const COVES: [[f64; 3]; 2] = [[18.363287, 5.445379, 5.0], [18.363287, 5.445379, 15.0]];
const CORNER: [f64; 3] = [8.82211, 17.989618, 10.0];

/// The volume a round of each radius adds in the corner of the spline drum (module docs).
const ADDED: [(f64, f64); 7] = [
    (1.0, 0.235128),
    (2.0, 0.843988),
    (2.5, 1.254227),
    (3.0, 1.721039),
    (4.0, 2.791278),
    (5.0, 3.999318),
    (6.0, 5.303549),
];

/// `b` is a solid without a finding, by the full check under `proofs`.
#[track_caller]
fn sound(b: &Brep, proofs: Proofs, what: &str) {
    let got = with_cx(proofs, |cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(got.class, Class::Solid, "{what}");
    assert!(got.list.is_empty(), "{what}: {:?}", got.list);
}

/// The images on `b`'s coves of the rims at 0 and 20: each with the interval of its use and how far
/// it stands from its rim at most, read at 1000 steps.
fn rims_on_coves(b: &Brep) -> Vec<(Curve2, [f64; 2], f64)> {
    let mut out = Vec::new();
    for f in b.faces() {
        if !matches!(f.surface(), Surface::Procedural(_) | Surface::Torus(_)) {
            continue;
        }
        for u in f.uses() {
            let level = |z: f64| z.abs() < 1e-6 || (z - 20.0).abs() < 1e-6;
            if !u
                .edge()
                .ends()
                .iter()
                .all(|v| level(b.vertex(*v).unwrap().point().z))
            {
                continue;
            }
            let EdgeShape::Curve { curve, .. } = u.edge().shape() else {
                panic!("a rim has a curve");
            };
            let UseGeom::Pcurve {
                curve: on,
                interval,
            } = u.geom()
            else {
                panic!("a rim has an image on its cove");
            };
            if !level(curve.point(interval.mid()).z) {
                continue;
            }
            let off = (0..=1000).fold(0.0_f64, |off, i| {
                let t = interval.min() + interval.length() * f64::from(i) / 1000.0;
                off.max((f.surface().point(on.point(t)) - curve.point(t)).length())
            });
            out.push((on.clone(), [interval.min(), interval.max()], off));
        }
    }
    out
}

/// The corner of the spline drum rounded by the `radii` between coves made under `coves`: each builds
/// under both proofs with its true volume, sound, and its rims' images are fitted as far as the rims
/// go and hold them all along as well as the coves' own did.
fn rounds_between_coves(coves: Proofs, seam: (usize, f64), radii: &[f64]) {
    let coved = round(&joined(coves, seam), &COVES, 5.0, coves).unwrap();
    let before = vol(&coved);
    let held = rims_on_coves(&coved);
    assert!(!held.is_empty());
    let most = held.iter().fold(0.0_f64, |m, r| m.max(r.2));
    for (r, added) in ADDED.into_iter().filter(|a| radii.contains(&a.0)) {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("r {r}, {proofs:?} on coves under {coves:?}, seam {seam:?}");
            let got = round(&coved, &[CORNER], r, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            let v = vol(&got) - before;
            assert!((v - added).abs() < 5e-6, "{what}: added {v}, {added}");
            sound(&got, proofs, &what);
            let rims = rims_on_coves(&got);
            assert_eq!(rims.len(), held.len(), "{what}");
            for (on, [lo, hi], off) in rims {
                let Curve2::Nurbs(on) = on else {
                    panic!("{what}: a spline rim's image is fitted");
                };
                let d = on.domain();
                assert!(
                    d.min() <= lo && hi <= d.max(),
                    "{what}: {d:?} for {lo} to {hi}"
                );
                assert!(off <= 1.5 * most, "{what}: {off} off, {most} before");
            }
        }
    }
}

#[test]
fn a_corner_between_two_spline_coves_is_rounded() {
    let all = ADDED.map(|a| a.0);
    rounds_between_coves(Proofs::Prove, (0, 0.0), &all);
}

#[test]
fn a_corner_between_two_sampled_spline_coves_is_rounded() {
    let all = ADDED.map(|a| a.0);
    rounds_between_coves(Proofs::Sample, (0, 0.0), &all);
}

/// The drum's seam at each of its joints but the corner itself, one of them under the pad, at the
/// pad's other corner, halfway along the pad and a little past the round's end. A seam the round's
/// own end runs over is another refusal (rows `BL14h` and `BL16`).
#[test]
fn a_drums_seam_beside_the_corner_changes_nothing() {
    for seam in [(1, 0.0), (2, 0.0), (3, 0.0), (4, 0.0), (4, 0.5), (5, 0.3)] {
        rounds_between_coves(Proofs::Prove, seam, &[5.0]);
    }
}

/// A round drum with a flat-sided pad: its coves are tori, and a rim's image on one is an angle, the
/// rim's all along. It is run on as it is, to rounding, and nothing is fitted.
#[test]
fn a_rim_run_on_over_a_torus_cove_keeps_its_angle() {
    let p = Point2::new;
    let pad = [p(0.0, -12.0), p(40.0, -12.0), p(40.0, 12.0), p(0.0, 12.0)];
    let sides = (0..4).map(|i| Segment::line(pad[i], pad[(i + 1) % 4]));
    let pad = prism(sides.collect(), &[0, 1, 2, 3], [5.0, 15.0]);
    for seam in [1.2_f64, 3.0, 5.0] {
        let at = p(
            20.0 * scx_num::fmath::cos(seam),
            20.0 * scx_num::fmath::sin(seam),
        );
        let ring = Segment::circle_seamed_at(p(0.0, 0.0), 20.0, at, Sense::Forward).unwrap();
        let drum = prism(vec![ring], &[0], [0.0, 20.0]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let body = with_cx(proofs, |cx| {
                scx_boolean::boolean(&drum, &pad, scx_boolean::BooleanOp::Union, cx)
            })
            .unwrap()
            .body;
            let coves = [[20.0, 0.0, 5.0], [20.0, 0.0, 15.0]];
            let coved = round(&body, &coves, 5.0, proofs).unwrap();
            let before = vol(&coved);
            // the same integral over a circle and a line
            for (r, added) in [(1.0, 0.631978), (3.0, 4.813009), (5.0, 11.645066)] {
                let what = format!("r {r}, {proofs:?}, seam {seam}");
                let got = round(&coved, &[[16.0, 12.0, 10.0]], r, proofs).unwrap();
                let v = vol(&got) - before;
                assert!((v - added).abs() < 5e-6, "{what}: added {v}, {added}");
                sound(&got, proofs, &what);
                let rims = rims_on_coves(&got);
                assert!(!rims.is_empty(), "{what}");
                for (on, _, off) in rims {
                    assert!(matches!(on, Curve2::AngleLine(_)), "{what}: {on:?}");
                    assert!(off < 1e-12, "{what}: {off}");
                }
            }
        }
    }
}
