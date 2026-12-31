// Written for solidcorex. Apache-2.0.
//! Closed rims: a flat plate and a round wall that stands on it, stitched within a gap wider
//! than coincidence, where the rim of either is an exact circle or ellipse or a closed spline
//! that follows one.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_check::Scope;
use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs::fit::interpolate_periodic;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{StitchError, Stitched, Want, stitch_within};
use scx_surface::{Cylinder, Plane, Surface};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// The frame at height `z`, its x axis turned by `turn` about +Z.
fn frame(z: f64, turn: f64) -> Frame {
    let x = Vec3::new(turn.cos(), turn.sin(), 0.0);
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, x).unwrap()
}

/// A closed outline about +Z that starts at the angle `start`.
#[derive(Clone, Copy, Debug)]
enum Rim {
    Circle {
        r: f64,
        start: f64,
    },
    Ellipse {
        a: f64,
        b: f64,
    },
    /// The closed cubic through `n` points of the ellipse `a`, `b`, each `off` outside it, the
    /// points spaced unevenly by the share `skew`.
    Spline {
        a: f64,
        b: f64,
        off: f64,
        n: usize,
        start: f64,
        skew: f64,
    },
}

fn round(r: f64, start: f64) -> Rim {
    Rim::Circle { r, start }
}

fn spline(r: f64, off: f64, n: usize, start: f64) -> Rim {
    Rim::Spline {
        a: r,
        b: r,
        off,
        n,
        start,
        skew: 0.0,
    }
}

impl Rim {
    /// Its curve at the height `z`, and the interval once round.
    fn curve(self, z: f64) -> (Curve, Extent1d) {
        match self {
            Self::Circle { r, start } => (
                Curve::Circle(Circle::new(frame(z, start), mm(r), Sense::Forward).unwrap()),
                Extent1d::new(0.0, TAU).unwrap(),
            ),
            Self::Ellipse { a, b } => (
                Curve::Ellipse(Ellipse::new(frame(z, 0.0), mm(a), mm(b), Sense::Forward).unwrap()),
                Extent1d::new(0.0, TAU).unwrap(),
            ),
            Self::Spline {
                a,
                b,
                off,
                n,
                start,
                skew,
            } => {
                let share = |k: usize| k as f64 / n as f64;
                let data: Vec<[f64; 3]> = (0..n)
                    .map(|k| {
                        let s = share(k);
                        let t = start + TAU * (s + skew * (TAU * s).sin() / TAU);
                        let (nx, ny) = (b * t.cos(), a * t.sin());
                        let l = nx.hypot(ny);
                        [a * t.cos() + off * nx / l, b * t.sin() + off * ny / l, z]
                    })
                    .collect();
                let ts: Vec<f64> = (0..=n).map(share).collect();
                let c = interpolate_periodic(&data, &ts, 3)
                    .unwrap()
                    .into_curve()
                    .unwrap();
                let on = c.domain();
                (Curve::Nurbs(Arc::new(c)), on)
            }
        }
    }
}

/// The edges of `curve` over `on`, cut at the shares `cuts` of it.
fn edges(d: &mut Draft, curve: &Curve, on: Extent1d, cuts: &[f64]) -> Vec<EdgeId> {
    let mut ts = vec![on.min()];
    ts.extend(cuts.iter().map(|s| on.min() + s * (on.max() - on.min())));
    let vs: Vec<_> = ts
        .iter()
        .map(|&t| d.add_vertex(VertexRecord::new(curve.point(t))).unwrap())
        .collect();
    ts.push(on.max());
    (0..vs.len())
        .map(|i| {
            let shape = EdgeShape::Curve {
                curve: curve.clone(),
                interval: Extent1d::new(ts[i], ts[i + 1]).unwrap(),
            };
            d.add_edge(EdgeGeom::new(shape, [vs[i], vs[(i + 1) % vs.len()]]))
                .unwrap()
        })
        .collect()
}

fn uses(edges: &[EdgeId], sense: Sense) -> Vec<EdgeUse> {
    let one = |&e: &EdgeId| EdgeUse::new(e, sense, UseGeom::Point(Point2::ORIGIN));
    match sense {
        Sense::Forward => edges.iter().map(one).collect(),
        Sense::Reversed => edges.iter().rev().map(one).collect(),
    }
}

fn face(d: &mut Draft, surface: Surface, loops: Vec<LoopRecord>) {
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let f = d
        .add_face(FaceRecord::new(surface, [shell, shell], loops))
        .unwrap();
    d.write_pcurves(f, &Document::default()).unwrap();
}

/// The flat plate at the height `z` inside `rim`, its rim cut at `cuts`.
fn plate(rim: Rim, z: f64, cuts: &[f64]) -> Brep {
    let mut d = Draft::new();
    let (c, on) = rim.curve(z);
    let es = edges(&mut d, &c, on, cuts);
    let plane = Surface::Plane(Plane::new(frame(z, 0.0)));
    face(
        &mut d,
        plane,
        vec![LoopRecord::new(uses(&es, Sense::Forward))],
    );
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The wall straight up from `rim` between two heights, its seam where the rim starts.
fn wall(rim: Rim, [z0, z1]: [f64; 2], cuts: &[f64]) -> Brep {
    let mut d = Draft::new();
    let ((low, on), (high, _)) = (rim.curve(z0), rim.curve(z1));
    let surface = match (&rim, &low, &high) {
        (Rim::Circle { r, start }, ..) => {
            Surface::Cylinder(Cylinder::new(frame(z0, *start), mm(*r), Sense::Forward).unwrap())
        }
        (_, Curve::Nurbs(l), Curve::Nurbs(h)) => {
            let net = l
                .points()
                .iter()
                .zip(h.points())
                .flat_map(|(p, q)| [*p, *q])
                .collect();
            let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = Net::new(l.points().len(), 2, net).unwrap();
            let s = NurbsSurface::new(l.knot_vector().clone(), up, net, None).unwrap();
            Surface::Nurbs(Arc::new(s))
        }
        _ => panic!("no wall on {rim:?}"),
    };
    let foot = edges(&mut d, &low, on, cuts);
    let top = edges(&mut d, &high, on, &[]);
    let start = |d: &Draft, e: EdgeId| d.edge(e).unwrap().start().unwrap().id();
    let ends = [start(&d, foot[0]), start(&d, top[0])];
    let (p, q) = (low.point(on.min()), high.point(on.min()));
    let shape = EdgeShape::Curve {
        curve: Curve::Line(Line::new(p, q - p).unwrap()),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    let seam = [d.add_edge(EdgeGeom::new(shape, ends)).unwrap()];
    let mut round = uses(&foot, Sense::Forward);
    round.extend(uses(&seam, Sense::Forward));
    round.extend(uses(&top, Sense::Reversed));
    round.extend(uses(&seam, Sense::Reversed));
    face(&mut d, surface, vec![LoopRecord::new(round)]);
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn sewn(sheets: &[&Brep], gap: f64, proofs: Proofs) -> Result<Stitched, StitchError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_proofs(proofs);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch_within(sheets, mm(gap), Want::Sheets, &mut cx)
}

fn area(b: &Brep) -> f64 {
    let e = scx_mass::area(
        b,
        RelAccuracy::new(1e-7).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    e.unwrap().value
}

/// `sheets` sewn within 1e-4 in both orders by each of `proofs`: `rims` joined edges, each gap
/// reported no smaller than `apart`, how far the two rims really lie apart, and a kept circle or
/// ellipse recorded as standing off the spline wall by that and no more than the fit adds to it;
/// the area `truth`; and nothing for the full check to find.
fn holds(what: &str, sheets: &[&Brep], proofs: &[Proofs], rims: usize, apart: f64, truth: f64) {
    for &proofs in proofs {
        for back in [false, true] {
            let mut order = sheets.to_vec();
            if back {
                order.reverse();
            }
            let what = format!("{what}, {proofs:?}, back {back}");
            let got = sewn(&order, 1e-4, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            let body = &got.done.body;
            assert_eq!(body.faces().count(), sheets.len(), "{what}");
            assert_eq!(got.report.joined.len(), rims, "{what}: {:?}", got.report);
            assert!(got.report.left.is_empty(), "{what}: {:?}", got.report.left);
            for j in &got.report.joined {
                let gap = j.gap.mm();
                assert!(
                    (apart - 1e-12..apart + 2e-6).contains(&gap),
                    "{what}: {gap:e}"
                );
                let edge = body.edge(j.edge).unwrap();
                let far = edge.accuracy().map_or(0.0, |r| r.acc.length().mm());
                let EdgeShape::Curve { curve, .. } = edge.shape() else {
                    panic!("{what}: a joined edge with no curve")
                };
                if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                    // the fit's own aim is half the zone of 1e-5
                    assert!((apart..apart + 6e-6).contains(&far), "{what}: {far:e}");
                } else {
                    assert!(far < apart + 6e-6, "{what}: {far:e}");
                }
            }
            let area = area(body);
            // the wall round a rim that far out is longer by TAU of it, and a disc trimmed there
            // larger by its own rim's length
            let off = apart * (TAU * 5.0 + TAU * 3.0) + 1e-5;
            assert!((area - truth).abs() < off, "{what}: {area} for {truth}");
            let doc = Document::default();
            let mut plain = scx_brep::op::PlainCx::new();
            let found = scx_check::check(body, &mut plain.cx(&doc), Scope::Full).unwrap();
            assert!(
                found.is_clean(),
                "{what}: {:?} {:?}",
                found.list,
                found.undecided
            );
        }
    }
}

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const SAMPLE: [Proofs; 1] = [Proofs::Sample];
/// The heights of the walls.
const UP: [f64; 2] = [0.0, 5.0];
/// The area of a disc of radius 2 and a wall 5 high round it.
const CUP: f64 = PI * 4.0 + TAU * 2.0 * 5.0;

/// The largest distance of the closed spline round the circle of radius `r` from that circle.
fn off_circle(rim: Rim, r: f64) -> f64 {
    let (c, on) = rim.curve(0.0);
    (0..=9_600)
        .map(|k| c.point(on.min() + f64::from(k) / 9_600.0 * (on.max() - on.min())))
        .map(|p| (p.x.hypot(p.y) - r).abs())
        .fold(0.0, f64::max)
}

/// A disc and a wall whose foot is one closed spline round the disc's edge, joined along one edge
/// where both start at one place. Past 2e-5 it was refused where the join kept the circle.
#[test]
fn a_disc_and_a_wall_on_a_closed_spline_are_one_sheet() {
    let disc = plate(round(2.0, 0.0), 0.0, &[]);
    for (off, proofs) in [
        (-1e-5, &SAMPLE[..]),
        (-3e-5, &BOTH),
        (-9e-5, &SAMPLE),
        (9e-5, &SAMPLE),
    ] {
        let rim = spline(2.0, off, 48, 0.0);
        let foot = wall(rim, UP, &[]);
        holds(
            &format!("{off:e}"),
            &[&disc, &foot],
            proofs,
            1,
            off_circle(rim, 2.0),
            CUP,
        );
    }
}

/// The spline's seam stays where it is: the rim is cut there and where the circle starts.
#[test]
fn a_spline_foot_is_joined_wherever_it_starts() {
    let disc = plate(round(2.0, 0.0), 0.0, &[]);
    for start in [0.6131, 1.226, PI / 2.0, 1.9, PI, 5.0] {
        for off in [-3e-5, 9e-5] {
            let rim = spline(2.0, off, 48, start);
            let foot = wall(rim, UP, &[]);
            let what = format!("start {start}, {off:e}");
            holds(
                &what,
                &[&disc, &foot],
                &SAMPLE,
                2,
                off_circle(rim, 2.0),
                CUP,
            );
        }
    }
}

/// A foot farther off than the gap asked for is left open.
#[test]
fn a_spline_foot_past_the_gap_stays_open() {
    let disc = plate(round(2.0, 0.0), 0.0, &[]);
    for start in [0.0, 0.6131] {
        for off in [-1.05e-4, 1.05e-4] {
            let foot = wall(spline(2.0, off, 48, start), UP, &[]);
            for proofs in BOTH {
                let got = sewn(&[&disc, &foot], 1e-4, proofs).unwrap();
                assert!(got.report.joined.is_empty(), "{start} {off:e} {proofs:?}");
                assert_eq!(scx_stitch::open_edges(&got.done.body).len(), 3);
            }
        }
    }
}

/// Rims cut in pieces, two splines of unlike knots, ellipses, and a wall on a wall.
#[test]
fn other_closed_rims_are_joined_alike() {
    let circle = round(2.0, 0.0);
    let inside = |start| spline(2.0, -3e-5, 48, start);
    let apart = off_circle(inside(0.0), 2.0);
    let cut = plate(circle, 0.0, &[0.3, 0.7]);
    holds(
        "disc in 3",
        &[&cut, &wall(inside(0.0), UP, &[])],
        &SAMPLE,
        3,
        apart,
        CUP,
    );
    let pieces = wall(inside(0.6131), UP, &[0.21, 0.6]);
    holds(
        "wall in 3",
        &[&plate(circle, 0.0, &[]), &pieces],
        &SAMPLE,
        4,
        apart,
        CUP,
    );

    let skewed = |off, n, start, skew| Rim::Spline {
        a: 2.0,
        b: 2.0,
        off,
        n,
        start,
        skew,
    };
    let (disc, foot) = (skewed(0.0, 90, 1.9, 0.4), skewed(-3e-5, 80, 0.6131, -0.3));
    let sheets = [&plate(disc, 0.0, &[]), &wall(foot, UP, &[])];
    holds("two splines", &sheets, &SAMPLE, 2, 3e-5, CUP);

    let below = wall(circle, [-5.0, 0.0], &[]);
    let tube = TAU * 2.0 * 10.0;
    holds(
        "wall on a wall",
        &[&below, &wall(inside(1.9), UP, &[])],
        &SAMPLE,
        2,
        apart,
        tube,
    );

    let (a, b) = (3.0, 2.0);
    let oval = plate(Rim::Ellipse { a, b }, 0.0, &[]);
    for start in [0.0, 1.0] {
        let foot = wall(
            Rim::Spline {
                a,
                b,
                off: -3e-5,
                n: 96,
                start,
                skew: 0.0,
            },
            UP,
            &[],
        );
        // Ramanujan's second series for the length round an ellipse, far closer than the area is read
        let h = ((a - b) / (a + b)).powi(2);
        let round = PI * (a + b) * (1.0 + 3.0 * h / (10.0 + (4.0 - 3.0 * h).sqrt()));
        let rims = if start == 0.0 { 1 } else { 2 };
        let truth = PI * a * b + round * 5.0;
        holds(
            &format!("oval {start}"),
            &[&oval, &foot],
            &SAMPLE,
            rims,
            3e-5,
            truth,
        );
    }
}

/// Two discs 3e-4 apart under one wall: only the one within the gap is joined, and a disc on each
/// end closes the wall.
#[test]
fn a_foot_near_two_rims_is_joined_to_its_own() {
    let circle = round(2.0, 0.0);
    let foot = wall(spline(2.0, -3e-5, 48, 0.0), UP, &[]);
    let [disc, under, lid] = [0.0, -3e-4, 5.0].map(|z| plate(circle, z, &[]));
    for order in [
        [&disc, &under, &foot],
        [&foot, &under, &disc],
        [&under, &foot, &disc],
    ] {
        let got = sewn(&order, 1e-4, Proofs::Sample).unwrap();
        assert_eq!(got.report.joined.len(), 1);
        let edge = got.done.body.edge(got.report.joined[0].edge).unwrap();
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            panic!()
        };
        assert!(curve.point(0.0).z.abs() < 1e-12);
        assert_eq!(scx_stitch::open_edges(&got.done.body).len(), 2);
    }
    let apart = off_circle(spline(2.0, -3e-5, 48, 0.0), 2.0);
    let truth = CUP + PI * 4.0;
    holds(
        "a disc on each end",
        &[&disc, &foot, &lid],
        &SAMPLE,
        2,
        apart,
        truth,
    );
}
