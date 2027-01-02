// Written for solidcorex. Apache-2.0.
//! A round opening whose rim is arcs in planes that tilt a little against each other, filled with
//! nothing asked but the rim (row PF12183).
//!
//! Known without a kernel, of a fill of a rim with two corners: it stays between the rim's heights,
//! it has less area than the two flat halves folded along the corners' chord, and more than the
//! disc below; the harmonic height over the disc stands at the mean of the rim's.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::Span;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_repair::{Continuity, Fill, Patched, RepairError, patch_loop};
use scx_stitch::open_edges;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}
fn prism(outline: Vec<Segment>, on: &Frame, high: f64) -> Brep {
    let region = Region::new(outline, vec![], Document::default().resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(high));
    under(Proofs::Prove, |cx| scx_make::extrude(&region, on, span, cx))
        .unwrap()
        .body
}
/// The rim's height over its two corners at the angle `a`: the slope times the distance from
/// their chord.
fn lift(r: f64, slope: f64, [from, to]: [f64; 2], a: f64) -> f64 {
    let (mid, half) = (0.5 * (from + to), 0.5 * (to - from));
    slope * r * ((a - mid).cos() - half.cos()).abs()
}

/// The open tube of radius `r` whose rim stands at `2 r` at its two corners (radians), each arc
/// between them in a plane climbing at `slope` from their chord, with joints at the corners and at
/// `extra`; its faces and rim in splines where `splines`.
fn tube(r: f64, slope: f64, corners: [f64; 2], extra: &[f64], splines: bool) -> Brep {
    let top = 2.0 * r;
    let mut from: Vec<f64> = corners.iter().chain(extra).copied().collect();
    from.sort_by(f64::total_cmp);
    let at = |a: f64| Point2::new(r * a.cos(), r * a.sin());
    let arcs = (0..from.len())
        .map(|i| {
            let ends = [at(from[i]), at(from[(i + 1) % from.len()])];
            Segment::arc(Point2::new(0.0, 0.0), ends[0], ends[1], Sense::Forward)
        })
        .collect();
    let w = 2.5 * r;
    let high = top + slope * w + r;
    let post = prism(arcs, &Frame::WORLD, high - 0.3 * r);
    // What stands over the two planes, along their chord.
    let [a, b] = corners.map(at);
    let chord = Vec3::new(b.x - a.x, b.y - a.y, 0.0);
    let chord = chord * (1.0 / chord.length());
    let mid = Point3::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y), 0.0);
    let on = Frame::new(mid - chord * w, chord, Vec3::Z.cross(chord)).unwrap();
    let up = top + slope * w;
    let p = [(-w, up), (0.0, top), (w, up), (w, high), (-w, high)].map(|x| Point2::new(x.0, x.1));
    let lines = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let over = prism(lines, &on, 2.0 * w);
    let cut = under(Proofs::Prove, |cx| {
        boolean(&post, &over, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    // The cut's own flat faces: every edge of one is up at the rim.
    let tops: Vec<FaceId> = cut
        .faces()
        .filter(|f| {
            matches!(f.surface(), scx_surface::Surface::Plane(_))
                && f.uses().all(|u| {
                    let e = cut.edge(u.record().edge).unwrap();
                    matches!(e.shape(), EdgeShape::Curve { curve, interval }
                        if curve.point(0.5 * (interval.min() + interval.max())).z > 0.5 * top)
                })
        })
        .map(|f| f.id())
        .collect();
    let open = cut.without_faces(&tops, &Document::default()).unwrap();
    if splines { in_splines(&open) } else { open }
}

/// `open` with every face and every edge of its rim a spline.
fn in_splines(open: &Brep) -> Brep {
    let open = scx_bodyq::nurbs_twin(open, &[]).unwrap().body;
    let doc = Document::default();
    let mut d = open.edit();
    for e in open_edges(&open) {
        let edge = open.edge(e).unwrap();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            panic!("a rim's edge is a curve");
        };
        let curve = Curve::Nurbs(Arc::new(curve.nurbs_over(*interval).unwrap()));
        let interval = *interval;
        d.edge_mut(e).unwrap().shape = EdgeShape::Curve { curve, interval };
    }
    for f in open.faces() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        d.write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).unwrap().0
}

/// What is read on the fill's own faces, each over its whole box: the integral of its height
/// over the rim's corners, how far it goes below the rim's corners and above its highest point, how many places
/// face down, and how far its border strays from the rim's edges.
struct Read {
    under: f64,
    below: f64,
    above: f64,
    down: usize,
    off_rim: f64,
}

fn read(p: &Patched, rim: &[scx_brep::EdgeId], top: f64, rise: f64) -> Read {
    let body = &p.done.body;
    let mut r = Read {
        under: 0.0,
        below: 0.0,
        above: 0.0,
        down: 0,
        off_rim: 0.0,
    };
    for f in &p.holes[0].faces {
        let face = body.face(*f).unwrap();
        let (lo, hi) = (face.uv_box().unwrap().min(), face.uv_box().unwrap().max());
        let n = 128;
        let cell = (hi.x - lo.x) * (hi.y - lo.y) / f64::from(n * n);
        for i in 0..n {
            for j in 0..n {
                let [u, v] = [i, j].map(|x| (f64::from(x) + 0.5) / f64::from(n));
                let uv = Point2::new(lo.x + (hi.x - lo.x) * u, lo.y + (hi.y - lo.y) * v);
                let q = face.surface().point(uv);
                let jet = face.surface().jet::<1>(uv, [Approach::Above; 2]);
                let up = jet.get(1, 0).unwrap().cross(jet.get(0, 1).unwrap()).z;
                r.under += (q.z - top) * up * cell;
                r.below = r.below.max(top - q.z);
                r.above = r.above.max(q.z - top - rise);
                r.down += usize::from(up <= 0.0);
            }
        }
    }
    for e in rim {
        let edge = body.edge(*e).unwrap();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            panic!()
        };
        for u in edge.uses() {
            let UseGeom::Pcurve { curve: on, .. } = u.geom() else {
                panic!()
            };
            for i in 0..=40 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 40.0;
                let q = u.face().surface().point(on.point(t));
                r.off_rim = r.off_rim.max(q.distance(curve.point(t)));
            }
        }
    }
    r
}

/// A rim: its name, its two corners, the joints inside its arcs.
type Rim = (&'static str, [f64; 2], &'static [f64]);

const RIMS: [Rim; 9] = [
    ("two halves", [0.0, PI], &[]),
    ("two halves, turned", [0.6131, 0.6131 + PI], &[]),
    ("30 and 330 degrees", [0.0, PI / 6.0], &[]),
    ("90 and 270 degrees", [0.4, 0.4 + FRAC_PI_2], &[]),
    ("150 and 210 degrees", [0.0, 5.0 * PI / 6.0], &[]),
    ("three arcs", [0.0, PI], &[0.6131]),
    ("four quarters", [0.0, PI], &[FRAC_PI_2, 3.0 * FRAC_PI_2]),
    ("four uneven arcs", [0.0, PI], &[0.6131, 4.0]),
    ("four arcs, two on one half", [0.0, PI], &[0.5, 0.95]),
];

/// The fill of `rim` at `slope`, held to what is known of it; what is wrong with it.
fn wrong(rim: Rim, r: f64, slope: f64, splines: bool, proofs: Proofs) -> Option<String> {
    let (name, corners, extra) = rim;
    let open = tube(r, slope, corners, extra, splines);
    let edges = open_edges(&open);
    let name = format!("{name}, radius {r}, slope {slope}, splines {splines}, {proofs:?}");
    let p = match under(proofs, |cx| {
        patch_loop(&open, &edges, Continuity::G0, &[], 0.0, cx)
    }) {
        Ok(p) => p,
        Err(e) => return Some(format!("{name}: {e:?}")),
    };
    let full = under(proofs, |cx| scx_check::check(&p.done.body, cx, Scope::Full)).unwrap();
    let to = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut budget = Budget::unlimited();
    let volume = scx_mass::volume(&p.done.body, to, &mut scratch, &mut budget, &stop);
    let volume = volume.unwrap().value;
    let area = scx_mass::area(&p.done.body, to, &mut scratch, &mut budget, &stop);
    let area = area.unwrap().value;
    let n = 20_000;
    let lifts: Vec<f64> = (0..n)
        .map(|i| {
            lift(
                r,
                slope,
                corners,
                corners[0] + TAU * (f64::from(i) + 0.5) / f64::from(n),
            )
        })
        .collect();
    let mean = lifts.iter().sum::<f64>() / f64::from(n);
    let rise = lifts.iter().copied().fold(0.0, f64::max);
    let (top, disc) = (2.0 * r, PI * r * r);
    let got = read(&p, &edges, top, rise);
    // the floor, the wall up to the rim, the disc
    let more = area - 2.0 * disc - TAU * r * (top + mean);
    let folded = disc * (1f64.hypot(slope) - 1.0);
    let stands = (volume / disc - top) / mean;
    // The fill's tolerance: 1e-6 of the ball round the body's vertices, at least 1e-5.
    let tol = 1e-5_f64.max(1e-6 * (2.0 * r).hypot(top + rise));
    let right = full.is_clean()
        && full.class == Class::Solid
        && got.down == 0
        && got.off_rim <= tol
        && (volume - disc * top - got.under).abs() <= 1e-3 * disc * rise + 1e-7 * disc * top
        && p.holes[0].fill == Fill::Iso
        && more > 0.0
        && more < folded
        && (stands - 1.0).abs() < 0.3
        && got.below <= tol
        && got.above <= 0.05 * rise;
    (!right).then(|| {
        format!(
            "{name}: {:?}, clean {}, {} face down, {:.2e} off the rim, {volume} by the faces {}, \
             {more:.3e} more than the disc of {folded:.3e}, at {stands:.3} of the mean, \
             {:.2e} below, {:.2e} above, rise {rise}",
            p.holes[0].fill,
            full.is_clean(),
            got.down,
            got.off_rim,
            got.under,
            got.below,
            got.above
        )
    })
}

/// The reported opening: radius 10, rises of 0.01 to 0.1 and on, in every split of its rim.
#[test]
fn a_rim_of_slightly_tilted_arcs_is_filled_nearly_flat() {
    let mut all = Vec::new();
    for rim in RIMS {
        for slope in [0.001, 0.002, 0.005, 0.01, 0.1, 0.3] {
            all.extend(wrong(rim, 10.0, slope, false, Proofs::Sample));
        }
    }
    assert!(all.is_empty(), "{all:#?}");
}

#[test]
fn a_tilted_rim_is_filled_at_every_size() {
    let mut all = Vec::new();
    for r in [1.0, 100.0] {
        for rim in [RIMS[0], RIMS[3], RIMS[7]] {
            for slope in [0.01, 0.1] {
                all.extend(wrong(rim, r, slope, false, Proofs::Sample));
            }
        }
    }
    assert!(all.is_empty(), "{all:#?}");
}

/// The same rims in splines, on a spline wall, and under `Prove`.
#[test]
fn a_tilted_rim_in_splines_is_filled_as_its_arcs_are() {
    let mut all = Vec::new();
    for rim in [RIMS[0], RIMS[3], RIMS[6], RIMS[7]] {
        for slope in [0.005, 0.1] {
            all.extend(wrong(rim, 10.0, slope, true, Proofs::Sample));
            all.extend(wrong(rim, 10.0, slope, false, Proofs::Prove));
        }
    }
    assert!(all.is_empty(), "{all:#?}");
}

/// The fill's height over `(x, y)`.
fn height(p: &Patched, x: f64, y: f64) -> f64 {
    for f in &p.holes[0].faces {
        let face = p.done.body.face(*f).unwrap();
        let (lo, hi) = (face.uv_box().unwrap().min(), face.uv_box().unwrap().max());
        for i in 0..25 {
            let [a, b] = [i % 5, i / 5].map(|k| (f64::from(k) + 0.5) / 5.0);
            let mut uv = Point2::new(lo.x + (hi.x - lo.x) * a, lo.y + (hi.y - lo.y) * b);
            for _ in 0..40 {
                let q = face.surface().point(uv);
                let (ex, ey) = (x - q.x, y - q.y);
                if ex.hypot(ey) < 1e-11 {
                    return q.z;
                }
                let jet = face.surface().jet::<1>(uv, [Approach::Above; 2]);
                let (du, dv) = (jet.get(1, 0).unwrap(), jet.get(0, 1).unwrap());
                let det = du.x * dv.y - du.y * dv.x;
                let (a, b) = ((ex * dv.y - ey * dv.x) / det, (du.x * ey - du.y * ex) / det);
                uv = Point2::new((uv.x + a).clamp(lo.x, hi.x), (uv.y + b).clamp(lo.y, hi.y));
            }
        }
    }
    panic!("no face lies over ({x}, {y})")
}

/// However little two halves tilt, and however each is cut, the fill stands at the same share of
/// their rise: nothing jumps where their tangents part by the 0.05 degrees a fill's normals may
/// miss. Near a corner the harmonic height over the disc is 0.28 of the rise, by its series.
#[test]
fn a_small_tilt_is_filled_as_a_larger_one() {
    // The mean of |sin| and its cosine terms, each falling off as its power of the radius, at 5/6
    // of it.
    let series = (1..60).map(|k| (5.0_f64 / 6.0).powi(2 * k) / f64::from(4 * k * k - 1));
    let share = (2.0 - 4.0 * series.sum::<f64>()) / PI;
    let mut all = Vec::new();
    // The angle between the two halves' planes, in degrees.
    for turn in [
        0.000_02,
        0.000_2,
        0.001,
        0.01,
        0.0495,
        0.05,
        0.050_000_05,
        0.0505,
        0.2,
        1.0,
    ] {
        let slope = (0.5 * f64::to_radians(turn)).tan();
        for r in [1.0, 10.0, 100.0] {
            // A rim that rises by no more than the resolution is closed by a plane.
            if r * slope < 1.5e-5 {
                continue;
            }
            for extra in [&[][..], &[0.6131, 4.0], &[FRAC_PI_2, 3.0 * FRAC_PI_2]] {
                let open = tube(r, slope, [0.0, PI], extra, false);
                let p = under(Proofs::Sample, |cx| {
                    patch_loop(&open, &open_edges(&open), Continuity::G0, &[], 0.0, cx)
                })
                .unwrap();
                let got = (height(&p, r * 5.0 / 6.0, 0.0) - 2.0 * r) / (r * slope);
                if p.holes[0].fill != Fill::Iso || (got - share).abs() > 0.06 {
                    all.push((turn, r, extra.len(), p.holes[0].fill, got, share));
                }
            }
        }
    }
    assert!(all.is_empty(), "{all:?}");
}

/// The fill is paid for: the exact grant fills, any short of it ends as such, and a stop as a stop.
#[test]
fn a_tilted_rim_s_fill_is_paid_for() {
    let open = tube(10.0, 0.01, [0.0, PI], &[0.6131, 4.0], false);
    let rim = open_edges(&open);
    let d = Document::default();
    let at = |limit: u64, stopped: bool| {
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let got = patch_loop(&open, &rim, Continuity::G0, &[], 0.0, &mut cx);
        got.map(|p| p.holes[0].fill)
    };
    assert_eq!(at(u64::MAX, false).unwrap(), Fill::Iso);
    // The least grant that fills.
    let (mut short, mut whole) = (0u64, 1u64 << 40);
    while whole - short > 1 {
        let mid = short + (whole - short) / 2;
        match at(mid, false) {
            Ok(_) => whole = mid,
            Err(_) => short = mid,
        }
    }
    for limit in (0..40).map(|i| whole * i / 40).chain([whole - 1]) {
        let e = at(limit, false).unwrap_err();
        assert!(matches!(e, RepairError::Exhausted { .. }), "{limit}: {e:?}");
    }
    let e = at(u64::MAX, true).unwrap_err();
    assert!(matches!(e, RepairError::Cancelled), "{e:?}");
}
