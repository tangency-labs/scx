// Written for solidcorex. Apache-2.0.
//! Row `PF1992` (t2 1221zzOP, the PF5771 control): a held chamfer link whose top foot stays
//! on its own face for part of the link and leaves it for a tangent round for the rest.
//!
//! A block 5 high. In plan: the front `y = 0` from `x = 0` to `x = 8`, a corner arc about
//! `(0, 1.5)` of radius 1.5 from 270 degrees back to 210 degrees, a left wall along that arc's
//! radius, and a back wall bowed toward the front, an arc about `(4, YC)`, its top edge rounded
//! 1 (a torus), so the top is flat out to the circle of radius `RHO = 9.339` about `(4, YC)`:
//! 1.6 wide at `x = 0` and `x = 8`, 0.7 at `x = 4`. The top's front edge (the line) and the
//! arc's top edge are one tangent chain, chamfered 1 (held, D70). On the line the top foot is
//! at `y = 1` where the flat is wider than 1 (`|x - 4| > 2.35`) and on the round between, the
//! link's middle off its own face: the case the own-face start gate (`probes_own_start`, row
//! PF5771) is skipped for under the held law, the neighbour run led from the edge over the top
//! onto the round.
//!
//! The feet are worked out without kernel output: the front's at `z = 4`; the top's 1 from the
//! edge along the section `x = const`, over the flat and on along the torus's section by
//! quadrature and bisection ([`foot`]); the arc's at radius 0.5 on the top and 1.5 down the wall.
//! A blend of the chain is refused `TooLarge` (0.69, the top's least width less the fit margin):
//! the fit sizes a chamfer's foot by its own face's boundary (a rail rolled over a smooth far
//! edge is sized for a ball's radius only), so the control is read at the trace.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chain, Chamfer, Size, TraceEnd, TraceError, blend_with, trace,
    trace_across_seams,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The block's height, the back round's radius, the chamfer's distance.
const H: f64 = 5.0;
const R: f64 = 1.0;
const D: f64 = 1.0;
/// The top flat's back edge, the circle of radius `RHO` about `(4, YC)`: 0.7 from the front
/// at `x = 4`, 1.6 at `x = 0` and `x = 8` (`RHO = 16.81 / 1.8`).
const RHO: f64 = 16.81 / 1.8;
const YC: f64 = 0.7 + RHO;
/// The corner arc's centre `(0, C)`, its radius `C`, from 210 to 270 degrees.
const C: f64 = 1.5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - p).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {p:?}");
    best.1.unwrap()
}

/// The top flat's width at `x` (module docs).
fn width(x: f64) -> f64 {
    YC - (RHO * RHO - (x - 4.0) * (x - 4.0)).sqrt()
}

/// The block (module docs), its back top edge rounded `R`.
fn block() -> Brep {
    let p = Point2::new;
    let (s, c) = fmath::sin_cos(210.0_f64.to_radians());
    let start = p(C * c, C + C * s);
    let rb = RHO - R;
    let back = |x: f64| YC - (rb * rb - (x - 4.0) * (x - 4.0)).sqrt();
    // the left wall: from the arc's start out along its radius, through the centre, to the
    // back wall: |(-c t - 4, C - s t - YC)| = rb, the nearer root (the wall's front side)
    let (dx, dy) = (-c, -s);
    let (ox, oy) = (-4.0, C - YC);
    let (qa, qb, qc) = (
        dx * dx + dy * dy,
        2.0 * (ox * dx + oy * dy),
        ox * ox + oy * oy - rb * rb,
    );
    let t = (-qb - (qb * qb - 4.0 * qa * qc).sqrt()) / (2.0 * qa);
    let left = p(-c * t, C - s * t);
    assert!((left.y - back(left.x)).abs() < 1e-9, "{left:?}");
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(8.0, 0.0)),
        Segment::line(p(8.0, 0.0), p(8.0, back(8.0))),
        Segment::arc(p(4.0, YC), p(8.0, back(8.0)), left, Sense::Reversed),
        Segment::line(left, start),
        Segment::arc(p(0.0, C), start, p(0.0, 0.0), Sense::Forward),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = under(Proofs::Prove, |cx| {
        scx_make::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(H)), cx)
    })
    .unwrap()
    .body;
    // the back wall's top edge: its arc's middle, between its ends' angles about (4, YC)
    let angle = |q: Point2| fmath::atan2(q.y - YC, q.x - 4.0);
    let (ms, mc) = fmath::sin_cos(0.5 * (angle(p(8.0, back(8.0))) + angle(left)));
    let e = edge_at(&body, Point3::new(4.0 + rb * mc, YC + rb * ms, H));
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    under(Proofs::Prove, |cx| {
        blend_with(&body, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap()
    .done
    .body
}

/// The exact top foot at `x`: 1 from the edge along the section (module docs).
fn foot(x: f64) -> Point3 {
    let w = width(x);
    if w >= D {
        return Point3::new(x, D, H);
    }
    let on = |a: f64| {
        let (s, c) = fmath::sin_cos(a);
        let rho = RHO - R * s;
        [
            YC - (rho * rho - (x - 4.0) * (x - 4.0)).sqrt(),
            H - R + R * c,
        ]
    };
    // bisect the angle whose section length from the top's edge is D - w
    let len = |a: f64| {
        let n = 4000;
        let mut l = 0.0;
        let mut prev = on(0.0);
        for i in 1..=n {
            let next = on(a * f64::from(i) / f64::from(n));
            let (dy, dz) = (next[0] - prev[0], next[1] - prev[1]);
            l += (dy * dy + dz * dz).sqrt();
            prev = next;
        }
        l
    };
    let (mut lo, mut hi) = (0.0, 1.5);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if w + len(mid) < D {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let q = on(0.5 * (lo + hi));
    Point3::new(x, q[0], q[1])
}

/// Row PF5771's gate (`trace.rs`, `held_asked.is_none() && probes_own_start(..)`) under the
/// held law. The line's middle foot is off the top (`StartsOutside` on the top, as the plain
/// trace reads it), with a join at its arc end: the gate's other conditions hold, and a round
/// would look for a start on its own faces. The held chamfer skips that and is led from the edge
/// over the top onto the torus ([`trace_across_seams`]): its run is on the torus and the front,
/// from where the top foot leaves the top to where it comes back, `x = 4 -+ sqrt(RHO^2 -
/// (YC - D)^2)`; each foot is 1 from the edge along its section (the front's at `z = 4`, the
/// top's over the flat and on along the torus, [`foot`]); the arc's feet are 0.5 and 1.5 from its
/// axis. Within the kernel's resolution: the held length along the torus is read by quadrature
/// (sampled, `Owed::ChamferAlong`), which [`scx_blend::Run::bound`] does not hold (measured
/// 1.7e-6 off the exact foot at most where the run's bound is 1e-8, 12-21).
#[test]
fn a_held_chamfer_whose_top_foot_leaves_its_face_mid_link_runs_onto_the_round() {
    let b = block();
    let zone = b.resolution().zone().mm();
    let (s, c) = fmath::sin_cos(240.0_f64.to_radians());
    let line = edge_at(&b, Point3::new(4.0, 0.0, H));
    let arc = edge_at(&b, Point3::new(C * c, C + C * s, H));
    let top = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && b.edge(line).unwrap().fins().any(|x| x.face == f.id())
                && b.edge(arc).unwrap().fins().any(|x| x.face == f.id())
        })
        .unwrap()
        .id();
    let front = b
        .edge(line)
        .unwrap()
        .fins()
        .map(|x| x.face)
        .find(|f| *f != top)
        .unwrap();
    let chain = Chain::new(&b, &[line, arc]).unwrap();
    let size = Size::Chamfer(Chamfer::Equal(mm(D)));
    let traced = |seams: bool| {
        let mut budget = Budget::new(10_000_000);
        // what the rails are held to below: asked for 1e-4 the trace may stop at 6.4e-5
        let tol = mm(zone);
        if seams {
            trace_across_seams(
                &b,
                &chain,
                &size,
                Section::Chord,
                tol,
                &mut budget,
                &Stop::new(),
            )
        } else {
            trace(
                &b,
                &chain,
                &size,
                Section::Chord,
                tol,
                &mut budget,
                &Stop::new(),
            )
        }
    };
    match traced(false) {
        Err(TraceError::StartsOutside { edge, face }) => assert_eq!((edge, face), (line, top)),
        other => panic!("{other:?}"),
    }
    let t = traced(true).unwrap();
    assert_eq!(t.runs().len(), 2);
    let half = (RHO * RHO - (YC - D) * (YC - D)).sqrt();
    for run in t.runs() {
        let bound = run.bound();
        assert!(bound <= zone, "{bound}");
        let point = |j: usize, tt: f64| {
            let sp = &run.blend().supports()[j];
            sp.surface().point(sp.rail().point(tt))
        };
        let on_line = run.lead() == line;
        assert!(on_line || run.lead() == arc);
        assert!(!on_line || !run.faces().contains(&top), "{:?}", run.faces());
        for j in 0..2 {
            let [lo, hi] = run.rails()[j];
            if on_line && run.faces()[j] != front {
                // the torus's rail: each end a boundary whose bracket holds the closed form's
                // exit from the top and return to it
                for (k, want) in [4.0 - half, 4.0 + half].into_iter().enumerate() {
                    let Some(TraceEnd::Boundary { bracket }) = run.ends()[j].get(k).copied() else {
                        panic!("{:?}", run.ends());
                    };
                    let xs = bracket.map(|tt| point(j, tt).x);
                    let (a, z) = (xs[0].min(xs[1]), xs[0].max(xs[1]));
                    assert!(a - zone <= want && want <= z + zone, "{k}: {want} {xs:?}");
                }
            }
            for i in 0..=400 {
                let p = point(j, lo + (hi - lo) * f64::from(i) / 400.0);
                let off = if on_line && p.y.abs() <= zone {
                    (p - Point3::new(p.x, 0.0, H - D)).length()
                } else if on_line {
                    (p - foot(p.x)).length()
                } else {
                    let r = (p.x * p.x + (p.y - C) * (p.y - C)).sqrt();
                    if (p.z - H).abs() <= zone {
                        (r - (C - D)).abs()
                    } else {
                        (r - C).abs().max((p.z - (H - D)).abs())
                    }
                };
                assert!(off <= zone, "{:?} rail {j} at {p:?}: {off}", run.lead());
            }
        }
    }
}
