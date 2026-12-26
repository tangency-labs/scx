// Written for solidcorex. Apache-2.0.
//! A blend across the cut of a closed net that records its period (row `PF7502`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{block, cut, frame, mm, polygon, revolve_in};

/// How a round wall's net is made.
#[derive(Clone, Copy, Default)]
struct Cut {
    /// Its cut, in radians past the face's own first parameter.
    at: f64,
    /// The turn of its first leg after the cut, outward.
    crease: f64,
    /// Its knots moved by an ulp of their range, so an outer copy's end rounds and the net does not
    /// unroll.
    stuck: bool,
    /// Whether it records its period.
    recorded: bool,
}

/// `body` with the round face `id` on a net over one turn, made as `how`.
fn on_net(body: &Brep, id: FaceId, how: Cut) -> Brep {
    let face = body.face(id).unwrap();
    let turn = face.surface().domain().u.period().unwrap();
    let uv = face.uv_box().unwrap();
    let from = if uv.x_min().abs() < 1e-9 {
        how.at
    } else {
        uv.x_min() + how.at
    };
    let over = Extent2d::from_bounds(from, uv.y_min(), from + turn, uv.y_max()).unwrap();
    let x = match face.surface() {
        Surface::Cylinder(c) => c.frame().origin().x,
        Surface::Cone(c) => c.frame().origin().x,
        s => panic!("not round: {s:?}"),
    };
    let n = face.surface().to_nurbs(&over).unwrap();
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let mut pts = n.points().points().to_vec();
    for j in 0..cols {
        let (p, q) = (pts[j], pts[cols + j]);
        let leg = fmath::hypot(fmath::hypot(q[0] - p[0], q[1] - p[1]), q[2] - p[2]);
        let from = [p[0] - x, p[1]];
        let out = fmath::hypot(from[0], from[1]);
        for i in 0..2 {
            pts[cols + j][i] += how.crease * leg * from[i] / out;
        }
    }
    let u = n.knot_vector(ParamAxis::U);
    let l = u.ends().1 - u.ends().0;
    let by = if how.stuck { l.next_up() - l } else { 0.0 };
    let u = KnotVector::new(u.degree(), u.knots().iter().map(|k| k + by).collect()).unwrap();
    let net = NurbsSurface::new(
        u,
        n.knot_vector(ParamAxis::V).clone(),
        Net::new(rows, cols, pts).unwrap(),
        n.weights().cloned(),
    )
    .unwrap();
    let net = if how.recorded {
        net.with_period(ParamAxis::U).unwrap()
    } else {
        net
    };
    let mut draft = body.edit();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    let done = draft.finish(&Document::with_resolution(body.resolution()));
    done.map_err(|u| u.cause).unwrap().0
}

/// The polygon `pts`, `(radius, z)`, turned about the upright line at `x`.
fn turned(x: f64, pts: &[[f64; 2]]) -> Brep {
    revolve_in(
        &frame([x, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(pts),
    )
}

/// The edge `r` from the upright line at `x`, at height `z`, all along it.
fn rim(body: &Brep, x: f64, r: f64, z: f64) -> EdgeId {
    let found = body.edges().find(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
        if [0.25, 0.5, 0.75].iter().all(|s| {
            let p = curve.point(interval.min() + s * interval.length());
            (p.z - z).abs() < 1e-9 && (fmath::hypot(p.x - x, p.y) - r).abs() < 1e-9
        }))
    });
    found.unwrap().id()
}

/// The round faces of the edge `e`: the cylinder, then the cone if there is one.
fn walls(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    let of = |pick: fn(&Surface) -> bool| {
        let mut fins = body.edge(e).unwrap().fins().map(|f| f.face);
        fins.find(|&f| pick(body.face(f).unwrap().surface()))
    };
    let (side, top) = (
        of(|s| matches!(s, Surface::Cylinder(_))),
        of(|s| matches!(s, Surface::Cone(_))),
    );
    side.into_iter().chain(top).collect()
}

fn round(body: &Brep, e: EdgeId, r: f64, proofs: Proofs) -> Result<Blended, InsertError> {
    let doc = Document::with_resolution(body.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-12).unwrap();
    volume(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What the full check says against `b`; `None` for a solid with nothing found or undecided.
fn faults(b: &Brep) -> Option<String> {
    let d = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    let clean = found.list.is_empty() && found.undecided.is_empty() && found.class == Class::Solid;
    (!clean).then(|| format!("{found:?}"))
}

/// Row `PF7502`: a drum of 5 cut flat, its rim rounded by 1, the side a net of the whole turn that
/// records its period and is cut within the rim: on a quarter of the circle, where the net has
/// another parametrisation on the cut's two sides, and between two. The round is the plain drum's.
/// The flat stands `past` from the middle plane; with `stuck` the net's copies' knots round.
#[test]
fn a_rim_is_rounded_over_the_cut_of_its_side() {
    let drum = turned(0.0, &[[0.0, 0.0], [5.0, 0.0], [5.0, 4.0], [0.0, 4.0]]);
    let quarter = 2.5 * PI;
    let mut wrong = Vec::new();
    for past in [0.02_f64, 0.2, 0.8] {
        let lo = -5.0 * fmath::sin(past / 5.0);
        let part = cut(&drum, &block([lo, -20.0, -20.0], [25.0, 40.0, 40.0]));
        let e = rim(&part, 0.0, 5.0, 4.0);
        let side = walls(&part, e)[0];
        let uv = part.face(side).unwrap().uv_box().unwrap();
        let want = vol(&round(&part, e, 1.0, Proofs::Prove).unwrap().done.body);
        let at = (uv.x_max() / quarter).floor() * quarter - uv.x_min();
        for (off, stuck) in [(0.0, false), (0.0, true), (0.7, false)] {
            let how = Cut {
                at: at + off,
                stuck,
                recorded: true,
                ..Cut::default()
            };
            let body = on_net(&part, side, how);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("past {past}, off {off}, stuck {stuck}, {proofs:?}");
                match round(&body, e, 1.0, proofs) {
                    Err(x) => {
                        let x: String = format!("{x} {x:?}").chars().take(300).collect();
                        wrong.push(format!("{what}: refused {x}"));
                    }
                    Ok(b) => {
                        let b = b.done.body;
                        let away = vol(&b) - want;
                        if away.abs() > 1e-9 {
                            wrong.push(format!("{what}: volume off {away:e}"));
                        }
                        if let Some(f) = faults(&b) {
                            let f: String = f.chars().take(300).collect();
                            wrong.push(format!("{what}: {f}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
