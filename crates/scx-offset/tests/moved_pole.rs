// Written for solidcorex. Apache-2.0.
//! A sheet that is a piece of a NURBS ball with its pole, moved along its normals (row `PF9135`)
//! and thickened (row `PF9136`): upright and turned, of three sizes, far from the origin, against
//! the offset's own area and volume.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::units::Length;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis, SideOrigin};
use scx_offset::{Join, Thicken, offset_sheets, thicken};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A piece of a ball of radius `r` about `(31.7, -84.3, 12.9)`, its height scaled by `flat`: `wide`
/// round the axis from `from`, in `arcs` arcs along `u`, and from the latitude `low` to the pole along
/// `v`. `turned` leans the axis: 0.7 about `(1, 2, 3)`.
#[derive(Clone, Copy, Debug)]
struct Piece {
    r: f64,
    flat: f64,
    turned: bool,
    from: f64,
    wide: f64,
    arcs: u8,
    low: f64,
}

/// An octant's width, half a turn and a whole one: `from`, `wide`, `arcs`, `low`.
const SHAPES: [(f64, f64, u8, f64); 4] = [
    (0.3, 0.3 * PI, 1, 0.1 * PI),
    (0.0, FRAC_PI_2, 1, 0.0),
    (0.2, PI, 2, 0.3 * PI),
    (0.0, TAU, 4, 0.25 * PI),
];

impl Piece {
    /// Every shape in both places, of radius 2, 7.3 and 40.
    fn all(flat: f64) -> Vec<Self> {
        let mut out = Vec::new();
        for r in [2.0, 7.3, 40.0] {
            for turned in [false, true] {
                out.extend(SHAPES.map(|(from, wide, arcs, low)| Self {
                    r,
                    flat,
                    turned,
                    from,
                    wide,
                    arcs,
                    low,
                }));
            }
        }
        out
    }

    fn place(&self, p: [f64; 3]) -> [f64; 3] {
        let c = [31.7, -84.3, 12.9];
        let q = if self.turned {
            let x = [1.0, 2.0, 3.0].map(|t: f64| t / 14f64.sqrt());
            let (s, k) = (sin(0.7), cos(0.7));
            let d = x[0] * p[0] + x[1] * p[1] + x[2] * p[2];
            let across = [
                x[1] * p[2] - x[2] * p[1],
                x[2] * p[0] - x[0] * p[2],
                x[0] * p[1] - x[1] * p[0],
            ];
            core::array::from_fn(|i| p[i] * k + across[i] * s + x[i] * d * (1.0 - k))
        } else {
            p
        };
        core::array::from_fn(|i| c[i] + q[i])
    }

    fn net(&self) -> NurbsSurface<3> {
        let half = self.wide / f64::from(self.arcs) / 2.0;
        let mut us: Vec<([f64; 2], f64)> = (0..=2 * self.arcs)
            .map(|i| {
                let a = self.from + half * f64::from(i);
                let w = if i % 2 == 1 { cos(half) } else { 1.0 };
                ([cos(a) / w, sin(a) / w], w)
            })
            .collect();
        if self.wide == TAU {
            let first = us[0];
            *us.last_mut().unwrap() = first;
        }
        let up = (FRAC_PI_2 - self.low) / 2.0;
        let (m, k) = (self.low + up, cos(up));
        let vs = [
            ([cos(self.low), sin(self.low)], 1.0),
            ([cos(m) / k, sin(m) / k], k),
            ([0.0, 1.0], 1.0),
        ];
        let (mut p, mut w) = (Vec::new(), Vec::new());
        for &([x, y], wu) in &us {
            for ([out, z], wv) in vs {
                let r = self.r;
                p.push(self.place([r * x * out, r * y * out, self.flat * r * z]));
                w.push(wu * wv);
            }
        }
        let n = us.len();
        let arcs = f64::from(self.arcs);
        let inner = (1..self.arcs).flat_map(|i| [f64::from(i) / arcs; 2]);
        let knots = [0.0; 3].into_iter().chain(inner).chain([1.0; 3]).collect();
        NurbsSurface::new(
            KnotVector::new(2, knots).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(n, 3, p).unwrap(),
            Some(Net::new(n, 3, w).unwrap()),
        )
        .unwrap()
    }

    /// The area of the piece moved by `h`, and the volume it sweeps on the way, less than none
    /// inwards: at the latitude `t` the
    /// ellipse `(r cos t, flat r sin t)` has speed `s`, its normal's part from the axis is
    /// `flat r cos t / s` and its curvature `flat r² / s³`.
    fn moved(&self, h: f64) -> [f64; 2] {
        let (r, f) = (self.r, self.flat);
        let ring = |t: f64| {
            let s = r * (sin(t) * sin(t) + f * f * cos(t) * cos(t)).sqrt();
            let (x, n, k) = (r * cos(t), f * r * cos(t) / s, f * r * r / (s * s * s));
            // (x + n h)(1 + k h) s, and its integral over h
            let area = (x + n * h) * (1.0 + k * h) * s;
            let swept = s * h * (x + h * ((n + k * x) / 2.0 + h * n * k / 3.0));
            [area, swept]
        };
        let n = 2000_u32;
        let step = (FRAC_PI_2 - self.low) / f64::from(n);
        let mut sum = [0.0; 2];
        for i in 0..=n {
            let w = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            let at = ring(self.low + step * f64::from(i));
            sum = [sum[0] + w * at[0], sum[1] + w * at[1]];
        }
        sum.map(|x| x * self.wide * step / 3.0)
    }
}

/// `n` as a record of format 35 or older gives it: its pole a point only to rounding; `None`
/// where its numbers show the point all the same.
fn older(n: &NurbsSurface<3>) -> Option<NurbsSurface<3>> {
    // a knot more along the pole: its homogeneous points are rounded, each on its own
    let n = n.insert_knot(ParamAxis::U, 0.13, 1).unwrap();
    let old = NurbsSurface::from_homogeneous(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        n.weighted_points().unwrap().clone(),
        n.weights().unwrap().clone(),
    )
    .unwrap()
    .with_older_sides();
    old.side_origins()
        .contains(&SideOrigin::Older)
        .then_some(old)
}

fn with_cx<T>(proofs: Proofs, run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn sheet(n: &NurbsSurface<3>, cx: &mut Cx<'_>) -> Brep {
    scx_make::nurbs_sheet(n.clone(), None, cx).unwrap().body
}

fn accuracy() -> (RelAccuracy, Scratch, Budget, Stop) {
    let rel = RelAccuracy::new(1e-10).unwrap();
    (rel, Scratch::new(), Budget::unlimited(), Stop::new())
}

fn area_of(b: &Brep) -> f64 {
    let (rel, mut scratch, mut budget, stop) = accuracy();
    area(b, rel, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value
}

fn volume_of(b: &Brep) -> f64 {
    let (rel, mut scratch, mut budget, stop) = accuracy();
    volume(b, rel, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value
}

/// The piece's net as it is, of a degree more along its pole, and saved before a net could state its pole:
/// the last two have the pole's stored points a rounding apart.
fn forms(n: &NurbsSurface<3>) -> Vec<(&'static str, NurbsSurface<3>)> {
    let raised = n.elevate(ParamAxis::U, 1).unwrap();
    let mut out = vec![("made", n.clone()), ("raised", raised)];
    out.extend(older(n).map(|o| ("older", o)));
    out
}

/// For each radius and place one of the shapes, their heights scaled by 0.8 and 1 in turn, moved out and in
/// by turns, with the pole's stored points a rounding apart, and one net as it is. Under Prove at the radius
/// 7.3, under Sample at the others.
fn each(run: impl Fn(&str, &Piece, &NurbsSurface<3>, f64, &mut Cx<'_>)) {
    let mut older_run = 0;
    for (place, i) in [3, 1, 2, 3, 0, 2].into_iter().enumerate() {
        let flat = if place % 2 == 0 { 0.8 } else { 1.0 };
        let p = Piece::all(flat)[place * SHAPES.len() + i];
        let (proofs, h) = if p.r == 7.3 {
            (Proofs::Prove, 0.25)
        } else {
            (Proofs::Sample, -0.25)
        };
        for (what, n) in forms(&p.net()) {
            // one net as it is: a turned one is moved as the ball it is
            if what == "made" && place != 1 {
                continue;
            }
            older_run += usize::from(what == "older");
            let h = if place % 2 == 0 { h } else { -h };
            let id = format!(
                "{proofs:?} flat {flat} r {} turned {} wide {:.2} {what} by {h}",
                p.r, p.turned, p.wide
            );
            with_cx(proofs, |cx| run(&id, &p, &n, h, cx));
        }
    }
    assert!(
        older_run > 0,
        "no net whose pole is a point only to rounding"
    );
}

fn found(b: &Brep, cx: &mut Cx<'_>) -> Vec<scx_check::Finding> {
    scx_check::check(b, cx, scx_check::Scope::Full)
        .unwrap()
        .list
}

fn moved_sheet(n: &NurbsSurface<3>, h: f64, cx: &mut Cx<'_>) -> Brep {
    let s = sheet(n, cx);
    let asks: Vec<(FaceId, Length)> = s.faces().map(|f| (f.id(), mm(h))).collect();
    offset_sheets(&s, &asks, 1e-3, cx).unwrap().done.body
}

/// Row `PF9135`: the Full check finds nothing on a moved piece, whose pole is no crossing.
#[test]
fn a_moved_ball_piece_with_its_pole_is_clean() {
    each(|id, p, n, h, cx| {
        let b = moved_sheet(n, h, cx);
        let [to, _] = p.moved(h);
        let a = area_of(&b);
        assert!((a - to).abs() <= 1e-5 * to, "{id}: area {a}, not {to}");
        assert_eq!(found(&b, cx), [], "{id}");
    });
}

/// Row `PF9136`: the wall at the pole goes along the ball's normal there.
#[test]
fn a_ball_piece_with_its_pole_is_thickened() {
    each(|id, p, n, h, cx| {
        let s = sheet(n, cx);
        let how = if h > 0.0 {
            Thicken::Out(mm(h))
        } else {
            Thicken::In(mm(-h))
        };
        let b = thicken(&s, how, Join::Extend, cx)
            .unwrap_or_else(|e| panic!("{id}: {e:?}"))
            .body;
        solid(id, &b, p.moved(h)[1].abs(), cx);
    });
}

/// Row `PF9136`: a piece moved, and thickened then, on from where it is or back over where it was.
#[test]
fn a_moved_ball_piece_with_its_pole_is_thickened() {
    each(|id, p, n, h, cx| {
        let s = moved_sheet(n, h, cx);
        let b = thicken(&s, Thicken::Out(mm(0.25)), Join::Extend, cx)
            .unwrap_or_else(|e| panic!("{id}: {e:?}"))
            .body;
        solid(id, &b, p.moved(h + 0.25)[1] - p.moved(h)[1], cx);
    });
}

/// A sound solid of the volume `to`, with nothing found on it.
fn solid(id: &str, b: &Brep, to: f64, cx: &mut Cx<'_>) {
    let v = volume_of(b);
    assert!((v - to).abs() <= 1e-5 * to, "{id}: volume {v}, not {to}");
    let k = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert_eq!(
        (k.class, k.list),
        (scx_check::Class::Solid, Vec::new()),
        "{id}"
    );
}

/// A sheet one turn and a quarter round its pole, five quarter arcs about `(31.7, -84.3, 12.9)`, that
/// passes through itself along a line from the pole to its rim: `r (λ cos t, λ sin t, h λ²)`, `h` the
/// same half a turn either side of the middle.
fn wound(r: f64) -> NurbsSurface<3> {
    let (mut p, mut w) = (Vec::new(), Vec::new());
    for i in 0..=10_u8 {
        let t = f64::from(i) * PI / 4.0;
        let c = if i % 2 == 1 { cos(PI / 4.0) } else { 1.0 };
        let (x, y) = (cos(t) / c, sin(t) / c);
        // smooth at the arcs' joints: there halfway between the control heights either side
        let at = |i: u8| (f64::from(i) - 5.0) * (f64::from(i) - 5.0);
        let h = match i {
            2 | 4 | 6 | 8 => 0.5 * (at(i - 1) + at(i + 1)),
            _ => at(i),
        };
        for [x, y, z] in [[x, y, 0.02 * h], [0.5 * x, 0.5 * y, 0.0], [0.0; 3]] {
            p.push([31.7 + r * x, -84.3 + r * y, 12.9 + r * z]);
        }
        w.extend([c; 3]);
    }
    let inner = (1..5_u8).flat_map(|i| [f64::from(i) / 5.0; 2]);
    let knots = [0.0; 3].into_iter().chain(inner).chain([1.0; 3]).collect();
    NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(11, 3, p).unwrap(),
        Some(Net::new(11, 3, w).unwrap()),
    )
    .unwrap()
}

/// What truly crosses itself beside its pole is still found so once moved.
#[test]
fn a_moved_sheet_that_crosses_itself_at_its_pole_is_found() {
    for r in [2.0, 7.3, 40.0] {
        for n in [wound(r), wound(r).elevate(ParamAxis::U, 1).unwrap()] {
            for h in [0.05, -0.05] {
                with_cx(Proofs::Prove, |cx| {
                    let list = found(&moved_sheet(&n, h, cx), cx);
                    let crosses = |f: &scx_check::Finding| {
                        matches!(
                            f,
                            scx_check::Finding::SurfaceFlaw {
                                flaw: scx_surface::Flaw::SelfIntersecting { .. },
                                ..
                            }
                        )
                    };
                    assert!(list.iter().any(crosses), "{r} {h}: {list:?}");
                });
            }
        }
    }
}
