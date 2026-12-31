// Written for solidcorex. Apache-2.0.
//! A plane and a ring torus that share one arc of their section, the torus's patch between two
//! angles of the tube (`v`) and from the arc on round the axis (`u`) as far as asked, the plane's
//! face a rectangle beside the arc's chord or one that runs on over the ring's other wall. The
//! section is worked here from the sizes alone: at the tube's angle `t` the plane
//! `n . (p - o) = d`, its normal leaning by `s` towards the axis `e`, holds the ring at
//! `cos a = (d - n_z r sin t) / (s (R + r cos t))`, `a` from `e`, on both signs.
//!
//! A pair decided here is one the check calls clean, so each family runs over the place where a
//! crossing starts, and what is decided is held against its depth.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{PI, TAU};

use super::*;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, FaceRecord, RegionId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::Line;
use scx_curve::arcs::Arcs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_surface::{Plane, Torus};

const ALLOWED: f64 = 1e-5;

/// A ring, a plane and the two faces.
#[derive(Clone, Copy, Debug)]
struct Cut {
    big: f64,
    small: f64,
    /// The plane's normal: its lean off the axis, in radians, towards the ring's `x`.
    lean: f64,
    /// The plane's distance from the ring's centre.
    d: f64,
    /// The tube's angles the patch lies between, in radians.
    v: [f64; 2],
    /// How far round the axis the patch's far side lies from the plane's lean, in radians.
    far: f64,
    /// How far the plane's face runs from the arc's chord over the patch's side; below 0, away
    /// from it.
    run: f64,
}

impl Cut {
    /// The angle of the section from the plane's lean, at the tube's angle `t`.
    fn angle(&self, t: f64) -> f64 {
        acos(self.cosine(t))
    }

    fn cosine(&self, t: f64) -> f64 {
        let (s, c) = (sin(self.lean), cos(self.lean));
        (self.d - c * self.small * sin(t)) / (s * (self.big + self.small * cos(t)))
    }

    fn at(&self, a: f64, t: f64) -> Point3 {
        let rho = self.big + self.small * cos(t);
        Point3::new(rho * cos(a), rho * sin(a), self.small * sin(t))
    }

    /// How deep the section's other wall runs into both faces: from the patch's far side and its two
    /// ends, and from the two sides of the plane's rectangle, which stand on the arc's ends square
    /// to its chord. Below 0 where one of the two ends before it.
    fn depth(&self) -> f64 {
        let [p, q] = self.v.map(|t| self.at(self.angle(t), t));
        let long = (q - p).length();
        over(self.v, 256)
            .map(|t| {
                let wall = TAU - self.angle(t);
                let past = (self.far - wall) * (self.big + self.small * cos(t));
                let ends = self.small * (t - self.v[0]).min(self.v[1] - t);
                let x = (self.at(wall, t) - p).dot(q - p) / long;
                past.min(ends).min(x).min(long - x)
            })
            .fold(f64::NEG_INFINITY, f64::max)
    }

    fn normal(&self) -> Vec3 {
        Vec3::new(sin(self.lean), 0.0, cos(self.lean))
    }

    /// The ring and the plane.
    fn walls(&self) -> [Surface; 2] {
        let o = Point3::new(0.0, 0.0, 0.0);
        let n = self.normal();
        let axes = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let (big, small) = (Length::from_mm(self.big), Length::from_mm(self.small));
        let ring = Surface::Torus(
            if self.small < self.big {
                Torus::new(axes, big, small, Sense::Forward)
            } else {
                Torus::horn(axes, small, Sense::Forward)
            }
            .unwrap(),
        );
        let flat = Surface::Plane(Plane::new(Frame::new(o + n * self.d, n, Vec3::Y).unwrap()));
        [ring, flat]
    }

    /// The arc between the patch's two angles, traced; `None` where the trace gives no one curve.
    fn arc(&self) -> Option<Curve> {
        let [ring, flat] = self.walls();
        // the arc, traced over a box that holds it alone
        let arc: Vec<f64> = (0..=64)
            .map(|k| self.angle(self.v[0] + (self.v[1] - self.v[0]) * f64::from(k) / 64.0))
            .collect();
        let (lo, hi) = arc
            .iter()
            .fold((f64::MAX, 0.0_f64), |(l, h), &a| (l.min(a), h.max(a)));
        let (lo, hi) = (lo - 0.4 * lo, hi + 0.4 * (PI - hi));
        let turn = |x: f64| Arcs::turn(1.0).parameter(x);
        let over =
            Extent2d::from_bounds(turn(lo), turn(self.v[0]), turn(hi), turn(self.v[1])).unwrap();
        let reach = 4.0 * (self.big + self.small);
        let wide = Extent2d::from_bounds(-reach, -reach, reach, reach).unwrap();
        let traced = scx_ssi::general::intersect(
            &flat,
            &wide,
            &ring,
            &over,
            [Accuracy::ZERO; 2],
            Document::default().resolution(),
            Length::from_mm(1e-7),
            &mut Budget::new(1 << 18),
            &Stop::new(),
        )
        .ok()?;
        if traced.branches.len() != 1 {
            return None;
        }
        Some(Curve::Nurbs(traced.branches[0].curve.clone()))
    }

    /// The two faces on the arc `curve`; `None` where the patch has no width.
    fn body(&self, curve: Curve) -> Option<(Brep, [FaceId; 2], EdgeId)> {
        if over(self.v, 256).any(|t| self.far <= self.angle(t)) {
            return None;
        }
        let doc = Document::default();
        let (o, n) = (Point3::new(0.0, 0.0, 0.0), self.normal());
        let [ring, _] = self.walls();
        let Curve::Nurbs(net) = &curve else {
            panic!("a traced arc")
        };
        let domain = net.domain();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vertex = |d: &mut Draft, p: Point3| d.add_vertex(VertexRecord::new(p)).unwrap();
        let edge = |d: &mut Draft, curve: Curve, span: (f64, f64), ends: [VertexId; 2]| {
            let interval = Extent1d::new(span.0, span.1).unwrap();
            d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
                .unwrap()
        };
        let span = (domain.min(), domain.max());
        let (p, q) = (curve.point(span.0), curve.point(span.1));
        let (vp, vq) = (vertex(&mut d, p), vertex(&mut d, q));
        let shared = edge(&mut d, curve, span, [vp, vq]);
        // the arc runs from `v[0]` to `v[1]`, or back
        let up = (p.z - self.at(self.angle(self.v[0]), self.v[0]).z).abs()
            < (p.z - self.at(self.angle(self.v[1]), self.v[1]).z).abs();
        let ends = if up { [vp, vq] } else { [vq, vp] };

        // the patch: the arc from `v[0]` to `v[1]`, then round, back along the tube, and round
        let circle = |d: &mut Draft, k: usize| {
            let t = self.v[k];
            let (from, to) = (self.angle(t), self.far);
            let c = scx_curve::Circle::new(
                Frame::new(Point3::new(0.0, 0.0, self.small * sin(t)), Vec3::Z, Vec3::X).unwrap(),
                Length::from_mm(self.big + self.small * cos(t)),
                Sense::Forward,
            )
            .unwrap();
            let end = vertex(d, self.at(to, t));
            let span = (from, to);
            (edge(d, Curve::Circle(c), span, [ends[k], end]), end)
        };
        let (bottom, b) = circle(&mut d, 0);
        let (top, t) = circle(&mut d, 1);
        let out = Vec3::new(cos(self.far), sin(self.far), 0.0);
        let c = scx_curve::Circle::new(
            Frame::new(o + out * self.big, out.cross(Vec3::Z), out).unwrap(),
            Length::from_mm(self.small),
            Sense::Forward,
        )
        .unwrap();
        let span = (self.v[0], self.v[1]);
        let side = edge(&mut d, Curve::Circle(c), span, [b, t]);
        let way = |fwd: bool| if fwd { Sense::Forward } else { Sense::Reversed };
        // seen from outside, `u` to the right and `v` up, the patch lies right of the arc
        let patch = vec![
            (bottom, Sense::Forward),
            (side, Sense::Forward),
            (top, Sense::Reversed),
            (shared, way(!up)),
        ];
        // the plane's rectangle on the arc's chord
        let chord = (q - p) * (1.0 / (q - p).length());
        let line = |d: &mut Draft, a: VertexId, b: VertexId| {
            let (x, y) = (d.vertex(a).unwrap().point(), d.vertex(b).unwrap().point());
            let l = Curve::Line(Line::new(x, y - x).unwrap());
            edge(d, l, (0.0, 1.0), [a, b])
        };
        // towards the patch: across the chord, along the ring's `-y`
        let w = n.cross(chord);
        let run = w * (-w.y.signum() * self.run);
        let (x, y) = (vertex(&mut d, q + run), vertex(&mut d, p + run));
        let mut sheet = vec![
            (shared, Sense::Forward),
            (line(&mut d, vq, x), Sense::Forward),
            (line(&mut d, x, y), Sense::Forward),
            (line(&mut d, y, vp), Sense::Forward),
        ];
        // the arc the other way than the patch runs it, and the normal the loop then turns about
        let mut normal = n * chord.cross(run).dot(n).signum();
        if !up {
            normal *= -1.0;
            sheet.reverse();
            for u in &mut sheet {
                u.1 = way(matches!(u.1, Sense::Reversed));
            }
        }
        let sheet_on = Surface::Plane(Plane::new(
            Frame::new(o + n * self.d, normal, Vec3::Y).unwrap(),
        ));
        let mut ids = Vec::new();
        for (surface, uses) in [(sheet_on, sheet), (ring, patch)] {
            let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
            ids.push(
                d.add_face(FaceRecord::new(surface, [shell, shell], loops))
                    .unwrap(),
            );
        }
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        Some((body, [ids[0], ids[1]], shared))
    }

    /// Whether the cells decide the pair, and in what work.
    fn decided(&self, arc: &Curve) -> Option<(bool, u64)> {
        let (body, faces, edge) = self.body(arc.clone())?;
        let mut budget = Budget::new(1 << 24);
        let clean = plane_crease_clean(
            faces.map(|f| {
                let f = body.face(f).unwrap();
                (f, f.uv_box().unwrap())
            }),
            &[edge],
            ALLOWED,
            body.resolution().zone().mm(),
            &mut BTreeMap::new(),
            Cells::Most,
            &mut budget,
        );
        Some((clean, budget.used()))
    }
}

/// The leans tried, square to the ring's axis among them.
const LEANS: [f64; 5] = [0.5 * PI, 1.35, 1.0, 0.7, 2.0];

/// `n + 1` even places from `v[0]` to `v[1]`.
fn over(v: [f64; 2], n: u32) -> impl Iterator<Item = f64> {
    (0..=n).map(move |k| v[0] + (v[1] - v[0]) * f64::from(k) / f64::from(n))
}

/// The plane's face beside the patch, or below it across the ring's other wall where the patch
/// stops short of that wall: they meet along the arc alone.
#[test]
fn a_plane_and_a_ring_apart_but_for_their_arc_are_decided_in_few_cells() {
    let mut tried = 0;
    for lean in LEANS {
        for d in [-9.0, -3.0, 0.0, 5.0, 9.0] {
            for v in [[-0.6, 0.9], [0.4, 2.6], [2.2, 4.0]] {
                for run in [-6.0, 6.0] {
                    let mut c = Cut {
                        big: 20.0,
                        small: 7.0,
                        lean,
                        d,
                        v,
                        far: 0.0,
                        run,
                    };
                    if !over(v, 64).all(|t| c.cosine(t).abs() < 0.99) {
                        continue;
                    }
                    let most = over(v, 64).map(|t| c.angle(t)).fold(0.0, f64::max);
                    c.far = TAU - most - 0.4;
                    let (clean, work) = c.decided(&c.arc().unwrap()).unwrap();
                    assert!(clean && work <= 1_500, "{clean} {work} {c:?}");
                    tried += 1;
                }
            }
        }
    }
    assert!(tried > 100, "{tried}");
}

/// The plane's face over the ring's other wall, the patch ending before it, at it, and past it by
/// lengths about the allowance: near the ring's inside and its outside the plane is moved until the
/// section's two walls stand 1e-4 rad apart, on a ring, one whose hole is a thousandth of its tube
/// wide, and one with none. No pair that crosses by more than the allowance is cleared.
#[test]
fn a_ring_through_the_plane_again_is_never_cleared() {
    let (mut crossing, mut cleared) = (0, 0);
    for (big, small) in [(20.0, 7.0), (7.001, 7.0), (7.0, 7.0)] {
        for lean in [0.5 * PI, 1.0, 2.0] {
            for near in [1.0, 1e-4, 1e-8] {
                for v in [[PI - 0.7, PI + 0.7], [PI - 0.05, PI + 0.06], [-0.05, 0.05]] {
                    let mut c = Cut {
                        big,
                        small,
                        lean,
                        d: 0.0,
                        v,
                        far: 0.0,
                        run: 40.0,
                    };
                    let low =
                        |t: f64| cos(lean) * small * sin(t) - sin(lean) * (big + small * cos(t));
                    c.d = over(v, 512).map(low).fold(f64::NEG_INFINITY, f64::max) + near;
                    if !over(v, 512).all(|t| c.cosine(t).abs() < 1.0 - 1e-12) {
                        continue;
                    }
                    let wall = over(v, 256)
                        .map(|t| TAU - c.angle(t))
                        .fold(f64::MAX, f64::min);
                    let Some(arc) = c.arc() else {
                        continue;
                    };
                    for past in [-1e-2, 1e-5, 1e-4, 0.5] {
                        c.far = wall + past;
                        let Some((clean, _)) = c.decided(&arc) else {
                            continue;
                        };
                        let depth = c.depth();
                        assert!(!clean || depth <= ALLOWED, "{depth:e} {c:?}");
                        crossing += usize::from(depth > ALLOWED);
                        cleared += usize::from(clean);
                    }
                }
            }
        }
    }
    assert!(crossing > 20 && cleared > 40, "{crossing} {cleared}");
}
