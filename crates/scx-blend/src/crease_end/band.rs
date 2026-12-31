// Written for solidcorex. Apache-2.0.
//! The solid under a round's band whose surface is one section carried along a line, tangent
//! along a line to the plane face it was rolled off (row PF5189, [`super::EndSolid::Band`]):
//! a curvature-continuous round's band (its G2 section net, one rational Bézier section
//! moved along the rounded edge), as [`super::EndSolid::Slab`] is for a circular round's
//! cylinder. The section is convex and its control polygon too, so every question here is
//! one of a convex region of the plane square to the rulings.

use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_curve::{Curve, Line};
use scx_make::{BodyKind, MakeError, SplineBody, SplineEdge, SplineFace};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Plane, Surface};
use std::sync::Arc;

use super::PAST;
use crate::crease::unit;

/// The most control points of a section taken: a G4 section's (degree 13).
const MOST: usize = 14;

/// A band's section and frame: in the plane square to the band's rulings, `a` along `toward`
/// (along the plane face, away from the band) and `b` along `up` (the plane face's outward
/// normal), both from the section's foot on the tangent line. The section runs from that
/// foot `(0, 0)` to its other foot `(a_B, b_B)`, `a` falling, under the plane, convex. The
/// solid is what lies under it, behind the plane `a = a_B` and under the plane face:
/// `b <= 0`, `a >= a_B`, and `b <= c(a)` (the section's height) where `a < 0`. It runs on for
/// ever along `toward` and down, and along the rulings (made finite by [`Band::made`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Band {
    /// The band's face: its surface is the solid's top over the band.
    face: FaceId,
    /// The section's foot on the tangent line at the net's first ruling end.
    foot: Point3,
    axis: Vec3,
    toward: Vec3,
    up: Vec3,
    /// The section's control points `(a, b)` and weights, `n` of them.
    ctrl: [[f64; 3]; MOST],
    n: usize,
    /// How far the net's other ruling end lies from `foot` along `axis`.
    len: f64,
    /// Which net direction runs along the rulings.
    ruling: ParamAxis,
    /// Whether the net's section runs from the far foot to the foot (the reverse of `ctrl`).
    reversed: bool,
}

const fn across(a: ParamAxis) -> ParamAxis {
    match a {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

/// The real roots in `[lo, hi]` of the polynomial with Bernstein coefficients `c` on it, by
/// subdivision: a piece whose coefficients share one strict sign holds none (the convex hull
/// property); a piece narrower than the rounding of its ends holds one at its middle.
fn roots(c: &[f64], lo: f64, hi: f64, depth: u32, out: &mut Vec<f64>) {
    if c.iter().all(|x| *x > 0.0) || c.iter().all(|x| *x < 0.0) {
        return;
    }
    let mid = 0.5 * (lo + hi);
    if depth >= 60 || !(lo < mid && mid < hi) {
        if out.last().is_none_or(|l| mid - *l > 1e-12) {
            out.push(mid);
        }
        return;
    }
    // de Casteljau at the middle: the left half's coefficients and the right half's
    let mut level = c.to_vec();
    let mut left = Vec::with_capacity(c.len());
    let mut right = Vec::with_capacity(c.len());
    while let Some(first) = level.first() {
        left.push(*first);
        if let Some(last) = level.last() {
            right.push(*last);
        }
        level = level
            .iter()
            .zip(level.iter().skip(1))
            .map(|(p, q)| 0.5 * (p + q))
            .collect();
    }
    right.reverse();
    roots(&left, lo, mid, depth + 1, out);
    roots(&right, mid, hi, depth + 1, out);
}

impl Band {
    /// The band of face `face` on `surface` tangent along a line to the plane through `o` of
    /// outward unit normal `up`: its net's rows along one direction are one rational Bézier
    /// section moved along one line, an end of the section on the plane with its tangent
    /// there along it, every control point under the plane, and the control polygon closed
    /// by the solid's lines convex. `None` for any other surface.
    pub(crate) fn of(
        face: FaceId,
        surface: &Surface,
        o: Point3,
        up: Vec3,
        tol: f64,
    ) -> Option<Self> {
        let net = surface.exact_net()?;
        let pts = net.points();
        let weight = |r: usize, c: usize| net.weights().map_or(Some(1.0), |w| w.get(r, c).copied());
        for ruling in [ParamAxis::U, ParamAxis::V] {
            let (m, k) = match ruling {
                ParamAxis::U => (pts.nrows(), pts.ncols()),
                ParamAxis::V => (pts.ncols(), pts.nrows()),
            };
            let at = |i: usize, j: usize| -> Option<(Point3, f64)> {
                let (r, c) = match ruling {
                    ParamAxis::U => (i, j),
                    ParamAxis::V => (j, i),
                };
                let p = pts.get(r, c)?;
                Some((Point3::new(p[0], p[1], p[2]), weight(r, c)?))
            };
            let knots = net.knots(across(ruling));
            let one_span = knots.len() == 2 * k
                && knots.iter().take(k).all(|x| Some(x) == knots.first())
                && knots.iter().skip(k).all(|x| Some(x) == knots.last());
            if m < 2 || !(3..=MOST).contains(&k) || !one_span {
                continue;
            }
            let (first, _) = at(0, 0)?;
            let (last, _) = at(m - 1, 0)?;
            let Some(axis) = unit(last - first) else {
                continue;
            };
            let mut ruled = true;
            for i in 1..m {
                let shift = at(i, 0)?.0 - first;
                ruled &= (shift - axis * shift.dot(axis)).length() <= tol;
                for j in 0..k {
                    let ((p0, w0), (p, w)) = (at(0, j)?, at(i, j)?);
                    ruled &= (p - (p0 + shift)).length() <= tol && (w - w0).abs() <= 1e-12 * w0;
                }
            }
            if !ruled || axis.dot(up).abs() > 1e-9 {
                continue;
            }
            let row: Vec<(Point3, f64)> = (0..k).map(|j| at(0, j)).collect::<Option<_>>()?;
            let on = |p: Point3| (p - o).dot(up).abs() <= tol;
            let (row, reversed) = match (row.first(), row.last()) {
                (Some(s), _) if on(s.0) => (row, false),
                (_, Some(e)) if on(e.0) => (row.into_iter().rev().collect(), true),
                _ => continue,
            };
            let (foot, _) = *row.first()?;
            let (p1, _) = *row.get(1)?;
            let back = p1 - foot;
            let toward = unit(-(back - up * back.dot(up) - axis * back.dot(axis)))?;
            let mut ctrl = [[0.0; 3]; MOST];
            for (c, (p, w)) in ctrl.iter_mut().zip(&row) {
                let e = *p - foot;
                *c = [e.dot(toward), e.dot(up), *w];
            }
            let band = Self {
                face,
                foot,
                axis,
                toward,
                up,
                ctrl,
                n: k,
                len: (last - first).dot(axis),
                ruling,
                reversed,
            };
            // the tangent at the foot along the plane, every control point under it
            let flat = band.pts().get(1).is_some_and(|c| c[1].abs() <= tol);
            let under = band.pts().iter().all(|c| c[1] <= tol);
            return (flat && under && band.convex()).then_some(band);
        }
        None
    }

    /// The band's face.
    pub(crate) const fn face(&self) -> FaceId {
        self.face
    }

    /// Whether `q` lies past the tangent line, over the plane face's side.
    pub(crate) fn past_tangent(&self, q: Point3, tol: f64) -> bool {
        (q - self.foot).dot(self.toward) > tol
    }

    fn pts(&self) -> &[[f64; 3]] {
        self.ctrl.get(..self.n).unwrap_or(&[])
    }

    /// The section's other foot `(a_B, b_B)`.
    fn far(&self) -> [f64; 2] {
        self.pts().last().map_or([0.0, 0.0], |c| [c[0], c[1]])
    }

    /// Whether the weights are positive, `a` never rises along the control polygon and the
    /// polygon, closed down from the far foot, along a bottom, up a front and back along the
    /// plane, turns one way only: then the section (variation diminishing, for positive
    /// weights) and the solid are convex, and the section a graph `b = c(a)`.
    fn convex(&self) -> bool {
        let [ab, bb] = self.far();
        if ab.partial_cmp(&0.0) != Some(core::cmp::Ordering::Less)
            || self
                .pts()
                .iter()
                .any(|c| c[2].partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater))
        {
            return false;
        }
        if self
            .pts()
            .windows(2)
            .any(|w| matches!(w, [p, q] if q[0] > p[0]))
        {
            return false;
        }
        let low = bb.min(0.0) - 1.0;
        let mut poly: Vec<[f64; 2]> = self.pts().iter().map(|c| [c[0], c[1]]).collect();
        poly.extend([[ab, low], [1.0, low], [1.0, 0.0]]);
        let scale = poly
            .iter()
            .fold(1.0_f64, |m, p| m.max(p[0].abs()).max(p[1].abs()));
        let nq = poly.len();
        let mut sign = 0.0_f64;
        for i in 0..nq {
            let (Some(p), Some(q), Some(r)) =
                (poly.get(i), poly.get((i + 1) % nq), poly.get((i + 2) % nq))
            else {
                return false;
            };
            let c = (q[0] - p[0]) * (r[1] - q[1]) - (q[1] - p[1]) * (r[0] - q[0]);
            if c.abs() <= 1e-12 * scale * scale {
                continue;
            }
            if sign == 0.0 {
                sign = c.signum();
            } else if c.signum() != sign {
                return false;
            }
        }
        true
    }

    /// The section's point `(a, b)` and tangent at `s` in `[0, 1]` (from the foot on).
    fn eval(&self, s: f64) -> ([f64; 2], [f64; 2]) {
        let mut h: Vec<[f64; 3]> = self
            .pts()
            .iter()
            .map(|c| [c[0] * c[2], c[1] * c[2], c[2]])
            .collect();
        let deg = h.len().saturating_sub(1) as f64;
        let lerp = |p: &[f64; 3], q: &[f64; 3]| {
            [
                p[0] + s * (q[0] - p[0]),
                p[1] + s * (q[1] - p[1]),
                p[2] + s * (q[2] - p[2]),
            ]
        };
        while h.len() > 2 {
            h = h
                .iter()
                .zip(h.iter().skip(1))
                .map(|(p, q)| lerp(p, q))
                .collect();
        }
        let (Some(p), Some(q)) = (h.first(), h.last()) else {
            return ([0.0; 2], [0.0; 2]);
        };
        let x = lerp(p, q);
        let dx = [
            deg * (q[0] - p[0]),
            deg * (q[1] - p[1]),
            deg * (q[2] - p[2]),
        ];
        let w = x[2];
        (
            [x[0] / w, x[1] / w],
            [
                (dx[0] * w - x[0] * dx[2]) / (w * w),
                (dx[1] * w - x[1] * dx[2]) / (w * w),
            ],
        )
    }

    /// The parameter where the section's `a` is `a` (one: `a` falls along it).
    fn at_a(&self, a: f64) -> Option<f64> {
        let c: Vec<f64> = self.pts().iter().map(|p| p[2] * (p[0] - a)).collect();
        let mut out = Vec::new();
        roots(&c, 0.0, 1.0, 0, &mut out);
        out.first().copied()
    }

    /// Whether `(a, b)` lies in the solid's section.
    fn holds(&self, [a, b]: [f64; 2]) -> bool {
        let [ab, _] = self.far();
        if b > 0.0 || a < ab {
            return false;
        }
        if a >= 0.0 {
            return true;
        }
        self.at_a(a).is_some_and(|s| b <= self.eval(s).0[1])
    }

    fn flat(&self, e: Vec3) -> [f64; 2] {
        [e.dot(self.toward), e.dot(self.up)]
    }

    /// The interval of `t` where `o + t d` lies in the solid: the least and the greatest of
    /// its crossings with the section's boundary (the plane face's line, the back line, the
    /// section), or for ever along the recession cone; `None` where it misses or only
    /// touches.
    pub(crate) fn chord(&self, o: Point3, d: Vec3) -> Option<[f64; 2]> {
        let p = self.flat(o - self.foot);
        let dd = self.flat(d);
        if dd == [0.0, 0.0] {
            return self.holds(p).then_some([f64::NEG_INFINITY, f64::INFINITY]);
        }
        let [ab, bb] = self.far();
        let mut ts: Vec<f64> = Vec::new();
        if dd[1] != 0.0 {
            let t = -p[1] / dd[1];
            if p[0] + t * dd[0] >= 0.0 {
                ts.push(t);
            }
        }
        if dd[0] != 0.0 {
            let t = (ab - p[0]) / dd[0];
            if p[1] + t * dd[1] <= bb {
                ts.push(t);
            }
        }
        let c: Vec<f64> = self
            .pts()
            .iter()
            .map(|q| q[2] * ((q[0] - p[0]) * dd[1] - (q[1] - p[1]) * dd[0]))
            .collect();
        let mut ss = Vec::new();
        roots(&c, 0.0, 1.0, 0, &mut ss);
        let len2 = dd[0] * dd[0] + dd[1] * dd[1];
        for s in ss {
            let ([a, b], _) = self.eval(s);
            ts.push(((a - p[0]) * dd[0] + (b - p[1]) * dd[1]) / len2);
        }
        if dd[0] >= 0.0 && dd[1] <= 0.0 {
            ts.push(f64::INFINITY);
        }
        if dd[0] <= 0.0 && dd[1] >= 0.0 {
            ts.push(f64::NEG_INFINITY);
        }
        let lo = ts.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = ts.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
            return None;
        }
        let t = match (lo.is_finite(), hi.is_finite()) {
            (true, true) => 0.5 * (lo + hi),
            (true, false) => lo + 1.0,
            (false, true) => hi - 1.0,
            (false, false) => 0.0,
        };
        self.holds([p[0] + t * dd[0], p[1] + t * dd[1]])
            .then_some([lo, hi])
    }

    /// The outward unit normal of the solid at `at` on its top: the plane face's, or the
    /// section's at `at`'s `a`.
    fn normal(&self, at: Point3) -> Option<Vec3> {
        let [a, _] = self.flat(at - self.foot);
        if a >= 0.0 {
            return Some(self.up);
        }
        let (_, t) = self.eval(self.at_a(a)?);
        unit(self.toward * t[1] - self.up * t[0])
    }

    /// [`super::EndSolid::reach`]: the solid is convex with `at` on its top, so its tangent
    /// plane there bounds it.
    pub(crate) fn reach(&self, at: Point3, w: f64, d: Vec3) -> Option<f64> {
        let into = -d.dot(self.normal(at)?);
        (into > 0.0).then_some(w / into)
    }

    /// The solid made finite over the box `b`, its top the band's face's own surface: the
    /// net's length along the rulings (the box must lie within it, else `None`), `PAST`
    /// beyond the box along `toward` and down. Laid out face by face ([`scx_make::spline_body`]):
    /// the band, the plane face's strip, front, bottom, back and the two ends.
    ///
    /// # Errors
    ///
    /// The maker's.
    pub(crate) fn made(
        &self,
        b: &Extent3d,
        body: &Brep,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, MakeError> {
        let Some(surface) = body.face(self.face).map(|f| f.surface().clone()) else {
            return Ok(None);
        };
        let Some(net) = surface.exact_net() else {
            return Ok(None);
        };
        let corners = b.corners();
        let along = |q: &Point3| (*q - self.foot).dot(self.axis);
        let (lo, hi) = (self.len.min(0.0), self.len.max(0.0));
        if corners.iter().any(|q| along(q) <= lo || along(q) >= hi) {
            return Ok(None);
        }
        let [ab, bb] = self.far();
        let (mut far, mut low) = (0.0_f64, bb);
        for q in &corners {
            let [a, z] = self.flat(*q - self.foot);
            far = far.max(a);
            low = low.min(z);
        }
        let (far, low) = (far + PAST, low - PAST);
        let pt =
            |[a, z]: [f64; 2], x: f64| self.foot + self.toward * a + self.up * z + self.axis * x;
        let sec = [[0.0, 0.0], [ab, bb], [ab, low], [far, low], [far, 0.0]];
        // points: A, B, D, G, F at the first end (x 0) and the other (x len), interleaved
        let mut points = Vec::with_capacity(10);
        for q in sec {
            points.push(pt(q, 0.0));
            points.push(pt(q, self.len));
        }
        let (a, bf, d, g, f) = (0, 2, 4, 6, 8);
        let ends = |k: usize| -> Option<(Curve, Extent1d)> {
            let knots = net.knots(self.ruling);
            let t = if k == 0 {
                knots.first()?
            } else {
                knots.last()?
            };
            let c = net.iso(self.ruling, *t).ok()?;
            let dom = c.domain();
            Some((Curve::Nurbs(Arc::new(c)), dom))
        };
        let mut edges: Vec<SplineEdge> = Vec::new();
        let line = |p: usize, q: usize, points: &[Point3]| -> Option<SplineEdge> {
            Some(SplineEdge {
                curve: Curve::Line(Line::through(*points.get(p)?, *points.get(q)?).ok()?),
                interval: Extent1d::new(0.0, 1.0)?,
                ends: [p, q],
                accuracy: None,
            })
        };
        let mut pairs: Vec<[usize; 2]> = Vec::new();
        for k in 0..2 {
            // the section at each end: the net's boundary row, run as the net runs
            let Some((curve, dom)) = ends(k) else {
                return Ok(None);
            };
            let ends = if self.reversed {
                [bf + k, a + k]
            } else {
                [a + k, bf + k]
            };
            pairs.push(ends);
            edges.push(SplineEdge {
                curve,
                interval: dom,
                ends,
                accuracy: None,
            });
        }
        let add = |p: usize, q: usize, edges: &mut Vec<SplineEdge>, pairs: &mut Vec<[usize; 2]>| {
            let e = line(p, q, &points);
            if let Some(e) = e {
                edges.push(e);
                pairs.push([p, q]);
            }
        };
        for (p, q) in [(a, a + 1), (bf, bf + 1), (d, d + 1), (g, g + 1), (f, f + 1)] {
            add(p, q, &mut edges, &mut pairs);
        }
        for k in 0..2 {
            for (p, q) in [(bf, d), (d, g), (g, f), (f, a)] {
                add(p + k, q + k, &mut edges, &mut pairs);
            }
        }
        if edges.len() != 15 {
            return Ok(None);
        }
        // a loop through the points `cycle`, counter-clockwise about `normal`
        let lay = |cycle: &[usize], normal: Vec3| -> Option<Vec<(usize, Sense)>> {
            let mut newell = Vec3::new(0.0, 0.0, 0.0);
            for (i, p) in cycle.iter().enumerate() {
                let q = cycle.get((i + 1) % cycle.len())?;
                let (p, q) = (*points.get(*p)?, *points.get(*q)?);
                newell += (p - Point3::ORIGIN).cross(q - Point3::ORIGIN);
            }
            let mut cycle = cycle.to_vec();
            if newell.dot(normal) < 0.0 {
                cycle.reverse();
            }
            (0..cycle.len())
                .map(|i| {
                    let (p, q) = (*cycle.get(i)?, *cycle.get((i + 1) % cycle.len())?);
                    pairs.iter().position(|e| *e == [p, q]).map_or_else(
                        || {
                            pairs
                                .iter()
                                .position(|e| *e == [q, p])
                                .map(|i| (i, Sense::Reversed))
                        },
                        |i| Some((i, Sense::Forward)),
                    )
                })
                .collect()
        };
        let plane = |o: usize, z: Vec3, x: Vec3| -> Option<Surface> {
            Some(Surface::Plane(Plane::new(Frame::new(
                *points.get(o)?,
                z,
                x,
            )?)))
        };
        let (up, tw, ax) = (self.up, self.toward, self.axis);
        let planes = [
            (vec![a, f, f + 1, a + 1], a, up, tw),
            (vec![f, g, g + 1, f + 1], f, tw, up),
            (vec![g, d, d + 1, g + 1], g, -up, tw),
            (vec![d, bf, bf + 1, d + 1], d, -tw, up),
            (vec![a, bf, d, g, f], a, -ax, tw),
            (vec![a + 1, f + 1, g + 1, d + 1, bf + 1], a + 1, ax, tw),
        ];
        let mut faces = Vec::with_capacity(7);
        for (cycle, o, z, x) in planes {
            let (Some(surface), Some(lp)) = (plane(o, z, x), lay(&cycle, z)) else {
                return Ok(None);
            };
            faces.push(SplineFace {
                surface,
                front: Sense::Forward,
                loops: vec![lp],
                pcurves: Vec::new(),
            });
        }
        // the band: its natural normal against the solid's outward one at the section's middle
        let (_, t) = self.eval(0.5);
        let mut along_v = self.toward * t[0] + self.up * t[1];
        if self.reversed {
            along_v = -along_v;
        }
        let natural = match self.ruling {
            ParamAxis::U => self.axis.cross(along_v),
            ParamAxis::V => along_v.cross(self.axis),
        };
        let outward = self.toward * t[1] - self.up * t[0];
        let front = if natural.dot(outward) > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let Some(lp) = lay(&[a, a + 1, bf + 1, bf], natural) else {
            return Ok(None);
        };
        faces.push(SplineFace {
            surface,
            front,
            loops: vec![lp],
            pcurves: Vec::new(),
        });
        let made = scx_make::spline_body(
            &SplineBody {
                points: points.clone(),
                edges,
                collapsed: Vec::new(),
                faces,
                kind: BodyKind::Solid,
            },
            cx,
        )?;
        Ok(Some(made.body))
    }
}
