// Written for solidcorex. Apache-2.0.
//! A face bounded by a slit alone, made the whole of its closed surface (the pin's
//! `complete_slits`, `slit_path`, `meridian_slit`, `torus_slit` and `seated`).
//!
//! A slit is a loop that runs out along a chain of edges and straight back: it encloses no
//! `(u, v)` area, yet on a closed surface it bounds all of it less a cut of none (a ball whose
//! one face is bounded by part of a meridian, out and back). The face is the surface's whole
//! domain, closed by its seams, so the slit is made one:
//! - on a sphere, the meridian the slit lies along is run on from its ends to the poles, out
//!   and back; a sphere whose meridians miss the slit (a great circle arc off them) is seated
//!   with its pole at the slit's start, as any frame about its centre is the same sphere;
//! - on a procedural revolution closed at both ends of its generator (two poles), the same
//!   along the meridian the slit lies on, its edges' exact pcurves a line along `v` at one `u`;
//! - on a NURBS surface closed round `u` alone with both ends of `v` one point (two poles), the
//!   same along the column at the first `u` knot, the seam line its seams run on;
//! - on a torus (a ring or a horn), the circle the slit lies along (round the tube or round
//!   the axis) is closed from the slit's end round to its start, and the other circle through
//!   the start is the second seam.
//!
//! The slit is read from its edges: a circle must be the seam line within the allowance, its
//! centre, plane and radius compared in closed form; any other curve must lie on it within the
//! allowance by the certified one-sided distance from the edge to the seam line's circle
//! ([`curve_curve_gap`]; on a sphere, to the half meridian from pole to pole, so no pole lies
//! inside it). The pin reads 16 samples of any curve. A slit off the seam lines, or one whose
//! distance does not decide, waits ([`Waits::Seamless`]), never a body of no volume.

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::{EdgeGeom, EdgeId, EdgeShape, FaceRecord, ShellId, VertexId, VertexRecord};
use scx_curve::{Circle, Curve};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::invert::Inversion;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Aim, Pole, Sphere, Surface, curve_curve_gap, pcurve_of};

use super::{
    Assembler, EdgeIn, Result, STEPS, Work, poles, reversed, revolution, seam_curve, with,
};
use crate::import::{BuildError, Waits};

/// The path a slit runs out along (the pin's `slit_path`): a loop that runs out along a chain
/// of edges and straight back along it, each edge used once each way, started at one of its
/// two turns; `None` for any other loop.
pub(super) fn slit_path(es: &[(EdgeId, Sense)]) -> Option<Vec<(EdgeId, Sense)>> {
    let n = es.len();
    if n < 2 || !n.is_multiple_of(2) {
        return None;
    }
    // A turn: a use followed by its edge the other way.
    let k = (0..n).find(|&k| {
        matches!((es.get((k + n - 1) % n), es.get(k)), (Some(a), Some(b)) if a.0 == b.0 && a.1 != b.1)
    })?;
    let ring: Vec<(EdgeId, Sense)> = es
        .iter()
        .skip(k)
        .chain(es.iter().take(k))
        .copied()
        .collect();
    let (out, back) = ring.split_at(n / 2);
    back.iter()
        .rev()
        .zip(out)
        .all(|(b, o)| b.0 == o.0 && b.1 != o.1)
        .then(|| out.to_vec())
}

/// A circle as its centre, unit normal and radius.
#[derive(Clone, Copy)]
pub(super) struct Ring {
    centre: Point3,
    normal: Vec3,
    radius: f64,
}

impl Ring {
    pub(super) fn of(k: &Circle) -> Self {
        Self {
            centre: k.frame().origin(),
            normal: k.frame().z().as_vec(),
            radius: k.radius().mm(),
        }
    }

    /// Whether `curve` lies on this circle within `reach` (its centre, plane and radius, in
    /// closed form): every point of a circle of centre `c'`, normal `n'` and radius `r'` is
    /// within `|c' - c| + r' |n' x n|` of the plane and `|c' - c| + |r' - r|` of the radius.
    pub(super) fn holds(&self, curve: &Curve, reach: f64) -> bool {
        let Curve::Circle(k) = curve else {
            return false;
        };
        let (c, n, r) = (k.frame().origin(), k.frame().z().as_vec(), k.radius().mm());
        let off = (c - self.centre).length();
        off + r * n.cross(self.normal).length() <= reach && off + (r - self.radius).abs() <= reach
    }

    /// This circle started at `from` (a point off its centre), run about its normal.
    fn circle(&self, from: Point3) -> Option<Circle> {
        let x = (from - self.centre).normalized()?.as_vec();
        let frame = Frame::new(self.centre, self.normal, x)?;
        Circle::new(frame, Length::from_mm(self.radius), Sense::Forward).ok()
    }
}

impl Assembler<'_> {
    /// Splices into one loop, on a face of a closed surface, each slit loop whose two turns
    /// are vertices of two other loops (row PF3779: a cylinder's seam written as a loop of its
    /// own, out and back, beside its two rim circles): the loop through the first, out along
    /// the slit, round the second, and back. That is the face's seam as a seamed face writes
    /// it, and the writer lifts it as one. A slit that touches no other loop (PF3202's bore
    /// line, a pole-to-pole seam beside a cap hole) or one other loop only stays a loop of its
    /// own. Decided from the topology alone, before any seam is sought.
    ///
    /// The pin drops a slit that is not the outer bound and whose edges this face alone uses
    /// and then seams the face; scx keeps the file's seam edge (it is on the seam line, or the
    /// writer refuses the face) and drops no loop, so the slit beside a cap hole keeps its side
    /// (docs/12 `sphere-seam-loop-read-as-slit`).
    pub(super) fn seam_slits(&mut self, fi: usize) {
        loop {
            let Some(f) = self.faces.get(fi) else { return };
            let d = f.surface.domain();
            if f.loops.len() < 3 || (d.u.period().is_none() && d.v.period().is_none()) {
                return;
            }
            let at = |skip: usize, v: VertexId| {
                f.loops
                    .iter()
                    .enumerate()
                    .filter(|&(k, _)| k != skip)
                    .find_map(|(k, l)| {
                        l.iter()
                            .position(|&u| self.start_of(u) == Some(v))
                            .map(|i| (k, i))
                    })
            };
            let found = f.loops.iter().enumerate().find_map(|(s, l)| {
                let path = slit_path(l)?;
                let (&first, &last) = (path.first()?, path.last()?);
                let a = at(s, self.start_of(first)?)?;
                let b = at(s, self.start_of((last.0, last.1.reversed()))?)?;
                (a.0 != b.0).then_some((s, path, a, b))
            });
            let Some((s, path, (k0, i0), (k1, i1))) = found else {
                return;
            };
            let (Some(l0), Some(l1)) = (f.loops.get(k0), f.loops.get(k1)) else {
                return;
            };
            let back = path.iter().rev().map(|&(e, sense)| (e, sense.reversed()));
            let merged: Vec<(EdgeId, Sense)> = l0
                .iter()
                .take(i0)
                .copied()
                .chain(path.iter().copied())
                .chain(l1.iter().skip(i1).chain(l1.iter().take(i1)).copied())
                .chain(back)
                .chain(l0.iter().skip(i0).copied())
                .collect();
            let Some(f) = self.faces.get_mut(fi) else {
                return;
            };
            // The merged loop takes the earlier place (the outer bound first, as given).
            if let Some(l) = f.loops.get_mut(k0.min(k1)) {
                *l = merged;
            }
            let mut gone = [s, k0.max(k1)];
            gone.sort_unstable();
            for k in gone.into_iter().rev() {
                if k < f.loops.len() {
                    f.loops.remove(k);
                }
            }
        }
    }

    /// Completes face `fi` where its one loop is a slit alone on a sphere, a torus or a
    /// revolution with two poles:
    /// `Ok(true)` when done, `Ok(false)` when the face is not such a face, and
    /// [`Waits::Seamless`] when the slit is off its surface's seam lines.
    pub(super) fn complete_slit(&mut self, fi: usize, work: &mut Work<'_>) -> Result<bool> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(false);
        };
        let ([lp], true) = (f.loops.as_slice(), f.points.is_empty()) else {
            return Ok(false);
        };
        let Some(path) = slit_path(lp) else {
            return Ok(false);
        };
        let (entity, surface) = (f.entity, f.surface.clone());
        let (merged, seated) = match &surface {
            Surface::Torus(t) => {
                // A horn torus's slit from its pinch has no circle round the axis through its
                // start: the seam pass takes it, pole to pole.
                let from_pole = t.pole().is_some_and(|pole| {
                    path.first()
                        .and_then(|&f| self.start_of(f))
                        .and_then(|v| self.point_of(v))
                        .is_some_and(|p| (p - pole.point).length() <= self.allowance())
                });
                if from_pole {
                    return Ok(false);
                }
                (self.torus_slit(entity, &path, &surface, work)?, None)
            }
            Surface::Sphere(s) => match self.meridian_slit(entity, &path, s, work)? {
                Some(m) => (Some(m), None),
                None => match self.seated(&path, s, work) {
                    Some(seat) => (
                        self.meridian_slit(entity, &path, &seat, work)?,
                        Some(Surface::Sphere(seat)),
                    ),
                    None => (None, None),
                },
            },
            Surface::Procedural(_) | Surface::Nurbs(_) => {
                // Closed at both poles (the pin's `closed_at_poles`: a revolution with both ends
                // of its generator on its axis, or a spline closed round `u` alone with both
                // ends of `v` one point); an open one's slit bounds nothing, and is refused for
                // that later.
                if matches!(surface, Surface::Procedural(_)) && revolution(&surface).is_none() {
                    return Ok(false);
                }
                let [south, north] = poles(&surface)[..] else {
                    return Ok(false);
                };
                // Both poles one point and the slit a loop at it: an open surface too.
                let closed = matches!(
                    (path.first(), path.last()),
                    (Some(&f), Some(&l)) if self.start_of(f) == self.start_of((l.0, l.1.reversed()))
                );
                if closed && (south.point - north.point).length() <= self.allowance() {
                    return Ok(false);
                }
                let merged = match &surface {
                    Surface::Nurbs(n) => {
                        self.column_slit(entity, &path, &surface, n, [south, north], work)?
                    }
                    _ => self.revolution_slit(entity, &path, &surface, [south, north])?,
                };
                (merged, None)
            }
            _ => return Ok(false),
        };
        let Some(merged) = merged else {
            return Err(BuildError::Pending {
                entity,
                waits: Waits::Seamless,
            });
        };
        if let Some(f) = self.faces.get_mut(fi) {
            if let Some(s) = seated {
                f.surface = s;
            }
            f.loops = vec![merged];
        }
        Ok(true)
    }

    /// Whether edge `x` (not a circle, or a circle off the centre) lies on `circle` over `[0, over]` within the
    /// allowance ([`Self::lies_along`]).
    fn lies_on(&self, x: &EdgeIn, circle: &Circle, over: f64, work: &mut Work<'_>) -> bool {
        Extent1d::new(0.0, over)
            .is_some_and(|arc| self.lies_along(x, &Curve::Circle(*circle), &arc, work))
    }

    /// Whether edge `x` lies on `line` over `over` within the allowance: certified, by the
    /// one-sided distance from it to that run ([`curve_curve_gap`]). A distance that does not
    /// decide is not on it.
    fn lies_along(&self, x: &EdgeIn, line: &Curve, over: &Extent1d, work: &mut Work<'_>) -> bool {
        let reach = self.allowance();
        curve_curve_gap(
            &x.curve,
            &x.interval,
            line,
            over,
            Aim::Against(reach),
            work.budget,
            work.stop,
        )
        .is_ok_and(|b| b.exceeds(reach) == Some(false))
    }

    /// Whether the vertex `v` is at `p`, within the allowance.
    fn at(&self, v: VertexId, p: Point3) -> bool {
        self.point_of(v)
            .is_some_and(|q| (q - p).length() <= self.allowance())
    }

    /// The edge of `curve` over `interval` from `a` to `b`, added to the build as a seam.
    fn slit_edge(
        &mut self,
        entity: u64,
        curve: Curve,
        interval: Extent1d,
        ends: [VertexId; 2],
        owed: Option<Owed>,
    ) -> Result<EdgeId> {
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            },
            ends,
        ))?;
        self.edges.push(EdgeIn {
            entity,
            id,
            curve,
            interval,
            ends,
            file: false,
            owed,
        });
        Ok(id)
    }

    /// The arc of the circle about `centre` (unit `normal`) from `p` the way `toward` lies
    /// (a direction at `p` in the circle's plane) round to `q`, as a curve and interval;
    /// `None` where the arc is no longer than the allowance or a whole turn.
    fn arc(
        &self,
        centre: Point3,
        normal: Vec3,
        p: Point3,
        toward: Vec3,
        q: Point3,
    ) -> Option<(Curve, Extent1d)> {
        let x = (p - centre).normalized()?.as_vec();
        let y = normal.cross(x);
        let y = if toward.dot(y) >= 0.0 { y } else { -y };
        let d = q - centre;
        let theta = fmath::atan2(d.dot(y), d.dot(x)).rem_euclid(TAU);
        let radius = (p - centre).length();
        // A NaN is no arc either.
        if theta.is_nan() || theta * radius <= self.allowance() {
            return None;
        }
        let frame = Frame::new(centre, x.cross(y), x)?;
        let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward).ok()?;
        Some((Curve::Circle(circle), Extent1d::new(0.0, theta)?))
    }

    /// The direction the path arrives at its end in: from a point of its last edge a step
    /// ([`STEPS`]) before its end to the end.
    fn arriving(&self, last: (EdgeId, Sense), end: Point3) -> Option<Vec3> {
        let e = self.edge_in(last.0)?;
        let (lo, hi) = (e.interval.min(), e.interval.max());
        let step = (hi - lo) / STEPS as f64;
        let t = if last.1 == Sense::Forward {
            hi - step
        } else {
            lo + step
        };
        Some(end - e.curve.point(t))
    }

    /// A slit along a circle of a torus, ring or horn (the pin's `torus_slit`): that circle
    /// closed from the slit's end round to its start, the way the slit runs, and the other
    /// circle through the start; the loop runs round the first, the second, the first back and the
    /// second back, turned to run counter-clockwise about the natural normal (the certified
    /// sign of its exact pcurves). `None` when the slit is off both circles.
    fn torus_slit(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
        work: &mut Work<'_>,
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let Surface::Torus(t) = surface else {
            return Ok(None);
        };
        let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
            return Ok(None);
        };
        let (Some(a), Some(b)) = (
            self.start_of(first),
            self.start_of((last.0, last.1.reversed())),
        ) else {
            return Ok(None);
        };
        let (Some(pa), Some(pb)) = (self.point_of(a), self.point_of(b)) else {
            return Ok(None);
        };
        let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
        let off = pa - o;
        let h = off.dot(z);
        let Some(radial) = (off - z * h).normalized() else {
            return Ok(None);
        };
        let radial = radial.as_vec();
        let tube = Ring {
            centre: o + radial * t.major().mm(),
            normal: radial.cross(z),
            radius: (pa - (o + radial * t.major().mm())).length(),
        };
        let ring = Ring {
            centre: o + z * h,
            normal: z,
            radius: (pa - (o + z * h)).length(),
        };
        let reach = self.allowance();
        // Each edge on the circle: a circle in closed form, another curve certified.
        let along = |s: &Self, k: &Ring, work: &mut Work<'_>| {
            path.iter().all(|&(e, _)| {
                s.edge_in(e).is_some_and(|x| match &x.curve {
                    Curve::Circle(_) => k.holds(&x.curve, reach),
                    _ => k.circle(pa).is_some_and(|c| s.lies_on(x, &c, TAU, work)),
                })
            })
        };
        let (circle, other) = if along(self, &tube, work) {
            (tube, ring)
        } else if along(self, &ring, work) {
            (ring, tube)
        } else {
            return Ok(None);
        };
        let mut round = path.to_vec();
        if a != b {
            let Some(toward) = self.arriving(last, pb) else {
                return Ok(None);
            };
            let Some((curve, interval)) = self.arc(circle.centre, circle.normal, pb, toward, pa)
            else {
                return Ok(None);
            };
            round.push((
                self.slit_edge(entity, curve, interval, [b, a], None)?,
                Sense::Forward,
            ));
        }
        let Some(x) = (pa - other.centre).normalized() else {
            return Ok(None);
        };
        let x = x.as_vec();
        let Some(frame) = Frame::new(other.centre, other.normal, x) else {
            return Ok(None);
        };
        let Ok(full) = Circle::new(frame, Length::from_mm(other.radius), Sense::Forward) else {
            return Ok(None);
        };
        let Some(whole) = Extent1d::new(0.0, TAU) else {
            return Ok(None);
        };
        let second = self.slit_edge(entity, Curve::Circle(full), whole, [a, a], None)?;
        let mut merged = round.clone();
        merged.push((second, Sense::Forward));
        merged.extend(reversed(&round));
        merged.push((second, Sense::Reversed));
        let records = self
            .draft
            .exact_loops(surface, core::slice::from_ref(&merged), self.doc)
            .ok();
        let sides = [ShellId::from_raw(0); 2];
        Ok(
            match records
                .and_then(|r| FaceRecord::new(surface.clone(), sides, r).is_bounded_region())
            {
                Some(true) => Some(merged),
                Some(false) => Some(reversed(&merged)),
                None => None,
            },
        )
    }

    /// A slit along a meridian of sphere `s`, run on to its poles (the pin's
    /// `meridian_slit`): the meridian from the south pole to the north (the slit's path, with
    /// a seam from each end of it that is not at its pole), then back. `None` when the slit
    /// is off every meridian, or passes a pole within it.
    fn meridian_slit(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        s: &Sphere,
        work: &mut Work<'_>,
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let [south, north] = s.poles().map(|p| p.point);
        let c = s.frame().origin();
        let z = s.frame().z().as_vec();
        if self.half_meridian(path, s, work).is_none() {
            return Ok(None);
        }
        let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
            return Ok(None);
        };
        let (Some(a), Some(b)) = (
            self.start_of(first),
            self.start_of((last.0, last.1.reversed())),
        ) else {
            return Ok(None);
        };
        // How far up the meridian a vertex is: a pole's from its end, else its height.
        let height = |me: &Self, v: VertexId| -> Option<f64> {
            if me.at(v, south) {
                Some(f64::NEG_INFINITY)
            } else if me.at(v, north) {
                Some(f64::INFINITY)
            } else {
                me.point_of(v).map(|p| (p - c).dot(z))
            }
        };
        let (Some(ha), Some(hb)) = (height(self, a), height(self, b)) else {
            return Ok(None);
        };
        if !(ha != hb) {
            return Ok(None);
        }
        let (up, lower, upper) = if ha < hb {
            (path.to_vec(), a, b)
        } else {
            (reversed(path), b, a)
        };
        let mut merged = Vec::with_capacity(2 * up.len() + 4);
        if !self.at(lower, south) {
            let Some(e) = self.pole_seam_edge(entity, lower, south, c)? else {
                return Ok(None);
            };
            merged.push((e, Sense::Reversed));
        }
        merged.extend(up);
        if !self.at(upper, north) {
            let Some(e) = self.pole_seam_edge(entity, upper, north, c)? else {
                return Ok(None);
            };
            merged.push((e, Sense::Forward));
        }
        let back = reversed(&merged);
        merged.extend(back);
        Ok(Some(merged))
    }

    /// The way from the axis of sphere `s` to the half meridian that holds the whole of `path`
    /// (the pin's `on_meridian`: every point on one longitude), or `None`: the half through the
    /// edge middle farthest from the axis, as the pin reads its longitude at the sample farthest
    /// from it. Each edge a circle on that half meridian's circle, its middle on that half and no
    /// pole inside its arc; or another curve on the half meridian from pole to pole (certified).
    /// A path through a pole runs on two halves and is no meridian's.
    pub(super) fn half_meridian(
        &self,
        path: &[(EdgeId, Sense)],
        s: &Sphere,
        work: &mut Work<'_>,
    ) -> Option<Vec3> {
        let (c, z, r) = (s.frame().origin(), s.frame().z().as_vec(), s.radius().mm());
        let [south, north] = s.poles().map(|p| p.point);
        let reach = self.allowance();
        let mut farthest: Option<(f64, Vec3)> = None;
        for &(e, _) in path {
            let x = self.edge_in(e)?;
            let mid = x.curve.point(0.5 * (x.interval.min() + x.interval.max())) - c;
            let off = mid - z * mid.dot(z);
            if farthest.is_none_or(|(d, _)| off.length() > d) {
                farthest = Some((off.length(), off));
            }
        }
        let radial = farthest.and_then(|(_, off)| off.normalized())?.as_vec();
        // Started at the south pole, its normal turning it toward the slit.
        let half = Ring {
            centre: c,
            normal: radial.cross(z),
            radius: r,
        };
        for &(e, _) in path {
            let x = self.edge_in(e)?;
            // A circle off the centre (a small circle's arc within the allowance of the
            // meridian) is read as any other curve.
            let Some(k) = (match &x.curve {
                Curve::Circle(k) if (k.frame().origin() - c).length() <= reach => Some(k),
                _ => None,
            }) else {
                if !half
                    .circle(south)
                    .is_some_and(|k| self.lies_on(x, &k, core::f64::consts::PI, work))
                {
                    return None;
                }
                continue;
            };
            let mid = x.curve.point(0.5 * (x.interval.min() + x.interval.max())) - c;
            let on_half = mid.dot(radial) > 0.0;
            if !half.holds(&x.curve, reach) || !on_half {
                return None;
            }
            let (lo, hi) = (x.interval.min(), x.interval.max());
            let pad = reach / r;
            for p in [south, north] {
                let d = p - k.frame().origin();
                let at = fmath::atan2(d.dot(k.frame().y().as_vec()), d.dot(k.frame().x().as_vec()));
                let at = lo + (at - lo).rem_euclid(TAU);
                if at > lo + pad && at < hi - pad {
                    return None;
                }
            }
        }
        Some(radial)
    }

    /// A slit along a meridian of a revolution closed at both ends of its generator (the pin's
    /// `meridian_slit` on `Kind::Revolved`, its `on_meridian` read in closed form): every edge's
    /// pcurve a line along `v` (the generator turned, [`pcurve_of`]) on one meridian `u`, its
    /// middle within the allowance of that meridian's point there; the slit run on from its
    /// lower end to the south pole and from its upper end to the north along that meridian
    /// ([`seam_curve`]: the generator turned, exactly on a quarter line), out and back. `None`
    /// when an edge is off the meridian or its pcurve is not one, or both ends are at one height.
    fn revolution_slit(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
        [south, north]: [Pole; 2],
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let Some((u, [va, vb])) = self.revolution_meridian(path, surface) else {
            return Ok(None);
        };
        self.run_to_poles(entity, path, surface, [south, north], u, [va, vb])
    }

    /// The meridian `u` of revolution `surface` that holds the whole of `path` (the pin's
    /// `on_meridian` on `Kind::Revolved`, read in closed form), and the `v` the path leaves its
    /// start at and arrives at its end at: every edge's pcurve a line along `v` (the generator
    /// turned, [`pcurve_of`]) on one meridian `u`, its middle within the allowance of that
    /// meridian's point there. `None` when an edge is off the meridian or its pcurve is not one.
    pub(super) fn revolution_meridian(
        &self,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
    ) -> Option<(f64, [f64; 2])> {
        let (res, reach) = (self.doc.resolution(), self.allowance());
        let mut u0: Option<f64> = None;
        // The `v` the path leaves its start at and arrives at its end at.
        let (mut va, mut vb) = (None, None);
        for (i, &(e, sense)) in path.iter().enumerate() {
            let x = self.edge_in(e)?;
            let pc = pcurve_of(&x.curve, surface, x.interval, res).ok()?;
            let (lo, hi) = (x.interval.min(), x.interval.max());
            let (a, b, m) = (pc.point(lo), pc.point(hi), pc.point(0.5 * (lo + hi)));
            if a.x != b.x || a.x != m.x {
                return None;
            }
            let u = *u0.get_or_insert(a.x);
            if (surface.point(with(m, 0, u)) - surface.point(m)).length() > reach {
                return None;
            }
            let (from, to) = if sense == Sense::Forward {
                (a.y, b.y)
            } else {
                (b.y, a.y)
            };
            if i == 0 {
                va = Some(from);
            }
            vb = Some(to);
        }
        Some((u0?, [va?, vb?]))
    }

    /// A slit along a meridian of a NURBS surface closed round `u` alone with a pole at each
    /// end of `v` (the pin's `meridian_slit` on `Kind::Iso`, its `on_meridian_at`): the
    /// meridian is the iso line at the `u` of the first edge's middle (its foot on the
    /// surface), and every edge must lie within the allowance of it, by the certified one-sided
    /// distance ([`Self::lies_along`], where the pin takes 16 samples); the heights the
    /// meridian's `v` at the slit's two ends (each end's foot on it, within the allowance, as
    /// the pin projects them); then run on to the poles along it ([`Self::run_to_poles`]: the
    /// surface's own iso curve there, [`seam_curve`]). `None` when an edge is off that
    /// meridian or an end's foot is not on it.
    ///
    /// The pin takes only the column at the first `u` knot. Any meridian serves as the seam
    /// line once the iso curve is cut there ([`seam_curve`] inserts the knot), so a slit on
    /// another one builds rather than waiting. A degenerate torus that scx writes in closed form
    /// is read back as its NURBS form with its seam slit off that column (the pin writes the
    /// NURBS form itself, so it never meets this).
    fn column_slit(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
        n: &NurbsSurface<3>,
        poles: [Pole; 2],
        work: &mut Work<'_>,
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let reach = self.allowance();
        let Some((u, column, over)) = self.column_of(path, surface, n, work) else {
            return Ok(None);
        };
        let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
            return Ok(None);
        };
        // The column's `v` at each end: its foot there (the certified search, charged to the
        // build's budget), within the allowance.
        let mut vs = [0.0; 2];
        for (v, end) in vs.iter_mut().zip([
            self.start_of(first),
            self.start_of((last.0, last.1.reversed())),
        ]) {
            let Some(p) = end.and_then(|x| self.point_of(x)) else {
                return Ok(None);
            };
            match column.invert_within(p, Some(&over), work.budget, work.stop) {
                Ok(Inversion::Inside(f)) if f.distance <= reach => *v = f.at,
                _ => return Ok(None),
            }
        }
        let [va, vb] = vs;
        self.run_to_poles(entity, path, surface, poles, u, [va, vb])
    }

    /// The meridian of `surface`, the spline `n` closed round `u` alone, that holds the whole of
    /// `path`: its `u`, that of the first edge's middle's foot brought into the knots, and the
    /// spline's iso curve there over its range. `None` when an edge is not certified within the
    /// allowance of it ([`Self::lies_along`]).
    pub(super) fn column_of(
        &self,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
        n: &NurbsSurface<3>,
        work: &mut Work<'_>,
    ) -> Option<(f64, Curve, Extent1d)> {
        let (ulo, uhi) = n.knot_vector(ParamAxis::U).ends();
        let (lo, hi) = n.knot_vector(ParamAxis::V).ends();
        let first = self.edge_in(path.first()?.0)?;
        let mid = first.curve.point(first.interval.mid());
        let foot = surface
            .invert(mid, None, None, work.budget, work.stop)
            .ok()?;
        let mut u = foot.into_foot().at.x;
        if let Some(period) = n.period(ParamAxis::U) {
            u = ulo + (u - ulo).rem_euclid(period);
            if u >= uhi {
                u = ulo;
            }
        }
        let column = Curve::Nurbs(Arc::new(n.iso(ParamAxis::U, u).ok()?));
        let over = Extent1d::new(lo, hi)?;
        for &(e, _) in path {
            if !self.lies_along(self.edge_in(e)?, &column, &over, work) {
                return None;
            }
        }
        Some((u, column, over))
    }

    /// The slit `path` along the meridian `u` of `surface` (a revolution's, or a spline's
    /// column), leaving its start at `va` and arriving at its end at `vb` (its `v` there), run
    /// on from its lower end to the south pole and from its upper end to the north along that
    /// meridian ([`seam_curve`], through a new vertex at each pole), out and back. A pole's
    /// vertex counts as its end. `None` when both ends are at one height or a meridian edge
    /// cannot be made.
    fn run_to_poles(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
        [south, north]: [Pole; 2],
        u: f64,
        [va, vb]: [f64; 2],
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
            return Ok(None);
        };
        let (Some(a), Some(b)) = (
            self.start_of(first),
            self.start_of((last.0, last.1.reversed())),
        ) else {
            return Ok(None);
        };
        // How far up the meridian a vertex is: a pole's from its end, else its `v`.
        let height = |me: &Self, x: VertexId, v: f64| {
            if me.at(x, south.point) {
                f64::NEG_INFINITY
            } else if me.at(x, north.point) {
                f64::INFINITY
            } else {
                v
            }
        };
        let (ha, hb) = (height(self, a, va), height(self, b, vb));
        if !(ha != hb) {
            return Ok(None);
        }
        let (up, lower, upper, vl, vu) = if ha < hb {
            (path.to_vec(), a, b, va, vb)
        } else {
            (reversed(path), b, a, vb, va)
        };
        let mut merged = Vec::with_capacity(2 * up.len() + 4);
        if !self.at(lower, south.point) {
            let from = Point2 { x: u, y: vl };
            let Some(e) = self.meridian_edge(entity, lower, from, south, surface)? else {
                return Ok(None);
            };
            merged.push((e, Sense::Reversed));
        }
        merged.extend(up);
        if !self.at(upper, north.point) {
            let from = Point2 { x: u, y: vu };
            let Some(e) = self.meridian_edge(entity, upper, from, north, surface)? else {
                return Ok(None);
            };
            merged.push((e, Sense::Forward));
        }
        let back = reversed(&merged);
        merged.extend(back);
        Ok(Some(merged))
    }

    /// The meridian of revolution `surface` from vertex `v` at `from` to `pole`, through a new
    /// vertex at the pole ([`seam_curve`]).
    fn meridian_edge(
        &mut self,
        entity: u64,
        v: VertexId,
        from: Point2,
        pole: Pole,
        surface: &Surface,
    ) -> Result<Option<EdgeId>> {
        let Some((curve, interval)) = seam_curve(surface, from, with(from, 1, pole.v)) else {
            return Ok(None);
        };
        let w = self.draft.add_vertex(VertexRecord::new(pole.point))?;
        // A pole read from samples is owed on the edge run to it.
        let owed = super::pole_owed(surface);
        Ok(Some(self.slit_edge(
            entity,
            curve,
            interval,
            [v, w],
            owed,
        )?))
    }

    /// The meridian arc from vertex `v` to `pole` of the sphere about `centre`, through a new
    /// vertex at the pole.
    fn pole_seam_edge(
        &mut self,
        entity: u64,
        v: VertexId,
        pole: Point3,
        centre: Point3,
    ) -> Result<Option<EdgeId>> {
        let Some(p) = self.point_of(v) else {
            return Ok(None);
        };
        let x = p - centre;
        let toward = (pole - centre) - x * ((pole - centre).dot(x) / x.dot(x));
        let normal = x.cross(toward);
        let Some(normal) = normal.normalized() else {
            return Ok(None);
        };
        let Some((curve, interval)) = self.arc(centre, normal.as_vec(), p, toward, pole) else {
            return Ok(None);
        };
        let w = self.draft.add_vertex(VertexRecord::new(pole))?;
        Ok(Some(self.slit_edge(
            entity,
            curve,
            interval,
            [v, w],
            None,
        )?))
    }

    /// Sphere `s` seated on a slit along a great circle off its meridians (the pin's
    /// `seated`): the same sphere with its north pole at the slit's start, its x axis through
    /// the slit's middle, so the great circle is a meridian. `None` when an edge is no great circle of the sphere.
    fn seated(&self, path: &[(EdgeId, Sense)], s: &Sphere, work: &mut Work<'_>) -> Option<Sphere> {
        let (c, r) = (s.frame().origin(), s.radius().mm());
        let reach = self.allowance();
        let &(e, _) = path.first()?;
        let first = self.edge_in(e)?;
        let (lo, hi) = (first.interval.min(), first.interval.max());
        let start = first.curve.point(lo);
        // A circle about the sphere's centre is a great circle, its plane its own; a small
        // circle's arc (one a writer leaves within the allowance of a great circle's) and
        // another curve take the plane through the centre, its start and its middle.
        let n = match &first.curve {
            Curve::Circle(k) if (k.frame().origin() - c).length() <= reach => {
                k.frame().z().as_vec()
            }
            other => (start - c)
                .cross(other.point(0.5 * (lo + hi)) - c)
                .normalized()?
                .as_vec(),
        };
        let great = Ring {
            centre: c,
            normal: n,
            radius: r,
        };
        // A circle about the centre is compared in closed form; any other curve, a small
        // circle's arc too, by its certified distance from the great circle.
        if !path.iter().all(|&(e, _)| {
            self.edge_in(e).is_some_and(|x| match &x.curve {
                Curve::Circle(k) if (k.frame().origin() - c).length() <= reach => {
                    great.holds(&x.curve, reach)
                }
                _ => great
                    .circle(start)
                    .is_some_and(|k| self.lies_on(x, &k, TAU, work)),
            })
        }) {
            return None;
        }
        let a = self.start_of(*path.first()?)?;
        let z = (self.point_of(a)? - c).normalized()?.as_vec();
        // Its x axis through the slit's middle: the middle of its middle edge.
        let &(m, _) = path.get(path.len() / 2)?;
        let m = self.edge_in(m)?;
        let off = m.curve.point(0.5 * (m.interval.min() + m.interval.max())) - c;
        let frame = Frame::new(c, z, off - z * off.dot(z))?;
        Sphere::new(frame, s.radius(), s.sense()).ok()
    }
}
