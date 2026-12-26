// Written for solidcorex. Apache-2.0.
//! A drafted wall trimmed by the line's wall it runs into (rows `PF8846`, `PS40`).
//!
//! Where two moved segments cross, the pin rules each wall from its segment to its moved curve
//! cut at the top's crossing, parameter for parameter (`ruled_surface_from_offset`). A curved
//! wall so ruled leaves the draft: every ruling but the uncut end's slides along the profile as
//! it climbs, and the wall stands inside the drafted one by up to about `d^2 kappa / 8` (`d` the
//! top's offset, `kappa` the profile's curvature), its lean off the angle asked. Here the wall is
//! the drafted surface itself ([`scx_surface::DraftWall`]) and the corner's edge the curve in
//! which it meets the neighbour's plane, traced and certified by `scx_ssi`.
//!
//! Which walls are trimmed is settled while the loop is planned, before anything is written: a
//! cubic's, conic's or Bézier's wall that does not fold, with a certified net, all of whose
//! crossed corners are with lines, at each of which one certified branch runs from the joint to
//! the top's crossing, climbs all the way and has a crossing of the drafted wall itself, not only
//! of its net, within the tolerance beside it. Every other wall is ruled as before
//! ([`scx_num::cert::Owed::RuledCorner`]).

use std::sync::Arc;

use scx_brep::{EdgeId, EdgeUse, UseGeom, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::cert::{Basis, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_planar::{CornerCut, Segment, moved_crossing};
use scx_ssi::SsiError;
use scx_ssi::general::{self, CurveBound, OnSurface};
use scx_surface::{NetProof, Plane, Procedural, Surface};

use super::super::Place;
use super::placed::{Misplaced, misplaced};
use super::{Build, Ring, Use, Wall, defect, left};
use crate::error::TaperError;

/// The share of the cut's own width a wall is read over past its cut: the branch must leave the
/// box through the top, not beside it.
const PAST_CUT: f64 = 0.25;

/// The curve a drafted wall and a line's wall meet in, from the joint to the top's crossing.
#[derive(Debug, Clone)]
pub(super) struct Section {
    curve: Arc<NurbsCurve<3>>,
    over: Extent1d,
    /// Forward where the curve runs from the joint to the top.
    up: Sense,
    /// The curve on the drafted wall.
    pcurve: Curve2,
    /// How near the curve is to both walls.
    record: Recorded,
    /// How near the drafted wall at the pcurve is to the curve.
    wall_record: Recorded,
}

impl Section {
    /// The drafted wall's use of the edge `e` along the curve.
    pub(super) fn on_wall(&self, e: EdgeId, sense: Sense) -> EdgeUse {
        let mut u = EdgeUse::new(
            e,
            sense,
            UseGeom::Pcurve {
                curve: self.pcurve.clone(),
                interval: self.over,
            },
        );
        u.bound = Some(Arc::new(self.wall_record));
        u
    }
}

impl Ring {
    /// `cut` as the walls stand where this ring's sections are used.
    pub(super) fn trimmed_cut(&self, cut: &CornerCut) -> CornerCut {
        match *cut {
            CornerCut::Closing { at, .. }
                if self.sections.get(at.segment).is_some_and(Option::is_some) =>
            {
                CornerCut::Trimmed { at }
            }
            cut => cut,
        }
    }
}

impl Place {
    /// The plane of the wall leaning by `slope` on `line`: the one written, and the one a drafted
    /// wall beside it is trimmed against, so the same to the last bit.
    pub(super) fn line_plane(&self, line: &Segment, slope: f64) -> Result<Plane, TaperError> {
        let n = left(line.end() - line.start()).ok_or_else(defect)?;
        let start = line.start();
        let carrier = (n, n.x * start.x + n.y * start.y);
        Ok(self.line_wall(carrier, line.end(), slope)?)
    }
}

impl Build<'_> {
    /// Each joint's section, where the drafted wall at it is trimmed ([the module](self)).
    pub(super) fn sections(
        &self,
        ring: &Ring,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Vec<Option<Section>>, TaperError> {
        let n = ring.segs.len();
        let mut out: Vec<Option<Section>> = vec![None; n];
        let closing = |j: usize| {
            ring.cuts
                .iter()
                .any(|c| matches!(c, CornerCut::Closing { at, .. } if at.segment == j))
        };
        let ascending = self.place.g > 0.0;
        for (k, wall) in ring.walls.iter().enumerate() {
            let Some((Wall::Drafted(wall), Some(cut))) = wall else {
                continue;
            };
            // its corners: the joint at its start, then at its end, each with the segment beyond
            let prev = (k + n - 1) % n;
            let ends = [(prev, prev, true), (k, (k + 1) % n, false)];
            let mut found = Vec::with_capacity(2);
            for (joint, beside, at_start) in ends {
                if !closing(joint) {
                    continue;
                }
                let (Some(line @ Segment::Line { .. }), Some(&top), Some(seg)) = (
                    ring.segs.get(beside),
                    ring.tops.get(joint),
                    ring.segs.get(k),
                ) else {
                    found.clear();
                    break;
                };
                let foot = if at_start { seg.start() } else { seg.end() };
                let ends = [self.place.at(foot, 0.0), self.place.at(top, self.h_top)];
                let along = wall.net().domain().x_interval();
                // `u` runs along the loop when the span ascends
                let (at, to) = if at_start == ascending {
                    (along.min(), cut.min())
                } else {
                    (along.max(), cut.max())
                };
                let plane = self.place.line_plane(line, self.slope)?;
                // read past the cut: the branch must leave through the top, not beside it
                let past = (to + PAST_CUT * (to - at)).clamp(along.min(), along.max());
                let share = (past - along.min()) / along.length();
                let own = if ascending { share } else { 1.0 - share };
                // a hair past the top, whose offset is rounded
                let d = self.slope * self.h_top * (1.0 + 4.0 * f64::EPSILON);
                let crossing = moved_crossing(seg, at_start, own, line, d);
                let stated = crossing.and_then(|c| {
                    let lean = (self.slope, self.h_top);
                    let off = misplaced(&self.place, lean, [seg, line], foot, &plane, &c)?;
                    Some((c.sine, off))
                });
                let Some(stated) = stated else {
                    found.clear();
                    break;
                };
                let read = [at, past];
                let Some(s) =
                    self.section(wall, &plane, read, ends, stated, (&mut *budget, stop))?
                else {
                    found.clear();
                    break;
                };
                found.push((joint, s));
            }
            for (joint, s) in found {
                if let Some(slot) = out.get_mut(joint) {
                    *slot = Some(s);
                }
            }
        }
        Ok(out)
    }

    /// The curve `wall` and `plane` meet in from `foot` to `top`, which the wall holds at
    /// `u = at`, `v = 0` and short of `u = past`, `v = h`, `sine` the least between the two over
    /// that range ([`moved_crossing`]), `placed` how far both stand off the walls that is said of
    /// ([`misplaced`]); `None` where that is not proved.
    fn section(
        &self,
        wall: &Procedural,
        plane: &Plane,
        [at, past]: [f64; 2],
        [foot, top]: [Point3; 2],
        (sine, placed): (f64, Misplaced),
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Option<Section>, TaperError> {
        let NetProof::Certified { bound: net_bound } = wall.proof() else {
            return Ok(None);
        };
        // the plane over the two ends, and as much again on every side
        let frame = plane.frame();
        let uv = |p: Point3| {
            let d = p - frame.origin();
            Point2::new(d.dot(frame.x().as_vec()), d.dot(frame.y().as_vec()))
        };
        let (a, b) = (uv(foot), uv(top));
        let reach = (b - a).length() + self.h_top;
        let (Some(we), Some(pe)) = (
            Extent2d::spanning(Point2::new(at, 0.0), Point2::new(past, self.h_top)),
            Extent2d::spanning(
                Point2::new(a.x.min(b.x) - reach, a.y.min(b.y) - reach),
                Point2::new(a.x.max(b.x) + reach, a.y.max(b.y) + reach),
            ),
        ) else {
            return Ok(None);
        };
        let within = self.res.approx();
        let traced = match general::intersect_read(
            &Surface::Nurbs(Arc::clone(wall.shared_net())),
            &we,
            &Surface::Plane(*plane),
            &pe,
            [Accuracy::ZERO; 2],
            [Length::from_mm(net_bound), Length::ZERO],
            self.res,
            within,
            false,
            budget,
            stop,
        ) {
            Ok((t, None)) if t.debts().next().is_none() => t,
            Err(SsiError::Stopped) => return Err(Stopped.into()),
            _ => return Ok(None),
        };
        for b in traced.branches {
            let span = b.curve.domain();
            let end = |t: f64, side: Approach| {
                let p = b.curve.point(t, side).ok();
                p.map(|[x, y, z]| Point3::new(x, y, z))
            };
            let (Some(p), Some(q)) = (
                end(span.min(), Approach::Above),
                end(span.max(), Approach::Below),
            ) else {
                continue;
            };
            let near = |x: Point3, y: Point3| (x - y).length() <= self.tol;
            let up = if near(p, foot) && near(q, top) {
                Sense::Forward
            } else if near(q, foot) && near(p, top) {
                Sense::Reversed
            } else {
                continue;
            };
            let [Curve2::Nurbs(on_net), _] = &b.pcurves else {
                return Ok(None);
            };
            // it climbs all the way: its heights' control values do, and with positive weights
            // so does the curve
            let climbs = on_net.weights().is_none()
                && on_net.points().windows(2).all(|w| match w {
                    [c, d] => (d[1] - c[1]) * up.sign() > 0.0,
                    _ => false,
                });
            let residual = |k: usize| match b.certificate.on_surface.get(k) {
                Some(OnSurface::Within(w)) => w.mm(),
                _ => 0.0,
            };
            let on_wall = (Ivl::from(residual(0)) + Ivl::from(net_bound)).hi;
            let off = (Ivl::from(b.certificate.curve.to_surfaces().mm()) + Ivl::from(net_bound))
                .hi
                .max(on_wall)
                .max(residual(1));
            // Where the walls the profile states cross at each height, not only the net and the
            // plane as traced: the drafted wall's point at the curve's `uv` lies `miss` off the
            // stated plane at the most, so by the section's angle with it within
            // `miss / (sine cos)` of the crossing, `cos` the plane's lean.
            let on_stated = Ivl::from(on_wall) + Ivl::from(placed.wall);
            let miss = on_stated + Ivl::from(residual(1)) + Ivl::from(placed.plane);
            let lean = (Ivl::from(1.0) + Ivl::from(self.slope).square()).sqrt();
            let to_crossing = (miss * lean / Ivl::from(sine) + on_stated).hi;
            let crosses = matches!(b.certificate.curve, CurveBound::ToIntersection(_));
            if !(climbs && crosses && to_crossing <= self.tol && off <= self.tol) {
                return Ok(None);
            }
            let certified = |bound: f64, cert: scx_num::cert::Cert| {
                Accuracy::new(Length::from_mm(bound)).map(|acc| Recorded {
                    acc,
                    basis: Basis::Certified(cert),
                })
            };
            let (Some(record), Some(wall_record)) = (
                certified(
                    off,
                    CurveBound::ToSurfaces(Length::from_mm(off)).cert(Reads::NONE),
                ),
                OnSurface::Within(Length::from_mm(on_wall))
                    .cert(Reads::NONE)
                    .and_then(|c| certified(on_wall, c)),
            ) else {
                return Ok(None);
            };
            let [pcurve, _] = b.pcurves;
            return Ok(Some(Section {
                curve: b.curve,
                over: span,
                up,
                pcurve,
                record,
                wall_record,
            }));
        }
        Ok(None)
    }

    /// The edge along `section` from the joint's vertex to the top's, and its sense upward.
    pub(super) fn section_edge(
        &mut self,
        section: &Section,
        foot: VertexId,
        top: VertexId,
    ) -> Result<Use, TaperError> {
        let ends = match section.up {
            Sense::Forward => [foot, top],
            Sense::Reversed => [top, foot],
        };
        let curve = Curve::Nurbs(Arc::clone(&section.curve));
        let e = self
            .w
            .recorded_edge(curve, section.over, ends, section.record)?;
        Ok((e, section.up))
    }
}
