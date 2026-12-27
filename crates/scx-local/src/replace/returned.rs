// Written for solidcorex. Apache-2.0.
//! An edge of a face moved parallel to itself that closes on the way and is open again where the
//! face stops (row `PF8431`).
//!
//! The replacement places the face's corners on its new plane and looks at no place between. A
//! sliver of a pocket's wall that ends on a bore's near side closes where the bore comes to the
//! pocket's side; moved on past the bore's middle, its plane cuts the same two faces again on the
//! far side. The body closed round it there holds the bore's flanks filled up: a push into the
//! stock that adds material.
//!
//! A corner between two faces that stay runs along the edge they share, its *rail*. Two corners at
//! the ends of an edge meet where their rails cross. Rails that are both straight cross once at
//! most, and an edge that closes there ends reversed, which the edge's own reading refuses. So
//! only a rail that is a curve is read: where it crosses the other rail strictly between the
//! face's old plane and its new one, inside the stretch each corner ran, the edge is gone and the
//! gap does not close, however the ends lie. Rails that touch and part again close no edge.
//!
//! Two ends on one curve are not read, nor is a crossing the surface query leaves undecided: the
//! replacement goes on as it did without this reading.
//!
//! A net that is a plane to within the zone all over is read as that plane, a straight rail as its
//! whole line and a net's circle round its closure.
//!
//! perf: two feet for each corner of a moved plane face and, for an edge with a curved rail, one
//! curve met with one surface; for a moved net with such an edge also its recognition.

use std::collections::BTreeMap;

use scx_brep::{EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Contact, Surface, SurfaceError, recognize};

use super::flip::plane;
use super::{GapCause, Work, closure, gap};
use crate::error::{LocalDefect, LocalError};

/// The edge a corner of a moved face runs along.
struct Rail {
    curve: Curve,
    faces: [FaceId; 2],
    /// The stretch the corner runs.
    ran: Extent1d,
}

impl Work<'_, '_> {
    /// Refuses the replacement where an edge of a plane face moved parallel to itself closes on
    /// the way (module docs), `vertices` the corners' new places.
    pub(super) fn came_back(
        &mut self,
        vertices: &BTreeMap<VertexId, Point3>,
        flips: &[super::flip::Flip],
    ) -> Result<(), LocalError> {
        let body = self.body;
        let Some(bounds) = body.bounding_box() else {
            return Ok(());
        };
        let bounds = vertices
            .values()
            .filter_map(|&p| scx_num::extent3d::Extent3d::from_corners(p, p))
            .fold(bounds, scx_num::extent3d::Extent3d::union);
        let corners = bounds.corners();
        // Parallel: within the tolerance all over the body.
        let size = corners[0].distance(corners[7]);
        let moved: Vec<FaceId> = self.new.keys().copied().collect();
        for f in moved {
            let Some(face) = body.face(f) else { continue };
            let Some(to) = self.new.get(&f).cloned() else {
                continue;
            };
            let mut between: Option<(Point3, Vec3, f64)> = None;
            for u in face.uses() {
                let ends = [u.start().id(), u.end().id()];
                let (Some(mut a), Some(mut b)) = (
                    self.rail(f, ends[0], vertices)?,
                    self.rail(f, ends[1], vertices)?,
                ) else {
                    continue;
                };
                match [&a, &b].map(|r| matches!(r.curve, Curve::Line(_))) {
                    [true, true] => continue,
                    // The line is met with the curved rail's face.
                    [false, true] => std::mem::swap(&mut a, &mut b),
                    _ => {}
                }
                // Both ends on one curve, a flat's across a rod: it lies on both faces.
                if a.faces.iter().all(|g| b.faces.contains(g)) {
                    continue;
                }
                let Some(&side) = a.faces.iter().find(|g| b.faces.contains(g)) else {
                    continue;
                };
                // Reversed on purpose: an inward shell's, rebuilt after.
                if self.inverted(&[f, side], ends) {
                    continue;
                }
                let Some(&other) = b.faces.iter().find(|&&g| g != side) else {
                    continue;
                };
                let surface = self.surface_of(other)?.clone();
                let (p, n, far) = if let Some(known) = between {
                    known
                } else {
                    let was = self.flat(face.surface())?;
                    let (Some((p, n)), Some((q, m))) = (was, self.flat(&to)?) else {
                        break;
                    };
                    if n.cross(m).length() * size > self.tol {
                        break;
                    }
                    *between.insert((p, n, (q - p).dot(n)))
                };
                let met = self.crossings(&a.curve, &surface, u.start().point(), &corners);
                let hits = match met {
                    Ok(Some(hits)) => hits,
                    // No answer is no crossing seen: the edge is left to the rest of the plan.
                    Ok(None)
                    | Err(LocalError::Defect(LocalDefect::Surface(SurfaceError::Undecided {
                        ..
                    }))) => continue,
                    Err(e) => return Err(e),
                };
                for (t, at, contact) in hits {
                    let way = (at - p).dot(n) * far.signum();
                    if contact != Contact::Crossing
                        || way <= self.tol
                        || way >= far.abs() - self.tol
                        || !self.ran(&a, t)
                    {
                        continue;
                    }
                    let foot = self
                        .feet
                        .invert(&b.curve, at, None, self.budget, self.stop)?
                        .foot()
                        .at;
                    if b.curve.point(foot).distance(at) <= self.tol && self.ran(&b, foot) {
                        let edge = u.edge().id();
                        // An arc removed by a confirmed flip stops right at this
                        // crossing. No edge is kept through the lost interval.
                        if matches!(
                            u.edge().shape(),
                            EdgeShape::Curve {
                                curve: Curve::Circle(_) | Curve::Ellipse(_),
                                ..
                            }
                        ) && matches!(self.surface_of(side)?, Surface::Cylinder(_))
                            && flips.iter().any(|flip| {
                                flip.edge == edge
                                    && flip.curve.is_none()
                                    && (flip.p.distance(at) <= self.tol
                                        || flip.q.distance(at) <= self.tol)
                            })
                        {
                            continue;
                        }
                        return Err(gap(vec![f, side], GapCause::EdgeVanishes { edge }).into());
                    }
                }
            }
        }
        Ok(())
    }

    /// The rail of `f`'s corner `v`: its one edge off `f`, between two faces that stay.
    fn rail(
        &mut self,
        f: FaceId,
        v: VertexId,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<Option<Rail>, LocalError> {
        let body = self.body;
        let (Some(corner), Some(&to)) = (body.vertex(v), vertices.get(&v)) else {
            return Ok(None);
        };
        let mut off = corner.edges().filter(|e| e.fins().all(|x| x.face != f));
        let (Some(edge), None) = (off.next(), off.next()) else {
            return Ok(None);
        };
        let faces: Vec<FaceId> = edge.fins().map(|x| x.face).collect();
        let (&[one, two], EdgeShape::Curve { curve, interval }) = (faces.as_slice(), edge.shape())
        else {
            return Ok(None);
        };
        if one == two || [one, two].iter().any(|g| self.new.contains_key(g)) {
            return Ok(None);
        }
        let at = corner.point();
        if let Some(line) = curve.as_line().map(Curve::Line) {
            let mut feet = [0.0; 2];
            for (t, p) in feet.iter_mut().zip([at, to]) {
                let inv = self.feet.invert(&line, p, None, self.budget, self.stop)?;
                *t = inv.foot().at;
            }
            let ran = Extent1d::new(feet[0].min(feet[1]), feet[0].max(feet[1]));
            return Ok(ran.map(|ran| Rail {
                curve: line,
                faces: [one, two],
                ran,
            }));
        }
        let low =
            curve.point(interval.min()).distance(at) <= curve.point(interval.max()).distance(at);
        let foot = self
            .feet
            .invert(curve, to, None, self.budget, self.stop)?
            .foot()
            .at;
        let old = if low { interval.min() } else { interval.max() };
        // Back along the edge where the new corner is on it, else on past its end.
        let new = match turn(curve, self.tol) {
            Some(period) => {
                let lift = interval.min() + (foot - interval.min()).rem_euclid(period);
                if low && lift > interval.max() {
                    lift - period
                } else {
                    lift
                }
            }
            None => foot,
        };
        let ran = Extent1d::new(old.min(new), old.max(new));
        Ok(ran.map(|ran| Rail {
            curve: curve.clone(),
            faces: [one, two],
            ran,
        }))
    }

    /// Whether the corner came by `t` of its rail.
    fn ran(&self, rail: &Rail, t: f64) -> bool {
        match turn(&rail.curve, self.tol) {
            Some(period) => {
                let t = rail.ran.min() + (t - rail.ran.min()).rem_euclid(period);
                self.on_run(&rail.curve, &rail.ran, t)
                    || self.on_run(&rail.curve, &rail.ran, t - period)
            }
            None => self.on_run(&rail.curve, &rail.ran, t),
        }
    }

    /// The point and normal of the plane `s` is, `None` for any other surface.
    fn flat(&mut self, s: &Surface) -> Result<Option<(Point3, Vec3)>, LocalError> {
        let Surface::Nurbs(net) = s else {
            return Ok(plane(s));
        };
        let Some(zone) = Accuracy::new(self.res.zone()) else {
            return Ok(None);
        };
        let found = recognize(s, &net.domain(), zone, self.budget, self.stop)
            .map_err(LocalDefect::Surface)?;
        Ok(found.and_then(|r| plane(&r.surface)))
    }
}

/// The parameter length of one turn of a closed curve.
fn turn(c: &Curve, tol: f64) -> Option<f64> {
    match c.domain() {
        ParamDomain::Periodic { period, .. } if period > 0.0 => Some(period),
        _ => closure(c, tol).map(|d| d.length()),
    }
}
