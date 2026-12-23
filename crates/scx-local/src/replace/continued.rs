// Written for solidcorex. Apache-2.0.
//! The planes kept faces continue as (the pin's `local_operation::continued_planes`).
//!
//! A kept face on a NURBS patch with a pole (a side of its net collapsed to one point) at a
//! vertex of a replaced face, whose patch lies on a plane, takes that plane and moves with
//! the replaced faces: its edges are met again, as those of a face given its own plane are.
//! The patch cannot be continued across its pole (a side's continuation is a strip whose
//! width goes to nothing there), so where the replaced faces split the vertex there (four
//! faces at a pyramid's apex no longer meet in one point, [`super::split`]) the split's new
//! vertex lies on no continuation of it; the plane holds it. A face that meets itself
//! across an edge (a seam) is left as it is.
//!
//! The plane is the pin's `plane_of_net` as ported, [`recognize`] over the net's whole
//! domain at the resolution's zone: taken only where every point of the patch is proved
//! within the zone of it (a certified bound, not a sample).

use scx_brep::{EdgeShape, FaceId};
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::Boundary;
use scx_surface::{Recognized, Surface, recognize};

use super::{Work, absent};
use crate::error::{LocalDefect, LocalError};

impl Work<'_, '_> {
    /// Gives each kept face that continues as a plane (module docs) its plane among the new
    /// surfaces.
    pub(super) fn continue_planes(&mut self) -> Result<(), LocalError> {
        let body = self.body;
        let moving: Vec<FaceId> = self.new.keys().copied().collect();
        let mut planes = Vec::new();
        for face in body.faces() {
            let f = face.id();
            let Surface::Nurbs(net) = face.surface() else {
                continue;
            };
            if moving.contains(&f) {
                continue;
            }
            // A pole's collapsed edge is the face's alone too, but is no seam (PF2813).
            let mut seam = false;
            for u in face.uses() {
                let e = u.record().edge;
                if matches!(u.edge().shape(), EdgeShape::Collapsed) {
                    continue;
                }
                seam |= self.around(e)?.iter().all(|&g| g == f);
            }
            if seam {
                continue;
            }
            // The face's vertices that a moved face shares, at one of its net's poles.
            let mut pole = false;
            for u in face.uses() {
                let v = u.start();
                let beside = v
                    .edges()
                    .map(|e| self.around(e.id()))
                    .collect::<Result<Vec<_>, _>>()?;
                if !beside.iter().flatten().any(|g| moving.contains(g)) {
                    continue;
                }
                let (lo, hi) = (net.domain().min(), net.domain().max());
                for side in Boundary::ALL {
                    let at = match side {
                        Boundary::UMin | Boundary::VMin => [lo.x, lo.y],
                        Boundary::UMax => [hi.x, lo.y],
                        Boundary::VMax => [lo.x, hi.y],
                    };
                    let p = face.surface().point(Point2::new(at[0], at[1]));
                    pole |= p.distance(v.point()) <= self.tol
                        && net.boundary_collapsed(side, self.tol).is_ok_and(|c| c);
                }
            }
            if !pole {
                continue;
            }
            let Some(zone) = Accuracy::new(self.res.zone()) else {
                continue;
            };
            // the pole is on the face, whose side the plane takes: one is asked for there too
            let found = recognize(face.surface(), &net.domain(), zone, self.budget, self.stop)
                .map_err(LocalDefect::Surface)?
                .filter(Recognized::side_reaches_ends);
            if let Some(found) = found
                && let Surface::Plane(_) = found.surface
            {
                planes.push((f, found.surface));
            }
        }
        for (f, s) in planes {
            body.face(f).ok_or_else(|| absent(f.into()))?;
            self.new.insert(f, s);
        }
        Ok(())
    }
}
