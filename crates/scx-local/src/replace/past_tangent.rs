// Written for solidcorex. Apache-2.0.
//! A wall that was tangent to a shell's open round does not run past the round's own part of its
//! surface, whether the round is held as a net (row `PF7518`) or in closed form (row `PF8490`).

use std::collections::BTreeMap;

use scx_brep::{EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::sin;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::{MARGIN_ANGLE, Surface};

use super::step::Step;
use super::{GapCause, SIDES, Work, absent, gap};
use crate::error::LocalError;

impl Work<'_, '_> {
    /// Refuses a new edge between a wall and a shell's open curved face it was tangent to that runs
    /// off the face's own part of its surface, across the old edge (row `PF7518`). A round is not continued past its own
    /// tangent line (the pin's `shell_tangent_gap`): the surface beyond turns in under the wall,
    /// and the cavity it would close is a sound solid that is not the shell. That is how the
    /// walls come out where they pass each other on the round, each at its plane's far
    /// crossing. A cylinder that stands 5e-6 off its edge meets the wall's plane twice, once either
    /// side of the old edge, and the nearer crossing is the one off the round (row `PF8490`).
    ///
    /// Read at the new edge's ends and middle: they only refuse. One off the face between them is
    /// not seen.
    pub(super) fn runs_past_tangent(
        &mut self,
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
        steps: &[Step],
    ) -> Result<(), LocalError> {
        let body = self.body;
        for (&e, (curve, run)) in edges {
            // A step's edge is the wall's, no longer the open face's.
            if steps.iter().any(|s| s.edge == e) {
                continue;
            }
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let fins: Vec<FaceId> = edge.fins().map(|fin| fin.face).collect();
            let [a, b] = fins[..] else {
                continue;
            };
            let EdgeShape::Curve {
                curve: old,
                interval,
            } = edge.shape()
            else {
                continue;
            };
            for (open, wall) in [(a, b), (b, a)] {
                if !self.open.contains(&open)
                    || matches!(self.surface_of(open)?, Surface::Plane(_))
                    || !self.new.contains_key(&wall)
                    || !self.tangent_along(e, open, wall, *interval)?
                {
                    continue;
                }
                for t in [run.min(), run.mid(), run.max()] {
                    if self.past_edge(open, curve.point(t), old)? > self.tol {
                        return Err(gap(vec![wall, open], GapCause::NoCurve { edge: e }).into());
                    }
                }
            }
        }
        Ok(())
    }

    /// How far `p` lies past face `f`'s own part of its surface, in mm, across its edge on
    /// `old` there. Along the edge the face ends where its next neighbour does, which
    /// may have moved out.
    fn past_edge(&mut self, f: FaceId, p: Point3, old: &Curve) -> Result<f64, LocalError> {
        let Some(sides) = self.past_sides(f, p)? else {
            return Ok(0.0);
        };
        let at = self.foot_on(old, p)?.foot().at;
        let way = old.jet::<1>(at, Approach::Above).d[0].normalized();
        Ok(way.map_or(0.0, |way| {
            sides.iter().map(|s| s.cross(*way).length()).sum()
        }))
    }

    /// Whether the faces `a` and `b` are tangent at the ends and middle of the edge `e` between
    /// them, which runs over `run`.
    fn tangent_along(
        &mut self,
        e: EdgeId,
        a: FaceId,
        b: FaceId,
        run: Extent1d,
    ) -> Result<bool, LocalError> {
        for t in [run.min(), run.mid(), run.max()] {
            let mut normals = [None; 2];
            for (n, f) in normals.iter_mut().zip([a, b]) {
                let uv = self.uv_on_edge(f, e, t)?;
                let uv = uv.ok_or_else(|| absent(e.into()))?;
                let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
                *n = face.surface().normal(uv, SIDES);
            }
            let [Some(m), Some(n)] = normals else {
                return Ok(false);
            };
            if m.cross(*n).length() > sin(MARGIN_ANGLE) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}
