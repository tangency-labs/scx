// Written for solidcorex. Apache-2.0.
//! A wall that was tangent to a shell's open net face does not run past the face's own part of
//! its surface (row `PF7518`).

use std::collections::BTreeMap;

use scx_brep::{EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::sin;
use scx_surface::MARGIN_ANGLE;

use super::step::Step;
use super::{GapCause, SIDES, Work, absent, gap};
use crate::error::LocalError;

impl Work<'_, '_> {
    /// Refuses a new edge between a wall and a shell's open net face it was tangent to that runs
    /// off the face's own part of its surface (row `PF7518`). A round is not continued past its own
    /// tangent line (the pin's `shell_tangent_gap`): the surface beyond turns in under the wall,
    /// and the cavity it would close is a sound solid that is not the shell. That is how the
    /// walls come out where they pass each other on the round, each at its plane's far
    /// crossing.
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
                    || !self.wide.contains_key(&open)
                    || !self.new.contains_key(&wall)
                    || !self.tangent_along(open, wall, (old, *interval))?
                {
                    continue;
                }
                for t in [run.min(), run.mid(), run.max()] {
                    if self.past_own(open, curve.point(t))? > self.tol {
                        return Err(gap(vec![wall, open], GapCause::NoCurve { edge: e }).into());
                    }
                }
            }
        }
        Ok(())
    }

    /// Whether the faces `a` and `b` are tangent at the ends and middle of the edge between them.
    fn tangent_along(
        &mut self,
        a: FaceId,
        b: FaceId,
        (curve, run): (&Curve, Extent1d),
    ) -> Result<bool, LocalError> {
        for t in [run.min(), run.mid(), run.max()] {
            let p = curve.point(t);
            let mut normals = [None; 2];
            for (n, f) in normals.iter_mut().zip([a, b]) {
                let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
                let s = face.surface().clone();
                let (uv, _) = self.foot(&s, p)?;
                *n = s.normal(uv, SIDES);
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
