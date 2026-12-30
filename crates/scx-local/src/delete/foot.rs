// Written for solidcorex. Apache-2.0.
//! The blend at a post's foot that runs out over the edge of the flat it stands on (a boss beside
//! a plate's rounded corner, its foot rounded or chamfered past that corner).
//!
//! **The gap's cycles.** One is the post's rim: a run of the post's wall, a cylinder or a cone,
//! once round its axis. The other runs over the flat, a plane square to that axis, and over the
//! faces past its edge that the blend was cut by. The flat lies round the post there: its part of
//! the cycle goes round the axis as a hole's rim does. (Where it goes the other way the flat is the
//! post's own top, its rim blended: [`super::mouths`].)
//!
//! **The closure.** The post runs on to the flat and meets it in a whole circle, a hole of the
//! flat. The other cycle closes without the post: the flat and the faces past its edge run on to
//! each other, as they do round any one-cycle gap ([`super::collapse`]). That the circle lies on
//! the flat so completed is shown on the body once it is built ([`Plan::apart`]): a post that
//! stands out over the edge is refused.
//!
//! Everything else, and a deletion held to a reach, is left to the routes after this one.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::Contact;
use scx_surface::Surface;

use super::{
    Bound, Ins, NewLoop, Plan, Reach, Run, bound_use, closed_near, collapse, extend, pierced,
    placed, rail_of, rail_sense, runs_of, shared_ok, spoke_growth, taken_before,
};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{NewCurve, Work, absent};

/// The closure of the [module](self), where the gap's `cycles` are its kinds; `None`, nothing
/// planned, where they are not.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let [a, b] = cycles else { return Ok(None) };
    for (rim, open) in [(a, b), (b, a)] {
        let Some(foot) = read(work, faces, rim, open)? else {
            continue;
        };
        let Some(ring) = ring(work, faces, &foot, plan)? else {
            return Ok(None);
        };
        // The flat's outline first: what it moves, the post's seam does not touch.
        let mut reach = collapse(work, faces, open, (&BTreeMap::new(), false), plan)?;
        ring.write(work, &foot, plan, &mut reach)?;
        return Ok(Some(reach));
    }
    Ok(None)
}

/// A gap read as a foot blend's.
struct Foot {
    /// The post's rim: the bound at its seam's vertex, and the rest.
    rim: (Bound, Vec<Bound>),
    /// The flat it stands on.
    flat: FaceId,
}

/// `rim` and `open` as a post's rim and the outline past the flat's edge; `None` where they are not.
fn read(
    work: &Work<'_, '_>,
    faces: &[FaceId],
    rim: &[Bound],
    open: &[Bound],
) -> Result<Option<Foot>, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let Some((first, rest)) = rail_of(body, &gone, rim)? else {
        return Ok(None);
    };
    let post = body
        .face(first.face)
        .ok_or_else(|| absent(first.face.into()))?
        .surface();
    let axis = match post {
        Surface::Cylinder(s) => s.frame(),
        Surface::Cone(s) => s.frame(),
        _ => return Ok(None),
    };
    let ParamDomain::Periodic { period, .. } = post.domain().u else {
        return Ok(None);
    };
    if pierced::round(body, rim, period)?.is_none() {
        return Ok(None);
    }
    let Some(runs) = runs_of(open) else {
        return Ok(None);
    };
    if runs.iter().any(|r| r.face == first.face) {
        return Ok(None);
    }
    let z = axis.z().as_vec();
    let mut flats = Vec::new();
    for r in &runs {
        let face = body.face(r.face).ok_or_else(|| absent(r.face.into()))?;
        if !matches!(face.surface(), Surface::Plane(_)) {
            continue;
        }
        let Some((_, out)) = face.outward_flat() else {
            continue;
        };
        if z.cross(out).length() <= crate::TANGENT_ANGLE {
            flats.push((r, out));
        }
    }
    let [(run, out)] = flats[..] else {
        return Ok(None);
    };
    if !goes_round_outside(work, run, (axis.origin(), out))? {
        return Ok(None);
    }
    Ok(Some(Foot {
        rim: (first, rest),
        flat: run.face,
    }))
}

/// Whether every bound of `run`, read the way out of its flat, turns about the axis through `o`
/// along the flat's outward normal `out` as a hole's rim does, the flat outside it.
fn goes_round_outside(
    work: &Work<'_, '_>,
    run: &Run,
    (o, out): (Point3, Vec3),
) -> Result<bool, LocalError> {
    for b in &run.bounds {
        let u = bound_use(work.body, b)?;
        let edge = work
            .body
            .edge(u.edge)
            .ok_or_else(|| absent(u.edge.into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(false);
        };
        let t = interval.mid();
        let along = curve
            .jet::<1>(t, scx_nurbs::Approach::Above)
            .d
            .first()
            .copied()
            .ok_or(LocalDefect::Boundary)?;
        let along = if u.sense == Sense::Forward {
            along
        } else {
            -along
        };
        if (curve.point(t) - o).cross(along).dot(out) >= 0.0 {
            return Ok(false);
        }
    }
    Ok(!run.bounds.is_empty())
}

/// The circle the post runs on to the flat in.
struct Ring {
    curve: Curve,
    over: Extent1d,
    /// Where it starts and ends: the rim's vertex, moved to the flat.
    at: Point3,
    /// The way the post's use of it runs.
    sense: Sense,
    /// The post's seam run on to it.
    seam: BTreeMap<EdgeId, (Curve, Extent1d)>,
}

/// The post of `foot` run on to its flat; `None` where they do not meet in one closed curve on the
/// rim's side of a cone's tip, or the post's seam does not run on to it.
fn ring(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    foot: &Foot,
    plan: &Plan,
) -> Result<Option<Ring>, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let (rim, _) = &foot.rim;
    let rail = bound_use(body, rim)?;
    let corner = body
        .vertex(rim.from)
        .ok_or_else(|| absent(rim.from.into()))?;
    let from = corner.point();
    let off: Vec<EdgeId> = corner
        .edges()
        .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
        .map(scx_brep::Edge::id)
        .collect();
    let corners = work.work_box(&BTreeSet::new())?;
    let NewCurve::Pieces(pieces, _) = work.section(rail.edge, rim.face, foot.flat, &corners)?
    else {
        return Ok(None);
    };
    if pieces.iter().any(|p| p.contact == Contact::Tangent) {
        return Ok(None);
    }
    let Some(curve) = closed_near(&pieces, from)?.map(|p| p.curve.clone()) else {
        return Ok(None);
    };
    let (at, seams) = match off[..] {
        [] => (curve.point(work.foot_on(&curve, from)?.foot().at), vec![]),
        [seam] => {
            let edge = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
            let EdgeShape::Curve { curve: along, .. } = edge.shape() else {
                return Ok(None);
            };
            if !shared_ok(body, plan, seam, rim.from)? {
                return Ok(None);
            }
            let flat = work.surface_of(foot.flat)?.clone();
            let Some(at) = work.hit(along, &flat, from, &corners)? else {
                return Ok(None);
            };
            (at, vec![(seam, along.clone())])
        }
        _ => return Ok(None),
    };
    if work.foot_on(&curve, at)?.foot().distance > work.tol
        || past_tip(work.surface_of(rim.face)?, from, at)
    {
        return Ok(None);
    }
    let Some(period) = curve.domain().period() else {
        return Ok(None);
    };
    let start = curve.invert(at, None)?.foot().at;
    let Some(over) = Extent1d::new(start, start + period) else {
        return Ok(None);
    };
    let below = work.foot_on(&curve, from)?.foot().at;
    let sense = rail_sense(body, &rail, below, &curve)?;
    let moved = [(rim.from, at)].into_iter().collect();
    let Some(seam) = extend(work, &seams, &moved, &placed(plan))? else {
        return Ok(None);
    };
    Ok(Some(Ring {
        curve,
        over,
        at,
        sense,
        seam,
    }))
}

/// Whether the way from `from` to `to` on the cone `post` passes its tip: they lie on opposite
/// sides of its axis.
fn past_tip(post: &Surface, from: Point3, to: Point3) -> bool {
    let Surface::Cone(cone) = post else {
        return false;
    };
    let z = cone.frame().z().as_vec();
    let across = |p: Point3| {
        let d = p - cone.frame().origin();
        d - z * d.dot(z)
    };
    across(from).dot(across(to)) <= 0.0
}

impl Ring {
    /// Writes the ring into `plan`: in the rim's place on the post, and as a hole of the flat.
    fn write(
        self,
        work: &Work<'_, '_>,
        foot: &Foot,
        plan: &mut Plan,
        reach: &mut Reach,
    ) -> Result<(), LocalError> {
        let (rim, rest) = &foot.rim;
        let mut patch = work
            .held
            .curve(&self.curve, self.over.min(), self.over.max())?;
        for (e, (curve, over)) in self.seam {
            let prior = taken_before(plan, e, &curve);
            if let Some(grown) = spoke_growth(work.body, work.held, e, &curve, over, prior)? {
                patch = patch.union(grown);
            }
            plan.spokes.insert(e, (curve, over));
        }
        reach.parts.push(patch);
        for x in rest {
            plan.merges.insert(x.from, rim.from);
        }
        plan.points.insert(rim.from, self.at);
        let idx = plan.edges.len();
        plan.edges
            .push((self.curve, self.over, [rim.from, rim.from]));
        let edit = plan.edits.entry((rim.face, rim.lp)).or_default();
        edit.out.insert(rim.pos);
        edit.out.extend(rest.iter().map(|x| x.pos));
        edit.new
            .entry(rim.pos)
            .or_default()
            .push((Ins::New(idx), self.sense));
        plan.loops.push(NewLoop {
            face: foot.flat,
            first: false,
            uses: vec![(Ins::New(idx), self.sense.reversed())],
        });
        plan.touched.extend([rim.face, foot.flat]);
        plan.apart.insert(foot.flat, None);
        Ok(())
    }
}
