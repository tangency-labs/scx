// Written for solidcorex. Apache-2.0.
//! The n-sided patch: `n` bicubically blended Coons patches round a centre, written as one sheet with its inner
//! sides shared (module docs of `patch`).

use scx_brep::op::Cx;
use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::curvature::{inner_jump, outer_jump};
use super::hermite::{Hermite, add, bezier, end_derivatives, hermite, hermite_net, scale, sub};
use super::join::{Beside, Edge, G1_ANGLE, facing_against, outer_tangency, tangency};
use super::on_curved::{off_apex, tangent_field, twist_on};
use super::rolling::Rolling;
use super::{
    ArcForm, CurvatureJump, CurvedFaces, H, InnerJoin, MAX_SIDES, MIN_SIDES, NSidedFaces,
    Neighbour, OuterJoin, PatchError, PatchRefusal, PatchSide, PatchUnsupported, Tangency,
    TangentFaces, defect, held, lift, looped, project, side_bound, target, unit, worse,
};
use crate::Made;
use crate::error::{Defect, MakeError};

/// The n-sided patch bounded by `sides`, which meet end to end round one loop in the order
/// given, each running either way: a sheet of one four-sided face per side round a centre
/// (module docs of the `patch` module), the inner sides shared, and for each curve the
/// proved bound of its distance from the sheet and for each inner side the tangency
/// across it.
///
/// Each curve is halved at the middle of its parameter in standard form; the centre is the
/// mean of the middles, joined to each by a quartic `L_j` that leaves along the line to the
/// centre and arrives along the spoke `-e_j` (straight where the spoke is that line, as for
/// a flat regular boundary). Face `i` is the bicubically blended Coons patch of the second
/// half of side `i`, the first half of side `i + 1` and the curves from their middles to
/// the centre, with derivatives across the inner curves that sum to a multiple of their
/// tangent, so neighbouring faces meet G1 (module docs of the `patch` module) wherever the
/// side is smooth at its middle. Three sides are made so too (three faces): a Coons patch
/// of three would need a collapsed side, which a NURBS face does not take.
///
/// # Errors
///
/// [`PatchRefusal::Count`] for fewer than [`MIN_SIDES`] or more than [`MAX_SIDES`] sides;
/// otherwise as [`super::coons`], and [`PatchUnsupported::Centre`] where a side's middle is
/// within the zone of the centre, [`PatchUnsupported::CentrePlane`] where the middles'
/// first harmonic spans no plane.
pub fn n_sided(sides: &[PatchSide], cx: &mut Cx<'_>) -> Result<Made<NSidedFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = n_sided_within(sides, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`n_sided`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn n_sided_within(
    sides: &[PatchSide],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<NSidedFaces>, PatchError> {
    let doc = cx.doc;
    let stop = cx.stop;
    Ok(build(sides, None, *doc, budget, stop)?.made)
}

/// The n-sided patch of [`n_sided`] made tangent along each side to the surface it lies on,
/// `neighbours[k]` for side `k` (module docs of the `patch` module): the inner curve's lead
/// from each side's middle and the twist there are projected onto the neighbour's tangent
/// directions, the rest as [`n_sided`]. Each outer side's tangency to its neighbour is bounded
/// ([`OuterJoin`]); the side's derivatives at its corners are the next sides', so the sides
/// must meet where the neighbours meet tangent to both (a corner of a blend's hole: a
/// cylinder's section and a plane's spring meet at the cylinder's rail). Beside a cone or a
/// sphere, whose normal turns along the side, the derivative across each half is built
/// exactly tangent to it (module `on_curved`): a cone's or a sphere's spring at a setback
/// corner beside a curved face (#2343).
///
/// # Errors
///
/// As [`n_sided`], and [`PatchRefusal::Neighbours`] where the neighbours do not match the
/// sides one for one, [`PatchRefusal::Neighbour`] for a zero or not finite normal, axis or
/// origin (a cone's axis not a unit vector), [`PatchUnsupported::Lead`] where a middle's
/// projected lead is shorter than the zone, [`PatchUnsupported::CurvedSide`] where a half
/// beside a cone or a sphere is not one polynomial piece of degree at most 9 or the
/// neighbour's normal or the side's tangent vanishes at its end.
pub fn n_sided_tangent(
    sides: &[PatchSide],
    neighbours: &[Neighbour],
    cx: &mut Cx<'_>,
) -> Result<Made<TangentFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = n_sided_tangent_within(sides, neighbours, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`n_sided_tangent`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn n_sided_tangent_within(
    sides: &[PatchSide],
    neighbours: &[Neighbour],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<TangentFaces>, PatchError> {
    let doc = cx.doc;
    let stop = cx.stop;
    Ok(tangent(sides, neighbours, *doc, budget, stop)?.0)
}

/// The tangent patch of [`n_sided_tangent`] with the curvature jump across every side, outer
/// and inner, bounded (research 80 `BL14c`): along each outer side the patch's normal
/// curvature in the direction across the side, square to it in the tangent plane, against
/// the neighbour's ([`Neighbour::cross_curvature`]); along each inner side the two patches'
/// against each other. Each side is cut at the knots and each piece's curvature enclosed by
/// interval partials, halved where the bound is far past the jumps measured at the pieces'
/// middles; each piece is one unit of `budget`. The construction makes the patch tangent
/// only, so the jumps are what it has, bounded, never assumed zero
/// ([`CurvatureJump::Unbounded`] where a piece has no finite enclosure).
///
/// # Errors
///
/// As [`n_sided_tangent`].
pub fn n_sided_curvature(
    sides: &[PatchSide],
    neighbours: &[Neighbour],
    cx: &mut Cx<'_>,
) -> Result<Made<CurvedFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = n_sided_curvature_within(sides, neighbours, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`n_sided_curvature`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn n_sided_curvature_within(
    sides: &[PatchSide],
    neighbours: &[Neighbour],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<CurvedFaces>, PatchError> {
    if let Some(k) = neighbours
        .iter()
        .position(|nb| nb.cross_curvature().is_none())
    {
        return Err(PatchError::Unsupported(PatchUnsupported::CurvedNeighbour(
            k,
        )));
    }
    let doc = cx.doc;
    let stop = cx.stop;
    let (made, patches) = tangent(sides, neighbours, *doc, budget, stop)?;
    let n = patches.len();
    let mut outer = Vec::with_capacity(n);
    for (k, nb) in neighbours.iter().enumerate() {
        let (Some(before), Some(this)) = (patches.get((k + n - 1) % n), patches.get(k)) else {
            return Err(defect("a side's patches"));
        };
        let a = outer_jump(before, Edge::Right, nb, budget, stop)?;
        let b = outer_jump(this, Edge::Bottom, nb, budget, stop)?;
        outer.push(worse_jump(a, b));
    }
    let mut inner = Vec::with_capacity(n);
    for k in 0..n {
        let (Some(this), Some(before)) = (patches.get(k), patches.get((k + n - 1) % n)) else {
            return Err(defect("an inner side's patches"));
        };
        inner.push(inner_jump(this, before, budget, stop)?);
    }
    Ok(Made {
        body: made.body,
        faces: CurvedFaces {
            tangent: made.faces,
            outer,
            inner,
        },
    })
}

/// The larger of two jumps: unbounded if either is (the larger measurement), else the larger
/// bound.
fn worse_jump(a: CurvatureJump, b: CurvatureJump) -> CurvatureJump {
    let sampled = a.sampled().max(b.sampled());
    match (a.bound(), b.bound()) {
        (Some(x), Some(y)) => CurvatureJump::Within {
            jump: x.max(y),
            sampled,
        },
        _ => CurvatureJump::Unbounded { sampled },
    }
}

/// [`n_sided_tangent`], with the patches it made (for [`n_sided_curvature`]).
fn tangent(
    sides: &[PatchSide],
    neighbours: &[Neighbour],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Made<TangentFaces>, Vec<NurbsSurface<3>>), PatchError> {
    if neighbours.len() != sides.len() {
        return Err(PatchError::Refused(PatchRefusal::Neighbours {
            sides: sides.len(),
            given: neighbours.len(),
        }));
    }
    for (k, nb) in neighbours.iter().enumerate() {
        let ok = |v: Vec3| v.x.is_finite() && v.y.is_finite() && v.z.is_finite();
        let valid = match *nb {
            Neighbour::Plane { normal } => ok(normal) && normal.length() > 0.0,
            Neighbour::Cylinder { origin, axis } => {
                ok(Vec3::new(origin.x, origin.y, origin.z)) && ok(axis) && axis.length() > 0.0
            }
            Neighbour::Sweep { axis } => ok(axis) && axis.length() > 0.0,
            Neighbour::Cone {
                origin,
                axis,
                radius,
                slope,
            } => {
                ok(Vec3::new(origin.x, origin.y, origin.z))
                    && ok(axis)
                    && (axis.dot(axis) - 1.0).abs() <= 8.0 * f64::EPSILON
                    && radius.is_finite()
                    && slope.is_finite()
            }
            Neighbour::Sphere { centre } => ok(Vec3::new(centre.x, centre.y, centre.z)),
            Neighbour::Ball { centre } => centre.iter().all(|c| ok(c.to_vec())),
        };
        if !valid {
            return Err(PatchError::Refused(PatchRefusal::Neighbour(k)));
        }
    }
    let Built {
        made,
        patches,
        half_a,
        half_b,
        rolling,
    } = build(sides, Some(neighbours), doc, budget, stop)?;
    let n = sides.len();
    let mut outer = Vec::with_capacity(n);
    for (k, nb) in neighbours.iter().enumerate() {
        let (Some(before), Some(this)) = (patches.get((k + n - 1) % n), patches.get(k)) else {
            return Err(defect("a side's patches"));
        };
        let (Some(&ea), Some(&eb)) = (half_a.get(k), half_b.get(k)) else {
            return Err(defect("a side's edges"));
        };
        let (Some(&fa), Some(&fb)) = (
            made.faces.faces.get((k + n - 1) % n),
            made.faces.faces.get(k),
        ) else {
            return Err(defect("a side's faces"));
        };
        let [nb_a, nb_b] = match rolling.get(k).and_then(Option::as_ref) {
            Some(field) => [0.0, 0.5].map(|from| Beside::Rolling { field, from }),
            None => [Beside::Kind(nb); 2],
        };
        let flipped = facing_against(this, [0.0, 0.0], Edge::Bottom, nb_b)?;
        let a = outer_tangency(before, Edge::Right, nb_a, flipped, budget, stop)?;
        let b = outer_tangency(this, Edge::Bottom, nb_b, flipped, budget, stop)?;
        outer.push(OuterJoin {
            edges: [ea, eb],
            faces: [fa, fb],
            tangency: worse_tangency(a, b),
            flipped,
        });
    }
    Ok((
        Made {
            body: made.body,
            faces: TangentFaces {
                fill: made.faces,
                outer,
            },
        },
        patches,
    ))
}

/// The less proved of two tangencies: unproven if either is (the larger measurement), else
/// the larger bound.
fn worse_tangency(a: Tangency, b: Tangency) -> Tangency {
    match (a, b) {
        (Tangency::Within { angle: x }, Tangency::Within { angle: y }) => {
            Tangency::Within { angle: x.max(y) }
        }
        (Tangency::Unproven { sampled: x }, Tangency::Unproven { sampled: y }) => {
            Tangency::Unproven { sampled: x.max(y) }
        }
        (Tangency::Unproven { sampled }, Tangency::Within { .. })
        | (Tangency::Within { .. }, Tangency::Unproven { sampled }) => {
            Tangency::Unproven { sampled }
        }
    }
}

/// What [`build`] makes: the patch, and for the outer certificates the patches and the
/// halves' edges (side `k`'s half A on patch `k - 1`'s `u = 1`, its half B on patch `k`'s
/// `v = 0`).
struct Built {
    made: Made<NSidedFaces>,
    patches: Vec<NurbsSurface<3>>,
    half_a: Vec<EdgeId>,
    half_b: Vec<EdgeId>,
    /// The field each side beside a ball is proved against, `None` beside any other neighbour.
    rolling: Vec<Option<Rolling>>,
}

/// The working of [`n_sided`] and [`n_sided_tangent`]: with `neighbours`, each middle's lead
/// and twist projected onto its neighbour's tangent directions ([`tangent_to`]).
fn build(
    sides: &[PatchSide],
    neighbours: Option<&[Neighbour]>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Built, PatchError> {
    let n = sides.len();
    if !(MIN_SIDES..=MAX_SIDES).contains(&n) {
        return Err(PatchError::Refused(PatchRefusal::Count { given: n }));
    }
    let zone = doc.resolution().zone().mm();
    let work = looped(sides, zone, ArcForm::Exact, true)?;
    // The neighbours as the loop runs: a ball's centre turned with its side. One that stands
    // still makes a sphere's patch, and is proved against the same field as any ball.
    let mut rolling = vec![None; n];
    let as_run = neighbours
        .map(|nbs| -> Result<Vec<Neighbour>, PatchError> {
            let mut run = nbs.to_vec();
            for (j, ((nb, side), field)) in run.iter_mut().zip(&work).zip(&mut rolling).enumerate()
            {
                if side.turned {
                    *nb = nb.reversed();
                }
                let Neighbour::Ball { centre } = *nb else {
                    continue;
                };
                *field = Rolling::new(side, nb)?;
                if field.is_none() {
                    return Err(PatchError::Unsupported(PatchUnsupported::BallSide(j)));
                }
                let [first, ..] = centre;
                if centre.iter().all(|c| *c == first) {
                    *nb = Neighbour::Sphere { centre: first };
                }
            }
            Ok(run)
        })
        .transpose()?;
    let neighbours = as_run.as_deref();
    // a cone has no normal at its apex: a side beside one is held off it
    if let Some(nbs) = neighbours {
        for (j, (side, nb)) in work.iter().zip(nbs).enumerate() {
            if !off_apex(&side.work, nb) {
                return Err(PatchError::Unsupported(PatchUnsupported::ConeApex(j)));
            }
        }
    }
    // The halves, A from the side's start to its middle and B from the middle on, sharing
    // the middle's homogeneous point.
    let mut halves = Vec::with_capacity(n);
    for side in &work {
        let (a, b) = side.work.split(0.5).map_err(PatchError::Compatible)?;
        let m = *a.points().last().ok_or(defect("a half's points"))?;
        let a = unit(&a)?;
        let b = unit(&b)?;
        let a = set_end(&a, false, m)?;
        let b = set_end(&b, true, m)?;
        halves.push((a, m, b));
    }
    let mut centre = Point3::new(0.0, 0.0, 0.0);
    for (_, m, _) in &halves {
        let p = project(*m);
        centre = Point3::new(centre.x + p.x, centre.y + p.y, centre.z + p.z);
    }
    let k = n as f64;
    let centre = Point3::new(centre.x / k, centre.y / k, centre.z / k);
    let c = lift(centre, 1.0);
    for (_, m, _) in &halves {
        if project(*m).distance(centre) <= zone {
            return Err(PatchError::Unsupported(PatchUnsupported::Centre));
        }
    }
    let spokes = spokes(&halves, centre, zone)?;
    let spoke = |k: usize| spokes.get(k % n).copied().ok_or(defect("a spoke"));
    // beta(t) = beta1 t: the cross derivatives across L_k sum to beta L_k' (module docs).
    let cos = scx_num::fmath::cos(2.0 * core::f64::consts::PI / k);
    let beta1 = -2.0 * cos;
    let lambda = cos / (1.0 + cos);
    // The cusps made by the law of row PF7557, if the corner is: else as at any other corner.
    let cusps = made_cusps(&halves, neighbours, c, &spokes);
    let cusp = |k: usize| cusps.get(k % n).copied().flatten();
    let onto = |j: usize, d: H| onto(&cusps, &halves, neighbours, j, d);
    let mut inner_curves = Vec::with_capacity(n);
    let mut leads = Vec::with_capacity(n);
    for (j, (_, m, _)) in halves.iter().enumerate() {
        let e = spoke(j)?;
        let lead = onto(j, sub(c, *m))?;
        leads.push(lead);
        if neighbours.is_some() {
            let p = project(*m);
            let along = Vec3::new(
                lead[0] - lead[3] * p.x,
                lead[1] - lead[3] * p.y,
                lead[2] - lead[3] * p.z,
            );
            if along.length() <= zone {
                return Err(PatchError::Unsupported(PatchUnsupported::Lead(j)));
            }
        }
        inner_curves.push(bezier(inner_poles(*m, lead, c, e).to_vec())?);
    }
    // Across L_k: into patch k (`plus`) and into patch k - 1 (`minus`).
    let mut plus = Vec::with_capacity(n);
    let mut minus = Vec::with_capacity(n);
    for (j, ((a, m, b), l)) in halves.iter().zip(&inner_curves).enumerate() {
        let [b0, _] = end_derivatives(b)?;
        let [_, a1] = end_derivatives(a)?;
        let (e, next, before) = (spoke(j)?, spoke(j + 1)?, spoke(j + n - 1)?);
        // The twists into patch j, toward the next spoke, and into patch j - 1, toward the one
        // before: each made from its own side's data alone.
        // Into a patch with a cusp it is the bilinear twist of the patch's corners: the spokes
        // stand evenly round the centre, and beside a cusp the sides' middles do not.
        let bilinear = |tip: Option<&H>, k: usize| -> Result<H, PatchError> {
            let (Some(tip), Some((_, other, _))) = (tip, halves.get(k % n)) else {
                return Err(defect("a cusp's corners"));
            };
            Ok(sub(add(*m, *other), add(*tip, c)))
        };
        let into = [cusp(j).is_some(), cusp(j + n - 1).is_some()];
        let mut ahead = onto(
            j,
            if into[0] {
                bilinear(b.points().last(), j + 1)?
            } else {
                sub(next, b0)
            },
        )?;
        let mut behind = onto(
            j,
            if into[1] {
                bilinear(a.points().first(), j + n - 1)?
            } else {
                add(before, a1)
            },
        )?;
        // beside a cone or a sphere a twist keeps the lead tangent along the side too
        if let (Some(nb), Some(&lead), Some(&p)) = (
            neighbours.and_then(|nbs| nbs.get(j)),
            leads.get(j),
            b.points().first(),
        ) {
            let [lower, upper] = nb.halves();
            ahead = twist_on(&upper, 0.0, p, b0, lead, ahead);
            behind = twist_on(&lower.reversed(), 0.0, p, scale(-1.0, a1), lead, behind);
        }
        // The cubic into each patch from its own data; the G1 sum gives the other patch a
        // quartic for it. Each takes the mean of its own cubic and what the other's leaves it,
        // so the two still sum to `beta L_j'` and the sides taken the other way round make the
        // same patch (row PF6893). Beside a cusp the narrow patch takes `NARROW_SHARE` of its own
        // cubic, and the patch across the side what that leaves (row PF7557).
        let g = sub(b0, a1);
        let own = hermite(b0, ahead, next, scale(lambda, add(e, next)))?;
        let other = hermite(
            scale(-1.0, a1),
            behind,
            before,
            scale(lambda, add(e, before)),
        )?;
        let left_by = |c: &NurbsCurve<4>| across_before(l, c, beta1, g);
        let share = match into {
            [true, false] => NARROW_SHARE,
            [false, true] => 1.0 - NARROW_SHARE,
            _ => 0.5,
        };
        let into_this = blend(&own, share, &left_by(&other)?)?;
        let into_before = blend(&other, 1.0 - share, &left_by(&own)?)?;
        plus.push(into_this);
        minus.push(into_before);
    }
    let mut patches = Vec::with_capacity(n);
    for i in 0..n {
        let j = (i + 1) % n;
        let (Some((_, _, b)), Some((a, _, _)), Some(li), Some(lj), Some(dl), Some(mj)) = (
            halves.get(i),
            halves.get(j),
            inner_curves.get(i),
            inner_curves.get(j),
            plus.get(i),
            minus.get(j),
        ) else {
            return Err(defect("a patch's sides"));
        };
        // side i's upper half and side j's lower one
        let beside = |k: usize, half: usize| {
            let nb = neighbours.and_then(|nbs| nbs.get(k))?;
            nb.halves().get(half).map(|nb| (k, *nb))
        };
        patches.push(patch(b, a, li, lj, dl, mj, [beside(i, 1), beside(j, 0)])?);
    }
    let Sheet {
        body,
        faces,
        inner,
        half_a,
        half_b,
    } = sheet(&patches, &halves, centre, doc)?;
    // The certificates: side k's half A on patch k - 1, its half B on patch k.
    let accuracy = target(doc)?;
    let mut bounds = Vec::with_capacity(n);
    for (k, side) in work.iter().enumerate() {
        let (Some(before), Some(this)) = (patches.get((k + n - 1) % n), patches.get(k)) else {
            return Err(defect("a side's patches"));
        };
        let a = side_bound(
            before,
            side,
            [0.0, 0.5],
            [Point2::new(1.0, 0.0), Point2::new(1.0, 1.0)],
            accuracy,
            budget,
            stop,
        )?;
        let b = side_bound(
            this,
            side,
            [0.5, 1.0],
            [Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)],
            accuracy,
            budget,
            stop,
        )?;
        bounds.push(worse(a, b));
    }
    let mut joins = Vec::with_capacity(n);
    for (k, &edge) in inner.iter().enumerate() {
        let (Some(this), Some(before)) = (patches.get(k), patches.get((k + n - 1) % n)) else {
            return Err(defect("an inner side's patches"));
        };
        let (Some(&fa), Some(&fb)) = (faces.get(k), faces.get((k + n - 1) % n)) else {
            return Err(defect("an inner side's faces"));
        };
        joins.push(InnerJoin {
            edge,
            faces: [fa, fb],
            tangency: tangency(this, before, budget, stop)?,
        });
    }
    Ok(Built {
        made: Made {
            body,
            faces: NSidedFaces {
                faces,
                sides: bounds,
                joins,
            },
        },
        patches,
        half_a,
        half_b,
        rolling,
    })
}

/// How much of its own cubic across an inner side the narrow patch at a cusp takes, the rest what
/// the other patch's leaves. A choice, not derived: of a half, three quarters and the whole, on
/// the corners of row `PF7557`, with a half the normals of the narrowest patches fit in no half space,
/// and the whole bends the patches beside them.
const NARROW_SHARE: f64 = 0.75;

/// A corner of the patch between two sides on two planes that run into it along one line, from
/// the same side: a blend's hole ends so at a sharp edge that fades out into it.
#[derive(Debug, Clone, Copy)]
struct Cusp {
    /// The corner.
    tip: Point3,
    /// The sum of the planes' unit normals, each on the side the other plane's half runs to.
    bisector: Vec3,
}

impl Cusp {
    /// Whether the derivative `d` at `p`, the middle of a side on a plane of `normal`, projected
    /// square to the plane, is led in towards the bisector's plane through the sharp edge, against
    /// `d` itself. Along the bisector `d` keeps its distance from that plane.
    fn square_leads_in(&self, normal: Vec3, p: Point3, d: H) -> bool {
        let out = self.off(normal, p);
        let e = Vec3::new(d[0] - d[3] * p.x, d[1] - d[3] * p.y, d[2] - d[3] * p.z);
        // the square projection takes `e . normal` times `normal` away, `normal . across > 0`
        e.dot(normal) * out > 0.0
    }

    /// How far `p` lies off the bisector's plane through the sharp edge, along the part of
    /// `normal` across it (not a unit).
    fn off(&self, normal: Vec3, p: Point3) -> f64 {
        let b = self.bisector;
        (normal - b * (normal.dot(b) / b.dot(b))).dot(p - self.tip)
    }
}

/// The `cusps` of a corner that is made by the law of row `PF7557`, all of them or none (`c` the
/// centre). Read from the sides before anything is built:
/// - at one of them a square lead takes its curve past the sharp edge ([`crossed_over`]); and
/// - every bisector-led curve passes the forward test ([`goes_forward`], in floating point). The
///   bisector can lie almost in a side's plane, and a lead along it then has no bound: it can take
///   the curve out and back through its own start. Such a corner keeps the square leads.
fn made_cusps(
    halves: &[(NurbsCurve<4>, H, NurbsCurve<4>)],
    neighbours: Option<&[Neighbour]>,
    c: H,
    spokes: &[H],
) -> Vec<Option<Cusp>> {
    let cusps = cusps(halves, neighbours);
    let none = vec![None; halves.len()];
    if !crossed_over(&cusps, halves, neighbours, c) {
        return none;
    }
    let forward = halves
        .iter()
        .zip(spokes)
        .enumerate()
        .all(|(j, ((_, m, _), e))| {
            let d = sub(c, *m);
            let Some((normal, cusp)) = bisected(&cusps, halves, neighbours, j, d) else {
                return true;
            };
            let lead = onto_plane(normal, cusp.bisector, project(*m), d);
            goes_forward(&inner_poles(*m, lead, c, *e))
        });
    if forward { cusps } else { none }
}

/// Whether at one of the `cusps` an inner curve led square to its side's plane has its second
/// control point, a quarter of the lead from the side's middle, on the far side of the sharp
/// edge's bisector plane (`c` the centre). A sign the curve is drawn over the edge, no proof that
/// it crosses it: on the corners row `PF7557` looked at (two boxes, two roofs, the saddle) the
/// patches beside such an edge folded and the others did not.
fn crossed_over(
    cusps: &[Option<Cusp>],
    halves: &[(NurbsCurve<4>, H, NurbsCurve<4>)],
    neighbours: Option<&[Neighbour]>,
    c: H,
) -> bool {
    let n = halves.len();
    let past = |cusp: &Cusp, j: usize| {
        let (Some(nb @ Neighbour::Plane { normal }), Some((_, m, _))) =
            (neighbours.and_then(|nbs| nbs.get(j)), halves.get(j))
        else {
            return false;
        };
        let p = project(*m);
        let next = project(add(*m, scale(0.25, tangent_to(nb, p, sub(c, *m)))));
        cusp.off(*normal, p) * cusp.off(*normal, next) < 0.0
    };
    cusps
        .iter()
        .enumerate()
        .any(|(i, cusp)| cusp.is_some_and(|cusp| past(&cusp, i) || past(&cusp, (i + 1) % n)))
}

/// Whether the curve of these control points goes forward along the line from its start to its
/// end all the way: every control point lies ahead of the one before along it, every weight
/// positive. Then it never comes back to a height it left, its start's among them: less any
/// height the numerator's Bernstein coefficients change sign once, so the curve is there once.
/// Sufficient, not needed.
fn goes_forward(poles: &[H; 5]) -> bool {
    let [first, .., last] = poles;
    let along = project(*last) - project(*first);
    poles.iter().all(|q| q[3] > 0.0)
        && poles
            .windows(2)
            .all(|w| matches!(w, [a, b] if (project(*b) - project(*a)).dot(along) > 0.0))
}

/// The control points of the inner curve from a side's middle `m`, led by `lead`, to the centre
/// `c` along the spoke `e`.
fn inner_poles(m: H, lead: H, c: H, e: H) -> [H; 5] {
    [
        m,
        add(m, scale(0.25, lead)),
        add(c, scale(0.5, e)),
        add(c, scale(0.25, e)),
        c,
    ]
}

/// The plane's normal and the cusp where a derivative `d` at side `j`'s middle is projected along
/// the cusp's bisector: beside one cusp, where square would lead it in to the edge. A side with a
/// cusp at each end has no one bisector: square to its plane.
fn bisected(
    cusps: &[Option<Cusp>],
    halves: &[(NurbsCurve<4>, H, NurbsCurve<4>)],
    neighbours: Option<&[Neighbour]>,
    j: usize,
    d: H,
) -> Option<(Vec3, Cusp)> {
    let n = halves.len();
    let Neighbour::Plane { normal } = *neighbours?.get(j)? else {
        return None;
    };
    let at = |k: usize| cusps.get(k % n).copied().flatten();
    let ((Some(cusp), None) | (None, Some(cusp))) = (at(j + n - 1), at(j)) else {
        return None;
    };
    let (_, m, _) = halves.get(j)?;
    cusp.square_leads_in(normal, project(*m), d)
        .then_some((normal, cusp))
}

/// The derivative `d` at side `j`'s middle projected onto its neighbour's tangent directions
/// there, where given: square, or along a bisector ([`bisected`]).
fn onto(
    cusps: &[Option<Cusp>],
    halves: &[(NurbsCurve<4>, H, NurbsCurve<4>)],
    neighbours: Option<&[Neighbour]>,
    j: usize,
    d: H,
) -> Result<H, PatchError> {
    let Some(nbs) = neighbours else {
        return Ok(d);
    };
    let (Some(nb), Some((_, m, _))) = (nbs.get(j), halves.get(j)) else {
        return Err(defect("a side's neighbour"));
    };
    let p = project(*m);
    Ok(match bisected(cusps, halves, neighbours, j, d) {
        Some((normal, cusp)) => onto_plane(normal, cusp.bisector, p, d),
        None => tangent_to(nb, p, d),
    })
}

/// The [`Cusp`] of each patch (the second half of side `i`, the first of side `i + 1`), within
/// [`G1_ANGLE`]; `None` at every other corner, and where the planes are one.
fn cusps(
    halves: &[(NurbsCurve<4>, H, NurbsCurve<4>)],
    neighbours: Option<&[Neighbour]>,
) -> Vec<Option<Cusp>> {
    let point = |h: &H| project(*h);
    let one = |i: usize| -> Option<Cusp> {
        let j = (i + 1) % halves.len();
        let nbs = neighbours?;
        let (Neighbour::Plane { normal: ni }, Neighbour::Plane { normal: nj }) =
            (*nbs.get(i)?, *nbs.get(j)?)
        else {
            return None;
        };
        let ((_, mi, b), (a, mj, _)) = (halves.get(i)?, halves.get(j)?);
        let tip = point(b.points().last()?);
        let (back, on) = (
            point(b.points().iter().rev().nth(1)?) - tip,
            point(a.points().get(1)?) - tip,
        );
        if back.dot(on) <= 0.0
            || back.cross(on).length() > G1_ANGLE * back.length() * on.length()
            || ni.cross(nj).length() <= G1_ANGLE * ni.length() * nj.length()
        {
            return None;
        }
        let towards = |n: Vec3, m: &H| {
            let s = if n.dot(point(m) - tip) < 0.0 {
                -1.0
            } else {
                1.0
            };
            n * (s / n.length())
        };
        Some(Cusp {
            tip,
            bisector: towards(ni, mj) + towards(nj, mi),
        })
    };
    (0..halves.len()).map(one).collect()
}

/// The homogeneous derivative `d` at the point `p` of a side on a plane of `normal`, projected
/// onto the plane along `along` (its weight kept, as [`tangent_to`]).
fn onto_plane(normal: Vec3, along: Vec3, p: Point3, d: H) -> H {
    let e = Vec3::new(d[0] - d[3] * p.x, d[1] - d[3] * p.y, d[2] - d[3] * p.z);
    let k = e.dot(normal) / along.dot(normal);
    [
        d[0] - k * along.x,
        d[1] - k * along.y,
        d[2] - k * along.z,
        d[3],
    ]
}

/// The homogeneous derivative `d` at the point `p` of a side, its middle, projected onto `neighbour`'s
/// tangent directions there: its point part `E = d_xyz - d_w p` is what the derivative of
/// the projected curve is a positive multiple of. On a plane of normal `n`, `E` less its part
/// along `n` (`d_xyz` moved by that, `d_w` kept): `(d_xyz - d_w P) . n = 0` then holds at
/// every point `P` of the plane, as `P . n` is the same. On a cylinder or a sweep of axis
/// `a`, `E`'s part along `a` with weight 0: a ruling, tangent at every point of the side.
fn tangent_to(neighbour: &Neighbour, p: Point3, d: H) -> H {
    let e = Vec3::new(d[0] - d[3] * p.x, d[1] - d[3] * p.y, d[2] - d[3] * p.z);
    match *neighbour {
        Neighbour::Plane { normal } => {
            let k = e.dot(normal) / normal.dot(normal);
            [
                d[0] - k * normal.x,
                d[1] - k * normal.y,
                d[2] - k * normal.z,
                d[3],
            ]
        }
        Neighbour::Cylinder { axis, .. } | Neighbour::Sweep { axis } => {
            let k = e.dot(axis) / axis.dot(axis);
            [k * axis.x, k * axis.y, k * axis.z, 0.0]
        }
        Neighbour::Cone { .. } | Neighbour::Sphere { .. } | Neighbour::Ball { .. } => {
            // the tangent plane at `p`, the side's middle, as a plane's of the normal there
            let normal = neighbour.normal_on_side(p, 0.5).unwrap_or(e);
            let nn = normal.dot(normal);
            if nn.is_nan() || nn <= 0.0 {
                return d;
            }
            let k = e.dot(normal) / nn;
            [
                d[0] - k * normal.x,
                d[1] - k * normal.y,
                d[2] - k * normal.z,
                d[3],
            ]
        }
    }
}

/// `c` with its first (`start`) or last control point `h`.
fn set_end(c: &NurbsCurve<4>, start: bool, h: H) -> Result<NurbsCurve<4>, PatchError> {
    let mut pts = c.points().to_vec();
    let slot = if start {
        pts.first_mut()
    } else {
        pts.last_mut()
    };
    if let Some(p) = slot {
        *p = h;
    }
    NurbsCurve::new(c.knot_vector().clone(), pts, None).map_err(PatchError::Compatible)
}

/// The spokes `e_j = X cos(2 pi j / n) + Y sin(2 pi j / n)` (weight 0): the first harmonic of
/// the middles about the centre, an affine image of the regular n-gon, so
/// `e_(j - 1) + e_(j + 1) = 2 cos(2 pi / n) e_j`. The centre's tangent plane is that of `X`
/// and `Y`; [`PatchUnsupported::CentrePlane`] where it has none (`X x Y` under the zone
/// times the longer).
fn spokes(
    halves: &[(NurbsCurve<4>, H, NurbsCurve<4>)],
    centre: Point3,
    zone: f64,
) -> Result<Vec<H>, PatchError> {
    let n = halves.len();
    let k = n as f64;
    let angle = |j: usize| 2.0 * core::f64::consts::PI * j as f64 / k;
    let (mut x, mut y) = (Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0));
    for (j, (_, m, _)) in halves.iter().enumerate() {
        let p = project(*m);
        let v = Vec3::new(p.x - centre.x, p.y - centre.y, p.z - centre.z);
        let (c, s) = (scx_num::fmath::cos(angle(j)), scx_num::fmath::sin(angle(j)));
        x += v * (2.0 * c / k);
        y += v * (2.0 * s / k);
    }
    if x.cross(y).length() <= zone * x.length().max(y.length()) {
        return Err(PatchError::Unsupported(PatchUnsupported::CentrePlane));
    }
    Ok((0..n)
        .map(|j| {
            let e = x * scx_num::fmath::cos(angle(j)) + y * scx_num::fmath::sin(angle(j));
            [e.x, e.y, e.z, 0.0]
        })
        .collect())
}

/// `share` of the cubic `c` and the rest of the quartic `q`, a quartic.
fn blend(c: &NurbsCurve<4>, share: f64, q: &NurbsCurve<4>) -> Result<NurbsCurve<4>, PatchError> {
    let (Ok(c), Ok(q)) = (
        <&[H; 4]>::try_from(c.points()),
        <&[H; 5]>::try_from(q.points()),
    ) else {
        return Err(defect("a derivative across an inner side"));
    };
    bezier(
        raised(*c)
            .into_iter()
            .zip(q)
            .map(|(a, b)| add(scale(share, a), scale(1.0 - share, *b)))
            .collect(),
    )
}

/// A cubic's Bezier points raised to degree 4.
fn raised(p: [H; 4]) -> [H; 5] {
    [
        p[0],
        add(scale(0.25, p[0]), scale(0.75, p[1])),
        add(scale(0.5, p[1]), scale(0.5, p[2])),
        add(scale(0.75, p[2]), scale(0.25, p[3])),
        p[3],
    ]
}

/// The derivative across `l` into the patch before it, `beta1 t l'(t) - plus(t) + g H0(t)`,
/// a quartic: the two cross derivatives sum to `beta l'` (G1), but for `g H0`, which takes
/// the side's derivative at its middle where its halves' differ (`g` their difference, zero
/// where the side is smooth there).
fn across_before(
    l: &NurbsCurve<4>,
    plus: &NurbsCurve<4>,
    beta1: f64,
    g: H,
) -> Result<NurbsCurve<4>, PatchError> {
    let (Ok(q), Ok(p)) = (
        <&[H; 5]>::try_from(l.points()),
        <&[H; 4]>::try_from(plus.points()),
    ) else {
        return Err(defect("an inner side's Bezier points"));
    };
    // beta1 t l'(t): l' has points 4 (q_(i+1) - q_i); t B3_i = (i + 1) / 4 B4_(i+1).
    let mut out = [[0.0; 4]; 5];
    for i in 0..4 {
        let (Some(&a), Some(&b)) = (q.get(i), q.get(i + 1)) else {
            return Err(defect("an inner side's point"));
        };
        if let Some(o) = out.get_mut(i + 1) {
            *o = scale(beta1 * (i + 1) as f64, sub(b, a));
        }
    }
    // less plus, raised to degree 4.
    let raised = raised(*p);
    // and g H0, raised: (g, g, g/2, 0, 0).
    let gh = [g, g, scale(0.5, g), [0.0; 4], [0.0; 4]];
    for ((o, r), e) in out.iter_mut().zip(raised).zip(gh) {
        *o = add(sub(*o, r), e);
    }
    bezier(out.to_vec())
}

/// Patch `i`: bottom `B_i`, right `A_(i+1)`, top `L_(i+1)` reversed, left `L_i`, the
/// derivative across the left `dl` (into this patch across `L_i`) and across the top the
/// negated `minus` of `L_(i+1)` reversed, the free sides' cross derivatives cubic between
/// their ends' and the twist at the outer corner 0. Beside a cone or a sphere (`beside`,
/// the bottom's and the right's neighbours with their sides' indices) the free side's cross
/// derivative is the one exactly tangent to it ([`tangent_field`]), and the outer corner's
/// twist is moved along the normal to keep it so to first order there, where both sides are
/// beside one ([`twist_on`]).
#[allow(clippy::too_many_arguments)]
fn patch(
    b: &NurbsCurve<4>,
    a: &NurbsCurve<4>,
    left: &NurbsCurve<4>,
    next: &NurbsCurve<4>,
    dl: &NurbsCurve<4>,
    minus: &NurbsCurve<4>,
    beside: [Option<(usize, Neighbour)>; 2],
) -> Result<NurbsSurface<3>, PatchError> {
    let top = unit(&next.reversed())?;
    let across_top = unit(&minus.reversed())?;
    let negated: Vec<H> = across_top
        .points()
        .iter()
        .map(|q| scale(-1.0, *q))
        .collect();
    let across_top = bezier(negated)?;
    let [_, bd1] = end_derivatives(b)?;
    let [ad0, _] = end_derivatives(a)?;
    let [ld0, _] = end_derivatives(left)?;
    let [_, td1] = end_derivatives(&top)?;
    let [t00, t01] = end_derivatives(dl)?;
    let [_, t11] = end_derivatives(&across_top)?;
    let [on_bottom, on_right] = beside.map(|x| x.filter(|(_, nb)| nb.cross_curvature().is_none()));
    let mut t10 = [0.0; 4];
    if let (Some((_, nbb)), Some((_, nba)), Some(&pb), Some(&pa)) =
        (on_bottom, on_right, b.points().last(), a.points().first())
    {
        t10 = twist_on(&nbb, 1.0, pb, bd1, ad0, t10);
        t10 = twist_on(&nba, 0.0, pa, ad0, bd1, t10);
    }
    let field = |side: &NurbsCurve<4>, on: Option<(usize, Neighbour)>, ends, twists| {
        let [p0, p1]: [H; 2] = ends;
        let [m0, m1]: [H; 2] = twists;
        match on {
            Some((k, nb)) => tangent_field(side, &nb, ends, twists)?
                .ok_or(PatchError::Unsupported(PatchUnsupported::CurvedSide(k))),
            None => hermite(p0, m0, p1, m1),
        }
    };
    let across_bottom = field(b, on_bottom, [ld0, ad0], [t00, t10])?;
    let across_right = field(a, on_right, [bd1, td1], [t10, t11])?;
    hermite_net(&Hermite {
        bottom: b,
        top: &top,
        across_bottom: &across_bottom,
        across_top: &across_top,
        left,
        right: a,
        across_left: dl,
        across_right: &across_right,
        twists: [t00, t10, t01, t11],
    })
}

/// An edge of a patch's iso curve over `[0, 1]`.
pub(super) fn iso_edge(
    draft: &mut Draft,
    patch: &NurbsSurface<3>,
    axis: ParamAxis,
    t: f64,
    ends: [VertexId; 2],
) -> Result<EdgeId, PatchError> {
    let iso = patch.iso(axis, t).map_err(PatchError::Surface)?;
    let interval = unit_interval()?;
    Ok(draft
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(iso)),
                interval,
            },
            ends,
        ))
        .map_err(MakeError::from)?)
}

fn unit_interval() -> Result<Extent1d, PatchError> {
    Extent1d::new(0.0, 1.0).ok_or(defect("the unit interval"))
}

/// A use of `edge` with the pcurve `origin + t dir` over `[0, 1]`.
pub(super) fn edge_use(
    edge: EdgeId,
    sense: Sense,
    origin: [f64; 2],
    dir: [f64; 2],
) -> Result<EdgeUse, PatchError> {
    let line = Line2::new(Point2::new(origin[0], origin[1]), Vec2::new(dir[0], dir[1]))
        .map_err(|e| PatchError::Make(MakeError::Defect(Defect::Curve(e))))?;
    Ok(EdgeUse::new(
        edge,
        sense,
        UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: unit_interval()?,
        },
    ))
}

/// What [`sheet`] makes.
struct Sheet {
    body: scx_brep::Brep,
    faces: Vec<FaceId>,
    /// `L_k`, from side `k`'s middle to the centre.
    inner: Vec<EdgeId>,
    /// Side `k`'s half A, from its start to its middle.
    half_a: Vec<EdgeId>,
    /// Side `k`'s half B, from its middle to its end.
    half_b: Vec<EdgeId>,
}

/// The sheet of the patches: its body, the faces, the inner edges and the sides' halves.
fn sheet(
    patches: &[NurbsSurface<3>],
    halves: &[(NurbsCurve<4>, H, NurbsCurve<4>)],
    centre: Point3,
    doc: Document,
) -> Result<Sheet, PatchError> {
    let n = patches.len();
    let mut draft = Draft::new();
    let shell = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(MakeError::from)?;
    let vertex = |draft: &mut Draft, p| {
        draft
            .add_vertex(VertexRecord::new(p))
            .map_err(MakeError::from)
    };
    let vc = vertex(&mut draft, centre)?;
    let mut corners = Vec::with_capacity(n);
    let mut middles = Vec::with_capacity(n);
    for (a, m, _) in halves {
        let p = project(*a.points().first().ok_or(defect("a half's start"))?);
        corners.push(vertex(&mut draft, p)?);
        middles.push(vertex(&mut draft, project(*m))?);
    }
    let get = |v: &[VertexId], k: usize| v.get(k % n).copied().ok_or(defect("a vertex"));
    let mut half_b = Vec::with_capacity(n);
    let mut half_a = Vec::with_capacity(n);
    let mut inner = Vec::with_capacity(n);
    for k in 0..n {
        let (Some(this), Some(before)) = (patches.get(k), patches.get((k + n - 1) % n)) else {
            return Err(defect("an edge's patch"));
        };
        let (mk, pk, pk1) = (get(&middles, k)?, get(&corners, k)?, get(&corners, k + 1)?);
        half_b.push(iso_edge(&mut draft, this, ParamAxis::V, 0.0, [mk, pk1])?);
        half_a.push(iso_edge(&mut draft, before, ParamAxis::U, 1.0, [pk, mk])?);
        inner.push(iso_edge(&mut draft, this, ParamAxis::U, 0.0, [mk, vc])?);
    }
    let mut faces = Vec::with_capacity(n);
    for (i, patch) in patches.iter().enumerate() {
        let j = (i + 1) % n;
        let edge = |e: &[EdgeId], k: usize| e.get(k).copied().ok_or(defect("an edge"));
        let uses = vec![
            edge_use(edge(&half_b, i)?, Sense::Forward, [0.0, 0.0], [1.0, 0.0])?,
            edge_use(edge(&half_a, j)?, Sense::Forward, [1.0, 0.0], [0.0, 1.0])?,
            edge_use(edge(&inner, j)?, Sense::Forward, [1.0, 1.0], [-1.0, 0.0])?,
            edge_use(edge(&inner, i)?, Sense::Reversed, [0.0, 0.0], [0.0, 1.0])?,
        ];
        let record = FaceRecord::new(
            held(patch.clone()),
            [shell, shell],
            vec![LoopRecord::new(uses)],
        );
        faces.push(draft.add_face(record).map_err(MakeError::from)?);
    }
    let body = match draft.finish(&doc) {
        Ok((body, _)) => body,
        Err(un) => return Err(MakeError::Defect(Defect::Finish(un.cause)).into()),
    };
    Ok(Sheet {
        body,
        faces,
        inner,
        half_a,
        half_b,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    /// Straight sides by way of the points given, each from its corner by its middle to the next.
    fn halves(sides: &[[[f64; 3]; 5]]) -> Vec<(NurbsCurve<4>, H, NurbsCurve<4>)> {
        let h = |p: [f64; 3]| [p[0], p[1], p[2], 1.0];
        sides
            .iter()
            .map(|[a, b, m, c, d]| {
                let half = |q: [[f64; 3]; 3]| bezier(q.map(h).to_vec()).unwrap();
                (half([*a, *b, *m]), h(*m), half([*m, *c, *d]))
            })
            .collect()
    }

    fn at_half(q: &[H; 5]) -> H {
        let w = [1.0, 4.0, 6.0, 4.0, 1.0];
        q.iter()
            .zip(w)
            .fold([0.0; 4], |s, (p, w)| add(s, scale(w / 16.0, *p)))
    }

    /// Row `PF7557`, the review's control: a cusp at the origin between the planes `y = 0` and
    /// `y = k x`, 2.9 degrees apart, whose square leads cross over. Its bisector lies almost in
    /// the first side's plane: along it the lead of (-5, 0) becomes (35, 0), and the inner curve
    /// is back at its start at half its parameter. The corner keeps the square leads.
    #[test]
    fn a_lead_that_brings_its_curve_back_to_its_start_is_not_taken() {
        let k = 80.0 / 1599.0;
        let middles = [
            [1.0, 0.0, 0.0],
            [1.0, k, 0.0],
            [-9.0, -5.5, 0.0],
            [-9.0, 1.5 - k, 0.0],
        ];
        let (tip, up) = ([0.0; 3], [0.0, 0.0, 1.0]);
        let (p, q, s) = ([3.0, 3.0 * k, -2.0], [-9.0, 0.0, -3.0], [3.0, 0.0, -2.0]);
        let sides = halves(&[
            [s, s, middles[0], up, tip],
            [tip, up, middles[1], p, p],
            [p, p, middles[2], q, q],
            [q, q, middles[3], s, s],
        ]);
        let plane = |x: f64, y: f64, z: f64| Neighbour::Plane {
            normal: Vec3::new(x, y, z),
        };
        let nbs = [
            plane(0.0, 1.0, 0.0),
            plane(80.0, -1599.0, 0.0),
            plane(0.0, 0.0, 1.0),
            plane(0.0, 0.0, 1.0),
        ];
        let c = [-4.0, -1.0, 0.0, 1.0];
        let spokes = spokes(&sides, project(c), 1e-5).unwrap();
        let cusps = cusps(&sides, Some(&nbs));
        assert_eq!(
            cusps.iter().map(Option::is_some).collect::<Vec<_>>(),
            [true, false, false, false]
        );
        assert!(crossed_over(&cusps, &sides, Some(&nbs), c));
        let (m, e) = (sides[0].1, spokes[0]);
        let near = |a: H, b: [f64; 3]| (project(a) - Point3::new(b[0], b[1], b[2])).length();
        let lead = onto(&cusps, &sides, Some(&nbs), 0, sub(c, m)).unwrap();
        assert!(near([lead[0], lead[1], lead[2], 1.0], [35.0, 0.0, 0.0]) <= 1e-9);
        let back = inner_poles(m, lead, c, e);
        assert!(
            near(at_half(&back), middles[0]) <= 1e-9,
            "{:?}",
            at_half(&back)
        );
        assert!(!goes_forward(&back));

        let kept = made_cusps(&sides, Some(&nbs), c, &spokes);
        assert!(kept.iter().all(Option::is_none));
        let lead = onto(&kept, &sides, Some(&nbs), 0, sub(c, m)).unwrap();
        assert!(near([lead[0], lead[1], lead[2], 1.0], [-5.0, 0.0, 0.0]) <= 1e-9);
        assert!(goes_forward(&inner_poles(m, lead, c, e)));
    }
}
