// Written for solidcorex. Apache-2.0.
//! The rib of two rounds at a slight turn just where their common support bends (row `PF7802`).
//!
//! | Rust          | Pin                                                                      |
//! |---------------|--------------------------------------------------------------------------|
//! | [`mitre`]     | `fillet_geom/p3.rs` `line_on_both_fillets`, `line_on_one_fillet` (#37495) |
//! | the two fits  | `blend_corner/proved_trim.rs` `lifted_trim`, `proved_trim_gap`           |
//!
//! A flat top runs on into a round, and the wall below turns by a fraction of a degree at the
//! same place. The two rounds are tangent to the support, and so to each other, where their rib
//! starts on it. As the support bends there, two curves of the rounds' intersection cross at
//! that point, the rib and one that leaves along the support, and the rounds part so slowly
//! beside the rib that no trace holds to it. The rib is drawn on one round between its two ends
//! and proved within the tolerance on both.
//!
//! Differences from the pin. It tries this after its trace has failed; here the faces decide it
//! ([`turns`]) and nothing is tried before or after. It joins the ends by a straight trim on
//! the round; here the round is cut by the plane through both ends that holds the support's
//! normal, which is the mitre of two rounds along straight edges on a plane, and a circle or an
//! ellipse on a cylinder.

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_num::{Accuracy, Owed, Resolution};
use scx_nurbs::Approach;
use scx_surface::blend::ExactRound;
use scx_surface::{
    CurveKind, PcurveAim, PcurveError, PcurveFitError, Plane, Surface, SurfaceError, SurfaceKind,
    circle_row_gap, fit_pcurve,
};

use super::{
    Mitre, Nets, Retried, beside, corner_tol, crossing, curve_foot, foot_at, lift_upper, net_of,
    on_one, rail_foot, side_cut,
};
use crate::corner::CornerError;
use crate::{BlendFace, PlanError, Run};

/// Both parameters from above, as a face's normal is read elsewhere.
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// Whether the rib of the turn at `v` of rounds `[a, b]`, traced as `runs`, is [`mitre`]'s, across
/// the edge `split` of the support they share. Read by the plan before any corner is solved, off
/// the faces and the traces:
///
/// - two rounds of one constant radius `r` and a circle's section, at least one of them a net
///   (two analytic ones have their own mitre), their shared rails on the two sides of `split`,
///   where the support changes surface: on one surface, split or not, two rounds have one
///   intersection curve there;
/// - their side rails leaving at one point, as [`super::closes`] reads it;
/// - a turn `a` of the two edges so slight that `r (1 / cos a - 1)`, the most the rails then reach
///   a split across them apart, is within the pin's corner tolerance ([`corner_tol`]). At a
///   greater turn the rounds part fast enough for the trace.
pub(crate) fn turns(
    body: &Brep,
    v: VertexId,
    split: EdgeId,
    edges: [EdgeId; 2],
    runs: [&Run; 2],
) -> bool {
    turns_at(body, v, split, edges, runs).unwrap_or(false)
}

/// [`turns`]; `None` where something it reads is not there.
fn turns_at(
    body: &Brep,
    v: VertexId,
    split: EdgeId,
    edges: [EdgeId; 2],
    runs: [&Run; 2],
) -> Option<bool> {
    let Some(ra) = one_net_round(runs) else {
        return Some(false);
    };
    let sides: Vec<FaceId> = body.edge(split)?.fins().map(|f| f.face).collect();
    let mut slots = [0; 2];
    for (slot, run) in slots.iter_mut().zip(runs) {
        *slot = run.faces().iter().position(|f| sides.contains(f))?;
    }
    let [ja, jb] = slots;
    let [run_a, run_b] = runs;
    let (fa, fb) = (*run_a.faces().get(ja)?, *run_b.faces().get(jb)?);
    if fa == fb || on_one(body, fa, fb) {
        return Some(false);
    }
    let at = body.vertex(v)?.point();
    let tol = body.resolution().approx().mm();
    let bound = |run: &Run| run.reaching(tol, run.bound());
    let reach = 4.0 * tol + bound(run_a).max(bound(run_b));
    let pa = foot_at(body, run_a, 1 - ja, v, at)?;
    let pb = foot_at(body, run_b, 1 - jb, v, at)?;
    let [a, b] = edges;
    let u = crate::runout::leaving(body, a, v)?;
    let w = crate::runout::leaving(body, b, v)?;
    let cos = -u.dot(w);
    Some(
        (pa - pb).length() <= reach
            && cos > 0.0
            && ra * (1.0 - cos) <= corner_tol(body, edges) * cos,
    )
}

/// Whether the rib of the turn at `v` of rounds `[a, b]`, traced as `runs`, is [`mitre`]'s across
/// the crease `side` of the faces they do not share (row `PF12088`): a chamfer round a tapered
/// block's rounded upright is creased where its flat part runs on into the bend, by nothing at
/// both ends of that crease and by a thousandth of a radian between. The rounds beside it share
/// the wall and touch it at one point of their rib, and where the rib ends on the crease they
/// still part by the crease's own small angle: no trace holds to it.
///
/// - two rounds of one constant radius `r` and a circle's section, at least one of them a net,
///   on one support they share;
/// - their edges tangent at `v`, `r (1 / cos a - 1)` of what they turn there within the pin's
///   corner tolerance ([`corner_tol`]);
/// - so slight a crease where their side rails reach it that the same measure of its angle is too:
///   the two sections of the one ball that touches all three faces stand `r t` apart there at an
///   angle `t`, and an arc of that ball between them off either round by less than `r t t / 2`.
///   At a greater angle the rounds part fast enough for the trace.
///
/// # Errors
///
/// [`PlanError::Exhausted`] and [`PlanError::Stopped`], from placing the two feet on the faces.
pub(crate) fn beside_crease(
    body: &Brep,
    (v, side): (VertexId, EdgeId),
    edges: [EdgeId; 2],
    runs: [&Run; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let Some((radius, tol, beside)) = turns_slightly(body, v, side, edges, runs) else {
        return Ok(false);
    };
    for (faces, foot) in beside {
        let mut normals = [None; 2];
        for (n, f) in normals.iter_mut().zip(faces) {
            *n = normal_near(body, f, foot, budget, stop)?;
        }
        let [Some(m), Some(n)] = normals else {
            return Ok(false);
        };
        if !slight_within(radius, m.dot(n).abs(), tol) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `radius (1 / cos - 1)` is within `tol`.
fn slight_within(radius: f64, cos: f64, tol: f64) -> bool {
    cos > 0.0 && radius * (1.0 - cos) <= tol * cos
}

/// The normal of face `f` at its point nearest `p`; `None` where it has none.
fn normal_near(
    body: &Brep,
    f: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, PlanError> {
    let Some(s) = body.face(f).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    match s.invert(p, None, None, budget, stop) {
        Ok(near) => Ok(s.normal(near.foot().at, ABOVE).map(UnitVec3::as_vec)),
        Err(SurfaceError::Exhausted(x)) => Err(PlanError::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(PlanError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The two faces beside a crease, and the foot of one round's side rail on it.
type BesideFoot = ([FaceId; 2], Point3);

/// What [`beside_crease`] reads before the crease's own angle, where all of it holds: the radius,
/// the corner tolerance and each round's foot at the crease with the crease's two faces.
fn turns_slightly(
    body: &Brep,
    v: VertexId,
    side: EdgeId,
    edges: [EdgeId; 2],
    runs: [&Run; 2],
) -> Option<(f64, f64, [BesideFoot; 2])> {
    let radius = one_net_round(runs)?;
    let beside: Vec<FaceId> = body.edge(side)?.fins().map(|f| f.face).collect();
    let mut slots = [0; 2];
    for (slot, run) in slots.iter_mut().zip(runs) {
        *slot = run.faces().iter().position(|f| beside.contains(f))?;
    }
    let [ja, jb] = slots;
    let [run_a, run_b] = runs;
    let (fa, fb) = (*run_a.faces().get(ja)?, *run_b.faces().get(jb)?);
    let shared = [*run_a.faces().get(1 - ja)?, *run_b.faces().get(1 - jb)?];
    if fa == fb || !(shared[0] == shared[1] || on_one(body, shared[0], shared[1])) {
        return None;
    }
    let tol = corner_tol(body, edges);
    let [a, b] = edges;
    let turned = -crate::runout::leaving(body, a, v)?.dot(crate::runout::leaving(body, b, v)?);
    if !slight_within(radius, turned, tol) {
        return None;
    }
    let at = body.vertex(v)?.point();
    let foot = |run: &Run, j: usize| foot_at(body, run, j, v, at);
    let feet = [foot(run_a, ja)?, foot(run_b, jb)?];
    Some((radius, tol, feet.map(|foot| ([fa, fb], foot))))
}

/// The radius of two rounds of one constant radius and a circle's section, at least one of them a
/// net: two analytic ones have their own mitre.
fn one_net_round(runs: [&Run; 2]) -> Option<f64> {
    let [ra, rb] = runs.map(|run| super::circle_of(run.blend()));
    let (ra, rb) = (ra?, rb?);
    // one radius asked for both, not two near each other
    let one = ra.to_bits() == rb.to_bits();
    let exact = runs.map(Run::exact);
    let round = |e: &Option<ExactRound>| {
        matches!(
            e,
            None | Some(ExactRound::Cylinder(_) | ExactRound::Torus(_))
        )
    };
    (one && exact.iter().all(round) && !exact.iter().all(Option::is_some)).then_some(ra)
}

/// The rib of a turn [`turns`] or [`beside_crease`] takes, from the shared rails' crossing to the side point:
/// the cut of one round, the analytic one where there is one, by the plane through both ends
/// along the support's normal, its pcurves on both rounds within the pin's corner tolerance
/// ([`corner_tol`]), proved span by span. How far it stands off the two rounds as their faces
/// keep them ([`off_stored`]) is always recorded.
///
/// # Errors
///
/// [`CornerError::Apart`] where the shared rails do not cross within the pin's corner
/// tolerance; [`CornerError::Shape`] where the plane does not cut the round between the ends;
/// [`CornerError::Pcurve`] where the cut is not proved on both; [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
pub(super) fn mitre(
    n: &Nets<'_>,
    faces: [&BlendFace; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Mitre, Vec<Owed>>, CornerError> {
    let [[a0, a1], [b0, b1]] = n.rails;
    let (c, gap) = crossing(a0, b0, n.x, budget, stop)?;
    let within = reach.max(corner_tol(n.body, n.edges));
    if !(gap <= within) {
        return Err(CornerError::Apart { gap });
    }
    // the rib ends on the first round's rail, as the traced mitre's does: where the rails stand
    // apart, that round and the support beside the split touch there and nowhere near it
    let (ta, _) = rail_foot(a0, c, budget, stop)?;
    let c = a0.curve.point(ta);
    let plane = cutting_plane(n, c, budget, stop)?;
    let (cut, owed) = cut(n, faces, &plane, [n.x, c], reach, res, budget, stop)?;
    let (tx, dx) = curve_foot(&cut, n.x, budget, stop)?;
    let (tc, dc) = curve_foot(&cut, c, budget, stop)?;
    if !(dx <= within && dc <= within) {
        return Err(CornerError::Apart { gap: dx.max(dc) });
    }
    let over = shorter(&cut, tx, tc).ok_or(CornerError::Shape)?;
    // the pin proves the line within its corner tolerance: here within the approximation
    // tolerance, or as far as the rails stand apart where that is more
    let aim = PcurveAim::within(res.approx().mm().max(gap));
    let on = |s: &Surface, budget: &mut Budget| match fit_pcurve(
        &cut, s, over, aim, res, budget, stop,
    ) {
        Ok(fit) => Ok(fit.curve()),
        Err(PcurveFitError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(PcurveFitError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Pcurve(PcurveError::NoClosedForm {
            curve: CurveKind::of(&cut),
            surface: SurfaceKind::of(s),
        })),
    };
    let (on_a, on_b) = (on(n.s[0], budget)?, on(n.s[1], budget)?);
    let mut off = 0.0_f64;
    for (f, pc) in faces.into_iter().zip([&on_a, &on_b]) {
        off = off.max(off_stored(f, pc, &cut, over, res, budget, stop)?);
    }
    let mut foot = |rail, p| rail_foot(rail, p, budget, stop).map(|(t, _)| t);
    let ts = [
        [foot(a0, c)?, foot(a1, n.x)?],
        [foot(b0, c)?, foot(b1, n.x)?],
    ];
    Ok(Retried {
        value: Mitre {
            curve: cut,
            over,
            on: [on_a, on_b],
            ts,
            sampled: None,
            stands: Some(Length::from_mm(off)),
        },
        retried: owed,
    })
}

/// How far `curve` stands off round `f` as its face keeps it, at most, proved over all of `over`.
/// The rib is fitted on the nets carried on past the rounds ([`super::beyond`]), which no face
/// keeps, and a closed form may be of a curve only near it ([`scx_surface::Standing::Near`]), so
/// neither a fit's own bound nor an exact form's name is that distance.
///
/// # Errors
///
/// [`CornerError::Pcurve`] where no finite bound is proved; [`CornerError::NotNet`],
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
// perf: one certified gap for each of the rib's two uses, after its fit
pub(super) fn off_stored(
    f: &BlendFace,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, CornerError> {
    let stored = match &f.exact {
        Some(_) => f.surface.clone(),
        None => net_of(f)?.0,
    };
    if let Some(gap) = circle_row_gap(curve, pc, &stored, over, res) {
        return Ok(gap.mm());
    }
    // a net and its curve by the origin, where neither's rounding grows with their place
    let (stored, curve, moved) =
        beside(&stored, curve, over).unwrap_or_else(|| (stored, curve.clone(), 0.0));
    let upper = lift_upper(&stored, pc, &curve, over, res, budget, stop)?;
    let upper = (upper + moved) * (1.0 + f64::EPSILON);
    if upper.is_finite() {
        Ok(upper)
    } else {
        Err(CornerError::Pcurve(PcurveError::NoClosedForm {
            curve: CurveKind::of(&curve),
            surface: SurfaceKind::of(&stored),
        }))
    }
}

/// The plane through the shared rails' crossing `c` and the side point that holds the
/// support's normal at `c`.
fn cutting_plane(
    n: &Nets<'_>,
    c: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plane, CornerError> {
    let support: &Brep = n.body;
    let s = support
        .face(n.rails[0][0].face)
        .ok_or(CornerError::Faces)?
        .surface();
    let at = crate::foot::on_surface(s.invert(c, None, None, budget, stop))?
        .ok_or(CornerError::Shape)?
        .into_foot()
        .at;
    let up = s
        .normal(at, [Approach::Above; 2])
        .ok_or(CornerError::Shape)?;
    let across = up.cross(n.x - c);
    Frame::new(c, across, *up)
        .map(Plane::new)
        .ok_or(CornerError::Shape)
}

/// The cut of one of the two rounds by `plane` through `ends`, and what the intersector owes
/// for it: an analytic round's in closed form, else the first net's, certified.
#[allow(clippy::too_many_arguments)]
fn cut(
    n: &Nets<'_>,
    faces: [&BlendFace; 2],
    plane: &Plane,
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve, Vec<Owed>), CornerError> {
    let tol = res.approx();
    if let Some(round) = faces.into_iter().find_map(|f| f.exact.as_ref()) {
        return side_cut(round, plane, ends[0], tol.mm())
            .map(|c| (c, Vec::new()))
            .ok_or(CornerError::Shape);
    }
    let size = 4.0 * (ends[1] - ends[0]).length();
    let span = Extent1d::new(-size, size).ok_or(CornerError::Shape)?;
    let traced = scx_ssi::general::intersect(
        n.s[0],
        &n.d[0],
        &Surface::Plane(*plane),
        &scx_num::extent2d::Extent2d::from_intervals(span, span),
        [Accuracy::ZERO; 2],
        res,
        tol,
        budget,
        stop,
    )
    .map_err(|cause| match cause {
        scx_ssi::SsiError::Budget(x) => CornerError::Exhausted(x),
        scx_ssi::SsiError::Stopped => CornerError::Stopped,
        cause => CornerError::Trace(cause),
    })?;
    let owed = traced.debts().collect();
    for branch in traced.branches {
        let curve = Curve::Nurbs(branch.curve);
        let mut near = true;
        for p in ends {
            near &= curve_foot(&curve, p, budget, stop)?.1 <= reach;
        }
        if near {
            return Ok((curve, owed));
        }
    }
    Err(CornerError::Trace(scx_ssi::SsiError::Untraced { at: n.x }))
}

/// The arc of `curve` between `s` and `t`; the shorter of the two of a closed one.
fn shorter(curve: &Curve, s: f64, t: f64) -> Option<Extent1d> {
    let (from, to) = match curve.domain().period() {
        Some(p) => {
            let ahead = (t - s).rem_euclid(p);
            if ahead <= 0.5 * p {
                (s, s + ahead)
            } else {
                (t, t + (p - ahead))
            }
        }
        None => (s.min(t), s.max(t)),
    };
    Extent1d::new(from, to).filter(|o| o.length() > 0.0)
}
