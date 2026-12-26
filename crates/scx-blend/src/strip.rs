// Written for solidcorex. Apache-2.0.
//! Row `PF6353`: which edge of a strip with no width is a round's rail, and which edge at the
//! rail's end is the round's own section, told by what the insert made, not by what lies near.
//!
//! A strip given to a round ([`crate::insert`]'s `take_strip`) lets the round's section with the
//! face past the strip carry on the strip's own edge with that face as one smooth boundary. That
//! holds for three reasons and only with all of them: the round is tangent to the strip's face
//! along the rail (a ball of one radius touches it there, [`beside`]); the edge carried on is
//! that face's section with the face across, which crosses it there; and the curve that carries it on is the same round's section with the same face. A
//! cap's or a corner's edge, a rib, or a section of another blend gives none of them, so each
//! identity is kept from where it is made ([`StripRail`]) and an edge without one is left as it is.
//!
//! A chamfer's rail between two planes is told the same way (row `PF7133`), and takes a strip as
//! narrow. The bevel meets the strip's plane there at an angle, so it stands off the strip's far side
//! by up to the strip's width, and its own end sections are run on to the far edge in place of being
//! carried on by the strip's short edges.

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::Resolution;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Size, Support};
use scx_surface::{
    Aim, Bracket, GapError, NEAR, PcurveAim, PcurveError, PcurveFit, PcurveFitError, Short,
    Surface, curve_curve_gap, pcurve_edge_gap, pcurve_of, pcurve_of_projection, spline_pcurve,
};

use crate::far_edge::{Wedge, is_round};
use crate::insert::InsertError;

/// A rail its blend may take a strip beside ([`beside`]), with the blend's own end sections.
#[derive(Debug, Clone, Copy)]
pub(crate) struct StripRail {
    pub(crate) rail: EdgeId,
    /// The face the rail lies on.
    pub(crate) support: FaceId,
    /// The support's unit normal at the rail's start and its end.
    pub(crate) normals: [Vec3; 2],
    /// The blend's face.
    pub(crate) blend: FaceId,
    /// At the rail's start and its end, the blend's section that starts there and the end face
    /// it is the section with; `None` where the blend does not end on a face there.
    pub(crate) sections: [Option<(EdgeId, FaceId)>; 2],
    /// Whether the blend is tangent to the support along the rail: a round, not a chamfer.
    pub(crate) smooth: bool,
}

/// The rail a strip on `face` with edges `uses` lies beside: the one rail of that support
/// in its loop, a round's before a chamfer's. `None` for none, and for more than one, where which
/// blend takes the strip is not told.
pub(crate) fn rail_of(rails: &[StripRail], face: FaceId, uses: &[EdgeId]) -> Option<StripRail> {
    let one = |smooth: bool| {
        let mut own = rails
            .iter()
            .filter(|r| r.smooth == smooth && r.support == face && uses.contains(&r.rail));
        (own.next(), own.next())
    };
    match (one(true), one(false)) {
        ((Some(rail), None), _) | ((None, _), (Some(rail), None)) => Some(*rail),
        _ => None,
    }
}

/// A strip taken: its rail, the edges in the rail's place, each with the proved bound of its
/// lift on the blend ([`lift_on`]), and the rail's ends.
#[derive(Debug, Clone)]
pub(crate) struct Stripped {
    pub(crate) rail: StripRail,
    pub(crate) chain: Vec<(EdgeId, f64)>,
    pub(crate) ends: [VertexId; 2],
}

/// The upper end a gap search proved, `None` where it proved none: not known is not zero.
fn proved(gap: Result<Bracket, GapError>) -> Result<Option<Bracket>, InsertError> {
    let b = match gap {
        Ok(b) => b,
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => return Err(InsertError::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => return Err(InsertError::Stopped),
        Err(GapError::Undecided { reached, .. }) => reached,
        Err(_) => return Ok(None),
    };
    Ok(b.upper().is_finite().then_some(b))
}

/// Whether the edge `of` is not told from the curve of `from` at the zone: its one-sided distance is
/// proved no more than `zone`. One proved past it, or left straddling it, is a face's edge: the
/// search's width is no part of the zone.
pub(crate) fn unresolved(
    (of, over): (&Curve, Extent1d),
    (from, along): (&Curve, Extent1d),
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let zone = zone.mm();
    let gap = curve_curve_gap(of, &over, from, &along, Aim::near(zone), budget, stop);
    Ok(proved(gap)?.is_some_and(|b| b.upper() <= zone))
}

/// A rail's end an edge may end on, and the run over which the ask puts the rail within the zone of
/// the edge beside it ([`crate::asked_rail::stands`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct RailEnd<'a> {
    pub(crate) rail: &'a Curve,
    /// The rail's parameter at its end.
    pub(crate) at: f64,
    /// The run on the rail and on the edge beside it.
    pub(crate) run: [Extent1d; 2],
}

/// [`unresolved`] of an edge `of` that ends, at the end `last` of `over`, on the rail's end `to`,
/// a rail the ask puts within the zone of the straight edge `from`: whether it is proved within
/// `zone` of `from` as far as that rail, and what of it runs on past the rail is no more than a
/// tail within the approximation allowance. That is not the whole edge proved within the zone.
///
/// The rail's distance from `from` may be the zone to the last bit, which no search of the
/// stored curve tells: the edge's own end is a crossing solved for, and may stand past the
/// rail's line by that solve. So a last piece is read apart, only where the edge is proved to end
/// where the rail does, whatever vertex the two share: the rail's end is on the run the ask decided,
/// its foot on `from` is on that run too, and the two curves' ends are enclosed no more than half
/// [`NEAR`] of the zone apart across `from`, which is what the rail's own points are held to, and no
/// more than the approximation tolerance in all, which the rail's end is placed to. `None` elsewhere,
/// and where the end is well inside the zone: the edge is then for one search of it whole.
///
/// The edge is searched up to where it is [`NEAR`] of the zone inside it; from there its distance
/// from `from`'s line is proved to grow all the way. What of it is farther than the zone is then one
/// piece at its end, the tail, bounded by itself to the same two lengths. It stays part of the edge,
/// whose lift on the blend is proved and recorded over all of it ([`lift_on`]). Nothing is taken
/// off a measured width. An edge whose distance does not grow to its end is not read so.
pub(crate) fn unresolved_to_rail(
    (of, over): (&Curve, Extent1d),
    last: bool,
    to: RailEnd<'_>,
    (from, along): (&Curve, Extent1d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, InsertError> {
    let zone = res.zone().mm();
    let share = NEAR * zone;
    let within = |over: Extent1d, budget: &mut Budget| {
        unresolved((of, over), (from, along), res.zone(), budget, stop)
    };
    let (t0, t1, way) = if last {
        (over.min(), over.max(), 1.0)
    } else {
        (over.max(), over.min(), -1.0)
    };
    budget.charge(1).map_err(InsertError::Exhausted)?;
    // the line `from` lies on, to `off`: two of its points and its length
    let [a, b] = [along.min(), along.max()].map(|t| from.point_over(Ivl::from(t)));
    let far = [a, b].iter().fold(0.0_f64, |m, p| {
        m.max(p.x.mag()).max(p.y.mag()).max(p.z.mag())
    });
    let off = scx_num::tol::rounding_of_copies(far).mm();
    if from.line_within(along, off).is_none() {
        return Ok(None);
    }
    let length = |v: Vec3<Ivl>| (v.x.square() + v.y.square() + v.z.square()).sqrt();
    let chord = b - a;
    let long = length(chord);
    if long.lo <= 0.0 {
        return Ok(Some(false));
    }
    let unit = chord / long;
    let end = of.point_over(Ivl::from(t1)) - a;
    let (across, foot) = (end.cross(unit), end.dot(unit));
    let stood = length(across);
    // the edge ends where the rail does, on the run the ask decided
    let [on_rail, on_from] = to.run;
    let rail_end = to.rail.point_over(Ivl::from(to.at)) - a;
    let apart = end - rail_end;
    let near = res.approx().mm();
    let feet =
        [on_from.min(), on_from.max()].map(|t| (from.point_over(Ivl::from(t)) - a).dot(unit));
    let [f, g] = feet;
    let at = rail_end.dot(unit);
    let owned = on_rail.min() <= to.at
        && to.at <= on_rail.max()
        && at.lo >= f.hi.min(g.hi) - near
        && at.hi <= f.lo.max(g.lo) + near
        && length(apart.cross(unit)).hi <= 0.5 * share
        && length(apart).hi <= near;
    if !owned {
        return Ok(None);
    }
    // well inside the zone at its end, or not rising to it: nothing the search cannot read
    let side = if last {
        Approach::Below
    } else {
        Approach::Above
    };
    let [d] = of.jet_over::<Ivl, 1>(Ivl::from(t1), side).d;
    let rise = Ivl::from(way) * across.dot(d.cross(unit)) / stood;
    if stood.hi <= zone - 2.0 * share || stood.lo <= 0.0 || rise.lo <= 0.0 {
        return Ok(None);
    }
    // back to where it is `share` or more inside the zone, or to its start
    let back = t1 - way * (stood.hi - zone + 3.0 * share).max(share) / rise.lo;
    let cut = if (back - t0) * way > 0.0 { back } else { t0 };
    let (Some(piece), rest) = (
        Extent1d::new(cut.min(t1), cut.max(t1)),
        Extent1d::new(cut.min(t0), cut.max(t0)).filter(|r| r.length() > 0.0),
    ) else {
        return Ok(Some(false));
    };
    if let Some(rest) = rest
        && !within(rest, budget)?
    {
        return Ok(Some(false));
    }
    // over the last piece, about its end: a box of it would be wider than the strip where it
    // stands turned to the axes
    let [d] = of.enclose_jet_over(piece.min(), piece.max()).d;
    let step = Ivl::new(piece.min(), piece.max()) - Ivl::from(t1);
    let turned = d.cross(unit);
    let across = across + turned * step;
    let (stood_all, foot) = (length(across), foot + d.dot(unit) * step);
    if stood_all.lo <= 0.0 || foot.lo < 0.0 || foot.hi > long.lo {
        return Ok(Some(false));
    }
    let rise = Ivl::from(way) * across.dot(turned) / stood_all;
    if rise.lo <= 0.0 {
        return Ok(Some(false));
    }
    let past = (Ivl::from(stood.hi) + Ivl::from(off) - Ivl::from(zone))
        .hi
        .max(0.0);
    let tail = (Ivl::from(past) / Ivl::from(rise.lo) * length(d)).hi;
    Ok(Some(past <= 0.5 * share && tail <= near))
}

/// The proved upper bound of how far `pc`'s lift on `surface` stands from `curve` at its own
/// parameter, over all of `over`; `None` where none is proved.
pub(crate) fn lift_gap(
    surface: &Surface,
    pc: &Curve2,
    (curve, over): (&Curve, Extent1d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let aim = Aim::Width(NEAR * res.approx().mm());
    let gap = pcurve_edge_gap(surface, pc, curve, &over, aim, budget, stop);
    Ok(proved(gap)?.map(|b| b.upper()))
}

/// The points [`lift_gap_capped`] reads at most. A line beside a plane or a cylinder takes a few.
const LIFT_POINTS: u64 = 1 << 12;

/// [`lift_gap`] to at most [`LIFT_POINTS`] points, then the bound reached by then, which is proved
/// too, only wider. A pcurve moved by many periods is read at parameters whose own rounding is wider
/// than the width asked: no cut meets it, and the search would spend all of `budget`.
pub(crate) fn lift_gap_capped(
    surface: &Surface,
    pc: &Curve2,
    (curve, over): (&Curve, Extent1d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let share = budget.remaining().min(LIFT_POINTS);
    let mut own = Budget::new(share);
    let aim = Aim::Width(NEAR * res.approx().mm());
    let gap = pcurve_edge_gap(surface, pc, curve, &over, aim, &mut own, stop);
    budget.charge(own.used().min(share))?;
    if let Err(GapError::Undecided {
        reached,
        why: Short::Exhausted(_),
    }) = &gap
        && share == LIFT_POINTS
    {
        return Ok(Some(reached.upper()).filter(|b| b.is_finite()));
    }
    Ok(proved(gap)?.map(|b| b.upper()))
}

/// How far an edge may stand off a blend whose rail the ask puts the zone itself from it: the zone,
/// the rail's own fit ([`NEAR`] of the zone) and the width a gap is read to (the same share). The
/// ask, not this, decides whether the two are within the zone.
pub(crate) fn zone_as_built(zone: f64) -> f64 {
    zone * (1.0 + 2.0 * NEAR)
}

/// The pcurve a blend's face `surface` stores for the edge `curve` over `over` of a strip it
/// takes, and the proved bound of its lift from the edge; `None` where no lift is proved within
/// `allowed` (the zone, or [`zone_as_built`] where the ask decided the strip), and the strip is not
/// taken. A round is tangent to the strip and has the edge's own
/// pcurve; a chamfer has its projection. Where neither has a closed form the pcurve is fitted,
/// `off` (the edge's distance from the surface) past the approximation tolerance and never past
/// `allowed`.
///
/// The bound is of the lift stored and not of the distance to the surface: a circle's closed form
/// on a leaning plane keeps its radius, and lifts to `r (1 - cos)` from the edge beside a plane
/// 1e-8 away.
pub(crate) fn lift_on(
    (curve, over): (&Curve, Extent1d),
    surface: &Surface,
    smooth: bool,
    (res, allowed): (Resolution, f64),
    off: impl FnOnce(&mut Budget) -> Result<f64, InsertError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Curve2, f64)>, InsertError> {
    #[cfg(test)]
    if tests::refused(stop) {
        return Ok(None);
    }
    let form = if smooth {
        pcurve_of(curve, surface, over, res)
    } else {
        pcurve_of_projection(curve, surface, over, res, res.zone())
    };
    let (pc, lift) = match form {
        Ok(pc) => {
            let lift = lift_gap(surface, &pc, (curve, over), res, budget, stop)?;
            (pc, lift)
        }
        // no closed form, or one it is not near enough: a side slanting off a cylinder's ruling
        // by less than its form is told apart by
        Err(PcurveError::NoClosedForm { .. } | PcurveError::Inexact { .. }) => {
            let aim = PcurveAim::within((res.approx().mm() + off(budget)?).min(allowed));
            match spline_pcurve(curve, surface, over, aim, res, budget, stop) {
                Ok(fit) => {
                    let bound = fit.bound;
                    (PcurveFit::Fitted(fit).curve(), Some(bound))
                }
                Err(PcurveFitError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(PcurveFitError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Ok(None),
            }
        }
        Err(_) => return Ok(None),
    };
    Ok(lift.filter(|l| *l <= allowed).map(|l| (pc, l)))
}

/// The unit normals of `blend`'s support `j` at the start and the end of `over`, the run its rail
/// is laid on, where the blend may take a strip beside that rail; `None` where it may not.
///
/// Between two planes: a line on its plane ([`Wedge::at`]), of a round or a chamfer. Where a support
/// is a net: a ball of one radius along a line. What the net is, is not asked (row `PF6877`): a
/// ball that touches a surface is tangent to it whatever the surface is, so it is enough that at
/// both ends one ball of the radius touches both supports at their feet, on the face's side of the
/// rail ([`one_side`]). How wide the strip is and
/// how far its edges stand off the blend are proved apart from this ([`unresolved`], [`lift_on`]).
pub(crate) fn beside(blend: &Blend, j: usize, over: Extent1d) -> Option<[Vec3; 2]> {
    let supports = blend.supports();
    if let Surface::Plane(p) = supports.get(j)?.surface()
        && let Some(_) = Wedge::at(blend, j, over.mid())
    {
        return Some([p.frame().z().into(); 2]);
    }
    let stored = |s: &Support| {
        matches!(s.surface(), Surface::Plane(_) | Surface::Nurbs(_)) && s.lead().is_none()
    };
    let net = |s: &Support| matches!(s.surface(), Surface::Nurbs(_));
    let (Size::Constant(r), Some(Curve::Line(_))) = (blend.size(), blend.spine().single()) else {
        return None;
    };
    if !is_round(blend) || !supports.iter().all(stored) || !supports.iter().any(net) {
        return None;
    }
    let [first, second] = supports;
    let mut normals = [Vec3::Z; 2];
    for (slot, last) in normals.iter_mut().zip([false, true]) {
        let t = if last { over.max() } else { over.min() };
        let foot = |s: &Support| s.surface().point(s.rail().point(t));
        let feet = [foot(first), foot(second)];
        let edge = blend.spine().point(t);
        let way = blend.spine().jet::<1>(t, Approach::Above).d[0];
        let touch = |s: &Support, [p, q]: [Point3; 2]| {
            // off the blend is from the edge to the foot, and the ball is across from it on the
            // other foot's side: which side of the rail the face is on in uv follows from the two and
            // the side of the surface the ball is on, no partial of the surface read
            let turn = way.dot((p - edge).cross(q - p)) * s.side().sign();
            one_side(s, (t, last), turn, r.mm())
        };
        let [p, q] = feet;
        let (own, across) = (touch(first, [p, q])?, touch(second, [q, p])?);
        // as near as [`Wedge::at`] asks the setback: the feet are read off fitted rails
        let (_, c) = *own.first()?;
        let one_ball = own
            .iter()
            .chain(&across)
            .all(|(_, x)| (*x - c).length() <= 1e-6 * r.mm());
        if !one_ball {
            return None;
        }
        *slot = if j == 0 {
            own.first()?.0
        } else {
            across.first()?.0
        };
    }
    Some(normals)
}

/// The unit normal of `s` at its rail's end `t` (the `last` or the first), and the centre of the
/// ball of radius `r` that touches it there, on every piece of the surface between the rail and the way
/// square to it on the face's side: the limits at the end from beside the rail. The rest of the face's
/// corner is not read here, a side that leaves the end at more than a right angle to the rail having the face
/// on pieces this does not name. The face is on the left of the rail in uv for `turn` above zero, else on its right.
/// Where the surface is not smooth across a knot line through the point, only the pieces the face is on
/// count: those between the way the rail runs in from its end and the way square to it on the
/// face's side. Which way either parameter counts is not asked. `None` where one of them has no normal, or
/// the side is not told.
fn one_side(s: &Support, (t, last): (f64, bool), turn: f64, r: f64) -> Option<Vec<(Vec3, Point3)>> {
    use Approach::{Above, Below};
    let uv = s.rail().point(t);
    let at = s.surface().point(uv);
    let sides = [
        [Above, Above],
        [Above, Below],
        [Below, Above],
        [Below, Below],
    ];
    // both parameters as lengths, so neither one's scale counts
    let long = sides.into_iter().find_map(|side| {
        let j = s.surface().jet::<1>(uv, side);
        let long = [j.get(1, 0)?.length(), j.get(0, 1)?.length()];
        long.iter()
            .all(|l| l.is_finite() && *l > 0.0)
            .then_some(long)
    })?;
    let [d] = s.rail().jet::<1>(t, if last { Below } else { Above }).d;
    let d = [d.x * long[0], d.y * long[1]];
    let left = match turn.partial_cmp(&0.0)? {
        core::cmp::Ordering::Greater => 1.0,
        core::cmp::Ordering::Less => -1.0,
        core::cmp::Ordering::Equal => return None,
    };
    let into = if last { d.map(|x| -x) } else { d };
    let off = [-left * d[1], left * d[0]];
    let mut out = Vec::new();
    for side in sides {
        let [u, v] = side.map(|a| if a == Above { 1.0 } else { -1.0 });
        if share_inside([into, off], [[u, 0.0], [0.0, v]])? {
            let n: Vec3 = s.surface().normal(uv, side)?.into();
            out.push((n, at + n * (s.side().sign() * r)));
        }
    }
    Some(out)
}

/// Whether the angle between the directions `a` and the angle between `b`, each less than two right
/// angles, share more than a side. `None` where a pair spans none.
fn share_inside(a: [[f64; 2]; 2], b: [[f64; 2]; 2]) -> Option<bool> {
    // sines nearer than this are a rounding of a rail that runs along a knot line
    const ALONG: f64 = 1e-9;
    let cross = |[x, y]: [f64; 2], [z, w]: [f64; 2]| x * w - y * z;
    let unit = |[x, y]: [f64; 2]| {
        let l = (x * x + y * y).sqrt();
        (l > 0.0 && l.is_finite()).then(|| [x / l, y / l])
    };
    let units = |[p, q]: [[f64; 2]; 2]| Some([unit(p)?, unit(q)?]);
    let (a, b) = (units(a)?, units(b)?);
    let turn = |[p, q]: [[f64; 2]; 2]| {
        let c = cross(p, q);
        (c.abs() > ALONG).then(|| c.signum())
    };
    let (ta, tb) = (turn(a)?, turn(b)?);
    let holds = |[p, q]: [[f64; 2]; 2], turn: f64, x: [f64; 2]| {
        cross(p, x) * turn > ALONG && cross(x, q) * turn > ALONG
    };
    let mid = |[[x, y], [z, w]]: [[f64; 2]; 2]| unit([x + z, y + w]);
    let any = |of: [[f64; 2]; 2], turn: f64, by: [[f64; 2]; 2]| {
        Some(by.into_iter().chain([mid(by)?]).any(|x| holds(of, turn, x)))
    };
    Some(any(a, ta, b)? || any(b, tb, a)?)
}

/// Whether the edge leaving the rail's end along the unit `along` is, there, the section of the
/// strip's face (unit normal `strip` there) with the face across (unit normal `across`): the two cross,
/// and it runs along both. The round's section with that face then has its direction.
pub(crate) fn carried_on(strip: Vec3, across: Vec3, along: Vec3) -> bool {
    // planes nearer parallel than this bound no wedge either ([`crate::far_edge`]); the edge's
    // direction is read off its curve, good to the fit's direction (some 1e-7)
    strip.cross(across).length() > 1e-3
        && along.dot(strip).abs() <= 1e-6
        && along.dot(across).abs() <= 1e-6
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use core::f64::consts::PI;
    use scx_brep::Document;
    use scx_curve::{Circle, Line};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_surface::{Plane, curve_surface_gap};
    use scx_testkit::bodies::made;

    /// A strip is given over at its round's own rail wherever that stands in the loop; one whose
    /// new edges are a rib, a cap's edge or another support's rail is not, nor one with two rails.
    #[test]
    fn a_strip_is_told_by_its_own_rail_in_any_order_and_by_no_other_edge() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let sides = [10.0; 3].map(Length::from_mm);
        let b = made::block(&frame, sides, &Document::default())
            .unwrap()
            .body;
        let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let e: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
        let rail = |rail, support| StripRail {
            rail,
            support,
            normals: [Vec3::new(1.0, 0.0, 0.0); 2],
            blend: faces[5],
            sections: [None, Some((e[4], faces[3]))],
            smooth: true,
        };
        let rails = [rail(e[0], faces[0]), rail(e[1], faces[1])];
        let of = |face, uses: &[EdgeId]| rail_of(&rails, face, uses).map(|r| r.rail);
        for uses in [[e[0], e[2], e[3]], [e[2], e[0], e[3]], [e[3], e[2], e[0]]] {
            assert_eq!(of(faces[0], &uses), Some(e[0]));
        }
        // the section of the round itself, a cap's edges, and the other support's rail
        assert_eq!(of(faces[0], &[e[4], e[2], e[3]]), None);
        assert_eq!(of(faces[0], &[e[1], e[2], e[3]]), None);
        // the rail in a loop of a face it is not the support of
        assert_eq!(of(faces[2], &[e[0], e[2], e[3]]), None);
        // two rounds beside one strip
        let both = [rail(e[0], faces[0]), rail(e[2], faces[0])];
        assert!(rail_of(&both, faces[0], &[e[0], e[2], e[3]]).is_none());
        // a chamfer's rail alone, and beside a round's
        let bevel = StripRail {
            smooth: false,
            ..rail(e[2], faces[0])
        };
        let by = |rails: &[StripRail]| rail_of(rails, faces[0], &[e[0], e[2]]).map(|r| r.rail);
        assert_eq!(by(&[bevel]), Some(e[2]));
        assert_eq!(by(&[bevel, rail(e[0], faces[0])]), Some(e[0]));
    }

    /// A ball of 1 between a floor `z` = 0 written as a net and the wall `y` = 0, along `x` 0 to 10:
    /// its rail on the floor is `y` = 1. The net has knot lines through both of the rail's ends and
    /// along it, and turns down past each where `bent` says: before `x` = 0, past `x` = 10, and on
    /// the ball's side of the rail or on the face's. Only the last is the face's own, whichever way
    /// each parameter counts.
    #[test]
    fn an_end_s_normal_is_read_on_the_face_s_side_of_the_rail_whichever_way_uv_counts() {
        use scx_curve::Line2;
        use scx_num::vector2d::{Point2, Vec2};
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        use scx_surface::blend::{Section, Side};

        let r = Length::from_mm(1.0);
        let over = Extent1d::new(0.0, 10.0).unwrap();
        let blend = |[fu, fv]: [f64; 2], bent: [f64; 4]| {
            // x and y of the net's rows and columns, each knot at its place, counted by the signs
            let mut xs = [-5.0, 0.0, 10.0, 15.0].map(|x| (x * fu, x));
            let mut ys = [0.0, 1.0, 6.0].map(|y| (y * fv, y));
            xs.sort_by(|a, b| a.0.total_cmp(&b.0));
            ys.sort_by(|a, b| a.0.total_cmp(&b.0));
            let knots = |at: &[f64]| {
                let mut k = vec![at[0]];
                k.extend(at);
                k.push(at[at.len() - 1]);
                KnotVector::new(1, k).unwrap()
            };
            let (ku, kv) = (knots(&xs.map(|x| x.0)), knots(&ys.map(|y| y.0)));
            let z = |x: f64, y: f64| {
                let past = [x < 0.0, x > 10.0, y < 1.0, y > 1.0];
                let down = past.iter().zip(bent).filter(|(p, _)| **p);
                -down.map(|(_, b)| b).sum::<f64>()
            };
            let points = xs
                .iter()
                .flat_map(|&(_, x)| ys.map(|(_, y)| [x, y, z(x, y)]))
                .collect();
            let net = NurbsSurface::new(ku, kv, Net::new(4, 3, points).unwrap(), None).unwrap();
            let floor = Surface::Nurbs(std::sync::Arc::new(net));
            let wall = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
            let wall = Surface::Plane(Plane::new(wall));
            let on_wall = |x: f64| {
                let p = Point3::new(x, 0.0, 1.0);
                let Surface::Plane(w) = &wall else {
                    unreachable!("a plane")
                };
                let d = p - w.frame().origin();
                Point2::new(d.dot(w.frame().x().into()), d.dot(w.frame().y().into()))
            };
            let rails = [
                Line2::new(Point2::new(0.0, fv), Vec2::new(fu, 0.0)).unwrap(),
                Line2::new(on_wall(0.0), on_wall(1.0) - on_wall(0.0)).unwrap(),
            ];
            // the ball above the floor, whose normal turns over with either parameter
            let up = if fu * fv > 0.0 {
                Side::Front
            } else {
                Side::Back
            };
            let [a, b] = rails.map(Curve2::Line);
            let supports = [
                Support::new(std::sync::Arc::new(floor), up, a),
                Support::new(std::sync::Arc::new(wall.clone()), Side::Front, b),
            ];
            let spine = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap();
            let spine = Curve::Line(spine);
            Blend::new(supports, spine, Size::Constant(r), Section::Circle).unwrap()
        };
        for ways in [[1.0, 1.0], [-1.0, 1.0], [1.0, -1.0], [-1.0, -1.0]] {
            for bent in [[0.0; 4], [1.0, 1.0, 1.0, 0.0]] {
                let normals = beside(&blend(ways, bent), 0, over);
                let normals = normals.unwrap_or_else(|| panic!("{ways:?} {bent:?}"));
                for n in normals {
                    assert!((n.z.abs() - 1.0).abs() < 1e-12, "{ways:?} {bent:?}: {n:?}");
                }
            }
            let own = beside(&blend(ways, [0.0, 0.0, 0.0, 1.0]), 0, over);
            assert!(own.is_none(), "{ways:?}: {own:?}");
        }
    }

    /// The far edge of a strip beside a bevel that leans by `lean` from the plane z = 0 about the
    /// x axis: the arc `(cos t, -1 + 9e-6 + sin t, 0)` about its top.
    fn arc_beside(lean: f64) -> (Curve, Extent1d, Surface) {
        let up = Frame::new(Point3::new(0.0, -1.0 + 9e-6, 0.0), Vec3::Z, Vec3::X).unwrap();
        let arc = Circle::new(up, Length::from_mm(1.0), Sense::Forward).unwrap();
        let (s, c) = (fmath::sin(lean), fmath::cos(lean));
        let bevel = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -s, c), Vec3::X).unwrap();
        let mid = core::f64::consts::FRAC_PI_2;
        let over = Extent1d::new(mid - 1e-3, mid + 1e-3).unwrap();
        (Curve::Circle(arc), over, Surface::Plane(Plane::new(bevel)))
    }

    /// The lift recorded is the stored circle's, 4.500078e-6 off the arc, where the arc itself is
    /// within 2.7e-8 of the bevel's plane. Both by hand: the circle in the plane has its top at
    /// `1 + (9e-6 - 1) cos` against the projection's `9e-6 cos`, so it stands `1 - cos` along the
    /// plane and `9e-6 sin` across it.
    #[test]
    fn a_chamfers_record_is_the_stored_lift_and_not_the_distance_to_its_plane() {
        let lean = 0.003;
        let (arc, over, bevel) = arc_beside(lean);
        let res = Resolution::default();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let near = curve_surface_gap(&arc, &over, &bevel, Aim::Width(1e-9), &mut budget, &stop);
        let near = near.unwrap().upper();
        assert!((near - 2.7e-8).abs() < 1.1e-9, "{near:e}");
        let none = |_: &mut Budget| -> Result<f64, InsertError> { unreachable!("a closed form") };
        let made = lift_on(
            (&arc, over),
            &bevel,
            false,
            (res, res.zone().mm()),
            none,
            &mut budget,
            &stop,
        );
        let (pc, lift) = made.unwrap().unwrap();
        assert!(matches!(pc, Curve2::Circle(_)));
        let along = 1.0 - fmath::cos(lean);
        let truth = fmath::hypot(along, 9e-6 * fmath::sin(lean));
        assert!((truth - 4.500_078e-6).abs() < 1e-12, "{truth:e}");
        // no less than the truth, and no more past it than the search's width
        let width = NEAR * res.approx().mm();
        assert!(lift >= truth && lift <= truth + width, "{lift:e}");
    }

    /// A strip 1.5e-5 wide is a face although a bevel at 30 degrees stands off its far edge by
    /// 7.5e-6 only, within the zone. So is one past the zone by a rounding of a far crossing
    /// (5e-12), which no search tells from the zone: not proved within it is not within it. The
    /// same width reads the same with the far edge split, though each piece is then its own
    /// search. One 9e-6 wide is not told from its rail.
    #[test]
    fn a_strip_wider_than_the_zone_is_kept_however_near_the_bevel_is() {
        let res = Resolution::default();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let line = |y: f64| Curve::Line(Line::new(Point3::new(0.0, y, 0.0), Vec3::X).unwrap());
        let span = |a, b| Extent1d::new(a, b).unwrap();
        let over = span(0.0, 10.0);
        let (s, c) = (fmath::sin(PI / 6.0), fmath::cos(PI / 6.0));
        let bevel = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -s, c), Vec3::X).unwrap();
        let bevel = Surface::Plane(Plane::new(bevel));
        for (w, gone) in [
            (9e-6, true),
            (1e-5 + 5e-12, false),
            (1.0005e-5, false),
            (1.01e-5, false),
            (1.5e-5, false),
        ] {
            let (rail, far) = (line(0.0), line(w));
            for piece in [over, span(0.0, 3.7), span(3.7, 3.8), span(3.8, 10.0)] {
                let zone = res.zone();
                let told = unresolved((&far, piece), (&rail, over), zone, &mut budget, &stop);
                assert_eq!(told.unwrap(), gone, "{w:e} over {piece:?}");
            }
            let none = |_: &mut Budget| -> Result<f64, InsertError> { unreachable!("a line") };
            let made = lift_on(
                (&far, over),
                &bevel,
                false,
                (res, res.zone().mm()),
                none,
                &mut budget,
                &stop,
            );
            let (_, lift) = made.unwrap().unwrap();
            assert!((lift - w * s).abs() <= NEAR * res.approx().mm(), "{lift:e}");
        }
    }

    /// The calls whose lifts are refused, each known by its own [`Stop`], and how many of them
    /// were asked so far.
    static REFUSED: std::sync::Mutex<Vec<(usize, usize)>> = std::sync::Mutex::new(Vec::new());

    /// Whether the lift asked for by the call `stop` is of is refused ([`REFUSED`]).
    pub(super) fn refused(stop: &Stop) -> bool {
        let key = std::ptr::from_ref(stop) as usize;
        let mut calls = REFUSED.lock().unwrap();
        let call = calls.iter_mut().find(|c| c.0 == key);
        call.is_some_and(|c| {
            c.1 += 1;
            true
        })
    }

    /// A strip narrow enough whose lift is not proved is refused by name before anything is cut, on both
    /// ways a face is left whole for the round or chamfer: what is left of it once its short side has
    /// gone (the level top of a column whose side runs down onto a round of 9, `runon_inclusive`:
    /// that side is as long as the strip is wide), and all of it (a wedge's end at a slope of 2,
    /// `rail_rests_on_edge`: its short sides are past a collapse). The rail and the far edge are
    /// one at the zone, so cut as a face's there its edges close no loop.
    #[test]
    fn a_strip_with_no_proved_lift_is_refused_before_anything_is_cut() {
        use crate::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::Brep;
        use scx_num::cert::Proofs;
        use scx_surface::blend::Section;

        let doc = Document::default();
        let mm = Length::from_mm;
        let block = |at: [f64; 3], size: [f64; 3]| {
            let at = Point3::new(at[0], at[1], at[2]);
            let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            made::block(&frame, size.map(mm), &doc).unwrap().body
        };
        let edge = |b: &Brep, at: Point3| {
            let on = |e: &scx_brep::Edge<'_>| {
                let [p, q] = [e.start().point(), e.end().point()];
                ((p - at).length() + (q - at).length() - (p - q).length()).abs() < 1e-9
            };
            b.edges().find(on).unwrap().id()
        };
        // the blend, its lifts refused where `refuse` says, and how many it asked for then
        let blended_or = |b: &Brep, e: EdgeId, size: Size, section, refuse: bool| {
            let ask = BlendAsk {
                edges: vec![e],
                size,
                section,
            };
            let settings = scx_brep::op::Settings::new().with_proofs(Proofs::Sample);
            let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
            let trace = scx_brep::op::NoTrace;
            let mut cx = scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
            let key = std::ptr::from_ref(&stop) as usize;
            if refuse {
                REFUSED.lock().unwrap().push((key, 0));
            }
            let made = blend_with(b, &[ask], &BlendOptions::default(), &mut cx);
            let mut calls = REFUSED.lock().unwrap();
            let asked = calls.iter().find(|c| c.0 == key).map_or(0, |c| c.1);
            calls.retain(|c| c.0 != key);
            (made.map(|m| m.done.body), asked)
        };
        let blended = |b: &Brep, e, size, section| blended_or(b, e, size, section, false).0;
        let cube = block([0.0; 3], [20.0; 3]);
        let front = edge(&cube, Point3::new(10.0, 0.0, 20.0));
        let cube = blended(&cube, front, Size::Radius(mm(9.0)), Section::Circle).unwrap();
        // the outline in y and z, over x from 0
        let prism = |outline: [[f64; 2]; 4], long: f64| {
            let outline = outline.map(|[y, z]| scx_num::vector2d::Point2::new(y, z));
            let sides = (0..4)
                .map(|k| made::Segment::line(outline[k], outline[(k + 1) % 4]))
                .collect();
            let region = made::Region::new(sides, vec![], doc.resolution()).unwrap();
            let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
            let span = made::Span::new(mm(0.0), mm(long));
            made::extrude(&region, &frame, span, &doc).unwrap().body
        };
        let column = {
            let column = prism([[0.0, 10.0], [10.0, 10.0], [10.0, 30.0], [0.0, 30.0]], 10.0);
            let settings = scx_brep::op::Settings::new();
            let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
            let trace = scx_brep::op::NoTrace;
            let mut cx = scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
            let made = boolean(&cube, &column, BooleanOp::Union, &mut cx).unwrap();
            made.body
        };
        let wedge = prism([[0.0, 0.0], [10.0, 20.0], [10.0, 40.0], [0.0, 60.0]], 100.0);
        let d = 10.0 - 9e-6;
        let mut wrong = Vec::new();
        for (part, at, name) in [
            (&column, Point3::new(10.0, 10.0, 25.0), "column"),
            (&wedge, Point3::new(100.0, 10.0, 30.0), "wedge"),
        ] {
            let e = edge(part, at);
            // the face the strip is left of: beside the edge, square to x
            let side = part.edge(e).unwrap().fins().map(|f| f.face).find(|f| {
                let Surface::Plane(p) = part.face(*f).unwrap().surface() else {
                    unreachable!("a plane")
                };
                p.frame().z().x.abs() > 0.5
            });
            let sizes = [
                (Size::Radius(mm(d)), Section::Circle),
                (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
            ];
            for (size, section) in sizes {
                let case = format!("{name} {section:?}");
                if let Err(x) = blended(part, e, size.clone(), section) {
                    wrong.push(format!("{case}, lifts proved: {x:?}"));
                }
                let (made, asked) = blended_or(part, e, size, section, true);
                match made {
                    Err(InsertError::StripLift { face, .. })
                        if Some(face) == side && asked == 1 => {}
                    other => wrong.push(format!(
                        "{case}, asked {asked}: {:?}",
                        other.map(|b| b.faces().count())
                    )),
                }
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    /// The arc a column's side ends on, a circle of 9 tangent to the far edge, up to a rail exactly
    /// the zone less 3.8e-16 inside: no search tells that from the zone. As drawn, moved to 4107
    /// where its end is 3.3e-9 long of the rail and 5e-12 across, and turned about no axis of the
    /// part, it is read as far as the rail. It is not where its end stands farther past the zone than a
    /// rail's own points may off the ask, nor where it bulges past it on the way.
    ///
    /// Nor is it read so to a rail that does not end there, or not on the run the ask decided,
    /// though a vertex as wide as the zone holds both ends: with the arc's end 3e-9 past the zone,
    /// the rail's end moved along by 0.8 of the zone, or across by a thousandth of it; the run
    /// short of the rail's end; the far edge's part of the run elsewhere.
    #[test]
    fn an_arc_is_read_as_far_as_the_rail_it_ends_on() {
        let res = Resolution::default();
        let zone = res.zone().mm();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let v = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
        let turned = {
            let n = v(1.0, 2.0, 3.0);
            let n = n / n.length();
            let x = n.cross(v(0.0, 0.0, 1.0));
            (n, x / x.length())
        };
        for (at, normal, x) in [
            (0.0, Vec3::Z, Vec3::X),
            (4107.0, Vec3::Z, Vec3::X),
            (12.0, turned.0, turned.1),
        ] {
            let y = normal.cross(x);
            // the far edge along x, the arc's centre 9 off it along y and its foot at the start
            let foot = Point3::ORIGIN + y * at;
            let far = Curve::Line(Line::new(foot, x).unwrap());
            let along = Extent1d::new(-1.0, 1.0).unwrap();
            let down = Frame::new(foot + y * 9.0, normal, -y).unwrap();
            let arc = Circle::new(down, Length::from_mm(9.0), Sense::Forward).unwrap();
            // the angle at which it is `w` in from the far edge
            let angle = |w: f64| 2.0 * fmath::asin((w / 18.0).sqrt());
            let end = angle(zone - 3.8e-16);
            let ends_at = 9.0 * fmath::sin(end);
            // the rail `in_by` in from the far edge, its end `ends` along, the run from there or
            // from `runs` on it and from `beside` on the far edge
            let mut read = |[from, to]: [f64; 2], last: bool, rail: [f64; 4]| {
                let [in_by, ends, runs, beside] = rail;
                let line = Curve::Line(Line::new(foot + y * in_by, x).unwrap());
                let on = |from: f64| Extent1d::new(from, 1.0).unwrap();
                let to_rail = RailEnd {
                    rail: &line,
                    at: ends,
                    run: [on(runs), on(beside)],
                };
                let over = Extent1d::new(from, to).unwrap();
                let arc = (&Curve::Circle(arc), over);
                let far = (&far, along);
                let told = unresolved_to_rail(arc, last, to_rail, far, res, &mut budget, &stop);
                told.unwrap().unwrap_or_else(|| {
                    unresolved(arc, far, res.zone(), &mut budget, &stop).unwrap()
                })
            };
            let w = zone - 3.8e-16;
            let long = angle(zone + 3e-9);
            let own = [w, ends_at, ends_at, ends_at];
            assert!(read([0.0, long], true, own), "at {at}");
            for (rail, what) in [
                ([w, ends_at + 0.8 * zone, ends_at, ends_at], "ends along"),
                ([w - 1e-3 * zone, ends_at, ends_at, ends_at], "ends across"),
                ([w, ends_at, ends_at + 0.1, ends_at], "off the run"),
                ([w, ends_at, ends_at, ends_at + 0.1], "its foot off the run"),
            ] {
                assert!(!read([0.0, long], true, rail), "at {at}: {what}");
            }
            let mut told = |from: f64, to: f64, last: bool| {
                let ends = if last { ends_at } else { -ends_at };
                read([from, to], last, [w, ends, ends, ends])
            };
            for past in [0.0, 3.3e-9 / 9.0] {
                assert!(told(0.0, end + past, true), "at {at}, {past:e} past");
                assert!(told(-end - past, 0.0, false), "at {at}, {past:e} past");
            }
            assert!(!told(0.0, angle(zone + 6e-9), true), "at {at}");
            assert!(!told(0.0, angle(1.5 * zone), true), "at {at}");
            // past the zone where it starts, on the other side of its foot
            assert!(!told(-angle(1.5 * zone), end, true), "at {at}");
            // well within it at its end, the search reads it all
            assert!(told(0.0, angle(0.5 * zone), true), "at {at}");
            assert!(
                !told(-angle(1.5 * zone), angle(0.5 * zone), true),
                "at {at}"
            );
        }
    }

    /// An edge along both faces is carried on; one that turns off either, however little past
    /// what a fit's direction is good to, and one where the faces are tangent, is not.
    #[test]
    fn an_edge_that_leaves_either_face_is_not_carried_on() {
        let v = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
        let (strip, across) = (v(1.0, 0.0, 0.0), v(0.0, 0.6, 0.8));
        let along = v(0.0, 0.8, -0.6);
        assert!(carried_on(strip, across, along) && carried_on(strip, across, -along));
        let turned = |by: Vec3| {
            let d = along + by;
            d / d.length()
        };
        assert!(!carried_on(strip, across, turned(strip * 1e-3)));
        assert!(!carried_on(strip, across, turned(across * 1e-3)));
        assert!(!carried_on(strip, strip, along));
    }
}
