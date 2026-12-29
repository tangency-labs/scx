// Written for solidcorex. Apache-2.0.
//! The two proofs that let an end face cut a round where a rail crosses onto it (rows
//! `PF6408`, `PF6355`, `plan::ends_on_end_faces`): the face crossed onto curves tighter than
//! the ball at the crossing, and the crossing lies past the End's plane. Each is shown over
//! everywhere the exact crossing may be, in outward intervals, the same in every proof mode;
//! what is not shown is answered `false`, and the end is left as it was without the rule.

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_surface::patch::Jet;
use std::sync::Arc;

use crate::trace::FOCAL;
use crate::{Bend, Leave, Run};

/// The most cells of the face looked at. The cube corners' and the pocket's crossings
/// (`tests/law_on_round.rs`) are settled in a few tens.
const CELLS: usize = 512;

/// A cell is asked for a witness once its box is this part of the ball's radius: over a
/// larger one the face's own turn hides its curvature.
const CELL: f64 = 0.125;

fn lifted(p: Vec3) -> Vec3<Ivl> {
    p.map(Ivl::from)
}

/// An upper bound on the length of any vector `v` holds.
fn longest(v: Vec3<Ivl>) -> f64 {
    (v.x.square() + v.y.square() + v.z.square()).sqrt().hi
}

/// How far from [`Leave::point`] the crossing's place on the face crossed onto may stand. A
/// smooth seam's crossing is certified against the edge's fence or an iso line of the rail's
/// own face, which says nothing of the face across, so each step to that face's trim is paid:
/// - to the edge's curve, or the end vertex the rail leaves through: the crossing's `bound` and
///   the edge's accuracy, as [`Leave`] admits a crossing (its `offer`);
/// - from that vertex to the curve's end: the vertex's accuracy;
/// - from the curve to its image on the face across: the edge's accuracy or that face's own
///   record of its pcurves, the larger.
fn reach(body: &Brep, l: &Leave) -> Option<f64> {
    let zone = body.resolution().zone().mm();
    let to_edge = crate::chain::accuracy(body, body.edge(l.edge())?);
    let across = body
        .face(l.onto())?
        .accuracy()
        .map_or(to_edge, |a| a.length().mm().max(to_edge));
    let end = match l.vertex() {
        Some(v) => body
            .vertex(v)?
            .accuracy()
            .map_or(zone, |r| r.acc.length().mm().max(zone)),
        None => 0.0,
    };
    Some(whole_reach(l.bound(), to_edge, end, across))
}

/// The steps of [`reach`] end to end, rounded up.
fn whole_reach(bound: f64, to_edge: f64, end: f64, across: f64) -> f64 {
    round_up(round_up(round_up(bound + to_edge) + end) + across)
}

/// Whether the run's sections are its balls' own: a circle section, which only a size with
/// one ball touching both supports takes ([`scx_surface::blend::Blend::new`]). A chamfer's or a
/// conic's feet are no ball's, and no radius says whether a face is too tight for them.
pub(crate) fn rolls_a_ball(run: &Run) -> bool {
    run.blend().section() == Section::Circle
}

/// Whether the face the crossing `l` of a rail of `run` is onto is shown to curve tighter
/// there than the ball, on the ball's side, by more than [`FOCAL`] ([`tighter_near`]).
pub(crate) fn tighter_than_ball(
    body: &Brep,
    run: &Run,
    l: &Leave,
    bend: Option<&Bend>,
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    let (Some(face), Some(&bend), Some(reach)) = (body.face(l.onto()), bend, reach(body, l)) else {
        return Ok(false);
    };
    let Some(least) = least_radius(run, l, budget)? else {
        return Ok(false);
    };
    let Some(region) = face.uv_enclosure() else {
        return Ok(false);
    };
    let along = ball_along(&face, bend);
    tighter_near(
        face.surface(),
        region,
        (l.point(), reach),
        (least, along),
        budget,
    )
}

/// Whether the face the crossing `l` is onto is shown to hold a ball of radius `radius` there,
/// on the ball's side: everywhere the crossing may be it curves no tighter than the ball by
/// more than [`FOCAL`] ([`no_tighter_near`]).
pub(crate) fn holds_ball(
    body: &Brep,
    l: &Leave,
    radius: f64,
    bend: Option<&Bend>,
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    let (Some(face), Some(&bend), Some(reach)) = (body.face(l.onto()), bend, reach(body, l)) else {
        return Ok(false);
    };
    let Some(region) = face.uv_enclosure() else {
        return Ok(false);
    };
    let along = ball_along(&face, bend);
    no_tighter_near(
        face.surface(),
        region,
        (l.point(), reach),
        (radius, along),
        budget,
    )
}

/// Whether the ball of an edge of `bend` is on the side of `face` its surface's normal
/// `S_u x S_v` points to: the inner side of a convex edge's faces, the outer of a concave one's.
pub(crate) fn ball_along(face: &Face<'_>, bend: Bend) -> bool {
    let outward = !face.shell(FaceSide::Front).region().is_solid();
    outward == (bend == Bend::Concave)
}

/// A lower bound on the ball's radius at the exact crossing `l`: from its centre, enclosed
/// over the crossing's stretch of the spine, to the crossing. `None` where the stations are
/// not proved one branch there.
fn least_radius(run: &Run, l: &Leave, budget: &mut Budget) -> Result<Option<f64>, Exhausted> {
    let blend = run.blend();
    let [s0, s1] = blend.supports();
    let [a, b] = l.t();
    // a stretch of one value is widened: the enclosure is over a stretch
    let (a, b) = if a < b {
        (a, b)
    } else {
        (a.next_down(), b.next_up())
    };
    budget.charge(3)?;
    let at = |t: f64| {
        blend
            .station_from(t, [s0.rail().point(t), s1.rail().point(t)])
            .ok()
    };
    let (Some(lo), Some(mid), Some(hi)) = (at(a), at(0.5 * (a + b)), at(b)) else {
        return Ok(None);
    };
    let Some(centre) = blend.centre_over([a, b], &mid, [&lo, &hi]) else {
        return Ok(None);
    };
    let off = centre - lifted(l.point() - Point3::ORIGIN);
    let away = (off.x.square() + off.y.square() + off.z.square()).sqrt();
    let least = (away - Ivl::from(l.bound())).lo;
    Ok((least > 0.0).then_some(least))
}

/// Whether `surface` is shown, wherever a point of it over `region` is within `reach` of `p`, to have a tangent direction in which it curves toward the side
/// `S_u x S_v` points to (`along`; else the other) by more than `(1 + FOCAL) / radius`.
///
/// `region` is cut into cells; one whose box stays farther than `reach` from `p` holds no
/// such point, and every other must show its witness ([`curves_tighter`]). So nothing hangs on
/// which foot an inversion of `p` found, nor on which side of a knot line it stands.
fn tighter_near(
    surface: &Surface,
    region: Extent2d,
    (p, reach): (Point3, f64),
    (radius, along): (f64, bool),
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    // a cell larger than this hides its curvature behind the face's own turn
    let tight = |j: &Jet| curves_tighter(j, radius, along);
    all_near(surface, region, (p, reach), CELL * radius, tight, budget)
}

/// Whether `surface` is shown, wherever a point of it over `region` is within `reach` of `p`, to
/// curve toward the side `along` names by no more than `(1 + FOCAL) / radius` in any tangent
/// direction ([`curves_no_tighter`]): a ball of that radius touches it there from that side.
fn no_tighter_near(
    surface: &Surface,
    region: Extent2d,
    near: (Point3, f64),
    (radius, along): (f64, bool),
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    let flat = |j: &Jet| curves_no_tighter(j, radius, along);
    all_near(surface, region, near, f64::INFINITY, flat, budget)
}

/// Whether `holds` is shown of the jets of `surface` over a cover of every place over `region`
/// within `reach` of `p`, one such place at least: `region` is halved into cells until each is
/// farther than `reach` from `p`, or its box is no longer than `side` and `holds` of its jet.
fn all_near(
    surface: &Surface,
    region: Extent2d,
    (p, reach): (Point3, f64),
    side: f64,
    holds: impl Fn(&Jet) -> bool,
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    // a blend's face is its net, exactly
    let net = match surface {
        Surface::Procedural(q) => q.exact_shared_net().map(|n| Surface::Nurbs(Arc::clone(n))),
        _ => None,
    };
    let surface = net.as_ref().unwrap_or(surface);
    let mut cells = vec![region];
    let mut shown = false;
    for _ in 0..CELLS {
        let Some(cell) = cells.pop() else {
            return Ok(shown);
        };
        budget.charge(1)?;
        let Some(b) = surface.box_over(cell) else {
            return Ok(false);
        };
        let size = b.size();
        if round_up(reach) < b.min_distance_to_point(p) * (1.0 - 1e-12) {
            continue;
        }
        if size.x.max(size.y).max(size.z) <= side
            && surface.swept_jet_over(cell).is_some_and(|j| holds(&j))
        {
            shown = true;
            continue;
        }
        let Some(halves) = halved(surface, cell) else {
            return Ok(false);
        };
        cells.extend(halves);
    }
    Ok(false)
}

/// `cell` cut across its longer side on the surface; `None` where it cannot be cut further.
fn halved(surface: &Surface, cell: Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, m, hi) = (cell.min(), cell.mid(), cell.max());
    let jet = surface.jet::<1>(m, [Approach::Above; 2]);
    let u = jet.get(1, 0)?.length() * cell.x_length();
    let v = jet.get(0, 1)?.length() * cell.y_length();
    if u >= v {
        (lo.x < m.x && m.x < hi.x).then_some(())?;
        Some([
            Extent2d::from_corners(lo, Point2::new(m.x, hi.y))?,
            Extent2d::from_corners(Point2::new(m.x, lo.y), hi)?,
        ])
    } else {
        (lo.y < m.y && m.y < hi.y).then_some(())?;
        Some([
            Extent2d::from_corners(lo, Point2::new(hi.x, m.y))?,
            Extent2d::from_corners(Point2::new(lo.x, m.y), hi)?,
        ])
    }
}

/// Whether one direction `(a, b)` of the parameters has, for every jet `j` holds,
/// `II(a, b) radius > (1 + FOCAL) I(a, b)`: with `T = a S_u + b S_v` and `n = S_u x S_v`,
/// turned to the ball's side,
///
/// `(a^2 S_uu + 2 a b S_uv + b^2 S_vv) . n radius > (1 + FOCAL) |T|^2 |n|`.
///
/// The right side is not negative, so where it holds the surface is regular and curves tighter
/// than the ball in the direction `T`. Any direction will do for a proof; the one tried is
/// the principal one at the box's middle. The first form is `T`'s own length, never
/// `E G - F^2`, which a long shear of the parameters rounds away.
fn curves_tighter(j: &Jet, radius: f64, along: bool) -> bool {
    let Some([a, b]) = tightest(j, along) else {
        return false;
    };
    let (a, b) = (Ivl::from(a), Ivl::from(b));
    let t = j.su * a + j.sv * b;
    let bent = j.suu * a.square() + j.suv * (a * b * Ivl::from(2.0)) + j.svv * b.square();
    let n = j.normal();
    let toward = bent.dot(n) * Ivl::from(if along { 1.0 } else { -1.0 });
    let first = longest(t);
    let need = Ivl::from(first).square() * Ivl::from(longest(n)) * (Ivl::from(1.0) + FOCAL.into());
    (toward * Ivl::from(radius)).lo > need.hi
}

/// Whether no direction of the surface has, for any jet `j` holds, `II radius` over
/// `(1 + FOCAL) I` toward the side `along` names: the form `(1 + FOCAL) I |n| - radius II . n`
/// is positive on the plane of two directions `T_1`, `T_2` of the parameters, read square and
/// of unit length on the surface at the box's middle ([`square_frame`]). In that frame a long
/// shear of the parameters is taken out of the metric before it is squared.
fn curves_no_tighter(j: &Jet, radius: f64, along: bool) -> bool {
    let Some([p, q]) = square_frame(j.su.map(Ivl::mid), j.sv.map(Ivl::mid)) else {
        return false;
    };
    let [p, q] = [p, q].map(|d| d.map(Ivl::from));
    let tangent = |[a, b]: [Ivl; 2]| j.su * a + j.sv * b;
    let bent = |[a, b]: [Ivl; 2], [c, d]: [Ivl; 2]| {
        j.suu * (a * c) + j.suv * (a * d + b * c) + j.svv * (b * d)
    };
    let (t1, t2) = (tangent(p), tangent(q));
    // `T_1 x T_2` is `S_u x S_v` times the frame's determinant, which is positive
    let n = t1.cross(t2);
    let long = (n.x.square() + n.y.square() + n.z.square()).sqrt();
    let turned = Ivl::from(if along { radius } else { -radius });
    let room =
        |i: Ivl, ii: Vec3<Ivl>| i * long * (Ivl::from(1.0) + FOCAL.into()) - ii.dot(n) * turned;
    let square = |t: Vec3<Ivl>| t.x.square() + t.y.square() + t.z.square();
    let (a, b, c) = (
        room(square(t1), bent(p, p)),
        room(t1.dot(t2), bent(p, q)),
        room(square(t2), bent(q, q)),
    );
    a.lo > 0.0 && (a * c - b.square()).lo > 0.0
}

/// Two directions of the parameters whose images on the surface of partials `su`, `sv` are of
/// unit length and square to each other, the first along `su`; `None` where there are none.
/// The metric `E G - F^2` is never formed: a long shear of the parameters rounds it away.
pub(crate) fn square_frame(su: Vec3, sv: Vec3) -> Option<[[f64; 2]; 2]> {
    let (long, e1) = su.length_and_unit()?;
    let e1 = e1.as_vec();
    let lean = sv.dot(e1);
    let (wide, _) = (sv - e1 * lean).length_and_unit()?;
    let frame = [[1.0 / long, 0.0], [-lean / (long * wide), 1.0 / wide]];
    frame
        .iter()
        .flatten()
        .all(|c| c.is_finite())
        .then_some(frame)
}

/// The direction of the parameters, of unit length on the surface, in which the jet at the
/// middle of `j` curves most toward the side `along` names: read in a frame square on the
/// surface, in `f64`; it proves nothing.
fn tightest(j: &Jet, along: bool) -> Option<[f64; 2]> {
    let mid = |v: Vec3<Ivl>| v.map(Ivl::mid);
    let (su, sv) = (mid(j.su), mid(j.sv));
    let n = su.cross(sv).normalized()?.as_vec();
    let n = if along { n } else { -n };
    let [p, q] = square_frame(su, sv)?;
    let (uu, uv, vv) = (mid(j.suu).dot(n), mid(j.suv).dot(n), mid(j.svv).dot(n));
    let form = |[a, b]: [f64; 2], [c, d]: [f64; 2]| uu * a * c + uv * (a * d + b * c) + vv * b * d;
    let (h11, h12, h22) = (form(p, p), form(p, q), form(q, q));
    let half = 0.5 * (h11 - h22);
    let root = (half * half + h12 * h12).sqrt();
    // the larger root's vector, from the row that does not cancel
    let (x, y) = if half >= 0.0 {
        (half + root, h12)
    } else {
        (h12, root - half)
    };
    let l = (x * x + y * y).sqrt();
    // every direction the same: any
    let (x, y) = if l > 0.0 { (x / l, y / l) } else { (1.0, 0.0) };
    let [[p0, p1], [q0, q1]] = [p, q];
    let d = [x * p0 + y * q0, x * p1 + y * q1];
    d.iter().all(|c| c.is_finite()).then_some(d)
}

/// How far the crossing `l` of a rail of the run on `e` lies before the End's plane at `v`,
/// square to `e` there, back along the run (less than zero past it): every value it can have
/// with the crossing within its bound and the plane within `within` of the vertex's point. `None` without the
/// vertex or the edge's direction there.
pub(crate) fn ahead_of_cap(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    l: &Leave,
    within: f64,
) -> Option<Ivl> {
    let into = into_run(body, e, v)?;
    let at = body.vertex(v)?.point();
    before_plane((l.point(), l.bound()), (at, within), into)
}

/// Whether the crossing `l` of a rail of the run on `e` is shown to lie past the End's plane
/// at `v`, square to `e` there, by more than the approximation tolerance, wherever the vertex
/// is within its accuracy: the end faces that cut the round there meet at the vertex itself.
pub(crate) fn past_end_plane(body: &Brep, e: EdgeId, v: VertexId, l: &Leave) -> bool {
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let zone = body.resolution().zone().mm();
    let within = vertex
        .accuracy()
        .map_or(zone, |r| r.acc.length().mm().max(zone));
    ahead_of_cap(body, e, v, l, within).is_some_and(|a| a.hi < -body.resolution().approx().mm())
}

/// The direction in which `e` leaves its end `v`, back along the run, of any length: every value its first
/// derivative there can have, from the edge's own side, so zero is among them where that vanishes.
pub(crate) fn into_run(body: &Brep, e: EdgeId, v: VertexId) -> Option<Vec3<Ivl>> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    if edge.start().id() == v {
        Some(into(curve, *interval, true))
    } else if edge.end().id() == v {
        Some(into(curve, *interval, false))
    } else {
        None
    }
}

/// [`into_run`] of `curve` over `interval`, from its start or else from its end.
fn into(curve: &Curve, interval: Extent1d, start: bool) -> Vec3<Ivl> {
    let (t, side, back) = if start {
        (interval.min(), Approach::Above, 1.0)
    } else {
        (interval.max(), Approach::Below, -1.0)
    };
    let [d] = curve.jet_over::<Ivl, 1>(Ivl::from(t), side).d;
    d * Ivl::from(back)
}

/// How far a point within `p`'s bound may lie before the plane through a point within `v`'s
/// bound, square to any direction `into` holds (`into` points to the side before the plane, of
/// any length); `None` where `into` may be zero.
fn before_plane(
    (p, p_within): (Point3, f64),
    (v, v_within): (Point3, f64),
    into: Vec3<Ivl>,
) -> Option<Ivl> {
    let long = (into.x.square() + into.y.square() + into.z.square()).sqrt();
    if long.lo.is_nan() || long.lo <= 0.0 {
        return None;
    }
    let off = lifted(p - Point3::ORIGIN) - lifted(v - Point3::ORIGIN);
    let slack = (Ivl::from(p_within) + Ivl::from(v_within)).hi;
    Some(off.dot(into) / long + Ivl::new(-slack, slack))
}

/// Whether `e` and `o` are shown not to run on into each other at `v`: they do not leave it
/// opposite ways within the angle whose sine is `sin` or its rounding ([`crate::plan`]'s
/// `continues_at`, which counts an edge at that angle as running on: the cosine falls by less
/// than the angle's margin [`crate::chain::ROUNDING`]).
pub(crate) fn turns_at(body: &Brep, e: EdgeId, o: EdgeId, v: VertexId, sin: f64) -> bool {
    let (Some(a), Some(b)) = (into_run(body, e, v), into_run(body, o, v)) else {
        return false;
    };
    let square = |t: Vec3<Ivl>| t.x.square() + t.y.square() + t.z.square();
    let cos = (Ivl::from(1.0) - Ivl::from(sin).square()).sqrt() - Ivl::from(crate::chain::ROUNDING);
    (a.dot(b) + cos * (square(a) * square(b)).sqrt()).lo > 0.0
}

#[cfg(test)]
mod tests;
