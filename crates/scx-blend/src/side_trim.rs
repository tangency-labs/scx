// Written for solidcorex. Apache-2.0.
//! Which part of a picked edge the wall beside its end covers (row `PF8917`, with row `PF6516`'s
//! walls): the one reading by which a blend's end and [`crate::round_into_wall`] agree on
//! where the wall's material is kept.
//!
//! At an end of a straight picked edge a wall can stand over one of its faces: the face's next
//! edge there is the wall's concave foot. Each point of the foot lies at a station of the picked
//! edge, its distance from the end back along the edge. Where the foot runs back over the edge
//! the wall stands beside the blend's sections at those stations, and what each may take is
//! its whole section less the wall's material carried on along the wall's own plane. A foot that
//! leaves square to the edge or past its end stands beside no section: the blend there is
//! whole, and it ends as it would without this reading.
//!
//! The end's cap may lie in that plane already, and still run on past a wall that ends short of the section
//! (row `PF9065`, [`Covering::short`]). Where it does not ([`apart`]) the blend refuses the
//! corner before anything is built, and [`crate::round_into_wall`] builds the blend into the
//! wall read here ([`reached`]). Neither asks how steeply the foot leaves the edge.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use crate::carry_on::{concave_edge, wedge_read};
use crate::corner::{Cap, FLUSH};
use crate::flat::{Flats, line_of};
use crate::round_into_wall::{Reached, backs_of, leaving};
use crate::{BlendAsk, BlendOptions, EndKind, EndStyle, InsertError, Size, opening};

/// A wall that covers part of a picked edge from one of its ends.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Covering {
    /// The pick, its face the wall stands on, and the wall's foot there.
    pub(crate) reached: Reached,
    /// A point of the wall's plane, and its unit normal out of the wall's material.
    plane: (Point3, Vec3),
    /// Whether the wall ends beside the edge while its plane still holds some of the blend's section
    /// ([`ends_short`]): an end cut on that plane would keep what no wall stands beside.
    pub(crate) short: bool,
}

/// What the edge of a picked edge's face past the pick's end tells of the pick's own stations.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Foot {
    /// It runs back over the picked edge.
    Over(EdgeId),
    /// It covers no station of the edge: it leaves square to it or past its end.
    Clear,
    /// It is no line and is not shown to turn out from the edge ([`stays_out`]), or the walls after its first turn run back over the edge.
    Unread,
}

/// The edge of `side` after `pick` at its end `v`, by whether its line, read on through the edges that
/// carry it on (a wall parted in two covers what the whole one does), runs back over the picked edge,
/// the unit way `back` from its end, by more than `zone`.
fn foot_past(
    body: &Brep,
    (side, pick, v): (FaceId, EdgeId, VertexId),
    back: Vec3,
    (zone, tol): (f64, f64),
) -> Option<Foot> {
    let (uses, at) = opening::ring_of(body, side, pick)?;
    let n = uses.len();
    let on = uses.get(at)?.1[1] == v;
    let from = body.vertex(v)?.point();
    // the edge `k` on from the pick, the end it is come to at, and its far end from the pick's
    let step = |k: usize| {
        let &(e, [a, b]) = uses.get((if on { at + k } else { at + n - k }) % n)?;
        let (near, far) = if on { (a, b) } else { (b, a) };
        Some((e, near, body.vertex(far)?.point() - from))
    };
    let (foot, _, first) = step(1)?;
    let along = Vec3::from(first.normalized()?);
    let mut turned = false;
    for k in 1..n {
        let (e, near, far) = step(k)?;
        turned |= !straight(body, e, tol) || far.cross(along).length() > tol;
        if !turned {
            if far.dot(back) > zone {
                return Some(Foot::Over(foot));
            }
            continue;
        }
        // (a foot that is no line can curve back over the edge, and the face narrow there, wall or none:
        // only one shown to keep outside both is read on)
        if k == 1 {
            // (the face lies to the left of its loop, which comes to `v` along the pick or leaves it so)
            let way = if on { -back } else { back };
            // (a net's normal is read at the vertex, and the foot's poles against its plane there)
            let away = crate::outline::outward_at(body, side, (v, from))
                .and_then(|out| out.cross(way).normalized())
                .is_some_and(|into| stays_out(body, e, from, [back, into.as_vec()], zone));
            if away {
                continue;
            }
            return Some(Foot::Unread);
        }
        // no wall stands on the face over a convex edge, and none is read on past one
        if convex(body, e, near) {
            return Some(Foot::Clear);
        }
        if !straight(body, e, tol) || far.dot(back) > zone {
            return Some(Foot::Unread);
        }
    }
    Some(Foot::Clear)
}

/// Whether no point of the edge `e` lies further than `zone` from `from` along either of the unit directions
/// `ways` ([`curve_stays_out`]).
fn stays_out(body: &Brep, e: EdgeId, from: Point3, ways: [Vec3; 2], zone: f64) -> bool {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return false;
    };
    curve_stays_out(curve, *interval, from, ways, zone)
}

/// [`stays_out`] of `curve` over `interval`: an arc by its ends and where it turns, a NURBS curve by its poles, which
/// hold it where its weights are positive. `false` for any other curve, and where the bound is not shown.
fn curve_stays_out(
    curve: &Curve,
    interval: Extent1d,
    from: Point3,
    ways: [Vec3; 2],
    zone: f64,
) -> bool {
    let near = |p: Point3| ways.iter().all(|w| (p - from).dot(*w) <= zone);
    match curve {
        Curve::Circle(c) => {
            let (x, y) = (Vec3::from(c.frame().x()), Vec3::from(c.frame().y()));
            // (whichever way round the circle is run, a turn lies at the angle or at its opposite)
            let furthest = |w: &Vec3| {
                let t = fmath::atan2(w.dot(y), w.dot(x));
                [t, -t]
            };
            let turns = ways.iter().flat_map(furthest).filter_map(|t| {
                let tau = core::f64::consts::TAU;
                let t = t + tau * ((interval.min() - t) / tau).ceil();
                (t < interval.max()).then_some(t)
            });
            [interval.min(), interval.max()]
                .into_iter()
                .chain(turns)
                .all(|t| near(curve.point(t)))
        }
        Curve::Nurbs(n) => {
            // the curve runs on the stored products `w P` over the weights, not on the points: each product is
            // bounded from `w from` against `w zone`, outward, with no division
            let of = |k: usize| n.weights().map_or(Some(1.0), |w| w.get(k).copied());
            let poles = n.weighted_points().unwrap_or_else(|| n.points());
            let from = [from.x, from.y, from.z];
            let held = |h: &[f64; 3], w: f64| {
                ways.iter().all(|way| {
                    let along = [way.x, way.y, way.z];
                    let far = (h.iter().zip(from).zip(along))
                        .map(|((h, o), d)| {
                            (Ivl::from(*h) - Ivl::from(w) * Ivl::from(o)) * Ivl::from(d)
                        })
                        .fold(Ivl::from(0.0), |a, b| a + b);
                    // (`false` where a bound is no number)
                    (far - Ivl::from(w) * Ivl::from(zone)).hi <= 0.0
                })
            };
            (poles.iter().enumerate()).all(|(k, h)| of(k).is_some_and(|w| w > 0.0 && held(h, w)))
        }
        _ => false,
    }
}

/// Whether the edge `e` is proved convex at its end `v`.
pub(crate) fn convex(body: &Brep, e: EdgeId, v: VertexId) -> bool {
    matches!(
        scx_bodyq::convex_at(body, e, v, FLUSH),
        Ok(scx_bodyq::Convexity::Convex)
    )
}

/// Whether no wall beside the straight picked edge covers a station of it from its end `v`: the walls'
/// feet there leave square to the edge or past its end, in a line or a curve that keeps out. Such an end is the end of the whole section
/// (row `PF8833`), at every size: the wall past it is carried on over nothing. `false` too where a foot is
/// not read.
pub(crate) fn clear(body: &Brep, pick: EdgeId, v: VertexId) -> bool {
    body.edge(pick)
        .is_some_and(|e| e.fins().all(|f| clear_on(body, (f.face, pick, v))))
}

/// Whether `pick` runs on smoothly at its end `v` into edges proved convex there, and into no other: the part
/// falls away past `v` too, and no wall stands on the pick's faces there whose foot could cover a station of
/// it, however that side curves (row `PF9234`: an arc that starts along the edge).
pub(crate) fn falls_away(body: &Brep, pick: EdgeId, v: VertexId) -> bool {
    let next: Vec<EdgeId> = body.vertex(v).map_or_else(Vec::new, |x| {
        x.edges()
            .map(scx_brep::Edge::id)
            .filter(|&o| o != pick && crate::plan::continues_at(body, pick, o, v))
            .collect()
    });
    !next.is_empty() && next.iter().all(|&o| convex(body, o, v))
}

/// [`clear`] of the walls on the pick's face `side` alone.
pub(crate) fn clear_on(body: &Brep, (side, pick, v): (FaceId, EdgeId, VertexId)) -> bool {
    let (tol, zone) = (
        body.resolution().approx().mm(),
        body.resolution().zone().mm(),
    );
    leaving(body, pick, v).is_some_and(|back| {
        straight(body, pick, tol)
            && foot_past(body, (side, pick, v), back, (zone, tol)) == Some(Foot::Clear)
    })
}

/// Whether the walls over `feet` on `side` meet the edges `picks` of that face only at ends where the edge
/// runs on smoothly into another and no wall covers a station of it ([`clear`]): they hold nothing
/// of those blends, which end there on their whole section. `false` where they meet none of them.
pub(crate) fn past_the_ends(body: &Brep, side: FaceId, feet: &[EdgeId], picks: &[EdgeId]) -> bool {
    let mut met = false;
    for &pick in picks {
        for v in body.edge(pick).into_iter().flat_map(scx_brep::Edge::ends) {
            let Some(x) = body.vertex(v) else {
                continue;
            };
            if !x.edges().any(|e| feet.contains(&e.id())) {
                continue;
            }
            met = true;
            if !(runs_on(body, pick, v) && clear_on(body, (side, pick, v))) {
                return false;
            }
        }
    }
    met
}

/// Whether another edge runs on smoothly from `pick` at its end `v` ([`crate::plan::continues_at`]).
pub(crate) fn runs_on(body: &Brep, pick: EdgeId, v: VertexId) -> bool {
    body.vertex(v).is_some_and(|x| {
        x.edges()
            .any(|o| crate::plan::continues_at(body, pick, o.id(), v))
    })
}

/// Whether the edge `e` is a line, to `tol`.
pub(crate) fn straight(body: &Brep, e: EdgeId, tol: f64) -> bool {
    body.edge(e).is_some_and(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => line_of(curve, *interval, tol).is_some(),
        EdgeShape::Collapsed => false,
    })
}

/// The walls that cover part of the picked edge of `ask` that ends at `v`, at most one on each of
/// the edge's faces. Empty for a size by a law, a curved edge or foot, and a wall that is
/// no plane: those ends are left as they are.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
pub(crate) fn covering(
    body: &Brep,
    ask: &BlendAsk,
    pick: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Covering>, InsertError> {
    let mut found = Vec::new();
    if matches!(ask.size, Size::Law(_)) {
        return Ok(found);
    }
    let tol = body.resolution().approx().mm();
    let zone = body.resolution().zone().mm();
    let size = ask.size.scale().mm();
    let (Some(edge), Some(at), Some(back)) =
        (body.edge(pick), body.vertex(v), leaving(body, pick, v))
    else {
        return Ok(found);
    };
    if !straight(body, pick, tol) {
        return Ok(found);
    }
    let mut flats = Flats::default();
    for side in edge.fins().map(|f| f.face) {
        // (no bend is read before a foot is seen to run back over the edge)
        let Some(Foot::Over(foot)) = foot_past(body, (side, pick, v), back, (zone, tol)) else {
            continue;
        };
        if concave_edge(body, pick, size, budget, cx)? != Some(false) {
            return Ok(found);
        }
        if concave_edge(body, foot, size, budget, cx)? != Some(true) {
            continue;
        }
        let Some(g) = body.edge(foot) else {
            continue;
        };
        let Some(wall) = g.fins().map(|f| f.face).find(|&w| w != side) else {
            continue;
        };
        let (Some(_), Some(out)) = (
            flats.outward(body, side, budget, cx)?,
            flats.outward(body, wall, budget, cx)?,
        ) else {
            continue;
        };
        let short = ends_short(body, ask, (pick, side, v), (back, out), budget, cx)?;
        found.push(Covering {
            short,
            reached: Reached { pick, side, foot },
            plane: (at.point(), out),
        });
    }
    Ok(found)
}

/// Whether the wall over `side` whose plane passes the end `v` of `pick`, its unit normal `out` out of its
/// material, stops short of the blend of `ask` (row `PF9065`): the blend's contact line on `side` meets
/// the wall's foot, but on the edge's other face the wall's plane reaches its contact line only past the wall
/// that ends this one, or past the foot's end.
///
/// Only a return ends a wall: the face that adjoins the foot's end at a re-entrant turn and faces away from `v`
/// along the edge (`back`). Its plane, carried on, is what cuts the section, so the face itself need not
/// come near the blend, however little of it there is. A foot that runs out at the part's far face, with no return there,
/// ends nothing: the wall's plane closes the blend as it closes a plain mitre (row `PF9696`). A stop
/// at that foot's end would put a step into a window's blend at the slightest draft.
///
/// The section lies in the triangle of the edge and its two contact lines and holds both, so no part of it stays
/// on the plane further along than the farther of the two.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
fn ends_short(
    body: &Brep,
    ask: &BlendAsk,
    (pick, side, v): (EdgeId, FaceId, VertexId),
    (back, out): (Vec3, Vec3),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let tol = body.resolution().approx().mm();
    let zone = body.resolution().zone().mm();
    let rate = back.dot(out);
    if rate <= 0.0 {
        return Ok(false);
    }
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(false);
    };
    let Some((next, end)) = foot_end(body, (side, pick, v), tol) else {
        return Ok(false);
    };
    let size = ask.size.scale().mm();
    let mut flats = Flats::default();
    let outward = |f, budget: &mut Budget| flats.outward(body, f, budget, cx);
    let Some(w) = wedge_read(body, pick, size, outward, budget, cx)? else {
        return Ok(false);
    };
    let Some(backs) = backs_of(&w, &ask.size) else {
        return Ok(false);
    };
    // where along the edge the wall's plane reaches each contact line
    let mut on = [0.0; 2];
    for (k, (into, by)) in w.into.into_iter().zip(backs).enumerate() {
        let reach = into * by;
        let station = -reach.dot(out) / rate;
        if w.faces.get(k) == Some(&side) {
            on[0] = station;
        } else {
            on[1] = station;
            // (the wall that ends this one, read where its plane is met on the same contact line)
            if concave_edge(body, next, size, budget, cx)? != Some(true) {
                return Ok(false);
            }
            let Some(beyond) = body.edge(next).and_then(|g| {
                let mut faces = g.fins().map(|f| f.face);
                faces.find(|&f| f != side)
            }) else {
                return Ok(false);
            };
            let Some(n) = flats.outward(body, beyond, budget, cx)? else {
                return Ok(false);
            };
            let facing = n.dot(back);
            if facing <= FLUSH {
                return Ok(false);
            }
            // (no wall is carried on past the last station its foot covers, however the next one leans)
            let ended = (((end - at) - reach).dot(n) / facing).min((end - at).dot(back));
            if station <= ended + zone {
                return Ok(false);
            }
        }
    }
    Ok(on[0] <= (end - at).dot(back) + zone)
}

/// The edge of `side` after the foot that follows `pick` at its end `v`, read on through the edges that carry
/// the foot's line on, and the point where it starts. `None` where the foot is no line.
fn foot_end(
    body: &Brep,
    (side, pick, v): (FaceId, EdgeId, VertexId),
    tol: f64,
) -> Option<(EdgeId, Point3)> {
    let (uses, at) = opening::ring_of(body, side, pick)?;
    let n = uses.len();
    let on = uses.get(at)?.1[1] == v;
    let from = body.vertex(v)?.point();
    let mut end = from;
    let mut along: Option<Vec3> = None;
    for k in 1..n {
        let &(e, [a, b]) = uses.get((if on { at + k } else { at + n - k }) % n)?;
        let far = body.vertex(if on { b } else { a })?.point();
        let line =
            straight(body, e, tol) && along.is_none_or(|d| (far - from).cross(d).length() <= tol);
        if !line {
            return along.map(|_| (e, end));
        }
        if along.is_none() {
            along = Some(Vec3::from((far - from).normalized()?));
        }
        end = far;
    }
    None
}

/// Whether the end's cap parts from one of `walls`: it does not lie in the wall's plane, to `tol`.
/// No cap parts from any wall. How little of the edge a wall covers, or how near it stands to the
/// edge's own face, keeps no other cap: what the wall holds of the section there can reach as far as
/// the section does.
///
/// The cap lies in the triangle of the vertex and its two spokes' feet, and every wall's plane
/// passes the vertex, so the feet tell its distance from the plane.
pub(crate) fn apart(walls: &[Covering], cap: Option<&Cap>, tol: f64) -> bool {
    walls.iter().any(|w| {
        let (at, out) = w.plane;
        // (a distance that is no number is not in the plane)
        cap.is_none_or(|cap| {
            !cap.spokes
                .iter()
                .all(|s| (s.foot - at).dot(out).abs() <= tol)
        })
    })
}

/// The walls a blend refused at its end `v` is built into: every one that covers part of its
/// edge there, for the cap that parts from one of them ends the blend on none. Empty where none
/// does, and where the end is cut on its own face or its rail runs out (`end`) and that is the one wall there, unless the
/// wall ends short of the blend ([`Covering::short`]), or the rail runs out past the wall's end where the blend is asked
/// to stop: the wall's plane then holds it there too, however low the wall ends (Brett D193).
///
/// # Errors
///
/// As [`covering`].
pub(crate) fn reached(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    (v, end): (VertexId, EndKind),
    cx: &mut Cx<'_>,
) -> Result<Vec<Reached>, InsertError> {
    let mut budget = cx.budget();
    let mut found = Ok(Vec::new());
    for (ask, &e) in asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |e| (a, e)))
    {
        if body.edge(e).is_none_or(|e| !e.ends().contains(&v)) {
            continue;
        }
        let stops = opts.style_at(e, v) == EndStyle::Square;
        let held = |w: &Covering| w.short || stops && end == EndKind::RunsOut;
        found = covering(body, ask, e, v, &mut budget, cx).map(|walls| match walls.as_slice() {
            _ if end == EndKind::RunsOut && walls.len() > 1 => Vec::new(),
            [w] if !held(w) && matches!(end, EndKind::OnEndFace | EndKind::RunsOut) => Vec::new(),
            walls => walls.iter().map(|w| w.reached).collect(),
        });
        if !matches!(&found, Ok(walls) if walls.is_empty()) {
            break;
        }
    }
    cx.scratch.note_charged(budget.uncounted());
    found
}

/// The walls that cover part of `pick`, refused as too large or as running into the material, from
/// an end where another edge runs on from it: the first such end's that has any. An end where none
/// does is cut on its end face, as at a corner refused there, and its wall is not built into.
///
/// # Errors
///
/// As [`covering`].
pub(crate) fn beside_refused(
    body: &Brep,
    ask: &BlendAsk,
    pick: EdgeId,
    cx: &mut Cx<'_>,
) -> Result<Vec<Reached>, InsertError> {
    let mut found = Vec::new();
    for v in body.edge(pick).into_iter().flat_map(scx_brep::Edge::ends) {
        if !runs_on(body, pick, v) {
            continue;
        }
        let mut budget = cx.budget();
        let walls = covering(body, ask, pick, v, &mut budget, cx);
        cx.scratch.note_charged(budget.uncounted());
        found.extend(walls?.iter().map(|w| w.reached));
        if !found.is_empty() {
            break;
        }
    }
    Ok(found)
}

#[cfg(test)]
mod tests;
