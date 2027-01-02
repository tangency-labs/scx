// Written for solidcorex. Apache-2.0.
//! Rounds of one radius on some edges of a convex part of plane faces, at the size where a ball
//! they meet in stands on a face they do not round, or where the balls of the rounded faces fill
//! them to a point or a segment (rows `PF8803`, `PF8908`): a cube's three edges at one corner
//! rounded by its side, an eighth of the ball; its uprights and its top's edges by half its side, a
//! pin with a half ball on it.
//!
//! **What is left.** Say the asked edges are every edge between two faces of a set `A`, and `B` is
//! the rest of the faces. The ball rolls on `A` alone, and `B` only ends the rounds: what is left is
//! what rounding those edges leaves of the part with `B` moved away, cut off again at `B`. Below
//! this size the rounds are built on the part itself. At it a round has no length left before its
//! end, or a rounded face has nothing left, and one by one the rounds have no body. With `B` moved
//! out they do, and `B` crosses the ball and the cylinders there square, or as the faces lean.
//!
//! **Read** ([`ahead`]) from the planes and the vertices before anything is planned. A net proved a plane is one, and is put on it. The radius
//! taken is the limit's own: the one whose ball at a corner of three faces of `A` has its centre on
//! a plane of `B`, or that fills `A` ([`filled`]). A size is the limit where it is within the edges'
//! accuracy of it: the size, not the centre, which may run along a plane it comes to slowly and be
//! near it over many sizes. That `A` is filled is held on the part with `B` moved out, by
//! [`ball_filled`]'s own reading at the size asked ([`longer`]).
//! Past it (past one face square to its edge by more than roundings: a corner's two passes build
//! that, row `PF5630`), and where `A` leaves the ball no room, this is not that blend: the usual refusal
//! names the size.
//!
//! **Built** ([`blend`]) as `R ∩ C`: `R` the rounds on the part with `B` moved out, by the usual rounds, or
//! where the balls fill `A` by [`ball_filled`] with the ends out there rounded too, clear of the
//! part; `C` the part with `A` moved out, so that no face of the two lies on another.
//!
//! The pin has neither: it refuses both as too large.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, Entity, FaceId, Operand, Origin};
use scx_local::{Motion, Moved};
use scx_num::budget::Budget;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{ExactRound, Section};

use crate::balance::nested;
use crate::ball_filled::{self, Lump, Under, filled, meet};
use crate::flat::{Flats, OnPlanes};
use crate::insert::{Blended, MadeBlend, MadeFace, RunOutWhy, project_cut, reported};
use crate::{BlendAsk, BlendOptions, InsertError, Size};

/// How far the faces are moved out, in radii: past the ball at the far end of a segment, which
/// is a radius within the moved face and a radius long, with a radius to spare.
const OUT: f64 = 3.0;

/// Two unit normals whose product is no larger than this are square to each other.
const SQUARE: f64 = 1.0e-9;

/// The rounds of a set of faces at their limit.
struct Ends {
    /// The faces the ball rolls on.
    rolled: Vec<FaceId>,
    /// The other faces, which end the rounds.
    sharp: Vec<FaceId>,
    /// The asked edges.
    asked: BTreeSet<EdgeId>,
    /// The size asked.
    size: f64,
    /// The limit's radius.
    radius: f64,
    /// Whether the balls fill the rolled faces: `R` is then a ball or a capsule.
    fills: bool,
    /// The faces that are nets proved planes, each with its plane: a net ends where it does and
    /// cannot be moved out, so those are put on their planes first.
    nets: OnPlanes,
}

/// The one radius every asked edge is rounded by, with those edges.
fn one_radius(asks: &[BlendAsk]) -> Option<(BTreeSet<EdgeId>, f64)> {
    let mut one: Option<f64> = None;
    let mut asked = BTreeSet::new();
    for a in asks {
        let (Size::Radius(r), Section::Circle) = (&a.size, a.section) else {
            return None;
        };
        if one.is_some_and(|o| o != r.mm()) {
            return None;
        }
        one = Some(r.mm());
        asked.extend(a.edges.iter().copied());
    }
    // a corner takes three
    one.filter(|_| asked.len() >= 3).map(|r| (asked, r))
}

/// The rounds `asks` at their limit (module docs); `None` for any other blend.
///
/// # Errors
///
/// A spent budget or a stop.
fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Ends>, InsertError> {
    let Some((asked, r)) = one_radius(asks) else {
        return Ok(None);
    };
    let mut solids = body.regions().filter(|r| r.is_solid());
    let (Some(region), None) = (solids.next(), solids.next()) else {
        return Ok(None);
    };
    let mut shells = region.shells();
    let (Some(shell), None) = (shells.next(), shells.next()) else {
        return Ok(None);
    };
    let faces: Vec<FaceId> = shell.faces().map(|(f, _)| f.id()).collect();
    // the faces beside the asked edges, and that no other edge lies between two of them
    let mut rolled: BTreeSet<FaceId> = BTreeSet::new();
    for &e in &asked {
        let Some(e) = body.edge(e) else {
            return Ok(None);
        };
        rolled.extend(e.fins().map(|f| f.face));
    }
    if rolled.len() >= faces.len() || !rolled.iter().all(|f| faces.contains(f)) {
        return Ok(None);
    }
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for f in &faces {
        let Some(f) = body.face(*f) else {
            return Ok(None);
        };
        edges.extend(f.uses().map(|u| u.edge().id()));
    }
    let mut lump = Lump {
        region: region.id(),
        planes: Vec::with_capacity(faces.len()),
        faces,
        edges,
        vertices: BTreeSet::new(),
        accuracy: 0.0,
    };
    for &e in &lump.edges {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        if !asked.contains(&e) && edge.fins().all(|f| rolled.contains(&f.face)) {
            return Ok(None);
        }
        lump.vertices.extend([edge.start().id(), edge.end().id()]);
        lump.accuracy = lump.accuracy.max(crate::chain::accuracy(body, edge));
    }
    // the corners: vertices of three faces, all rolled on
    let mut at: BTreeMap<_, BTreeSet<FaceId>> = BTreeMap::new();
    for &e in &lump.edges {
        let Some(edge) = body.edge(e) else { continue };
        for v in [edge.start().id(), edge.end().id()] {
            let beside = at.entry(v).or_default();
            beside.extend(edge.fins().map(|f| f.face));
        }
    }
    let corners: Vec<&BTreeSet<FaceId>> = at
        .values()
        .filter(|fs| fs.len() == 3 && fs.is_subset(&rolled))
        .collect();
    if corners.is_empty() {
        return Ok(None);
    }
    let (mut flats, mut nets) = (Flats::default(), OnPlanes::new());
    let mut planes: BTreeMap<FaceId, Under> = BTreeMap::new();
    let mut stand = Vec::with_capacity(lump.faces.len());
    for &f in &lump.faces {
        // only rounds that meet in a corner of one part cost work, as in `ball_filled`
        budget.charge(1)?;
        let Some(plane) = flats.plane(body, f, 0, budget, cx)? else {
            return Ok(None);
        };
        let Some(n) = flats.facing(body, f) else {
            return Ok(None);
        };
        let at = plane.frame().origin();
        let under = Under {
            n,
            d: n.dot(at.to_vec()),
        };
        stand.push((n, at));
        planes.insert(f, under);
        if body
            .face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
        {
            nets.push((f, Surface::Plane(plane)));
        }
    }
    let tol = lump.accuracy;
    let (on, off): (Vec<_>, Vec<_>) = planes.iter().partition(|(f, _)| rolled.contains(f));
    let moved = |q: &Under, by: f64| Under {
        n: q.n,
        d: q.d + by,
    };
    let mut limit: Option<f64> = None;
    // the faces a centre stands at, each with whether it is square to an edge there and passed
    let mut stood: BTreeMap<FaceId, bool> = BTreeMap::new();
    for corner in corners {
        let three: Vec<Under> = corner
            .iter()
            .filter_map(|f| planes.get(f).copied())
            .collect();
        let [a, b, c] = three[..] else {
            return Ok(None);
        };
        // the ball's centre runs from the vertex along a line as the radius grows
        let (Some(from), Some(to)) = (
            meet(a, b, c),
            meet(moved(&a, -r), moved(&b, -r), moved(&c, -r)),
        ) else {
            return Ok(None);
        };
        // the centre has its room under the other faces rolled on
        if on.iter().any(|(_, q)| q.over(to) > tol - r) {
            return Ok(None);
        }
        for (f, q) in &off {
            let over = q.over(to);
            if over > tol {
                return Ok(None);
            }
            if over >= -tol {
                // how fast it comes to the plane, a length of radius
                let rate = (over - q.over(from)) / r;
                let noise = 64.0 * f64::EPSILON * (q.d.abs() + to.to_vec().length() + r);
                // the size is the limit where the limit is within the tolerance of it, whatever
                // rounding does to the two readings; no such rate is no limit that can be told
                let slowest = rate - 2.0 * noise / r;
                if slowest.is_nan() || slowest <= 0.0 || (over.abs() + noise) / slowest > tol {
                    return Ok(None);
                }
                let square = three
                    .iter()
                    .filter(|p| p.n.dot(q.n).abs() <= SQUARE)
                    .count()
                    == 2;
                *stood.entry(**f).or_default() |= square && over > noise;
                let own = r - over / rate;
                limit = Some(limit.map_or(own, |l| l.min(own)));
            }
        }
    }
    // what the balls leave of the faces rolled on alone
    let out: Vec<Under> = on
        .iter()
        .map(|(_, q)| moved(q, 0.0))
        .chain(off.iter().map(|(_, q)| moved(q, OUT * r)))
        .collect();
    let roomy = roomy(body, &lump, (&out, on.len()), r, tol);
    if roomy && limit.is_none() {
        return Ok(None);
    }
    // the part is convex: every face against every corner, so only where a limit may be near
    for (n, at) in stand {
        budget.charge(1)?;
        cx.stop.check()?;
        if Under::holding(body, &lump, n, at).is_none() {
            return Ok(None);
        }
    }
    let fill = if roomy {
        None
    } else {
        filled(&out, r, tol, budget, cx.stop)?.map(ball_filled::Filled::radius)
    };
    let fills = fill.is_some();
    // past one face square to its edge the two passes of a short upright's corner run the
    // rounds on and cut them there at the size asked (row `PF5630`)
    if !fills && stood.len() == 1 && stood.values().all(|&past| past) {
        return Ok(None);
    }
    let Some(radius) = fill.or(limit) else {
        return Ok(None);
    };
    Ok(Some(Ends {
        rolled: on.iter().map(|(f, _)| **f).collect(),
        sharp: off.iter().map(|(f, _)| **f).collect(),
        asked,
        size: r,
        radius,
        fills,
        nets,
    }))
}

/// Whether a ball of radius `r` has room to move every way under `planes`, so that it does not fill
/// them: shown by one point deeper than `r`, the middle of the part's corners or one farther from the
/// faces that stay (the first `stay` of `planes`; the others are moved out). Nothing is said where neither is so deep.
fn roomy(body: &Brep, lump: &Lump, (planes, stay): (&[Under], usize), r: f64, tol: f64) -> bool {
    let points: Vec<Point3> = lump
        .vertices
        .iter()
        .filter_map(|v| body.vertex(*v))
        .map(scx_brep::Vertex::point)
        .collect();
    let Some(&from) = points.first() else {
        return false;
    };
    #[allow(clippy::cast_precision_loss)] // a count of corners, exact
    let n = points.len() as f64;
    let sum = points
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, p| s + (*p - from));
    let middle = from + sum * (1.0 / n);
    let away = planes
        .iter()
        .take(stay)
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, q| s - q.n);
    let away = away * (0.5 * OUT * r / away.length().max(1.0));
    [middle, middle + away]
        .into_iter()
        .any(|p| planes.iter().all(|q| -q.over(p) > r + 4.0 * tol))
}

/// The step's failure `cause`, on the rounds of `edge`; a stop or a spent budget as itself.
fn failed(edge: EdgeId, cause: RunOutWhy, cx: &Cx<'_>) -> InsertError {
    if crate::carry_on::stops(cause.kind()) {
        return crate::carry_on::stopped(cause.kind(), cx);
    }
    InsertError::BallEnds {
        edge,
        cause: Box::new(cause),
    }
}

/// The part with the faces that end the rounds moved out.
struct Longer {
    /// The part.
    made: Done<Moved>,
    /// Where the balls fill the rolled faces, every edge of it asked at the size asked.
    all: Option<Vec<BlendAsk>>,
}

/// That part for `found`. `None` where the balls were read to fill the rolled faces and do not on
/// it, as [`ball_filled`] reads it with every edge rounded at the size asked.
///
/// # Errors
///
/// [`InsertError::BallEnds`] with that of a face not moved; a spent budget or a stop.
fn longer(
    body: &Brep,
    asks: &[BlendAsk],
    found: &Ends,
    cx: &mut Cx<'_>,
) -> Result<Option<Longer>, InsertError> {
    let (Some(&edge), Some(first)) = (found.asked.first(), asks.first()) else {
        return Ok(None);
    };
    let by = Motion::Offset(Length::from_mm(OUT * found.radius));
    let made = scx_local::move_faces_alone(body, &found.sharp, by, cx)
        .map_err(|e| failed(edge, e.into(), cx))?;
    if !found.fills {
        return Ok(Some(Longer { made, all: None }));
    }
    // out there two of the faces rolled on may meet that did not on the part: a round between
    // them could reach into it
    let met = made.body.edges().any(|e| {
        !found.asked.contains(&e.id()) && e.fins().all(|f| found.rolled.contains(&f.face))
    });
    if met {
        return Ok(None);
    }
    let all = vec![BlendAsk {
        edges: made.body.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(Length::from_mm(found.size)),
        section: first.section,
    }];
    let mut budget = cx.budget();
    let read = ball_filled::ahead(&made.body, &all, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.uncounted());
    Ok(read?.is_some().then_some(Longer {
        made,
        all: Some(all),
    }))
}

/// Whether at `size` in place of their own the rounds `asks` are built here: a refusal of larger
/// ones names it as it is.
///
/// # Errors
///
/// As [`ahead`].
pub(crate) fn at_limit(
    body: &Brep,
    asks: &[BlendAsk],
    size: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let sized = ball_filled::sized(asks, size);
    let Some(mut found) = ahead(body, &sized, budget, cx)? else {
        return Ok(false);
    };
    if !found.fills {
        return Ok(true);
    }
    // the balls fill the rolled faces only where the longer part says so too, as in [`blend`]
    let mut flat = None;
    if !found.nets.is_empty() {
        let tol = cx.doc.resolution().approx().mm();
        match crate::flat::flatten(body, &found.nets, tol, cx) {
            Ok((on, _)) => {
                let Some(again) = ahead(&on, &sized, budget, cx)? else {
                    return Ok(false);
                };
                (found, flat) = (again, Some(on));
            }
            Err(e) if crate::carry_on::stops(e.kind()) => {
                return Err(crate::carry_on::stopped(e.kind(), cx));
            }
            Err(_) => return Ok(false),
        }
    }
    match longer(flat.as_ref().unwrap_or(body), &sized, &found, cx) {
        Ok(made) => Ok(made.is_some()),
        Err(e) if crate::carry_on::stops(e.kind()) => Err(e),
        Err(_) => Ok(false),
    }
}

/// The rounds `asks` at the size where their balls end at faces not rounded (module docs);
/// `None` for any other blend.
///
/// # Errors
///
/// A spent budget or a stop; the cause of the rounds on the longer part, or
/// [`InsertError::BallEnds`] with that of a face not moved or the Boolean.
// perf: PF8803, PF8908: two moves of faces, the rounds on the larger part and one Boolean, where
// the usual route refuses; for any other rounds that meet in a corner of a convex part, a read of
// its planes
pub(crate) fn blend(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let mut budget = cx.budget();
    let found = ahead(body, asks, &mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    let Some(found) = found? else {
        return Ok(None);
    };
    let Some(&edge) = found.asked.first() else {
        return Ok(None);
    };
    if !found.nets.is_empty() {
        let tol = cx.doc.resolution().approx().mm();
        let (flat, first) = crate::flat::flatten(body, &found.nets, tol, cx)
            .map_err(|e| failed(edge, e.into(), cx))?;
        // read again on the planes, where the nets' own bounds are gone
        let Some(blended) = blend(&flat, asks, opts, cx)? else {
            return Ok(None);
        };
        let Blended {
            done,
            made,
            corners,
            ends: _,
        } = blended;
        let corners = crate::made_corner::traced(corners, &first);
        let changes = first.then(done.changes, &done.body, |o| o);
        return Ok(Some(Blended::new(
            Done::new(done.body, changes, done.report),
            made,
            corners,
        )));
    }
    let Some(Longer { made: long, all }) = longer(body, asks, &found, cx)? else {
        return Ok(None);
    };
    let by = Motion::Offset(Length::from_mm(OUT * found.radius));
    let wide = scx_local::move_faces_alone(body, &found.rolled, by, cx)
        .map_err(|e| failed(edge, e.into(), cx))?;
    let rounds = if let Some(all) = all {
        let Some(made) = ball_filled::blend(&long.body, &all, cx)? else {
            return Ok(None);
        };
        made
    } else {
        // the faces and edges of the longer part are the part's own: its cause is this one's
        let asks = ball_filled::sized(asks, found.radius);
        crate::insert::blend_asked(&long.body, &asks, opts, crate::plan::Earlier::default(), cx)?
    };
    let cut = nested(&mut cx.budget(), cx, |cx| {
        boolean(&wide.body, &rounds.done.body, BooleanOp::Intersect, cx)
            .map_err(|e| failed(edge, e.into(), cx))
    })?;
    let work = [
        long.report.work,
        wide.report.work,
        rounds.done.report.work,
        cut.report.work,
    ]
    .into_iter()
    .sum();
    let tool = Operand::from_raw(1);
    let (mapped, made, corners) = project_cut(&wide.body, &rounds, &cut, |e: Entity| {
        vec![Origin::Operand(tool, e)]
    });
    let corners = crate::made_corner::traced(corners, &long.changes);
    let made = named(body, asks, &made, &found, &cut.body);
    let changes = wide.changes.then(mapped, &cut.body, |o| o);
    let report = reported(&cut.body, work);
    Ok(Some(Blended::new(
        Done::new(cut.body, changes, report),
        made,
        corners,
    )))
}

/// The made faces `made` of the rounds on the longer part, cut to `out`, as the rounds `asks` of
/// `body`: each under its edge's own ask, and none of an edge not asked (the longer part's ends).
/// An edge whose round has no length left at this size names none, as at any corner. Where that is
/// every asked edge, only balls are left of the rounds, and each names the one it ends in, the one
/// nearest its middle: rounds that made a face never name none (row `PF9473`).
fn named(
    body: &Brep,
    asks: &[BlendAsk],
    made: &[MadeFace],
    found: &Ends,
    out: &Brep,
) -> Vec<MadeFace> {
    let edges = || {
        asks.iter()
            .enumerate()
            .flat_map(|(ask, a)| a.edges.iter().map(move |&edge| (ask, edge)))
            .enumerate()
    };
    let named: Vec<MadeFace> = edges()
        .flat_map(|(chain, (ask, edge))| {
            let mine = made.iter().filter(move |m| m.edge == edge);
            mine.map(move |m| MadeFace {
                chain,
                ask,
                ..m.clone()
            })
        })
        .collect();
    if !named.is_empty() {
        return named;
    }
    let balls: Vec<(FaceId, scx_surface::Sphere)> = out
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Sphere(s) => Some((f.id(), *s)),
            _ => None,
        })
        .collect();
    let size = scx_surface::blend::Size::Constant(Length::from_mm(found.radius));
    edges()
        .filter_map(|(chain, (ask, edge))| {
            let e = body.edge(edge)?;
            let (p, q) = (e.start().point(), e.end().point());
            let middle = p + (q - p) * 0.5;
            let far = |s: &scx_surface::Sphere| (s.frame().origin() - middle).length();
            let (face, s) = balls
                .iter()
                .min_by(|a, b| far(&a.1).total_cmp(&far(&b.1)))?;
            Some(MadeFace {
                wedge: None,
                face: *face,
                edge,
                chain,
                ask,
                blend: MadeBlend::Filled {
                    round: ExactRound::Sphere(*s),
                    size: size.clone(),
                },
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    /// A bar 200 m long, its sides widening by 3e-11 a length, every edge but the slanted cap's
    /// rounded 4.5e-6 past half its height: the corners that can be told propose one ball at the far end,
    /// of the limit's radius. At the size asked no centre has room and any bound would hold; read at
    /// the smaller of the two the longer part has them all along, and the ball is declined.
    #[test]
    fn a_ball_is_held_to_the_longer_part_at_the_size_asked() {
        let k = 3e-11;
        let on = |side: f64| {
            let x = (0.6 * side * 10.0 - 80_010.0) / (0.8 - 0.6 * side * k);
            Point2::new(x, side * (10.0 + k * x))
        };
        let far = |side: f64| Point2::new(100_010.0, side * (10.0 + k * 100_010.0));
        let at = [on(-1.0), far(-1.0), far(1.0), on(1.0)];
        let sides = (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect();
        let doc = scx_brep::Document::default();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let frame = scx_num::frame::Frame::new(Point3::new(0.0, 0.0, -10.0), Vec3::Z, Vec3::X);
        let up = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
        let bar = scx_make::extrude(&region, &frame.unwrap(), up, &mut cx)
            .unwrap()
            .body;
        let cap = |e: &scx_brep::Edge<'_>| e.start().point().x.max(e.end().point().x) < 0.0;
        let asks = [BlendAsk {
            edges: bar
                .edges()
                .filter(|e| !cap(e))
                .map(scx_brep::Edge::id)
                .collect(),
            size: Size::Radius(Length::from_mm(10.000_004_5)),
            section: Section::Circle,
        }];
        assert_eq!(asks[0].edges.len(), 8);
        let mut budget = Budget::new(10_000_000);
        let found = ahead(&bar, &asks, &mut budget, &cx).unwrap().unwrap();
        assert!(found.fills && found.radius < found.size, "{}", found.radius);
        assert!(longer(&bar, &asks, &found, &mut cx).unwrap().is_none());
    }
}
