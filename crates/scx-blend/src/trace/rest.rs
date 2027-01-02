// Written for solidcorex. Apache-2.0.
//! A rail that rests on another edge of its face (row PF835): the round is exactly as wide
//! as the face there, so what is left of the face beyond the rail has no width.
//!
//! Which side of the edge such a rail's first foot falls on is rounding. Traced on, it draws
//! a second edge on top of the one it rests on, and the face keeps a strip of no width
//! between the two. So the round is read as off the face ([`TraceError::StartsOutside`]),
//! as it is where the foot falls outside, and the roll-over or the crease trim ends it on
//! the edge.
//!
//! A face that the rail uses up, with nothing left beside it either, is not read so: the
//! blend takes such a face whole. Except where another asked edge of the face meets the
//! rail's own edge at a vertex (row `PF2782`: a block's front edge rounded at the block's
//! height with the upright at its corner): the other round stands on the face too, and their
//! corner, a mitre, has no room on a face of no width (the upright's rail there would have
//! none). The round is read as off the face, as just past that size, so the two build the
//! same body on either side of it (the two single rounds' `A ∩ B`). So too where an asked
//! edge off the face ends at one of the face's far vertices (row `PF3151`: the block's floor
//! front edge at its height with the left face's top edge): that round ends on the face, and
//! its end there has no room either; and where the face's own far edge is asked along the
//! rail's whole length (row `PF3185`: the floor front edge at the height with the top front
//! edge), whose round has no face to stand on. A far edge over only part of the rail (the
//! upper edge of a stepped front) leaves the rest of the face beside it, and does not count.
//! A face that runs on past the rail's ends along the edge is not used up, however narrow
//! across (row `PF989`: an L-shaped face, the wall's front above the base's). Except on the
//! edge's side of an end face that is not square to it (row `PF3272`: a notch's wall beside
//! a floor round that cut into the notch's floor, rounded at the wall's height): the end face
//! cuts the round there, so that part of the face is the round's too ([`used_up`]), as far
//! as the trace runs on past the vertex (a face running on further beside a slanted end face
//! can keep its part past the round's square end: the review fix of `PF3272`).
//!
//! A rail that touches a curved edge of its face where the edge bends into the face (row
//! `PF1891`: a fin whose far side is a cylinder, rounded at exactly its thickness) is read
//! the same way: past the touch, where the edge is within the zone of the rail, the face
//! beyond the rail has no width, and elsewhere the rail is off the face. The pin rolls such
//! a rail fully over (`process_full_roll_over`). Only a touch at the first station (the
//! edge's middle) is read here; one elsewhere along the rail is not.
//!
//! Read for a straight edge and its rail on a plane, against the plane's other edges, within
//! the model's zone. A circular rail on a circular edge is read on a cylinder alone, for the turn
//! about a plate's square upright at the plate's thickness (row `PF14138`, [`inward_round`]): where
//! the wall ends at the height of the foot at the arc's middle, to within rounding, the feet are held
//! on the wall, as on a plane taken whole. Only on an open arc.
//!
//! Only on a plane: the crease trim that then ends the round does not build it on a NURBS
//! face (`blend_unrolled`), where the insert makes the rail and the edge one instead
//! (`Insert::rest_on_edges`, row `PF6447`). The insert does not take the planes' cases over
//! either: a chamfer or round resting all along its face's far edge leaves it a strip on
//! itself (88 `PF6447` as built). Where both build, they build the same body
//! (`tests/rail_rests_on_edge.rs`).

use scx_brep::EdgeShape;
use scx_curve::circle_gap::conic_range;
use scx_curve::{Circle, Curve, CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::tol::zone_reach_3d;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{NEAR, Surface, SurfaceError};

use super::Tracer;
use crate::TraceError;
use crate::asked_rail::{self, Asked, Built};
use crate::chain::tangent;
use crate::far_edge::{Left, Wedge};
use crate::flat::{Halt, line_of};

/// What [`rests`] reads of a round's two rails.
#[derive(Default)]
pub(super) struct Rest {
    /// The support whose rail rests on another edge of its face, so the round is off it.
    pub(super) off: Option<usize>,
    /// Per support, the step in its face's parameters from the rail in across the face, where
    /// the round takes the face whole and its rail is on it ([`Left::on_face`]): past the
    /// rounding of a foot's place, so a foot moved by it is told on the face
    /// ([`Tracer::inward`]). Nothing elsewhere.
    pub(super) inward: [Vec2; 2],
}

/// The support (0 or 1) whose rail, through `feet` at the edge's middle, lies within the
/// zone of another sharp straight edge of its face over a length more than the zone, or
/// touches a sharp curved edge of its face bending into the face ([`touches`]). `runs_to`:
/// the points on the spine the trace runs on to past the edge's start and end ([`used_up`]).
/// `size` is the ask's: at the zone it decides, as in the insert ([`asked_rail::stands`]).
///
/// The stretch is the part of the rail that the other edge runs beside; past the end of either
/// there is nothing to rest on. Both are straight, so their distance over the stretch is
/// largest at one of its two ends, and the two ends decide it.
#[allow(clippy::too_many_arguments)]
pub(super) fn rests(
    tracer: &Tracer<'_>,
    size: &crate::Size,
    middle: &crate::chain::Reading,
    feet: [Point3; 2],
    rims: &crate::closed::Rims<'_>,
    runs_to: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rest, TraceError> {
    let mut rest = Rest::default();
    let body = tracer.body;
    let zone = body.resolution().zone().mm();
    let (curve, [ta, tb]) = tracer.edge.curve(body)?;
    let Some(interval) = Extent1d::new(ta, tb) else {
        return Ok(rest);
    };
    let Some((_, d)) = line_of(curve, interval, tracer.tol) else {
        let ends = tracer.edge.ends(body)?;
        if let Curve::Circle(arc) = curve
            && ends[0] != ends[1]
        {
            // a unit for each support, the first of its wall's uses with it
            budget.charge(2)?;
            // a ball as large as the arc turns in place: its rail on the other face is one point
            let axis = arc.frame().z().as_vec();
            let off = |p: Point3| (p - arc.frame().origin()).cross(axis).length();
            let turns = feet.iter().all(|&p| off(p) > zone);
            for (k, (face, foot)) in tracer.faces.iter().zip(feet).enumerate() {
                if let (true, Some(f), Some(false), Some(slot)) = (
                    turns,
                    body.face(*face),
                    tracer.past.get(k),
                    rest.inward.get_mut(k),
                ) {
                    let wall = (f.surface(), f.uses());
                    *slot =
                        inward_round(body, wall, arc, [middle.p, foot], tracer.tol, budget, stop)?;
                }
            }
        }
        return Ok(rest);
    };
    let [from, to] = [ta, tb].map(|t| (curve.point(t) - middle.p).dot(d));
    let runs = runs_to.map(|p| (p - middle.p).dot(d));
    for (k, (face, foot)) in tracer.faces.iter().zip(feet).enumerate() {
        let Some(f) = body.face(*face) else {
            continue;
        };
        if tracer.past.get(k) != Some(&false) || !matches!(f.surface(), Surface::Plane(_)) {
            continue;
        }
        // a face that ends at the rail all over, across it and along it, is used up, and the
        // blend takes it whole
        let over = foot - middle.p;
        let used_within = |near: f64, budget: &mut Budget| {
            used_up(
                tracer,
                &f,
                middle.p,
                (over, d),
                [from, to],
                runs,
                near,
                budget,
                stop,
            )
        };
        // row PF2782: another asked edge of the face at one of this edge's vertices; row
        // PF3151: or an asked edge off the face at one of the face's other vertices, whose
        // round ends on the face; row PF3185: or the face's own edge there (its far edge)
        let ends = tracer.edge.ends(body)?;
        let meets_asked = || {
            f.uses().any(|u| {
                let Some(e) = body.edge(u.record().edge) else {
                    return false;
                };
                e.ends().iter().filter_map(|v| body.vertex(*v)).any(|v| {
                    v.edges().any(|o| {
                        let x = o.id();
                        let at_end = ends.contains(&v.id());
                        let of_face = f.uses().any(|w| w.record().edge == x);
                        // row PF3185: the face's own far edge counts only where it runs the
                        // rail's whole length (its ends, read along the rail, reach both of
                        // the rail's within the zone), so the rail rests on it all along; a
                        // far edge over part of the rail (a stepped face's upper edge) does not
                        let covers = || {
                            let [p, q] =
                                [o.start(), o.end()].map(|w| (w.point() - middle.p).dot(d));
                            p.min(q) <= from.min(to) + zone && p.max(q) >= from.max(to) - zone
                        };
                        // of the face at this edge's vertex, or off the face at another, or
                        // the face's own far edge along the whole rail
                        !tracer.edge.covers(x)
                            && rims.is_asked(x)
                            && (at_end == of_face || (of_face && !at_end && covers()))
                    })
                })
            })
        };
        // row PF3138: a face the rail leaves a strip narrower than the reach at which the
        // insert makes two new vertices one ([`crate::insert::vertex_reach`], before the runs'
        // fit bound), but wider than the zone, is used up too where another asked edge meets
        // it as above: the insert would make the strip's ends one vertex (row `BL33`) and its
        // short side, the other round's rail, a loop closed on one point with nothing to take
        // its place (row `PF3177`'s `Consumed`). Read off, the crease trim builds the two
        // rounds' `A ∩ B`, the strip with it, as within the zone and past the face. A face
        // not used up keeps the zone. Read at the reach first, which holds wherever the zone
        // does, so a face not used up is read once, as before.
        let reach = crate::insert::vertex_reach(tracer.tol, 0.0).max(zone);
        let mut near = zone;
        let used_up = if !used_within(reach, budget)? {
            false
        } else if reach <= zone || used_within(zone, budget)? {
            true
        } else if meets_asked() {
            near = reach;
            true
        } else {
            false
        };
        if used_up && !meets_asked() {
            if let Some(slot) = rest.inward.get_mut(k)
                && let Some(l) = far_side(tracer, &f, middle.p, over).filter(|l| l.on_face())
            {
                *slot = inward(&f, foot, over, l.slack);
            }
            continue;
        }
        for u in f.uses() {
            let x = u.record().edge;
            let Some(EdgeShape::Curve { curve, interval }) =
                body.edge(x).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            if tracer.edge.covers(x) {
                continue;
            }
            let beside = if line_of(curve, *interval, tracer.tol).is_some() {
                // where the two run side by side, along the rail from its foot
                let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t) - foot);
                let (p, q) = (a.dot(d), b.dot(d));
                let (lo, hi) = (p.min(q).max(from), p.max(q).min(to));
                let off = |s: f64| (a + (b - a) * ((s - p) / (q - p)) - d * s).length();
                let measured = off(lo).max(off(hi));
                // the part of the edge the rail runs beside, on the edge's parameter, which a
                // line runs along evenly
                let on = |s: f64| interval.min() + interval.length() * ((s - p) / (q - p));
                let run = Extent1d::new(on(lo).min(on(hi)), on(lo).max(on(hi)))
                    .filter(|_| curve.as_line().is_some());
                let asked = if let (Some(run), Ok(own)) = (run, tracer.edge.single())
                    && hi - lo > zone
                    && near == zone
                    && measured <= zone * (1.0 + NEAR)
                {
                    asked_rail::stands(
                        body,
                        (own, *face),
                        size,
                        Built::Foot(foot),
                        (curve, run),
                        budget,
                        stop,
                    )
                    .map_err(|h| match h {
                        Halt::Exhausted(e) => TraceError::Exhausted(e),
                        Halt::Stopped => TraceError::Stopped,
                    })?
                } else {
                    None
                };
                hi - lo > zone
                    && match asked {
                        Some(Asked::Within) => true,
                        // a face used up to within the reach is off it all the same (PF3138)
                        Some(Asked::Past) => used_up && measured <= reach,
                        // the insert asks again, and refuses what it cannot settle
                        Some(Asked::Open(_)) | None => measured <= near,
                    }
            } else {
                touches(
                    curve,
                    *interval,
                    foot,
                    d,
                    middle.p - foot,
                    zone,
                    budget,
                    stop,
                )?
            };
            if !beside {
                continue;
            }
            // the rail is a line at that distance only where the wedge holds along the edge,
            // and across a smooth edge the round rolls on
            let mut holds = !tangent(body, x, tracer.scale, budget, stop)?;
            for t in [ta, tb] {
                budget.charge(1)?;
                let end = tracer.edge.read(body, t, budget, stop)?;
                for (n, m) in end.n.iter().zip(middle.n) {
                    holds &= n.cross(m).length() * (foot - middle.p).length()
                        <= zone * n.length() * m.length();
                }
            }
            if holds {
                rest.off = Some(k);
                return Ok(rest);
            }
        }
    }
    Ok(rest)
}

/// Whether the plane face `f` ends at the rail all over, across it and along it, so the blend
/// takes it whole ([`rests`]): every point of its boundary lies between the edge's line
/// (through `middle`) and the rail (`over` from it, across), within the zone on the edge's
/// side and within `near` (the zone, or the insert's vertex reach: row `PF3138`) past the
/// rail, and along `d` within the edge's span `[from, to]` (read from `middle`), within the
/// zone. A line's
/// vertices bound it; another edge is bounded by its enclosure across, and only an edge of
/// an end face (below) is taken so.
///
/// Row `PF3272`: where the end face at one of the edge's vertices is not square to it (a
/// floor front round cutting into a notch's floor beside the notch's wall), the face may run
/// a little past that vertex along the edge, between the end face and the next face on. That
/// part is the round's too: the end face cuts the round there, and its cut runs across the
/// face on the round's side. So a vertex past the span counts as within it where it lies on
/// the edge's side (within the zone) of the tangent plane at that vertex of each end face
/// there (a face at the vertex that is neither of the edge's), as every point of the face
/// along the edge before the vertex does; and an edge of such an end face counts as
/// bounded by its vertices along. A face that runs on past the vertex the other way, behind
/// an end face (row `PF989`'s L-shaped face, a stepped front), is not used up.
///
/// The round takes such a part only as far as it runs on past the vertex: the trace marches
/// no further than `runs` (read along `d` from `middle`, the run past the start and past the
/// end: the WR-609 reach, a join's or an arc's closing limit), so a part of the face beyond
/// that is not known to be the round's, and the face is read as main reads it (the round off
/// it, row `PF835`). A prism's front face running 42 past the edge beside a slanted end face,
/// rounded at the face's width, keeps its part above the round's square end there; read as
/// used up, it kept a strip of no width beside the rail. So a vertex past the span counts
/// only within `runs` (within the zone), and so does an end face's edge that is not a line,
/// by its enclosure along.
#[allow(clippy::too_many_arguments)]
fn used_up(
    tracer: &Tracer<'_>,
    f: &scx_brep::Face<'_>,
    middle: Point3,
    (over, d): (Vec3, Vec3),
    [from, to]: [f64; 2],
    runs: [f64; 2],
    near: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let body = tracer.body;
    let zone = body.resolution().zone().mm();
    let width = over.length();
    // within the strip across, its limits a zone wide or more, to the rounding of a place
    let strip = (width + near + gamma(8) * (largest(middle) + width)) * width;
    let across = |q: f64| q >= -zone * width && q <= strip;
    let along = from - zone..=to + zone;
    // as far as the trace runs on past either end
    let reach = runs[0].min(runs[1]).min(from) - zone..=runs[0].max(runs[1]).max(to) + zone;
    let Ok(outer) = tracer.edge.ends(body) else {
        return Ok(false);
    };
    // the end faces at each of the edge's vertices: its faces at the vertex, less the edge's
    // (read only where an edge is not a line or a vertex is past the span)
    let ends = std::cell::OnceCell::new();
    let ends = || ends.get_or_init(|| end_faces(body, outer, tracer.faces, middle, d));
    let is_end_face = |g: scx_brep::FaceId| ends().iter().any(|(.., fs)| fs.contains(&g));
    // row PF6353: the edges that must be of the face's side past a vertex ([`end_sides`]), read
    // only once the whole boundary is found within the strip
    let mut curved = Vec::new();
    let mut past = Vec::new();
    for u in f.uses() {
        let Some(e) = body.edge(u.record().edge) else {
            return Ok(false);
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(false);
        };
        if line_of(curve, *interval, tracer.tol).is_none() {
            // an edge that is not a line: one shared with an end face, or of the end's side
            // (row PF6353), its enclosure across within the strip
            if !e.fins().any(|fin| is_end_face(fin.face)) {
                curved.push(e.id());
            }
            // within the strip across and within the run along
            let bounds = [
                (over, [-zone * width, strip]),
                (d, [*reach.start(), *reach.end()]),
            ];
            if !told_within(
                [tracer.edge.named(), e.id()],
                curve,
                *interval,
                middle,
                bounds,
                budget,
            )? {
                return Ok(false);
            }
        }
        for v in [e.start(), e.end()] {
            let h = (v.point() - middle).dot(over);
            let s = (v.point() - middle).dot(d);
            if !across(h) {
                return Ok(false);
            }
            if !reach.contains(&s) {
                return Ok(false);
            }
            if !along.contains(&s) {
                past.push((v.id(), v.point(), s));
            }
        }
    }
    if curved.is_empty() && past.is_empty() {
        return Ok(true);
    }
    // the rail on the face, not past it (row PF6353)
    let sides = if far_side(tracer, f, middle, over).is_some_and(Left::on_face) {
        end_sides(tracer, f.id(), budget, stop)?
    } else {
        Vec::new()
    };
    let in_sides = |x: scx_brep::EdgeId| sides.contains(&x);
    if !curved.into_iter().all(in_sides) {
        return Ok(false);
    }
    // a vertex past the span: on the edge's side of each end face at the vertex of that side,
    // or on the end's side (row PF6353)
    for (v, p, s) in past {
        if body
            .vertex(v)
            .is_some_and(|v| v.edges().any(|x| in_sides(x.id())))
        {
            continue;
        }
        let near = ends()
            .iter()
            .min_by(|a, b| (a.1 - s).abs().total_cmp(&(b.1 - s).abs()));
        let Some((at, _, faces)) = near else {
            return Ok(false);
        };
        if faces.is_empty() {
            return Ok(false);
        }
        for g in faces {
            let Some(n) = tangent_normal(body, *g, *at, budget, stop)? else {
                return Ok(false);
            };
            // the edge's side: where the edge's middle lies
            let side = n.dot(middle - *at);
            let off = n.dot(p - *at);
            if !(off * side.signum() >= -zone * n.length()) || side.abs() <= zone * n.length() {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The largest coordinate of `p`.
fn largest(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// Row `PF6353`: what plane face `f` has left past the blend's rail (`over` from the edge's line
/// through `middle`) at its farthest vertex across ([`Wedge::left`]): read in the section, before
/// the rail's foot is placed in the model's coordinates. `None` for a blend of no constant
/// offsets ([`crate::far_edge::offsets`]), or where the two are too near to tell and the rail is
/// not proved a line.
fn far_side(
    tracer: &Tracer<'_>,
    f: &scx_brep::Face<'_>,
    middle: Point3,
    over: Vec3,
) -> Option<Left> {
    crate::far_edge::offsets(&tracer.blend)?;
    let w = f
        .uses()
        .filter_map(|u| tracer.body.edge(u.record().edge))
        .flat_map(|e| [e.start().point(), e.end().point()])
        .max_by(|a, b| (*a - middle).dot(over).total_cmp(&(*b - middle).dot(over)))?;
    // perf: the exact read only where the plain one, to far more than its rounding, does not tell
    let width = over.length();
    let plain = (w - middle).dot(over) / width - width;
    let size = largest(middle).max(largest(w)) + width;
    let sure = gamma(64) * size;
    if plain.abs() > sure {
        return Some(Left {
            depth: Ivl::new(plain - sure, plain + sure),
            slack: 0.0,
            reaches: plain > 0.0,
        });
    }
    let j = tracer.faces.iter().position(|&g| g == f.id())?;
    Some(Wedge::of(&tracer.blend, j, over)?.left(w))
}

/// The step in plane face `f`'s parameters against `over`, across the face from the rail's `foot`
/// back to the edge, longer than a foot's place is rounded by there: the stored coordinates'
/// own `slack` and a few roundings of the parameters along the step.
fn inward(f: &scx_brep::Face<'_>, foot: Point3, over: Vec3, slack: f64) -> Vec2 {
    let (Surface::Plane(p), Some(u)) = (f.surface(), over.normalized()) else {
        return Vec2::default();
    };
    let from = foot - p.frame().origin();
    let [x, y] = [*p.frame().x(), *p.frame().y()];
    let [a, b] = [u.dot(x), u.dot(y)];
    let by = 4.0 * slack + gamma(8) * ((a * from.dot(x)).abs() + (b * from.dot(y)).abs());
    Vec2::new(-a * by, -b * by)
}

/// The uses [`inward_round`] reads for one unit and one look at the stop.
const USES: usize = 16;

/// Row `PF14138`: [`inward`] on a cylinder wall about the arc's own axis, for the turn of a plate's
/// corner at a square upright rounded by the plate's thickness: the rail runs along the wall's far
/// edge, and the side of it a foot falls on is rounding, which read as an exit cut the rail off short
/// of its end. `at` is the arc's middle and the rail's foot there. Nothing unless every edge of the
/// wall lies at the arc's height, at the foot's or runs straight from one to the other, each to within
/// rounding. Where the other support is a plane along the arc, as a square plate's top is, the rail
/// keeps the foot's height, so no part of it is farther from the far edge than that. Another support
/// may carry the rail away from that height between its ends, and the wall's edges do not tell so. The
/// step, a twentieth of `tol` at most, moves only the place a foot's side is asked at, never the rail.
///
/// The wall's `uses` are paid for [`USES`] at a time before they are read, the first of them by the
/// caller's unit for the support.
///
/// # Errors
///
/// A spent budget and a stop.
fn inward_round<'a>(
    body: &scx_brep::Brep,
    (wall, uses): (&Surface, impl Iterator<Item = scx_brep::Use<'a>>),
    arc: &Circle,
    at: [Point3; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec2, TraceError> {
    let Surface::Cylinder(wall) = wall else {
        return Ok(Vec2::default());
    };
    let (o, axis) = (wall.frame().origin(), wall.frame().z().as_vec());
    let height = |p: Point3| (p - o).dot(axis);
    let [near, far] = at.map(height);
    let size = at.iter().fold(largest(o), |m: f64, p| m.max(largest(*p))) + wall.radius().mm();
    let rounding = gamma(64) * size;
    let by = 8.0 * rounding;
    // a circle's points leave its height by its radius times its lean
    let level = |c: &Circle| {
        let lean = c.frame().z().as_vec().cross(axis).length() * c.radius().mm();
        (lean <= rounding).then(|| height(c.frame().origin()))
    };
    let on = |h: f64, to: f64| (h - to).abs() <= rounding;
    if !(by < 0.05 * tol && level(arc).is_some_and(|h| on(h, near))) {
        return Ok(Vec2::default());
    }
    let bounds = |x: scx_brep::EdgeId| {
        let Some(e) = body.edge(x) else {
            return false;
        };
        match e.shape() {
            EdgeShape::Curve { curve, .. } => match curve {
                Curve::Circle(c) => level(c).is_some_and(|h| on(h, near) || on(h, far)),
                Curve::Line(_) => [e.start(), e.end()]
                    .map(|v| height(v.point()))
                    .iter()
                    .all(|&h| on(h, near) || on(h, far)),
                _ => false,
            },
            EdgeShape::Collapsed => false,
        }
    };
    for (k, u) in uses.enumerate() {
        if k % USES == 0 {
            budget.charge(u64::from(k > 0))?;
            stop.check()?;
        }
        if !bounds(u.record().edge) {
            return Ok(Vec2::default());
        }
    }
    // the height runs down the axis on a cylinder of the other sense (an inside corner, a
    // mirrored plate)
    let [a, b] = [0.0, 1.0].map(|v| height(wall.point(Point2::new(0.0, v))));
    Ok(Vec2::new(0.0, by.copysign((near - far) * (b - a))))
}

/// Row `PF6353`: the side of face `face` past each vertex of the edge, along its end faces:
/// the face's other edge there and those running on smoothly from it
/// ([`crate::runout::side_chain`]) while the faces across them meet smoothly too. The end
/// faces run on into each other there and cut the round all along that side, on the round's
/// side of it, as one end face does; past a crease the next face cuts nothing (the round
/// ends on the last smooth face carried on, and the face past the crease stays).
fn end_sides(
    tracer: &Tracer<'_>,
    face: scx_brep::FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<scx_brep::EdgeId>, TraceError> {
    let body = tracer.body;
    let on_face = |x: &scx_brep::Edge<'_>| x.fins().any(|fin| fin.face == face);
    let mut sides = Vec::new();
    for v in tracer.edge.ends(body)? {
        let first: Vec<_> = body
            .vertex(v)
            .iter()
            .flat_map(|v| v.edges())
            .filter(|x| !tracer.edge.covers(x.id()) && on_face(x))
            .collect();
        let &[first] = first.as_slice() else {
            continue;
        };
        let [a, b] = [first.start().id(), first.end().id()];
        let mut at = if a == v { b } else { a };
        sides.push(first.id());
        let on = match crate::runout::side_chain(body, at, first.id(), face) {
            Ok(Some(on)) => on,
            // no edge runs on, or a pole's edge of no length at a joint
            Ok(None) | Err(TraceError::Collapsed { .. }) => continue,
            Err(e) => return Err(e),
        };
        for y in on.edges {
            // the edges between the faces across the side at the joint
            for x in body.vertex(at).iter().flat_map(|w| w.edges()) {
                if !on_face(&x) && !smooth_across(tracer, &x, budget, stop)? {
                    at = v;
                }
            }
            let Some(edge) = body.edge(y).filter(|_| at != v) else {
                break;
            };
            sides.push(y);
            let [a, b] = [edge.start().id(), edge.end().id()];
            at = if a == at { b } else { a };
        }
    }
    Ok(sides)
}

/// Whether the surface runs on smoothly across edge `x`: its two faces tangent along it, or `x`
/// a seam of one face on an analytic surface (its parameterisation, no feature). A spline's
/// seam may be a sharp one and is not followed, nor is a pole or an edge of other than two
/// uses.
fn smooth_across(
    tracer: &Tracer<'_>,
    x: &scx_brep::Edge<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let on: Vec<_> = x.fins().map(|fin| fin.face).collect();
    match on.as_slice() {
        _ if matches!(x.shape(), EdgeShape::Collapsed) => Ok(false),
        [a, b] if a == b => Ok(tracer
            .body
            .face(*a)
            .is_some_and(|f| !matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)))),
        [_, _] => tangent(tracer.body, x.id(), tracer.scale, budget, stop),
        _ => Ok(false),
    }
}

/// The most pieces [`lies_within`] splits a curve into.
const PIECES: usize = 1 << 12;

/// [`lies_within`] for the blend of `edge` and the curve of its face's edge `boundary`: undecided by
/// name where it is not told. A side the round may take whole is not read as one it does not.
#[allow(clippy::too_many_arguments)]
fn told_within(
    [edge, boundary]: [scx_brep::EdgeId; 2],
    curve: &Curve,
    interval: Extent1d,
    middle: Point3,
    bounds: [(Vec3, [f64; 2]); 2],
    budget: &mut Budget,
) -> Result<bool, TraceError> {
    lies_within(curve, interval, middle, bounds, budget)?
        .ok_or(TraceError::Undecided { edge, boundary })
}

/// Whether `(q - middle) . m` lies within `[low, high]` for each `(m, [low, high])` of `bounds` and
/// every point `q` of `curve` over `interval`: `Some` where that, or a point outside, is proved, on
/// enclosures that hold the rounding of every step. The limits are taken as they are given: what slack
/// they have is the caller's, and no rounding is spent from it. `None` where neither is proved.
///
/// Row `PF8876`: a circle's and an ellipse's in closed form ([`conic_range`]). The box of an arc
/// whose own frame leans on `m` is wider than the arc, two sines over one angle each taken at its
/// worst: beside a column on a shelf that slopes into an arc it reached past a round as wide as the
/// column's side, the side was read as not taken whole, and the round ended on the slope's plane
/// carried on. Any other curve is halved until each piece lies within or a point of it lies outside. A
/// piece is held by its box and by its middle and slope, whichever is less: the second narrows with the
/// square of the length, whichever way the curve lies.
fn lies_within(
    curve: &Curve,
    interval: Extent1d,
    middle: Point3,
    bounds: [(Vec3, [f64; 2]); 2],
    budget: &mut Budget,
) -> Result<Option<bool>, TraceError> {
    let inside = |v: Ivl, [low, high]: [f64; 2]| v.lo >= low && v.hi <= high;
    let outside = |v: Ivl, [low, high]: [f64; 2]| v.hi < low || v.lo > high;
    let closed = bounds.map(|(m, _)| conic_range(curve, interval, middle, m));
    if let [Some(a), Some(b)] = closed {
        let [of_a, of_b] = bounds.map(|(_, limits)| limits);
        let both = [(a, of_a), (b, of_b)];
        if both.iter().all(|&(r, limits)| inside(r.holds, limits)) {
            return Ok(Some(true));
        }
        let out = both
            .iter()
            .any(|&(r, limits)| r.reached.iter().any(|&v| outside(v, limits)));
        return Ok(out.then_some(false));
    }
    let along =
        |[x, y, z]: [Ivl; 3], m: Vec3| x * Ivl::from(m.x) + y * Ivl::from(m.y) + z * Ivl::from(m.z);
    let from = |p: Point3<Ivl>| {
        [(p.x, middle.x), (p.y, middle.y), (p.z, middle.z)].map(|(a, b)| a - Ivl::from(b))
    };
    // a point of the curve, along each direction
    let at = |t: f64| {
        let p = from(curve.point_over(Ivl::from(t)));
        bounds.map(|(m, _)| along(p, m))
    };
    let is_out = |p: [Ivl; 2]| {
        p.iter()
            .zip(&bounds)
            .any(|(&v, &(_, limits))| outside(v, limits))
    };
    let (start, end) = (interval.min(), interval.max());
    if is_out(at(start)) || is_out(at(end)) {
        return Ok(Some(false));
    }
    let mut pieces = vec![(start, end)];
    let mut split = 0;
    while let Some((a, b)) = pieces.pop() {
        budget.charge(1)?;
        let mid = 0.5 * (a + b);
        let halfway = at(mid);
        if is_out(halfway) {
            return Ok(Some(false));
        }
        let c = curve.enclose_jet_over(a, b);
        let [slope] = c.d;
        let half = (Ivl::from(b) - Ivl::from(mid)).hull(Ivl::from(a) - Ivl::from(mid));
        let held = halfway.iter().zip(&bounds).all(|(&v, &(m, limits))| {
            let boxed = along(from(c.point), m);
            let near = v + along([slope.x, slope.y, slope.z], m) * half;
            // both hold the piece, so what they share does
            inside(
                Ivl::new(boxed.lo.max(near.lo), boxed.hi.min(near.hi)),
                limits,
            )
        });
        if held {
            continue;
        }
        split += 1;
        if !(a < mid && mid < b) || split >= PIECES {
            return Ok(None);
        }
        pieces.push((a, mid));
        pieces.push((mid, b));
    }
    Ok(Some(true))
}

/// Each end vertex of `edge`: its point, its place along `d` from `middle`, and its end faces
/// (the faces at the vertex that are not the edge's `faces`).
fn end_faces(
    body: &scx_brep::Brep,
    outer: [scx_brep::VertexId; 2],
    faces: [scx_brep::FaceId; 2],
    middle: Point3,
    d: Vec3,
) -> Vec<(Point3, f64, Vec<scx_brep::FaceId>)> {
    outer
        .iter()
        .filter_map(|v| body.vertex(*v))
        .map(|v| {
            let mut fs: Vec<scx_brep::FaceId> = v
                .edges()
                .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
                .filter(|g| !faces.contains(g))
                .collect();
            fs.sort_unstable();
            fs.dedup();
            (v.point(), (v.point() - middle).dot(d), fs)
        })
        .collect()
}

/// The normal of face `g`'s surface at its point `at` (unit-free, either sense): a plane's,
/// or a curved surface's at its foot. `None` where no foot or normal is read.
fn tangent_normal(
    body: &scx_brep::Brep,
    g: scx_brep::FaceId,
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, TraceError> {
    let Some(s) = body.face(g).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    if let Surface::Plane(p) = s {
        return Ok(Some(p.frame().z().into()));
    }
    budget.charge(1)?;
    let uv = match s.invert(at, None, None, budget, stop) {
        Ok(f) => f.foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(TraceError::Stopped),
        Err(_) => return Ok(None),
    };
    Ok(s.normal(uv, [Approach::Above; 2])
        .map(scx_num::math::UnitVec3::as_vec))
}

/// Row `PF1891`: whether the curved edge `curve` (over `interval`) of a plane face touches
/// the straight rail through `foot` (along the unit `d`, the face lying toward `inward` from
/// it) from the face's side: the edge passes within the zone of the foot at a point inside
/// its interval, square there to the rail within the zone over the round's width, and bends
/// into the face. The rail then lies outside the face but where it is within the zone of
/// the edge, so what is left of the face beyond it has no width: the round is off the face,
/// as for a rail resting on a straight edge, and the roll-over ends it on the edge (the pin
/// reads such a rail as rolling fully over, `process_full_roll_over`). An edge bending
/// away from the face, or not bending (equal curvature, decided by higher terms), is not
/// read so.
#[allow(clippy::too_many_arguments)]
fn touches(
    curve: &Curve,
    interval: Extent1d,
    foot: Point3,
    d: Vec3,
    inward: Vec3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    // the zone as the coincidence rule reads it: the zone and the rounding of the copies
    // past it (`size` the foot's largest coordinate, the touch point being within the zone)
    let size = [foot.x, foot.y, foot.z]
        .iter()
        .fold(0.0_f64, |m, c| m.max(c.abs()))
        + zone;
    let reach = zone_reach_3d(Length::from_mm(zone), size).mm();
    // an edge whose enclosure is farther than that from the foot does not touch it: no
    // inversion asked (most curved edges of the face)
    let b = curve.enclose_over(interval.min(), interval.max());
    let gap = |i: Ivl, c: f64| (i.lo - c).max(c - i.hi).max(0.0);
    let (gx, gy, gz) = (gap(b.x, foot.x), gap(b.y, foot.y), gap(b.z, foot.z));
    if !(gx * gx + gy * gy + gz * gz <= reach * reach) {
        return Ok(false);
    }
    let at = match curve.invert_within(foot, Some(&interval), budget, stop) {
        Ok(Inversion::Inside(f)) => f,
        Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(TraceError::Stopped),
        // a foot outside the interval (the nearest point an end: a vertex, not a touch), or
        // a curve that cannot be inverted: not read as a touch, as before row PF1891
        Ok(Inversion::Outside(_)) | Err(_) => return Ok(false),
    };
    if !(at.distance <= reach) {
        return Ok(false);
    }
    let [d1, d2] = curve.jet::<2>(at.at, Approach::Above).d;
    let speed = d1.length();
    let width = inward.length();
    // along the rail within the zone over the round's width
    if !(speed > 0.0 && d1.cross(d).length() * width <= zone * speed) {
        return Ok(false);
    }
    // the edge's curvature toward the face (its normal part, over the speed squared)
    let bend = (d2 - d1 * (d2.dot(d1) / (speed * speed))).dot(inward);
    Ok(bend > 0.0)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_curve::Circle;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_testkit::bodies::made;

    use super::*;

    /// The arc of row `PF8876`'s shelf in the plane x 0: radius 18, from (y 9, z 19.5) where it
    /// leaves a slope of 0.5, down to the front at y 0. Its frame's x axis points at its start.
    fn shelf_arc() -> (Curve, Extent1d, Point3) {
        let l = fmath::hypot(0.5, 1.0);
        let c = Point3::new(0.0, 9.0 + 9.0 / l, 19.5 - 18.0 / l);
        let x = Vec3::new(0.0, -0.5 / l, 1.0 / l);
        let circle = Circle::new(
            Frame::new(c, Vec3::new(1.0, 0.0, 0.0), x).unwrap(),
            Length::from_mm(18.0),
            Sense::Forward,
        )
        .unwrap();
        // from the start's angle to the front's, about the centre
        let turn = fmath::asin(c.y / 18.0) - fmath::asin(0.5 / l);
        let foot = Point3::new(0.0, 0.0, c.z + (18.0 * 18.0 - c.y * c.y).sqrt());
        (
            Curve::Circle(circle),
            Extent1d::new(0.0, turn).unwrap(),
            foot,
        )
    }

    fn told(curve: &Curve, over: Extent1d, depth: f64, low: f64) -> Option<bool> {
        let middle = Point3::new(0.0, 10.0, 20.0);
        let bounds = [
            (Vec3::new(0.0, -1.0, 0.0), [0.0, depth]),
            (Vec3::new(0.0, 0.0, 1.0), [low, 0.0]),
        ];
        lies_within(curve, over, middle, bounds, &mut Budget::new(100_000)).unwrap()
    }

    /// Row `PF8876`: the arc is told within the strip as wide as the column's side, and past one a
    /// hair narrower, as a circle and as a net's curve, whichever way its own frame leans.
    #[test]
    fn a_leaning_arc_is_told_by_its_own_extent() {
        let (arc, over, foot) = shelf_arc();
        assert!((arc.point(over.max()) - foot).length() < 1e-13);
        let low = foot.z - 20.0;
        let net = arc.nurbs_form(over).unwrap().curve;
        let whole = net.domain();
        let whole = Extent1d::new(whole.min(), whole.max()).unwrap();
        for (curve, over) in [(&arc, over), (&Curve::Nurbs(net), whole)] {
            assert_eq!(told(curve, over, 10.0 + 1e-9, low - 1e-9), Some(true));
            assert_eq!(told(curve, over, 10.0 - 1e-9, low - 1e-9), Some(false));
            assert_eq!(told(curve, over, 10.0 + 1e-9, low + 1e-9), Some(false));
        }
    }

    /// A 26 x 18 x 2 plate with its upright at (26, 18) rounded by 3, the round's lower arc cut into
    /// `n` equal pieces: the body, the round's face and its upper arc.
    fn rounded_plate(n: u32) -> (scx_brep::Brep, scx_brep::FaceId, Circle) {
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        let doc = scx_brep::Document::default();
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let size = [26.0, 18.0, 2.0].map(Length::from_mm);
        let plate = made::block(&at, size, &doc).unwrap().body;
        let corner = Point3::new(26.0, 18.0, 1.0);
        let upright = plate
            .edges()
            .find(|e| (e.start().point().midpoint(e.end().point()) - corner).length() < 1e-9)
            .unwrap()
            .id();
        let ask = crate::BlendAsk {
            edges: vec![upright],
            size: crate::Size::Radius(Length::from_mm(3.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = crate::blend(&plate, &[ask], &mut cx).unwrap().done.body;
        let arc_at = |z: f64| {
            body.edges()
                .find_map(|e| match e.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        interval,
                    } if (c.frame().origin().z - z).abs() < 1e-9 => Some((e.id(), *c, *interval)),
                    _ => None,
                })
                .unwrap()
        };
        let (lower, _, over) = arc_at(0.0);
        let upper = arc_at(2.0).1;
        let cuts: Vec<f64> = (1..n)
            .map(|k| over.evaluate(f64::from(k) / f64::from(n)))
            .collect();
        let mut draft = body.edit();
        draft.split_edge_at(lower, &cuts).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        (body, wall, upper)
    }

    /// Row `PF14138`: the walk over a wall's uses is paid for as it goes. With the far arc in 1, 32
    /// and 512 pieces every use is read and the step is the same; the units grow with the uses, a
    /// grant one short is spent before the block it does not cover is read, and a stop set within a
    /// block is heard before the next.
    #[test]
    fn a_walls_uses_are_paid_for_as_they_are_read() {
        for (pieces, count, units) in [(1, 4, 0), (32, 35, 2), (512, 515, 32)] {
            let (body, wall, arc) = rounded_plate(pieces);
            let f = body.face(wall).unwrap();
            assert_eq!(f.uses().count(), count);
            let middle = Point3::new(23.0, 15.0, 2.0) + Vec3::new(1.0, 1.0, 0.0) * (4.5_f64.sqrt());
            let at = [middle, middle - Vec3::Z * 2.0];
            let tol = body.resolution().approx().mm();
            // the walk with `grant`, the stop set as use `set` is taken: its answer, the units used and
            // the uses taken
            let walk = |grant: u64, set: Option<usize>| {
                let (mut budget, stop, mut taken) = (Budget::new(grant), Stop::new(), 0);
                let uses = f.uses().inspect(|_| {
                    if set == Some(taken) {
                        stop.set();
                    }
                    taken += 1;
                });
                let wall = (f.surface(), uses);
                let step = inward_round(&body, wall, &arc, at, tol, &mut budget, &stop);
                (step, budget.used(), taken)
            };
            let (step, used, taken) = walk(units, None);
            let step = step.unwrap();
            assert!(step.x == 0.0 && step.y != 0.0, "{pieces}: {step:?}");
            assert_eq!((used, taken), (units, count), "{pieces}");
            assert!(matches!(
                walk(units, Some(0)),
                (Err(TraceError::Stopped), _, 1)
            ));
            if units > 0 {
                let (short, _, taken) = walk(units - 1, None);
                assert!(matches!(short, Err(TraceError::Exhausted(_))), "{short:?}");
                // the use that opens the block is taken from the list, and not read
                assert_eq!(taken, USES * usize::try_from(units).unwrap() + 1);
                let second = walk(units, Some(USES + 4));
                assert!(
                    matches!(second, (Err(TraceError::Stopped), 2, 33)),
                    "{second:?}"
                );
            }
        }
    }

    fn arc_about(c: Point3, x: Vec3, r: f64) -> Curve {
        let frame = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// An arc of radius 2^36 whose middle stands 1.1e-5 before the reading's zero, both ends well
    /// after it. In doubles the centre's difference rounds before the radius comes off, and the middle
    /// read 7.6e-6 before it, within a limit of 1e-5. It is told exactly: past 1e-5, within 1.1e-5.
    /// An end's own place is a sine's rounding times that radius, and a limit there is not told.
    #[test]
    fn a_long_arcs_middle_is_not_read_within_by_rounding() {
        let r = f64::from(1_u32 << 31) * 32.0;
        let arc = arc_about(Point3::new(r, 0.0, 0.0), Vec3::new(-1.0, 0.0, 0.0), r);
        let over = Extent1d::new(-3e-8, 3e-8).unwrap();
        let told = |strip: [f64; 2]| {
            let bounds = [
                (Vec3::new(1.0, 0.0, 0.0), strip),
                (Vec3::new(0.0, 1.0, 0.0), [-2100.0, 2100.0]),
            ];
            let middle = Point3::new(1.1e-5, 0.0, 0.0);
            lies_within(&arc, over, middle, bounds, &mut Budget::new(1000)).unwrap()
        };
        assert_eq!(told([-1e-5, 1.00001]), Some(false));
        assert_eq!(told([-1.1e-5, 1.00001]), Some(true));
        assert_eq!(told([(-1.1e-5_f64).next_up(), 1.00001]), Some(false));
        assert_eq!(told([-1.1e-5, 2e-5]), None);
    }

    /// A circle whose radius is a double and its square is not (1e155) has no closed range: it is read
    /// from its points, and is not within a strip of 1 either side of its centre.
    #[test]
    fn a_circle_too_large_to_square_is_not_read_within() {
        let arc = arc_about(Point3::ORIGIN, Vec3::X, 1e155);
        let bounds = [
            (Vec3::X, [-1.0, 1.0]),
            (Vec3::new(0.0, 0.0, 1.0), [-1.0, 1.0]),
        ];
        for end in [1.0, core::f64::consts::TAU + 0.1] {
            let over = Extent1d::new(0.0, end).unwrap();
            let told = lies_within(
                &arc,
                over,
                Point3::ORIGIN,
                bounds,
                &mut Budget::new(100_000),
            );
            assert_eq!(told.unwrap(), Some(false));
        }
    }

    /// The quadratic with poles (0, 0, 0), (0.5, 0.5, 1) and (1, 1, 0) stays at zero along
    /// (1, -1, 0) / √2. Within 1e-6 either side it is told, where boxes of its pieces alone would
    /// take more than [`PIECES`]. A strip that ends on it is told from no side: the search gives up,
    /// and the blend is undecided by name.
    #[test]
    fn a_curve_along_the_strips_end_is_undecided_by_name() {
        let k = core::f64::consts::FRAC_1_SQRT_2;
        let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let poles = vec![[0.0; 3], [0.5, 0.5, 1.0], [1.0, 1.0, 0.0]];
        let net = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
        let curve = Curve::Nurbs(std::sync::Arc::new(net));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let [edge, boundary] = [1, 2].map(scx_brep::EdgeId::from_raw);
        let told = |strip: [f64; 2]| {
            let bounds = [
                (Vec3::new(k, -k, 0.0), strip),
                (Vec3::new(0.0, 0.0, 1.0), [-10.0, 10.0]),
            ];
            let mut budget = Budget::new(1_000_000);
            let plain = lies_within(&curve, over, Point3::ORIGIN, bounds, &mut budget).unwrap();
            let named = told_within(
                [edge, boundary],
                &curve,
                over,
                Point3::ORIGIN,
                bounds,
                &mut budget,
            );
            (plain, named)
        };
        assert!(matches!(told([-1e-6, 1e-6]), (Some(true), Ok(true))));
        assert!(matches!(told([1e-6, 1.0]), (Some(false), Ok(false))));
        let (plain, named) = told([0.0, 1.0]);
        assert_eq!(plain, None);
        assert!(matches!(
            named,
            Err(TraceError::Undecided { edge: e, boundary: b }) if e == edge && b == boundary
        ));
    }
}
