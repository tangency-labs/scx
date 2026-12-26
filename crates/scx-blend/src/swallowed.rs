// Written for solidcorex. Apache-2.0.
//! A strip or a short edge narrower than the blends beside it, taken whole by them (row
//! `PF7422`, the pin's `run_out::plan_past_swallowed_edges`).
//!
//! Where two rounds or chamfers meet at a sharp side edge, each runs on until they cross: what
//! each takes off is its wedge's prism, and the corner is where the prisms overlap. Two events
//! make a blend of such prisms that no corner builds, and [`plan`] reads both from the lines
//! alone, before anything is built:
//!
//! - **A short edge of a chain** ([`swallows`]): on a face it shares with a pick at each of its
//!   ends, its band is crossed whole by theirs, and the two neighbours meet each other over it.
//! - **A strip** ([`strips`]): two picks on parallel sides of a flat whose bands on it overlap,
//!   the faces past it meeting in a convex corner ([`Corner::of`]).
//!
//! [`crate::carry_on`] then cuts every pick's prism out of the body as it was, each ending with
//! its picks where it reaches an edge on its line that was not picked.
//!
//! **One corner** ([`Corner::run_out`]). A strip's two picks are one corner, as a whole flat's are
//! ([`crate::flat_corner`], the owner's 12-14 rulings): one round of the larger radius tangent to
//! the faces past the strip, or one chamfer set back from the strip's own edges. The two routes
//! part on the flat's outline, read up front: `flat_corner::find` takes a flat of four edges, whose
//! deletion leaves the corner's edge to blend; a flat that notches or openings cut has no such
//! deletion where the strip goes on past the picks, and comes here. The pin cuts one round so too,
//! where the radii are equal and nothing else is picked; else it lets each pick stand alone.
//!
//! **Chamfers** ([`ridges`], row `PF8849`, Brett D159, which turned the 12-14 ruling round): each
//! stands alone, as the pin has it, and the two meet in a ridge, on a whole flat as on a split one,
//! whatever the faces past it do. One corner only under [`ChamfersMeet::OnePlane`].
//!
//! **Not planned** (the blend answers): a pick that is no straight convex edge between planes, or
//! that ends at a concave edge; a vertex or a face with every edge picked (a ball corner, a polygon
//! the bands take whole); a band off its own faces; two picks within reach of each other that no
//! chain joins; several strips in a row ([`crate::flat_corner::each_alone`]); a strip whose picks
//! run on into others; and a line with three spans or more, some not picked.

use scx_brep::op::{Cx, Mm, NotHonoured, Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};

use crate::BlendAsk;
use crate::carry_on::{
    Definition, Kind, ONE_PRISM_ANGLE, RunOut, Strip, Wedge, band_fits, band_inside, bound_run,
    concave_edge, ends_convex, line_distance, one, one_apart, one_prism, wedge_between,
};
use crate::corner::ChamfersMeet;
use crate::insert::InsertError;

/// Whether the picks can hold either event at all, read off the topology: every pick is straight
/// within `tol`, with two faces and two ends, none of its faces or ends has every edge picked, and one pick shares a
/// face with a pick at each of its ends, or two picks that do not meet share a face.
pub(crate) fn may(body: &Brep, asks: &[BlendAsk], tol: f64) -> bool {
    let picks: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    if picks.len() < 2 {
        return false;
    }
    let mut read: Vec<([FaceId; 2], [VertexId; 2])> = Vec::with_capacity(picks.len());
    for &e in &picks {
        let Some(edge) = body.edge(e) else {
            return false;
        };
        let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let ends = [edge.start().id(), edge.end().id()];
        let &[a, b] = faces.as_slice() else {
            return false;
        };
        if a == b || ends[0] == ends[1] || taken_whole(body, &picks, [a, b], ends) {
            return false;
        }
        let line = matches!(edge.shape(), EdgeShape::Curve { curve, interval }
            if crate::flat::line_of(curve, *interval, tol).is_some());
        if !line {
            return false;
        }
        read.push(([a, b], ends));
    }
    read.iter().enumerate().any(|(i, (faces, ends))| {
        faces.iter().any(|f| {
            let others = || {
                let on =
                    |&(j, (g, _)): &(usize, &([FaceId; 2], [VertexId; 2]))| j != i && g.contains(f);
                read.iter().enumerate().filter(on).map(|(_, (_, v))| v)
            };
            ends.iter().all(|v| others().any(|o| o.contains(v)))
                || others().any(|o| !o.iter().any(|v| ends.contains(v)))
        })
    })
}

/// Whether every edge of one of `faces` or at one of `ends` is picked.
fn taken_whole(body: &Brep, picks: &[EdgeId], faces: [FaceId; 2], ends: [VertexId; 2]) -> bool {
    let face = faces.into_iter().filter_map(|f| body.face(f)).any(|f| {
        f.loops()
            .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
            .all(|e| picks.contains(&e))
    });
    face || ends
        .into_iter()
        .filter_map(|v| body.vertex(v))
        .any(|v| v.edges().all(|e| picks.contains(&e.id())))
}

/// The run-outs of the picks `each` (edge and size), cut together, where they swallow a strip or
/// a short edge (the module docs); `None` where they do not.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped, and [`InsertError::TooLarge`]
/// where one chamfer beside a strip leaves nothing of the other at one end ([`ridges`]).
pub(crate) fn plan(
    body: &Brep,
    kind: Kind,
    each: &[(EdgeId, f64)],
    meet: ChamfersMeet,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<RunOut>>, InsertError> {
    // the lines first, each pick taken as convex: the bends are the dearer reads
    let tol = cx.doc.resolution().approx().mm();
    let mut wedges = Vec::with_capacity(each.len());
    let mut plans = Vec::with_capacity(each.len());
    for &(e, d) in each {
        let normal = |f| crate::runout::outward(body, f);
        let Some(w) = wedge_between(body, e, false, normal, tol) else {
            return Ok(None);
        };
        let Some(p) = one(&w, kind, d) else {
            return Ok(None);
        };
        wedges.push(w);
        plans.push(p);
    }
    let Some(bounds) = body.bounding_box() else {
        return Ok(None);
    };
    let size = bounds.size().length();
    if !(size > 0.0 && size.is_finite()) {
        return Ok(None);
    }
    // the pin's tolerance for the plan's points: a billionth of the part's size
    let tolerance = (size * 1e-9).max(1e-9);
    // chamfers either side of a strip each stand alone, unless one plane is asked for (row PF8849)
    // perf: PF8849: between upright walls 25 M to 44 M instructions in Sample, 27 M to 36 M in Prove
    // (10 wide, 5.5), where the blend tied the two; solidcore 456 M between walls leaning out 20
    let alone_each = kind == Kind::Chamfer && meet.is_ridge();
    let strips = if alone_each {
        ridges(body, &wedges, &plans, size, tolerance)?
    } else {
        strips(&wedges, &plans, tolerance)
    };
    if strips.is_empty() && !swallows(&wedges, &plans, tolerance) {
        return Ok(None);
    }
    let chain = chains(&wedges);
    let alone = |i: usize| chain.iter().filter(|c| chain.get(i) == Some(*c)).count() == 1;
    let of = |i: usize| strips.iter().filter(move |s| s.0 == i || s.1 == i);
    if !alone_each
        && strips
            .iter()
            .any(|&(i, j, _)| [i, j].into_iter().any(|k| of(k).count() > 1 || !alone(k)))
    {
        return Ok(None);
    }
    // one pick beside the strip of the other's line, further along it: the spans of a split flat
    let on_one = |i: usize, j: usize| {
        let (Some(a), Some(c), Some(x), Some(y)) =
            (wedges.get(i), wedges.get(j), each.get(i), each.get(j))
        else {
            return false;
        };
        let apart = line_distance(a.start, a.along, c.start, c.along);
        one_prism([a, c], [x.1, y.1], apart, tolerance)
    };
    let across_a_strip = |i: usize, j: usize| {
        strips
            .iter()
            .any(|&(k, l, _)| (on_one(i, k) && on_one(j, l)) || (on_one(i, l) && on_one(j, k)))
    };
    for (i, ((a, pa), &(_, da))) in wedges.iter().zip(&plans).zip(each).enumerate() {
        for (j, ((c, pc), &(_, dc))) in wedges.iter().zip(&plans).zip(each).enumerate().skip(i + 1)
        {
            let apart = line_distance(a.start, a.along, c.start, c.along);
            if apart <= pa.reach + pc.reach + tolerance
                && !one_prism([a, c], [da, dc], apart, tolerance)
                && chain.get(i) != chain.get(j)
                && !strips.iter().any(|s| (s.0, s.1) == (i, j))
                && !(alone_each && across_a_strip(i, j))
            {
                return Ok(None);
            }
        }
    }
    for (i, (w, p)) in wedges.iter().zip(&mut plans).enumerate() {
        p.run_on(size, tolerance);
        // a strip the band shares with its neighbour's is taken whole: the band need not end on it
        let skip: Vec<FaceId> = of(i).map(|s| s.2).collect();
        if !band_fits(body, w, p.reach, &skip, budget, cx)? {
            return Ok(None);
        }
    }
    if alone_each {
        for (i, (w, &(_, d))) in wedges.iter().zip(each).enumerate() {
            if of(i).next().is_some() && foot_in_band(body, w, d, budget, cx)? {
                return Ok(None);
            }
        }
    }
    for (w, &(e, d)) in wedges.iter().zip(each) {
        if concave_edge(body, e, d, budget, cx)? != Some(false)
            || !ends_convex(body, w, d, budget, cx)?
        {
            return Ok(None);
        }
    }
    for ((p, w), &(_, d)) in plans.iter_mut().zip(&wedges).zip(each) {
        // sizes can differ along one line in a chain: each pick leaves the others' spans to them
        let group: Vec<Wedge> = wedges
            .iter()
            .zip(each)
            .filter(|&(o, &(_, x))| {
                let apart = line_distance(w.start, w.along, o.start, o.along);
                one_prism([w, o], [d, x], apart, tolerance)
            })
            .map(|(o, _)| *o)
            .collect();
        bound_run(body, &group, w, p);
        p.cut_together = true;
    }
    let mut out: Vec<RunOut> = Vec::with_capacity(plans.len());
    for (i, p) in plans.iter().enumerate() {
        if alone_each || of(i).next().is_none() {
            out.push(*p);
        }
    }
    if alone_each {
        for p in &mut out {
            let beside = |k: &usize| plans.get(*k).is_some_and(|q| q.edge == p.edge);
            if strips.iter().any(|(i, j, _)| beside(i) || beside(j)) {
                p.definition = Definition::Lines;
            }
        }
        // The steeper chamfer is cut first, whatever the order of the picks: the other way round the
        // second cut did not close at sizes that put one line on the flat within the resolution of
        // the other chamfer's plane and not the reverse (row PF9472, measured).
        let slope = |p: &RunOut| p.normals[0].dot(p.normals[1]);
        out.sort_by(|p, q| slope(p).total_cmp(&slope(q)));
        return Ok(Some(out));
    }
    for &(i, j, face) in &strips {
        let (Some(a), Some(c), Some(pa), Some(pc)) =
            (wedges.get(i), wedges.get(j), plans.get(i), plans.get(j))
        else {
            return Ok(None);
        };
        // another pair on the same two lines, with an unpicked span past them
        let paired = strips
            .iter()
            .filter(|s| s.2 == face && (s.0, s.1) != (i, j))
            .count();
        if paired > 0 && (pa.has_stops() || pc.has_stops()) {
            return Ok(None);
        }
        let (Some(&(_, da)), Some(&(_, dc))) = (each.get(i), each.get(j)) else {
            return Ok(None);
        };
        let Some(corner) = Corner::of([a, c], face, tolerance) else {
            return Ok(None);
        };
        let Some(mut p) = corner.run_out([a, c], [da, dc], kind, size, tolerance) else {
            return Ok(None);
        };
        if !corner.feet_on(body, [a, c], &p, budget, cx)? {
            return Ok(None);
        }
        // the corner can itself go on as a straight edge past the strip
        let lone = corner.wedge([a, c], corner.span);
        bound_run(body, &[lone], &lone, &mut p);
        p.limit_to_strip([a, c], [pa, pc]);
        out.push(p);
    }
    // a corner's round reaches further than its picks' own: clear of every other prism
    for (i, p) in out.iter().enumerate() {
        for q in out.iter().skip(i + 1) {
            if p.strip.is_none() && q.strip.is_none() {
                continue;
            }
            let (u, v) = (p.x.cross(p.y), q.x.cross(q.y));
            let apart = line_distance(p.origin, u, q.origin, v);
            let on_one_strip =
                matches!((&p.strip, &q.strip), (Some(s), Some(t)) if s.face == t.face);
            if apart <= p.reach + q.reach + tolerance && !on_one_strip {
                return Ok(None);
            }
        }
    }
    Ok(Some(out))
}

/// Whether the band of a pick is crossed whole by its neighbours' (the pin's `swallows`): on a
/// face it shares with a pick at each of its ends, its band's line meets the start neighbour's
/// later along it than the end neighbour's. Lines that cross at one point leave the band's width
/// at nothing: that limit is the blend's.
fn swallows(wedges: &[Wedge], plans: &[RunOut], tolerance: f64) -> bool {
    wedges.iter().zip(plans).enumerate().any(|(i, (w, p))| {
        let sides = w.faces.into_iter().zip(w.into).zip(w.normals);
        sides.into_iter().any(|((face, into), normal)| {
            let from = w.start + into * p.reach;
            let crossing = |v: VertexId| -> Option<f64> {
                wedges
                    .iter()
                    .zip(plans)
                    .enumerate()
                    .filter(|&(j, (o, _))| j != i && o.vertices.contains(&v))
                    .find_map(|(_, (o, q))| {
                        let at = o.faces.iter().position(|&f| f == face)?;
                        let to = o.start + *o.into.get(at)? * q.reach;
                        line_crossing((from, w.along), (to, o.along), normal)
                    })
            };
            matches!(w.vertices.map(crossing), [Some(s), Some(t)] if s > t + tolerance)
        })
    })
}

/// The strips two picks share whose bands on them overlap, with the picks' places (the pin's
/// `swallowed_strips`): the picks parallel, side by side along some of their length, the face as
/// wide as their lines lie apart, and the faces past it a corner.
fn strips(wedges: &[Wedge], plans: &[RunOut], tolerance: f64) -> Vec<(usize, usize, FaceId)> {
    let mut out = Vec::new();
    for (i, (a, pa)) in wedges.iter().zip(plans).enumerate() {
        for (j, (c, pc)) in wedges.iter().zip(plans).enumerate().skip(i + 1) {
            if a.along.cross(c.along).length() > ONE_PRISM_ANGLE {
                continue;
            }
            let Some(&face) = a.faces.iter().find(|f| c.faces.contains(f)) else {
                continue;
            };
            let apart = line_distance(a.start, a.along, c.start, c.along);
            if apart > tolerance
                && pa.reach + pc.reach > apart + tolerance
                && Corner::of([a, c], face, tolerance).is_some()
            {
                out.push((i, j, face));
            }
        }
    }
    out
}

/// The strips two chamfers share whose bands on them overlap or just meet, with the picks'
/// places, each chamfer to stand alone (row `PF8849`, Brett D159; the pin's `plan_past_swallowed_edges` for chamfers):
/// the picks side by side, facing each other across the strip, parallel or not, whatever the faces
/// past it do and whatever the two sizes are. The bands are read on the strip as it is bounded
/// ([`bands_meet`]), so the picks' order does not matter.
///
/// # Errors
///
/// [`InsertError::TooLarge`] where one chamfer takes the other's contact line on the face past the
/// strip at one end or along it ([`Bevel::most`]): there nothing of that pick would be left, and the
/// two make no ridge. Of all such, the one furthest past its size is named, so the picks' order does
/// not matter; no size is named where the wall's outline does not show that nothing is lost sooner.
fn ridges(
    body: &Brep,
    wedges: &[Wedge],
    plans: &[RunOut],
    size: f64,
    tolerance: f64,
) -> Result<Vec<(usize, usize, FaceId)>, InsertError> {
    let mut out = Vec::new();
    // the loss at the least part of the size asked, with that part
    let mut lost: Option<(f64, InsertError)> = None;
    for (i, (a, pa)) in wedges.iter().zip(plans).enumerate() {
        for (j, (c, pc)) in wedges.iter().zip(plans).enumerate().skip(i + 1) {
            if a.vertices.iter().any(|v| c.vertices.contains(v)) {
                continue;
            }
            let Some(&face) = a.faces.iter().find(|f| c.faces.contains(f)) else {
                continue;
            };
            let (Some(one), Some(other)) = (Bevel::of(a, face, pa), Bevel::of(c, face, pc)) else {
                continue;
            };
            if one.strip.dot(other.strip) >= 0.0
                || !(ahead(a, one.strip, c) > tolerance && ahead(c, other.strip, a) > tolerance)
                || beside(a, c).max(beside(c, a)) <= tolerance
                || !bands_meet(body, face, [(a, one), (c, other)], tolerance)
            {
                continue;
            }
            // each chamfer's size at the first loss, as a part of the size asked: shown, and unread
            let mut shown: Option<(f64, EdgeId, f64)> = None;
            let mut unread = f64::INFINITY;
            for (near, far) in [((a, one), (c, other)), ((c, other), (a, one))] {
                let first = near.1.most(body, near.0, far, [[None; 2]; 2], tolerance);
                if near.1.size < first.shown.min(first.unread) - tolerance {
                    continue;
                }
                // each chamfer stops at an unpicked span of its line: only as far as they run
                let stops =
                    [near.0, far.0].map(|w| stops_of(body, wedges, plans, w, size, tolerance));
                let first = near.1.most(body, near.0, far, stops, tolerance);
                unread = unread.min(first.unread / near.1.size);
                let part = first.shown / near.1.size;
                // open: at the bound the other chamfer is a line, or ends in a point
                if near.1.size >= first.shown - tolerance && shown.is_none_or(|s| part < s.0) {
                    shown = Some((part, near.0.edge, first.shown));
                }
            }
            if let Some((part, edge, fits)) = shown
                && lost.as_ref().is_none_or(|l| part < l.0)
            {
                let accuracy = body
                    .edge(edge)
                    .map_or(tolerance, |e| crate::chain::accuracy(body, e));
                let named = if unread < part {
                    0.0
                } else {
                    (fits - crate::plan::FIT_MARGIN * accuracy).max(0.0)
                };
                let site = crate::FitSite { face, at: None };
                lost = Some((part, InsertError::too_large_at(edge, named, Some(site))));
            }
            out.push((i, j, face));
        }
    }
    lost.map_or(Ok(out), |(_, e)| Err(e))
}

/// How far the pick `o` reaches from the line of `w` the way `strip`, `w`'s own into the strip, points.
/// Picks that face each other each lie ahead of the other; the two walls of a notch, whose ways
/// oppose too, lie behind (row `PF8950`): their chamfers meet past the notch's apex, on no strip.
fn ahead(w: &Wedge, strip: Vec3, o: &Wedge) -> f64 {
    let far = |p: Point3| (p - w.start).dot(strip);
    far(o.start).max(far(o.end))
}

/// How much of the pick `w` the pick `o` lies beside, along `w`.
fn beside(w: &Wedge, o: &Wedge) -> f64 {
    let along = [o.start, o.end].map(|p| (p - w.start).dot(w.along));
    along[0].max(along[1]).min((w.end - w.start).length()) - along[0].min(along[1]).max(0.0)
}

/// Where along `w`'s line, from its start, its chamfer stops short of unpicked spans of that line
/// ([`bound_run`]); `None` on a side it runs on.
fn stops_of(
    body: &Brep,
    wedges: &[Wedge],
    plans: &[RunOut],
    w: &Wedge,
    size: f64,
    tolerance: f64,
) -> [Option<f64>; 2] {
    let Some(p) = plans.iter().find(|p| p.edge == w.edge) else {
        return [None; 2];
    };
    let group: Vec<Wedge> = wedges
        .iter()
        .zip(plans)
        .filter(|(o, q)| {
            let apart = line_distance(w.start, w.along, o.start, o.along);
            one_prism([w, o], [p.reach, q.reach], apart, tolerance)
        })
        .map(|(o, _)| *o)
        .collect();
    let mut p = *p;
    p.run_on(size, tolerance);
    bound_run(body, &group, w, &mut p);
    p.stops.map(|s| s.map(|s| s.end))
}

/// Whether the bands of two chamfers on `strip` overlap or just meet on the strip itself: a point of
/// it within both sizes of their edges. Two bands that face each other and share a point of the strip
/// share one of its boundary, so each of its edges is read, holes' too: a straight one exactly, any
/// other by boxes over its spans. A box can say yes to bands a little apart, which costs only the
/// blend's shorter way: chamfers that do not meet, each cut alone, are the same body.
fn bands_meet(body: &Brep, strip: FaceId, two: [(&Wedge, Bevel); 2], tolerance: f64) -> bool {
    let held = two.map(|(w, b)| {
        let level = |by: Vec3, at: f64| Level {
            from: w.start,
            by,
            at,
        };
        [level(-b.strip, 0.0), level(b.strip, -b.size)]
    });
    outline(body, strip, tolerance).iter().any(|t| match t {
        Trim::Line(ends) => within(*ends, held.as_flattened(), tolerance).is_some(),
        Trim::Box(p) => held.iter().flatten().all(|l| l.may_hold(p, tolerance)),
    })
}

/// A linear reading of points: `at` at `from`, growing by `by` a unit; it holds where it is at most 0.
#[derive(Clone, Copy)]
struct Level {
    from: Point3,
    by: Vec3,
    at: f64,
}

impl Level {
    fn read(&self, p: Point3) -> f64 {
        (p - self.from).dot(self.by) + self.at
    }

    fn over(&self, p: &Point3<Ivl>) -> Ivl {
        (p.x - Ivl::from(self.from.x)) * Ivl::from(self.by.x)
            + (p.y - Ivl::from(self.from.y)) * Ivl::from(self.by.y)
            + (p.z - Ivl::from(self.from.z)) * Ivl::from(self.by.z)
            + Ivl::from(self.at)
    }

    /// Whether it can hold in the box `p`: a box that is no number holds anything.
    fn may_hold(&self, p: &Point3<Ivl>, tolerance: f64) -> bool {
        let lo = self.over(p).lo;
        lo <= tolerance || lo.is_nan()
    }

    /// The same reading less `other`.
    fn less(self, other: Self) -> Self {
        Self {
            by: self.by - other.by,
            at: self.at - other.read(self.from),
            ..self
        }
    }
}

/// A piece of a face's outline: a straight edge by its ends, or a box about a span of another edge.
enum Trim {
    Line([Point3; 2]),
    Box(Point3<Ivl>),
}

/// The outline of `face`, holes' too.
fn outline(body: &Brep, face: FaceId, tolerance: f64) -> Vec<Trim> {
    const SPANS: u32 = 16;
    let mut out = Vec::new();
    let Some(face) = body.face(face) else {
        return out;
    };
    for u in face.uses() {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        if crate::flat::line_of(curve, *interval, tolerance).is_some() {
            out.push(Trim::Line([edge.start().point(), edge.end().point()]));
            continue;
        }
        let at = |k: u32| {
            let part = f64::from(k) / f64::from(SPANS);
            interval.min() + (interval.max() - interval.min()) * part
        };
        out.extend((0..SPANS).map(|k| Trim::Box(curve.enclose_over(at(k), at(k + 1)))));
    }
    out
}

/// The part of the segment `ends`, by its own ends, where every one of `held` holds.
fn within(ends: [Point3; 2], held: &[Level], tolerance: f64) -> Option<[Point3; 2]> {
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for l in held {
        let [s, t] = ends.map(|p| tolerance - l.read(p));
        if s < 0.0 && t < 0.0 {
            return None;
        }
        if s < 0.0 {
            lo = lo.max(s / (s - t));
        } else if t < 0.0 {
            hi = hi.min(s / (s - t));
        }
    }
    let at = |t: f64| ends[0] + (ends[1] - ends[0]) * t;
    (lo <= hi).then(|| [at(lo), at(hi)])
}

/// Whether `p` lies inside a plane face of outline `trims`, read along the ray from it along `ray`,
/// `up` square to that in the plane; `None` where a curved edge may cross the ray.
fn inside(trims: &[Trim], p: Point3, ray: Vec3, up: Vec3) -> Option<bool> {
    let level = |by: Vec3| Level {
        from: p,
        by,
        at: 0.0,
    };
    let (ahead, above) = (level(ray), level(up));
    let mut odd = false;
    for t in trims {
        match t {
            Trim::Line(ends) => {
                let [s, t] = ends.map(|q| above.read(q));
                if (s > 0.0) != (t > 0.0) {
                    let [x, z] = ends.map(|q| ahead.read(q));
                    odd ^= x + (z - x) * (s / (s - t)) > 0.0;
                }
            }
            Trim::Box(q) => {
                let (a, h) = (above.over(q), ahead.over(q));
                if !(a.lo > 0.0 || a.hi < 0.0 || h.hi < 0.0) {
                    return None;
                }
            }
        }
    }
    Some(odd)
}

/// The size at which a chamfer first takes the other's contact line ([`Bevel::most`]), infinite where
/// it never does: as `shown` by the wall's straight edges and the stops, and a bound below any that its
/// curved edges could give, which are not read.
struct FirstLoss {
    shown: f64,
    unread: f64,
}

/// Whether the foot of a wall standing on a face of `w` can come into the band of the chamfer `d`
/// there: a concave edge of the face, by the box of its curve, nearer the pick than `d`. A prism cuts
/// under such a wall; the blend keeps what it stands on, as [`crate::WallFoot`] asks.
fn foot_in_band(
    body: &Brep,
    w: &Wedge,
    d: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    for (face, into) in w.faces.into_iter().zip(w.into) {
        let Some(face) = body.face(face) else {
            return Ok(true);
        };
        for u in face.uses() {
            let edge = u.edge();
            let near = if let EdgeShape::Curve { curve, interval } = edge.shape() {
                let p = curve.enclose_over(interval.min(), interval.max());
                let along = (p.x - Ivl::from(w.start.x)) * Ivl::from(into.x)
                    + (p.y - Ivl::from(w.start.y)) * Ivl::from(into.y)
                    + (p.z - Ivl::from(w.start.z)) * Ivl::from(into.z);
                // a box that is no number holds anything
                along.lo < d || along.lo.is_nan()
            } else {
                true
            };
            if near
                && edge.id() != w.edge
                && concave_edge(body, edge.id(), d, budget, cx)? != Some(false)
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// One chamfer beside a strip: the unit directions square to its edge into the strip and into its
/// other face, and its size.
#[derive(Clone, Copy)]
struct Bevel {
    strip: Vec3,
    beyond: Vec3,
    /// That other face.
    past: FaceId,
    size: f64,
}

impl Bevel {
    /// That of the pick `w`, planned as `p`, on `strip`.
    fn of(w: &Wedge, strip: FaceId, p: &RunOut) -> Option<Self> {
        let s = w.faces.iter().position(|&f| f == strip)?;
        Some(Self {
            strip: *w.into.get(s)?,
            beyond: *w.into.get(1 - s)?,
            past: *w.faces.get(1 - s)?,
            size: p.reach,
        })
    }

    /// The size of this chamfer, of the edge of `w`, at which its plane first reaches the contact
    /// line of the chamfer `far` of `o` on the face past the strip: at one end of that line where the
    /// two edges are not parallel, along the whole of it where they are. Two chamfers of one size
    /// grow together; else `far` stays as it is.
    ///
    /// The line is read on that face as it is bounded, so it ends on the face's own side edges
    /// wherever they lean and however they are split, and only between the `stops` of either
    /// chamfer along its edge. The plane reaches a point of the face at a size linear in the point, and
    /// the line runs through it at a size linear in it too. So the points that are lost are the face cut
    /// by a few straight lines, and the first of them is on the outline or where two of those lines
    /// cross: a stop and the size's own line, or a stop of each chamfer.
    fn most(
        self,
        body: &Brep,
        w: &Wedge,
        (o, far): (&Wedge, Self),
        stops: [[Option<f64>; 2]; 2],
        tolerance: f64,
    ) -> FirstLoss {
        // the plane holds the edge's direction and lies as far along both faces, so it is square
        // to the two directions' sum, `n`, at `size (strip . n)` from the edge
        let n = self.strip + self.beyond;
        let level = |from: Point3, by: Vec3, at: f64| Level { from, by, at };
        let reached = level(w.start, n * (1.0 / self.strip.dot(n)), 0.0);
        let deep = level(o.start, far.beyond, 0.0);
        // the least of `size` where all of `held` hold
        let (size, mut held) = if (self.size - far.size).abs() <= tolerance {
            let on = reached.less(deep);
            (deep, vec![on, level(o.start, -far.beyond, 0.0)])
        } else {
            let on = level(o.start, far.beyond, -far.size);
            let back = level(o.start, -far.beyond, far.size);
            (reached, vec![on, back])
        };
        for (w, [from, to]) in [w, o].into_iter().zip(stops) {
            held.extend(from.map(|x| level(w.start, -w.along, x)));
            held.extend(to.map(|x| level(w.start, w.along, -x)));
        }
        let trims = outline(body, far.past, tolerance);
        let mut first = FirstLoss {
            shown: f64::INFINITY,
            unread: f64::INFINITY,
        };
        for t in &trims {
            match t {
                Trim::Line(ends) => {
                    for p in within(*ends, &held, 0.0).into_iter().flatten() {
                        first.shown = first.shown.min(size.read(p));
                    }
                }
                Trim::Box(p) => {
                    if held.iter().all(|l| l.may_hold(p, tolerance)) {
                        let lo = size.over(p).lo;
                        let lo = if lo.is_nan() { f64::NEG_INFINITY } else { lo };
                        first.unread = first.unread.min(lo);
                    }
                }
            }
        }
        let pairs = held.iter().enumerate();
        for (l, m) in pairs.flat_map(|(i, l)| held.iter().skip(i + 1).map(move |m| (l, m))) {
            // in the face, along `o`'s edge and square to it
            let [a, b] = [l, m].map(|l| {
                let by = [l.by.dot(o.along), l.by.dot(far.beyond)];
                (by, l.read(o.start))
            });
            let den = a.0[0] * b.0[1] - a.0[1] * b.0[0];
            // the pin's floor for lines too near parallel
            if !(den.abs() > 1e-9 && den.is_finite()) {
                continue;
            }
            let u = (a.0[1] * b.1 - b.0[1] * a.1) / den;
            let v = (b.0[0] * a.1 - a.0[0] * b.1) / den;
            let p = o.start + o.along * u + far.beyond * v;
            if held.iter().any(|l| l.read(p) > tolerance) {
                continue;
            }
            match inside(&trims, p, o.along, far.beyond) {
                Some(true) => first.shown = first.shown.min(size.read(p)),
                Some(false) => {}
                None => first.unread = first.unread.min(size.read(p)),
            }
        }
        first
    }
}

/// Where along the line through `p` along unit `u` it crosses the line through `q` along `v`, both
/// square to `n`; `None` for lines too near parallel (the pin's `line_crossing`).
fn line_crossing((p, u): (Point3, Vec3), (q, v): (Point3, Vec3), n: Vec3) -> Option<f64> {
    let den = u.cross(v).dot(n);
    // the pin's floor
    if !(den.abs() > 1e-9 && den.is_finite()) {
        return None;
    }
    let t = (q - p).cross(v).dot(n) / den;
    t.is_finite().then_some(t)
}

/// The chain each of `wedges` is in, by its first wedge: those that share a vertex are in one.
fn chains(wedges: &[Wedge]) -> Vec<usize> {
    let mut chain: Vec<usize> = (0..wedges.len()).collect();
    for (i, a) in wedges.iter().enumerate() {
        for (j, c) in wedges.iter().enumerate().skip(i + 1) {
            if !a.vertices.iter().any(|v| c.vertices.contains(v)) {
                continue;
            }
            if let (Some(&x), Some(&y)) = (chain.get(i), chain.get(j)) {
                for k in &mut chain {
                    if *k == x.max(y) {
                        *k = x.min(y);
                    }
                }
            }
        }
    }
    chain
}

/// The convex corner the faces past a strip make (the pin's `BeyondCorner`).
struct Corner {
    /// The point of the line where the two faces' planes meet, square to the first pick's start.
    at: Point3,
    /// How far each pick lies from that line along its face.
    back: [f64; 2],
    /// Each pick's other face, the direction into it, and its outward normal.
    faces: [FaceId; 2],
    into: [Vec3; 2],
    normals: [Vec3; 2],
    /// The strip and its outward normal.
    strip: FaceId,
    out: Vec3,
    /// Where both picks lie side by side, along the first from its start.
    span: [f64; 2],
}

impl Corner {
    /// The corner past `strip` between the parallel picks `a` and `c`: `None` where the faces past
    /// it are parallel or turn away, or the picks do not lie side by side.
    fn of([a, c]: [&Wedge; 2], strip: FaceId, tolerance: f64) -> Option<Self> {
        let beyond = |w: &Wedge| {
            let s = w.faces.iter().position(|&f| f == strip)?;
            let o = 1 - s;
            Some((
                *w.faces.get(o)?,
                *w.into.get(o)?,
                *w.normals.get(o)?,
                *w.normals.get(s)?,
            ))
        };
        let ((fa, ia, na, out), (fc, ic, nc, _)) = (beyond(a)?, beyond(c)?);
        let den = ia.dot(nc);
        // the pin's floor
        if !(den.abs() > 1e-9 && den.is_finite()) {
            return None;
        }
        let back = (a.start - c.start).dot(nc) / den;
        let at = a.start - ia * back;
        let ahead = (c.start - at).dot(ic);
        if ia.dot(nc) >= 0.0 || ic.dot(na) >= 0.0 || back <= tolerance || ahead <= tolerance {
            return None;
        }
        let along = |p: Point3| (p - at).dot(a.along);
        let (s, t) = (along(c.start), along(c.end));
        let span = [s.min(t).max(0.0), s.max(t).min(along(a.end))];
        (span[1] > span[0] + tolerance).then_some(Self {
            at,
            back: [back, ahead],
            faces: [fa, fc],
            into: [ia, ic],
            normals: [na, nc],
            strip,
            out,
            span,
        })
    }

    /// The corner's line over `span` as a wedge of the first pick's.
    fn wedge(&self, [a, _]: [&Wedge; 2], [from, to]: [f64; 2]) -> Wedge {
        Wedge {
            edge: a.edge,
            start: self.at + a.along * from,
            end: self.at + a.along * to,
            along: a.along,
            into: self.into,
            normals: self.normals,
            faces: self.faces,
            vertices: a.vertices,
            concave: false,
        }
    }

    /// The one blend across the strip (the pin's `onto_faces_beyond`): the round of the larger
    /// radius, its feet past both picks and its ball clear of the strip; or the chamfer set back
    /// the size asked from both picks. `None` where it is none, or the chamfers' sizes differ.
    fn run_out(
        &self,
        [a, c]: [&Wedge; 2],
        [da, dc]: [f64; 2],
        kind: Kind,
        size: f64,
        tolerance: f64,
    ) -> Option<RunOut> {
        let lone = self.wedge([a, c], self.span);
        let mut p = match kind {
            Kind::Round => one(&lone, kind, da.max(dc))?,
            Kind::Chamfer if (da - dc).abs() <= tolerance => {
                one_apart(&lone, self.back.map(|b| b + da))?
            }
            Kind::Chamfer => return None,
        };
        p.run_on(size, tolerance);
        if let Some((centre, r)) = p.ball()
            && (self.back.iter().any(|b| p.reach < b + tolerance)
                || (centre - a.start).dot(self.out) > -(r - tolerance))
        {
            return None;
        }
        // a point in what the blend takes: on the bisector, halfway from the strip to its face
        let mid = lone.start + (lone.end - lone.start) * 0.5;
        let (_, bisector) = (self.into[0] + self.into[1]).length_and_unit()?;
        let bisector = Vec3::from(bisector);
        let towards = bisector.dot(self.out);
        if !(towards.abs() > 1e-9 && towards.is_finite()) {
            return None;
        }
        let to_strip = (a.start - mid).dot(self.out) / towards;
        let to_face = (p.face_point - mid).dot(bisector);
        if to_face <= to_strip + tolerance {
            return None;
        }
        p.inside = mid + bisector * (0.5 * (to_strip + to_face));
        let (edge, smaller) = if dc > da + tolerance {
            (c.edge, Some((a.edge, da, dc)))
        } else {
            (a.edge, (da > dc + tolerance).then_some((c.edge, dc, da)))
        };
        p.edge = edge;
        p.cut_together = true;
        p.strip = Some(Strip {
            face: self.strip,
            smaller,
            stops: [p.line_stops(); 2],
        });
        Some(p)
    }

    /// Whether the blend's two contact lines lie on the faces past the strip, each along its own
    /// pick (the pin's `holds_contact_line`).
    fn feet_on(
        &self,
        body: &Brep,
        picks: [&Wedge; 2],
        p: &RunOut,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        for ((w, face), into) in picks.into_iter().zip(self.faces).zip(self.into) {
            let Some(foot) = p.foot(face) else {
                return Ok(false);
            };
            let start = foot + w.along * (w.start - foot).dot(w.along);
            let length = (w.end - w.start).length();
            let inset = p.reach.min(length * 0.5);
            let line = [start + w.along * inset, start + w.along * (length - inset)];
            if !band_inside(body, w.edge, face, line, into, budget, cx)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// The strips of `plans` no part of which the blend left, each with its record: its area at most
/// [`area_within`]'s, and bound 0, since the result is exact. `None` where an area cannot be
/// bounded: no record is made that could be false.
pub(crate) fn gone(
    body: &Brep,
    plans: &[RunOut],
    changes: &Changes,
    resolution: Resolution,
) -> Option<Vec<(FaceId, Removed)>> {
    let mut out: Vec<(FaceId, Removed)> = Vec::new();
    for p in plans {
        let Some(strip) = p.strip else { continue };
        if out.iter().any(|g| g.0 == strip.face) || !changes.faces.kept(strip.face).is_empty() {
            continue;
        }
        let removed = Removed {
            how: Removal::Rounded,
            area: area_within(body, strip.face, p.x.cross(p.y), resolution)?,
            bound: 0.0,
            owed: None,
        };
        out.push((strip.face, removed));
    }
    Some(out)
}

/// The parts a curved edge is enclosed in, each by its own box: a box is wider than its part by at
/// most about the part's length.
const PARTS: u32 = 32;

/// An upper bound on the area of the plane face `face`: the rectangle along `along` and across it
/// that holds its whole boundary, its product rounded up. A straight edge is held by its ends, any
/// other by certified boxes of its parts, so a trim's farthest point between its ends (under a dome,
/// on a hump) is inside, and so is one past the picks' lines. The boundary is let stand off its
/// curves by the resolution or the rim's recorded accuracy, and off a line read for one by the
/// tolerance of that read. `None` where the face is no plane or a box is not finite.
fn area_within(body: &Brep, face: FaceId, along: Vec3, resolution: Resolution) -> Option<f64> {
    let across = crate::runout::outward(body, face)?.cross(along);
    let face = body.face(face)?;
    let from = face.uses().next()?.start().point();
    let mut reach: [Option<Ivl>; 2] = [None; 2];
    let tol = resolution.approx().mm();
    let rim = face.rim_accuracy().map_or(0.0, |a| a.length().mm());
    let off = rim.max(resolution.zone().mm()) + tol;
    let mut hold = |p: Point3<Ivl>| {
        for (r, d) in reach.iter_mut().zip([along, across]) {
            let t = (p.x - Ivl::from(from.x)) * Ivl::from(d.x)
                + (p.y - Ivl::from(from.y)) * Ivl::from(d.y)
                + (p.z - Ivl::from(from.z)) * Ivl::from(d.z)
                + Ivl::new(-off, off);
            *r = Some(r.map_or(t, |r| r.hull(t)));
        }
    };
    for u in face.uses() {
        let edge = u.edge();
        for v in [edge.start(), edge.end()] {
            let p = v.point();
            let p = Point3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z));
            hold(p);
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        if crate::flat::line_of(curve, *interval, tol).is_some() {
            continue;
        }
        let (lo, hi) = (interval.min(), interval.max());
        let at = |i: u32| {
            if i == PARTS {
                hi
            } else {
                lo + (hi - lo) * (f64::from(i) / f64::from(PARTS))
            }
        };
        for i in 0..PARTS {
            hold(curve.enclose_over(at(i), at(i + 1)));
        }
    }
    let [Some(a), Some(b)] = reach else {
        return None;
    };
    let side = |r: Ivl| Ivl::from(r.hi) - Ivl::from(r.lo);
    let area = (side(a) * side(b)).hi;
    area.is_finite().then_some(area)
}

/// What the run-outs `plans` did to the picks: each strip of `gone` reported removed, and a
/// smaller round's pick built at the larger radius named.
pub(crate) fn warnings(plans: &[RunOut], gone: &[(FaceId, Removed)]) -> Vec<Warning> {
    let removed = gone.iter().map(|&(face, removed)| Warning {
        entity: Entity::Face(face),
        kind: WarningKind::FeatureRemoved { how: removed.how },
    });
    let larger = plans.iter().filter_map(|p| {
        let (edge, asked, built) = p.strip?.smaller?;
        Some(Warning {
            entity: Entity::Edge(edge),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::CornerAtLarger {
                    by: p.edge,
                    asked: Mm::new(asked),
                    built: Mm::new(built),
                },
            },
        })
    });
    removed.chain(larger).collect()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    fn cx_do<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        f(&mut scx_brep::op::PlainCx::new().cx(&doc))
    }

    /// `body` less all that lies past the plane through `at`, `out` its way out.
    fn cut_by(body: &Brep, at: Point3, out: Vec3) -> Brep {
        let (_, side) = out
            .cross(Vec3::new(0.3, 0.5, 0.7))
            .length_and_unit()
            .unwrap();
        let side = Vec3::from(side);
        let (_, up) = out.length_and_unit().unwrap();
        let up = Vec3::from(up);
        let f = Frame::new(at - side * 60.0 - up.cross(side) * 60.0, up, side).unwrap();
        let mm = Length::from_mm;
        let off = cx_do(|cx| scx_make::block(&f, [mm(120.0), mm(120.0), mm(60.0)], cx)).unwrap();
        let less = scx_boolean::BooleanOp::Subtract;
        cx_do(|cx| scx_boolean::boolean(body, &off.body, less, cx))
            .unwrap()
            .body
    }

    /// The block 20 high under `z` 0, 10 long and 10 wide at the top, the top narrowing to 8 at `x` 10;
    /// the wall on that side leans to `y` smaller by `wall` a unit down, the end at `x` 10 to `x` smaller
    /// by `end`.
    fn narrowing(wall: f64, end: f64) -> Brep {
        let mm = Length::from_mm;
        let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let f = Frame::new(Point3::new(0.0, 0.0, -20.0), up, x).unwrap();
        let block = cx_do(|cx| scx_make::block(&f, [mm(30.0), mm(30.0), mm(20.0)], cx)).unwrap();
        let far = Vec3::new(0.2, 1.0, -wall);
        let b = cut_by(&block.body, Point3::new(0.0, 10.0, 0.0), far);
        cut_by(&b, Point3::new(10.0, 0.0, 0.0), Vec3::new(1.0, 0.0, -end))
    }

    /// The edge of `b` through `q`.
    fn edge(b: &Brep, q: Point3) -> EdgeId {
        let holds = |e: &scx_brep::Edge<'_>| {
            let (s, t) = (e.start().point(), e.end().point());
            ((s - q).length() + (t - q).length() - (t - s).length()).abs() < 1e-9
        };
        b.edges().find(holds).unwrap().id()
    }

    /// `b` with its straight edge through `q` split there.
    fn split(b: &Brep, q: Point3) -> Brep {
        let id = edge(b, q);
        let e = b.edge(id).unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("no curve")
        };
        let ends = [interval.min(), interval.max()];
        let [s, t] = ends.map(|t| (curve.point(t) - q).length());
        let t = ends[0] + (ends[1] - ends[0]) * (s / (s + t));
        let out = cx_do(|cx| scx_local::split_edge(b, id, t, cx))
            .unwrap()
            .done
            .body;
        assert_eq!(out.edges().count(), b.edges().count() + 1);
        out
    }

    /// What the planner says to the two picks `each`: how many prisms it cuts, or the size it names.
    fn planned(b: &Brep, each: [(EdgeId, f64); 2]) -> Result<Option<usize>, f64> {
        let ridge = ChamfersMeet::Ridge;
        let made = cx_do(|cx| {
            let mut budget = cx.budget();
            plan(b, Kind::Chamfer, &each, ridge, &mut budget, cx)
        });
        match made {
            Ok(made) => Ok(made.map(|p| p.len())),
            Err(InsertError::TooLarge { fits, .. }) => Err(fits),
            Err(e) => panic!("{e}"),
        }
    }

    fn at(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    /// Between edges that are not parallel the two chamfers are found to meet in both pick orders, from
    /// the size `8 / (1 + sqrt 1.04)` on, where their bands first touch at the narrow end.
    #[test]
    fn chamfers_that_meet_at_the_narrow_end_are_a_pair_in_both_orders() {
        let b = narrowing(0.0, 0.0);
        let two = [edge(&b, at(5.0, 0.0, 0.0)), edge(&b, at(5.0, 9.0, 0.0))];
        let first = 8.0 / (1.0 + 1.04_f64.sqrt());
        for picks in [two, [two[1], two[0]]] {
            for (d, meets) in [(first - 1e-3, false), (first + 1e-3, true), (3.98, true)] {
                let made = planned(&b, picks.map(|e| (e, d)));
                assert_eq!(made, Ok(meets.then_some(2)), "{picks:?} {d}");
            }
        }
    }

    /// 4 on the slanted edge, whose contact line at `z` -4 ends on the part's end where that stands
    /// there: at (9, 8.2) where the end leans in, first reached by the other chamfer at 12.2, at
    /// (11, 7.8) where it leans out, at 11.8. Splits of the end's side edge change nothing.
    #[test]
    fn the_first_loss_is_read_where_the_wall_ends_however_it_is_split() {
        for (end, limit) in [(0.25, 12.2), (-0.25, 11.8)] {
            let whole = narrowing(0.0, end);
            let side = |z: f64| {
                let x = 10.0 + end * z;
                at(x, 10.0 - 0.2 * x, z)
            };
            let once = split(&whole, side(-2.0));
            let twice = split(&once, side(-3.0));
            let past = split(&whole, side(-5.0));
            for (k, b) in [whole, once, twice, past].iter().enumerate() {
                let two = [edge(b, at(5.0, 0.0, 0.0)), edge(b, at(5.0, 9.0, 0.0))];
                for (d, fits) in [(limit - 0.05, true), (limit + 0.05, false), (13.5, false)] {
                    let each = [(two[0], d), (two[1], 4.0)];
                    for each in [each, [each[1], each[0]]] {
                        match planned(b, each) {
                            Ok(Some(2)) if fits => {}
                            Err(named) if !fits && (limit - 0.011..=limit).contains(&named) => {}
                            got => panic!("end {end}, body {k}, {each:?}: {got:?}"),
                        }
                    }
                }
            }
        }
    }

    /// Where the wall ends in a curve at the contact line, no size is named: the end at `x` 10 bitten by
    /// a rod of radius 3 about `x` 12, `z` -4.
    #[test]
    fn a_wall_ending_in_a_curve_names_no_size() {
        let b = narrowing(0.0, 0.0);
        let f = Frame::new(
            at(12.0, -5.0, -4.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let mm = Length::from_mm;
        let rod = cx_do(|cx| scx_make::cylinder(&f.unwrap(), mm(3.0), mm(30.0), cx)).unwrap();
        let less = scx_boolean::BooleanOp::Subtract;
        let b = cx_do(|cx| scx_boolean::boolean(&b, &rod.body, less, cx))
            .unwrap()
            .body;
        let (p, q) = (edge(&b, at(5.0, 0.0, 0.0)), edge(&b, at(5.0, 9.0, 0.0)));
        for each in [[(p, 13.0), (q, 4.0)], [(q, 4.0), (p, 13.0)]] {
            assert!(planned(&b, each).is_ok(), "{each:?}");
        }
        // at 14 the straight end shows the loss: refused, and still no size named
        for each in [[(p, 14.5), (q, 4.0)], [(q, 4.0), (p, 14.5)]] {
            assert_eq!(planned(&b, each), Err(0.0), "{each:?}");
        }
    }

    /// The straight edge picked only up to `x` 5, the wall across leaning in by a half a unit down: the
    /// contact line is first reached at that stop. With 4 there, at `y - z`; growing together, where that
    /// is the size itself. The size named does not change with the size asked.
    #[test]
    fn a_chamfer_that_stops_names_the_first_loss_at_its_stop() {
        let b = split(&narrowing(0.5, 0.0), at(5.0, 0.0, 0.0));
        let (p, q) = (edge(&b, at(2.0, 0.0, 0.0)), edge(&b, at(5.0, 9.0, 0.0)));
        // down the wall, square to its edge, `z` falls by this a unit, and `y` at `x` 5 by half of it
        let falls = (1.04_f64 / 1.29).sqrt();
        let four = 9.0 + 0.5 * 4.0 * falls;
        let both = 9.0 / (1.0 - 0.5 * falls);
        for (sizes, limit) in [
            ([11.0, 4.0], four),
            ([12.0, 4.0], four),
            ([16.4, 16.4], both),
            ([18.0, 18.0], both),
        ] {
            let each = [(p, sizes[0]), (q, sizes[1])];
            for each in [each, [each[1], each[0]]] {
                let named = planned(&b, each).unwrap_err();
                assert!(
                    (limit - 0.011..=limit).contains(&named),
                    "{each:?}: {named}, not {limit}"
                );
            }
        }
    }

    /// Both chamfers stop, the straight edge's at `x` 5, the slanted one's at the square through
    /// `(6.6, 8.68)`. On the wall that leans in the two stops cross at `z` -16.64, `(5, 0.68)`, inside it and
    /// already past the straight chamfer's plane: from the size that brings the slanted one's contact
    /// line there, `16.64 sqrt(1.29 / 1.04)`, a length of it is lost. Both orders name that size.
    #[test]
    fn two_chamfers_that_stop_name_the_loss_where_their_stops_cross() {
        let b = split(&narrowing(0.5, 0.0), at(5.0, 0.0, 0.0));
        let b = split(&b, at(6.6, 8.68, 0.0));
        let (p, q) = (edge(&b, at(2.0, 0.0, 0.0)), edge(&b, at(8.0, 8.4, 0.0)));
        let limit = 16.64 * (1.29_f64 / 1.04).sqrt();
        for d in [18.4, 18.6, 19.99, 22.0, 35.0] {
            for each in [[(p, d), (q, d)], [(q, d), (p, d)]] {
                match planned(&b, each) {
                    Ok(_) if d < limit => {}
                    Err(named) if d > limit && (limit - 0.011..=limit).contains(&named) => {}
                    got => panic!("{each:?}: {got:?}, limit {limit}"),
                }
            }
        }
    }
}
