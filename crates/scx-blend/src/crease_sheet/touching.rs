// Written for solidcorex. Apache-2.0.
//! The crease trim of whole rims that touch (row `PF6404`, issue 1086): one lamina of every
//! rim's round, two of them meeting in a sharp line at each point where their rims touch
//! (decision D97).
//!
//! **Each rim's round** is written as a ring by itself, over whole arcs: every arc's round
//! traced on past the ends of both its faces, its net placed over the arc, and two arcs that
//! follow each other sharing the section at the vertex between them, proved one within the
//! tolerance ([`super::written`]).
//!
//! **The sharp line.** Two circles of one radius that touch at a point are each other's image in
//! the plane through that point square to the line between their centres. If the wall between
//! them is its own image too, so are the two rounds, and they meet in that plane. Each ring is cut
//! there and keeps the side its own rim is on. The plane is only where the line is looked for:
//! that the rounds do meet there is proved, not read off the faces. The line the one ring is cut
//! in is proved to lie on the other's round as well, within the tolerance, and both then have
//! it as their edge. Where it does not (a wall that is not alike on the two sides) nothing is
//! made.
//!
//! Cutting each ring by a plane keeps clear of the crossing of the two rounds themselves, which
//! has no angle at its ends: both are tangent to the wall there, and so to each other, and don't
//! tell where on it the line ends. The plane crosses each of them, and the wall, at a wide angle.
//!
//! **Which side a piece is on** is read at one point inside it, and that tells nothing of the rest of
//! it: a plane that crosses a face twice beside a place where it only touches may leave a thin piece
//! uncut. So each piece is proved to lie on its side whole, within the tolerance ([`one_side`]), and a
//! cut that leaves one on both sides is not taken. That is all it proves: that the pieces are cut
//! through where the plane goes, not that the rounds meet, which the line's own proof tells.
//!
//! The lamina is then sewn into the body as any crease sheet is ([`super::trimmed_in`]).

use scx_boolean::BooleanError;
use scx_brep::{Face, UseGeom, UvSide};
use scx_curve::CurveError;
use scx_num::budget::Stop;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::UnitVec3;
use scx_nurbs_surface::ParamAxis;
use scx_stitch::{Seam, StitchError, stitch_along};
use scx_surface::{PcurveAim, PcurveFitError, spline_pcurve};

use super::{
    Bend, BlendAsk, Brep, Budget, CreaseSheet, Creased, Curve, Cut, Cx, EdgeId, EdgeShape, Entity,
    Exhausted, Extent1d, FaceId, GeomError, InsertError, Origin, Placed, Point3, Recorded, START,
    SheetFace, Surface, Tool, Want, place, section_plane, split_faces, trimmed_in, written,
};
use crate::balance::on_balance;
use crate::{Trace, TraceError};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// An arc of a rim, its ask, and whether the rim runs it from its start to its end.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Arc1 {
    pub(crate) edge: EdgeId,
    pub(crate) ask: usize,
    pub(crate) forward: bool,
}

/// A whole rim to round, its arcs asked for one radius in one ask or in several.
#[derive(Debug, Clone)]
pub(crate) struct Rim {
    /// Its arcs in turn, round to the first again.
    pub(crate) arcs: Vec<Arc1>,
}

/// Where two rims touch: their places among the rims, and the plane their rounds meet in, its
/// normal toward the first.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Touch {
    pub(crate) rims: [usize; 2],
    pub(crate) plane: Cut,
}

/// Why [`rims_trim`] makes nothing: the rounds are not made to meet at the touch of this place, or,
/// with none named, are not made or not sewn in.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Uncut(pub(crate) Option<usize>);

/// A rim's round cut back where it meets its neighbours'.
struct Ring {
    sheet: CreaseSheet,
    /// The edges each cut left, with the touch it was made for.
    cuts: BTreeMap<usize, Vec<EdgeId>>,
}

/// One step of `budget`, the stop asked.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn step(budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    steps(1, budget, stop)
}

/// `n` steps at once ([`step`]).
fn steps(n: u64, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    stop.check()?;
    Ok(budget.charge(n)?)
}

/// What a pass over the whole of `body` is charged: a unit a face and an edge.
fn whole(body: &Brep) -> u64 {
    body.faces().len() as u64 + body.edges().len() as u64
}

/// The error of a curve's reading that ran out or was stopped; `None` for one it does not tell.
const fn ended(e: &CurveError) -> Option<InsertError> {
    match e {
        CurveError::Exhausted(x) => Some(InsertError::Exhausted(*x)),
        CurveError::Stopped => Some(InsertError::Stopped),
        _ => None,
    }
}

/// `body` with every one of `rims` rounded, those that touch meeting in a sharp line (module
/// docs). The splits of the rings, the stitch of the lamina and its trim into the body are on
/// `budget` with the rest; what they do not note in the scratch themselves is the caller's to note.
///
/// # Errors
///
/// An arc whose round is not planned or traced ([`InsertError::Plan`]), a spent budget or a
/// stop.
pub(crate) fn rims_trim(
    body: &Brep,
    asks: &[BlendAsk],
    (rims, touches): (&[Rim], &[Touch]),
    reads: crate::Reads<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<Creased, Uncut>, InsertError> {
    let mut cuts: Vec<Vec<(usize, Cut)>> = vec![Vec::new(); rims.len()];
    for (k, t) in touches.iter().enumerate() {
        step(budget, cx.stop)?;
        let c = t.plane;
        for (rim, normal) in t.rims.into_iter().zip([c.normal, -c.normal]) {
            if let Some(cuts) = cuts.get_mut(rim) {
                cuts.push((k, Cut { normal, ..c }));
            }
        }
    }
    let mut rings: Vec<Ring> = Vec::with_capacity(rims.len());
    for (k, (rim, cuts)) in rims.iter().zip(&cuts).enumerate() {
        let Some(mut sheet) = ring(body, asks, rim, reads, budget, cx)? else {
            return Ok(Err(Uncut(None)));
        };
        steps(rim.arcs.len() as u64, budget, cx.stop)?;
        let ask_of: BTreeMap<EdgeId, usize> = rim.arcs.iter().map(|a| (a.edge, a.ask)).collect();
        for f in &mut sheet.faces {
            step(budget, cx.stop)?;
            (f.chain, f.ask) = (k, ask_of.get(&f.edge).copied().unwrap_or(f.ask));
        }
        let Some(ring) = cut_back(sheet, cuts, budget, cx)? else {
            return Ok(Err(Uncut(None)));
        };
        rings.push(ring);
    }
    let mut seams = Vec::new();
    for (k, t) in touches.iter().enumerate() {
        let Some(found) = met(&mut rings, k, t.rims, budget, cx)? else {
            return Ok(Err(Uncut(Some(k))));
        };
        seams.extend(found);
    }
    let Some(sheet) = joined(rings, &seams, budget, cx)? else {
        return Ok(Err(Uncut(None)));
    };
    // its passes over the body and the sheet, beside the operations it runs
    steps(whole(body) + whole(&sheet.body), budget, cx.stop)?;
    let made = trimmed_in(body, &sheet, budget, cx)?;
    Ok(made.ok_or(Uncut(None)))
}

/// The round of the whole of `rim` as one ring. `None` where the trace of an arc is not one run,
/// or a net or a section two arcs share is not proved within the tolerance.
// perf: each arc is planned and traced by itself
fn ring(
    body: &Brep,
    asks: &[BlendAsk],
    rim: &Rim,
    reads: crate::Reads<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<CreaseSheet>, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    let tol = tolerance.mm();
    let mut placed: Vec<Placed> = Vec::with_capacity(rim.arcs.len());
    for arc in &rim.arcs {
        let (Some(edge), Some(ask)) = (body.edge(arc.edge), asks.get(arc.ask)) else {
            return Ok(None);
        };
        let mut fins = edge.fins();
        let (EdgeShape::Curve { interval, .. }, Some(a), Some(b)) =
            (edge.shape(), fins.next(), fins.next())
        else {
            return Ok(None);
        };
        let one = [BlendAsk {
            edges: vec![arc.edge],
            size: ask.size.clone(),
            section: ask.section,
        }];
        let plan = crate::plan::plan_continuing(
            body,
            &one,
            [a.face, b.face],
            [None; 2],
            tolerance,
            budget,
            cx.stop,
            reads,
            cx.promotes(),
        )
        .map_err(InsertError::Plan)?;
        let [planned] = plan.chains() else {
            return Ok(None);
        };
        let Some([run]) = planned.trace().map(Trace::runs) else {
            return Ok(None);
        };
        if planned.bend() != Bend::Convex {
            return Ok(None);
        }
        let ts: Vec<f64> = (0..=START)
            .map(|i| interval.evaluate(i as f64 / START as f64))
            .collect();
        let pieces = match crate::trace::station_reach(body, run).and_then(|over| {
            crate::trace::pieces(
                body,
                run,
                over,
                &ts,
                tol,
                &mut crate::trace::FeetFound::default(),
                budget,
                cx.stop,
            )
        }) {
            Ok(Some(p)) => p,
            Err(TraceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(TraceError::Stopped) => return Err(InsertError::Stopped),
            Ok(None) | Err(_) => return Ok(None),
        };
        let mut these = Vec::with_capacity(pieces.len());
        for mut p in pieces {
            // the run goes on past the arc's ends: the ring has the arc's own round alone
            p.over = [p.over[0].max(interval.min()), p.over[1].min(interval.max())];
            if p.over[0] >= p.over[1] {
                continue;
            }
            let Some(net) = place(&p, run, (arc.forward, None), tol, budget, cx)? else {
                return Ok(None);
            };
            these.push(net);
        }
        if !arc.forward {
            these.reverse();
        }
        placed.extend(these);
    }
    written(placed, Bend::Convex, true, tol, budget, cx)
}

/// The round `sheet` of a rim cut by the plane of each of its touches (`cuts`, each with its
/// touch's place, its normal toward the rim), the pieces on the rim's own side of all of them kept.
/// `None` where a cut is refused, or a piece is not proved to be on one side of every plane.
fn cut_back(
    sheet: CreaseSheet,
    cuts: &[(usize, Cut)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Ring>, InsertError> {
    if cuts.is_empty() {
        let cuts = BTreeMap::new();
        return Ok(Some(Ring { sheet, cuts }));
    }
    let mut planes: Vec<Surface> = Vec::with_capacity(cuts.len());
    for (_, c) in cuts {
        step(budget, cx.stop)?;
        let Some(plane) = section_plane(*c) else {
            return Ok(None);
        };
        planes.push(plane);
    }
    let tools: Vec<Tool<'_>> = planes.iter().map(Tool::Surface).collect();
    let asked: Vec<FaceId> = sheet.faces.iter().map(SheetFace::face).collect();
    let split = on_balance(
        budget,
        cx,
        |cx| split_faces(&sheet.body, &asked, &tools, cx),
        |r| r.as_ref().map_or(0, |d| d.report.work),
    )?;
    let done = match split {
        Ok(done) => done,
        Err(BooleanError::Exhausted { limit }) => return Err(Exhausted { limit }.into()),
        Err(BooleanError::Cancelled) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let res = cx.doc.resolution();
    let near = [res.zone(), res.approx()].map(Length::mm);
    let Some(gone) = past_a_cut(&done.body, cuts, near, budget, cx.stop)? else {
        return Ok(None);
    };
    let (mut faces, mut blends) = (Vec::new(), Vec::new());
    for (f, blend) in sheet.faces.iter().zip(&sheet.blends) {
        step(budget, cx.stop)?;
        let pieces = (done.changes.faces.split_of(f.face))
            .map_or_else(|| vec![f.face], |s| s.pieces.clone());
        steps(pieces.len() as u64, budget, cx.stop)?;
        for face in pieces.into_iter().filter(|p| !gone.contains(p)) {
            faces.push(SheetFace { face, ..f.clone() });
            blends.push(blend.clone());
        }
    }
    let gone: Vec<FaceId> = gone.into_iter().collect();
    steps(whole(&done.body), budget, cx.stop)?;
    let Ok(body) = done.body.without_faces(&gone, cx.doc) else {
        return Ok(None);
    };
    // the edges each plane left, the planes the operands after the sheet
    let mut left: Vec<Vec<EdgeId>> = vec![Vec::new(); cuts.len()];
    for (e, os) in &done.changes.edges.created {
        steps(1 + os.as_slice().len() as u64, budget, cx.stop)?;
        if body.edge(*e).is_none() {
            continue;
        }
        let by: BTreeSet<usize> = (os.as_slice().iter())
            .filter_map(|o| match o {
                Origin::Operand(op, Entity::Face(_)) => (op.raw() as usize).checked_sub(1),
                _ => None,
            })
            .collect();
        for tool in by {
            if let Some(edges) = left.get_mut(tool) {
                edges.push(*e);
            }
        }
    }
    let cuts = cuts.iter().map(|c| c.0).zip(left).collect();
    let sheet = CreaseSheet {
        body,
        faces,
        blends,
        ..sheet
    };
    Ok(Some(Ring { sheet, cuts }))
}

/// The faces of `body`, a round split by the planes of `cuts`, that lie past one of them. `None` where one
/// is not proved to be on one side of every plane: its inner point is within `zone` of it, or all of it is
/// not on that point's side within `tol` ([`one_side`]).
///
/// # Errors
///
/// A spent budget or a stop.
fn past_a_cut(
    body: &Brep,
    cuts: &[(usize, Cut)],
    [zone, tol]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<FaceId>>, InsertError> {
    let mut gone: BTreeSet<FaceId> = BTreeSet::new();
    for f in body.faces() {
        steps(1 + cuts.len() as u64, budget, stop)?;
        match f.read_region_within(budget, stop) {
            Ok(()) => {}
            Err(e) => return ended(&e).map_or(Ok(None), Err),
        }
        let Some(p) = f.inner_point_by(|n| steps(n, budget, stop))? else {
            return Ok(None);
        };
        for (_, c) in cuts {
            let Some(n) = c.normal.normalized() else {
                return Ok(None);
            };
            let d = (p - c.at).dot(n.into());
            if d.is_nan() || d.abs() <= zone {
                return Ok(None);
            }
            let own = if d < 0.0 { -n } else { n };
            if !one_side(f, (c.at, own), tol, budget, stop)? {
                return Ok(None);
            }
            if d < 0.0 {
                gone.insert(f.id());
            }
        }
    }
    Ok(Some(gone))
}

/// The most cells [`one_side`] reads of one face.
const MOST_CELLS: u32 = 1 << 12;

/// Whether all of `face` is proved to lie on the side of the plane through `at` that `up` points to,
/// or within `tol` of the plane.
///
/// Its edges by the enclosed heights of their curves. Over the inside the height has its least value on
/// the edges unless it has one of its own, where neither of its slopes along the surface has a sign: the
/// parts of the face that are not proved higher are halved until each has such a slope or is proved off
/// the face. What the halvings do not settle is not proved.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: a few pieces an edge and a few cells a face, unless the plane is all but tangent to it
fn one_side(
    face: Face<'_>,
    (at, up): (Point3, UnitVec3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    for u in face.uses() {
        step(budget, stop)?;
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return Ok(false);
        };
        let low = match curve.heights_over(*interval, at, up, tol / 8.0, budget, stop) {
            Ok(r) => r.map(|r| r.least.lo),
            Err(e) => return ended(&e).map_or(Ok(false), Err),
        };
        if !low.is_some_and(|x| x >= -tol) {
            return Ok(false);
        }
    }
    let uv = match face.uv_enclosure_within(budget, stop) {
        Ok(Some(uv)) => uv,
        Ok(None) => return Ok(false),
        Err(e) => return ended(&e).map_or(Ok(false), Err),
    };
    let (surface, n) = (face.surface(), up.into());
    let level = [(at.x, up.x), (at.y, up.y), (at.z, up.z)]
        .into_iter()
        .fold(Ivl::from(0.0), |sum, (a, n)| {
            sum + Ivl::from(a) * Ivl::from(n)
        });
    let mut cells = vec![uv];
    let mut read = 0;
    while let Some(cell) = cells.pop() {
        step(budget, stop)?;
        read += 1;
        if read > MOST_CELLS {
            return Ok(false);
        }
        // a cell that ends where a slope may step is read past it
        let past = surface.past_steps(cell, uv);
        let mut wide = true;
        if let Some(a) = surface.along(n, past.uv) {
            let slope = |axis, d| {
                let d = past.told(axis, d);
                d.lo > 0.0 || d.hi < 0.0
            };
            if (a.range - level).lo >= -tol
                || slope(ParamAxis::U, a.du)
                || slope(ParamAxis::V, a.dv)
                || face.side_of_cell(cell) == Some(UvSide::Outside)
            {
                continue;
            }
            let (w, h) = (cell.x_max() - cell.x_min(), cell.y_max() - cell.y_min());
            wide = a.du.mag() * w >= a.dv.mag() * h;
        }
        let Some(halves) = halved(cell, wide) else {
            return Ok(false);
        };
        cells.extend(halves);
    }
    Ok(true)
}

/// `cell` cut in the middle, across `u` where `wide`; `None` where it has no middle.
fn halved(cell: Extent2d, wide: bool) -> Option<[Extent2d; 2]> {
    let (lo, hi) = (cell.min(), cell.max());
    let (mx, my) = (0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    let middle = if wide {
        lo.x < mx && mx < hi.x
    } else {
        lo.y < my && my < hi.y
    };
    let halves = if wide {
        [
            Extent2d::from_bounds(lo.x, lo.y, mx, hi.y)?,
            Extent2d::from_bounds(mx, lo.y, hi.x, hi.y)?,
        ]
    } else {
        [
            Extent2d::from_bounds(lo.x, lo.y, hi.x, my)?,
            Extent2d::from_bounds(lo.x, my, hi.x, hi.y)?,
        ]
    };
    middle.then_some(halves)
}

/// The edges the two `rims` that touch at the touch `touch` meet in, by pairs: the second
/// ring's each drawn as the first's, once that is proved to lie on the second's round within the
/// tolerance (module docs). `None` where it is not, or the two cuts are not in as many pieces.
fn met(
    rings: &mut [Ring],
    touch: usize,
    rims: [usize; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<Seam>>, InsertError> {
    step(budget, cx.stop)?;
    let of = |r: &Ring| r.cuts.get(&touch).cloned().unwrap_or_default();
    let [Some(first), Some(second)] = rims.map(|r| rings.get(r)) else {
        return Ok(None);
    };
    let (mine, mut others) = (of(first), of(second));
    if mine.is_empty() || mine.len() != others.len() {
        return Ok(None);
    }
    steps(mine.len() as u64, budget, cx.stop)?;
    let lines: Vec<(EdgeId, Drawn)> = (mine.iter())
        .filter_map(|&e| Some((e, Drawn::of(&first.sheet.body, e)?)))
        .collect();
    if lines.len() != mine.len() {
        return Ok(None);
    }
    let mut at = second.sheet.body.clone();
    let mut seams = Vec::with_capacity(lines.len());
    for (e, line) in lines {
        // that it is the same line is for the proof
        let Some(k) = nearest(&at, &others, &line, budget, cx.stop)? else {
            return Ok(None);
        };
        let other = others.swap_remove(k);
        let Some(next) = redrawn(&at, other, &line, budget, cx)? else {
            return Ok(None);
        };
        at = next;
        seams.push(Seam {
            sheets: rims,
            edges: [e, other],
        });
    }
    if let Some(ring) = rings.get_mut(rims[1]) {
        ring.sheet.body = at;
    }
    Ok(Some(seams))
}

/// The place among the edges `of` of `body` of the one whose ends are the nearest to `line`'s, the first of
/// such; a step an edge.
///
/// # Errors
///
/// A spent budget or a stop.
fn nearest(
    body: &Brep,
    of: &[EdgeId],
    line: &Drawn,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, InsertError> {
    let mut least: Option<(usize, f64)> = None;
    for (k, e) in of.iter().enumerate() {
        step(budget, stop)?;
        let far = Drawn::of(body, *e).map_or(f64::INFINITY, |d| line.apart(&d).0);
        if least.is_none_or(|(_, l)| far.total_cmp(&l).is_lt()) {
            least = Some((k, far));
        }
    }
    Ok(least.map(|(k, _)| k))
}

/// The curve of an edge as it is drawn, with the edge's own record.
struct Drawn {
    curve: Curve,
    over: Extent1d,
    accuracy: Option<Arc<Recorded>>,
}

impl Drawn {
    fn of(body: &Brep, e: EdgeId) -> Option<Self> {
        let e = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        Some(Self {
            curve: curve.clone(),
            over: *interval,
            accuracy: e.accuracy().copied().map(Arc::new),
        })
    }

    fn ends(&self) -> [Point3; 2] {
        [self.over.min(), self.over.max()].map(|t| self.curve.point(t))
    }

    /// How far the ends of `other` are from this one's, added, and whether both run the same way:
    /// the way in which they are the nearer.
    fn apart(&self, other: &Self) -> (f64, bool) {
        let ([a, b], [p, q]) = (self.ends(), other.ends());
        let (along, against) = (a.distance(p) + b.distance(q), a.distance(q) + b.distance(p));
        (along.min(against), along <= against)
    }
}

/// `body` with its open edge `edge` drawn as `line`, proved to lie on the edge's face within the
/// tolerance, the proof recorded with its pcurve there. `None` where it is not proved.
// perf: one pcurve fitted, one gap certified and the ring finished again for each piece of a sharp line
fn redrawn(
    body: &Brep,
    edge: EdgeId,
    line: &Drawn,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let res = cx.doc.resolution();
    let tol = res.approx().mm();
    let Some((was, face)) = Drawn::of(body, edge).zip(
        body.edge(edge)
            .and_then(|e| e.fins().next())
            .map(|f| f.face),
    ) else {
        return Ok(None);
    };
    let Some(surface) = body.face(face).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    let aim = PcurveAim::within(tol);
    let pcurve = match spline_pcurve(&line.curve, &surface, line.over, aim, res, budget, cx.stop) {
        Ok(fit) => fit.curve(),
        Err(PcurveFitError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(PcurveFitError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let on = [(&surface, &pcurve)];
    let bound = match crate::geom::on_surfaces(&on, &line.curve, line.over, tol, budget, cx.stop) {
        Ok(Some(b)) => b,
        Err(GeomError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(GeomError::Stopped) => return Err(InsertError::Stopped),
        Ok(None) | Err(_) => return Ok(None),
    };
    let (_, along) = line.apart(&was);
    // the whole body is finished again for each piece of a line
    steps(whole(body), budget, cx.stop)?;
    let mut draft = body.edit();
    let Some(e) = draft.edge_mut(edge) else {
        return Ok(None);
    };
    e.shape = EdgeShape::Curve {
        curve: line.curve.clone(),
        interval: line.over,
    };
    e.accuracy.clone_from(&line.accuracy);
    if !along {
        e.ends.reverse();
    }
    let edited = draft.edit_face(face, |f| {
        for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if u.edge == edge {
                u.geom = UseGeom::Pcurve {
                    curve: pcurve.clone(),
                    interval: line.over,
                };
                u.bound = Some(bound.clone());
                if !along {
                    u.sense = u.sense.reversed();
                }
            }
        }
    });
    if edited.is_none() {
        return Ok(None);
    }
    Ok(draft.finish(cx.doc).ok().map(|(body, _)| body))
}

/// `rings` sewn into one lamina along `seams`. `None` where one of them is not joined.
fn joined(
    rings: Vec<Ring>,
    seams: &[Seam],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<CreaseSheet>, InsertError> {
    let parts: Vec<&Brep> = rings.iter().map(|r| &r.sheet.body).collect();
    let gap = cx.doc.resolution().approx();
    let sewn = on_balance(
        budget,
        cx,
        |cx| stitch_along(&parts, seams, gap, Want::Sheets, cx),
        |r| r.as_ref().map_or(0, |s| s.done.report.work),
    )?;
    let sewn = match sewn {
        Ok(s) => s,
        Err(StitchError::Exhausted { limit }) => return Err(Exhausted { limit }.into()),
        Err(StitchError::Cancelled) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    if sewn.report.joined.len() != seams.len() {
        return Ok(None);
    }
    // where each face of a sheet after the first went
    let mut made: BTreeMap<(usize, FaceId), FaceId> = BTreeMap::new();
    for (g, os) in &sewn.done.changes.faces.created {
        for o in os.as_slice() {
            step(budget, cx.stop)?;
            if let Origin::Operand(op, Entity::Face(f)) = o {
                made.entry((op.raw() as usize, *f)).or_insert(*g);
            }
        }
    }
    let (mut faces, mut blends) = (Vec::new(), Vec::new());
    for (k, r) in rings.iter().enumerate() {
        for (f, blend) in r.sheet.faces.iter().zip(&r.sheet.blends) {
            step(budget, cx.stop)?;
            // the first sheet's faces keep their ids
            let face = if k == 0 {
                Some(f.face)
            } else {
                made.get(&(k, f.face)).copied()
            };
            let Some(face) = face.filter(|g| sewn.done.body.face(*g).is_some()) else {
                return Ok(None);
            };
            faces.push(SheetFace { face, ..f.clone() });
            blends.push(blend.clone());
        }
    }
    let stops = rings.iter().any(|r| r.sheet.stops);
    let Some(first) = rings.into_iter().next() else {
        return Ok(None);
    };
    Ok(Some(CreaseSheet {
        body: sewn.done.body,
        faces,
        blends,
        stops,
        ..first.sheet
    }))
}

#[cfg(test)]
mod tests;
