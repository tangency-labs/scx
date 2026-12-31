// Written for solidcorex. Apache-2.0.
//! A blend whose end face cuts the section where its foot changes support (#2724).
//!
//! A foot that crosses a smooth edge changes support there: over the flat beside a round it is held
//! to the flat, over the round to the round. Where the chain ends on an end face, the section at
//! that change has a foot on either side of the end face's plane as soon as the edge between the two
//! faces is crossed beside the end: inside the body past the rim's own last section, or off the
//! body, on the edge's line run on, before it. The blend's two pieces then both reach the end face,
//! and the end face cuts their shared section between its feet. A blend that ends on one piece only
//! has the wrong support in the corner there.
//!
//! [`parted_end`] tells the case from the sections alone: the chain's end run is marched on past its
//! end face, its supports changed over each smooth seam and over the seam's line run on
//! ([`crate::trace::pieces`]), and a change whose feet the end face parts is one. The blend is then the
//! sheet of those pieces ([`sheet_of`]), run on past the end faces, cut by them and by the body's walls,
//! and sewn in. A concave chain's sheet stands outside the material: its end face grows by the flat
//! piece between the sheet's cut and the edges it had there ([`grown`]). Where the sheet is refused the
//! blend is, by name: it is never built on one piece, but where the two supports are not told apart
//! ([`Parting::Close`]).

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_check::{Finding, Undecided};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{Inside, Lies, START, sheet_of, trimmed_in};
use crate::balance::Share;
use crate::chain::Link;
use crate::crease_trim::{Creased, Cut, end_face_plane};
use crate::geom::{GeomError, on_surfaces};
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, open_face};
use crate::trace::{Chord, Run, SeamSection};
use crate::{BlendAsk, Corner, CornerKind, EndKind, InsertError, Plan, Trace, TraceError};

/// How many times an end run is marched farther before its sections are taken not to pass the end
/// face.
const FARTHER: usize = 24;

/// How many steps the run is marched in where its supports are told apart, and how many places are
/// read between two of its sections ([`parting`]).
const FINE: usize = 64;
const BETWEEN: usize = 8;

/// How far inside the end face, in zones, a changing foot may be for the general route to take it as
/// on that face (within two, the edge's and the face's) and hold it to the support left: with one to
/// spare. From half a zone in, the sheet's edge from the change to the end face is no longer than
/// its ends' zones, and neither route is right ([`Parting::Hair`]).
const AT_END: f64 = 3.0;

/// How far, in sizes of the blend, a smooth edge's end on the end face may stand from the chain's end
/// for its line to be crossed there.
const NEAR: f64 = 8.0;

/// One end of a chain on a flat end face.
struct End<'a> {
    run: &'a Run,
    /// Whether the chain's end is the top end of the run's parameters.
    top: bool,
    vertex: VertexId,
    face: FaceId,
    cut: Cut,
}

/// The two ends of `planned`'s open chain, each on one flat end face; `None` for one that is not.
/// Only an end that `plan` puts on the faces across the vertex is cut by one of them. A chain that
/// meets other blends is closed by their corner, and one whose edge runs on smoothly by a cap across
/// it: the one plane beside it is the wall run on there, or another blend's support.
fn ends<'a>(
    body: &Brep,
    plan: &Plan,
    planned: &'a crate::plan::Planned,
    trace: &'a Trace,
) -> [Option<End<'a>>; 2] {
    let links = planned.chain().links();
    let mut faces: Vec<FaceId> = Vec::new();
    for r in trace.runs() {
        faces.extend(r.pieces().faces(body));
        faces.extend(r.faces());
    }
    [true, false].map(|start| {
        if planned.chain().is_closed() {
            return None;
        }
        let link = if start { links.first() } else { links.last() }?;
        let run = trace
            .runs()
            .iter()
            .find(|r| link.pieces().same(r.pieces()))?;
        let edge = body.edge(link.lead())?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let [a, b] = edge.ends();
        let first = start == link.is_forward();
        let vertex = if first { a } else { b };
        // no corner where the chain ran on to an edge not asked
        let across = |c: &Corner| {
            let kind = c.kind();
            matches!(kind, CornerKind::End(EndKind::OnEndFace | EndKind::RunsOut))
        };
        if !plan.corner(vertex).is_none_or(across) {
            return None;
        }
        let keep = curve.point(interval.mid());
        let (face, cut) = end_face_plane(body, vertex, &faces, keep)?;
        Some(End {
            run,
            top: !first,
            vertex,
            face,
            cut,
        })
    })
}

/// Whether `f` lies on a plane.
fn flat(body: &Brep, f: FaceId) -> bool {
    let of = body.face(f).map(scx_brep::Face::surface);
    matches!(of, Some(Surface::Plane(_)))
}

/// Whether a foot that crosses a smooth edge from `f` to `g` stays on one surface: the edge only
/// parts it, as it does two planes that meet smoothly.
fn one_support(body: &Brep, f: FaceId, g: FaceId) -> bool {
    flat(body, f) && flat(body, g) || crate::past_opening::one_surface(body, f, g)
}

/// Whether `run` is a chamfer along one straight edge between two planes. Beside an earlier round
/// that the end face parts its section over, it is held to the two planes (row `PF11635`), so its
/// support is not changed here.
fn flat_chamfer(body: &Brep, run: &Run) -> bool {
    let line = body.edge(run.lead()).is_some_and(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let tol = body.resolution().approx().mm();
        curve.line_within(*interval, tol).is_some()
    });
    run.blend().section() == Section::Chord
        && line
        && run.pieces().faces(body).all(|f| flat(body, f))
}

/// Whether a smooth edge of a face the end's run lies on ends on the end face near the chain's end,
/// where the foot could cross its line.
// perf: the end is marched only beside such an edge
fn beside_a_seam(
    body: &Brep,
    end: &End<'_>,
    planned: &crate::plan::Planned,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let size = end.run.blend().size().length().mm();
    let Some(at) = body.vertex(end.vertex).map(scx_brep::Vertex::point) else {
        return Ok(false);
    };
    let on_end = |e: EdgeId| {
        body.edge(e).is_some_and(|x| {
            x.ends().into_iter().any(|v| {
                body.vertex(v).is_some_and(|v| {
                    v.point().distance(at) <= NEAR * size
                        && v.edges().any(|y| y.fins().any(|f| f.face == end.face))
                })
            })
        })
    };
    let one = |e: EdgeId| {
        let of = (body.edge(e).into_iter()).flat_map(scx_brep::Edge::fins);
        let of: Vec<FaceId> = of.map(|f| f.face).collect();
        matches!(of[..], [f, g] if one_support(body, f, g))
    };
    let faces: Vec<FaceId> = (end.run.pieces().faces(body))
        .chain(end.run.faces())
        .chain(planned.rolled().iter().flat_map(Run::faces))
        .collect();
    let mut read: Vec<EdgeId> = Vec::new();
    for f in faces {
        for lp in body.face(f).into_iter().flat_map(scx_brep::Face::loops) {
            for u in lp.uses() {
                let e = u.record().edge;
                if read.contains(&e) || end.run.covers(e) || !on_end(e) {
                    continue;
                }
                read.push(e);
                if one(e) {
                    continue;
                }
                match crate::sides(body, e, size, budget, cx.stop) {
                    Err(TraceError::Smooth { .. }) => return Ok(true),
                    Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                    Err(TraceError::Stopped) => return Err(InsertError::Stopped),
                    _ => {}
                }
            }
        }
    }
    Ok(false)
}

/// An end run marched on past its end face.
struct Past {
    /// The parameter it is marched to, where its whole section is past the end face.
    to: f64,
    /// The run's whole reach then.
    over: [f64; 2],
    /// The sections where its support changes, in increasing parameter.
    seams: Vec<SeamSection>,
}

/// What an end face does to the sections where the support changes, the more telling later.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Parting {
    /// It cuts none of them.
    Clear,
    /// It cuts one, and the two supports are not told apart within it.
    Close,
    /// It passes one within a few zones of the foot that changes, inside the body.
    Hair,
    /// It cuts one, and the two supports are apart within it.
    Told,
}

/// What `end`'s face does to the sections of `out` where the support changes.
///
/// A blend that keeps its support past a change of it differs from the one that changes it. The two
/// supports touch along the seam, so they part from each other with the square of the way past it: a
/// change just inside the end face leaves no place where they are told apart, and the blend run on
/// over one of them is right. Read over the sections marched from the change on: how far the foot of
/// the blend that keeps its support is from the support it should have changed to, less where only
/// the part of the section by the other foot is inside, against the approximation.
///
/// [`Parting::Told`] where the pieces are not known.
///
/// # Errors
///
/// A spent budget or a stop.
fn parting(
    body: &Brep,
    end: &End<'_>,
    out: &Past,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Parting, InsertError> {
    let zone = cx.doc.resolution().zone().mm();
    let depth = |q: Point3| (q - end.cut.at).dot(end.cut.normal);
    // perf: the pieces are marched only where a section may be cut
    let cut = |c: &Chord| {
        let [a, b] = c.feet.map(depth);
        a.min(b) <= AT_END * zone && a.max(b) > zone
    };
    if !out.seams.iter().any(|(_, c)| cut(c)) {
        return Ok(Parting::Clear);
    }
    let tol = cx.doc.resolution().approx().mm();
    let [lo, hi] = out.over;
    let ts: Vec<f64> = (0..=FINE)
        .map(|i| lo + (hi - lo) * (i as f64) / (FINE as f64))
        .collect();
    let mut pieces = match crate::trace::pieces(body, end.run, out.over, &ts, tol, budget, cx.stop)
    {
        Ok(Some(p)) => p,
        Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(InsertError::Stopped),
        _ => return Ok(Parting::Told),
    };
    let mut seams: Vec<&SeamSection> = out.seams.iter().collect();
    if pieces.len() != seams.len() + 1 {
        return Ok(Parting::Told);
    }
    // on towards the end
    if !end.top {
        seams.reverse();
        pieces.reverse();
        for p in &mut pieces {
            p.met.reverse();
        }
    }
    let mut most = Parting::Clear;
    for ((_, at), (left, next)) in (seams.iter()).zip(pieces.iter().zip(pieces.iter().skip(1))) {
        if !cut(at) {
            continue;
        }
        let ([a, b], [c, d]) = (left.faces, next.faces);
        let first = match (a == c, b == d) {
            (false, true) => true,
            (true, false) => false,
            _ => return Ok(Parting::Told),
        };
        let (was, now, kept) = if first { (a, c, d) } else { (b, d, c) };
        if one_support(body, was, now) {
            continue;
        }
        let [Some(was), Some(now), Some(kept)] = [was, now, kept].map(|f| body.face(f)) else {
            return Ok(Parting::Told);
        };
        let [x, y] = at.feet.map(depth);
        let (changed, other) = if first { (x, y) } else { (y, x) };
        let cuts = if other <= zone || changed <= 0.5 * zone {
            Parting::Told
        } else if changed <= AT_END * zone {
            Parting::Hair
        } else {
            continue;
        };
        let mut seed = [Point2::new(0.0, 0.0); 2];
        for ((s, q), uv) in left.blend.supports().iter().zip(at.feet).zip(&mut seed) {
            let Ok(on) = s.surface().invert(q, None, None, budget, cx.stop) else {
                return Ok(Parting::Told);
            };
            *uv = on.foot().at;
        }
        // the section before: the root of how far the supports are apart, and the feet's depths. The
        // change is the first: a rim so long that the next section is past the end face has no other
        let mut before = [0.0, changed, other];
        let mut apart_there = false;
        for &(t, [u, v]) in &next.met {
            budget.charge(2)?;
            cx.stop.check()?;
            // the section on the support left, or where it has none the one on the support changed to
            let ([foot, held], onto) = if let Ok(s) = left.blend.station_from(t, seed) {
                seed = s.uv();
                let [a, b] = s.feet();
                (if first { [a, b] } else { [b, a] }, now)
            } else {
                let (u, v) = if first { (u, v) } else { (v, u) };
                ([now.surface().point(u), kept.surface().point(v)], was)
            };
            let Ok(on) = (onto.surface()).invert(foot, None, None, budget, cx.stop) else {
                return Ok(Parting::Told);
            };
            let x1 = on.foot().point.distance(foot).sqrt();
            let (y1, z1) = (depth(foot), depth(held));
            let [x0, y0, z0] = before;
            for k in 0..=BETWEEN {
                let w = k as f64 / BETWEEN as f64;
                let at = |from: f64, to: f64| from + w * (to - from);
                let (apart, foot, other) = (at(x0, x1), at(y0, y1), at(z0, z1));
                let part = if foot >= 0.0 {
                    1.0
                } else if other > 0.0 {
                    other / (other - foot)
                } else {
                    0.0
                };
                apart_there |= part * apart * apart > tol;
            }
            before = [x1, y1, z1];
        }
        most = most.max(match (apart_there, cuts) {
            (true, cuts) => cuts,
            (false, Parting::Told) => Parting::Close,
            (false, _) => Parting::Clear,
        });
    }
    Ok(most)
}

/// `end`'s run marched on until its section is past the end face; `None` where a station does not
/// solve or the section does not pass it.
fn past(
    body: &Brep,
    end: &End<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Past>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let told = |e: TraceError| match e {
        TraceError::Exhausted(x) => Err(InsertError::Exhausted(x)),
        TraceError::Stopped => Err(InsertError::Stopped),
        _ => Ok(None),
    };
    let mut over = match crate::trace::station_reach(body, end.run) {
        Ok(o) => o,
        Err(e) => return told(e),
    };
    // how far inside the end face each foot is
    let inside = |c: &Chord| c.feet.map(|q| (q - end.cut.at).dot(end.cut.normal));
    let most = |c: &Chord| {
        let [a, b] = inside(c);
        a.max(b)
    };
    let step = (over[1] - over[0]) / START as f64;
    let beyond = 0.05 * end.run.blend().size().length().mm();
    // the march before, once its section was past the end face: how far past, and what it told
    let mut held: Option<(f64, Past)> = None;
    for _ in 0..FARTHER {
        cx.stop.check()?;
        let [lo, hi] = over;
        let ts: Vec<f64> = (0..=START)
            .map(|i| lo + (hi - lo) * (i as f64) / (START as f64))
            .collect();
        let (at, seams) =
            match crate::trace::chords_and_seams(body, end.run, &ts, tol, budget, cx.stop) {
                Ok(x) => x,
                Err(e) => return told(e),
            };
        let (last, before) = if end.top {
            (at.last(), at.len().checked_sub(2).and_then(|i| at.get(i)))
        } else {
            (at.first(), at.get(1))
        };
        let (Some(last), Some(before)) = (last, before) else {
            return Ok(None);
        };
        let by = most(last);
        // the edge turns back to the end face: no section stands farther past it than the last one
        if let Some((was, out)) = held.take()
            && was <= by
        {
            return Ok(Some(out));
        }
        let left = by + beyond;
        if by < 0.0 {
            let to = if end.top { hi } else { lo };
            let out = Past { to, over, seams };
            if left <= 0.0 {
                return Ok(Some(out));
            }
            held = Some((by, out));
        }
        let rate = (most(before) - most(last)) / ((hi - lo) / START as f64);
        let on = if rate > 0.0 {
            (1.2 * left / rate).clamp(0.05 * step, 2.0 * step)
        } else {
            step
        };
        if end.top {
            over[1] += on;
        } else {
            over[0] -= on;
        }
    }
    Ok(None)
}

/// The longest piece of an end face's edge, in zones, that the end face's cut runs on over
/// ([`to_corners`]): every point of it is within a zone of one of its ends, which are on the cut.
const PIECE: f64 = 2.0;

/// A short piece of an edge between the corner a cut starts at and where the cut meets that edge
/// again, and the cut to run on over it.
struct Short {
    piece: EdgeId,
    cut: EdgeId,
    /// The corner, and the vertex at the second meet.
    ends: [VertexId; 2],
    /// Whether the cut's lower end is the one at the second meet.
    low: bool,
    /// The cut's parameter at the corner.
    to: f64,
}

/// `open`, the body less what the blend takes, with each cut on an end face of `ends` run on to its
/// corner. A round leaves its supports at a tangent, so its cut runs along the end face's edge there,
/// closer to it than either is made. The two may meet again a hair past the corner. The edge's piece
/// between the two meets is then left on the end face, and no edge of `inside` is beside it. Where it is
/// no longer than [`PIECE`] zones it is taken out. The cut is one curve and holds its own corner.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn to_corners(
    inside: &Inside,
    open: Brep,
    ends: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let of = |b: &Brep, e: EdgeId| match b.edge(e)?.shape() {
        EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
        EdgeShape::Collapsed => None,
    };
    let on = inside.on().iter().filter(|(_, lies)| match lies {
        Lies::On(faces) => faces.iter().any(|f| ends.contains(f)),
        _ => false,
    });
    let cuts: Vec<(Curve, Extent1d)> = on.filter_map(|(e, _)| of(inside.body(), *e)).collect();
    let zone = cx.doc.resolution().zone().mm();
    let tol = cx.doc.resolution().approx().mm();
    let mut budget = cx.budget();
    let mut found: Vec<Short> = Vec::new();
    for e in open.edges() {
        cx.stop.check()?;
        budget.charge(1)?;
        let Some((curve, over)) = of(&open, e.id()) else {
            continue;
        };
        let [p, m, q] = [over.min(), over.mid(), over.max()].map(|t| curve.point(t));
        if e.fins().len() != 1 || p.distance(m) + m.distance(q) > PIECE * zone {
            continue;
        }
        let [a, b] = e.ends();
        for [corner, meet] in [[a, b], [b, a]] {
            let (Some(at), Some(v)) = (open.vertex(corner), open.vertex(meet)) else {
                continue;
            };
            let mut others = v.edges().filter(|x| x.id() != e.id());
            let (Some(x), None) = (others.next(), others.next()) else {
                continue;
            };
            let Some((curve, over)) = of(&open, x.id()).filter(|_| x.fins().len() == 1) else {
                continue;
            };
            let [lower, upper] = x.ends();
            let low = lower == meet;
            let whole = cuts.iter().filter(|(c, _)| *c == curve).find_map(|(_, w)| {
                let to = if low { w.min() } else { w.max() };
                let on = if low {
                    to < over.min()
                } else {
                    over.max() < to
                };
                (on && curve.point(to).distance(at.point()) <= zone).then_some(to)
            });
            if let Some(to) = whole.filter(|_| lower != upper) {
                found.push(Short {
                    piece: e.id(),
                    cut: x.id(),
                    ends: [corner, meet],
                    low,
                    to,
                });
                break;
            }
        }
    }
    if found.is_empty() {
        return Ok(open);
    }
    let mut draft = open.edit();
    for s in &found {
        let [corner, meet] = s.ends;
        let Some((x, face)) =
            (draft.edge(s.cut)).and_then(|x| Some((x.geometry().clone(), x.fins().next()?.face)))
        else {
            return Ok(open);
        };
        let EdgeShape::Curve { curve, interval } = x.shape else {
            return Ok(open);
        };
        let over = if s.low {
            Extent1d::new(s.to, interval.max())
        } else {
            Extent1d::new(interval.min(), s.to)
        };
        let image = open.face(face).and_then(|f| {
            let u = f.uses().find(|u| u.record().edge == s.cut)?;
            match &u.record().geom {
                UseGeom::Pcurve { curve, .. } => Some((f.surface(), curve.clone())),
                UseGeom::Point(_) => None,
            }
        });
        let (Some(over), Some((surface, image))) = (over, image) else {
            return Ok(open);
        };
        let on = [(surface, &image)];
        let bound = match on_surfaces(&on, &curve, over, tol, &mut budget, cx.stop) {
            Ok(Some(b)) => b,
            Err(GeomError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(GeomError::Stopped) => return Err(InsertError::Stopped),
            Ok(None) | Err(_) => return Ok(open),
        };
        let written = draft.edit_face(face, |rec| {
            for l in &mut rec.loops {
                l.uses.retain(|u| u.edge != s.piece);
                for u in l.uses.iter_mut().filter(|u| u.edge == s.cut) {
                    u.geom = UseGeom::Pcurve {
                        curve: image.clone(),
                        interval: over,
                    };
                    u.bound = Some(Arc::clone(&bound));
                }
            }
        });
        let Some(x) = draft.edge_mut(s.cut).filter(|_| written.is_some()) else {
            return Ok(open);
        };
        x.shape = EdgeShape::Curve {
            curve,
            interval: over,
        };
        x.ends = x.ends.map(|v| if v == meet { corner } else { v });
        if draft.remove_edge(s.piece).is_none() || draft.remove_vertex(meet).is_none() {
            return Ok(open);
        }
    }
    Ok(draft.finish(cx.doc).map_or(open, |(b, _)| b))
}

/// One edge of a flat piece: the edge as the piece writes it, and its two ends.
type Side = (RegionEdge, [Point3; 2]);

/// The flat pieces the end faces `ends` grow by beside a concave chain's sheet, each with its end
/// face: between the sheet's cut on the end face's plane (`inside`'s edges past it) and the edges of
/// the end face that `open`, the body less what the sheet stands on, leaves free. `None` where they
/// do not close to loops of one end face each.
pub(super) fn grown(
    inside: &Inside,
    open: &Brep,
    ends: &[FaceId],
    doc: Document,
) -> Option<Vec<(Brep, FaceId)>> {
    let side = |e: scx_brep::Edge<'_>| -> Option<Side> {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let at = [interval.min(), interval.max()].map(|t| curve.point(t));
        let edge = RegionEdge {
            curve: curve.clone(),
            over: *interval,
            ends: [0, 1],
            accuracy: e.accuracy().map(|r| Arc::new(*r)),
        };
        Some((edge, at))
    };
    let mut left: Vec<(Side, Option<FaceId>)> = Vec::new();
    for (e, lies) in inside.on() {
        if matches!(lies, Lies::Past(_)) {
            left.push((side(inside.body().edge(*e)?)?, None));
        }
    }
    for e in open.edges() {
        let mut fins = e.fins();
        if let (Some(fin), None) = (fins.next(), fins.next())
            && ends.contains(&fin.face)
        {
            left.push((side(e)?, Some(fin.face)));
        }
    }
    let near = doc.resolution().zone().mm();
    let mut out = Vec::new();
    while let Some(((first, [from, mut to]), mut face)) = left.pop() {
        // round the loop, each side from the last one's end
        let mut points = vec![from, to];
        let mut edges = vec![first];
        let mut uses = vec![forward(0)];
        while to.distance(from) > near {
            let next = left
                .iter()
                .position(|((_, at), _)| at.iter().any(|p| p.distance(to) <= near))?;
            let ((mut edge, [a, b]), of) = left.swap_remove(next);
            let turned = a.distance(to) > near;
            to = if turned { a } else { b };
            let here = points.len() - 1;
            let there = if to.distance(from) <= near {
                0
            } else {
                points.push(to);
                here + 1
            };
            edge.ends = if turned { [there, here] } else { [here, there] };
            uses.push(RegionUse {
                sense: if turned {
                    Sense::Reversed
                } else {
                    Sense::Forward
                },
                ..forward(edges.len())
            });
            edges.push(edge);
            if of.is_some() && face.is_some() && of != face {
                return None;
            }
            face = face.or(of);
        }
        let g = face?;
        let surface = open.face(g)?.surface().clone();
        let (piece, _) = open_face(&points, edges, RegionFace { surface, uses }, doc).ok()?;
        out.push((piece, g));
    }
    Some(out)
}

/// A use of the edge `edge` as it runs, its pcurve left to the writer.
const fn forward(edge: usize) -> RegionUse {
    RegionUse {
        edge,
        sense: Sense::Forward,
        pcurve: None,
        bound: None,
    }
}

/// The edge of the chain [`cut_seam`] refused, where `refused` is its refusal.
pub(crate) fn cut_seam_refused(refused: &InsertError) -> Option<EdgeId> {
    match refused {
        InsertError::Unrolled {
            overflow,
            why: crate::RollWhy::PartedEnd { .. },
        } => match **overflow {
            crate::Overflow::Off { edge, .. } => Some(edge),
            _ => None,
        },
        _ => None,
    }
}

/// An end face that cuts the section a chain's foot changes support at.
#[derive(Clone, Copy)]
pub(crate) struct Parted {
    chain: usize,
    /// The chain's edge at that end, or where the chain ran on to it the first one asked.
    edge: EdgeId,
    face: FaceId,
    /// Whether the change is within the body, a few zones from the end face ([`Parting::Hair`]).
    hair: bool,
}

/// The last end face that cuts the section a chain of `plan` changes support at; `None` where none
/// does. Where the two supports are not told apart there ([`Parting::Close`]) the blend on one of
/// them is right as well: that end is named only where `close` asks for it.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn parted_end(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    close: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Parted>, InsertError> {
    let mut parted = None;
    for (chain, planned) in plan.chains().iter().enumerate() {
        let Some(trace) = planned.trace() else {
            continue;
        };
        for end in ends(body, plan, planned, trace).iter().flatten() {
            if flat_chamfer(body, end.run) || !beside_a_seam(body, end, planned, budget, cx)? {
                continue;
            }
            let Some(out) = past(body, end, budget, cx)? else {
                continue;
            };
            let cuts = parting(body, end, &out, budget, cx)?;
            if cuts > Parting::Close || close && cuts == Parting::Close {
                let asked =
                    |e: &EdgeId| (asks.get(planned.ask())).is_some_and(|a| a.edges.contains(e));
                let lead = end.run.lead();
                let leads = planned.chain().links().iter().map(Link::lead);
                parted = Some(Parted {
                    chain,
                    edge: core::iter::once(lead)
                        .chain(leads)
                        .find(asked)
                        .unwrap_or(lead),
                    face: end.face,
                    hair: cuts == Parting::Hair,
                });
            }
        }
    }
    Ok(parted)
}

/// `body` with `plan`'s one chain, which has the end `parted`, built as the sheet of its pieces.
///
/// # Errors
///
/// [`InsertError::Unrolled`] ([`cut_seam_refused`]) where the sheet is refused, as it is of more
/// than one chain, where the change is a hair inside the end face, or its corner on the end face is not told ([`corners_told`]); a spent budget or a
/// stop.
pub(crate) fn cut_seam(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    parted: Parted,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let Parted {
        chain,
        edge,
        face,
        hair,
    } = parted;
    let refused = InsertError::Unrolled {
        overflow: Box::new(crate::Overflow::Off { chain, edge, face }),
        why: crate::RollWhy::PartedEnd { face },
    };
    // its edge from the change to the end face would be about as long as a zone
    if hair {
        return Err(refused);
    }
    let tolerance = cx.doc.resolution().approx();
    let reads = plan.reads(cx.settings.proofs);
    let Some(rolled) = super::planned_past(body, asks, reads, tolerance, budget, cx)? else {
        return Err(refused);
    };
    let [planned] = rolled.chains() else {
        return Err(refused);
    };
    let Some(trace) = planned.trace() else {
        return Err(refused);
    };
    let mut to = [None; 2];
    for (slot, end) in to.iter_mut().zip(ends(body, &rolled, planned, trace)) {
        let Some(end) = end else { continue };
        *slot = past(body, &end, budget, cx)?.map(|p| p.to);
    }
    let Some(sheet) = sheet_of(body, &rolled, to, budget, cx)? else {
        return Err(refused);
    };
    let Some(made) = trimmed_in(body, &sheet, (Share::Apart, &mut *budget), cx)? else {
        return Err(refused);
    };
    if corners_told(body, &made.0, cx)? {
        Ok(made)
    } else {
        Err(refused)
    }
}

/// Whether the new edges of `made` are told apart from the edges beside them on every face. A round
/// leaves its supports at a tangent, and so does its cut on an end face the edges there: a
/// change of support within a hair of the end face puts two corners so close along that tangent
/// that the edges between them cannot be told to keep their order.
///
/// # Errors
///
/// A spent budget or a stop.
fn corners_told(body: &Brep, made: &Brep, cx: &mut Cx<'_>) -> Result<bool, InsertError> {
    let new = |f: FaceId| {
        let uses = made.face(f).into_iter().flat_map(scx_brep::Face::loops);
        uses.flat_map(|l| l.uses().map(|u| u.record().edge))
            .any(|e| body.edge(e).is_none())
    };
    let loops = scx_check::loops_cross(made, cx).map_err(crate::room::lift)?;
    let crossed = loops.list.iter().any(|f| match *f {
        Finding::LoopsCross { face, .. } | Finding::EdgesOverlap { face, .. } => new(face),
        _ => false,
    });
    let open = loops.undecided.iter().any(|u| match *u {
        Undecided::LoopsCross { face, .. } => new(face),
        _ => false,
    });
    Ok(!crossed && !open)
}
