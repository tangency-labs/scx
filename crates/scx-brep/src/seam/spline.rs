// Written for solidcorex. Apache-2.0.
//! A closed B-spline face's seam, placed in the widest gap its loops leave in `u` and moved
//! there (the pin's `blend::chain_seams::spline_seam_in_gap`, `widest_gap_middle` and
//! `pcurve_u`, with `surface::spline_seam::spline_seam_at`; SolidCraft #19691).
//!
//! No rotation is the identity on a B-spline's point set, so the seam is moved in the
//! parameter instead: the net is cut at the new place and joined the other way round on the
//! old seam ([`NurbsSurface::seam_moved`]), its `u` domain `[t, t + L]` for the period `L`.
//! The point set is the same, to the rounding of the knot insertion.
//!
//! **The gap.** Each use of the face's edges, but its seam and the rims the seam ends on, is
//! read by its pcurve's `u` range ([`Curve2::extent_over`]: each side the `u` of a point of
//! the pcurve, the search proving nothing lies more than a tolerance past it), widened by
//! that tolerance, as an arc of the [`Hull`] in turns of the period from the seam. The seam
//! goes where [`place`] puts it for any closed face: the coarsest dyadic turn in the middle
//! third of the widest gap. The pin takes the gap's middle and counts only the gaps inside
//! the domain; the hull's gap across the seam is the seam's own place ([`SeamRoom::Clear`]).
//!
//! **The move.** A face that does not wrap (no seam edge) gets the moved surface and its
//! pcurves moved by whole periods into `[t, t + L]`: ids and topology stay. A face that
//! wraps has one seam edge, each end on a closed rim of the face that runs along a `v` iso
//! line (a horizontal line in `uv`) and holds no other edge there. The seam becomes the moved
//! net's iso line at `t` between the rims' `v`, its vertices move with it, and each rim
//! becomes the moved net's iso line at its `v`, started at the new vertex; their pcurves on
//! the face are those iso lines, and every face that uses a rim has its pcurves written again
//! by the exact writer. Every other pcurve of the face moves by whole periods
//! ([`shifted`](crate::pcurve::shifted)) and keeps its recorded bound. Every id is kept.
//!
//! **A rim of two arcs** (a notch breaks it; [`Region::Features`], as PF610 for a cylinder).
//! Where the seam ends between two arcs of one `v` iso line, its end slides along them: each
//! arc becomes the moved net's iso line from its far end to the new place, one grown and the
//! other shrunk. The notch's edges are in the gap's hull; a new place off the two arcs is
//! [`SeamError::Crossing`]. [`Region::Loops`] refuses such a face, as for a cylinder.
//!
//! **An extrusion** of a closed B-spline generator (the pin's procedural arm): the gap and
//! the iso lines are read on its exact net (the generator's points at both ends of `v`,
//! degree 1 across, closed in `u` where [`NurbsSurface::with_period`] proves it), and the
//! face gets the extrusion made again on the moved generator
//! ([`Surface::seam_moved`](scx_surface::Surface::seam_moved)), a procedural surface still;
//! the net's moved iso lines are the extrusion's at the same `uv`. A line or conic
//! generator is not read here.
//!
//! **A seam end on a feature** (#24728, as the `lift` module for a cone): where one
//! end lies on such a rim and the other on a feature of the face (the floor of a notch cut
//! over the seam), [`Region::Features`] leaves the feature's edges in the gap's hull and
//! takes the iso lines of the seam's loop off that rim (but those at the end) as the arcs
//! it may land on. The move first splits the one arc whose `u` span holds the new place
//! there (at the pcurve's own parameter, the edge's), ends the seam at the new vertex and
//! takes the seam's side of the loop with it (`lift::carry_onto`); the face is then read
//! again and moved as above, the end sliding nothing. The edges at the vertex it left are
//! joined where the exact writer takes them. The turn back restores the records, carries
//! the end back to the vertex it left and joins the arc's two pieces again as one pcurve
//! running on (a fitted pcurve of the face has no exact form to write anew).
//!
//! **Refused** ([`SeamError::SeamShape`]): a face with more than one seam edge, a seam
//! that ends on anything but such rims and features (a pole), both ends on features, and
//! a net closed in `v` too. A new place on no arc, or on two, is [`SeamError::Crossing`]. A pcurve the new seam would cross is [`SeamError::Crossing`].
//!
//! **Back.** [`turn_back`](super::turn_back) restores each record the move wrote, bit for
//! bit, where the face's uses are as the move left them.

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line2};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Definition, Extrusion, Generator, Surface};

use super::{FaceRead, Hull, Kept, Region, SeamError, SeamRoom, Turned, Wedge, lift, place};
use crate::document::Document;
use crate::draft::Draft;
use crate::id::{EdgeId, FaceId, VertexId};
use crate::pcurve::shifted;
use crate::record::{EdgeShape, FaceRecord, UseGeom};

/// The relative tolerance of a pcurve's `u` range, of the period.
const SPAN_TOL: f64 = 1e-9;

/// A face's closed B-spline: the surface, its net (the surface's own, or an extrusion's exact
/// net, [`extrusion_net`]), where its `u` domain starts, and its period there.
pub(super) struct Closed {
    surface: Surface,
    net: Arc<NurbsSurface<3>>,
    start: f64,
    period: f64,
}

/// The closed B-spline under `surface`: a net with a period in `u` and none in `v`, or the
/// linear extrusion of a closed B-spline generator (the pin's `spline_seam_at`, its extrusion
/// arm), read by its exact net.
pub(super) fn closed(surface: &Surface) -> Option<Closed> {
    let n = match surface {
        Surface::Nurbs(n) => Arc::clone(n),
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(e) => Arc::new(extrusion_net(e)?),
            _ => return None,
        },
        _ => return None,
    };
    let period = n.period(ParamAxis::U)?;
    if n.period(ParamAxis::V).is_some() {
        return None;
    }
    Some(Closed {
        surface: surface.clone(),
        start: n.domain().x_min(),
        period,
        net: n,
    })
}

/// The extrusion `S(u, v) = G(u) + v along` of a B-spline generator `G` as a net, exactly:
/// the generator's points at `v0` and at `v1`, degree 1 across over `[v0, v1]`, so its `u`
/// and `v` are the extrusion's, with the period in `u` [`NurbsSurface::with_period`] proves
/// where the generator closes (the extrusion's own domain carries none). `None` for a line
/// or conic generator, or one over a piece of its generator.
fn extrusion_net(e: &Extrusion) -> Option<NurbsSurface<3>> {
    let Generator::Nurbs(g) = e.generator() else {
        return None;
    };
    // A piece of the generator is not closed, whatever the whole is.
    if e.range() != g.domain() {
        return None;
    }
    let v = e.v_range();
    let (v0, v1) = (v.min(), v.max());
    let along = e.along();
    let rows = g.points().len();
    let mut pts = Vec::with_capacity(2 * rows);
    for p in g.points() {
        let p = Point3::from_array(*p);
        pts.extend([(p + along * v0).to_array(), (p + along * v1).to_array()]);
    }
    let w = match g.weights() {
        Some(w) => Some(Net::new(rows, 2, w.iter().flat_map(|&x| [x, x]).collect()).ok()?),
        None => None,
    };
    let across = KnotVector::new(1, vec![v0, v0, v1, v1]).ok()?;
    NurbsSurface::new(
        g.knot_vector().clone(),
        across,
        Net::new(rows, 2, pts).ok()?,
        w,
    )
    .ok()
    .map(NurbsSurface::with_periods)
}

/// One use of the face, by loop and place in it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct At {
    lp: usize,
    k: usize,
}

/// A rim the seam ends on: the `v` of its iso line and its pieces at the seam's end.
struct Rim {
    v: f64,
    pieces: Vec<Piece>,
}

/// A piece of a rim: its edge and use, whether the edge runs with `u`, and which side of the
/// seam it lies on.
struct Piece {
    edge: EdgeId,
    at: At,
    with_u: bool,
    side: Side,
}

/// Where a rim's piece lies about the seam, in `u` read from the old seam at the domain's
/// start.
#[derive(Clone, Copy)]
enum Side {
    /// A closed rim, round the whole period.
    Whole,
    /// An arc from its far end, at this `u` below the seam, up to the seam.
    Below(f64),
    /// An arc from the seam up to its far end, at this `u` above it.
    Above(f64),
}

/// A face's edges sorted for the move.
struct Wrap {
    /// The seam edge, its two uses and its ends' rims; `None` for a face that does not wrap,
    /// or one whose seam end is lifted.
    seam: Option<(EdgeId, [At; 2], [Rim; 2])>,
    /// A seam with one end on a feature, to lift onto an arc first (module docs).
    lift: Option<Lifting>,
    /// Every other use, with its edge.
    rest: Vec<(EdgeId, At)>,
}

/// A seam end on a feature of the face (module docs): the seam, which of its ends, the
/// vertex that end leaves, the loop that holds the seam, and the arcs it may land on.
struct Lifting {
    seam: EdgeId,
    end: usize,
    left: VertexId,
    lp: usize,
    arcs: Vec<(EdgeId, At)>,
}

fn geom(rec: &FaceRecord, at: At) -> Option<&UseGeom> {
    rec.loops
        .get(at.lp)
        .and_then(|l| l.uses.get(at.k))
        .map(|u| &u.geom)
}

/// A horizontal line pcurve: its line and interval. A degree-1 NURBS pcurve of two points
/// (as a read file records a rim's) is read as the line it is ([`Curve2::as_line`]).
fn iso_line(g: &UseGeom) -> Option<(Line2, Extent1d)> {
    match g {
        UseGeom::Pcurve { curve, interval } => curve
            .as_line()
            .filter(|l| l.direction().y == 0.0 && l.direction().x != 0.0)
            .map(|l| (l, *interval)),
        UseGeom::Point(_) => None,
    }
}

/// Which rims the move may carry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Rims {
    /// Closed rims only ([`Region::Loops`]).
    Closed,
    /// Those, and a rim broken at the seam's end into two arcs ([`Region::Features`]).
    Broken,
}

/// The face's layout ([`Wrap`]), refusing what the move cannot carry (module docs). `edges`
/// are the body's edges with their ends; a broken rim's arcs are read about the seam at
/// `from` (the domain's start, or where a lifted end landed).
fn wrap(
    read: &FaceRead,
    rec: &FaceRecord,
    c: &Closed,
    face: FaceId,
    rims: Rims,
    edges: impl Iterator<Item = (EdgeId, [VertexId; 2])>,
    from: f64,
) -> Result<Wrap, SeamError> {
    let mut uses: Vec<(EdgeId, At)> = Vec::new();
    for (lp, l) in rec.loops.iter().enumerate() {
        for (k, u) in l.uses.iter().enumerate() {
            uses.push((u.edge, At { lp, k }));
        }
    }
    let seams: Vec<_> = read.edges.iter().filter(|e| e.uses >= 2).collect();
    let Some(seam) = seams.first() else {
        return Ok(Wrap {
            seam: None,
            lift: None,
            rest: uses,
        });
    };
    let shape = |edge| SeamError::SeamShape { face, edge };
    if let Some(e) = seams.get(1) {
        return Err(shape(e.id));
    }
    let seam_uses: Vec<At> = uses
        .iter()
        .filter(|(e, _)| *e == seam.id)
        .map(|&(_, at)| at)
        .collect();
    let [s0, s1] = seam_uses[..] else {
        return Err(shape(seam.id));
    };
    if seam.ends[0] == seam.ends[1] {
        return Err(shape(seam.id));
    }
    let all: Vec<(EdgeId, [VertexId; 2])> = edges.collect();
    let one_use = |id: EdgeId| {
        let mut on_face = uses.iter().filter(|(e, _)| *e == id);
        match (on_face.next(), on_face.next()) {
            (Some(&(_, at)), None) => Ok(at),
            _ => Err(shape(id)),
        }
    };
    let rim_at = |v: VertexId| -> Result<Rim, SeamError> {
        let at_v: Vec<_> = all
            .iter()
            .filter(|(id, ends)| *id != seam.id && ends.contains(&v))
            .collect();
        match at_v[..] {
            [&(id, ends)] if ends == [v, v] => {
                let at = one_use(id)?;
                let (l, _) = geom(rec, at).and_then(iso_line).ok_or_else(|| shape(id))?;
                Ok(Rim {
                    v: l.origin().y,
                    pieces: vec![Piece {
                        edge: id,
                        at,
                        with_u: l.direction().x > 0.0,
                        side: Side::Whole,
                    }],
                })
            }
            [&(a, ea), &(b, eb)] if rims == Rims::Broken && ea[0] != ea[1] && eb[0] != eb[1] => {
                let mut v_rim = None;
                let mut pieces = Vec::new();
                for (id, ends) in [(a, ea), (b, eb)] {
                    let at = one_use(id)?;
                    let (l, ivl) = geom(rec, at).and_then(iso_line).ok_or_else(|| shape(id))?;
                    if v_rim.is_some_and(|w| w != l.origin().y) {
                        return Err(shape(id));
                    }
                    v_rim = Some(l.origin().y);
                    let (near, far) = if ends[1] == v {
                        (ivl.max(), ivl.min())
                    } else {
                        (ivl.min(), ivl.max())
                    };
                    let (un, uf) = (l.point(near).x, l.point(far).x);
                    // Read from the old seam: whole periods off.
                    let off = ((from - un) / c.period).round() * c.period;
                    let uf = uf + off;
                    let side = if uf < from {
                        Side::Below(uf)
                    } else {
                        Side::Above(uf)
                    };
                    pieces.push(Piece {
                        edge: id,
                        at,
                        with_u: l.direction().x > 0.0,
                        side,
                    });
                }
                let below = pieces.iter().filter(|p| matches!(p.side, Side::Below(_)));
                if below.count() != 1 {
                    return Err(shape(a));
                }
                Ok(Rim {
                    v: v_rim.ok_or_else(|| shape(a))?,
                    pieces,
                })
            }
            [&(id, _), ..] => Err(shape(id)),
            [] => Err(shape(seam.id)),
        }
    };
    let broken = rims == Rims::Broken;
    let [e0, e1] = seam.ends;
    let lift = |end: (usize, VertexId), rim: &Rim, e: SeamError| {
        lifting(rec, &uses, (seam.id, [s0, s1]), end, rim, &all).ok_or(e)
    };
    let rims = match (rim_at(e0), rim_at(e1)) {
        (Ok(a), Ok(b)) => [a, b],
        (Ok(rim), Err(e)) if broken => return lift((1, e1), &rim, e),
        (Err(e), Ok(rim)) if broken => return lift((0, e0), &rim, e),
        (Err(e), _) | (_, Err(e)) => return Err(e),
    };
    if rims[0].v == rims[1].v {
        return Err(shape(seam.id));
    }
    let ours: Vec<EdgeId> = rims
        .iter()
        .flat_map(|r| r.pieces.iter().map(|p| p.edge))
        .collect();
    let rest = uses
        .iter()
        .filter(|(e, _)| *e != seam.id && !ours.contains(e))
        .copied()
        .collect();
    Ok(Wrap {
        seam: Some((seam.id, [s0, s1], rims)),
        lift: None,
        rest,
    })
}

/// The layout of a seam whose end `end` (at `left`) lies on a feature and whose other end
/// lies on `rim` (module docs): the arcs it may land on are the iso lines of the seam's loop
/// off the rim's `v` that do not end at `left`. `None` where the seam's uses are in two
/// loops or no such arc is there.
fn lifting(
    rec: &FaceRecord,
    uses: &[(EdgeId, At)],
    (seam, [s0, s1]): (EdgeId, [At; 2]),
    (end, left): (usize, VertexId),
    rim: &Rim,
    edges: &[(EdgeId, [VertexId; 2])],
) -> Option<Wrap> {
    if s0.lp != s1.lp {
        return None;
    }
    let ours: Vec<EdgeId> = rim.pieces.iter().map(|p| p.edge).collect();
    let mut arcs = Vec::new();
    let mut rest = Vec::new();
    for &(edge, at) in uses {
        if edge == seam || ours.contains(&edge) {
            continue;
        }
        let at_left = edges
            .iter()
            .any(|(id, ends)| *id == edge && ends.contains(&left));
        let arc = at.lp == s0.lp
            && !at_left
            && geom(rec, at)
                .and_then(iso_line)
                .is_some_and(|(l, _)| l.origin().y != rim.v);
        if arc {
            arcs.push((edge, at));
        } else {
            rest.push((edge, at));
        }
    }
    if arcs.is_empty() {
        return None;
    }
    Some(Wrap {
        seam: None,
        lift: Some(Lifting {
            seam,
            end,
            left,
            lp: s0.lp,
            arcs,
        }),
        rest,
    })
}

/// The `u` range of a use's image, each side widened by `tol` past the proved range.
fn span(g: &UseGeom, tol: f64) -> Option<(f64, f64)> {
    match g {
        UseGeom::Pcurve { curve, interval } => {
            let e = curve.extent_over(interval.min(), interval.max(), tol)?;
            Some((e.x_min() - tol, e.x_max() + tol))
        }
        UseGeom::Point(p) => Some((p.x - tol, p.x + tol)),
    }
}

/// [`super::seam_room`] for a closed B-spline face (module docs): [`Region::Loops`] and
/// [`Region::Features`] are the face's uses but its seam and rims; a footprint or band,
/// which the pin reads only on a surface with an axis, is [`SeamError::ClosedBSpline`].
pub(super) fn room(
    read: &FaceRead,
    rec: &FaceRecord,
    c: &Closed,
    face: FaceId,
    region: &Region,
    edges: impl Iterator<Item = (EdgeId, [VertexId; 2])>,
) -> Result<SeamRoom, SeamError> {
    if !matches!(region, Region::Loops | Region::Features) {
        return Err(SeamError::ClosedBSpline { face });
    }
    let rims = if *region == Region::Features {
        Rims::Broken
    } else {
        Rims::Closed
    };
    let w = wrap(read, rec, c, face, rims, edges, c.start)?;
    let tol = SPAN_TOL * c.period;
    let mut hull = Hull::new();
    for &(_, at) in &w.rest {
        let Some((lo, hi)) = geom(rec, at).and_then(|g| span(g, tol)) else {
            return Err(SeamError::NoGap { face });
        };
        let start = ((lo - c.start) / c.period).rem_euclid(1.0);
        let width = (hi - lo) / c.period;
        hull.push((
            Wedge::Arc {
                start,
                width,
                widen: SPAN_TOL,
            },
            None,
        ));
    }
    place(&hull, face)
}

/// What [`turn_back`](super::turn_back) restores of a moved B-spline face: each use the
/// move wrote, by place, with its image and bound before and its image after.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Back {
    uses: Vec<Undo>,
}

/// One use the move wrote: its loop and place, its image and bound before, its image after.
type Undo = (usize, usize, UseGeom, Option<Arc<Recorded>>, UseGeom);

fn line(origin: Point2, dir: Vec2, face: FaceId, edge: EdgeId) -> Result<Curve2, SeamError> {
    Line2::new(origin, dir)
        .map(Curve2::Line)
        .map_err(|_| SeamError::SeamShape { face, edge })
}

/// [`super::turn_seam`] for a closed B-spline face, moved by `by` turns of its period
/// (module docs). All or nothing.
pub(super) fn turn(
    draft: &mut Draft,
    face: FaceId,
    read: FaceRead,
    c: &Closed,
    by: f64,
    doc: Document,
) -> Result<Turned, SeamError> {
    let record = |draft: &Draft| {
        draft
            .face(face)
            .map(|f| f.record().clone())
            .ok_or_else(|| SeamError::Absent {
                entity: face.into(),
            })
    };
    let rec = record(draft)?;
    let mut w = wrap(
        &read,
        &rec,
        c,
        face,
        Rims::Broken,
        draft.edges().map(|e| (e.id(), e.ends())),
        c.start,
    )?;
    let Some(l) = w.lift.take() else {
        return laid(draft, face, (read, rec, w), c, by, doc);
    };
    // The seam's end leaves the feature for the one arc at the new place first; the move
    // then slides nothing there.
    let to = c.start + by * c.period;
    let onto = landing(&rec, &l, to, c.period, face)?;
    let input = draft
        .edge(l.seam)
        .and_then(|e| e.shape().cloned())
        .ok_or(SeamError::Pending { edge: l.seam })?;
    let start = draft.clone();
    let shape = || SeamError::SeamShape { face, edge: l.seam };
    let lifted = |draft: &mut Draft| {
        let ends = lift::Ends {
            seam: l.seam,
            end: l.end,
            left: l.left,
            at: l.lp,
        };
        let carried = lift::carry_onto(draft, face, ends, onto).ok_or_else(shape)?;
        let rec = record(draft)?;
        let read = super::read_draft(draft, face, doc.resolution().zone().mm())?;
        let edges = draft.edges().map(|e| (e.id(), e.ends()));
        let w = wrap(&read, &rec, c, face, Rims::Broken, edges, to)?;
        if w.seam.is_none() || w.lift.is_some() {
            return Err(shape());
        }
        let mut t = laid(draft, face, (read, rec, w), c, by, doc)?;
        t.joins = super::chain::join_left(draft, l.left, doc);
        t.slid = true;
        t.lifted = Some((carried, input));
        Ok(t)
    };
    let out = lifted(draft);
    if out.is_err() {
        *draft = start;
    }
    out
}

/// Where the lifted end of `l` lands for the seam at `to`: the one arc whose `u` span holds
/// `to` (whole periods off), and its parameter there (a use's pcurve runs over its edge's
/// interval). [`SeamError::Crossing`] where none or more than one holds it.
fn landing(
    rec: &FaceRecord,
    l: &Lifting,
    to: f64,
    period: f64,
    face: FaceId,
) -> Result<lift::Onto, SeamError> {
    let mut found = None;
    for &(edge, at) in &l.arcs {
        let Some((line, ivl)) = geom(rec, at).and_then(iso_line) else {
            continue;
        };
        let dx = line.direction().x;
        let step = (period / dx).abs();
        let s = ivl.min() + ((to - line.origin().x) / dx - ivl.min()).rem_euclid(step);
        if !(s > ivl.min() && s < ivl.max()) {
            continue;
        }
        if found.is_some() {
            return Err(SeamError::Crossing { face, edge });
        }
        found = Some(lift::Onto { arc: edge, t: s });
    }
    found.ok_or(SeamError::Crossing { face, edge: l.seam })
}

/// [`turn`] of a face laid out by [`wrap`] with no end to lift.
fn laid(
    draft: &mut Draft,
    face: FaceId,
    (read, rec, w): (FaceRead, FaceRecord, Wrap),
    c: &Closed,
    by: f64,
    doc: Document,
) -> Result<Turned, SeamError> {
    let net_err = |cause| SeamError::Spline { face, cause };
    let to = c.start + by * c.period;
    // the net moved; an extrusion's generator moved with it, the extrusion made again over
    // the shifted range, whose exact net is the moved net
    let moved = c.net.seam_moved(ParamAxis::U, to).map_err(net_err)?;
    let now = match &c.surface {
        Surface::Procedural(_) => c
            .surface
            .seam_moved(to)
            .map_err(|cause| SeamError::Surface { face, cause })?,
        _ => Surface::Nurbs(Arc::new(moved.clone())),
    };
    let period = c.period;
    let t = moved.domain().x_min();
    let mut writes: Vec<(At, UseGeom)> = Vec::new();
    let mut edges: Vec<(EdgeId, EdgeShape, EdgeShape)> = Vec::new();
    let mut vertices: Vec<(VertexId, Point3, Point3)> = Vec::new();
    let mut neighbours: Vec<FaceId> = Vec::new();
    for &(edge, at) in &w.rest {
        let Some(g) = geom(&rec, at) else { continue };
        let (lo, hi) = span(g, 0.0).ok_or(SeamError::Crossing { face, edge })?;
        let m = ((t - lo) / period).ceil();
        if !(lo + m * period >= t && hi + m * period <= t + period) {
            return Err(SeamError::Crossing { face, edge });
        }
        if m == 0.0 {
            continue;
        }
        let now = match g {
            UseGeom::Pcurve { curve, interval } => UseGeom::Pcurve {
                curve: shifted(curve, [m, 0.0], [Some(period), None])
                    .ok_or(SeamError::SeamShape { face, edge })?,
                interval: *interval,
            },
            UseGeom::Point(p) => UseGeom::Point(Point2::new(p.x + m * period, p.y)),
        };
        writes.push((at, now));
    }
    if let Some((seam, seam_uses, rims)) = &w.seam {
        let iso = moved.iso(ParamAxis::U, t).map_err(net_err)?;
        let shape_err = || SeamError::SeamShape { face, edge: *seam };
        let (v0, v1) = (rims[0].v, rims[1].v);
        let dom = iso.domain();
        if !(dom.contains_value(v0, 0.0) && dom.contains_value(v1, 0.0)) {
            return Err(shape_err());
        }
        let up = v0 < v1;
        let (curve, interval, dir) = if up {
            (iso, Extent1d::new(v0, v1), 1.0)
        } else {
            (iso.reversed(), Extent1d::new(-v0, -v1), -1.0)
        };
        let interval = interval.ok_or_else(shape_err)?;
        let curve = Curve::Nurbs(Arc::new(curve));
        let ends = [curve.point(interval.min()), curve.point(interval.max())];
        let before = draft
            .edge(*seam)
            .and_then(|e| e.shape().cloned())
            .ok_or(SeamError::Pending { edge: *seam })?;
        let seam_ends = draft
            .edge(*seam)
            .map(crate::view::Edge::ends)
            .ok_or_else(shape_err)?;
        for (v, p) in seam_ends.into_iter().zip(ends) {
            let was = draft
                .vertex(v)
                .map(|x| x.record().point)
                .ok_or_else(|| SeamError::Absent { entity: v.into() })?;
            vertices.push((v, was, p));
        }
        edges.push((*seam, before, EdgeShape::Curve { curve, interval }));
        // The use nearer the old domain's start goes to the new start.
        for &at in seam_uses {
            let u = match geom(&rec, at) {
                Some(UseGeom::Pcurve { curve, interval }) => {
                    curve.point(0.5 * (interval.min() + interval.max())).x
                }
                _ => return Err(shape_err()),
            };
            let at_u = if u - c.start < c.start + period - u {
                t
            } else {
                t + period
            };
            let pc = line(Point2::new(at_u, 0.0), Vec2::new(0.0, dir), face, *seam)?;
            writes.push((
                at,
                UseGeom::Pcurve {
                    curve: pc,
                    interval,
                },
            ));
        }
        for rim in rims {
            let iso = moved.iso(ParamAxis::V, rim.v).map_err(net_err)?;
            for piece in &rim.pieces {
                let err = |edge| SeamError::Crossing { face, edge };
                // The piece's new `u` span in `[t, t + L]`.
                let into = |u: f64| u + ((t - u) / period).ceil() * period;
                let (lo, hi) = match piece.side {
                    Side::Whole => (t, t + period),
                    Side::Below(far) => {
                        let lo = into(far);
                        let above = rim.pieces.iter().find_map(|p| match p.side {
                            Side::Above(u) => Some(u),
                            _ => None,
                        });
                        // The new seam must lie on the two arcs: past this one's far end,
                        // short of the other's, read the same way round from it.
                        if !above.is_some_and(|u| lo > t && u - far > t + period - lo) {
                            return Err(err(piece.edge));
                        }
                        (lo, t + period)
                    }
                    Side::Above(far) => {
                        let hi = into(far);
                        if !(hi > t && hi < t + period) {
                            return Err(err(piece.edge));
                        }
                        (t, hi)
                    }
                };
                let shape_err = || SeamError::SeamShape {
                    face,
                    edge: piece.edge,
                };
                let (curve, interval, dir) = if piece.with_u {
                    (iso.clone(), Extent1d::new(lo, hi), 1.0)
                } else {
                    (iso.reversed(), Extent1d::new(-hi, -lo), -1.0)
                };
                let interval = interval.ok_or_else(shape_err)?;
                let before = draft
                    .edge(piece.edge)
                    .and_then(|e| e.shape().cloned())
                    .ok_or(SeamError::Pending { edge: piece.edge })?;
                if let Some(e) = draft.edge(piece.edge) {
                    for f in e.fins().map(|f| f.face) {
                        if f != face && !neighbours.contains(&f) {
                            neighbours.push(f);
                        }
                    }
                }
                edges.push((
                    piece.edge,
                    before,
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(Arc::new(curve)),
                        interval,
                    },
                ));
                let pc = line(
                    Point2::new(0.0, rim.v),
                    Vec2::new(dir, 0.0),
                    face,
                    piece.edge,
                )?;
                writes.push((
                    piece.at,
                    UseGeom::Pcurve {
                        curve: pc,
                        interval,
                    },
                ));
            }
        }
    }
    let mut back = Back { uses: Vec::new() };
    for (at, after) in &writes {
        let Some(u) = rec.loops.get(at.lp).and_then(|l| l.uses.get(at.k)) else {
            continue;
        };
        back.uses
            .push((at.lp, at.k, u.geom.clone(), u.bound.clone(), after.clone()));
    }
    let backup = draft.clone();
    let shapes: Vec<_> = edges.iter().map(|(id, _, s)| (*id, s.clone())).collect();
    let points: Vec<_> = vertices.iter().map(|&(id, _, p)| (id, p)).collect();
    let wrapped_edges: Vec<EdgeId> = edges.iter().map(|(id, _, _)| *id).collect();
    write(
        draft,
        face,
        now.clone(),
        &shapes,
        &points,
        writes
            .iter()
            .map(|(at, g)| {
                // The seam's and rims' new images are exact iso lines: no bound.
                let exact = rec
                    .loops
                    .get(at.lp)
                    .and_then(|l| l.uses.get(at.k))
                    .is_some_and(|u| wrapped_edges.contains(&u.edge));
                (at.lp, at.k, g.clone(), exact.then_some(None))
            })
            .collect(),
    );
    for &f in &neighbours {
        if let Err(cause) = draft.write_pcurves(f, &doc) {
            *draft = backup;
            return Err(SeamError::Pcurves { face: f, cause });
        }
    }
    Ok(Turned {
        face,
        by,
        was: read.surface,
        now,
        edges,
        vertices,
        neighbours,
        joins: Vec::new(),
        carried_whole: false,
        slid: false,
        lifted: None,
        spline: Some(back),
    })
}

/// A use's new image, and its new bound where it changes (`Some(None)`: none).
type UseWrite = (usize, usize, UseGeom, Option<Option<Arc<Recorded>>>);

/// Writes the face's surface and uses, the edges' shapes and the vertices' points.
fn write(
    draft: &mut Draft,
    face: FaceId,
    surface: Surface,
    shapes: &[(EdgeId, EdgeShape)],
    points: &[(VertexId, Point3)],
    uses: Vec<UseWrite>,
) {
    for (id, s) in shapes {
        if let Some(g) = draft.edge_mut(*id) {
            g.shape = s.clone();
        }
    }
    for &(id, p) in points {
        if let Some(v) = draft.vertex_mut(id) {
            v.point = p;
        }
    }
    draft.edit_face(face, |r| {
        r.surface = surface;
        for (lp, k, g, bound) in uses {
            if let Some(u) = r.loops.get_mut(lp).and_then(|l| l.uses.get_mut(k)) {
                u.geom = g;
                if let Some(b) = bound {
                    u.bound = b;
                }
            }
        }
    });
}

/// Whether a moved face can go back: every use the move wrote is as it left it.
pub(super) fn plan_back(draft: &Draft, face: FaceId, back: &Back) -> Result<(), Kept> {
    let Some(f) = draft.face(face) else {
        return Err(Kept::Replaced);
    };
    let rec = f.record();
    let same = back.uses.iter().all(|(lp, k, _, _, after)| {
        rec.loops
            .get(*lp)
            .and_then(|l| l.uses.get(*k))
            .is_some_and(|u| u.geom == *after)
    });
    if same { Ok(()) } else { Err(Kept::Moved) }
}

/// Moves `t`'s face back ([`plan_back`] held): every record as it was before the move, and
/// the rims' other faces' pcurves written again. All or nothing.
pub(super) fn write_back(
    draft: &mut Draft,
    t: &Turned,
    back: &Back,
    doc: Document,
) -> Result<(), SeamError> {
    let backup = draft.clone();
    let shapes: Vec<_> = t.edges.iter().map(|(id, s, _)| (*id, s.clone())).collect();
    let points: Vec<_> = t.vertices.iter().map(|&(id, p, _)| (id, p)).collect();
    write(
        draft,
        t.face,
        t.was.clone(),
        &shapes,
        &points,
        back.uses
            .iter()
            .map(|(lp, k, g, b, _)| (*lp, *k, g.clone(), Some(b.clone())))
            .collect(),
    );
    for &f in &t.neighbours {
        if let Err(cause) = draft.write_pcurves(f, &doc) {
            *draft = backup;
            return Err(SeamError::Pcurves { face: f, cause });
        }
    }
    Ok(())
}
