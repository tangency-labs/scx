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

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_check::{Finding, Undecided};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;

use scx_num::frame::Sense;
use scx_num::invert::Foot;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Section;
use scx_surface::{PcurveAim, PcurveFit, PcurveFitError, Surface, fit_pcurve};

use super::{
    CreaseSheet, Inside, Lies, START, no_foot, no_geometry, sheet_of, trimmed_in, unbuilt,
};
use crate::chain::Link;
use crate::crease_trim::{Creased, Cut, end_face, plane_cut, turned};
use crate::flat::pay;
use crate::geom::on_surfaces;
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, open_face};
use crate::trace::{Chord, FeetFound, Run, SeamSection};
use crate::{BlendAsk, Corner, CornerKind, EndKind, InsertError, Plan, Trace, TraceError};

/// How many times an end run is marched farther before its sections are taken not to pass the end
/// face.
const FARTHER: usize = 24;

/// How many times the march is taken half way back to the last one that solved ([`past`]).
const HALVED: usize = 8;

/// How far, in sizes of the blend, a spline is run on past its face ([`parted_on_wider`]).
/// Halved where the blend does not plan on it so far.
const WIDER: [f64; 3] = [4.0, 2.0, 1.0];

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

/// The sine of the angle within which a flat's normal is taken as along a rim's axis
/// ([`rim_on_flat`]).
const ALONG: f64 = 1e-6;

/// One end of a chain on an end face.
struct End<'a> {
    run: &'a Run,
    /// The faces across the smooth edges there ([`across_seams`]).
    across: BTreeSet<FaceId>,
    /// Whether the run is along a hole's or boss's rim on a flat ([`rim_on_flat`]) that runs on
    /// smoothly into another face there, as into a corner's round, and no support runs on smoothly
    /// into the end face. Only there is a change of support read where the end face or a support is a
    /// spline or the end face is curved, and where the march stops short or loses a change. Any other
    /// end is read as drawn, on a flat end face, and left to the other routes where that doesn't tell.
    rim: bool,
    /// Whether the chain's end is the top end of the run's parameters.
    top: bool,
    face: FaceId,
    by: By<'a>,
}

/// The flat whose hole or boss has `run`'s own edge as its rim: the edge is a circle, and the face's normal
/// is along its axis half way round. `None` where there is none, or it isn't told.
///
/// # Errors
///
/// A spent budget or a stop.
fn rim_on_flat(
    body: &Brep,
    run: &Run,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, InsertError> {
    let Some(edge) = body.edge(run.lead()) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: curve @ Curve::Circle(c),
        interval,
    } = edge.shape()
    else {
        return Ok(None);
    };
    let axis = c.frame().z().as_vec();
    let along = |n: Vec3| n.cross(axis).length() <= ALONG;
    let q = curve.point(interval.mid());
    for fin in edge.fins() {
        pay(1, budget, stop)?;
        let Some(face) = body.face(fin.face) else {
            continue;
        };
        let flat = match face.surface() {
            Surface::Plane(p) => along(p.frame().z().as_vec()),
            s @ Surface::Nurbs(_) => foot_on(s, q, budget, stop)?
                .and_then(|on| s.normal(on.at, [Approach::Above; 2]))
                .is_some_and(|n| along(n.as_vec())),
            _ => false,
        };
        if flat {
            return Ok(Some(fin.face));
        }
    }
    Ok(None)
}

/// The point of `s` nearest `q`; `None` where none is found.
///
/// # Errors
///
/// A spent budget or a stop.
fn foot_on(
    s: &Surface,
    q: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot<Point2>>, InsertError> {
    match s.invert(q, None, None, budget, stop) {
        Ok(on) => Ok(Some(*on.foot())),
        Err(e) => no_foot(e).map(|()| None),
    }
}

/// What an end face is where the sections are held against it.
enum By<'a> {
    /// A plane, or a spline proved one within the approximation.
    Plane(Cut),
    /// Any other surface, its natural normal times the sign toward the side kept. It cuts no sheet
    /// here ([`cut_seam`]).
    Curved(&'a Surface, f64),
}

impl By<'_> {
    /// How far inside the end face `q` is; `None` where a curved one has no foot for it.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn depth(
        &self,
        q: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, InsertError> {
        let (s, sign) = match self {
            Self::Plane(cut) => return Ok(Some((q - cut.at).dot(cut.normal))),
            Self::Curved(s, sign) => (s, *sign),
        };
        let Some(on) = foot_on(s, q, budget, stop)? else {
            return Ok(None);
        };
        let n = s.normal(on.at, [Approach::Above; 2]);
        Ok(n.map(|n| sign * (q - on.point).dot(n.as_vec())))
    }

    /// [`By::depth`] of both feet of a section.
    fn depths(
        &self,
        c: &Chord,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[f64; 2]>, InsertError> {
        let [a, b] = c.feet;
        let at = [self.depth(a, budget, stop)?, self.depth(b, budget, stop)?];
        Ok(at[0].zip(at[1]).map(|(a, b)| [a, b]))
    }
}

/// The end face `face` as sections are held against it, `keep` on the side kept; `None` where that side is
/// not told.
fn by<'a>(
    body: &'a Brep,
    face: FaceId,
    keep: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<By<'a>>, InsertError> {
    let Some(s) = body.face(face).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    if let Some(cut) = proved_cut(body, face, keep, budget, cx)? {
        return Ok(Some(By::Plane(cut)));
    }
    let side = By::Curved(s, 1.0).depth(keep, budget, cx.stop)?;
    Ok(side
        .filter(|d| d.abs() > cx.doc.resolution().zone().mm())
        .map(|d| By::Curved(s, d.signum())))
}

/// The plane of `face`, or the one a spline there is proved within the approximation, its normal turned
/// toward `keep`; `None` where it is neither.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn proved_cut(
    body: &Brep,
    face: FaceId,
    keep: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Cut>, InsertError> {
    if let Some(cut) = plane_cut(body, face, keep) {
        return Ok(Some(cut));
    }
    let Some(acc) = Accuracy::new(cx.doc.resolution().approx()) else {
        return Ok(None);
    };
    crate::flat::trims_paid(body, face, budget, cx.stop)?;
    let plane = crate::flat::proved_plane(body, face, acc, budget, cx.stop)?;
    Ok(plane.map(|p| turned(&p, keep)))
}

/// An end of an open chain that the end face at its vertex cuts, whatever that face is written as.
struct Reached<'a> {
    run: &'a Run,
    /// As [`End::across`] and [`End::rim`].
    across: BTreeSet<FaceId>,
    rim: bool,
    top: bool,
    face: FaceId,
    /// A point of the chain's edge there, on the side the end face keeps.
    keep: Point3,
}

/// The two ends of `planned`'s open chain, each with the one face there beside the chain's own;
/// `None` for one that has not one. Only an end that `plan` puts on the faces across the vertex is cut by one of them. A chain that
/// meets other blends is closed by their corner, and one whose edge runs on smoothly by a cap across
/// it: the one plane beside it is the wall run on there, or another blend's support. With `rims`, only
/// the ends at a rim on a flat ([`rim_on_flat`]).
///
/// # Errors
///
/// A spent budget or a stop.
fn reached<'a>(
    body: &Brep,
    plan: &Plan,
    planned: &'a crate::plan::Planned,
    trace: &'a Trace,
    rims: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Option<Reached<'a>>; 2], InsertError> {
    if planned.chain().is_closed() {
        return Ok([None, None]);
    }
    let links = planned.chain().links();
    // the chain's faces, listed at the first end that is read
    let mut listed: Option<Vec<FaceId>> = None;
    let mut found = [None, None];
    for (slot, start) in found.iter_mut().zip([true, false]) {
        let end = || {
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
            Some((run, !first, vertex, curve.point(interval.mid())))
        };
        // the runs looked through for the link's own
        pay(trace.runs().len() as u64, budget, stop)?;
        let Some((run, top, vertex, keep)) = end() else {
            continue;
        };
        let on = rim_on_flat(body, run, budget, stop)?;
        if rims && on.is_none() {
            continue;
        }
        let faces = if let Some(faces) = &listed {
            faces
        } else {
            let mut faces: BTreeSet<FaceId> = BTreeSet::new();
            for r in trace.runs() {
                for f in r.pieces().faces(body).chain(r.faces()) {
                    pay(1, budget, stop)?;
                    faces.insert(f);
                }
            }
            listed.insert(faces.into_iter().collect())
        };
        // each fin there is looked for among the chain's faces
        for e in body
            .vertex(vertex)
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
        {
            pay((e.fins().len() * faces.len()) as u64, budget, stop)?;
        }
        let Some(face) = end_face(body, vertex, faces) else {
            continue;
        };
        // perf: the end is marched only beside such an edge
        let across = if on.is_none() && !flat(body, face) || flat_chamfer(body, run, budget, stop)?
        {
            BTreeSet::new()
        } else {
            across_seams(body, (run, vertex, face), planned, budget, stop)?
        };
        *slot = Some(Reached {
            run,
            // an end face that a support itself runs on into smoothly cuts no section across
            rim: on.is_some_and(|f| across.contains(&f)) && !across.contains(&face),
            across,
            top,
            face,
            keep,
        });
    }
    Ok(found)
}

/// The ends of [`reached`], each with its end face as sections are held against it.
fn ends<'a>(
    body: &'a Brep,
    plan: &Plan,
    planned: &'a crate::plan::Planned,
    trace: &'a Trace,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<[Option<End<'a>>; 2], InsertError> {
    let mut found = [None, None];
    let at = reached(body, plan, planned, trace, false, budget, cx.stop)?;
    for (slot, r) in found.iter_mut().zip(at) {
        let Some(r) = r else { continue };
        let by = if r.rim {
            by(body, r.face, r.keep, budget, cx)?
        } else {
            plane_cut(body, r.face, r.keep).map(By::Plane)
        };
        *slot = by.map(|by| End {
            run: r.run,
            across: r.across,
            rim: r.rim,
            top: r.top,
            face: r.face,
            by,
        });
    }
    Ok(found)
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
///
/// # Errors
///
/// A spent budget or a stop.
// perf: #2724: nothing of a round; of a chamfer its faces, and between planes a spline edge's poles
fn flat_chamfer(
    body: &Brep,
    run: &Run,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    if run.blend().section() != Section::Chord {
        return Ok(false);
    }
    for f in run.pieces().faces(body) {
        pay(1, budget, stop)?;
        if !flat(body, f) {
            return Ok(false);
        }
    }
    let Some(EdgeShape::Curve { curve, interval }) =
        body.edge(run.lead()).map(scx_brep::Edge::shape)
    else {
        return Ok(false);
    };
    let tol = body.resolution().approx().mm();
    let line = curve.line_within_paid(*interval, tol, || pay(1, budget, stop))?;
    Ok(line.is_some())
}

/// Whether the edge `e` ends on `face` within `near` of `at`.
fn ends_on(
    body: &Brep,
    e: EdgeId,
    (at, near): (Point3, f64),
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
        let Some(v) = body.vertex(v).filter(|v| v.point().distance(at) <= near) else {
            continue;
        };
        for y in v.edges() {
            pay(1 + y.fins().len() as u64, budget, stop)?;
            if y.fins().any(|f| f.face == face) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The faces across the smooth edges, of the faces the end's run lies on, that end on the end face
/// `face` near the chain's end `vertex`: where the foot could cross the edge's line. Empty where
/// there is no such edge, or each only parts one surface ([`one_support`]).
fn across_seams(
    body: &Brep,
    (run, vertex, face): (&Run, VertexId, FaceId),
    planned: &crate::plan::Planned,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, InsertError> {
    let size = run.blend().size().length().mm();
    let mut out = BTreeSet::new();
    let Some(at) = body.vertex(vertex).map(scx_brep::Vertex::point) else {
        return Ok(out);
    };
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    let own = run.pieces().faces(body).chain(run.faces());
    for f in own.chain(planned.rolled().iter().flat_map(Run::faces)) {
        pay(1, budget, stop)?;
        faces.insert(f);
    }
    let mut read: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in &faces {
        for lp in body.face(f).into_iter().flat_map(scx_brep::Face::loops) {
            for u in lp.uses() {
                pay(1, budget, stop)?;
                let e = u.record().edge;
                if !read.insert(e) || run.covers(e) {
                    continue;
                }
                let mut fins = (body.edge(e).into_iter()).flat_map(scx_brep::Edge::fins);
                let (Some(p), Some(q)) = (fins.next(), fins.next()) else {
                    continue;
                };
                let two = fins.next().is_none();
                // perf: two planes meet at a crease or are one support, whichever the edge's ends
                pay(2, budget, stop)?;
                if two && flat(body, p.face) && flat(body, q.face)
                    || !ends_on(body, e, (at, NEAR * size), face, budget, stop)?
                    || two && one_support(body, p.face, q.face)
                {
                    continue;
                }
                match crate::sides(body, e, size, budget, stop) {
                    Err(TraceError::Smooth { .. }) => out.extend([p.face, q.face]),
                    Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                    Err(TraceError::Stopped) => return Err(InsertError::Stopped),
                    _ => {}
                }
            }
        }
    }
    Ok(out)
}

/// An end run marched on past its end face.
struct Past {
    /// The parameter it is marched to, where its whole section is past the end face; `None` where the
    /// march stops short of there, no section solving farther on.
    to: Option<f64>,
    /// The run's whole reach then.
    over: [f64; 2],
    /// The sections where its support changes, in increasing parameter.
    seams: Vec<SeamSection>,
    /// Whether it changes at one more, whose section was not found.
    lost: bool,
}

/// What an end face does to the sections where the support changes, the more telling later.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Parting {
    /// It cuts none of them.
    Clear,
    /// It cuts one, or passes one within a few zones, and the two supports are not told apart within
    /// it: in samples, no bound ([`Owed::SupportKept`](scx_num::cert::Owed::SupportKept)).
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
    known: &mut FeetFound,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Parting, InsertError> {
    let zone = cx.doc.resolution().zone().mm();
    // perf: the pieces are marched only where a section may be cut
    let cut = |[a, b]: [f64; 2]| a.min(b) <= AT_END * zone && a.max(b) > zone;
    let mut depths: Vec<[f64; 2]> = Vec::with_capacity(out.seams.len());
    for (_, c) in &out.seams {
        let Some(at) = end.by.depths(c, budget, cx.stop)? else {
            return Ok(Parting::Told);
        };
        depths.push(at);
    }
    // where a change is not known, the end face is not known to be clear of it
    if out.lost && end.rim {
        return Ok(Parting::Told);
    }
    if !depths.iter().any(|at| cut(*at)) {
        return Ok(Parting::Clear);
    }
    let tol = cx.doc.resolution().approx().mm();
    let [lo, hi] = out.over;
    let ts: Vec<f64> = (0..=FINE)
        .map(|i| lo + (hi - lo) * (i as f64) / (FINE as f64))
        .collect();
    let mut pieces =
        match crate::trace::pieces(body, end.run, out.over, &ts, tol, known, budget, cx.stop) {
            Ok(Some(p)) => p,
            Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(TraceError::Stopped) => return Err(InsertError::Stopped),
            _ => return Ok(Parting::Told),
        };
    let mut seams: Vec<(&SeamSection, [f64; 2])> = out.seams.iter().zip(depths).collect();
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
    for (((_, at), [x, y]), (left, next)) in
        (seams.into_iter()).zip(pieces.iter().zip(pieces.iter().skip(1)))
    {
        if !cut([x, y]) {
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
            let Some(on) = foot_on(s.surface(), q, budget, cx.stop)? else {
                return Ok(Parting::Told);
            };
            *uv = on.at;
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
            let Some(on) = foot_on(onto.surface(), foot, budget, cx.stop)? else {
                return Ok(Parting::Told);
            };
            let x1 = on.point.distance(foot).sqrt();
            let (Some(y1), Some(z1)) = (
                end.by.depth(foot, budget, cx.stop)?,
                end.by.depth(held, budget, cx.stop)?,
            ) else {
                return Ok(Parting::Told);
            };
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
            (false, Parting::Hair) if !end.rim => Parting::Clear,
            (false, _) => Parting::Close,
        });
    }
    Ok(most)
}

/// `end`'s run marched on until its section is past the end face, or as far towards it as its stations
/// solve; `None` where the first march does not solve or the section does not come to pass it.
///
/// The march is cut short where the ball leaves the next support too, or no ball fits there. The changes
/// before that place are the blend's as much as those of a march that goes all the way.
fn past(
    body: &Brep,
    end: &End<'_>,
    known: &mut FeetFound,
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
    let step = (over[1] - over[0]) / START as f64;
    let beyond = 0.05 * end.run.blend().size().length().mm();
    // the march before, once its section was past the end face: how far past, and what it told
    let mut held: Option<(f64, Past)> = None;
    // the farthest march that solved short of the end face, and the nearest that did not
    let mut short: Option<Past> = None;
    let mut fails: Option<f64> = None;
    let mut halved = 0;
    for _ in 0..FARTHER {
        cx.stop.check()?;
        let [lo, hi] = over;
        let ts: Vec<f64> = (0..=START)
            .map(|i| lo + (hi - lo) * (i as f64) / (START as f64))
            .collect();
        let (at, seams, lost) = match crate::trace::chords_seams_lost(
            body, end.run, &ts, tol, known, budget, cx.stop,
        ) {
            Ok(x) => x,
            Err(e) => {
                told(e)?;
                let Some(was) = short.as_ref().filter(|_| end.rim) else {
                    return Ok(None);
                };
                let near = if end.top { was.over[1] } else { was.over[0] };
                let far = if end.top { hi } else { lo };
                if halved == HALVED {
                    return Ok(short);
                }
                halved += 1;
                fails = Some(far);
                let half = 0.5 * (near + far);
                if end.top {
                    over[1] = half;
                } else {
                    over[0] = half;
                }
                continue;
            }
        };
        let (last, before) = if end.top {
            (at.last(), at.len().checked_sub(2).and_then(|i| at.get(i)))
        } else {
            (at.first(), at.get(1))
        };
        let (Some(last), Some(before)) = (last, before) else {
            return Ok(None);
        };
        // how far inside the end face the foot nearer to it on the kept side is
        let [Some(by), Some(from)] = [
            end.by.depths(last, budget, cx.stop)?,
            end.by.depths(before, budget, cx.stop)?,
        ]
        .map(|at| at.map(|[a, b]| a.max(b))) else {
            return Ok(short);
        };
        // the edge turns back to the end face: no section stands farther past it than the last one
        if let Some((was, out)) = held.take()
            && was <= by
        {
            return Ok(Some(out));
        }
        let left = by + beyond;
        if by < 0.0 {
            let to = if end.top { hi } else { lo };
            let out = Past {
                to: Some(to),
                over,
                seams,
                lost,
            };
            if left <= 0.0 {
                return Ok(Some(out));
            }
            held = Some((by, out));
        } else {
            short = Some(Past {
                to: None,
                over,
                seams,
                lost,
            });
        }
        let rate = (from - by) / ((hi - lo) / START as f64);
        let on = if rate > 0.0 {
            (1.2 * left / rate).clamp(0.05 * step, 2.0 * step)
        } else {
            step
        };
        let ahead = if end.top { hi + on } else { lo - on };
        // no farther than half way to a place where it did not solve
        let ahead = match fails {
            Some(_) if halved == HALVED => return Ok(held.map(|(_, out)| out).or(short)),
            Some(f) => {
                halved += 1;
                let half = 0.5 * (f + if end.top { hi } else { lo });
                if end.top {
                    ahead.min(half)
                } else {
                    ahead.max(half)
                }
            }
            None => ahead,
        };
        if end.top {
            over[1] = ahead;
        } else {
            over[0] = ahead;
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
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Brep, InsertError> {
    let of = |b: &Brep, e: EdgeId| match b.edge(e)?.shape() {
        EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
        EdgeShape::Collapsed => None,
    };
    let mut cuts: Vec<(Curve, Extent1d)> = Vec::new();
    for (e, lies) in inside.on() {
        pay(1, budget, cx.stop)?;
        if let Lies::On(faces) = lies
            && faces.iter().any(|f| ends.contains(f))
        {
            cuts.extend(of(inside.body(), *e));
        }
    }
    let zone = cx.doc.resolution().zone().mm();
    let tol = cx.doc.resolution().approx().mm();
    let mut found: Vec<Short> = Vec::new();
    for e in open.edges() {
        pay(1, budget, cx.stop)?;
        // the edges left free alone are read further
        if e.fins().len() != 1 {
            continue;
        }
        let Some((curve, over)) = of(&open, e.id()) else {
            continue;
        };
        let [p, m, q] = [over.min(), over.mid(), over.max()].map(|t| curve.point(t));
        if p.distance(m) + m.distance(q) > PIECE * zone {
            continue;
        }
        // every cut is held against this piece, from either end
        pay(2 * cuts.len() as u64, budget, cx.stop)?;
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
        let bound = match on_surfaces(&on, &curve, over, tol, budget, cx.stop) {
            Ok(Some(b)) => b,
            Ok(None) => return Ok(open),
            Err(e) => return no_geometry(e).map(|()| open),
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
/// do not close to loops of one end face each, or more than one of them goes on from a corner.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn grown(
    (sheet, inside): (&CreaseSheet, &Inside),
    open: &Brep,
    ends: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<(Brep, FaceId)>>, InsertError> {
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
        pay(1, budget, cx.stop)?;
        if matches!(lies, Lies::Past(_)) {
            let Some(s) = inside.body().edge(*e).and_then(side) else {
                return Ok(None);
            };
            left.push((s, None));
        }
    }
    for e in open.edges() {
        pay(1, budget, cx.stop)?;
        let mut fins = e.fins();
        if let (Some(fin), None) = (fins.next(), fins.next())
            && ends.contains(&fin.face)
        {
            let Some(s) = side(e) else {
                return Ok(None);
            };
            left.push((s, Some(fin.face)));
        }
    }
    let near = cx.doc.resolution().zone().mm();
    let mut out = Vec::new();
    while let Some(((first, [from, mut to]), mut face)) = left.pop() {
        // round the loop, each side from the last one's end
        let mut points = vec![from, to];
        let mut edges = vec![first];
        let mut uses = vec![forward(0)];
        while to.distance(from) > near {
            pay(left.len() as u64, budget, cx.stop)?;
            let mut here = (0..)
                .zip(&left)
                .filter(|(_, ((_, at), _))| at.iter().any(|p| p.distance(to) <= near));
            // the one side that goes on from there: of two, neither is told from the other
            let (Some((next, _)), None) = (here.next(), here.next()) else {
                return Ok(None);
            };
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
                return Ok(None);
            }
            face = face.or(of);
        }
        let Some((g, surface)) = face.and_then(|g| Some((g, open.face(g)?.surface().clone())))
        else {
            return Ok(None);
        };
        if !matches!(surface, Surface::Plane(_))
            && !fitted(sheet, &edges, &mut uses, &surface, budget, cx)?
        {
            return Ok(None);
        }
        let of = RegionFace { surface, uses };
        let Ok((piece, _)) = open_face(&points, edges, of, *cx.doc) else {
            return Ok(None);
        };
        out.push((piece, g));
    }
    Ok(Some(out))
}

/// Gives each of `uses` its pcurve on `surface`, a spline, on which an edge has no closed form of one;
/// `false` where one is not proved within the approximation.
///
/// # Errors
///
/// A spent budget or a stop.
fn fitted(
    sheet: &CreaseSheet,
    edges: &[RegionEdge],
    uses: &mut [RegionUse],
    surface: &Surface,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let res = cx.doc.resolution();
    let aim = PcurveAim::within(res.approx().mm());
    for u in uses {
        let Some(e) = edges.get(u.edge) else {
            return Ok(false);
        };
        let fit = match fit_pcurve(&e.curve, surface, e.over, aim, res, budget, cx.stop) {
            Ok(fit) => fit,
            Err(PcurveFitError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PcurveFitError::Stopped) => return Err(InsertError::Stopped),
            Err(e) => return sheet.given_up(e).map(|()| false),
        };
        let bound = match &fit {
            PcurveFit::Fitted(f) => crate::insert::use_bound(Some(f.bound)),
            PcurveFit::Exact(pc) => crate::insert::form_bound(surface, pc, &e.curve, e.over, res),
        };
        let Ok(bound) = bound else { return Ok(false) };
        u.pcurve = Some(fit.curve());
        u.bound = bound;
    }
    Ok(true)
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
    pub(crate) chain: usize,
    /// Whether it is at the top end of the run's parameters there, as [`End::top`].
    pub(crate) top: bool,
    /// The chain's edge at that end, or where the chain ran on to it the first one asked.
    pub(crate) edge: EdgeId,
    pub(crate) face: FaceId,
    /// Whether no sheet is cut there: the end face is no plane, or the change is within the body a few zones
    /// from it ([`Parting::Hair`]).
    pub(crate) uncut: bool,
    /// As [`End::rim`].
    pub(crate) rim: bool,
}

impl Parted {
    /// The refusal of a blend with such an end ([`cut_seam_refused`]).
    pub(crate) fn refused(self) -> InsertError {
        let Self {
            chain, edge, face, ..
        } = self;
        InsertError::Unrolled {
            overflow: Box::new(crate::Overflow::Off { chain, edge, face }),
            why: crate::RollWhy::PartedEnd { face },
        }
    }
}

/// What [`parted_end`] finds.
#[derive(Default)]
pub(crate) struct PartedEnds {
    /// The ends whose end face cuts the section the chain changes support at, in the order of the chains
    /// and of their ends.
    pub(crate) told: Vec<Parted>,
    /// The last that does where the two supports are not told apart ([`Parting::Close`]): the blend on
    /// one of them is right as well, as far as samples say.
    pub(crate) close: Option<Parted>,
}

/// Whether a face the end's run lies on, or one of those `across` from them, is a spline.
///
/// # Errors
///
/// A spent budget or a stop.
fn on_net(
    body: &Brep,
    run: &Run,
    across: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let own = run.pieces().faces(body).chain(run.faces());
    for f in own.chain(across.iter().copied()) {
        pay(1, budget, stop)?;
        let of = body.face(f).map(scx_brep::Face::surface);
        if matches!(of, Some(Surface::Nurbs(_))) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `end` of the chain numbered `chain`, named by its edge there or, where the chain ran on to that
/// one, by the first one asked.
///
/// # Errors
///
/// A spent budget or a stop.
fn asked_at(
    planned: &crate::plan::Planned,
    asks: &[BlendAsk],
    chain: usize,
    end: &End<'_>,
    hair: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Parted, InsertError> {
    let lead = end.run.lead();
    let asked: &[EdgeId] = asks.get(planned.ask()).map_or(&[], |a| &a.edges);
    let mut edge = lead;
    pay(asked.len() as u64, budget, stop)?;
    if !asked.contains(&lead) {
        let asked: BTreeSet<EdgeId> = asked.iter().copied().collect();
        for of in planned.chain().links().iter().map(Link::lead) {
            pay(1, budget, stop)?;
            if asked.contains(&of) {
                edge = of;
                break;
            }
        }
    }
    Ok(Parted {
        chain,
        top: end.top,
        edge,
        face: end.face,
        uncut: hair || matches!(end.by, By::Curved(..)),
        rim: end.rim,
    })
}

/// Whether a sheet is cut at the ends `told` of `plan`'s chains ([`cut_seam`]): of one chain, by flat end
/// faces, none a few zones past the change, where the sheet's edge from the change to the end face
/// would be about as long as a zone.
pub(crate) fn sheet_asked(plan: &Plan, told: &[Parted]) -> bool {
    plan.chains().len() == 1 && !told.iter().any(|at| at.uncut)
}

/// The ends of `plan`'s chains whose end face cuts the section the chain's foot changes support at.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn parted_end(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<PartedEnds, InsertError> {
    let mut parted = PartedEnds::default();
    // perf: what one march finds is there for the next, of either end
    let known = &mut FeetFound::default();
    for (chain, planned) in plan.chains().iter().enumerate() {
        let Some(trace) = planned.trace() else {
            continue;
        };
        let at = ends(body, plan, planned, trace, budget, cx)?;
        for end in at.iter().flatten() {
            if end.across.is_empty() {
                continue;
            }
            let Some(out) = past(body, end, known, budget, cx)? else {
                // a spline ends with its face, so that no section past there says where the
                // support changes: not known to be clear of it. A drawn face goes on, and there
                // no ball fits
                if end.rim && on_net(body, end.run, &end.across, budget, cx.stop)? {
                    (parted.told).push(asked_at(planned, asks, chain, end, true, budget, cx.stop)?);
                }
                continue;
            };
            let cuts = parting(body, end, &out, known, budget, cx)?;
            if cuts != Parting::Clear {
                let hair = cuts == Parting::Hair;
                let at = asked_at(planned, asks, chain, end, hair, budget, cx.stop)?;
                if cuts == Parting::Close {
                    parted.close = Some(at);
                } else {
                    parted.told.push(at);
                }
            }
        }
    }
    Ok(parted)
}

/// `body` with splines at the ends of `plan`'s chains run on past their faces, and the edit's changes:
/// where an end face there cuts the section a chain's foot changes support at ([`parted_end`]). A spline
/// ends where its face does, so past the end face there is nothing of it for the foot to change on. Run
/// on it is the same surface over a wider domain, its last pieces' own polynomials
/// ([`scx_surface::extend_by_margin`]), as a plane or a cylinder is all along. The end face and the
/// faces the foot changes between are run on, not the rim's wall, which the other foot stays on.
/// `None` where no spline there ends short, where one does not run on, or where no end is parted: the
/// blend is then left to the faces as they are.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: #2724: beside a smooth edge that ends on an end face, where a face there is a spline: the splines
// run on, and a second plan
pub(crate) fn parted_on_wider(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    // each spline there, with the blend's size
    let mut nets: BTreeMap<FaceId, f64> = BTreeMap::new();
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    for planned in plan.chains() {
        let Some(trace) = planned.trace() else {
            continue;
        };
        let at = reached(body, plan, planned, trace, true, budget, cx.stop)?;
        for end in at.iter().flatten().filter(|end| end.rim) {
            let size = end.run.blend().size().length().mm();
            // the faces the foot changes between, and the end face; the rim's wall is held all along
            for f in end.across.iter().copied().chain([end.face]) {
                if seen.insert(f)
                    && matches!(
                        body.face(f).map(scx_brep::Face::surface),
                        Some(Surface::Nurbs(_))
                    )
                {
                    nets.insert(f, size);
                }
            }
        }
    }
    if nets.is_empty() {
        return Ok(None);
    }
    for by in WIDER {
        let Some((on, changes)) = widened(body, &nets, by, budget, cx)? else {
            continue;
        };
        let tolerance = cx.doc.resolution().approx();
        let reads = plan.reads(cx.settings.proofs);
        let planned =
            crate::plan::plan_as(&on, asks, tolerance, budget, cx.stop, reads, cx.promotes());
        let planned = match planned {
            Ok(p) => p,
            Err(e) if crate::opposite::refuses(e.kind()) => continue,
            Err(e) => return Err(InsertError::Plan(e)),
        };
        // clear of every change run on so, but not known to be with the splines ending where they do
        let parted = parted_end(&on, &planned, asks, budget, cx)?;
        let wanted = !parted.told.is_empty()
            || parted.close.is_some()
            || !parted_end(body, plan, asks, budget, cx)?.told.is_empty();
        return Ok(wanted.then_some((on, changes)));
    }
    Ok(None)
}

/// `body` with each spline of `nets` run on past its face by `by` of its sizes: the same surface over a
/// wider domain, its end spans lengthened, so that no knot is where it ended. `None` where none runs on.
fn widened(
    body: &Brep,
    nets: &BTreeMap<FaceId, f64>,
    by: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    let mut draft = body.edit();
    let mut moved = false;
    for (&f, size) in nets {
        let Some(face) = body.face(f) else { continue };
        let Surface::Nurbs(net) = face.surface() else {
            continue;
        };
        // its poles are read for the margin and written again, twice
        pay(3 * net.points().points().len() as u64, budget, cx.stop)?;
        crate::flat::pay_boundary(face, budget, cx.stop)?;
        let Some(over) = face.uv_box() else { continue };
        let (wide, _) = scx_surface::extend_by_margin(face.surface(), over, by * size);
        let Surface::Nurbs(to) = &wide else { continue };
        if to.domain() == net.domain() {
            continue;
        }
        let wide = (net.lengthened(to.domain()))
            .map_or_else(|_| wide.clone(), |n| Surface::Nurbs(Arc::new(n)));
        if let Some(rec) = draft.face_mut(f) {
            rec.surface = wide;
            moved = true;
        }
    }
    if !moved {
        return Ok(None);
    }
    Ok(draft.finish(cx.doc).ok())
}

/// `body` with `plan`'s one chain built as the sheet of its pieces, cut by the end faces where its foot
/// changes support ([`sheet_asked`]). `None` where the sheet is refused: its pieces are not marched past the
/// end faces, not trimmed or not sewn there, or a corner on an end face is not told ([`corners_told`]), and
/// where it is not cut at each of the ends `at`.
///
/// # Errors
///
/// A step's own refusal or defect, a spent budget or a stop.
pub(crate) fn cut_seam(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    at: &[Parted],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    let reads = plan.reads(cx.settings.proofs);
    let Some(rolled) = super::planned_past(body, asks, reads, tolerance, budget, cx)? else {
        return Ok(None);
    };
    let [planned] = rolled.chains() else {
        return Ok(None);
    };
    let Some(trace) = planned.trace() else {
        return Ok(None);
    };
    let known = &mut FeetFound::default();
    let mut to = [None; 2];
    // the ends the sheet is run on past, no more than the chain's two
    let mut cut: Vec<(FaceId, bool)> = Vec::new();
    for (slot, end) in to
        .iter_mut()
        .zip(ends(body, &rolled, planned, trace, budget, cx)?)
    {
        let Some(end) = end else { continue };
        if let Some(out) = past(body, &end, known, budget, cx)? {
            // not on past the end face: no sheet of it is cut by that face
            let Some(on) = out.to else {
                return Ok(None);
            };
            *slot = Some(on);
            cut.push((end.face, end.top));
        }
    }
    pay(at.len() as u64, budget, cx.stop)?;
    if !at.iter().all(|at| cut.contains(&(at.face, at.top))) {
        return Ok(None);
    }
    let Some(sheet) = sheet_of(body, &rolled, to, budget, cx)? else {
        return Ok(None);
    };
    let Some(made) = trimmed_in(body, &sheet, &mut *budget, cx)? else {
        return Ok(None);
    };
    let told = corners_told(body, &made.0, budget, cx)?;
    Ok(told.then_some(made))
}

/// Whether the new edges of `made` are told apart from the edges beside them on every face. A round
/// leaves its supports at a tangent, and so does its cut on an end face the edges there: a
/// change of support within a hair of the end face puts two corners so close along that tangent
/// that the edges between them cannot be told to keep their order.
///
/// The loops are asked on what `budget` has left.
/// Each face named is looked through once for a new edge.
///
/// # Errors
///
/// A spent budget or a stop.
fn corners_told(
    body: &Brep,
    made: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let loops =
        crate::balance::on_balance(budget, cx, |cx| scx_check::loops_cross(made, cx), |_| 0)?
            .map_err(crate::room::lift)?;
    // a pair left open for want of work says nothing about the corners
    if loops.ran_short() {
        let limit = budget.limit();
        return Err(InsertError::Exhausted(Exhausted { limit }));
    }
    let crossed = loops.list.iter().map(|f| match *f {
        Finding::LoopsCross { face, .. } | Finding::EdgesOverlap { face, .. } => Some(face),
        _ => None,
    });
    let open = loops.undecided.iter().map(|u| match *u {
        Undecided::LoopsCross { face, .. } => Some(face),
        _ => None,
    });
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    for f in crossed.chain(open) {
        pay(1, budget, cx.stop)?;
        let Some(f) = f.filter(|f| seen.insert(*f)).and_then(|f| made.face(f)) else {
            continue;
        };
        for u in f.uses() {
            pay(1, budget, cx.stop)?;
            if body.edge(u.record().edge).is_none() {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// How many sections are read over an end run, and how many times finer, twice, where one of its feet
/// passes the end face ([`foot_changed`]).
const READ: usize = 128;
const FINER: usize = 16;

/// How many times the place where the end face cuts a section is halved in on ([`made_there`]).
const NARROWED: usize = 24;

/// Whether `made`, built with no sheet cut at the ends `told` of `plan`'s chains ([`parted_end`]), has its
/// foot where the support changes all the same.
///
/// At each of those ends the run is marched on past the end face on its changing supports. Each change
/// there that is inside the end face, or has a foot inside it, needs a witness: a section past the change and
/// before the next one, read with a part of it inside, which is on `made`. Only a change wholly outside the
/// end face needs none, as nothing of the support changed to is in the body. Besides, every section read
/// is on `made` as far as it is inside, within the zone, at the faces made or beside them; so are those
/// of the chain's other ends beside a smooth edge.
///
/// `false` where an end of `told` is not found again, its march stops short or loses a change, no change
/// is found at it, or a section is not known: nothing says there that the foot has changed.
///
/// Read in samples, no bound ([`Owed::SupportKept`](scx_num::cert::Owed::SupportKept)).
///
/// # Errors
///
/// A spent budget or a stop.
// perf: #2724: only where the end face cuts a change and its sheet is not built
pub(crate) fn foot_changed(
    body: &Brep,
    plan: &Plan,
    told: &[Parted],
    (made, faces): (&Brep, &[crate::MadeFace]),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    pay(told.len() as u64, budget, cx.stop)?;
    let mut asked: BTreeSet<(usize, bool)> = told.iter().map(|at| (at.chain, at.top)).collect();
    // the faces made, then those beside them
    let mut on: Vec<FaceId> = Vec::with_capacity(faces.len());
    let mut held: BTreeSet<FaceId> = BTreeSet::new();
    for f in faces {
        pay(1, budget, cx.stop)?;
        if held.insert(f.face) {
            on.push(f.face);
        }
    }
    for f in faces {
        let Some(f) = made.face(f.face) else {
            return Ok(false);
        };
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            pay(1, budget, cx.stop)?;
            let Some(edge) = made.edge(u.record().edge) else {
                continue;
            };
            pay(edge.fins().len() as u64, budget, cx.stop)?;
            for fin in edge.fins() {
                if held.insert(fin.face) {
                    on.push(fin.face);
                }
            }
        }
    }
    let known = &mut FeetFound::default();
    for (chain, planned) in plan.chains().iter().enumerate() {
        let Some(trace) = planned.trace() else {
            continue;
        };
        for end in ends(body, plan, planned, trace, budget, cx)?
            .iter()
            .flatten()
        {
            let refused = asked.remove(&(chain, end.top));
            if end.across.is_empty() {
                if refused {
                    return Ok(false);
                }
                continue;
            }
            let Some(out) = past(body, end, known, budget, cx)? else {
                return Ok(false);
            };
            if out.lost || out.to.is_none() || refused && out.seams.is_empty() {
                return Ok(false);
            }
            if !out.seams.is_empty() && !held_there(body, (made, &on), end, &out, budget, cx)? {
                return Ok(false);
            }
        }
    }
    // an end that was refused and is not read here is not known to be right
    Ok(asked.is_empty())
}

/// Whether `made` has the sections of `end`'s run over its march `out`, and a witness of each change
/// inside the end face ([`foot_changed`]).
///
/// # Errors
///
/// A spent budget or a stop.
fn held_there(
    body: &Brep,
    (made, on): (&Brep, &[FaceId]),
    end: &End<'_>,
    out: &Past,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let zone = cx.doc.resolution().zone().mm();
    // the changes with a foot inside the end face, as they come toward the end, and the witnesses found
    let mut changes: Vec<(f64, bool)> = Vec::with_capacity(out.seams.len());
    for (t, c) in &out.seams {
        let Some([a, b]) = end.by.depths(c, budget, cx.stop)? else {
            return Ok(false);
        };
        changes.push((*t, a.max(b) <= zone));
    }
    let Some(at) = sections_inside(body, end, out, &mut FeetFound::default(), budget, cx)? else {
        return Ok(false);
    };
    for (t, c) in &at {
        let Some(inside) = made_there(made, on, end, c, budget, cx)? else {
            return Ok(false);
        };
        // the change this section is past, the last before it on the way to the end: in increasing
        // parameters as they are listed
        let past = if end.top {
            changes.partition_point(|x| x.0 < *t).checked_sub(1)
        } else {
            Some(changes.partition_point(|x| x.0 <= *t))
        };
        if inside && let Some((_, seen)) = past.and_then(|k| changes.get_mut(k)) {
            *seen = true;
        }
    }
    Ok(changes.iter().all(|x| x.1))
}

/// The sections of `end`'s run over its whole march `out`, each with its parameter, closer together where a foot passes the end
/// face; `None` where one is not known.
fn sections_inside(
    body: &Brep,
    end: &End<'_>,
    out: &Past,
    known: &mut FeetFound,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<(f64, Chord)>>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let zone = cx.doc.resolution().zone().mm();
    let [lo, hi] = out.over;
    let mut ts: Vec<f64> = (0..=READ)
        .map(|i| lo + (hi - lo) * (i as f64) / (READ as f64))
        .collect();
    for finer in [true, true, false] {
        let read = crate::trace::chords_seams_lost(body, end.run, &ts, tol, known, budget, cx.stop);
        let at = match read {
            Ok((at, _, false)) if at.len() == ts.len() => at,
            Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(TraceError::Stopped) => return Err(InsertError::Stopped),
            _ => return Ok(None),
        };
        let mut inside: Vec<[bool; 2]> = Vec::with_capacity(at.len());
        for c in &at {
            pay(1, budget, cx.stop)?;
            let Some(depths) = end.by.depths(c, budget, cx.stop)? else {
                return Ok(None);
            };
            inside.push(depths.map(|d| d > zone));
        }
        if !finer {
            return Ok(Some(ts.into_iter().zip(at).collect()));
        }
        let mut next = Vec::with_capacity(ts.len() + 2 * FINER);
        let pairs = ts.iter().zip(ts.iter().skip(1));
        for ((&a, &b), (x, y)) in pairs.zip(inside.iter().zip(inside.iter().skip(1))) {
            let n = if x == y { 1 } else { FINER };
            next.extend((0..n).map(|k| a + (b - a) * (k as f64) / (n as f64)));
        }
        next.extend(ts.last());
        ts = next;
    }
    Ok(None)
}

/// Whether any of the section `c` is inside the end face, where all that is so is on the surface of `made`;
/// `None` where some is not, or is not known: its feet and what is between them, as far as it is
/// inside the end face, on the faces `on`. Not whether its feet are on the edges there: a round leaves
/// its support along a tangent, so that an edge far to the side of the foot is the same body.
fn made_there(
    made: &Brep,
    on: &[FaceId],
    end: &End<'_>,
    c: &Chord,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, InsertError> {
    let [a, b] = c.feet;
    // its places at equal steps, and the last one inside the end face
    let chord = end.run.blend().section() == Section::Chord;
    let radius = c.centre.distance(a);
    let point = |w: f64| {
        let q = a + (b - a) * w;
        if chord {
            return Some(q);
        }
        (q - c.centre)
            .normalized()
            .map(|out| c.centre + out.as_vec() * radius)
    };
    let mut before: Option<(f64, bool)> = None;
    let mut any = false;
    for k in 0..=BETWEEN {
        let w = k as f64 / BETWEEN as f64;
        let Some(inside) = inside_at(end, point(w), budget, cx)? else {
            return Ok(None);
        };
        any |= inside;
        if inside && !on_one((made, on), end.run.lead(), point(w), budget, cx)? {
            return Ok(None);
        }
        if let Some((w0, was)) = before
            && was != inside
        {
            let (mut within, mut past) = if was { (w0, w) } else { (w, w0) };
            for _ in 0..NARROWED {
                let mid = 0.5 * (within + past);
                match inside_at(end, point(mid), budget, cx)? {
                    Some(true) => within = mid,
                    Some(false) => past = mid,
                    None => return Ok(None),
                }
            }
            if !on_one((made, on), end.run.lead(), point(within), budget, cx)? {
                return Ok(None);
            }
        }
        before = Some((w, inside));
    }
    Ok(Some(any))
}

/// Whether `q` is inside `end`'s face by more than a zone; `None` where that is not known.
fn inside_at(
    end: &End<'_>,
    q: Option<Point3>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, InsertError> {
    let Some(q) = q else { return Ok(None) };
    pay(1, budget, cx.stop)?;
    let depth = end.by.depth(q, budget, cx.stop)?;
    Ok(depth.map(|d| d > cx.doc.resolution().zone().mm()))
}

/// Whether `q`, of a section of the run along `edge`, is on one of the faces `on` of `made`, inside its edges.
fn on_one(
    (made, on): (&Brep, &[FaceId]),
    edge: EdgeId,
    q: Option<Point3>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(q) = q else { return Ok(false) };
    for &f in on {
        match scx_bodyq::face_contains_paid(made, f, q, budget, cx.stop) {
            Ok(true) => return Ok(true),
            Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
                return Err(InsertError::Exhausted(Exhausted { limit }));
            }
            Err(scx_bodyq::BodyqError::Cancelled) => return Err(InsertError::Stopped),
            Ok(false) => {}
            Err(e) => unbuilt(e, edge)?,
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_num::units::Length;
    use scx_surface::blend::Section;

    /// Whether a blend is a chamfer of a straight edge between planes: a round is not one, unread; a chamfer
    /// pays for its faces and for each pole of a spline edge before it is read, so that a spline of four times the
    /// poles takes as many units more. One unit short is a spent budget, and a stop ends it.
    #[test]
    fn a_straight_chamfers_edge_is_paid_for_by_the_pole() {
        let size = Length::from_mm(10.0);
        let doc = scx_brep::Document::default();
        let mut own = scx_brep::op::PlainCx::new();
        let block = scx_make::block(&scx_num::frame::Frame::WORLD, [size; 3], &mut own.cx(&doc));
        let body = block.unwrap().body;
        let edge = body.edges().next().unwrap();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            panic!("a collapsed edge");
        };
        let [from, to] = [interval.min(), interval.max()].map(|t| curve.point(t));
        // the edge as a straight quadratic spline of `n` poles
        let drawn = |n: usize| {
            let at = |i: usize, of: usize| i as f64 / of as f64;
            let inner = (1..n - 2).map(|i| interval.min() + interval.length() * at(i, n - 2));
            let knots: Vec<f64> = core::iter::repeat_n(interval.min(), 3)
                .chain(inner)
                .chain(core::iter::repeat_n(interval.max(), 3))
                .collect();
            // each pole at the middle of its knots, so that the spline runs as the line does
            let points: Vec<[f64; 3]> = (knots.windows(2).skip(1).take(n))
                .map(|k| (f64::midpoint(k[0], k[1]) - interval.min()) / interval.length())
                .map(|t| (from + (to - from) * t).to_array())
                .collect();
            let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
            let line = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            let mut draft = body.edit();
            draft.edge_mut(edge.id()).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(line)),
                interval: *interval,
            };
            draft.finish(&doc).unwrap().0
        };
        let read = |on: &Brep, section: Section, grant: u64, stopped: bool| {
            let asks = [BlendAsk {
                edges: vec![edge.id()],
                size: if section == Section::Chord {
                    crate::Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(1.0)))
                } else {
                    crate::Size::Radius(Length::from_mm(1.0))
                },
                section,
            }];
            let (tol, stop) = (body.resolution().approx(), Stop::new());
            let plan = crate::plan::plan(&body, &asks, tol, &mut Budget::unlimited(), &stop);
            let plan = plan.unwrap();
            let run = &plan.chains()[0].trace().unwrap().runs()[0];
            if stopped {
                stop.set();
            }
            let mut left = Budget::new(grant);
            let told = flat_chamfer(on, run, &mut left, &stop);
            (told, left.used())
        };
        let work = |n: usize| {
            let on = drawn(n);
            assert_eq!(read(&on, Section::Circle, 0, false), (Ok(false), 0));
            let (told, used) = read(&on, Section::Chord, u64::MAX, false);
            assert!(told.unwrap());
            assert!(read(&on, Section::Chord, used, false).0.unwrap());
            let short = read(&on, Section::Chord, used - 1, false).0.unwrap_err();
            assert_eq!(short.kind(), scx_num::error::ErrorKind::Exhausted);
            let stopped = read(&on, Section::Chord, u64::MAX, true);
            assert_eq!(stopped, (Err(InsertError::Stopped), 0));
            used
        };
        // two faces, the two ends, and the poles
        assert_eq!([work(65), work(257)], [68, 260]);
    }
}
