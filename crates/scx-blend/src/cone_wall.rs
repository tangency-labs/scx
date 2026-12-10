// Written for solidcorex. Apache-2.0.
//! The round on a plane and a cone wall along a ruling, where the ball's rail leaves the
//! cone (row `PT17`, ruling (a) of 12-05; [`crate::RollWhy::ConeWall`] with no cause), and
//! the chamfer there (row `PF1290`): the run's face is then the chord between the rails of
//! the ball at the chamfer's offsets, and the region is written the same way.
//!
//! **The pin's method** (`fillet_executive::session::trim_at_creases`): the round's sheet,
//! traced on the supports continued past their faces, is cut at the body's faces (the
//! creases) and sewn in.
//!
//! **Here**, as [`crate::crease_trim`] does for a chamfer: one Boolean, `B \ W`, where `W` is
//! the solid between the round and the edge. The chain is traced with both supports continued
//! past their faces from the start ([`crate::plan::plan_continuing`]), and `W` is written
//! exactly, as one draft with five faces:
//!
//! - the round: the run's face ([`crate::geom::square_ended`], the certified net the insert
//!   builds for the same run), its ends cut by the edge's end faces' planes;
//! - the two strips on the supports' own surfaces (the same surfaces as the body's faces, so
//!   the Boolean meets them as coincident), each between the edge's line and its rail; every
//!   pcurve exact ([`scx_surface::pcurve_of`]: a line on the plane, a conic through the cone's chart),
//!   the rail's the trace's own on its support;
//! - the two caps on those planes, each between the edge's end point, the rib and the rails'
//!   ends, bounded by the planes' sections of the supports (a line, a conic).
//!
//! `W` then lies between the end faces' planes as written, and is taken from the body (row
//! SD8: the caps once stood square to the edge past its ends and `W` was cut by the slab
//! between the end faces with a second Boolean; on the planes themselves that Boolean has
//! nothing to cut). The band must reach past both ends of the edge, the rails crossing both
//! planes. Where the ball's centres fold back on the edge itself the refusal stands
//! ([`crate::WallCause::Folds`]); where they fold back past an end (in the WR-609 reach the
//! trace would run past it), the band ends at the fold, so the march past that end stops
//! `MARCH_TO` of the way to it.
//!
//! Nothing is sampled: the round is the net the insert certifies, the strips and caps exact.

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, Plane, Surface};

use crate::crease_trim::{Creased, end_plane};
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, closed_region};
use crate::{BlendAsk, FaceEnd, FaceRail, GeomError, InsertError, MadeFace, Plan, PlanError, Rib};

/// Where centres fold back past an end, how far the march runs on past that end, as a share
/// of the way to the fold (the trace ends short of the fold, where the band ends).
const MARCH_TO: f64 = 0.75;

/// The body less the round of `plan`'s one edge on a plane and a cone wall (the module docs),
/// whose centres fold back at the edge parameter `fold` where given; `None` where the round
/// is not built here (the crease's refusal then stands): more than one edge, a fold on the
/// edge, an end face that is not a plane, no trace across both end faces' planes, or a piece
/// that does not build (a Boolean stage that does not read the region yet among them). Nothing is tried
/// again: each `None` is the one answer.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn cone_wall(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    fold: Option<(f64, Point3)>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    let tol = tolerance.mm();
    let [planned] = plan.chains() else {
        return Ok(None);
    };
    let [link] = planned.chain().links() else {
        return Ok(None);
    };
    let edge = link.edge();
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let &[fa, fb] = fins.as_slice() else {
        return Ok(None);
    };
    let [v0, v1] = e.ends();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    let (ts, te) = (interval.min(), interval.max());
    // centres that fold back on the edge itself leave part of it with no ball: refused
    if fold.is_some_and(|(t, _)| ts <= t && t <= te) {
        return Ok(None);
    }
    // centres that fold back past an end, but before their ball has left the body through
    // that end's face (the fold's centre on the edge's side of the end face's plane): the
    // body by that face has no ball, so there is no round to build; refused at once, before
    // any trace (decided from the centre in closed form, no tolerance)
    if let Some((t, centre)) = fold {
        let (v, chain_faces) = (if t < ts { v0 } else { v1 }, [fa, fb]);
        let keep = curve.point(0.5 * (ts + te));
        match end_plane(body, v, &chain_faces, keep) {
            Some(c) if (centre - c.at).dot(c.normal) < 0.0 => {}
            _ => return Ok(None),
        }
    }
    let fold = fold.map(|(t, _)| t);
    // centres that fold back past an end (in the reach the trace runs past it): the band
    // ends at the fold, so the march past that end stops short of it
    let to = [
        fold.filter(|t| *t < ts).map(|t| ts - MARCH_TO * (ts - t)),
        fold.filter(|t| *t > te).map(|t| te + MARCH_TO * (t - te)),
    ];
    let past =
        match crate::plan::plan_continuing(body, asks, [fa, fb], to, tolerance, budget, cx.stop) {
            Ok(p) => p,
            Err(err @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
                return Err(InsertError::Plan(err));
            }
            Err(_) => return Ok(None),
        };
    let [chain] = past.chains() else {
        return Ok(None);
    };
    let Some(trace) = chain.trace() else {
        return Ok(None);
    };
    let [run] = trace.runs() else {
        return Ok(None);
    };
    let Some(spine) = run.blend().spine().single().cloned() else {
        return Ok(None);
    };
    // the band must run past both ends of the edge: where the ball's centres fold back short
    // of an end the trace ends there, and the round is not built
    let rails = run.rails();
    let [[a_lo, a_hi], [b_lo, b_hi]] = rails;
    let lo = a_lo.max(b_lo);
    let hi = a_hi.min(b_hi);
    if !(lo < ts && hi > te) {
        return Ok(None);
    }
    // the caps on the edge's end faces' planes, at its ends (row SD8), each normal along
    // the edge: the start's toward the edge, the end's away from it
    let stations = [ts, te];
    let mut chain_faces: Vec<FaceId> = fins.clone();
    chain_faces.extend(run.faces());
    let keep = curve.point(0.5 * (ts + te));
    let (Some(p0), Some(p1)) = (
        end_plane(body, v0, &chain_faces, keep),
        end_plane(body, v1, &chain_faces, keep),
    ) else {
        return Ok(None);
    };
    // each cap's plane and each rail's crossing of it
    let mut frames = Vec::with_capacity(2);
    // per station, each rail's crossing
    let mut crossings: Vec<f64> = Vec::with_capacity(4);
    for (t, dir) in [(ts, p0.normal), (te, -p1.normal)] {
        let at = spine.point(t);
        // the reference axis least along the plane's normal, chosen up front
        let up = if dir.z.abs() < dir.x.abs().max(dir.y.abs()) {
            Vec3::new(0.0, 0.0, 1.0)
        } else {
            Vec3::new(1.0, 0.0, 0.0)
        };
        let Some(frame) = Frame::new(at, dir, up) else {
            return Ok(None);
        };
        frames.push(frame);
        for (s, [r_lo, r_hi]) in run.blend().supports().iter().zip(rails) {
            let rail = |t: f64| s.surface().point(s.rail().point(t));
            // settled to rounding: the rail's end there is a vertex on the cap's plane
            let Some(c) = crate::corner::crossing_settled(rail, (at, dir), t, run.spans(), tol)
            else {
                return Ok(None);
            };
            if !(r_lo <= c && c <= r_hi) {
                return Ok(None);
            }
            crossings.push(c);
        }
    }
    let (Some(&f0), Some(&f1)) = (frames.first(), frames.get(1)) else {
        return Ok(None);
    };
    let &[c00, c01, c10, c11] = crossings.as_slice() else {
        return Ok(None);
    };
    let (Some(o0), Some(o1)) = (Extent1d::new(c00, c10), Extent1d::new(c01, c11)) else {
        return Ok(None);
    };
    let Some(res) = Resolution::new(tolerance * 2.0) else {
        return Ok(None);
    };
    let [s0, _] = run.faces();
    let face = match crate::geom::square_ended(
        body,
        run,
        [(v0, s0, f0), (v1, s0, f1)],
        [o0, o1],
        tol,
        res,
        budget,
        cx.stop,
    ) {
        Ok(f) => f,
        Err(GeomError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(GeomError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    // a net whose bounds are only sampled is not taken here
    if face.sampled().is_some() {
        return Ok(None);
    }
    let (FaceEnd::Capped { rib: rib0, .. }, FaceEnd::Capped { rib: rib1, .. }) =
        (&face.ends()[0], &face.ends()[1])
    else {
        return Ok(None);
    };
    let supports: Vec<Surface> = run
        .faces()
        .iter()
        .filter_map(|f| body.face(*f).map(|x| x.surface().clone()))
        .collect();
    // a NURBS support as the same surface over a domain holding its rail (PF1302)
    let mut continued = Vec::with_capacity(supports.len());
    for (s, r) in supports.iter().zip(face.rails()) {
        let Some(c) = continued_net(s, r, tol) else {
            return Ok(None);
        };
        continued.push(c);
    }
    let supports = continued;
    let Some(along) = along_edge(&spine, stations) else {
        return Ok(None);
    };
    let pieces = Pieces {
        spine: &spine,
        along: &along,
        stations,
        frames: [f0, f1],
        supports: &supports,
        round: face.surface(),
        rails: face.rails(),
        ribs: [rib0, rib1],
        mid: 0.5 * (ts + te),
        res: cx.doc.resolution(),
        tol,
        doc: cx.doc,
    };
    let Some(sections) = sections(&pieces, budget, cx.stop)? else {
        return Ok(None);
    };
    let Some(on_nets) = net_pcurves(&pieces, &sections, budget, cx.stop)? else {
        return Ok(None);
    };
    let Some(written) = write(&pieces, sections, &on_nets) else {
        return Ok(None);
    };
    let Written { body: w, round } = written;
    budget.charge(1)?;
    cx.stop.check()?;
    // perf: the op is 1.7-2.7x the pin's on the cone-wall rounds and chamfers (5.2x at turn
    // 0.2 r 2), release op-only counts after row SD8's caps on the end faces' planes (7-8%
    // less than with the slab's Boolean); the rest is the certified net and this Boolean's
    // proofs (docs/13 "The cone-wall round's Boolean B \ W"; SD8, PF1231)
    let Ok(done) = boolean(body, &w, BooleanOp::Subtract, cx) else {
        return Ok(None);
    };
    let changes = crate::crease::own(done.changes, &[(round, edge)]);
    let made: Vec<MadeFace> = changes
        .faces
        .created
        .iter()
        .filter(|(_, os)| {
            os.iter()
                .any(|o| matches!(o, scx_brep::Origin::Edge(x) if *x == edge))
        })
        .map(|(f, _)| MadeFace {
            face: *f,
            edge,
            chain: 0,
            ask: planned.ask(),
            blend: crate::MadeBlend::Rolled(run.blend().clone()),
        })
        .collect();
    if made.is_empty() {
        return Ok(None);
    }
    Ok(Some((done.body, changes, made, Vec::new())))
}

/// What `W` is written from ([`write`]).
struct Pieces<'a> {
    spine: &'a Curve,
    /// The edge between the stations, and its span ([`along_edge`]).
    along: &'a (Curve, Extent1d),
    /// The cap stations on the spine, start and end: the edge's ends.
    stations: [f64; 2],
    /// The caps' planes: the end faces'.
    frames: [Frame; 2],
    /// The supports' surfaces, support `j` rail `j`'s.
    supports: &'a [Surface],
    round: &'a Surface,
    rails: &'a [FaceRail; 2],
    ribs: [&'a Rib; 2],
    /// A spine parameter inside the edge.
    mid: f64,
    res: Resolution,
    tol: f64,
    doc: &'a scx_brep::Document,
}

/// `W` written, and its round's face.
struct Written {
    body: Brep,
    /// The round's face.
    round: FaceId,
}

/// `W` written by the region writer ([`closed_region`], the module docs); `None` where a
/// piece does not build.
#[allow(clippy::too_many_lines)]
fn write(p: &Pieces<'_>, cuts: Vec<Placed>, on_nets: &OnNets) -> Option<Written> {
    let [r0, r1] = p.rails;
    let [rib0, rib1] = p.ribs;
    let (Some(sa), Some(sb)) = (p.supports.first(), p.supports.get(1)) else {
        return None;
    };
    // the vertices: the edge's points at the stations (0, 1), and the rails' ends (2 + 2j + k)
    let ([a0, a1], [e00, e01, e10, e11]) = spots(p);
    let caps_on = p.frames.map(|f| Surface::Plane(Plane::new(f)));
    let vertices = [a0, a1, e00, e01, e10, e11];
    let vr = |j: usize, k: usize| 2 + 2 * j + k;
    let mut edges: Vec<RegionEdge> = Vec::with_capacity(9);
    let mut add = |curve: Curve, over: Extent1d, ends: [usize; 2], accuracy| {
        edges.push(RegionEdge {
            curve,
            over,
            ends,
            accuracy,
        });
        edges.len() - 1
    };
    // the edge between the stations
    let l = add(p.along.0.clone(), p.along.1, [0, 1], None);
    // the rails
    let [er0, er1] = [
        add(r0.curve().clone(), r0.over(), [vr(0, 0), vr(0, 1)], None),
        add(r1.curve().clone(), r1.over(), [vr(1, 0), vr(1, 1)], None),
    ];
    // the ribs, each from rail 0's end to rail 1's or back: (edge, forward), start then end
    let ribs = [(rib0, e00, e10, 0), (rib1, e01, e11, 1)].map(|(rib, p0, p1, k)| {
        let o = rib.over();
        let start = rib.curve().point(o.min());
        let forward = (start - p0).length() <= (start - p1).length();
        let vs = if forward {
            [vr(0, k), vr(1, k)]
        } else {
            [vr(1, k), vr(0, k)]
        };
        (
            add(rib.curve().clone(), o, vs, rib.sampled.clone()),
            forward,
        )
    });
    // the caps' sections of each support, from the edge's point to the rail's end: (edge,
    // forward) for support 0 at the start and the end, then support 1's
    let mut sections: Vec<(usize, bool)> = Vec::with_capacity(4);
    let mut pieces = cuts.into_iter();
    for j in 0..2 {
        for k in 0..2 {
            let (curve, over, forward) = pieces.next()?;
            let vs = if forward {
                [k, vr(j, k)]
            } else {
                [vr(j, k), k]
            };
            sections.push((add(curve, over, vs, None), forward));
        }
    }
    let use_of = |edge: usize, forward: bool, pcurve: Option<Curve2>, bound| RegionUse {
        edge,
        sense: if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        },
        pcurve,
        bound,
    };
    // a section's use, run out from the edge's point (`out`) or back to it; on its support
    // (`on_support`) a traced support's use carries the fitted pcurve, on the cap the writer
    // finds the exact one
    let sec = |j: usize, k: usize, out: bool, on_support: bool| {
        let &(e, forward) = sections.get(2 * j + k)?;
        let pc = on_support
            .then(|| on_nets.get(j).and_then(|n| n.as_ref()?.get(1 + k).cloned()))
            .flatten();
        Some(use_of(e, forward == out, pc, None))
    };
    // a rib's use, run from rail 0's end (`from_rail0`) or from rail 1's
    let rib_use = |k: usize, from_rail0: bool, on: Option<Curve2>| {
        let &(e, forward) = ribs.get(k)?;
        Some(use_of(e, forward == from_rail0, on, None))
    };
    let rail_bound = |r: &FaceRail| crate::insert::use_bound(r.bound).ok();
    let mut faces = Vec::with_capacity(5);
    // the strips: along the edge, out to the rail at the end, back along the rail, in at the
    // start
    for (j, (s, r, e)) in [(sa, r0, er0), (sb, r1, er1)].into_iter().enumerate() {
        faces.push(RegionFace {
            surface: s.clone(),
            uses: vec![
                use_of(
                    l,
                    true,
                    on_nets.get(j).and_then(|n| n.as_ref()?.first().cloned()),
                    None,
                ),
                sec(j, 1, true, true)?,
                use_of(e, false, Some(r.on_support().clone()), rail_bound(r)?),
                sec(j, 0, false, true)?,
            ],
        });
    }
    // the round: along rail 0, across the end's rib, back along rail 1, across the start's
    let round_at = faces.len();
    faces.push(RegionFace {
        surface: p.round.clone(),
        uses: vec![
            use_of(er0, true, Some(r0.on_blend().clone()), None),
            rib_use(1, true, Some(rib1.on_blend().clone()))?,
            use_of(er1, false, Some(r1.on_blend().clone()), None),
            rib_use(0, false, Some(rib0.on_blend().clone()))?,
        ],
    });
    // the caps: out along support 0's section, across the rib, back along support 1's
    for (k, (cap, rib)) in caps_on.into_iter().zip([rib0, rib1]).enumerate() {
        faces.push(RegionFace {
            surface: cap,
            uses: vec![
                sec(0, k, true, false)?,
                rib_use(k, true, rib.on_face.clone())?,
                sec(1, k, false, false)?,
            ],
        });
    }
    // a point inside, beside the edge at the middle station: a fifth of the way from the
    // edge to the chord between the feet, short of the round
    let m = p.spine.point(p.mid);
    let (f0, f1) = (r0.curve().point(p.mid), r1.curve().point(p.mid));
    let chord_mid = f0 + (f1 - f0) * 0.5;
    let inside = m + (chord_mid - m) * 0.2;
    let got = closed_region(&vertices, edges, faces, inside, *p.doc);
    let (body, ids) = got.ok()?;
    Some(Written {
        body,
        round: *ids.get(round_at)?,
    })
}

/// `s` continued past its face as the trace continued it, as a surface whose own domain
/// holds the rail `r` on it: a NURBS surface is the same surface over a domain grown to the
/// box of the rail's pcurve at its ends and middle, grown again by that box's size so the
/// cap's sections and the edge run on it too ([`NurbsSurface::extended`]: every line of the
/// net continued as its end piece's polynomial, bit for bit on its own domain), the march's
/// continuation, a ruled direction continued as its own segments so an extruded wall stays an
/// extrusion (row PF1999, [`NurbsSurface::extended_ruled_bounded`]); `None` where that continuation's certified bound exceeds `tol` or does not
/// build. Any other kind continues as itself.
///
/// [`NurbsSurface::extended`]: scx_nurbs_surface::NurbsSurface::extended
/// [`NurbsSurface::extended_ruled_bounded`]: scx_nurbs_surface::NurbsSurface::extended_ruled_bounded
fn continued_net(s: &Surface, r: &FaceRail, tol: f64) -> Option<Surface> {
    let Surface::Nurbs(n) = s else {
        return Some(s.clone());
    };
    let o = r.over();
    let mut held = n.domain();
    for t in [o.min(), o.mid(), o.max()] {
        let q = r.on_support().point(t);
        held = held.union(Extent2d::from_bounds(q.x, q.y, q.x, q.y)?);
    }
    let held = held.expanded(held.max_dimension())?;
    let (grown, bound) = n.extended_ruled_bounded(held).ok()?;
    (bound <= tol).then(|| Surface::Nurbs(std::sync::Arc::new(grown)))
}

/// The edge between the cap stations `[s0, s1]` on the spine, and the span of it that is
/// that piece: on a line the line through the stations' points over `[0, 1]`; on a NURBS
/// edge (row PF1986) the spine itself continued past its ends to the stations, each end piece
/// as its own polynomial ([`scx_nurbs::NurbsCurve::extended`]), as the trace and the
/// supports ([`continued_net`]) continue it, so it lies on both continued supports. `None`
/// for any other kind, or where it does not build.
fn along_edge(spine: &Curve, [s0, s1]: [f64; 2]) -> Option<(Curve, Extent1d)> {
    match spine {
        Curve::Line(_) => Some((
            Curve::Line(Line::through(spine.point(s0), spine.point(s1)).ok()?),
            Extent1d::new(0.0, 1.0)?,
        )),
        Curve::Nurbs(n) => {
            let over = Extent1d::new(s0, s1)?;
            let grown = n.extended(over).ok()?;
            Some((Curve::Nurbs(std::sync::Arc::new(grown)), over))
        }
        _ => None,
    }
}

/// Per support, on a NURBS one (`None` on any other, whose pcurves are the exact writer's):
/// the pcurves of the edge's line between the stations, then of its sections by the caps at
/// the start and the end, each by its edge's parameter.
type OnNets = Vec<Option<[Curve2; 3]>>;

/// The pcurves [`OnNets`] holds: on a NURBS support, where no closed form gives them, each
/// fitted and certified within the tolerance (`scx_surface::fit_pcurve`, exact where
/// [`scx_surface::pcurve_of`] has one), so the use needs no record of its own; `None` where
/// one does not fit (PF1302).
///
/// # Errors
///
/// A spent budget or a stop.
fn net_pcurves(
    p: &Pieces<'_>,
    cuts: &[Placed],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OnNets>, InsertError> {
    let (line, unit) = (&p.along.0, p.along.1);
    let aim = scx_surface::PcurveAim::within(p.tol);
    let mut out = Vec::with_capacity(2);
    for (j, s) in p.supports.iter().enumerate() {
        if !matches!(s, Surface::Nurbs(_)) {
            out.push(None);
            continue;
        }
        let mut three = Vec::with_capacity(3);
        let mut asks = vec![(line, unit)];
        for k in 0..2 {
            let Some((c, over, _)) = cuts.get(2 * j + k) else {
                return Ok(None);
            };
            asks.push((c, *over));
        }
        for (c, over) in asks {
            match scx_surface::fit_pcurve(c, s, over, aim, p.res, budget, stop) {
                Ok(f) => three.push(f.curve()),
                Err(scx_surface::PcurveFitError::Exhausted(x)) => {
                    return Err(InsertError::from(x));
                }
                Err(scx_surface::PcurveFitError::Stopped) => {
                    return Err(InsertError::from(Stopped));
                }
                Err(_) => return Ok(None),
            }
        }
        let Ok(three) = <[Curve2; 3]>::try_from(three) else {
            return Ok(None);
        };
        out.push(Some(three));
    }
    Ok(Some(out))
}

/// The diagonal of the box about `n`'s control points: how far any section of its spans
/// can reach from a point of it.
fn net_size(n: &scx_nurbs_surface::NurbsSurface<3>) -> f64 {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in n.points().points() {
        for ((l, h), x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
            *l = l.min(*x);
            *h = h.max(*x);
        }
    }
    Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).length()
}

/// A section's curve, the span of it that is the cut, and whether it runs from the edge's point
/// to the rail's end.
type Placed = (Curve, Extent1d, bool);

/// The edge's points at the stations, and the rails' ends (rail 0's start and end, then
/// rail 1's).
fn spots(p: &Pieces<'_>) -> ([Point3; 2], [Point3; 4]) {
    let [r0, r1] = p.rails;
    let rail_end = |r: &FaceRail, k: usize| {
        let o = r.over();
        r.curve().point(if k == 0 { o.min() } else { o.max() })
    };
    (
        p.stations.map(|t| p.spine.point(t)),
        [
            rail_end(r0, 0),
            rail_end(r0, 1),
            rail_end(r1, 0),
            rail_end(r1, 1),
        ],
    )
}

/// The caps' sections of each support, from the edge's point to the rail's end, support 0's
/// at the start and the end of the edge, then support 1's ([`section`]); `None` where one is
/// not found.
///
/// # Errors
///
/// A spent budget or a stop (PF1489): the inversions that place the section's ends are metered
/// and cancelled by the caller's.
fn sections(
    p: &Pieces<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Placed>>, InsertError> {
    let (Some(sa), Some(sb)) = (p.supports.first(), p.supports.get(1)) else {
        return Ok(None);
    };
    let ([a0, a1], [e00, e01, e10, e11]) = spots(p);
    let caps_on = p.frames.map(|f| Surface::Plane(Plane::new(f)));
    let mut cuts = Vec::with_capacity(4);
    for (s, ends_j) in [(sa, [e00, e01]), (sb, [e10, e11])] {
        for (cap, (from, to)) in caps_on.iter().zip([a0, a1].into_iter().zip(ends_j)) {
            let Some(cut) = section(s, cap, (from, to), p.res, budget, stop)? else {
                return Ok(None);
            };
            cuts.push(cut);
        }
    }
    Ok(Some(cuts))
}

/// The section of the support `s` by the cap's plane `cap`, from `from` (the edge's point)
/// to `to` (the rail's end): a line on a plane, else the closed form's curve whose span holds
/// both, over the piece between them, and whether the curve runs from `from` to `to`.
fn section(
    s: &Surface,
    cap: &Surface,
    (from, to): (Point3, Point3),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, InsertError> {
    if let Surface::Plane(_) = s {
        let plane = (|| {
            Some((
                Curve::Line(Line::through(from, to).ok()?),
                Extent1d::new(0.0, 1.0)?,
                true,
            ))
        })();
        return Ok(plane);
    }
    let tol = res.approx().mm();
    // The foot's uv; a spent budget or a set stop ends the build, an undecided foot is none
    // and any other failure is the build's refusal (row `PF1555`).
    let mut uv = |surface: &Surface, q: Point3| -> Result<Option<Point2>, InsertError> {
        let inverted = surface.invert(q, None, None, budget, stop);
        Ok(crate::foot::on_surface(inverted)?.map(|i| i.foot().at))
    };
    let mut around = |surface: &Surface| -> Result<Option<Extent2d>, InsertError> {
        let (Some(a), Some(b)) = (uv(surface, from)?, uv(surface, to)?) else {
            return Ok(None);
        };
        let pad = 0.5 * ((a.x - b.x).abs().max((a.y - b.y).abs())) + tol;
        Ok(Extent2d::from_bounds(
            a.x.min(b.x) - pad,
            a.y.min(b.y) - pad,
            a.x.max(b.x) + pad,
            a.y.max(b.y) + pad,
        ))
    };
    // a NURBS support is its net over its own domain only: the box about the two ends,
    // padded, is cut to it, as the closed form answers only inside that domain (row PF1986,
    // w 1 h 1.5 r 3: the caps stand far past the edge's ends, and the pad reached past the
    // continued wall's edge)
    let se = match s {
        Surface::Nurbs(n) => around(s)?.and_then(|e| e.intersect(n.domain())),
        _ => around(s)?,
    };
    // a NURBS support's section by the cap (an extrusion's carried generator) is answered only
    // for whole spans, so the cap's box is grown by the net's size to hold them (PF1302)
    let ce = match s {
        Surface::Nurbs(n) => around(cap)?.and_then(|e| e.expanded(net_size(n))),
        _ => around(cap)?,
    };
    let boxes = (se, ce);
    let (Some(se), Some(ce)) = boxes else {
        return Ok(None);
    };
    let got = analytic::intersect(s, &se, cap, &ce, [Accuracy::ZERO; 2], res);
    let Closed::Solved(Intersection::Pieces { curves, .. }) = got else {
        return Ok(None);
    };
    // Each end's place on a piece: certified for a NURBS piece (a carried generator), under the
    // caller's budget and stop; a spent budget or a stop ends the build.
    let mut at = |curve: &Curve, span: &Extent1d, q: Point3| -> Result<Option<f64>, InsertError> {
        match curve.invert_within(q, Some(span), budget, stop) {
            Ok(f) => {
                let f = f.foot();
                Ok((f.distance <= tol).then_some(f.at))
            }
            Err(scx_curve::CurveError::Exhausted(x)) => Err(InsertError::from(x)),
            Err(scx_curve::CurveError::Stopped) => Err(InsertError::from(Stopped)),
            Err(_) => Ok(None),
        }
    };
    for piece in curves {
        let (Some(t0), Some(t1)) = (
            at(&piece.curve, &piece.span, from)?,
            at(&piece.curve, &piece.span, to)?,
        ) else {
            continue;
        };
        let Some(over) = Extent1d::new(t0.min(t1), t0.max(t1)) else {
            continue;
        };
        return Ok(Some((piece.curve, over, t0 <= t1)));
    }
    Ok(None)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The plane `z = 0` as one bilinear NURBS patch over `[-50, 50]^2`: a support whose foot
    /// is a certified search, charged to a budget and polled against a stop.
    fn net_plane() -> Surface {
        let knots = || KnotVector::new(1, vec![-50.0, -50.0, 50.0, 50.0]).unwrap();
        let points = vec![
            [-50.0, -50.0, 0.0],
            [-50.0, 50.0, 0.0],
            [50.0, -50.0, 0.0],
            [50.0, 50.0, 0.0],
        ];
        let net = Net::new(2, 2, points).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    /// PF1489: the inversions that place a section's ends on a curved support are metered by
    /// the caller's budget and cancelled by its stop, not an unlimited one of their own.
    #[test]
    fn a_sections_ends_are_placed_under_the_callers_budget_and_stop() {
        let support = net_plane();
        let cap = Surface::Plane(Plane::new(Frame::WORLD));
        let ends = (Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
        let res = scx_brep::Document::default().resolution();
        let ok = section(
            &support,
            &cap,
            ends,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(ok.is_ok(), "{ok:?}");
        let spent = section(&support, &cap, ends, res, &mut Budget::new(0), &Stop::new());
        assert!(matches!(spent, Err(InsertError::Exhausted(_))), "{spent:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = section(&support, &cap, ends, res, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    }
}
