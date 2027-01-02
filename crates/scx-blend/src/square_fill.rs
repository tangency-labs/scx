// Written for solidcorex. Apache-2.0.
//! A round that stops square at an earlier round which stands in its way there (rows `PF9234`,
//! `PF9730`, Brett D166).
//!
//! Where two edges of a pocket's floor are rounded one after the other, the second round's edge
//! ends where the first round begins, and it stops there square to the edge. The rolling ball gets
//! that far on the two flat faces unless the first round
//! - leans over it: it widens away from the corner, so that its smooth border crosses the second
//!   round's rail before the end, and it bends to the ball's side there ([`Blocked::Leans`]), or
//! - is tighter than the ball: at the end the ball stands in the first round's hollow
//!   ([`Blocked::Tighter`]).
//!
//! No plane or face alone ends the round there: the first round does up to some height, and the
//! square plane above it. What the round fills is known all the same: its own section between the two
//! planes, from end to end. It is made on a thin angle behind the two faces, whose ends are square, and
//! united with the part. On an outside edge the angle lies in the air and the part loses what is
//! filled of it.
//!
//! The choice is read from the edges at the ends ([`in_the_way`]) before anything is built or put on its
//! plane. After it nothing goes back to the rolled round: what fails is the end's refusal.

use std::collections::BTreeSet;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, VertexId};
use scx_make::Span;
use scx_num::budget::Budget;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::blend::{Measure, Section};
use scx_surface::{Surface, SurfaceError};

use crate::balance::{nested, noted};
use crate::carry_on::{Wedge, own, stopped, stops, wedge_on_line, wedge_on_planes};
use crate::insert::{Blended, InsertError, MadeFace};
use crate::{BlendAsk, BlendOptions, CornerKind, EdgeOverflow, EndKind, Size};

/// The least sine by which an earlier round's border leans over the end, and the least share by which
/// it is tighter: directions and curvatures read from exact data, compared to rounding.
const LEANS: f64 = 1e-6;

/// How far past the round's rails the angle's two sides reach, and how thick it is, as shares of the rails'
/// distance from the edge: it is read as standing behind the faces, and refused where it does not.
const PAST: f64 = 0.02;
const THICK: f64 = 0.01;

/// Why the ball does not get to the end `v`: the earlier round's edge there.
#[derive(Debug, Clone, Copy)]
enum Blocked {
    Leans(EdgeId),
    Tighter(EdgeId),
}

impl Blocked {
    const fn edge(self) -> EdgeId {
        match self {
            Self::Leans(o) | Self::Tighter(o) => o,
        }
    }
}

/// The blend of `asks`, one round of one straight edge between planes, where it stops square at an
/// earlier round in its way. `None` where it is no such round.
///
/// # Errors
///
/// A spent budget, a stop, and the end's refusal ([`EndKind::AtSmooth`]) where the part does not stand
/// behind the round all along, or the two could not be joined.
// perf: the size's kind and the edge's line first; then the ends' edges. Built, it costs a round on a bar and one Boolean
pub(crate) fn at_earlier_round(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let [ask] = asks else { return Ok(None) };
    let &[e] = ask.edges.as_slice() else {
        return Ok(None);
    };
    if ask.section != Section::Circle || !opts.setbacks.is_empty() {
        return Ok(None);
    }
    let Some(sizes) = end_sizes(body, e, &ask.size) else {
        return Ok(None);
    };
    let smooth = body.edge(e).is_some_and(|x| {
        [x.start().id(), x.end().id()]
            .into_iter()
            .any(|v| crate::plan::runs_on_beside(body, e, v))
    });
    if !smooth {
        return Ok(None);
    }
    // faces that are flat but stored as nets are read as their planes, and whether the round takes this
    // route is decided on the part as given, before anything of it is changed
    let mut budget = cx.budget();
    let keeps = opts.edge_overflow == EdgeOverflow::KeepEdges;
    let read = noted(&mut budget, cx, |budget, cx| {
        let with = crate::flat::run_on_flats(body, &BTreeSet::from([e]), budget, cx)?;
        let way = in_the_way(body, ask, (e, sizes), &with, keeps, budget, cx)?;
        Ok::<_, InsertError>((with, way))
    });
    let (with, way) = read?;
    let Some((vertex, way)) = way else {
        return Ok(None);
    };
    let refused = || InsertError::Corner {
        vertex,
        kind: CornerKind::End(EndKind::AtSmooth { edge: way.edge() }),
    };
    if with.is_empty() {
        return on_planes(body, ask, e, &refused, cx).map(Some);
    }
    // the Boolean can't meet such a net with its plane (row PF1926)
    let tol = cx.doc.resolution().approx().mm();
    let (flat, before) = match crate::flat::flatten(body, &with, tol, cx) {
        Ok(flat) => flat,
        Err(cause) if matches!(cause.kind(), ErrorKind::Unsupported | ErrorKind::Refused) => {
            return Err(refused());
        }
        Err(cause) => return Err(InsertError::Flatten { vertex, cause }),
    };
    let made = on_planes(&flat, ask, e, &refused, cx)?;
    let changes = before.then(made.done.changes, &made.done.body, |o| o);
    Ok(Some(Blended::new(
        Done::new(made.done.body, changes, made.done.report),
        made.made,
        Vec::new(),
    )))
}

/// The end of the edge `e` at which an earlier round stands in the way of the round of `ask`, and how; `None`
/// where the round is none [`at_earlier_round`] makes. The faces of `with` are read as their planes. With
/// `keeps` the far edges of the two faces are to be kept, which this route, rolling past them, does not.
fn in_the_way(
    body: &Brep,
    ask: &BlendAsk,
    (e, sizes): (EdgeId, [f64; 2]),
    with: &[(FaceId, Surface)],
    keeps: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(VertexId, Blocked)>, InsertError> {
    let size = ask.size.scale().mm();
    let Some(w) = wedge_on_planes(body, e, size, with, budget, cx)? else {
        return Ok(None);
    };
    let mut way = None;
    for (v, r) in w.vertices.into_iter().zip(sizes) {
        if crate::plan::runs_on_beside(body, e, v) {
            let found = blocked(body, &w, (e, v), r, budget, cx)?;
            way = way.or_else(|| found.map(|b| (v, b)));
        } else if !flat_across(body, &w, v, with) {
            return Ok(None);
        }
    }
    // a wall's foot across the band ends the round by a rule of its own
    if way.is_some() {
        let far = if keeps {
            crate::outline::passed_by_round(body, ask, e, budget, cx.stop)?
        } else {
            crate::outline::foot_beside(body, ask, (e, &[]), budget, cx.stop)?.filter(|f| !f.outer)
        };
        if far.is_some() {
            return Ok(None);
        }
    }
    Ok(way)
}

/// [`joined`] on a body whose faces about the edge `e` are planes.
fn on_planes(
    body: &Brep,
    ask: &BlendAsk,
    e: EdgeId,
    refused: &dyn Fn() -> InsertError,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut budget = cx.budget();
    let w = wedge_on_line(body, e, ask.size.scale().mm(), &mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    joined(body, ask, &w?.ok_or_else(refused)?, refused, cx)
}

/// The radius at the start and at the end of `e`; `None` for another size than a radius.
fn end_sizes(body: &Brep, e: EdgeId, size: &Size) -> Option<[f64; 2]> {
    match size {
        Size::Radius(r) => Some([r.mm(); 2]),
        Size::Law(law) if law.measure() == Measure::Radius => {
            let first = *law.values(0).first()?;
            let last = *law.values(law.pieces().checked_sub(1)?).last()?;
            let starts = body.edge(e)?.start().id() == law.from();
            (first > 0.0 && last > 0.0).then_some(if starts {
                [first, last]
            } else {
                [last, first]
            })
        }
        _ => None,
    }
}

/// Whether one flat face square to the edge of `w` ends it at `v`, the faces of `with` read as their planes.
fn flat_across(body: &Brep, w: &Wedge, v: VertexId, with: &[(FaceId, Surface)]) -> bool {
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let across: BTreeSet<FaceId> = vertex
        .edges()
        .flat_map(|o| o.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| !w.faces.contains(f))
        .collect();
    let mut across = across.into_iter();
    let (Some(f), None) = (across.next(), across.next()) else {
        return false;
    };
    let proved = with.iter().find(|(g, _)| *g == f).map(|(_, s)| s);
    let surface = proved.or_else(|| body.face(f).map(scx_brep::Face::surface));
    surface.is_some_and(|s| {
        matches!(s, Surface::Plane(p)
            if Vec3::from(p.frame().z()).cross(w.along).length() <= crate::corner::FLUSH)
    })
}

/// What stands in the way of a ball of radius `r` at the end `v` of the edge `e` of `w`: a smooth border
/// of one of its faces that leans over the edge onto a face bending to the ball, or an edge that carries `e` on and bends up from that
/// face closer than the ball.
fn blocked(
    body: &Brep,
    w: &Wedge,
    (e, v): (EdgeId, VertexId),
    r: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Blocked>, InsertError> {
    let (Some(vertex), Some(back)) = (body.vertex(v), crate::runout::leaving(body, e, v)) else {
        return Ok(None);
    };
    for o in vertex.edges().filter(|o| o.id() != e) {
        let Some(k) = w.faces.iter().position(|&f| o.fins().any(|x| x.face == f)) else {
            continue;
        };
        if crate::plan::continues_at(body, e, o.id(), v) {
            let EdgeShape::Curve { curve, interval } = o.shape() else {
                continue;
            };
            let j = if o.start().id() == v {
                curve.jet::<2>(interval.min(), Approach::Above)
            } else {
                curve.jet::<2>(interval.max(), Approach::Below)
            };
            let [d1, d2] = j.d;
            // the curvature vector, and how much of it goes into the face it runs on
            let bend = (d2 - d1 * (d2.dot(d1) / d1.dot(d1))) / d1.dot(d1);
            if w.into
                .get(k)
                .is_some_and(|i| bend.dot(*i) * r > 1.0 + LEANS)
            {
                return Ok(Some(Blocked::Tighter(o.id())));
            }
            continue;
        }
        let leans = crate::runout::leaving(body, o.id(), v)
            .is_some_and(|way| way.dot(back) > LEANS * way.length() * back.length());
        if leans {
            let smooth = crate::corner::tangent_at(body, o.id(), v, budget, cx.stop)
                .map_err(|_| stopped(ErrorKind::Exhausted, cx))?;
            if smooth.value && bends_to_the_ball(body, w, k, (o, vertex.point()), r, budget, cx)? {
                return Ok(Some(Blocked::Leans(o.id())));
            }
        }
    }
    Ok(None)
}

/// Whether the face across the smooth border `o` of the wedge's flat face `k` bends at `at` toward the
/// side a ball of radius `r` on that face stands on. One that bends the other way, as the foot of a boss
/// does over the material beside it, is no wall: the ball rolls on beside it (row `PF8645`).
fn bends_to_the_ball(
    body: &Brep,
    w: &Wedge,
    k: usize,
    (o, at): (scx_brep::Edge<'_>, Point3),
    r: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    // the ball stands where the wedge's other face runs from the edge
    let (Some(&own), Some(&side)) = (w.faces.get(k), w.into.get(1 - k)) else {
        return Ok(false);
    };
    let Some(next) = o.fins().map(|x| x.face).find(|f| *f != own) else {
        return Ok(false);
    };
    let Some(surface) = body.face(next).map(scx_brep::Face::surface) else {
        return Ok(false);
    };
    match surface.invert(at, None, None, budget, cx.stop) {
        // along the border the face keeps the flat one's normal, so its bend is all across it
        Ok(i) => Ok(crate::trace::curvature_toward(surface, i.foot().at, side) * r > LEANS),
        Err(SurfaceError::Exhausted(_)) => Err(stopped(ErrorKind::Exhausted, cx)),
        Err(SurfaceError::Stopped) => Err(stopped(ErrorKind::Cancelled, cx)),
        Err(_) => Ok(false),
    }
}

/// `body` with the round of `ask` on the edge of `w` made on an angle of its own and joined to it.
fn joined(
    body: &Brep,
    ask: &BlendAsk,
    w: &Wedge,
    refused: &dyn Fn() -> InsertError,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mark = cx.scratch.owed_mark();
    let fail = |kind: ErrorKind, cx: &Cx<'_>| {
        if stops(kind) {
            stopped(kind, cx)
        } else {
            refused()
        }
    };
    let bar = bar(w, ask.size.scale().mm(), refused, cx)?;
    // the angle's own inside edge, along the pick
    let near = |v: VertexId| {
        [w.start, w.end].iter().position(|p| {
            bar.vertex(v).is_some_and(|x| {
                x.point().distance(*p) <= 1e-9 * (1.0 + (w.end - w.start).length())
            })
        })
    };
    let picked = bar
        .edges()
        .find_map(|x| match (near(x.start().id()), near(x.end().id())) {
            (Some(0), Some(1)) => Some((x.id(), [x.start().id(), x.end().id()])),
            (Some(1), Some(0)) => Some((x.id(), [x.end().id(), x.start().id()])),
            _ => None,
        });
    let Some((edge, ends)) = picked else {
        return Err(refused());
    };
    let size = match &ask.size {
        Size::Law(law) => {
            let [start, end] = ends;
            let first = w.vertices.first() == Some(&law.from());
            Size::law((**law).clone().starting_at(if first { start } else { end }))
        }
        size => size.clone(),
    };
    let on_bar = BlendAsk {
        edges: vec![edge],
        size,
        section: ask.section,
    };
    let square = BlendOptions {
        ends: crate::EndStyle::Square,
        ..BlendOptions::default()
    };
    let filled =
        crate::insert::blend_unplaced(&bar, &[on_bar], &square, cx).map_err(|e| {
            match ask.edges.first() {
                Some(&pick) if e.end_unread() => e.end_on_part(pick),
                _ => fail(e.kind(), cx),
            }
        })?;
    let how = if w.concave {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let tool = &filled.done.body;
    // decided by proof in both modes: where the first round widens slowly the end's plane meets it a
    // few 1e-4 over the floor, and the sampled reading of the plane's own edges misses the crossing
    // there (radius 4 to 4.2 and back, 4 to 4.5; the sampled march itself is right)
    // perf: a proved Boolean in Sample mode, on this route alone
    let proving = cx.settings.with_proofs(Proofs::Prove);
    let mut proved = Cx::new(cx.doc, &proving, cx.scratch, cx.stop, cx.trace);
    let done = nested(&mut proved.budget(), &mut proved, |cx| {
        boolean(body, tool, how, cx).map_err(|e: BooleanError| fail(e.kind(), cx))
    })?;
    let mut passes = crate::made_corner::Passes::default();
    let mut made: Vec<MadeFace> = Vec::new();
    for f in done.body.faces() {
        let Some(from) = done.changes.faces.origins(f.id()) else {
            continue;
        };
        let of_bar: Vec<FaceId> = from
            .iter()
            .filter_map(|o| match o {
                Origin::Operand(n, Entity::Face(x)) if *n == Operand::from_raw(1) => Some(*x),
                _ => None,
            })
            .collect();
        if let Some(m) = filled.made.iter().find(|m| of_bar.contains(&m.face)) {
            made.push(MadeFace {
                wedge: None,
                face: f.id(),
                edge: w.edge,
                chain: 0,
                ask: 0,
                blend: m.blend.clone(),
            });
            continue;
        }
        // a side of the angle that shows stands where the part does not back the round
        let end = matches!(f.surface(), Surface::Plane(p)
            if Vec3::from(p.frame().z()).cross(w.along).length() <= crate::corner::FLUSH);
        if !end && of_bar.len() == from.iter().count() && !of_bar.is_empty() {
            return Err(refused());
        }
    }
    if made.is_empty() {
        return Err(refused());
    }
    let mut out = done.body;
    passes.end(done.changes, made, Vec::new(), Vec::new(), &out);
    let (Some(changes), made, corners) = passes.into_parts() else {
        return Err(refused());
    };
    let changes = own(changes, &made);
    let warned = settle(&mut out, cx.scratch, mark);
    let report = Report::new(warned, Vec::new(), Vec::new(), 0);
    Ok(Blended::new(Done::new(out, changes, report), made, corners))
}

/// The thin angle along the edge of `w`, from end to end: its inside faces on the two faces' planes, past
/// the rails of a round of `size`; behind the faces of an inside edge, before those of an outside one.
fn bar(
    w: &Wedge,
    size: f64,
    refused: &dyn Fn() -> InsertError,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let [a, b] = w.into;
    let [n, m] = w.normals;
    let cos = a.dot(b) / (a.length() * b.length());
    let rail = size * ((1.0 + cos) / (1.0 - cos)).sqrt();
    let (reach, thick) = (rail * (1.0 + PAST), rail * THICK);
    let back = if w.concave { -thick } else { thick };
    let (n, m) = (n * back, m * back);
    let (Some(ua), Some(ub)) = (a.normalized(), b.normalized()) else {
        return Err(refused());
    };
    let (a, b) = (Vec3::from(ua) * reach, Vec3::from(ub) * reach);
    // where the two backs meet
    let knee = (n + m) / (1.0 + n.dot(m) / (thick * thick));
    let y = w.along.cross(Vec3::from(ua));
    let flat = |q: Vec3| Point2::new(q.dot(Vec3::from(ua)), q.dot(y));
    let ring = [Vec3::new(0.0, 0.0, 0.0), a, a + n, knee, b + m, b].map(flat);
    let sides = (0..ring.len())
        .filter_map(|i| {
            Some(Segment::Line {
                start: *ring.get(i)?,
                end: *ring.get((i + 1) % ring.len())?,
            })
        })
        .collect();
    let frame = Frame::new(w.start, w.along, Vec3::from(ua)).ok_or_else(refused)?;
    let region = Region::new(sides, Vec::new(), cx.doc.resolution()).map_err(|_| refused())?;
    let span = Span::new(
        Length::from_mm(0.0),
        Length::from_mm((w.end - w.start).length()),
    );
    let made = scx_make::extrude(&region, &frame, span, cx);
    match made {
        Ok(done) => Ok(done.body),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Err(_) => Err(refused()),
    }
}
