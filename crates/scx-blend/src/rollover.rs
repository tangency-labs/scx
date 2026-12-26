// Written for solidcorex. Apache-2.0.
//! The corner Roll-over's second pass (row `BL15`, research 80 `BL15r`): a concave round
//! between a plane `E` and a cylinder `C` square to it, run along the whole of `E`'s
//! boundary on `C`, that ends where `C` runs on smoothly into a face meeting `E` at a rim
//! (the pin's `concave_chain` meeting its cliff: a fin's top round where the fin's root
//! rounds run into the tube).
//!
//! The round's added material is the round's turned section (the region between `E`, `C`
//! and the round's torus) over `E`'s face, cut flush with `E`'s rims continued along the
//! axis: `B ∪ (W ∩ P)`, `W` the section turned a whole turn about `C`'s axis and `P` the face
//! `E` extruded along it. One Boolean union builds it; no join is solved at a vertex, so a
//! seam vertex on the chain (the pin's `chain_off_seams`, #19505) needs no turn: `W`'s seam
//! is put on `C`'s own seam ruling, the one place it is written.
//!
//! Built on main by row `BL15t`: the rims may be the fin's root rounds (cylinders on axes
//! parallel to `C`'s, met where `W`'s torus meets them, the tangent node of research 80
//! `BL15s` at `W`'s inner equator), and a chain run on across `C`'s seam vertex, whose trace
//! keeps no run, takes its round's definition from the edge alone (crease's off-face read).
//!
//! Detection reads the plan and the body and decides; a plan it does not match, or a union
//! that reaches a face other than `E`, `C` and the rims, is left to the routed path (its
//! refusal unchanged).

pub(crate) mod cusp;
pub(crate) mod ledge;
pub(crate) mod notch;

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::budget::Budget;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::{Bend, BlendAsk, InsertError, MadeCorner, MadeFace, Plan};

/// What [`concave`] answers: the body, its changes, the made faces and fills (none).
type Rolled = (Brep, scx_brep::Changes, Vec<MadeFace>, Vec<MadeCorner>);

/// The chain's plane `E`, cylinder `C`, the side the round lies on and its radius.
struct Roll {
    plane: FaceId,
    tube: FaceId,
    /// A point of `C`'s axis on `E`'s plane.
    centre: Point3,
    /// `C`'s unit axis, pointing from `E` along `C` (the side the round lies on).
    up: Vec3,
    /// `C`'s seam direction from the axis, square to `up`.
    seam: Vec3,
    tube_radius: f64,
    /// `+1` where `E` lies outside `C`, `-1` inside.
    out: f64,
    radius: f64,
    /// The first asked edge, the round face's origin.
    edge: EdgeId,
    chain: usize,
    ask: usize,
    /// Every edge between `E` and `C`.
    sides: BTreeSet<EdgeId>,
}

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

/// The faces of `e`'s fins.
fn faces_of(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    match body.edge(e) {
        Some(g) => g.fins().map(|f| f.face).collect(),
        None => Vec::new(),
    }
}

/// The edges a face's loops use, with their faces.
fn bounds(body: &Brep, f: FaceId) -> Vec<EdgeId> {
    match body.face(f) {
        Some(g) => g.uses().map(|u| u.record().edge).collect(),
        None => Vec::new(),
    }
}

fn point(body: &Brep, v: VertexId) -> Option<Point3> {
    body.vertex(v).map(scx_brep::Vertex::point)
}

/// The face's vertices' heights along `up` from `centre`, least and most.
fn heights(body: &Brep, f: FaceId, centre: Point3, up: Vec3) -> Option<(f64, f64)> {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for e in bounds(body, f) {
        for v in body.edge(e)?.ends() {
            let h = (point(body, v)? - centre).dot(up);
            lo = lo.min(h);
            hi = hi.max(h);
        }
    }
    lo.is_finite().then_some((lo, hi))
}

/// Whether `s` runs along `up`: a plane containing it, or a cylinder about it.
fn upright(s: &Surface, up: Vec3) -> bool {
    match s {
        Surface::Plane(p) => Vec3::from(p.frame().z()).dot(up).abs() <= 1e-9,
        Surface::Cylinder(c) => Vec3::from(c.frame().z()).cross(up).length() <= 1e-9,
        _ => false,
    }
}

/// The unit normal line of an upright `s` at `q` (sign free).
pub(crate) fn normal_at(s: &Surface, q: Point3) -> Option<Vec3> {
    match s {
        Surface::Plane(p) => Some(p.frame().z().into()),
        Surface::Cylinder(c) => {
            let a: Vec3 = c.frame().z().into();
            let w = q - c.frame().origin();
            unit(w - a * w.dot(a))
        }
        _ => None,
    }
}

/// The plan's concave chain the second pass takes, read off the body (module docs).
#[allow(clippy::too_many_lines)]
fn read(body: &Brep, plan: &Plan, asks: &[BlendAsk], tol: f64) -> Option<(Roll, Vec<FaceId>)> {
    let chains = plan.chains();
    let first = chains.first()?;
    if chains
        .iter()
        .any(|c| c.bend() != Bend::Concave || c.ask() != first.ask())
    {
        return None;
    }
    let ask = asks.get(first.ask())?;
    let (Some(r), Section::Circle) = (ask.size.radius(), ask.section) else {
        return None;
    };
    let radius = r.mm();
    let asked: BTreeSet<EdgeId> = chains
        .iter()
        .flat_map(|c| c.chain().links().iter().flat_map(|l| l.pieces().iter()))
        .collect();
    let edge = *asked.first()?;
    // the plane and the cylinder of the first edge; every asked edge between the same two
    let pair = faces_of(body, edge);
    let [a, b] = pair.as_slice() else {
        return None;
    };
    let surf = |f: FaceId| body.face(f).map(|g| g.surface().clone());
    let (plane, tube) = match (surf(*a)?, surf(*b)?) {
        (Surface::Plane(_), Surface::Cylinder(_)) => (*a, *b),
        (Surface::Cylinder(_), Surface::Plane(_)) => (*b, *a),
        _ => return None,
    };
    let (Surface::Plane(ep), Surface::Cylinder(cy)) = (surf(plane)?, surf(tube)?) else {
        return None;
    };
    let axis: Vec3 = cy.frame().z().into();
    if Vec3::from(ep.frame().z()).cross(axis).length() > 1e-9 {
        return None;
    }
    let on_both = |e: EdgeId| {
        let fs = faces_of(body, e);
        fs.len() == 2 && fs.contains(&plane) && fs.contains(&tube)
    };
    if !asked.iter().all(|e| on_both(*e)) {
        return None;
    }
    // the whole of E's boundary on C: the asked edges and those run on into across a vertex
    // of C's seam (the pin's `with_run_ons`)
    let e_bounds = bounds(body, plane);
    let all: BTreeSet<EdgeId> = e_bounds.iter().copied().filter(|e| on_both(*e)).collect();
    let seam_vertices: BTreeSet<VertexId> = bounds(body, tube)
        .into_iter()
        .filter(|e| faces_of(body, *e).iter().all(|f| *f == tube))
        .filter_map(|e| body.edge(e).map(scx_brep::Edge::ends))
        .flatten()
        .collect();
    let mut have = asked.clone();
    loop {
        let more: Vec<EdgeId> = all
            .iter()
            .filter(|e| !have.contains(e))
            .filter(|e| {
                body.edge(**e).is_some_and(|g| {
                    g.ends().iter().any(|v| {
                        seam_vertices.contains(v)
                            && have
                                .iter()
                                .any(|h| body.edge(*h).is_some_and(|x| x.ends().contains(v)))
                    })
                })
            })
            .copied()
            .collect();
        if more.is_empty() {
            break;
        }
        have.extend(more);
    }
    if have != all {
        return None;
    }
    // the side: C runs on from E far enough for the round, the rims stay below E
    let centre0 = cy.frame().origin();
    let w = ep.frame().origin() - centre0;
    let centre = centre0 + axis * w.dot(axis);
    // the side: the rims lie below E, C runs on above it far enough for the round
    let mut below = (false, false);
    for e in e_bounds.iter().filter(|e| !all.contains(e)) {
        for f in faces_of(body, *e) {
            if f == plane || f == tube {
                continue;
            }
            let (lo, hi) = heights(body, f, centre, axis)?;
            below.0 |= hi > tol;
            below.1 |= lo < -tol;
        }
    }
    let up = match below {
        (false, true) => axis,
        (true, false) => -axis,
        _ => return None,
    };
    let (_, hi) = heights(body, tube, centre, up)?;
    if hi < radius - tol {
        return None;
    }
    let tube_radius = cy.radius().mm();
    // every other face on E is a rim: upright, below E, met at a sharp edge
    let mut rims = Vec::new();
    for e in &e_bounds {
        if all.contains(e) {
            continue;
        }
        for f in faces_of(body, *e) {
            if f == plane || rims.contains(&f) {
                continue;
            }
            if f == tube || !upright(&surf(f)?, up) {
                return None;
            }
            let (_, top) = heights(body, f, centre, up)?;
            if top > tol {
                return None;
            }
            rims.push(f);
        }
    }
    // each end of the chain meets its cliff: C runs on smoothly into a rim there
    let mut count: std::collections::BTreeMap<VertexId, usize> = std::collections::BTreeMap::new();
    for e in &all {
        for v in body.edge(*e)?.ends() {
            *count.entry(v).or_default() += 1;
        }
    }
    let ends: Vec<VertexId> = count
        .iter()
        .filter(|(_, n)| **n == 1)
        .map(|(v, _)| *v)
        .collect();
    if ends.len() != 2 {
        return None;
    }
    for v in &ends {
        let q = point(body, *v)?;
        let n_c = normal_at(&Surface::Cylinder(cy), q)?;
        let smooth = rims.iter().any(|f| {
            surf(*f)
                .and_then(|s| normal_at(&s, q))
                .is_some_and(|n| n.cross(n_c).length() <= 1e-6)
                && bounds(body, *f).iter().any(|x| {
                    faces_of(body, *x).contains(&tube)
                        && body.edge(*x).is_some_and(|g| g.ends().contains(v))
                })
        });
        if !smooth {
            return None;
        }
    }
    // E's face lies outside C or inside it
    let probe = rims
        .iter()
        .flat_map(|f| bounds(body, *f))
        .filter_map(|e| body.edge(e))
        .flat_map(scx_brep::Edge::ends)
        .filter_map(|v| point(body, v))
        .map(|q| {
            let w = q - centre;
            (w - axis * w.dot(axis)).length() - tube_radius
        })
        .find(|d| d.abs() > tol)?;
    let seam = unit(cy.frame().x().into())?;
    Some((
        Roll {
            plane,
            tube,
            centre,
            up,
            seam,
            tube_radius,
            out: probe.signum(),
            radius,
            edge,
            chain: 0,
            ask: first.ask(),
            sides: all,
        },
        rims,
    ))
}

/// `E`'s face in `frame`'s plane: each loop's lines and arcs.
fn outline(
    body: &Brep,
    f: FaceId,
    frame: &Frame,
    res: scx_num::units::Resolution,
) -> Option<Region> {
    let x: Vec3 = frame.x().into();
    let y: Vec3 = frame.y().into();
    let z: Vec3 = frame.z().into();
    let o = frame.origin();
    let flat = |q: Point3| Point2::new((q - o).dot(x), (q - o).dot(y));
    let face = body.face(f)?;
    let mut loops = Vec::new();
    for lp in face.loops() {
        let mut segs = Vec::new();
        for u in lp.uses() {
            let (a, b) = (flat(u.start().point()), flat(u.end().point()));
            let g = u.edge();
            let EdgeShape::Curve { curve, .. } = g.shape() else {
                return None;
            };
            let seg = match curve {
                Curve::Line(_) => Segment::line(a, b),
                Curve::Circle(c) => {
                    let turns = Vec3::from(c.frame().z()) * c.sense().sign();
                    if turns.cross(z).length() > 1e-9 || g.start().id() == g.end().id() {
                        return None;
                    }
                    let along = if u.sense() == Sense::Forward {
                        1.0
                    } else {
                        -1.0
                    };
                    let ccw = turns.dot(z) * along > 0.0;
                    let s = if ccw { Sense::Forward } else { Sense::Reversed };
                    Segment::arc(flat(c.frame().origin()), a, b, s)
                }
                _ => return None,
            };
            segs.push(seg);
        }
        loops.push(segs);
    }
    let mut it = loops.into_iter();
    let outer = it.next()?;
    Region::new(outer, it.collect(), res).ok()
}

/// The concave corner Roll-over of `plan`, where it is one (module docs); `None` leaves the
/// plan to the routed path.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn concave(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Rolled>, InsertError> {
    let doc = cx.doc;
    let res = doc.resolution();
    let tol = res.approx().mm();
    budget.charge(1)?;
    let Some((c, rims)) = read(body, plan, asks, tol) else {
        return Ok(None);
    };
    // the round's definition: the first asked edge's run, or (a chain run on across the
    // seam vertex, whose own trace is not kept) any run of the plan on an edge between `E`
    // and `C`, which is the same round (one torus about `C`'s axis)
    let runs = || {
        plan.chains()
            .iter()
            .filter_map(crate::Planned::trace)
            .flat_map(|t| t.runs().iter())
    };
    let blend = runs()
        .find(|run| run.covers(c.edge))
        .or_else(|| runs().find(|run| c.sides.iter().any(|&e| run.covers(e))))
        .map(|run| run.blend().clone());
    // no run kept (a chain run on across the seam vertex): the round of the edge alone, as
    // crease reads an off-face round's
    let blend = match (blend, asks.get(c.ask)) {
        (Some(b), _) => Some(b),
        (None, Some(a)) => crate::crease::blend_of(
            body,
            c.ask,
            a,
            c.edge,
            &crate::crease::Nets::default(),
            budget,
            cx,
        )?,
        (None, None) => None,
    };
    let Some(blend) = blend else {
        return Ok(None);
    };
    let (r, big_r, s) = (c.radius, c.tube_radius, c.out);
    // W: the section in the half plane through the seam, x out from the axis, y up
    let Some(frame) = Frame::new(c.centre, c.seam.cross(c.up), c.seam) else {
        return Ok(None);
    };
    let p = Point2::new(big_r, 0.0);
    let a = Point2::new(big_r + s * r, 0.0);
    let b = Point2::new(big_r, r);
    let o = Point2::new(big_r + s * r, r);
    let arc = if s > 0.0 {
        Sense::Reversed
    } else {
        Sense::Forward
    };
    let segs = vec![
        Segment::line(p, a),
        Segment::arc(o, a, b, arc),
        Segment::line(b, p),
    ];
    let Ok(section) = Region::new(segs, Vec::new(), res) else {
        return Ok(None);
    };
    budget.charge(1)?;
    let w = match revolve(&section, &frame, Turn::Full, cx) {
        Ok(w) => w,
        Err(e) if crate::carry_on::stops(e.kind()) => {
            return Err(crate::carry_on::stopped(e.kind(), cx));
        }
        Err(_) => return Ok(None),
    };
    // P: E's face extruded along the axis past the round
    let Some(flat) = Frame::new(c.centre, c.up, c.seam) else {
        return Ok(None);
    };
    let Some(face) = outline(body, c.plane, &flat, res) else {
        return Ok(None);
    };
    let span = Span::new(Length::from_mm(-r), Length::from_mm(2.0 * r));
    let prism = match extrude(&face, &flat, span, cx) {
        Ok(prism) => prism,
        Err(e) if crate::carry_on::stops(e.kind()) => {
            return Err(crate::carry_on::stopped(e.kind(), cx));
        }
        Err(_) => return Ok(None),
    };
    budget.charge(1)?;
    cx.stop.check()?;
    let cut = match boolean(&w.body, &prism.body, BooleanOp::Intersect, cx) {
        Ok(cut) => cut,
        Err(e) if crate::carry_on::stops(e.kind()) => {
            return Err(crate::carry_on::stopped(e.kind(), cx));
        }
        Err(_) => return Ok(None),
    };
    let round = cut
        .body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(scx_brep::Face::id);
    let Some(round) = round else {
        return Ok(None);
    };
    budget.charge(1)?;
    let done = match boolean(body, &cut.body, BooleanOp::Union, cx) {
        Ok(done) => done,
        Err(e) if crate::carry_on::stops(e.kind()) => {
            return Err(crate::carry_on::stopped(e.kind(), cx));
        }
        Err(_) => return Ok(None),
    };
    // the union reaches only E, C and the rims
    let mut kept: BTreeSet<FaceId> = rims.into_iter().collect();
    kept.insert(c.plane);
    kept.insert(c.tube);
    let ch = &done.changes.faces;
    let touched = ch
        .replaced
        .iter()
        .map(|(f, _)| *f)
        .chain(ch.removed.iter().copied())
        .chain(ch.split.iter().map(|x| x.from))
        .chain(
            ch.merged
                .iter()
                .flat_map(|m| core::iter::once(m.survivor).chain(m.absorbed.iter().copied())),
        );
    for f in touched {
        if body.face(f).is_some() && !kept.contains(&f) {
            return Ok(None);
        }
    }
    let (changes, rounds) = crate::crease::own(done.changes, &[(round, c.edge)]);
    let made = changes
        .faces
        .created
        .iter()
        .map(|(face, _)| face)
        .filter(|face| rounds.contains(face))
        .map(|face| MadeFace {
            face: *face,
            edge: c.edge,
            chain: c.chain,
            ask: c.ask,
            blend: crate::MadeBlend::Rolled(blend.clone()),
        })
        .collect::<Vec<_>>();
    if made.is_empty() {
        return Ok(None);
    }
    Ok(Some((done.body, changes, made, Vec::new())))
}
