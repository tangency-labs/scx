// Written for solidcorex. Apache-2.0.
//! A shell's offset cut where it passes its opening's plane (row PF4621; the pin's
//! `opening_cuts_again` in `offset_executive/p1.rs`, solidcore#3454, read with the piecewise
//! merge it steers).
//!
//! **The event.** An open face `O` lies on a plane `P`; the faces are offset with `O` kept on
//! `P`. Where a neighbour of `O` on another kind of surface has an offset that passes through
//! `P` (its vertices lie on both sides, the pin's `passes_plane`), the offset faces meet `O`'s
//! plane a second time, away from the edge they share. A body that lies on one side of `P`
//! (the side of an inset shell past its opening, `scx-offset`'s `past_opening`) then has
//! vertices of its offset beyond `P`: an edge whose two faces' insets meet only beyond the
//! plane (a notch's end wall over a cylinder lying through the opening), its offset loops
//! running out past `P` and back, and a plane face beside `O` whose loop crosses itself on
//! `P`.
//!
//! **What the pin does.** Its merge leaves such a pair unrelated, so it intersects `O`'s copy
//! with the neighbour's offset and finds that cut; the pieces beyond `P` bound no region and
//! go. The cavity has no edge there: each face whose offset passes `P` ends on it, along an
//! edge with `O` that the input does not have.
//!
//! **What is built here**, on the replacement whose topology was kept, before its gate:
//! 1. The vertices beyond `P` by more than the zone, none of them `O`'s; the faces that hold
//!    them, each meeting `P` in a line (a plane, or a cylinder whose axis runs along `P`: a
//!    ruling, both closed forms).
//! 2. Each edge with one end beyond is cut where it crosses `P`: the meet, in `P`, of its two
//!    faces' lines, found on the edge. A cut that lands on an edge of `O` cuts that edge too,
//!    and the two cuts are one vertex.
//! 3. In each face, the run of its loop beyond `P` is replaced by the face's line between the
//!    run's two cuts: a new edge, which `O` takes too, in the sense its loop runs there. Where
//!    that line is the face's own edge with `O` between the two cuts, the face's loop runs back
//!    along it:
//!    that stretch goes from both faces, and the face's loop parts in two (a plane face, each
//!    part a face). `O` takes the new edges in place of the stretches it lost, from one cut to
//!    the other.
//! 4. The edges and vertices beyond `P` go; the faces' pcurves are written again.
//!
//! The caller gates the result as any other offset. **Not built** (`None`, the gate's refusal
//! stands): more than one run beyond in a face, a face that meets `P` in no line or in a
//! curve, an edge whose crossing is not one meet of its faces' lines inside it (a meet at its
//! end is where it already stands on `P`), a face beside the run with more than one loop that
//! parts, and new edges that do not chain from one of `O`'s cuts to the other.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin, VertexId,
};
use scx_curve::{Curve, Line};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::plane_itself::Cavity;
use super::{On, Resolved, absent, merge_into, on_edge, unwritten};
use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};

/// The opening's plane: a point on it and its normal out of the material (towards beyond).
#[derive(Clone, Copy)]
struct Opening {
    face: FaceId,
    o: Point3,
    n: Vec3,
}

impl Opening {
    fn height(self, p: Point3) -> f64 {
        self.n.dot(p - self.o)
    }
}

/// A line in the opening's plane: a point and a unit direction.
type InPlane = (Point3, Vec3);

/// The open plane face of `cavity` one of whose neighbours on another kind of surface has
/// vertices on both sides of its plane by more than `zone` (the pin's `opening_cuts_again`
/// with `passes_plane`).
fn opening(body: &Brep, open: &BTreeSet<FaceId>, zone: f64) -> Result<Option<Opening>, LocalError> {
    for &g in open {
        let Some(face) = body.face(g) else { continue };
        let Surface::Plane(plane) = face.surface() else {
            continue;
        };
        let Some(sign) = out_side(body, g)? else {
            continue;
        };
        let fr = plane.frame();
        let op = Opening {
            face: g,
            o: fr.origin(),
            n: fr.z().as_vec() * sign,
        };
        let passes = face.uses().any(|u| {
            u.edge().fins().any(|fin| {
                fin.face != g
                    && !open.contains(&fin.face)
                    && body.face(fin.face).is_some_and(|f| {
                        !matches!(f.surface(), Surface::Plane(_)) && {
                            let hs: Vec<f64> =
                                f.uses().map(|x| op.height(x.start().point())).collect();
                            hs.iter().any(|&h| h > zone) && hs.iter().any(|&h| h < -zone)
                        }
                    })
            })
        });
        if passes {
            return Ok(Some(op));
        }
    }
    Ok(None)
}

/// Where the surface of `face` meets the opening's plane, as lines: a plane's one, a
/// cylinder's two rulings where its axis runs along the plane and its radius reaches it.
/// `None` for anything else.
fn lines_on(surface: &Surface, op: Opening) -> Option<Vec<InPlane>> {
    match surface {
        Surface::Plane(p) => {
            let m = p.frame().z().as_vec();
            let d = op.n.cross(m);
            if d.length() <= EFF_ZERO_RAD {
                return None;
            }
            let (a, b) = (op.n.dot(op.o.to_vec()), m.dot(p.frame().origin().to_vec()));
            let nm = op.n.dot(m);
            let det = 1.0 - nm * nm;
            let q = op.n * ((a - b * nm) / det) + m * ((b - a * nm) / det);
            Some(vec![(Point3::new(q.x, q.y, q.z), d.normalized()?.as_vec())])
        }
        Surface::Cylinder(c) => {
            let fr = c.frame();
            let axis = fr.z().as_vec();
            if axis.dot(op.n).abs() > EFF_ZERO_RAD {
                return None;
            }
            let r = c.radius().mm();
            let dd = op.height(fr.origin());
            let s2 = r * r - dd * dd;
            if s2.is_nan() || s2 <= 0.0 {
                return None;
            }
            let s = s2.sqrt();
            let foot = fr.origin() - op.n * dd;
            let w = op.n.cross(axis).normalized()?.as_vec();
            Some(vec![(foot + w * s, axis), (foot - w * s, axis)])
        }
        _ => None,
    }
}

/// Where two lines of the plane meet, `None` for parallel ones.
fn meet((p, d): InPlane, (q, e): InPlane) -> Option<Point3> {
    let c = d.cross(e);
    let cc = c.dot(c);
    if cc <= EFF_ZERO_RAD * EFF_ZERO_RAD {
        return None;
    }
    let t = (q - p).cross(e).dot(c) / cc;
    Some(p + d * t)
}

/// Whether `p` lies on the line within `zone`.
fn on_line((q, d): InPlane, p: Point3, zone: f64) -> bool {
    let w = p - q;
    (w - d * w.dot(d)).length() <= zone
}

/// `body` (an offset that keeps its open faces on their planes) cut where it passes an open
/// face's plane (module docs); `None` where no open face's neighbour passes its plane, or the
/// cut is of a kind not built. What is spent is told whatever comes of it: in the report of a body
/// made, else as work no report carries.
///
/// # Errors
///
/// [`LocalError`]: the stop flag, the budget and the draft's defects.
pub fn cut_past_opening(
    body: &Brep,
    cavity: Cavity<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let mut budget = cx.budget();
    let made = cut_within(body, cavity, &mut budget, cx);
    super::told(made, budget.used(), cx)
}

/// [`cut_past_opening`] on `budget`, which alone has the work.
#[allow(clippy::too_many_lines)]
fn cut_within(
    body: &Brep,
    cavity: Cavity<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let zone = body.resolution().zone().mm();
    let Some(op) = opening(body, cavity.open, zone)? else {
        return Ok(None);
    };
    let stop = cx.stop;

    // 1. Beyond the plane.
    let beyond: BTreeSet<VertexId> = body
        .vertices()
        .filter(|v| op.height(v.point()) > zone)
        .map(scx_brep::Vertex::id)
        .collect();
    if beyond.is_empty() {
        return Ok(None);
    }
    let o_face = body.face(op.face).ok_or_else(|| absent(op.face.into()))?;
    let o_edges: BTreeSet<EdgeId> = o_face.uses().map(|u| u.edge().id()).collect();
    if o_face
        .uses()
        .any(|u| beyond.contains(&u.start().id()) || beyond.contains(&u.end().id()))
    {
        return Ok(None);
    }
    let mut touched: BTreeSet<FaceId> = BTreeSet::new();
    for &v in &beyond {
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        for e in vx.edges() {
            touched.extend(e.fins().map(|f| f.face));
        }
    }
    if touched.iter().any(|f| cavity.open.contains(f)) {
        return Ok(None);
    }
    let mut lines: BTreeMap<FaceId, Vec<InPlane>> = BTreeMap::new();
    for &f in &touched {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let Some(l) = lines_on(face.surface(), op) else {
            return Ok(None);
        };
        lines.insert(f, l);
    }

    // 2. The crossings: each edge with one end beyond, at the meet of its faces' lines.
    let mut cuts: Vec<(EdgeId, f64, Point3)> = Vec::new();
    for e in body.edges() {
        let [s, t] = [e.start().id(), e.end().id()];
        if beyond.contains(&s) == beyond.contains(&t) {
            continue;
        }
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let [f, g] = faces[..] else {
            return Ok(None);
        };
        let (Some(lf), Some(lg)) = (lines.get(&f), lines.get(&g)) else {
            return Ok(None);
        };
        let mut found: Vec<(f64, Point3)> = Vec::new();
        for &a in lf {
            for &b in lg {
                let Some(p) = meet(a, b) else { continue };
                match on_edge(body, e.id(), p, zone, budget, stop)? {
                    On::Inside(at) => {
                        if !found.iter().any(|(_, q)| q.distance(p) <= zone) {
                            found.push((at, p));
                        }
                    }
                    // a meet at the edge's end is where it already stands on the plane
                    On::AtEnd | On::Off => {}
                }
            }
        }
        let [(at, p)] = found[..] else {
            return Ok(None);
        };
        cuts.push((e.id(), at, p));
    }
    // A cut on an edge of the opening cuts that edge too.
    let mut on_o: BTreeMap<EdgeId, Vec<(f64, usize)>> = BTreeMap::new();
    for (k, &(_, _, p)) in cuts.iter().enumerate() {
        for &g in &o_edges {
            match on_edge(body, g, p, zone, budget, stop)? {
                On::Inside(at) => on_o.entry(g).or_default().push((at, k)),
                On::AtEnd => return Ok(None),
                On::Off => {}
            }
        }
    }

    let mut draft = body.edit();
    let mut at_cut: Vec<VertexId> = Vec::with_capacity(cuts.len());
    for &(e, at, p) in &cuts {
        let Ok((v, _)) = draft.split_edge(e, at) else {
            return Ok(None);
        };
        draft.vertex_mut(v).ok_or_else(|| absent(v.into()))?.point = p;
        at_cut.push(v);
    }
    let mut on_boundary: BTreeSet<VertexId> = BTreeSet::new();
    for (g, mut list) in on_o {
        list.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut rest = g;
        for (at, k) in list {
            let Ok((v, next)) = draft.split_edge(rest, at) else {
                return Ok(None);
            };
            let keep = *at_cut.get(k).ok_or_else(|| absent(v.into()))?;
            merge_into(&mut draft, [v, keep], budget, stop)?;
            on_boundary.insert(keep);
            rest = next;
        }
    }
    let use_ends = |draft: &scx_brep::Draft, u: &EdgeUse| {
        draft.edge(u.edge).map(|x| {
            let g = x.geometry();
            [g.start(u.sense), g.end(u.sense)]
        })
    };
    let gone: BTreeSet<EdgeId> = draft
        .edges()
        .filter(|e| e.ends().iter().any(|v| beyond.contains(v)))
        .map(scx_brep::Edge::id)
        .collect();

    // 3. Each face's run beyond replaced by its line, or by its own stretch with O run back.
    let mut bridges: Vec<(EdgeId, [VertexId; 2], Sense)> = Vec::new();
    let mut cancelled: BTreeSet<EdgeId> = BTreeSet::new();
    let mut new_loops: BTreeMap<FaceId, Vec<Vec<EdgeUse>>> = BTreeMap::new();
    for &f in &touched {
        let rec = draft
            .face(f)
            .ok_or_else(|| absent(f.into()))?
            .record()
            .clone();
        let mut out: Vec<Vec<EdgeUse>> = Vec::new();
        let mut parted = false;
        for lp in &rec.loops {
            let uses = &lp.uses;
            let n = uses.len();
            let is_gone = |i: usize| uses.get(i % n).is_some_and(|u| gone.contains(&u.edge));
            if !(0..n).any(is_gone) {
                out.push(uses.clone());
                continue;
            }
            // the run: starts after a kept use, ends before one
            let starts: Vec<usize> = (0..n)
                .filter(|&i| is_gone(i) && !is_gone(i + n - 1))
                .collect();
            let [first] = starts[..] else {
                return Ok(None);
            };
            let mut len = 0;
            while len < n && is_gone(first + len) {
                len += 1;
            }
            if len == n {
                return Ok(None);
            }
            let (Some(u_in), Some(u_out)) =
                (uses.get((first + n - 1) % n), uses.get((first + len) % n))
            else {
                return Ok(None);
            };
            let (Some([_, v_in]), Some([v_out, _])) =
                (use_ends(&draft, u_in), use_ends(&draft, u_out))
            else {
                return Ok(None);
            };
            // the uses from the run's end round to its start
            let kept: Vec<EdgeUse> = (0..n - len)
                .filter_map(|k| uses.get((first + len + k) % n).cloned())
                .collect();
            // the face's own stretch with O from v_out back to v_in
            let back = kept.iter().position(|u| {
                draft
                    .edge(u.edge)
                    .is_some_and(|x| x.fins().any(|fin| fin.face == op.face))
                    && use_ends(&draft, u) == Some([v_out, v_in])
            });
            match back {
                Some(i) if on_boundary.contains(&v_in) && on_boundary.contains(&v_out) => {
                    let Some(u) = kept.get(i) else {
                        return Ok(None);
                    };
                    cancelled.insert(u.edge);
                    // the loop parts at the stretch: v_in .. (before i) and (after i) .. v_out
                    let a: Vec<EdgeUse> = kept.get(i + 1..).unwrap_or_default().to_vec();
                    let b: Vec<EdgeUse> = kept.get(..i).unwrap_or_default().to_vec();
                    for part in [a, b] {
                        if !part.is_empty() {
                            out.push(part);
                        }
                    }
                    parted = true;
                }
                _ => {
                    let (Some(p), Some(q)) = (
                        draft.vertex(v_in).map(scx_brep::Vertex::point),
                        draft.vertex(v_out).map(scx_brep::Vertex::point),
                    ) else {
                        return Ok(None);
                    };
                    let on_face = lines.get(&f).is_some_and(|ls| {
                        ls.iter()
                            .any(|&l| on_line(l, p, zone) && on_line(l, q, zone))
                    });
                    if !on_face || p.distance(q) <= zone {
                        return Ok(None);
                    }
                    let Ok(line) = Line::through(p, q) else {
                        return Ok(None);
                    };
                    let Some(ivl) = Extent1d::new(0.0, 1.0) else {
                        return Ok(None);
                    };
                    let e = draft.add_edge(EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: Curve::Line(line),
                            interval: ivl,
                        },
                        [v_in, v_out],
                    ))?;
                    if draft.derive(e, Origin::Face(f)).is_err() {
                        return Ok(None);
                    }
                    // the new edge as O's loop runs along it: against the face's own sense
                    // where the two surfaces face the same way out of the material
                    let (Some(sf), Some(so)) = (out_side(body, f)?, out_side(body, op.face)?)
                    else {
                        return Ok(None);
                    };
                    bridges.push(if sf == so {
                        (e, [v_out, v_in], Sense::Reversed)
                    } else {
                        (e, [v_in, v_out], Sense::Forward)
                    });
                    let mut lp2 = kept;
                    lp2.push(EdgeUse::new(e, Sense::Forward, unwritten()));
                    out.push(lp2);
                }
            }
        }
        if parted && (out.len() > 2 || !matches!(rec.surface, Surface::Plane(_))) {
            return Ok(None);
        }
        new_loops.insert(f, out);
    }
    // the parted pieces: each loop of a parted face closes on itself
    for loops in new_loops.values() {
        for lp in loops {
            let ends: Vec<[VertexId; 2]> = lp.iter().filter_map(|u| use_ends(&draft, u)).collect();
            let n = ends.len();
            if n != lp.len()
                || (0..n).any(|i| ends.get(i).map(|x| x[1]) != ends.get((i + 1) % n).map(|x| x[0]))
            {
                return Ok(None);
            }
        }
    }

    // O: the stretches it lost replaced by the new edges, the other way round.
    let o_rec = draft
        .face(op.face)
        .ok_or_else(|| absent(op.face.into()))?
        .record()
        .clone();
    let mut o_loops: Vec<LoopRecord> = Vec::new();
    let mut placed = bridges.is_empty();
    for lp in &o_rec.loops {
        let uses = &lp.uses;
        let n = uses.len();
        let lost = |i: usize| uses.get(i % n).is_some_and(|u| cancelled.contains(&u.edge));
        if !(0..n).any(lost) {
            o_loops.push(lp.clone());
            continue;
        }
        let starts: Vec<usize> = (0..n).filter(|&i| lost(i) && !lost(i + n - 1)).collect();
        let [first] = starts[..] else {
            return Ok(None);
        };
        let mut len = 0;
        while len < n && lost(first + len) {
            len += 1;
        }
        let (Some(u_first), Some(u_last)) = (uses.get(first), uses.get((first + len - 1) % n))
        else {
            return Ok(None);
        };
        let (Some([from, _]), Some([_, to])) =
            (use_ends(&draft, u_first), use_ends(&draft, u_last))
        else {
            return Ok(None);
        };
        // the new edges, each as O runs along it, chained from `from` to `to`
        let mut path: Vec<EdgeUse> = Vec::new();
        let mut at = from;
        let mut left: Vec<(EdgeId, [VertexId; 2], Sense)> = bridges.clone();
        while at != to {
            let Some(k) = left.iter().position(|(_, [start, _], _)| *start == at) else {
                return Ok(None);
            };
            let (e, [_, end], sense) = left.remove(k);
            path.push(EdgeUse::new(e, sense, unwritten()));
            at = end;
        }
        if !left.is_empty() || placed {
            return Ok(None);
        }
        placed = true;
        let mut kept: Vec<EdgeUse> = (0..n - len)
            .filter_map(|k| uses.get((first + len + k) % n).cloned())
            .collect();
        kept.extend(path);
        o_loops.push(LoopRecord::new(kept));
    }
    if !placed {
        return Ok(None);
    }

    // Write the faces.
    let mut written: Vec<FaceId> = vec![op.face];
    draft
        .edit_face(op.face, |r| r.loops = o_loops)
        .ok_or_else(|| absent(op.face.into()))?;
    for (f, loops) in new_loops {
        let rec = draft
            .face(f)
            .ok_or_else(|| absent(f.into()))?
            .record()
            .clone();
        let parted = rec.loops.len() < loops.len();
        let mut loops = loops.into_iter();
        if parted {
            let first = loops.next().unwrap_or_default();
            draft
                .edit_face(f, |r| r.loops = vec![LoopRecord::new(first)])
                .ok_or_else(|| absent(f.into()))?;
            written.push(f);
            for lp in loops {
                let new = draft.add_face(FaceRecord::new(
                    rec.surface.clone(),
                    rec.sides,
                    vec![LoopRecord::new(lp)],
                ))?;
                if draft.derive(new, Origin::Face(f)).is_err() {
                    return Ok(None);
                }
                written.push(new);
            }
        } else {
            let loops: Vec<LoopRecord> = loops.map(LoopRecord::new).collect();
            draft
                .edit_face(f, |r| r.loops = loops)
                .ok_or_else(|| absent(f.into()))?;
            written.push(f);
        }
    }
    // 4. What lies beyond goes.
    for e in gone.iter().chain(&cancelled) {
        draft.remove_edge(*e);
    }
    for v in &beyond {
        draft.remove_vertex(*v);
    }
    for g in &written {
        draft
            .write_pcurves(*g, cx.doc)
            .map_err(LocalDefect::Pcurves)?;
    }
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok(Some(Done::new(made, changes, Report::empty(0))))
}
