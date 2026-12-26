// Written for solidcorex. Apache-2.0.
//! A wall a closed chain's chamfer takes whole (row `PF5548`): a hole's rim chamfered by the
//! height of the hole's wall, or by more, so the foot on the wall lies on the wall's far edge
//! or past it all round.
//!
//! The wall is gone, and with it its far edges: the floor is whole across the opening. The
//! sheet then ends where it meets the floor, and where the foot lies on the far edge along a
//! stretch of the chain and leaves it further on, it leaves it tangentially (on
//! `hole_rim_over_round` at 10 the foot is on the bottom circle round the top's half and dips
//! below it along the round), a contact with no crossing to isolate at any width. So no cut
//! is asked: the floor is a plane and a chamfer's net is straight across, so each section
//! meets it at one place, known in closed form, and the piece's foot rail is written there
//! ([`FloorFoot`], [`super::even_rail::floor_rail`]). The rail is the sheet's edge on the
//! floor, sewn into the body without the wall ([`SpentWall::body`]).
//!
//! Decided from the geometry before any cut ([`spent_wall`]): the floor is one plane, the far
//! edges are whole loops of it, and every control point of the feet's curves lies on the plane
//! within the tolerance or past it, which holds the whole curves there.

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, LoopRecord, UseGeom, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::Placed;
use crate::InsertError;
use crate::flat::{Halt, proved_plane};
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, open_face};

/// A wall taken whole.
#[derive(Debug, Clone)]
pub(super) struct SpentWall {
    /// The body less the wall, the floor's loops along it taken out: a sheet, void both sides.
    pub(super) body: Brep,
    /// What was taken out of the body.
    pub(super) changes: Changes,
    /// The wall.
    pub(super) wall: FaceId,
    /// The floor.
    pub(super) floor: FaceId,
    /// A point inside each loop taken out: what lies round it is the opening, not floor.
    pub(super) openings: Vec<Point3>,
}

/// Where a piece over a spent wall ends: on the floor, not on its net's side.
#[derive(Debug, Clone, Copy)]
pub(super) struct FloorFoot {
    /// The net's `v` side the foot is on, 0 or 1.
    pub(super) side: usize,
    /// A point of the floor.
    pub(super) o: Point3,
    /// The floor's normal away from the rim.
    pub(super) n: Vec3,
    /// Whether the foot lies on the floor all along, within the coincidence.
    pub(super) along: bool,
}

/// The wall the closed chain of `placed` takes whole with each piece's `v` side along it, or
/// `None` where it leaves a part of every face its feet run on (the module docs).
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn spent_wall(
    body: &Brep,
    placed: &[Placed],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(SpentWall, Vec<FloorFoot>)>, InsertError> {
    let chain: Vec<EdgeId> = placed.iter().map(|p| p.edge).collect();
    let res = cx.doc.resolution();
    // a wall no taller than the resolution is none: its two edges are one
    let tol = res.zone().mm();
    for at in floors(body, &chain, budget, cx)? {
        let Some(sides) = placed
            .iter()
            .map(|p| foot_past(p, foot_side(p, at.wall)?, at.o, at.n, tol))
            .collect::<Option<Vec<FloorFoot>>>()
        else {
            continue;
        };
        if let Some(spent) = taken_out(body, at.wall, at.floor, &at.far, cx) {
            return Ok(Some((spent, sides)));
        }
    }
    Ok(None)
}

/// `body` less a wall the closed chain `chain` runs along, its opening in its plane floor filled:
/// what the chain's sheet is cut by where it leaves a part of the wall (row `PF7665`). `None`
/// where it runs along no such wall. The sheet meets the wall only along its foot, so it reaches
/// the floor outside the opening or on its edge: the edge cuts nothing the floor does not, as the
/// wall itself cuts nothing. Where the foot runs a hair over that edge (1.5e-5 along half a hole's
/// rim) the edge's own crossings with the sheet are not to be told.
pub(super) fn floor_filled(
    body: &Brep,
    chain: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    for at in floors(body, chain, budget, cx)? {
        // a boss's foot has material under it
        if !at.opens {
            continue;
        }
        if let Some(s) = taken_out(body, at.wall, at.floor, &at.far, cx) {
            return Ok(Some(s.body));
        }
    }
    Ok(None)
}

/// A wall every edge of a chain lies on, which opens through a plane floor.
struct WallOver {
    wall: FaceId,
    floor: FaceId,
    /// The floor's loops along the wall.
    far: Vec<LoopRecord>,
    /// A point of the floor.
    o: Point3,
    /// Its normal away from the chain.
    n: Vec3,
    /// Whether the floor faces away from the chain: the wall is an opening's, not a boss's.
    opens: bool,
}

/// The [`WallOver`] of each wall of `chain`.
fn floors(
    body: &Brep,
    chain: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<WallOver>, InsertError> {
    let mut out = Vec::new();
    let Some(first) = chain.first().and_then(|&e| body.edge(e)) else {
        return Ok(out);
    };
    let EdgeShape::Curve { curve, interval } = first.shape() else {
        return Ok(out);
    };
    let tol = cx.doc.resolution().approx().mm();
    let Some(acc) = Accuracy::new(Length::from_mm(tol)) else {
        return Ok(out);
    };
    for wall in first.fins().map(|f| f.face) {
        cx.stop.check()?;
        if !chain.iter().all(|&e| {
            body.edge(e)
                .is_some_and(|x| x.fins().any(|f| f.face == wall))
        }) {
            continue;
        }
        let Some((floor, far)) = far_loops(body, wall, chain) else {
            continue;
        };
        let plane = match proved_plane(body, floor, acc, budget, cx.stop) {
            Ok(Some(p)) => p,
            Ok(None) => continue,
            Err(Halt::Exhausted(e)) => return Err(e.into()),
            Err(Halt::Stopped) => return Err(InsertError::Stopped),
        };
        // the floor's normal away from the rim, which stands over it
        let (o, n): (Point3, Vec3) = (plane.frame().origin(), plane.frame().z().into());
        let over = (curve.point(interval.mid()) - o).dot(n);
        if over.abs() <= tol {
            continue;
        }
        let n = if over > 0.0 { -n } else { n };
        let opens = crate::runout::outward_of(body, floor, &plane).is_some_and(|o| o.dot(n) > 0.0);
        out.push(WallOver {
            wall,
            floor,
            far,
            o,
            n,
            opens,
        });
    }
    Ok(out)
}

/// The wall and floor of `trace`'s closed chain where the blend's foot on the wall reaches the
/// floor's plane at the middle of every run: whether [`spent_wall`] is worth its nets, asked
/// before any is made. The whole foot is judged there.
pub(super) fn reaches_floor(
    body: &Brep,
    trace: &crate::trace::Trace,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<[FaceId; 2]>, InsertError> {
    let chain: Vec<EdgeId> = trace
        .runs()
        .iter()
        .flat_map(|r| r.pieces().iter())
        .collect();
    let zone = cx.doc.resolution().zone().mm();
    let reaches = |at: &WallOver| {
        trace.runs().iter().all(|r| {
            let blend = r.blend();
            let [lo, hi] = crate::trace::station_span(r);
            let mid = 0.5 * (lo + hi);
            let supports = blend.supports();
            let k = r.faces().iter().position(|&f| f == at.wall);
            let seeds = supports.each_ref().map(|s| s.rail().point(mid));
            let (Some(k), Ok(st)) = (k, blend.station_from(mid, seeds)) else {
                return false;
            };
            let (Some(s), Some(&uv)) = (supports.get(k), st.uv().get(k)) else {
                return false;
            };
            (s.surface().point(uv) - at.o).dot(at.n) >= -zone
        })
    };
    Ok(floors(body, &chain, budget, cx)?
        .iter()
        .find(|at| reaches(at))
        .map(|at| [at.wall, at.floor]))
}

/// The one face across `wall`'s edges other than the chain's, and its loops made of them:
/// `None` where they are of several faces, or a loop holds another edge too, or is not proved an
/// inner loop of its face: the outer wall of a tube ends at its floor's outer loop, and without
/// that the bore's alone would be left.
fn far_loops(body: &Brep, wall: FaceId, chain: &[EdgeId]) -> Option<(FaceId, Vec<LoopRecord>)> {
    let mut far: Vec<EdgeId> = Vec::new();
    let mut floor = None;
    for lp in body.face(wall)?.loops() {
        for u in lp.uses() {
            let e = u.record().edge;
            if chain.contains(&e) || far.contains(&e) {
                continue;
            }
            // the wall's own seam goes with it
            let Some(g) = body.edge(e)?.fins().map(|f| f.face).find(|&g| g != wall) else {
                continue;
            };
            if *floor.get_or_insert(g) != g {
                return None;
            }
            far.push(e);
        }
    }
    let floor = floor?;
    let mut loops = Vec::new();
    let mut left = 0_usize;
    let mut held = 0_usize;
    for lp in body.face(floor)?.loops() {
        let edges: Vec<EdgeId> = lp.uses().map(|u| u.record().edge).collect();
        let on = edges.iter().filter(|e| far.contains(e)).count();
        if on == 0 {
            left += 1;
        } else if on == edges.len() {
            let lp = LoopRecord::new(lp.uses().map(|u| u.record().clone()).collect());
            if lp.is_outer(body.face(floor)?.surface()) != Some(false) {
                return None;
            }
            held += on;
            loops.push(lp);
        } else {
            return None;
        }
    }
    (left > 0 && held == far.len()).then_some((floor, loops))
}

/// The `v` side of `p`'s net along its foot on `wall`: the one its support's rail lies on.
fn foot_side(p: &Placed, wall: FaceId) -> Option<usize> {
    let k = p.faces.iter().position(|&f| f == wall)?;
    let mid = Extent1d::new(p.over[0], p.over[1])?.mid();
    let supports = p.blend.supports();
    let support = supports.get(k)?;
    let foot = support.surface().point(support.rail().point(mid));
    let u = 0.5 * (p.u[0] + p.u[1]);
    let off = |v: f64| (p.surface.point(scx_num::vector2d::Point2::new(u, v)) - foot).length();
    Some(usize::from(off(p.v[1]) < off(p.v[0])))
}

/// The foot of `p` on the plane through `o`, where the whole side `side` of its net lies on it
/// or past it along its normal `n`, or short of it by no more than the resolution `tol`, a wall
/// that tall being none: every control point of it does, and a curve lies in its control points'
/// hull. A net off its blend reads a wall just under the resolution as just over it (by 1.1e-7 of
/// 1e-5 on `hole_rim_over_round`): such a wall is not taken, and the blend is refused (row
/// `PF7665`). To allow the net's bound instead would take a wall taller than the resolution.
/// `None` where a part of the foot is short by more, where the other rail runs under the floor too,
/// and where the net is not straight across (a round's), whose sheet is cut by the floor.
fn foot_past(p: &Placed, side: usize, o: Point3, n: Vec3, tol: f64) -> Option<FloorFoot> {
    let Surface::Procedural(s) = &p.surface else {
        return None;
    };
    let net = s.net();
    if net
        .weights()
        .is_some_and(|w| w.points().iter().any(|&w| w != 1.0))
        || net.degree(ParamAxis::V) != 1
        || net.knot_vector(ParamAxis::V).point_count() != 2
    {
        return None;
    }
    let heights = |side: usize| -> Option<Vec<f64>> {
        let row = net.iso(ParamAxis::V, *p.v.get(side)?).ok()?;
        let of = |&[x, y, z]: &[f64; 3]| (Point3::new(x, y, z) - o).dot(n);
        Some(row.points().iter().map(of).collect())
    };
    let (heights, others) = (heights(side)?, heights(1 - side)?);
    // where the other rail runs under the floor too (a rim chamfered out past the end of the face
    // beside it) no floor is left to end on there: the sheet is cut by the body's own faces
    if others.iter().any(|&h| h >= -tol) {
        return None;
    }
    heights.iter().all(|&h| h >= -tol).then(|| FloorFoot {
        side,
        o,
        n,
        along: heights.iter().all(|&h| h <= tol),
    })
}

/// The part of the way from side `side` of the chord net `net`, whose foot is `foot`, to its other
/// side, short of which no section meets the floor, the foot known to `by`: the row the face
/// ends at. 0, the foot itself, where a section meets the floor within `by` of its foot. No lower
/// than that: a deeper row may truly go back. Over each control point `F` of the foot and `H` of
/// the other rail the row at `p` is `(1 - p) F + p H`, past the floor while its height is, and a
/// row past it at every control point is past it all along. `None` where the other rail is not
/// before the floor.
pub(super) fn least_part(
    net: &NurbsSurface<3>,
    side: usize,
    foot: &FloorFoot,
    by: f64,
) -> Option<f64> {
    let d = net.domain().y_interval();
    let ends = [d.min(), d.max()];
    let row = |side: usize| net.iso(ParamAxis::V, *ends.get(side)?).ok();
    let (near, far) = (row(side)?, row(1 - side)?);
    let height = |&[x, y, z]: &[f64; 3]| (Point3::new(x, y, z) - foot.o).dot(foot.n);
    near.points()
        .iter()
        .zip(far.points())
        .map(|(f, h)| {
            let (past, before) = (height(f) - by, height(h));
            (before < 0.0).then(|| {
                if past > 0.0 {
                    past / (past - before)
                } else {
                    0.0
                }
            })
        })
        .try_fold(1.0_f64, |m, p| Some(m.min(p?)))
}

/// `body` less `wall`, with `loops` taken out of `floor`; `None` where what is left does not
/// finish or a loop has no inner point.
fn taken_out(
    body: &Brep,
    wall: FaceId,
    floor: FaceId,
    loops: &[LoopRecord],
    cx: &Cx<'_>,
) -> Option<SpentWall> {
    let openings = loops
        .iter()
        .map(|lp| inside_of(body, floor, lp, cx))
        .collect::<Option<Vec<Point3>>>()?;
    let gone: Vec<EdgeId> = loops
        .iter()
        .flat_map(|lp| lp.uses.iter().map(|u| u.edge))
        .collect();
    let open = body.without_faces(&[wall], cx.doc).ok()?;
    let mut draft = open.edit();
    draft
        .face_mut(floor)?
        .loops
        .retain(|lp| !lp.uses.iter().any(|u| gone.contains(&u.edge)));
    let mut lone: Vec<VertexId> = Vec::new();
    for &e in &gone {
        for v in open.edge(e)?.ends() {
            if !lone.contains(&v) && open.vertex(v)?.edges().all(|x| gone.contains(&x.id())) {
                lone.push(v);
            }
        }
        draft.remove_edge(e)?;
    }
    for v in lone {
        draft.remove_vertex(v)?;
    }
    let (left, _) = draft.finish(cx.doc).ok()?;
    let mut changes = Changes::default();
    changes.faces.removed.push(wall);
    changes.edges.removed.extend(
        body.edges()
            .map(scx_brep::Edge::id)
            .filter(|&e| left.edge(e).is_none()),
    );
    changes.vertices.removed.extend(
        body.vertices()
            .map(scx_brep::Vertex::id)
            .filter(|&v| left.vertex(v).is_none()),
    );
    Some(SpentWall {
        body: left,
        changes,
        wall,
        floor,
        openings,
    })
}

/// A point of `floor`'s surface inside its loop `lp`: the inner point of the face the loop
/// bounds.
fn inside_of(body: &Brep, floor: FaceId, lp: &LoopRecord, cx: &Cx<'_>) -> Option<Point3> {
    let mut vertices: Vec<(VertexId, Point3)> = Vec::new();
    let mut edges = Vec::with_capacity(lp.uses.len());
    let mut uses = Vec::with_capacity(lp.uses.len());
    for u in &lp.uses {
        let e = body.edge(u.edge)?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let UseGeom::Pcurve { curve: pcurve, .. } = &u.geom else {
            return None;
        };
        let mut ends = [0_usize; 2];
        for (slot, v) in ends.iter_mut().zip(e.ends()) {
            *slot = if let Some(i) = vertices.iter().position(|&(w, _)| w == v) {
                i
            } else {
                vertices.push((v, body.vertex(v)?.point()));
                vertices.len() - 1
            };
        }
        uses.push(RegionUse {
            edge: edges.len(),
            sense: match u.sense {
                Sense::Forward => Sense::Forward,
                Sense::Reversed => Sense::Reversed,
            },
            pcurve: Some(pcurve.clone()),
            bound: u.bound.clone(),
        });
        edges.push(RegionEdge {
            curve: Curve::clone(curve),
            over: *interval,
            ends,
            accuracy: e.accuracy().map(|r| Arc::new(*r)),
        });
    }
    let points: Vec<Point3> = vertices.into_iter().map(|(_, p)| p).collect();
    let face = RegionFace {
        surface: body.face(floor)?.surface().clone(),
        uses,
    };
    let (sheet, id) = open_face(&points, edges, face, *cx.doc).ok()?;
    sheet.face(id)?.inner_point()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::fmath::hypot;
    use scx_num::frame::Frame;
    use scx_testkit::bodies::made;

    use super::*;

    /// A tube, 10 and 4 round and 10 tall, each top rim in two arcs. Both walls end at the bottom,
    /// which faces away from either rim. The bore's rim fills the bottom to a disc; the outer
    /// rim's wall ends at the bottom's outer loop, which is no opening (t2 1276K).
    #[test]
    fn a_tubes_floor_is_filled_under_its_bore_and_not_under_its_outer_wall() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let rod = |r: f64, z: f64, h: f64| {
            let (o, up) = (Point3::new(0.0, 0.0, z), Vec3::new(0.0, 0.0, 1.0));
            let f = Frame::new(o, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let [r, h] = [r, h].map(Length::from_mm);
            made::cylinder(&f, r, h, &doc).unwrap().body
        };
        let (out, bore) = (rod(10.0, 0.0, 10.0), rod(4.0, -1.0, 12.0));
        let mut tube = boolean(&out, &bore, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        // the edges round the axis at `r` on the top
        let rim = |b: &Brep, r: f64| -> Vec<EdgeId> {
            let on = |p: Point3| (hypot(p.x, p.y) - r).abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9;
            b.edges()
                .filter(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => [0.2, 0.5, 0.7]
                        .iter()
                        .all(|s| on(curve.point(interval.min() + s * interval.length()))),
                    EdgeShape::Collapsed => false,
                })
                .map(scx_brep::Edge::id)
                .collect()
        };
        for r in [10.0, 4.0] {
            let whole = rim(&tube, r);
            assert_eq!(whole.len(), 1);
            let mut draft = tube.edit();
            draft.split_edge(whole[0], 2.0).unwrap();
            tube = draft.finish(&doc).unwrap().0;
            assert_eq!(rim(&tube, r).len(), 2);
        }
        let fill = |r: f64| {
            let chain = rim(&tube, r);
            floor_filled(&tube, &chain, &mut Budget::unlimited(), &cx).unwrap()
        };
        assert!(fill(10.0).is_none());
        let filled = fill(4.0).unwrap();
        let bottom = filled
            .faces()
            .find(|f| f.inner_point().is_some_and(|p| p.z.abs() < 1e-9))
            .unwrap();
        assert_eq!(filled.faces().count(), 3);
        assert_eq!(bottom.loops().count(), 1);
        let round = bottom.loops().next().unwrap().uses().next().unwrap();
        let e = filled.edge(round.record().edge).unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            unreachable!("a circle")
        };
        let p = curve.point(interval.mid());
        assert!((hypot(p.x, p.y) - 10.0).abs() < 1e-9, "{p:?}");
    }
}
