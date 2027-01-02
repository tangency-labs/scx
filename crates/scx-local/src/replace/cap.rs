// Written for solidcorex. Apache-2.0.
//! The cap of a vertex whose faces' new surfaces do not meet in one point (row `PT16c`, the
//! pin's `offset_executive::step_gaps::cap_vertex_gaps`, `cap_gap_polygon` and
//! `p1::make_cap_face`).
//!
//! A plane and a cylinder tangent along an edge that ends where a cone stands on a ledge:
//! offset, the plane meets the ledge at the ledge's height, the cylinder meets the cone
//! above it, and no point lies on all four new surfaces. The pin closes each face's loop at
//! the vertex with a straight segment between its two edges' new ends, the longer of the
//! tangent edge's two runs going on past the shorter, and fills the polygon the segments
//! bound with a plane face. Here:
//!
//! 1. Each edge at the vertex whose two faces cross along it ends at the old point's foot
//!    on its new curve (the pin keeps an offset edge's old end parameter: a circle's angle).
//! 2. An edge its faces touch along (a tangent meet) or a seam has no end of its own: it
//!    ends at the end of a crossing edge beside it, in one of its faces' loops, that lies on
//!    its curve, the one nearest its far end (the shorter run).
//! 3. Each face whose two edges at the vertex now end apart gets a straight side between
//!    those ends that lies on its new surface: three probes at its quarters, then a bound on
//!    its distance from the surface over its whole length (the pin's `chord_on_surface`,
//!    [`side_on`]). Where the straight side is not on the face, the side is a bridge: the
//!    face's section by another face at the vertex whose new surface holds both ends, a
//!    plane first, then a curved face, the one piece of it through both ends (the pin's
//!    `close_loop_gap` and `plane_section_bridge`, #21215; [`Work::bridge`]). The sides, run
//!    backwards, must chain into one closed polygon of three or more distinct corners, on
//!    one plane within the tolerance (a bridge's NURBS form's control points too), twice
//!    its area more than the tolerance times its perimeter, a curved side's part of the area
//!    and its rounding read by [`Curve::area_part`] (the pin's `cap_gap_polygon` and
//!    `curved_area_vector`).
//! 4. The cap plane is the polygon's Newell plane through its first corner, as built. Every
//!    side is proved on it, and a bridge on its face too, by the certified gap over the
//!    side's whole length ([`curve_surface_gap`]; on the plane in closed form); a side not
//!    proved within the tolerance leaves no cap.
//! 5. The vertex becomes the polygon's corners (it keeps the first), each side a new edge
//!    between its face and the cap (a bridge's piece of the section, else a line), a plane
//!    face on the cap plane. The sides are recorded Certified (`CurveOnSurfaces`) at the
//!    largest of those proved gaps: a corner is a side's end, so it is on the plane within
//!    that bound too.
//!
//! **A step beside a tangent edge** (row `PF9478`). A round over a log ends on a small flat
//! that goes straight on from the log where the wall's foot was; both are offset inward, and
//! the wall with them, so the wall's foot passes the line the flat and the log still touch
//! along. That tangent edge then has no neighbour's end on it (step 2), and past the line the
//! log and the flat stand apart by a step. The tangent edge ends at the old point's foot on
//! it, as a crossing edge does. The three corners there are then give the cap plane, and a face
//! whose straight side is not on it takes its own section by that plane, the one piece through
//! both ends. Only where there are exactly three corners; every side is proved as above. Height
//! (the other two corners' distance) and width (to the tangent edge's own) are each over the
//! tolerance, so the face is one however small its area against its perimeter (4): that test is
//! for a polygon whose corners say nothing of its width.
//!
//! Where the step's height is within the tolerance (its two corners are one), or one corner is
//! within it of all four faces (a height of up to twice it), there is no face: the
//! vertex splits in two, and a new edge between the tangent edge's faces runs straight from the
//! corner to the tangent edge's end, the whole edge proved within the tolerance of each of the two.
//! The two may themselves stand more than one tolerance apart there, up to twice it. The corner is
//! within the tolerance of every face at the vertex. The step is recorded as
//! a feature removed. Both are decided here, from the corners, before anything is built. A step
//! is left out only between closed forms: where a net ends at the vertex the corner stays refused,
//! since two nets that part along a crease beside it can be past what the full check decides
//! (a rim chamfer in pieces, offset by 0.1).
//! Where the tangent edge runs into two faces that are tangent to each other (a wall and the round
//! of its upright into two pieces of the chamfer round the foot, row `PF12044`), it crosses both at
//! one point, and ends on the one that has the point on its own side of the edge between them.
//!
//! A corner closed in any of these ways is still refused where a plane face at it comes out with a
//! loop that crosses itself, as a curved one's is everywhere: a round over a log grown past an end
//! that stays leaves its flat so, and what closes there is another shape than this one's.
//!
//! Anything else leaves the gap refused as before, and so does a vertex of three edges whose
//! faces all cross, or of four whose faces are all planes: pairwise crossings give no reason for a bevel there.

use std::collections::BTreeMap;

use scx_brep::op::{Removal, Removed};
use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, Fin, LoopRecord, Origin,
    UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::Contact;
use scx_surface::{Aim, GapError, Plane, Short, Surface, curve_surface_gap};

use super::split::{Held, Narrow, Split};
use super::{NewCurve, Work, absent};
use crate::error::{LocalDefect, LocalError};

/// The cap of one vertex, planned.
pub(super) struct Cap {
    /// The vertex; it keeps corner 0.
    pub(super) v: VertexId,
    /// The corners, in the cap's loop order.
    pub(super) corners: Vec<Point3>,
    /// The corner each edge at the vertex now ends at.
    pub(super) ends: BTreeMap<EdgeId, usize>,
    /// Side `k` runs from corner `k` to the next.
    pub(super) sides: Vec<Side>,
    /// The cap plane, its normal the side of the cap's loop.
    pub(super) plane: Plane,
    /// The largest proved gap of a side from its face or from the cap plane. An accuracy
    /// (finite, at least 0) by construction: a distance that is not one leaves no cap
    /// (PF1570), never a zero (exact) record.
    pub(super) dev: Accuracy,
    /// Whether it is a step beside a tangent edge (module docs). Its corners are close, and its
    /// plane turned by their rounding: a side may stand off it, or off its face, within its record.
    pub(super) step: bool,
}

impl Cap {
    /// The faces its sides lie on.
    pub(super) fn beside(&self) -> impl Iterator<Item = FaceId> + '_ {
        self.sides.iter().map(|s| s.face)
    }
}

/// A side of a cap: the face across it, the use of that face's loop after which its own
/// use goes, and its curve where it is a bridge, run from its corner to the next over the
/// interval (`None`: the straight segment).
pub(super) struct Side {
    face: FaceId,
    after: (EdgeId, Sense),
    curve: Option<(Curve, Extent1d)>,
}

/// A face's loop passing through the vertex: the use that ends there and the one that
/// starts there next.
struct Passage {
    face: FaceId,
    into: (EdgeId, Sense),
    out: (EdgeId, Sense),
}

/// How far along a side its probes are read on its face (the pin's `chord_on_surface`: its
/// quarters).
const SAMPLES: [f64; 3] = [0.25, 0.5, 0.75];

/// The share of the tolerance at which a side's bound straddling it decides nothing finer
/// (the pin's `step_gaps::CHORD_BOUND_FLOOR`, the floor its `chord_on_surface` asks
/// `curve_surface_gap_bound_within` for: a hundredth of the tolerance).
const CHORD_BOUND_FLOOR: f64 = 1.0e-2;

impl Work<'_, '_> {
    /// Whether vertex `v` lies on one of a shell's open faces: one of its edges borders one
    /// (the pin's `step_gaps::on_a_face_of`, #17495). A gap there is a step between the open
    /// face's rim and the offset faces, which the step walls close: the pin makes no cap
    /// there (a cap left the fully chamfered box shelled inward, open at a corner face, not
    /// manifold), and neither does [`Work::cap`].
    fn on_open_face(&self, v: VertexId) -> bool {
        !self.open.is_empty()
            && self.body.vertex(v).is_some_and(|x| {
                x.edges()
                    .any(|e| e.fins().any(|f| self.open.contains(&f.face)))
            })
    }

    /// Whether the faces at `edges` all go to planes, or to nets that lie by one within the tolerance.
    fn all_planes(&mut self, edges: &[EdgeId]) -> Result<bool, LocalError> {
        for &e in edges {
            for f in self.fins(e)? {
                if self.flat_side(f)?.is_none_or(|(_, off)| off > self.tol) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The cap of vertex `v` (module docs) with every edge's new curve in `curves`, or
    /// `None` where the gap is not one this closes. Taken only where the work takes Sampled
    /// results ([`Work::sampled`]); the cap is kept there and its corner 0 returned.
    pub(super) fn cap(
        &mut self,
        v: VertexId,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<Option<Closed>, LocalError> {
        if self.sampled.is_none() || self.on_open_face(v) {
            return Ok(None);
        }
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        // Each edge's new curve near the vertex, whether it runs (a tangent meet or a seam),
        // and its far end's old point.
        let mut runs: BTreeMap<EdgeId, (Curve, bool, Point3)> = BTreeMap::new();
        for e in vx.edges() {
            let id = e.id();
            let [a, b] = e.geometry().ends;
            if a == b {
                return Ok(None);
            }
            let far = body
                .vertex(if a == v { b } else { a })
                .ok_or_else(|| absent(id.into()))?
                .point();
            let (curve, running) = match curves.get(&id) {
                Some(NewCurve::Seam(c)) => (c.clone(), true),
                Some(c @ (NewCurve::Pieces(..) | NewCurve::Kept(_))) => {
                    // The nearest piece, refused where it is a loose branch (row PF2487).
                    let Some(ps) = c.picks() else {
                        return Ok(None);
                    };
                    let mut failed = None;
                    let picked = ps.pick(id, |ps| {
                        let mut best: Option<(f64, &Curve)> = None;
                        for pc in ps {
                            match self
                                .feet
                                .invert(&pc.curve, old, None, self.budget, self.stop)
                            {
                                Ok(i) => {
                                    let d = i.foot().distance;
                                    if best.is_none_or(|b| d < b.0) {
                                        best = Some((d, &pc.curve));
                                    }
                                }
                                Err(e) => {
                                    failed = Some(e);
                                    return None;
                                }
                            }
                        }
                        best.map(|(_, c)| c.clone())
                    })?;
                    if let Some(e) = failed {
                        return Err(e.into());
                    }
                    let Some(pc) = picked else {
                        return Ok(None);
                    };
                    (pc.curve.clone(), pc.contact == Contact::Tangent)
                }
                _ => return Ok(None),
            };
            runs.insert(id, (curve, running, far));
        }
        // Three faces that cross pairwise along their edges need not share a point (the walls of
        // a three-sided prism do not), but nothing here says the gap is a corner to bevel either:
        // a surface may just end short of the others (row `PF6187`: a drafted lens's two walls,
        // cut off flat below their crossing). No cap; with no other junction the gap is refused.
        // Nor where four planes cross pairwise and no split was told of them, as where a fold of a bar's roof ends on
        // a fold of its wall. Moved, such a corner parts along an edge of two opposite faces, and nothing read here
        // tells which two (#4587). A bevel is neither of those bodies.
        if runs.values().all(|(_, running, _)| !running) {
            let edges: Vec<EdgeId> = runs.keys().copied().collect();
            if edges.len() == 3 || edges.len() == 4 && self.all_planes(&edges)? {
                return Ok(None);
            }
        }
        // The passages of the faces' loops through the vertex.
        let mut passages: Vec<Passage> = Vec::new();
        let mut faces: Vec<FaceId> = Vec::new();
        for e in vx.edges() {
            faces.extend(self.fins(e.id())?);
        }
        faces.sort_unstable();
        faces.dedup();
        for &f in &faces {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            for lp in &face.record().loops {
                let n = lp.uses.len();
                for (i, u) in lp.uses.iter().enumerate() {
                    let g = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
                    if g.geometry().end(u.sense) != v {
                        continue;
                    }
                    let Some(next) = lp.uses.get((i + 1) % n) else {
                        return Ok(None);
                    };
                    passages.push(Passage {
                        face: f,
                        into: (u.edge, u.sense),
                        out: (next.edge, next.sense),
                    });
                }
            }
        }
        // 1. The crossing edges' ends.
        let mut ends: BTreeMap<EdgeId, Point3> = BTreeMap::new();
        for (&e, (c, running, _)) in &runs {
            if !running {
                let foot = self.feet.invert(c, old, None, self.budget, self.stop)?;
                ends.insert(e, foot.foot().point);
            }
        }
        // 2. The running edges' ends: a crossing neighbour's end on the curve, nearest the
        // far end.
        let mut stepped: Vec<EdgeId> = Vec::new();
        let crossing = ends.clone();
        for (&e, (c, running, far)) in &runs {
            if !running {
                continue;
            }
            let mut best: Option<(f64, Point3)> = None;
            for p in &passages {
                let other = if p.into.0 == e {
                    p.out.0
                } else if p.out.0 == e {
                    p.into.0
                } else {
                    continue;
                };
                let Some(&q) = crossing.get(&other) else {
                    continue;
                };
                let on = self
                    .feet
                    .invert(c, q, None, self.budget, self.stop)?
                    .foot()
                    .distance;
                let d = q.distance(*far);
                if on <= self.tol && best.is_none_or(|b| d < b.0) {
                    best = Some((d, q));
                }
            }
            let q = match best {
                Some((_, q)) => q,
                None if matches!(curves.get(&e), Some(NewCurve::Seam(_))) => return Ok(None),
                None => {
                    stepped.push(e);
                    let foot = self.feet.invert(c, old, None, self.budget, self.stop)?;
                    foot.foot().point
                }
            };
            ends.insert(e, q);
        }
        // The plane of a step's three corners (module docs).
        let step = if let [touch, more @ ..] = stepped.as_slice() {
            if !more.is_empty() {
                return Ok(None);
            }
            // a face beside it that the tangent edge runs into ends it there, with no step
            let (Some((c, _, _)), Some(&foot)) = (runs.get(touch), ends.get(touch)) else {
                return Ok(None);
            };
            let clear =
                self.crossed_beside(v, *touch, (&c.clone(), foot), foot, (curves, corners))?;
            if !matches!(clear, Crossed::Neither) {
                return Ok(None);
            }
            if let Some(split) = self.narrow_step(v, *touch, &ends)? {
                return Ok(Some(Closed::Edge(Box::new(split))));
            }
            let mut at: Vec<Point3> = Vec::new();
            for &q in ends.values() {
                if at.iter().all(|p| p.distance(q) > self.tol) {
                    at.push(q);
                }
            }
            let &[p, q, r] = at.as_slice() else {
                return Ok(None);
            };
            let Some(frame) = Frame::new(p, (q - p).cross(r - p), q - p) else {
                return Ok(None);
            };
            Some(Surface::from(Plane::new(frame)))
        } else {
            None
        };
        // 3. The faces' sides, run backwards into the cap's.
        let mut dev = 0.0_f64;
        let mut open: Vec<(Point3, Point3, Side)> = Vec::new();
        for p in &passages {
            let (Some(&from), Some(&to)) = (ends.get(&p.into.0), ends.get(&p.out.0)) else {
                return Ok(None);
            };
            if from.distance(to) <= self.tol {
                continue;
            }
            let s = self.surface_of(p.face)?.clone();
            let curve = if let Some(d) = side_on(&s, from, to, self.tol, self.budget, self.stop)? {
                dev = dev.max(d);
                None
            } else {
                // The cap's side runs from `to` to `from`: the bridge run back.
                let bridge = match &step {
                    Some(plane) => match self.held_on(p.into.0, [&s, plane], [from, to]) {
                        Ok(Held::One(c, i, _)) => Bridge::One(c, i),
                        Ok(Held::None | Held::Two) | Err(LocalError::Unsupported(_)) => {
                            Bridge::NotEstablished
                        }
                        Err(x) => return Err(x),
                    },
                    None => self.bridge(p.face, p.into.0, &faces, [from, to])?,
                };
                match bridge {
                    Bridge::One(c, i) => {
                        Extent1d::new(-i.max(), -i.min()).map(|j| (c.reversed(), j))
                    }
                    Bridge::NotEstablished => return Ok(None),
                }
            };
            open.push((
                to,
                from,
                Side {
                    face: p.face,
                    after: p.into,
                    curve,
                },
            ));
        }
        if open.len() < 3 {
            return Ok(None);
        }
        // One closed chain of every side, each end meeting exactly one other.
        let mut chain = vec![open.swap_remove(0)];
        while !open.is_empty() {
            let end = chain.last().map_or(old, |s| s.1);
            let mut hits = open
                .iter()
                .enumerate()
                .filter(|(_, s)| s.0.distance(end) <= self.tol)
                .map(|(i, _)| i);
            let (Some(i), None) = (hits.next(), hits.next()) else {
                return Ok(None);
            };
            chain.push(open.swap_remove(i));
        }
        let (Some(first), Some(last)) = (chain.first(), chain.last()) else {
            return Ok(None);
        };
        if last.1.distance(first.0) > self.tol {
            return Ok(None);
        }
        let corners: Vec<Point3> = chain.iter().map(|s| s.0).collect();
        for (i, a) in corners.iter().enumerate() {
            if corners
                .iter()
                .skip(i + 1)
                .any(|b| a.distance(*b) <= self.tol)
            {
                return Ok(None);
            }
        }
        // 4. The plane: Newell's normal and the area test; every side proved on it, a
        // bridge on its face too.
        let curves: Vec<Option<(Curve, Extent1d)>> =
            chain.iter().map(|s| s.2.curve.clone()).collect();
        // a step's height and width are each over the tolerance (its corners are apart)
        let narrow = if step.is_some() { 0.0 } else { self.tol };
        let Some(plane) = cap_plane(&corners, &curves, narrow) else {
            return Ok(None);
        };
        let Some(flat) = on_plane(&plane, &corners, &curves, self.tol, self.budget, self.stop)?
        else {
            return Ok(None);
        };
        dev = dev.max(flat);
        for side in chain.iter().map(|s| &s.2) {
            if let Some((c, i)) = &side.curve {
                let s = self.surface_of(side.face)?.clone();
                let Some(g) = gap_within(c, *i, &s, self.tol, self.budget, self.stop)? else {
                    return Ok(None);
                };
                dev = dev.max(g);
            }
        }
        // A distance that is no accuracy (an infinite one past the checks) closes no gap
        // here, never recorded exact (PF1570).
        let Some(dev) = Accuracy::new(Length::from_mm(dev)) else {
            return Ok(None);
        };
        let origin = first.0;
        let mut at: BTreeMap<EdgeId, usize> = BTreeMap::new();
        for (&e, &p) in &ends {
            let Some(k) = corners.iter().position(|c| c.distance(p) <= self.tol) else {
                return Ok(None);
            };
            at.insert(e, k);
        }
        let sides = chain.into_iter().map(|s| s.2).collect();
        if let Some(sampled) = self.sampled.as_mut() {
            sampled.caps.push(Cap {
                v,
                corners,
                ends: at,
                sides,
                plane,
                dev,
                step: step.is_some(),
            });
            for (&e, &p) in &ends {
                sampled.ends.insert((e, v), p);
            }
        }
        Ok(Some(Closed::Face(origin)))
    }

    /// The step at `v` beside the tangent edge `touch`, the edges ending at `ends`, where its height
    /// is within the tolerance: every other edge ends at one corner, and the straight side from it
    /// to `touch`'s end lies within the tolerance of both faces of `touch`. `None` for a higher
    /// step, or a side not proved so.
    fn narrow_step(
        &mut self,
        v: VertexId,
        touch: EdgeId,
        ends: &BTreeMap<EdgeId, Point3>,
    ) -> Result<Option<Split>, LocalError> {
        let others: Vec<Point3> = (ends.iter())
            .filter(|(e, _)| **e != touch)
            .map(|(_, &p)| p)
            .collect();
        let (Some(&b), Some(&a)) = (ends.get(&touch), others.first()) else {
            return Ok(None);
        };
        if others.iter().any(|p| p.distance(a) > self.tol) {
            return Ok(None);
        }
        self.side_to_touch(v, touch, [a, b])
    }

    /// The split of `v`, placed at `a`, by a straight edge between the faces of its tangent edge
    /// `touch`, which ends at `b`: the step between them there is left out (module docs). `None`
    /// where the side is not proved within the tolerance of both.
    fn side_to_touch(
        &mut self,
        v: VertexId,
        touch: EdgeId,
        [a, b]: [Point3; 2],
    ) -> Result<Option<Split>, LocalError> {
        if a.distance(b) <= self.tol {
            return Ok(None);
        }
        let faces = self.fins(touch)?;
        let (mut dev, mut height) = (0.0_f64, 0.0_f64);
        for f in faces {
            let s = self.surface_of(f)?.clone();
            let Some(d) = side_on(&s, a, b, self.tol, self.budget, self.stop)? else {
                return Ok(None);
            };
            dev = dev.max(d);
            height += d;
        }
        let Some(dev) = Accuracy::new(Length::from_mm(dev)) else {
            return Ok(None);
        };
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let edges: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
        // a net that ends there stays refused (module docs)
        for &e in &edges {
            for f in self.fins(e)? {
                if !self.surface_of(f)?.is_analytic() {
                    return Ok(None);
                }
            }
        }
        let Some(mut split) = self.planned_on(v, [a, b], faces, vec![touch], &edges)? else {
            return Ok(None);
        };
        // the step lies between the two faces, each within its own distance of the side
        let area = (Ivl::from(height) * Ivl::from(a.distance(b))).hi;
        split.beside = true;
        split.step = Some(Narrow {
            dev,
            left: Removed {
                how: Removal::Collapsed,
                area,
                bound: (Ivl::from(area) * Ivl::from(height)).hi,
                owed: None,
            },
        });
        Ok(Some(split))
    }

    /// Where the tangent edge `touch`'s new curve `c` crosses a face beside `v` on the way from
    /// `foot`, its foot nearest `v`'s old place, to its far end, more than the tolerance from `a`.
    /// Two that are tangent along the edge between them it crosses at one point: the face crossed is
    /// the one on whose own side of that edge the point lies (row `PF12044`).
    fn crossed_beside(
        &mut self,
        v: VertexId,
        touch: EdgeId,
        (c, foot): (&Curve, Point3),
        a: Point3,
        (curves, corners): (&BTreeMap<EdgeId, NewCurve>, &[Point3; 8]),
    ) -> Result<Crossed, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let edges: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
        let Some(far) = self.far_end(touch, vx.point())? else {
            return Ok(Crossed::Unread);
        };
        let pair = self.fins(touch)?;
        let mut crossed = Crossed::Neither;
        for &e in edges.iter().filter(|&&e| e != touch) {
            let fins = self.fins(e)?;
            let (Some(&beside), Some(&on)) = (
                fins.iter().find(|f| pair.contains(f)),
                fins.iter().find(|f| !pair.contains(f)),
            ) else {
                continue;
            };
            let Some(&other) = pair.iter().find(|&&f| f != beside) else {
                continue;
            };
            let s = self.surface_of(on)?.clone();
            let Some(b) = self.hit_toward(c, &s, foot, Some(far), corners)? else {
                continue;
            };
            let way = far - foot;
            let along = (b - foot).dot(way);
            if along > 0.0 && along < way.dot(way) && a.distance(b) > self.tol {
                let here = (b, [on, other], e);
                crossed = match crossed {
                    Crossed::Neither => Crossed::Beside(here.0, here.1, here.2),
                    Crossed::Beside(p, ridge, last) => {
                        let two = [(p, ridge, last), here];
                        self.crossed_on_own_side(v, two, curves)?
                    }
                    Crossed::Unread => return Ok(crossed),
                };
            }
        }
        Ok(crossed)
    }

    /// Of two crossings at one point, each with its face first and the edge at `v` by which that face
    /// borders the tangent edge's, the one on its face's own side of the edge between the two faces,
    /// which are tangent along it; [`Crossed::Unread`] where they are not at one point or that is not
    /// proved of the one and disproved of the other ([`Work::past_tangent`]).
    fn crossed_on_own_side(
        &mut self,
        v: VertexId,
        two: [(Point3, [FaceId; 2], EdgeId); 2],
        curves: &BTreeMap<EdgeId, NewCurve>,
    ) -> Result<Crossed, LocalError> {
        let [(p, [f, _], _), (q, [g, _], _)] = two;
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut between = (vx.edges().map(scx_brep::Edge::id)).filter(|&e| {
            self.fins(e)
                .is_ok_and(|fins| fins == [f, g] || fins == [g, f])
        });
        let (Some(edge), None) = (between.next(), between.next()) else {
            return Ok(Crossed::Unread);
        };
        if p.distance(q) > self.tol {
            return Ok(Crossed::Unread);
        }
        let mut own = [false; 2];
        for (own, (at, [on, _], e)) in own.iter_mut().zip(two) {
            match self.past_tangent(v, on, [edge, e], at, curves)? {
                Some(past) => *own = !past,
                None => return Ok(Crossed::Unread),
            }
        }
        let [first, second] = two;
        Ok(match own {
            [true, false] => Crossed::Beside(first.0, first.1, first.2),
            [false, true] => Crossed::Beside(second.0, second.1, second.2),
            _ => Crossed::Unread,
        })
    }

    /// The split of a vertex of four edges placed at `a`, on every face there within the tolerance,
    /// where one of them runs along a tangent meet that passes `a` by more than it: a thin wall's
    /// step beside a tangent edge (module docs), its faces nowhere told apart at `a`. The meet ends
    /// on the face beside it that it crosses on the way to its far end, and a new edge runs there on
    /// that face from `a`; where it crosses neither, a side runs from `a` to its foot.
    pub(super) fn touch_split(
        &mut self,
        v: VertexId,
        a: Point3,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<Option<Split>, LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let edges: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
        if edges.len() != 4 {
            return Ok(None);
        }
        let mut found: Option<(EdgeId, Curve, Point3)> = None;
        for &e in &edges {
            let Some(c @ (NewCurve::Pieces(..) | NewCurve::Kept(_))) = curves.get(&e) else {
                continue;
            };
            let Some(ps) = c.picks() else { continue };
            let touching = ps
                .certified()
                .iter()
                .filter(|p| p.contact == Contact::Tangent);
            let mut best: Option<(f64, &Curve, Point3)> = None;
            for piece in touching {
                let foot = self
                    .feet
                    .invert(&piece.curve, a, None, self.budget, self.stop)?;
                let foot = foot.foot();
                if best.is_none_or(|b| foot.distance < b.0) {
                    best = Some((foot.distance, &piece.curve, foot.point));
                }
            }
            let Some((off, c, foot)) = best else { continue };
            if off > self.tol && found.replace((e, c.clone(), foot)).is_some() {
                return Ok(None);
            }
        }
        let Some((touch, c, foot)) = found else {
            return Ok(None);
        };
        let crossed = match self.crossed_beside(v, touch, (&c, foot), a, (curves, corners))? {
            Crossed::Beside(b, ridge, e) => Some((b, ridge, e)),
            Crossed::Neither => None,
            Crossed::Unread => return Ok(None),
        };
        let Some((b, ridge, e)) = crossed else {
            return self.side_to_touch(v, touch, [a, foot]);
        };
        let Some(mut split) = self.planned_on(v, [a, b], ridge, vec![touch, e], &edges)? else {
            return Ok(None);
        };
        let Some(section) = self.ridge_curve(e, ridge, [a, b])? else {
            return Ok(None);
        };
        split.runs_on(section);
        split.beside = true;
        Ok(Some(split))
    }
}

/// What [`Work::crossed_beside`] found.
enum Crossed {
    /// The point, the crossed face with the tangent edge's face it does not border, and the edge
    /// it does border the other by.
    Beside(Point3, [FaceId; 2], EdgeId),
    /// The tangent edge runs clear of both.
    Neither,
    Unread,
}

/// How [`Work::cap`] closes a vertex.
pub(super) enum Closed {
    /// By a face, kept in the work; the vertex goes to its first corner.
    Face(Point3),
    /// By an edge, the step beside it under the tolerance.
    Edge(Box<Split>),
}

/// What [`Work::bridge`] found.
enum Bridge {
    /// The section's one piece through both ends, run from the first to the second.
    One(Curve, Extent1d),
    /// No face at the vertex gives one piece: the gap is not closed there (the pin's
    /// `LoopGapUncertified`, here the caller's `GapDoesNotClose`).
    NotEstablished,
}

impl Work<'_, '_> {
    /// The bridge of face `f` between `ends` where its straight side is not on it (the pin's
    /// `plane_section_bridge`, #21215): its section by another face among `at` (the faces at
    /// the vertex) whose new surface holds both ends within the tolerance, the one piece of
    /// it through both ([`Work::held_between`]), the planes tried first, then the curved
    /// faces. A plane whose section holds two pieces through both ends leaves the bridge
    /// ambiguous, as a curved face's does: not established. A section that is not
    /// certified is not established either (the pin refuses `LoopGapUncertified` for it).
    /// The pin's further refusal at a vertex pinching an input face's outline has no twin
    /// here: no gap at such a vertex reaches the cap (its split, `pinches_an_outline`).
    ///
    /// # Errors
    ///
    /// [`LocalError::Stopped`] when stopped; the feet's and the sections' defects.
    fn bridge(
        &mut self,
        f: FaceId,
        e: EdgeId,
        at: &[FaceId],
        ends: [Point3; 2],
    ) -> Result<Bridge, LocalError> {
        for planes in [true, false] {
            for &g in at {
                if g == f {
                    continue;
                }
                let s = self.surface_of(g)?.clone();
                if matches!(s, Surface::Plane(_)) != planes {
                    continue;
                }
                let mut holds = true;
                for p in ends {
                    let d = self.foot(&s, p)?.1;
                    // NaN is past the tolerance too.
                    if d.is_nan() || d > self.tol {
                        holds = false;
                    }
                }
                if !holds {
                    continue;
                }
                match self.held_between(e, [f, g], ends) {
                    Ok(Held::One(c, i, _)) => return Ok(Bridge::One(c, i)),
                    Ok(Held::Two) | Err(LocalError::Unsupported(_)) => {
                        return Ok(Bridge::NotEstablished);
                    }
                    Ok(Held::None) => {}
                    Err(x) => return Err(x),
                }
            }
        }
        Ok(Bridge::NotEstablished)
    }
}

/// The pin's `chord_on_surface` (`step_gaps`): whether the straight side from `from` to `to`
/// lies on surface `s` within `tol` over its whole length, and its proved distance from it.
/// Its three probes (its quarters) are dropped onto the surface first: one farther than
/// `tol` rules the side out. They cannot rule it in, since a surface can meet the side at its
/// ends and at every probe and leave it between them; the side is on the surface only where
/// the certified gap ([`curve_surface_gap`]) over the whole side is within `tol` (the pin's
/// `curve_surface_gap_bound_within`; on a plane, or along a cylinder's or cone's ruling, it
/// is decided in closed form). `None` where a probe is off, or the bound is not proved within
/// `tol` (refuted, straddling it within [`CHORD_BOUND_FLOOR`] of it, or a surface the gap has
/// no arm for): the pin then takes the side as no straight bridge.
///
/// # Errors
///
/// [`LocalError::Stopped`] when stopped; a [`LocalDefect`] for a probe's failed solve or the
/// budget running out.
fn side_on(
    s: &Surface,
    from: Point3,
    to: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, LocalError> {
    for t in SAMPLES {
        let d = s
            .invert(from.lerp(to, t), None, None, budget, stop)?
            .foot()
            .distance;
        // NaN is past `tol` too: never taken as on the face.
        if d.is_nan() || d > tol {
            return Ok(None);
        }
    }
    let Some((line, whole)) = straight(from, to) else {
        return Ok(None);
    };
    gap_within(&line, whole, s, tol, budget, stop)
}

/// The straight side from `from` to `to` over `[0, 1]`; `None` where the two are one point
/// or not finite.
fn straight(from: Point3, to: Point3) -> Option<(Curve, Extent1d)> {
    let line = Line::new(from, to - from).ok()?;
    Some((Curve::Line(line), Extent1d::new(0.0, 1.0)?))
}

/// The proved largest distance of `curve` over `interval` from surface `s` where it is within
/// `tol` ([`curve_surface_gap`], decided to [`CHORD_BOUND_FLOOR`] of `tol`; on a plane, or
/// along a cylinder's or cone's ruling, in closed form); `None` where it is not proved within
/// `tol` (refuted, straddling it, or a surface the gap has no arm for).
///
/// # Errors
///
/// [`LocalError::Stopped`] when stopped; the budget running out as a curve defect.
fn gap_within(
    curve: &Curve,
    interval: Extent1d,
    s: &Surface,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, LocalError> {
    let aim = Aim::Decide {
        allowance: tol,
        width: CHORD_BOUND_FLOOR * tol,
    };
    match curve_surface_gap(curve, &interval, s, aim, budget, stop) {
        Ok(gap) => Ok((gap.exceeds(tol) == Some(false)).then_some(gap.upper())),
        Err(GapError::Undecided {
            why: Short::Exhausted(x),
            ..
        }) => Err(scx_curve::CurveError::Exhausted(x).into()),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(LocalError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The plane of a polygon through `corners` in order, side `k` from corner `k` to the next
/// straight or along `curves[k]` (the pin's `cap_gap_polygon`): through the first corner, on
/// Newell's normal made unit, its x axis toward the second corner. A curved side gives its
/// own part of the normal ([`Curve::area_part`]), and the area test takes the parts' rounding
/// off: the corners alone can be collinear while a curved side bounds an area (an arc and
/// its chord). A polygon of straight sides keeps the corners' sum. `None` where twice its
/// area (less its rounding) is no more than `tol` times its perimeter, a curved side's part
/// is not bounded, or the frame cannot be made. The sides' fit to it is the caller's proof.
fn cap_plane(corners: &[Point3], curves: &[Option<(Curve, Extent1d)>], tol: f64) -> Option<Plane> {
    let (&origin, &second) = (corners.first()?, corners.get(1)?);
    let has_curved = curves.iter().any(Option::is_some);
    let (normal, perimeter, rounding) = if has_curved {
        let mut normal = Vec3::new(0.0, 0.0, 0.0);
        let (mut perimeter, mut rounding, mut size) = (0.0, 0.0, 0.0);
        for (k, (&p, &q)) in corners
            .iter()
            .zip(corners.iter().cycle().skip(1))
            .enumerate()
        {
            if let Some(Some((c, i))) = curves.get(k) {
                let part = c.area_part(origin, *i)?;
                normal += part.twice_area;
                perimeter += part.length;
                rounding += part.rounding;
                size += part.twice_area.length();
            } else {
                normal += (p - origin).cross(q - origin);
                perimeter += p.distance(q);
                size += (p - origin).length() * (q - origin).length();
            }
        }
        // the straight parts' rounding (a cross product of two differences each) and the
        // sum's, counted on every part's size: parts can cancel, and the sum be far smaller than
        // what it was taken from
        let rounding = (rounding
            + gamma(corners.len().saturating_add(8)) * (size + normal.length() + rounding))
            * (1.0 + gamma(2));
        (normal, perimeter, rounding)
    } else {
        let (normal, perimeter) = newell(corners);
        (normal, perimeter, 0.0)
    };
    let twice_area = normal.length();
    if twice_area - rounding <= tol * perimeter || !twice_area.is_finite() || !rounding.is_finite()
    {
        return None;
    }
    Frame::new(origin, normal, second - origin).map(Plane::new)
}

/// The largest proved gap from `plane` of the polygon's sides through `corners`, side `k`
/// straight from corner `k` to the next or along `curves[k]` ([`gap_within`], on a plane in
/// closed form); `None` where a side is not proved within `tol` of it.
///
/// # Errors
///
/// As [`gap_within`].
fn on_plane(
    plane: &Plane,
    corners: &[Point3],
    curves: &[Option<(Curve, Extent1d)>],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, LocalError> {
    let s = Surface::Plane(*plane);
    let mut most = 0.0_f64;
    let pairs = corners.iter().zip(corners.iter().cycle().skip(1));
    for (k, (&p, &q)) in pairs.enumerate() {
        let side = match curves.get(k) {
            Some(Some((c, i))) => Some((c.clone(), *i)),
            _ => straight(p, q),
        };
        let Some((c, i)) = side else {
            return Ok(None);
        };
        let Some(g) = gap_within(&c, i, &s, tol, budget, stop)? else {
            return Ok(None);
        };
        most = most.max(g);
    }
    Ok(Some(most))
}

/// Newell's sum of a closed polygon of straight sides through `corners` about the first:
/// twice its area vector, and its perimeter.
fn newell(corners: &[Point3]) -> (Vec3, f64) {
    let mut normal = Vec3::new(0.0, 0.0, 0.0);
    let mut perimeter = 0.0;
    let Some(&origin) = corners.first() else {
        return (normal, perimeter);
    };
    for (&p, &q) in corners.iter().zip(corners.iter().cycle().skip(1)) {
        normal += (p - origin).cross(q - origin);
        perimeter += p.distance(q);
    }
    (normal, perimeter)
}

/// The record of a cap's side proved within `dev` of its face and of the cap plane.
pub(super) fn record(dev: Accuracy) -> std::sync::Arc<Recorded> {
    std::sync::Arc::new(Recorded {
        acc: dev,
        basis: Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound: dev.length(),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    })
}

/// Builds `cap` into `draft`: the corners' vertices, the edges' new ends, the sides' edges
/// in their faces' loops, and the cap face, which is returned. The pcurves are the caller's.
///
/// # Errors
///
/// A [`LocalDefect`] when the draft lacks what the plan read, or its tables are full.
pub(super) fn build(draft: &mut Draft, cap: &Cap) -> Result<FaceId, LocalError> {
    let lineage = |_| absent(cap.v.into());
    let mut ids = vec![cap.v];
    for &p in cap.corners.iter().skip(1) {
        let w = draft.add_vertex(VertexRecord::new(p))?;
        draft.derive(w, Origin::Vertex(cap.v)).map_err(lineage)?;
        ids.push(w);
    }
    let id = |k: usize| ids.get(k).copied().ok_or_else(|| absent(cap.v.into()));
    for (&e, &k) in &cap.ends {
        let w = id(k)?;
        let geom = draft.edge_mut(e).ok_or_else(|| absent(e.into()))?;
        for end in &mut geom.ends {
            if *end == cap.v {
                *end = w;
            }
        }
    }
    let beside = cap.sides.first().ok_or_else(|| absent(cap.v.into()))?.face;
    let sides_of = draft
        .face(beside)
        .ok_or_else(|| absent(beside.into()))?
        .record()
        .sides;
    let placeholder = UseGeom::Point(Point2::new(0.0, 0.0));
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| absent(cap.v.into()))?;
    let mut uses = Vec::new();
    let n = cap.corners.len();
    let pairs = cap.corners.iter().zip(cap.corners.iter().cycle().skip(1));
    for (k, (side, (&p, &q))) in cap.sides.iter().zip(pairs).enumerate() {
        let (curve, interval) = match &side.curve {
            Some((c, i)) => (c.clone(), *i),
            None => (
                Curve::Line(Line::new(p, q - p).map_err(LocalDefect::Curve)?),
                unit,
            ),
        };
        let mut geom = EdgeGeom::new(
            EdgeShape::Curve { curve, interval },
            [id(k)?, id((k + 1) % n)?],
        );
        geom.accuracy = Some(record(cap.dev));
        let e = draft.add_edge(geom)?;
        draft.derive(e, Origin::Vertex(cap.v)).map_err(lineage)?;
        let rec = draft
            .face_mut(side.face)
            .ok_or_else(|| absent(side.face.into()))?;
        let mut placed = false;
        for lp in &mut rec.loops {
            if let Some(i) = lp.uses.iter().position(|u| (u.edge, u.sense) == side.after) {
                lp.uses
                    .insert(i + 1, EdgeUse::new(e, Sense::Reversed, placeholder.clone()));
                placed = true;
                break;
            }
        }
        if !placed {
            return Err(absent(side.after.0.into()));
        }
        draft
            .adjacency_mut(e)
            .ok_or_else(|| absent(e.into()))?
            .fins
            .push(Fin::new(side.face, Sense::Reversed));
        uses.push(EdgeUse::new(e, Sense::Forward, placeholder.clone()));
    }
    let face = draft.add_face(FaceRecord::new(
        Surface::Plane(cap.plane),
        sides_of,
        vec![LoopRecord::new(uses)],
    ))?;
    draft.derive(face, Origin::Vertex(cap.v)).map_err(lineage)?;
    Ok(face)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    /// The largest proved gap of the polygon's sides from its cap plane, `None` where there is
    /// no plane or a side is not proved on it.
    fn flat(corners: &[Point3], curves: &[Option<(Curve, Extent1d)>], tol: f64) -> Option<f64> {
        let plane = cap_plane(corners, curves, tol)?;
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        on_plane(&plane, corners, curves, tol, &mut budget, &stop).unwrap()
    }

    #[test]
    fn a_nan_corner_is_no_cap_plane() {
        // PF1570: a corner that is not a point leaves no plane, never a flat one.
        let tol = 1e-6;
        let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let square = [
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(0.0, 1.0, f64::NAN),
        ];
        assert!(cap_plane(&square, &[None, None, None, None], tol).is_none());
        let square = [
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(0.0, 1.0, 0.0),
        ];
        assert!(flat(&square, &[None, None, None, None], tol).is_some_and(|g| g <= 1.0e-15));
    }

    /// The pin's `a_curved_side_bounds_area_its_corners_do_not` (`step_gaps`), its polyline
    /// half: a polygon's part is Newell's sum, `(0, 0) (1, 1) (2, 0)` closed back to the
    /// origin twice an area of `-2` about `+z`. Its corners alone, with the middle one on the
    /// chord, bound nothing and are no cap.
    #[test]
    fn a_polygon_bounds_newell_area_and_collinear_corners_do_not() {
        let tol = 1.0e-4;
        let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let (twice, perimeter) = newell(&[p(0.0, 0.0), p(1.0, 1.0), p(2.0, 0.0)]);
        assert!((twice - Vec3::new(0.0, 0.0, -2.0)).length() <= 1.0e-14);
        assert!((perimeter - (2.0 + 2.0 * 2.0_f64.sqrt())).abs() <= 1.0e-14);
        let corners = [p(0.0, 0.0), p(1.0, 1.0), p(2.0, 0.0)];
        let plane = cap_plane(&corners, &[None, None, None], tol).unwrap();
        let n = plane.frame().z().as_vec();
        assert!((n - Vec3::new(0.0, 0.0, -1.0)).length() <= 1.0e-15);
        assert!(flat(&corners, &[None, None, None], tol).is_some_and(|g| g <= 1.0e-15));
        assert!(
            cap_plane(
                &[p(0.0, 0.0), p(1.0, 0.0), p(2.0, 0.0)],
                &[None, None, None],
                tol
            )
            .is_none()
        );
        // a sliver: twice its area (2e-5) under the tolerance times its perimeter
        assert!(
            cap_plane(
                &[p(0.0, 0.0), p(1.0, 1.0e-5), p(2.0, 0.0)],
                &[None, None, None],
                tol
            )
            .is_none()
        );
    }

    /// A cap's corners off its plane, proved: the unit square with its corner `(0, 1)` lifted
    /// `h` has the Newell plane through the origin on the normal `(h, -h, 2)`, so the corners
    /// `(1, 0, 0)` and `(0, 1, h)` stand `h / sqrt(4 + 2 h^2)` off it, the sides' largest gap
    /// (a line's is at an end). Within the tolerance the proved gap is that distance to its
    /// rounding; past it there is no cap.
    #[test]
    fn a_lifted_corner_is_on_the_cap_by_its_closed_form_distance() {
        let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let lifted = |h: f64| {
            [
                p(0.0, 0.0, 0.0),
                p(1.0, 0.0, 0.0),
                p(1.0, 1.0, 0.0),
                p(0.0, 1.0, h),
            ]
        };
        let h = 1.0e-5_f64;
        let exact = h / (4.0 + 2.0 * h * h).sqrt();
        let got = flat(&lifted(h), &[None, None, None, None], 1.0e-4).unwrap();
        assert!((got - exact).abs() <= 1.0e-9 * exact, "{got} != {exact}");
        assert!(flat(&lifted(0.01), &[None, None, None, None], 1.0e-4).is_none());
    }

    /// The pin's `cap_gap_polygon` with a curved side (its `a_curved_side_bounds_area_its_
    /// corners_do_not`, as the cap reads it): two corners `(0, 0)` and `(2, 0)` joined by the
    /// parabola arc through height 1 (control point `(1, 2)`) and closed by the chord bound
    /// `4/3`, on the plane `z = 0` with its normal along `-z`; the corners alone bound
    /// nothing. A cubic side with a control point lifted out of the plane is no cap.
    #[test]
    fn a_curved_side_bounds_the_cap_its_corners_do_not() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let tol = 1.0e-4;
        let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, 0.0, 0.0]];
        let arc = Curve::Nurbs(std::sync::Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let corners = [p(0.0, 0.0), p(2.0, 0.0)];
        let curves = [Some((arc, unit)), None];
        let plane = cap_plane(&corners, &curves, tol).unwrap();
        let n = plane.frame().z().as_vec();
        assert!((n - Vec3::new(0.0, 0.0, -1.0)).length() <= 1.0e-15);
        assert!(flat(&corners, &curves, tol).is_some_and(|g| g <= 1.0e-15));
        assert!(cap_plane(&corners, &[None, None], tol).is_none());
        // the same side rational: a middle weight far over the others draws it out to its control
        // polygon, one far under them to its chord, where it bounds too little for a cap
        for (w, cap) in [(1.0, true), (1.0e3, true), (1.0e6, true), (1.0e-6, false)] {
            let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let pts = vec![[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, 0.0, 0.0]];
            let c = NurbsCurve::new(k, pts, Some(vec![1.0, w, 1.0])).unwrap();
            let curves = [Some((Curve::Nurbs(std::sync::Arc::new(c)), unit)), None];
            let plane = cap_plane(&corners, &curves, tol);
            assert_eq!(plane.is_some(), cap, "{w}");
            if let Some(plane) = plane {
                let n = plane.frame().z().as_vec();
                assert!((n - Vec3::new(0.0, 0.0, -1.0)).length() <= 1.0e-9, "{w}");
            }
        }
        // a quadratic is planar whatever its middle point: a cubic with one point lifted
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let c = 4.0 / 3.0;
        let pts = vec![
            [0.0, 0.0, 0.0],
            [0.0, c, 0.01],
            [2.0, c, 0.0],
            [2.0, 0.0, 0.0],
        ];
        let skew = Curve::Nurbs(std::sync::Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
        assert!(flat(&corners, &[Some((skew, unit)), None], tol).is_none());
    }

    /// The pin's `a_curved_segment_is_bordered_only_by_an_edge_along_it` (`step_gaps`), as
    /// the cap's sides are made: a straight side between two points of a cylinder is a side
    /// of that face only where it runs along it, a ruling; the chord between the same
    /// circle's points, 0.1 deep at its middle, is not.
    #[test]
    fn a_straight_side_is_taken_only_along_its_face() {
        let tol = 1.0e-4;
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let s =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let a = Point3::new(1.0, 0.0, 0.0);
        let up = Point3::new(1.0, 0.0, 2.0);
        // the proved bound on the ruling: zero but for its rounding, every rounding counted
        // (2.1e-15 at slice 1, where the samples alone read 0)
        let ruling = side_on(&s, a, up, tol, &mut budget, &stop).unwrap();
        assert!(ruling.is_some_and(|d| d <= 1.0e-14), "{ruling:?}");
        // the chord at 0.9 from the axis: its middle stands 0.1 inside the circle
        let b = Point3::new(0.9, (1.0_f64 - 0.81).sqrt(), 0.0);
        let c = Point3::new(0.9, -(1.0_f64 - 0.81).sqrt(), 0.0);
        assert!(
            side_on(&s, b, c, tol, &mut budget, &stop)
                .unwrap()
                .is_none()
        );
    }

    /// The surface `z = q(x)`, `q(x) = x (x - 1/4) (x - 1/2) (x - 3/4) (x - 1)`, extruded
    /// along y over `[0, 1] x [-1, 1]`: one Bezier patch of degree 5 by 1, its control
    /// points' heights `q`'s Bernstein coefficients `b_i = sum_(j <= i) C(i, j) / C(5, j) a_j`
    /// (the pin's `step_gaps` test surface `quintic_extrusion`).
    fn quintic_extrusion() -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        // q's power coefficients a_0..a_5, from its roots
        let mut a = vec![1.0_f64];
        for r in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let mut next = vec![0.0; a.len() + 1];
            for (j, &c) in a.iter().enumerate() {
                next[j + 1] += c;
                next[j] -= r * c;
            }
            a = next;
        }
        let choose = |n: usize, k: usize| -> f64 {
            (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
        };
        let mut pts = Vec::new();
        for i in 0..=5 {
            let b: f64 = (0..=i).map(|j| choose(i, j) / choose(5, j) * a[j]).sum();
            for y in [-1.0, 1.0] {
                pts.push([i as f64 / 5.0, y, b]);
            }
        }
        let u = KnotVector::new(
            5,
            vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        )
        .unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Surface::from(NurbsSurface::new(u, v, Net::new(6, 2, pts).unwrap(), None).unwrap())
    }

    /// The pin's `a_chord_on_a_surface_at_its_probes_only_is_not_a_straight_bridge`
    /// (`step_gaps`, review r4674266684): the straight side along `z = 0` from `x = 0` to
    /// `x = 1` meets the quintic extrusion at both ends and at all three probes (its
    /// quarters, roots of `q`), yet leaves it between them by up to about
    /// `|q(0.1)| = 0.0035`: it is not on the surface. A side along the extrusion's ruling at
    /// a root, and a side in a plane, are.
    #[test]
    fn a_side_on_a_surface_at_its_probes_only_is_no_side() {
        let tol = 1.0e-3;
        let surface = quintic_extrusion();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (from, to) = (Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        // every probe is on the surface: the probes alone took this side
        for x in [0.25, 0.5, 0.75] {
            let d = surface
                .invert(Point3::new(x, 0.0, 0.0), None, None, &mut budget, &stop)
                .unwrap()
                .foot()
                .distance;
            assert!(d <= 1.0e-9, "{x}: {d}");
        }
        assert!(
            side_on(&surface, from, to, tol, &mut budget, &stop)
                .unwrap()
                .is_none()
        );
        let ruling = side_on(
            &surface,
            Point3::new(0.5, -0.5, 0.0),
            Point3::new(0.5, 0.5, 0.0),
            tol,
            &mut budget,
            &stop,
        )
        .unwrap();
        assert!(ruling.is_some_and(|d| d <= tol), "{ruling:?}");
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        let flat = side_on(&plane, from, to, tol, &mut budget, &stop).unwrap();
        assert!(flat.is_some_and(|d| d <= 1.0e-15), "{flat:?}");
    }

    /// A probe that is stopped is the caller's stop, and one that runs out of budget a spent budget: neither
    /// is a fault of the surface.
    #[test]
    fn a_side_stopped_or_out_of_budget_at_a_probe_says_so() {
        let surface = quintic_extrusion();
        let (from, to) = (Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        let ask = |budget: u64, stop: &Stop| {
            let budget = &mut Budget::new(budget);
            side_on(&surface, from, to, 1.0e-3, budget, stop)
        };
        let (clear, set) = (Stop::new(), Stop::new());
        set.set();
        assert_eq!(ask(u64::MAX, &set), Err(LocalError::Stopped));
        let spent = ask(0, &clear).unwrap_err();
        assert_eq!(
            spent.kind(),
            scx_base::error::ErrorKind::Exhausted,
            "{spent:?}"
        );
    }
}
