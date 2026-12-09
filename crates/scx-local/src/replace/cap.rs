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
//! 4. The vertex becomes the polygon's corners (it keeps the first), each side a new edge
//!    between its face and the cap (a bridge's piece of the section, else a line), a plane
//!    face on the polygon's Newell plane. The sides are recorded Sampled, owed
//!    [`Owed::VertexGapCap`]: each side's bound is proved, the corners' fit to the cap plane
//!    is not.
//!
//! Anything else leaves the gap refused as before.

use std::collections::BTreeMap;

use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, Fin, LoopRecord, Origin,
    UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::Contact;
use scx_surface::{Aim, GapError, Plane, Short, Surface, curve_surface_gap};

use super::split::Held;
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
    /// The cap plane's normal, the side of the cap's loop.
    pub(super) normal: Vec3,
    /// The largest distance measured: a side's samples from its face, a corner from the
    /// plane. An accuracy (finite, at least 0) by construction: a distance that is not one
    /// leaves no cap (PF1570), never a zero (exact) record.
    pub(super) dev: Accuracy,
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

    /// The cap of vertex `v` (module docs) with every edge's new curve in `curves`, or
    /// `None` where the gap is not one this closes. Taken only where the work takes Sampled
    /// results ([`Work::sampled`]); the cap is kept there and its corner 0 returned.
    pub(super) fn cap(
        &mut self,
        v: VertexId,
        curves: &BTreeMap<EdgeId, NewCurve>,
    ) -> Result<Option<Point3>, LocalError> {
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
                let Some(&q) = ends.get(&other) else {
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
            let Some((_, q)) = best else {
                return Ok(None);
            };
            ends.insert(e, q);
        }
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
            let curve = match side_on(&s, from, to, self.tol, self.budget, self.stop)? {
                Some(d) => {
                    dev = dev.max(d);
                    None
                }
                // The cap's side runs from `to` to `from`: the bridge run back.
                None => match self.bridge(p.face, p.into.0, &faces, [from, to])? {
                    Bridge::One(c, i) => {
                        Extent1d::new(-i.max(), -i.min()).map(|j| (c.reversed(), j))
                    }
                    Bridge::NotEstablished => return Ok(None),
                },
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
        // 4. The plane: Newell's normal, the area and flatness tests.
        let curves: Vec<Option<(Curve, Extent1d)>> =
            chain.iter().map(|s| s.2.curve.clone()).collect();
        let Some((n, flat)) = cap_plane(&corners, &curves, self.tol) else {
            return Ok(None);
        };
        dev = dev.max(flat);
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
                normal: n,
                dev,
            });
            for (&e, &p) in &ends {
                sampled.ends.insert((e, v), p);
            }
        }
        Ok(Some(origin))
    }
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
                    Ok(Held::One(c, i)) => return Ok(Bridge::One(c, i)),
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
            .invert(from.lerp(to, t), None, None, budget, stop)
            .map_err(LocalDefect::Surface)?
            .foot()
            .distance;
        // NaN is past `tol` too: never taken as on the face.
        if d.is_nan() || d > tol {
            return Ok(None);
        }
    }
    let Ok(line) = Line::new(from, to - from) else {
        return Ok(None);
    };
    let Some(whole) = Extent1d::new(0.0, 1.0) else {
        return Ok(None);
    };
    let aim = Aim::Decide {
        allowance: tol,
        width: CHORD_BOUND_FLOOR * tol,
    };
    match curve_surface_gap(&Curve::Line(line), &whole, s, aim, budget, stop) {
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
/// straight or along `curves[k]` (the pin's `cap_gap_polygon`): Newell's normal, unit, and
/// the largest distance from the plane through the first corner of a corner or a curved
/// side's control point (its NURBS form's, whose hull holds it). A curved side gives its own
/// part of the normal ([`Curve::area_part`]), and the area test takes the parts' rounding
/// off: the corners alone can be collinear while a curved side bounds an area (an arc and
/// its chord). A polygon of straight sides keeps the corners' sum. `None` where twice its
/// area (less its rounding) is no more than `tol` times its perimeter, a curved side's part
/// is not bounded, or a corner or control point stands past `tol` from the plane.
fn cap_plane(
    corners: &[Point3],
    curves: &[Option<(Curve, Extent1d)>],
    tol: f64,
) -> Option<(Vec3, f64)> {
    let &origin = corners.first()?;
    let has_curved = curves.iter().any(Option::is_some);
    let (normal, perimeter, rounding) = if has_curved {
        let mut normal = Vec3::new(0.0, 0.0, 0.0);
        let (mut perimeter, mut rounding, mut straight_size) = (0.0, 0.0, 0.0);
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
            } else {
                normal += (p - origin).cross(q - origin);
                perimeter += p.distance(q);
                straight_size += (p - origin).length() * (q - origin).length();
            }
        }
        // the straight parts' rounding (a cross product of two differences each) and the
        // sum's, counted on the parts' sizes (the pin's count)
        let rounding = (rounding
            + gamma(corners.len().saturating_add(8))
                * (straight_size + normal.length() + rounding))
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
    let n = normal * (1.0 / twice_area);
    let mut dev = 0.0_f64;
    let mut points: Vec<Point3> = corners.to_vec();
    for (c, i) in curves.iter().flatten() {
        let form = c.nurbs_form(*i).ok()?;
        points.extend(
            form.curve
                .points()
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z)),
        );
    }
    for p in points {
        let d = (p - origin).dot(n).abs();
        // NaN is past `tol` too: never taken as on the plane.
        if d.is_nan() || d > tol {
            return None;
        }
        dev = dev.max(d);
    }
    Some((n, dev))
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

/// The record of a cap's side measured within `dev`.
fn record(dev: Accuracy) -> std::sync::Arc<Recorded> {
    std::sync::Arc::new(Recorded {
        acc: dev,
        basis: Basis::Sampled {
            owed: Owed::VertexGapCap,
        },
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
    let (Some(&o), Some(&p)) = (cap.corners.first(), cap.corners.get(1)) else {
        return Err(absent(cap.v.into()));
    };
    let frame = Frame::new(o, cap.normal, p - o).ok_or_else(|| absent(cap.v.into()))?;
    let face = draft.add_face(FaceRecord::new(
        Surface::Plane(Plane::new(frame)),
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
        let flat = [
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(0.0, 1.0, 0.0),
        ];
        assert!(
            cap_plane(&flat, &[None, None, None, None], tol).is_some_and(|(_, dev)| dev == 0.0)
        );
    }

    /// The pin's `a_curved_side_bounds_area_its_corners_do_not` (`step_gaps`), its polyline
    /// half: a polygon's part is Newell's sum, `(0, 0) (1, 1) (2, 0)` closed back to the
    /// origin twice an area of `-2` about `+z`. Its corners alone, with the middle one on the
    /// chord, bound nothing and are no cap. (The pin's curved half, an arc's area by its
    /// Bezier pieces, has no port: a cap here has straight sides only.)
    #[test]
    fn a_polygon_bounds_newell_area_and_collinear_corners_do_not() {
        let tol = 1.0e-4;
        let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let (twice, perimeter) = newell(&[p(0.0, 0.0), p(1.0, 1.0), p(2.0, 0.0)]);
        assert!((twice - Vec3::new(0.0, 0.0, -2.0)).length() <= 1.0e-14);
        assert!((perimeter - (2.0 + 2.0 * 2.0_f64.sqrt())).abs() <= 1.0e-14);
        let (n, dev) = cap_plane(
            &[p(0.0, 0.0), p(1.0, 1.0), p(2.0, 0.0)],
            &[None, None, None],
            tol,
        )
        .unwrap();
        assert!((n - Vec3::new(0.0, 0.0, -1.0)).length() <= 1.0e-15 && dev == 0.0);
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
        // a corner off the plane of the others
        let skew = [
            p(0.0, 0.0),
            p(1.0, 0.0),
            p(1.0, 1.0),
            Point3::new(0.0, 1.0, 0.01),
        ];
        assert!(cap_plane(&skew, &[None, None, None, None], tol).is_none());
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
        let (n, dev) = cap_plane(&corners, &[Some((arc, unit)), None], tol).unwrap();
        assert!((n - Vec3::new(0.0, 0.0, -1.0)).length() <= 1.0e-15 && dev == 0.0);
        assert!(cap_plane(&corners, &[None, None], tol).is_none());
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
        assert!(cap_plane(&corners, &[Some((skew, unit)), None], tol).is_none());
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
}
