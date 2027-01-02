// Written for solidcorex. Apache-2.0.
//! The cuts of a curved face at the gaps it runs through ([`super`]).
//!
//! The face meets the plane through the two lines of a gap in short ways between them: a groove's floor
//! in one, the wall of a hole through both sides in two, above and below. Each is cut out along an arc
//! through its ends and a third point of the surface between them, where its image on the surface is
//! proved within the resolution. A way that only grazes the gap, from the one line back to it, is cut the
//! same.
//!
//! The surface's own seam may cross such a way, run along it or end on it, and a pole may lie on it:
//!
//! - where a seam crosses, it is cut there, and the way goes on from its other image;
//! - a piece of a seam that runs along the way is the cut itself;
//! - at a pole on the way, within the resolution, the way turns from the one meridian to the other.
//!
//! A surface with no closed form stays one face: an offset fits its net anew for each piece, and the two
//! nets no longer meet in one edge.
//!
//! A way not proved clear of every other edge of the face is not cut, and the face stays one there.

use core::f64::consts::{PI, TAU};

use scx_brep::pcurve::{move_use, pole_segment};
use scx_brep::{Document, EdgeGeom, FitCause, PcurveWriteError};
use scx_curve::Circle;
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_ssi::analytic::{Intersection, section_by_plane};
use scx_surface::{Closed, Plane};

use super::{
    BLOCK, BTreeMap, BTreeSet, BooleanError, Budget, Curve, CurveError, Draft, EdgeId, EdgeShape,
    EdgeUse, End, Extent1d, FaceId, Gaps, Length, Line, LoopRecord, Point2, Point3, Seen, Sense,
    Stop, Surface, Touch, UseGeom, UvSide, Vec3, VertexId, Wall, defect, keeps_off, key, pay, step,
    use_end,
};
use crate::build::{SAME_UV, corner_takes};
use crate::imprint::pole_use;
use crate::split_faces::{plane_roots, stays};

/// A bow no larger than this is the rounding of a straight way (mm).
const STRAIGHT: f64 = 1e-10;

/// A way turns at a pole within the resolution of it, and a little beyond: between a cylinder and a plane
/// the lines of a gap lie just that far to the side, and a way a rounding farther off would pass it.
const AT_POLE: f64 = 1.01;

/// How often a point is taken back to the surface and to the plane of a way before it is given up.
const TURNS: usize = 32;

/// A place a way passes.
#[derive(Clone, Copy, PartialEq)]
enum Place {
    At(VertexId),
    /// Inside a seam, at this parameter of it.
    On(EdgeId, f64),
}

/// A vertex of the face on a line of the gap, and how far across the touch it lies.
#[derive(Clone, Copy)]
struct Foot {
    v: VertexId,
    at: Point3,
    across: f64,
}

/// A way across a gap: its two ends, and the pole it turns at.
struct Way {
    ends: [Foot; 2],
    pole: Option<(VertexId, Point3)>,
}

/// A stretch of a way on one curve, in the plane with the normal `across`.
struct Arc {
    curve: Curve,
    over: Extent1d,
    across: Vec3,
}

/// A piece of a way between two places: a seam there already, or a new edge on this curve.
struct Leg {
    ends: [Place; 2],
    on: Result<EdgeId, (Curve, Extent1d)>,
}

/// A face's cuts: the edges made for them, and the seams that are cuts now.
#[derive(Default)]
pub(super) struct Cuts {
    pub(super) new: BTreeSet<EdgeId>,
    pub(super) own: BTreeSet<EdgeId>,
}

/// Cuts the curved face `f` of `draft` at each gap it runs through, where that is proved. Beside the cuts it
/// gives `draft` as it was, where there is one.
// perf: a look at each use of a curved face where a gap is found; there its region is read once, as no
// cut changes it, and a copy of the draft is made for each way cut.
pub(super) fn cut(
    draft: &mut Draft,
    f: FaceId,
    gaps: &Gaps,
    (doc, proofs, promotes): (Document, Proofs, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Cuts, Option<Draft>), BooleanError> {
    let (mut cuts, mut laid) = (Cuts::default(), false);
    let feet = feet(draft, f, gaps, budget, stop)?;
    if feet.is_empty() {
        return Ok((cuts, None));
    }
    // now and not with the result's other nets: a piece of a net is not always written as the whole is
    if promotes {
        crate::analytics::add_to(draft, f, doc, proofs, budget, stop)?;
    }
    if !draft.face(f).ok_or_else(defect)?.surface().is_analytic() {
        return Ok((cuts, None));
    }
    pay(draft.edge_slots() / BLOCK + 1, budget, stop)?;
    let whole = draft.clone();
    (whole.face(f).ok_or_else(defect)?)
        .read_region_within(budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(x) => BooleanError::from(x),
            CurveError::Stopped => BooleanError::Cancelled,
            _ => defect(),
        })?;
    let mut poles = Vec::new();
    for u in whole.face(f).ok_or_else(defect)?.uses() {
        step(budget, stop)?;
        if matches!(
            u.edge().ok_or_else(defect)?.shape(),
            Some(EdgeShape::Collapsed)
        ) {
            let v = u.start().ok_or_else(defect)?;
            poles.push((v.id(), v.point()));
        }
    }
    for (walls, feet) in feet {
        let look = Look {
            whole: &whole,
            poles: &poles,
            f,
            touch: *gaps.touches.get(&walls).ok_or_else(defect)?,
            half: feet.iter().fold(0.0, |h: f64, p| h.max(p.across.abs())),
            zone: doc.resolution().zone().mm(),
        };
        for way in look.ways(&feet, budget, stop)? {
            let Some(legs) = look.legs(draft, &way, &cuts, budget, stop)? else {
                continue;
            };
            pay(draft.edge_slots() / BLOCK + 1, budget, stop)?;
            let was = draft.clone();
            if lay(draft, f, &legs, &mut cuts, (doc, proofs), budget, stop)? {
                laid = true;
            } else {
                *draft = was;
            }
        }
    }
    Ok((cuts, laid.then_some(whole)))
}

/// The vertices of `f` on the lines of each gap of two other walls, where there are two or more.
fn feet(
    draft: &Draft,
    f: FaceId,
    gaps: &Gaps,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<[Wall; 2], Vec<Foot>>, BooleanError> {
    let face = draft.face(f).ok_or_else(defect)?;
    let own = key(face.surface());
    let mut out: BTreeMap<[Wall; 2], Vec<Foot>> = BTreeMap::new();
    for u in face.uses() {
        step(budget, stop)?;
        let v = u.start().ok_or_else(defect)?;
        for (walls, _) in gaps.beside.get(&v.id()).into_iter().flatten() {
            // a wall ends at its gap's lines and is not in it
            if own.is_some_and(|k| walls.contains(&k)) {
                continue;
            }
            let touch = gaps.touches.get(walls).ok_or_else(defect)?;
            let of = out.entry(*walls).or_default();
            if of.iter().all(|p| p.v != v.id()) {
                let across = touch.turned(v.point() - touch.at).x;
                of.push(Foot {
                    v: v.id(),
                    at: v.point(),
                    across,
                });
            }
        }
    }
    out.retain(|_, of| of.len() > 1);
    Ok(out)
}

/// One gap, seen from the curved face `f`.
struct Look<'a> {
    /// The draft before the first cut: a cut changes neither the face's surface nor its region.
    whole: &'a Draft,
    /// The surface's poles the face reaches.
    poles: &'a [(VertexId, Point3)],
    f: FaceId,
    touch: Touch,
    /// Half the gap's width, from the touch to either line.
    half: f64,
    zone: f64,
}

impl Look<'_> {
    /// The ways of the face between `feet`, the shortest first, each foot the end of one.
    fn ways(
        &self,
        feet: &[Foot],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Way>, BooleanError> {
        let in_gap = |p: Point3| self.touch.turned(p - self.touch.at).x.abs() < self.half;
        let mut pairs: Vec<(f64, [Foot; 2])> = Vec::new();
        for (i, &a) in feet.iter().enumerate() {
            for &b in feet.get(i + 1..).unwrap_or_default() {
                step(budget, stop)?;
                let long = a.at.distance(b.at);
                if long > self.zone {
                    pairs.push((long, [a, b]));
                }
            }
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (mut taken, mut out) = (BTreeSet::new(), Vec::new());
        for (long, ends) in pairs {
            let [a, b] = ends;
            if ends.iter().any(|e| taken.contains(&e.v)) {
                continue;
            }
            let mid = a.at.midpoint(b.at);
            let off = |p: Point3| (p - a.at).dot(self.touch.out).abs();
            let pole = (self.poles.iter().copied()).find(|&(_, p)| {
                off(p) <= AT_POLE * self.zone && in_gap(p) && p.distance(mid) <= long
            });
            let on_way = pole.is_some()
                || self
                    .foot(mid, Some(a.at), budget, stop)?
                    .is_some_and(|p| in_gap(p) && p.distance(mid) <= 0.5 * long);
            if on_way {
                taken.extend(ends.map(|e| e.v));
                out.push(Way { ends, pole });
            }
        }
        Ok(out)
    }

    /// The point of the surface nearest `p`, or where `through` is given the one near it in the plane
    /// through that point along the gap. `None` where it is not found.
    fn foot(
        &self,
        mut p: Point3,
        through: Option<Point3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point3>, BooleanError> {
        for _ in 0..TURNS {
            let Some((_, q)) = self.uv(p, budget, stop)? else {
                return Ok(None);
            };
            let off = through.map_or(0.0, |o| (q - o).dot(self.touch.out));
            if off.abs() <= 1e-4 * self.zone {
                return Ok(Some(q));
            }
            p = q - self.touch.out * off;
        }
        Ok(None)
    }

    /// The uv of the surface's point nearest `p`, and that point. `None` where no one point is, as on the
    /// axis of a hole.
    fn uv(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point2, Point3)>, BooleanError> {
        step(budget, stop)?;
        let face = self.whole.face(self.f).ok_or_else(defect)?;
        let (surface, domain) = (face.surface(), face.uv_box());
        let Ok(found) = surface.invert(p, None, domain.as_ref(), budget, stop) else {
            // spent or stopped, or told no point
            stop.check()?;
            budget.charge(0)?;
            return Ok(None);
        };
        let uv = found.foot().at;
        Ok(Some((uv, surface.point(uv))))
    }

    /// `way` as pieces between the places where it meets the face's own seams. `None` where it is not
    /// proved to run inside the face and clear of every other edge, `cuts` among them.
    fn legs(
        &self,
        draft: &Draft,
        way: &Way,
        cuts: &Cuts,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Leg>>, BooleanError> {
        let face = draft.face(self.f).ok_or_else(defect)?;
        let [a, b] = way.ends;
        let mut stretches = vec![[(a.v, a.at), (b.v, b.at)]];
        if let Some(p) = way.pole {
            stretches = vec![[(a.v, a.at), p], [p, (b.v, b.at)]];
        }
        let uses: usize = (face.record().loops.iter()).map(|l| l.uses.len()).sum();
        pay(uses / BLOCK + 1, budget, stop)?;
        let edges: BTreeSet<EdgeId> = face
            .record()
            .loops
            .iter()
            .flat_map(|l| l.uses.iter().map(|u| u.edge))
            .collect();
        let mut out = Vec::new();
        for [(v, p), (w, q)] in stretches {
            // in the plane of the gap, or up a meridian to the pole
            let through = way.pole.is_none().then_some(p);
            let Some(m) = self.foot(p.midpoint(q), through, budget, stop)? else {
                return Ok(None);
            };
            if !self.runs_on(m, budget, stop)? {
                return Ok(None);
            }
            let Some(mut arc) = Arc::through([p, m, q], self.touch.out) else {
                return Ok(None);
            };
            let mut ends = [v, w];
            if !self.holds(&arc, budget, stop)? {
                // beside the apex of a cone
                let Some((conic, turned)) = self.section([p, m, q]) else {
                    return Ok(None);
                };
                arc = conic;
                if turned {
                    ends.reverse();
                }
            }
            let Some(places) = self.places(draft, &arc, ends, &edges, cuts, budget, stop)? else {
                return Ok(None);
            };
            for (i, &(from, start)) in places.iter().enumerate() {
                let Some(&(to, end)) = places.get(i + 1) else {
                    break;
                };
                let over = Extent1d::new(from, to).ok_or_else(defect)?;
                let ends = [start, end];
                let mid = arc.curve.point(over.mid());
                pay(edges.len() / BLOCK + 1, budget, stop)?;
                if let Some(e) = self.seam_along(draft, ends, mid, &edges) {
                    out.push(Leg { ends, on: Ok(e) });
                    continue;
                }
                let long = arc.curve.point(from).distance(arc.curve.point(to));
                let Some((uv, _)) = self.uv(mid, budget, stop)? else {
                    return Ok(None);
                };
                let mut charge = |n: u64| crate::geom::pay(n, budget, stop);
                let whole = self.whole.face(self.f).ok_or_else(defect)?;
                let within = whole.contains_uv_by(uv, &mut charge)? == Some(UvSide::Inside);
                if long <= self.zone
                    || !within
                    || !self.is_clear(draft, (&arc, over), ends, &places, &edges, budget, stop)?
                {
                    return Ok(None);
                }
                let curve = arc.curve.clone();
                out.push(Leg {
                    ends,
                    on: Err((curve, over)),
                });
            }
        }
        Ok(Some(out))
    }

    /// Whether the face runs on from `m` on a way to both sides of the gap, past the resolution: not where
    /// the rim of one side alone runs beside it.
    fn runs_on(&self, m: Point3, budget: &mut Budget, stop: &Stop) -> Result<bool, BooleanError> {
        let face = self.whole.face(self.f).ok_or_else(defect)?;
        for by in [0.5 * self.half, -0.5 * self.half] {
            let Some((uv, _)) = self.uv(m + self.touch.out * by, budget, stop)? else {
                return Ok(false);
            };
            let mut charge = |n: u64| crate::geom::pay(n, budget, stop);
            // a seam may run there
            if matches!(
                face.contains_uv_by(uv, &mut charge)?,
                None | Some(UvSide::Outside)
            ) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether `arc` keeps to the surface at its quarters too.
    fn holds(&self, arc: &Arc, budget: &mut Budget, stop: &Stop) -> Result<bool, BooleanError> {
        for k in [0.25, 0.75] {
            let p = arc.curve.point(arc.over.min() + k * arc.over.length());
            let on = self.uv(p, budget, stop)?;
            if !on.is_some_and(|(_, q)| q.distance(p) <= 0.5 * self.zone) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The hyperbola that is a cone's own section by the gap's plane through three points, and whether it runs
    /// from the last to the first. `None` for any other surface or section.
    fn section(&self, [p, m, q]: [Point3; 3]) -> Option<(Arc, bool)> {
        let face = self.whole.face(self.f)?;
        let (Surface::Cone(_), Some(over)) = (face.surface(), face.uv_box()) else {
            return None;
        };
        let plane = Plane::new(Frame::new(m, self.touch.out, self.touch.across)?);
        let wide = 2.0 * p.distance(q);
        let about = Point2::new(wide, wide);
        let about = Extent2d::from_corners(Point2::new(-wide, -wide), about)?;
        let tol = Resolution::new(Length::from_mm(self.zone))?;
        let Closed::Solved(Intersection::Pieces { curves, .. }) =
            section_by_plane(face.surface(), &over, &plane, &about, tol)
        else {
            return None;
        };
        curves.into_iter().find_map(|c| {
            let Curve::Hyperbola(h) = &c.curve else {
                return None;
            };
            let feet = [p, m, q].map(|x| *h.invert(x, None).foot());
            let on = feet.iter().all(|f| f.distance <= self.zone);
            let [s, _, t] = feet.map(|f| f.at);
            let arc = Arc {
                over: Extent1d::new(s.min(t), s.max(t))?,
                curve: c.curve.clone(),
                across: self.touch.out,
            };
            on.then_some((arc, t < s))
        })
    }

    /// Whether `e` is a seam of the face, or a cut in it: an edge it is on both sides of.
    fn is_seam(&self, draft: &Draft, e: EdgeId) -> bool {
        draft.edge(e).is_some_and(|x| {
            matches!(x.shape(), Some(EdgeShape::Curve { .. }))
                && x.fins().len() == 2
                && x.fins().all(|u| u.face == self.f)
        })
    }

    /// The seam between two places that runs past `mid`.
    fn seam_along(
        &self,
        draft: &Draft,
        ends: [Place; 2],
        mid: Point3,
        edges: &BTreeSet<EdgeId>,
    ) -> Option<EdgeId> {
        let [Place::At(v), Place::At(w)] = ends else {
            return None;
        };
        edges.iter().copied().find(|&e| {
            let Some(x) = draft.edge(e).filter(|_| self.is_seam(draft, e)) else {
                return false;
            };
            let Some(EdgeShape::Curve { curve, interval }) = x.shape() else {
                return false;
            };
            let at = x.ends();
            (at == [v, w] || at == [w, v]) && curve.point(interval.mid()).distance(mid) <= self.zone
        })
    }

    /// The places `arc` passes, its `ends` and where it meets a seam, each at its parameter, in order.
    /// `None` where a seam's meets are not told, or one meets a cut made before.
    #[allow(clippy::too_many_arguments)]
    fn places(
        &self,
        draft: &Draft,
        arc: &Arc,
        ends: [VertexId; 2],
        edges: &BTreeSet<EdgeId>,
        cuts: &Cuts,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<(f64, Place)>>, BooleanError> {
        let (first, last) = (arc.over.min(), arc.over.max());
        let own = ends.map(Place::At);
        let whole = [(first, own[0]), (last, own[1])];
        let mut out = Vec::new();
        pay(edges.len() / BLOCK + 1, budget, stop)?;
        for &e in edges {
            if !self.is_seam(draft, e)
                || self.is_clear_of(draft, (arc, arc.over), own, &whole, e, budget, stop)?
            {
                continue;
            }
            let g = draft.edge(e).ok_or_else(defect)?;
            let Some(EdgeShape::Curve { curve, interval }) = g.shape() else {
                return Err(defect());
            };
            pay(
                curve.spans_over(interval.min(), interval.max()),
                budget,
                stop,
            )?;
            let mut at = Vec::new();
            for v in g.ends() {
                at.push((v, draft.vertex(v).ok_or_else(defect)?.point()));
            }
            let (o, n) = (arc.curve.point(first), arc.across);
            let meets: Vec<(Point3, Place)> =
                if stays(curve, *interval, (o, n), self.zone, budget, stop)? {
                    at.iter().map(|&(v, p)| (p, Place::At(v))).collect()
                } else if let Some(ts) = plane_roots(curve, *interval, o, n, self.zone) {
                    (ts.into_iter())
                        .map(|t| (curve.point(t), t))
                        .map(|(p, t)| {
                            let near = at.iter().find(|(_, q)| q.distance(p) <= self.zone);
                            near.map_or((p, Place::On(e, t)), |&(v, q)| (q, Place::At(v)))
                        })
                        .collect()
                } else {
                    return Ok(None);
                };
            for (p, place) in meets {
                let t = arc.at(p);
                if t <= first || t >= last || arc.curve.point(t).distance(p) > self.zone {
                    continue;
                }
                let at_end = [first, last]
                    .iter()
                    .any(|&x| arc.curve.point(x).distance(p) <= self.zone);
                if at_end || out.contains(&(t, place)) {
                    continue;
                }
                if cuts.new.contains(&e) || cuts.own.contains(&e) {
                    return Ok(None);
                }
                out.push((t, place));
            }
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        // more than one seam ends at a vertex where two cross
        out.dedup_by(|a, b| a.1 == b.1);
        out.insert(0, whole[0]);
        out.push(whole[1]);
        Ok(Some(out))
    }

    /// Whether `arc` over its stretch between `ends` meets no edge of the face but at those.
    #[allow(clippy::too_many_arguments)]
    fn is_clear(
        &self,
        draft: &Draft,
        arc: (&Arc, Extent1d),
        ends: [Place; 2],
        places: &[(f64, Place)],
        edges: &BTreeSet<EdgeId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        for &e in edges {
            if !self.is_clear_of(draft, arc, ends, places, e, budget, stop)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether `arc` over its stretch between `ends` is proved clear of the edge `e`, but where `e` ends at
    /// one of them or is to be cut there. Both are seen along the touch, where the way is a straight one
    /// in the gap, and `e` counts only at the heights the way reaches.
    #[allow(clippy::too_many_arguments)]
    fn is_clear_of(
        &self,
        draft: &Draft,
        (arc, over): (&Arc, Extent1d),
        ends: [Place; 2],
        places: &[(f64, Place)],
        e: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let g = draft.edge(e).ok_or_else(defect)?;
        let Some(EdgeShape::Curve { curve, interval }) = g.shape() else {
            // a pole is where its seam ends
            return Ok(true);
        };
        let [p, q] = [over.min(), over.max()].map(|t| arc.curve.point(t));
        let [from, to] = arc.reach(over, self.touch.at, self.touch.across, self.zone);
        let up = self.touch.across.cross(self.touch.out);
        let high = arc.reach(over, self.touch.at, up, self.zone);
        let high = Ivl::new(high[0] - self.zone, high[1] + self.zone);
        let level = (p - self.touch.at).dot(self.touch.out);
        // out of a line of the gap is on across it; from a place inside an edge leaves to a side alone
        let out_of = |x: Place| {
            (ends.iter().zip([p, q]))
                .find(|&(&y, _)| y == x)
                .map(|(_, at)| self.touch.turned(at - self.touch.at).x)
                .map(|x| End {
                    at: x - from,
                    out: if x.abs() >= 0.99 * self.half {
                        x.signum()
                    } else {
                        0.0
                    },
                })
        };
        let mut at = vec![(interval.min(), Place::At(g.ends()[0]))];
        let mut on: Vec<f64> = (places.iter())
            .filter_map(|&(_, x)| match x {
                Place::On(of, t) if of == e => Some(t),
                _ => None,
            })
            .collect();
        on.sort_by(f64::total_cmp);
        at.extend(on.into_iter().map(|t| (t, Place::On(e, t))));
        at.push((interval.max(), Place::At(g.ends()[1])));
        let (o, [x, y, z]) = self.touch.lifted();
        for (i, &(s, start)) in at.iter().enumerate() {
            let Some(&(t, end)) = at.get(i + 1) else {
                break;
            };
            let Some(part) = Extent1d::new(s, t) else {
                return Ok(false);
            };
            let off = [start, end].map(out_of);
            let seen_at = |d: Vec3<Ivl>| [d.dot(x) - Ivl::from(from), d.dot(y) - Ivl::from(level)];
            let seen = Seen {
                spans: |s, t| curve.spans_over(s, t),
                point: |t| seen_at(curve.point_over(Ivl::from(t)) - o),
                part: |s, t| {
                    let jet = curve.enclose_jet_over(s, t);
                    let (d, [way]) = (jet.point - o, jet.d);
                    (d.dot(z).meet(high)).map(|_| [seen_at(d), [way.dot(x), way.dot(y)]])
                },
            };
            let clear = keeps_off((to - from, self.zone), part, off, &seen, budget, stop)?;
            if !clear {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

impl Arc {
    /// The arc from the first of three points through the second to the third, or the straight way where
    /// they stand in a line. `across` is the normal of its plane there.
    fn through([p, m, q]: [Point3; 3], across: Vec3) -> Option<Self> {
        let (a, b, chord) = (p - m, q - m, q - p);
        let (n, long) = (a.cross(b), chord.length());
        let bow = n.length() / long;
        if !bow.is_finite() {
            return None;
        }
        if bow <= STRAIGHT {
            return Some(Self {
                curve: Curve::Line(Line::through(p, q).ok()?),
                over: Extent1d::new(0.0, 1.0)?,
                across,
            });
        }
        let to = (b * a.dot(a) - a * b.dot(b)).cross(n) / (2.0 * n.dot(n));
        let centre = m + to;
        // from `p` by `m` to `q` is the way round `n` turned about
        let frame = Frame::new(centre, -n, p - centre)?;
        let r = Length::from_mm(p.distance(centre));
        let circle = Circle::new(frame, r, Sense::Forward).ok()?;
        let mut arc = Self {
            curve: Curve::Circle(circle),
            over: Extent1d::new(0.0, 1.0)?,
            across: n.normalized()?.as_vec(),
        };
        arc.over = Extent1d::new(0.0, arc.at(q))?;
        Some(arc)
    }

    /// How far the stretch `over` reaches along `way` from `o`, least and most: where it turns back
    /// between its ends by `more`, as no edge that only passes there may be taken to be past it.
    fn reach(&self, over: Extent1d, o: Point3, way: Vec3, more: f64) -> [f64; 2] {
        let of = |t: f64| (self.curve.point(t) - o).dot(way);
        let (a, b) = (of(over.min()), of(over.max()));
        let (mut lo, mut hi) = (a.min(b), a.max(b));
        let turns = match &self.curve {
            Curve::Circle(c) => {
                let v = c.frame().dir_to_local(way);
                let turn = fmath::atan2(v.y, v.x);
                vec![turn - PI, turn, turn + PI, turn + TAU]
            }
            Curve::Hyperbola(h) => {
                // `a cosh t + b sinh t` along `way` turns where `tanh t = -b / a`
                let v = h.frame().dir_to_local(way);
                let (a, b) = (
                    h.semi_x().mm() * v.x,
                    h.semi_y().mm() * v.y * h.sense().sign(),
                );
                vec![fmath::atanh(-b / a)]
            }
            _ => Vec::new(),
        };
        for t in turns {
            if t > over.min() && t < over.max() {
                lo = lo.min(of(t) - more);
                hi = hi.max(of(t) + more);
            }
        }
        [lo, hi]
    }

    /// The parameter of the curve's point nearest `p`, a circle's from half a turn before its start.
    fn at(&self, p: Point3) -> f64 {
        match &self.curve {
            Curve::Circle(c) => {
                let v = c.frame().to_local(p);
                fmath::atan2(v.y, v.x)
            }
            Curve::Hyperbola(h) => h.invert(p, None).foot().at,
            curve => {
                let (o, d) = (curve.point(0.0), curve.point(1.0) - curve.point(0.0));
                (p - o).dot(d) / d.dot(d)
            }
        }
    }
}

/// Writes `legs` into the face `f`: cuts the seams they cross, and the loops along them. `false` where a
/// piece has no proved image on the surface or no one place in the loops; `draft` is then not whole.
fn lay(
    draft: &mut Draft,
    f: FaceId,
    legs: &[Leg],
    cuts: &mut Cuts,
    (doc, proofs): (Document, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let surface = draft.face(f).ok_or_else(defect)?.surface().clone();
    let zone = doc.resolution().zone().mm();
    let mut on: BTreeMap<EdgeId, Vec<f64>> = BTreeMap::new();
    for x in legs.iter().flat_map(|l| l.ends) {
        if let Place::On(e, t) = x {
            on.entry(e).or_default().push(t);
        }
    }
    let mut met: Vec<(Place, VertexId)> = Vec::new();
    for (e, mut ts) in on {
        ts.sort_by(f64::total_cmp);
        ts.dedup();
        pay(
            draft.face(f).ok_or_else(defect)?.uses().count(),
            budget,
            stop,
        )?;
        let made = draft.split_edge_at(e, &ts).map_err(|_| defect())?;
        met.extend(ts.iter().zip(made).map(|(&t, (v, _))| (Place::On(e, t), v)));
    }
    let vertex = |x: Place| match x {
        Place::At(v) => Ok(v),
        on @ Place::On(..) => met
            .iter()
            .find(|(y, _)| *y == on)
            .map(|&(_, v)| v)
            .ok_or_else(defect),
    };
    let (mut new, mut own) = (Vec::new(), Vec::new());
    for leg in legs {
        let (curve, mut interval) = match &leg.on {
            Ok(e) => {
                own.push(*e);
                continue;
            }
            Err((curve, over)) => (curve.clone(), *over),
        };
        let ends = [vertex(leg.ends[0])?, vertex(leg.ends[1])?];
        let add = |draft: &mut Draft, interval: Extent1d| {
            let curve = curve.clone();
            let edge = EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends);
            draft.add_edge(edge).map_err(|_| defect())
        };
        let (mut e, mut whole) = (add(draft, interval)?, true);
        let (mut written, fits) = loop {
            let there = [vec![(e, Sense::Forward), (e, Sense::Reversed)]];
            match draft.fitted_loops(&surface, &there, &[], &doc, proofs, budget, stop) {
                Ok(x) => break x,
                Err(PcurveWriteError::Fit { cause, .. }) => match cause {
                    FitCause::Exhausted(x) => return Err(BooleanError::of_budget(x)),
                    FitCause::Stopped => return Err(BooleanError::Cancelled),
                    _ => return Ok(false),
                },
                // it runs a rounding past the pole it ends at: it ends there, once
                Err(PcurveWriteError::CrossesPole { at, .. }) if whole => {
                    whole = false;
                    let Some(short) = ended(&curve, interval, at, zone) else {
                        return Ok(false);
                    };
                    draft.remove_edge(e).ok_or_else(defect)?;
                    interval = short;
                    e = add(draft, interval)?;
                }
                Err(_) => return Ok(false),
            }
        };
        new.push(e);
        if !fits.iter().all(|u| u.proved && u.raise.is_none()) {
            return Ok(false);
        }
        let uses = written.pop().ok_or_else(defect)?.uses;
        let Ok([out, back]) = <[EdgeUse; 2]>::try_from(uses) else {
            return Err(defect());
        };
        if !insert(draft, f, &surface, [out, back], doc, budget, stop)? {
            return Ok(false);
        }
    }
    cuts.new.extend(new);
    cuts.own.extend(own);
    Ok(true)
}

/// `over` of `curve` as far as `at`, a place within `zone` of one end of it. `None` where there is no such
/// shorter stretch.
fn ended(curve: &Curve, over: Extent1d, at: f64, zone: f64) -> Option<Extent1d> {
    let near = |t: f64| curve.point(t).distance(curve.point(at)) <= zone;
    let short = match (near(over.min()), near(over.max())) {
        (true, false) => Extent1d::new(at, over.max()),
        (false, true) => Extent1d::new(over.min(), at),
        _ => None,
    };
    short.filter(|x| x.length() < over.length())
}

/// Cuts the loops of `f` along a new edge, `out` its use from its start and `back` the one from its end:
/// one loop that passes both ends is two, and two loops are one. `false` where an end has no one corner of
/// the face that the edge leaves into, both with the edge's image at one place.
fn insert(
    draft: &mut Draft,
    f: FaceId,
    surface: &Surface,
    [mut out, mut back]: [EdgeUse; 2],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let ends = draft.edge(out.edge).ok_or_else(defect)?.ends();
    let mut pole = [false; 2];
    for ((v, u), pole) in ends.into_iter().zip([&out, &back]).zip(&mut pole) {
        match open_pole(draft, f, surface, v, use_end(u, false), budget, stop)? {
            Some(at) => *pole = at,
            None => return Ok(false),
        }
    }
    let loops = &draft.face(f).ok_or_else(defect)?.record().loops;
    pay(loops.iter().map(|l| l.uses.len()).sum(), budget, stop)?;
    // the uses that arrive at an end in a corner that `u` leaves into, and how far `u` moves there
    let zone = doc.resolution().zone().mm();
    let corners = |v: VertexId, u: &EdgeUse, pole: bool| -> Result<Vec<Corner>, BooleanError> {
        let mut found = Vec::new();
        for (l, lp) in loops.iter().enumerate() {
            for (i, x) in lp.uses.iter().enumerate() {
                let g = draft.edge(x.edge).ok_or_else(defect)?.geometry();
                if g.end(x.sense) != v {
                    continue;
                }
                let (want, got) = (use_end(x, true), use_end(u, false));
                if let Some(by) = periods_between(surface, [want, got], pole, zone)
                    && corner_takes(loops, (l, i), u)
                {
                    found.push(((l, i), by));
                }
            }
        }
        Ok(found)
    };
    let (from, to) = (
        corners(ends[0], &out, pole[0])?,
        corners(ends[1], &back, pole[1])?,
    );
    let mut both = (from.iter())
        .flat_map(|a| to.iter().map(move |b| (a, b)))
        .filter(|(a, b)| a.1 == b.1);
    let (Some((&((l, p), by), &((k, q), _))), None) = (both.next(), both.next()) else {
        return Ok(false);
    };
    for u in [&mut out, &mut back] {
        if by != [0.0, 0.0] && move_use(surface, u, by).is_none() {
            return Ok(false);
        }
    }
    let mut loops = loops.clone();
    let first = loops.get_mut(l).ok_or_else(defect)?;
    let turn = first.uses.len();
    // from the one end round
    first.uses.rotate_left((p + 1) % turn);
    if l == k {
        let mut rest = first.uses.split_off((q + turn - p - 1) % turn + 1);
        first.uses.push(back);
        rest.push(out);
        loops.push(LoopRecord::new(rest));
    } else {
        let mut other = core::mem::take(&mut loops.get_mut(k).ok_or_else(defect)?.uses);
        let turn = other.len();
        other.rotate_left((q + 1) % turn);
        let first = loops.get_mut(l).ok_or_else(defect)?;
        first.uses.push(out);
        first.uses.append(&mut other);
        first.uses.push(back);
        loops.remove(k);
    }
    draft.edit_face(f, |r| r.loops = loops).ok_or_else(defect)?;
    Ok(true)
}

/// The use `(loop, position)` that arrives at a corner, and the whole periods to it.
type Corner = ((usize, usize), [f64; 2]);

/// How many whole periods `got` is moved by to lie at `want`, both images of one vertex within `zone`: a
/// closed net's two sides are not one place, nor are two meridians at a `pole`.
fn periods_between(
    surface: &Surface,
    [want, got]: [Point2; 2],
    pole: bool,
    zone: f64,
) -> Option<[f64; 2]> {
    let domain = surface.domain();
    let whole = |d: f64, t: Option<f64>| t.map_or(0.0, |t| (d / t).round());
    let (d, tu, tv) = (want - got, domain.u.period(), domain.v.period());
    let by = [whole(d.x, tu), whole(d.y, tv)];
    let x = d.x - by[0] * tu.unwrap_or(0.0);
    let y = d.y - by[1] * tv.unwrap_or(0.0);
    let here = if pole {
        x.abs() <= SAME_UV && y.abs() <= SAME_UV
    } else {
        let between = Point2::new(want.x - 0.5 * x, want.y - 0.5 * y);
        surface.point(between).distance(surface.point(want)) <= 4.0 * zone
    };
    here.then_some(by)
}

/// Where `v` is a pole of `f`, parts the face's pass along it where an edge leaves at `uv`, so that a corner
/// is there. Whether it is a pole; `None` where no one pass holds the place inside it.
fn open_pole(
    draft: &mut Draft,
    f: FaceId,
    surface: &Surface,
    v: VertexId,
    uv: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BooleanError> {
    let rec = draft.face(f).ok_or_else(defect)?.record();
    pay(rec.loops.iter().map(|l| l.uses.len()).sum(), budget, stop)?;
    let mut seen = BTreeSet::new();
    let mut passes = Vec::new();
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let mut is_pole = false;
    for (l, lp) in rec.loops.iter().enumerate() {
        for (i, u) in lp.uses.iter().enumerate() {
            let g = draft.edge(u.edge).ok_or_else(defect)?.geometry();
            if !matches!(g.shape, EdgeShape::Collapsed) {
                continue;
            }
            seen.insert((u.edge, u.sense == Sense::Forward));
            if g.ends[0] != v || matches!(u.geom, UseGeom::Point(_)) {
                continue;
            }
            is_pole = true;
            let (a, b) = (use_end(u, false), use_end(u, true));
            // the pole's line runs along one parameter
            let along_u = (b.x - a.x).abs() >= (b.y - a.y).abs();
            let (lo, hi, at, period) = if along_u {
                (a.x.min(b.x), a.x.max(b.x), uv.x, periods[0])
            } else {
                (a.y.min(b.y), a.y.max(b.y), uv.y, periods[1])
            };
            let at = period.map_or(at, |t| at + t * ((lo - at) / t).ceil());
            if at > lo + SAME_UV && at < hi - SAME_UV {
                let x = if along_u {
                    Point2::new(at, a.y)
                } else {
                    Point2::new(a.x, at)
                };
                passes.push(((l, i), u.clone(), [a, x, b]));
            }
        }
    }
    if !is_pole {
        return Ok(Some(false));
    }
    let Ok([((l, i), u, [a, x, b])]) = <[_; 1]>::try_from(passes) else {
        return Ok(None);
    };
    let again = pole_use(draft, &mut seen, u.edge, u.sense)?;
    let pass = |e: EdgeId, from: Point2, to: Point2| {
        let geom = pole_segment(from, to, u.sense, e).map_err(|_| defect())?;
        Ok::<_, BooleanError>(EdgeUse::new(e, u.sense, geom))
    };
    let parts = [pass(u.edge, a, x)?, pass(again, x, b)?];
    draft
        .edit_face(f, |r| {
            if let Some(lp) = r.loops.get_mut(l) {
                lp.uses.splice(i..=i, parts);
            }
        })
        .ok_or_else(defect)?;
    Ok(Some(true))
}
