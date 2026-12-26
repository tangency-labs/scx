// Written for solidcorex. Apache-2.0.
//! Taking a bare slit out of a face (rows `PF3770`, `PF3771`).
//!
//! A face may use an edge twice, once each way, with pcurves naming one place of its
//! surface: the face lies on both sides of the edge in space, and the edge is a cut into it
//! (scx-check's `Finding::Slit`). Where another face also uses the edge, that is a line the
//! body touches itself along, held by right. Where no other face does (the faces that met
//! the line were removed: a part leaving its neighbour lump, a union filling the faces a
//! wall stood on a floor with), the face runs on across the line and the edge bounds
//! nothing: [`Draft::take_out_slits`] takes it out, the points the face covers unchanged.
//!
//! A slit's two uses part the loop holding them in two runs: the run between them and the
//! rest. Where one run runs out and back alone (every edge in it used in it once each way at
//! one place: a spur, or nothing), the loop keeps the other run and the out-and-back run becomes a loop
//! of its own (a contact edge the spur led to, still used by another face) or goes (empty).
//! Where both runs enclose something (a cut joining a loop to a hole, as a sheet stitched to
//! itself along a cut leaves it), the runs' signed areas in uv say which is which: on a loop
//! counter-clockwise about the natural normal (an outer loop) the counter-clockwise run stays
//! the loop and the clockwise one becomes a hole; on a clockwise loop (a hole) two clockwise
//! runs are two holes. Where a sign does not show, or the signs say anything else (a cut between
//! two outer loops), the slit is left and the check names it. On a surface that closes on
//! itself, a run that closes clear of the poles, clockwise, is a hole whatever the other run
//! passes (`kept_by_area`).

use core::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use scx_num::domain::ParamDomain;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs_surface::Collapse;
use scx_surface::Surface;

use crate::boundary::loop_signs;
use crate::check::reach_over;
use crate::draft::Draft;
use crate::id::{EdgeId, FaceId};
use crate::record::{EdgeShape, EdgeUse, FaceRecord, LoopRecord, UseGeom};
use crate::tables::Tables;
use crate::view::{Edge, Stage};

/// Whether face `f` uses edge `e` twice, in opposite senses, with pcurves at one place of
/// its surface at the edge's middle: under half the surface's wrap apart along both
/// directions (its period, the width of a domain with two ends), so not a seam.
pub(crate) fn slit_in(t: &Tables, f: FaceId, e: EdgeId) -> bool {
    let (Some(face), Some(edge)) = (t.faces.get(f), t.edges.get(e)) else {
        return false;
    };
    if !matches!(edge.shape, EdgeShape::Curve { .. }) {
        return false;
    }
    let uses: Vec<_> = face
        .loops
        .iter()
        .flat_map(|l| &l.uses)
        .filter(|u| u.edge == e)
        .collect();
    let [a, b] = uses.as_slice() else {
        return false;
    };
    a.sense != b.sense && one_place(face, a, b)
}

/// Whether two uses of one edge by the face `rec` have pcurves at one place of its surface at
/// the edge's middle ([`under_half_a_wrap`]).
fn one_place(rec: &FaceRecord, a: &EdgeUse, b: &EdgeUse) -> bool {
    places(a, b).is_some_and(|[p, q]| under_half_a_wrap(&rec.surface, q - p))
}

/// Where the pcurves of two uses of one edge are at one parameter of the edge, the middle of
/// what both cover; `None` where one has no pcurve or they cover nothing in common.
pub(crate) fn places(a: &EdgeUse, b: &EdgeUse) -> Option<[Point2; 2]> {
    let (
        UseGeom::Pcurve {
            curve: ca,
            interval: ia,
        },
        UseGeom::Pcurve {
            curve: cb,
            interval: ib,
        },
    ) = (&a.geom, &b.geom)
    else {
        return None;
    };
    let s = ia.intersect(*ib)?.mid();
    Some([ca.point(s), cb.point(s)])
}

/// Whether a step `d` of the parameters is under half `surface`'s wrap along both directions
/// (its period, the width of a domain with two ends). A seam's two uses are a whole wrap apart.
pub(crate) fn under_half_a_wrap(surface: &Surface, d: Vec2) -> bool {
    let dom = surface.domain();
    let wrap = |p: ParamDomain| match p {
        ParamDomain::Periodic { period, .. } => period,
        ParamDomain::Bounded(x) => x.length(),
        _ => f64::INFINITY,
    };
    d.x.abs() < 0.5 * wrap(dom.u) && d.y.abs() < 0.5 * wrap(dom.v)
}

/// What a face's uses are held to: the body's records and its coincidence distance.
pub(crate) struct Held<'a> {
    pub(crate) t: &'a Tables,
    pub(crate) zone: Length,
}

impl Held<'_> {
    /// How far the end (`last`) or start of a use, in its own sense, may lift from the point of
    /// the vertex it stands at: its record's reach, its edge's and the vertex's, each at least
    /// the zone (the check's own budget of a use's end).
    fn end(&self, u: &EdgeUse, last: bool) -> f64 {
        let edge = self.t.edges.get(u.edge);
        let vertex = edge.and_then(|e| {
            let v = if last {
                e.end(u.sense)
            } else {
                e.start(u.sense)
            };
            self.t.vertices.get(v)
        });
        [
            u.bound.as_ref(),
            edge.and_then(|e| e.accuracy.as_ref()),
            vertex.and_then(|v| v.accuracy.as_ref()),
        ]
        .into_iter()
        .map(|r| reach_over(r, self.zone))
        .sum()
    }

    /// The budget of the joint from `a`'s end to `b`'s start, both ends' summed: within it of a
    /// pole the check reads the joint as at the pole. It covers either end alone, and a pole
    /// that stands off the joint's vertex by the vertex's own record.
    fn joint(&self, a: &EdgeUse, b: &EdgeUse) -> f64 {
        self.end(a, true) + self.end(b, false)
    }
}

/// Face `rec`'s loops with every edge of `slits` taken out (module docs), or `None` where one
/// of them cannot come out whole (neither run between its uses runs out and back, and their
/// areas do not say which is the outer): the face is then left as it is, all its slits with
/// it, for the check to name. So an edge is never removed while its face still uses it.
/// `held` says how far a use's end may stand off a pole it ends at.
pub(crate) fn without(
    rec: &FaceRecord,
    slits: &BTreeSet<EdgeId>,
    held: &Held<'_>,
) -> Option<Vec<LoopRecord>> {
    let mut loops = rec.loops.clone();
    split_out(rec, &mut loops, slits, held);
    let left = |e: EdgeId| loops.iter().flat_map(|l| &l.uses).any(|u| u.edge == e);
    (!slits.iter().any(|&e| left(e))).then_some(loops)
}

/// Takes the uses of the edges in `slits` out of `loops` (of face `rec`) where the runs
/// between them part (module docs); a loop left empty goes, a run split off is appended. The
/// order of the loops kept is unchanged, so an outer loop stays first.
fn split_out(
    rec: &FaceRecord,
    loops: &mut Vec<LoopRecord>,
    slits: &BTreeSet<EdgeId>,
    held: &Held<'_>,
) {
    let mut k = 0;
    while k < loops.len() {
        let Some(l) = loops.get_mut(k) else {
            break;
        };
        match split_one(rec, &mut l.uses, slits, held) {
            Some(run) if !run.is_empty() => loops.push(LoopRecord::new(run)),
            Some(_) => {}
            None => k += 1,
        }
    }
    loops.retain(|l| !l.uses.is_empty());
}

/// Which of a slit's two runs a loop of face `rec` keeps, where neither runs out and back: by
/// the signs of the loop's and the runs' areas (module docs), `Some(true)` for `inner`,
/// `Some(false)` for `outer`, `None` where they do not say. On a surface with a periodic
/// direction (a cylinder, cone, sphere or torus) a run that goes round the wrap, or that is
/// written a period apart where it crosses the seam, has a sign in uv that does not tell an
/// outer loop from a hole. There all three must close in uv, clear of the poles
/// ([`closes_in_uv`]): the loop closing puts its runs and the slit in one unrolled copy of the
/// surface, a plane, and the plane's reading holds.
///
/// Where one run alone closes, clockwise, it is a hole and the other run stays the loop, whatever
/// that one passes: the closed run bounds a disc of the unrolled surface on its right, clear of
/// the poles, and the face lies on its left, so outside the disc, as do the slit, which runs in
/// the face, and the other run at the slit's far end. A closed run counter-clockwise beside one
/// that does not close says nothing.
fn kept_by_area(
    rec: &FaceRecord,
    whole: &[EdgeUse],
    inner: &[EdgeUse],
    outer: &[EdgeUse],
    held: &Held<'_>,
) -> Option<bool> {
    let dom = rec.surface.domain();
    let wraps = [period(dom.u), period(dom.v)];
    if wraps.iter().any(Option::is_some) {
        let closes = |run| closes_in_uv(&rec.surface, run, wraps, held);
        let hole = |run| loop_signs(rec, &[run]) == [Some(Ordering::Less)];
        match (closes(inner), closes(outer)) {
            (true, true) if closes(whole) => {}
            (true, false) => return hole(inner).then_some(false),
            (false, true) => return hole(outer).then_some(true),
            _ => return None,
        }
    }
    let signs = loop_signs(rec, &[whole, inner, outer]);
    match signs.as_slice() {
        [
            Some(Ordering::Greater),
            Some(Ordering::Greater),
            Some(Ordering::Less),
        ] => Some(true),
        [
            Some(Ordering::Greater),
            Some(Ordering::Less),
            Some(Ordering::Greater),
        ]
        | [
            Some(Ordering::Less),
            Some(Ordering::Less),
            Some(Ordering::Less),
        ] => Some(false),
        _ => None,
    }
}

/// The period of a parameter's domain, where it has one.
const fn period(p: ParamDomain) -> Option<f64> {
    match p {
        ParamDomain::Periodic { period, .. } => Some(period),
        _ => None,
    }
}

/// Whether the cyclic `run` lies in one unrolled copy of a surface of periods `wraps` along
/// `u` and `v`: each use starts in uv where the one before it ends, nowhere nearer to another
/// period's copy of that place. A run through a pole does not, whether the pole's own use is
/// there (a [`UseGeom::Point`]) or two uses only end at it (two meridians, however few degrees
/// apart; [`at_pole`]): the pole is a whole side of the unrolled surface, and which part of it
/// the run bounds is not in its uses. No other pole can lie inside a run that closes, poles
/// being on the domain's rim.
fn closes_in_uv(
    surface: &Surface,
    run: &[EdgeUse],
    wraps: [Option<f64>; 2],
    held: &Held<'_>,
) -> bool {
    let near = |d: f64, wrap: Option<f64>| wrap.is_none_or(|w| d.abs() < 0.5 * w);
    run.iter().zip(run.iter().cycle().skip(1)).all(|(a, b)| {
        let (Some(p), Some(q)) = (uv_end(a, true), uv_end(b, false)) else {
            return false;
        };
        near(q.x - p.x, wraps[0])
            && near(q.y - p.y, wraps[1])
            && ![p, q]
                .into_iter()
                .any(|x| at_pole(surface, x, held.joint(a, b)))
    })
}

/// Whether `surface` runs together within `within` of its point at `uv`. A place where that is
/// not told is taken for one.
///
/// A circle about a pole no farther than `within` off it has at most twice that for its
/// diameter, which [`Surface::collapse`] reads. A net's line about its pole need not be round (a
/// flat cone's runs far from the apex on both sides of a point close to it), so a collapsed
/// side of the domain is also held to `within` itself.
fn at_pole(surface: &Surface, uv: Point2, within: f64) -> bool {
    let dom = surface.domain();
    // a net's lines are read over its knots, so the place in its first period
    let home = |p: ParamDomain, t: f64| match (p.period(), p.turns(t)) {
        (Some(w), Some(k)) => t - k * w,
        _ => t,
    };
    let at = Point2::new(home(dom.u, uv.x), home(dom.v, uv.y));
    let collapsed = |p: Point2| surface.collapse(p, 2.0 * within) != Ok(Collapse::Neither);
    let sides = |p: ParamDomain| match p {
        ParamDomain::Bounded(x) => [Some(x.min()), Some(x.max())],
        _ => [None; 2],
    };
    let lift = surface.point(at);
    let near = |p: Point2| (surface.point(p) - lift).length() <= within && collapsed(p);
    collapsed(at)
        || sides(dom.u)
            .into_iter()
            .flatten()
            .any(|u| near(Point2::new(u, at.y)))
        || sides(dom.v)
            .into_iter()
            .flatten()
            .any(|v| near(Point2::new(at.x, v)))
}

/// Where a use ends in uv (`last`) or starts, in its own sense; `None` for a point's.
fn uv_end(u: &EdgeUse, last: bool) -> Option<Point2> {
    match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            let high = last == (u.sense == Sense::Forward);
            Some(curve.point(if high { interval.max() } else { interval.min() }))
        }
        UseGeom::Point(_) => None,
    }
}

/// Takes one slit out of the loop `uses` (cyclic) of face `rec`: `None` where none could be;
/// else the run it split off (empty where the two uses lay side by side).
fn split_one(
    rec: &FaceRecord,
    uses: &mut Vec<EdgeUse>,
    slits: &BTreeSet<EdgeId>,
    held: &Held<'_>,
) -> Option<Vec<EdgeUse>> {
    for (i, a) in uses.iter().enumerate() {
        if !slits.contains(&a.edge) {
            continue;
        }
        let Some(j) = (i + 1..uses.len()).find(|&j| uses.get(j).is_some_and(|b| b.edge == a.edge))
        else {
            continue;
        };
        if uses.get(j).is_some_and(|b| b.sense == a.sense) {
            continue;
        }
        let inner: Vec<EdgeUse> = uses.get(i + 1..j)?.to_vec();
        let outer: Vec<EdgeUse> = uses
            .get(j + 1..)?
            .iter()
            .chain(uses.get(..i)?)
            .cloned()
            .collect();
        let (keep, run) = if out_and_back(rec, &inner) {
            (outer, inner)
        } else if out_and_back(rec, &outer) {
            (inner, outer)
        } else {
            match kept_by_area(rec, uses, &inner, &outer, held) {
                Some(true) => (inner, outer),
                Some(false) => (outer, inner),
                None => continue,
            }
        };
        *uses = keep;
        return Some(run);
    }
    None
}

/// Whether every edge in `run`, of face `rec`, is used in it once each way at one place
/// ([`one_place`]). A torus's wall whole, cut open along its seams, uses each seam once each
/// way too, but a period apart: that run is the face's outer loop, not a spur.
fn out_and_back(rec: &FaceRecord, run: &[EdgeUse]) -> bool {
    let mut by_edge: BTreeMap<EdgeId, Vec<&EdgeUse>> = BTreeMap::new();
    for u in run {
        by_edge.entry(u.edge).or_default().push(u);
    }
    by_edge
        .values()
        .all(|l| matches!(l.as_slice(), [a, b] if a.sense != b.sense && one_place(rec, a, b)))
}

impl<S: Stage> Edge<'_, S> {
    /// Whether one face alone uses this edge, twice, as a slit (module docs): the edges
    /// [`Draft::take_out_slits`] takes out where the face's loops allow it.
    #[must_use]
    pub fn is_bare_slit(self) -> bool {
        let mut fins = self.fins();
        let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
            return false;
        };
        a.face == b.face && slit_in(self.at.t, a.face, self.id())
    }
}

impl Draft {
    /// Takes out of their face each edge of `edges` that one face alone uses, twice, as a
    /// slit (module docs), where the face's loops let all its slits go whole ([`without`]);
    /// such an edge is then removed. Returns the edges removed, in id order; their ends stay,
    /// for the caller's cleanup. A face is written only where its slits go. `zone` is the
    /// document's coincidence distance.
    pub fn take_out_slits(
        &mut self,
        edges: impl IntoIterator<Item = EdgeId>,
        zone: Length,
    ) -> Vec<EdgeId> {
        let mut by_face: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
        for e in edges {
            let Some(adj) = self.tables().adjacency.get(e) else {
                continue;
            };
            if let [a, b] = adj.fins.as_slice()
                && a.face == b.face
                && slit_in(self.tables(), a.face, e)
            {
                by_face.entry(a.face).or_default().insert(e);
            }
        }
        let mut gone = Vec::new();
        for (f, slits) in by_face {
            let Some(rec) = self.tables().faces.get(f) else {
                continue;
            };
            let held = Held {
                t: self.tables(),
                zone,
            };
            let Some(loops) = without(rec, &slits, &held) else {
                continue;
            };
            if let Some(face) = self.face_mut(f) {
                face.loops = loops;
                gone.extend(slits);
            }
        }
        gone.sort_unstable();
        for &e in &gone {
            self.remove_edge(e);
        }
        gone
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::{Curve2, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Vec2;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface};

    use crate::id::ShellId;
    use crate::record::VertexRecord;

    use super::*;

    /// The default zone, in mm.
    const ZONE: f64 = 1e-5;

    /// [`without`] in a body with no records.
    fn taken(rec: &FaceRecord, slits: &BTreeSet<EdgeId>) -> Option<Vec<LoopRecord>> {
        taken_in(&Draft::new(), rec, slits)
    }

    /// [`without`] by the records of `d`.
    fn taken_in(d: &Draft, rec: &FaceRecord, slits: &BTreeSet<EdgeId>) -> Option<Vec<LoopRecord>> {
        let held = Held {
            t: d.tables(),
            zone: Length::from_mm(ZONE),
        };
        without(rec, slits, &held)
    }

    /// One turn of [`cylinder`]'s `u`, a length: round a circle of radius 2.
    const ROUND: f64 = 2.0 * core::f64::consts::TAU;

    /// A face of `loops` on the plane `z = 0`.
    fn face(loops: Vec<LoopRecord>) -> FaceRecord {
        let s = ShellId::from_raw(0);
        FaceRecord::new(Surface::Plane(Plane::new(Frame::WORLD)), [s, s], loops)
    }

    /// A use of edge `e` running from `a` to `b` in uv: the edge's pcurve runs its own way,
    /// `a` to `b` where `forward`, `b` to `a` where not.
    fn seg(e: u32, a: (f64, f64), b: (f64, f64), forward: bool) -> EdgeUse {
        let (from, to) = if forward { (a, b) } else { (b, a) };
        let line = Line2::new(
            Point2::new(from.0, from.1),
            Vec2::new(to.0 - from.0, to.1 - from.1),
        )
        .unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let sense = if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        EdgeUse::new(EdgeId::from_raw(e), sense, geom)
    }

    /// A use of edge `e` (a stand-in pcurve on one line: no run's area shows, so `without`
    /// reads ids and senses only).
    fn u(e: u32, forward: bool) -> EdgeUse {
        let line = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let sense = if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        EdgeUse::new(EdgeId::from_raw(e), sense, geom)
    }

    fn ids(loops: &[LoopRecord]) -> Vec<Vec<(u32, bool)>> {
        loops
            .iter()
            .map(|l| {
                l.uses
                    .iter()
                    .map(|x| (x.edge.raw(), x.sense == Sense::Forward))
                    .collect()
            })
            .collect()
    }

    fn slits(e: &[u32]) -> BTreeSet<EdgeId> {
        e.iter().map(|&e| EdgeId::from_raw(e)).collect()
    }

    /// A slit whose uses part a spur off the loop: the loop keeps the rest, the spur
    /// (`[t+, t-]`, a contact edge another face uses) becomes its own loop (PF3771).
    #[test]
    fn a_slit_leading_to_a_spur_leaves_the_spur_its_own_loop() {
        let l = LoopRecord::new(vec![
            u(1, true),
            u(2, true),
            u(9, true),
            u(3, true),
            u(3, false),
            u(9, false),
        ]);
        let got = taken(&face(vec![l]), &slits(&[9])).unwrap();
        assert_eq!(
            ids(&got),
            vec![vec![(1, true), (2, true)], vec![(3, true), (3, false)]]
        );
    }

    /// A slit whose two runs both enclose something but whose areas do not show is not taken
    /// out, and with it every other slit of the face: no edge goes while the face still uses
    /// it (slit review of PF3770: the take-out once removed such an edge, its uses kept).
    #[test]
    fn a_slit_joining_two_runs_whose_areas_do_not_show_stays_and_keeps_the_face_whole() {
        let l = LoopRecord::new(vec![
            u(1, true),
            u(9, true),
            u(2, true),
            u(4, true),
            u(9, false),
            u(3, true),
            u(8, true),
            u(8, false),
        ]);
        let f = face(vec![l]);
        assert!(taken(&f, &slits(&[9])).is_none());
        // 8 alone would come out (side by side), but not while 9 stays
        assert!(taken(&f, &slits(&[8, 9])).is_none());
        let got = taken(&f, &slits(&[8])).unwrap();
        assert_eq!(
            ids(&got),
            vec![vec![
                (1, true),
                (9, true),
                (2, true),
                (4, true),
                (9, false),
                (3, true)
            ]]
        );
    }

    /// A cut (edge 9) from a square's outer side (edges 1-5) to a square hole (edges 11-15),
    /// used once each way, as a sheet sewn to itself along a cut leaves it, in uv on `surface`,
    /// `u` scaled by `scale` and the hole's far side `shift` further along it.
    fn cut_to_a_hole(surface: Surface, scale: f64, shift: f64) -> FaceRecord {
        let outer = [
            (10.0, 5.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (0.0, 0.0),
            (10.0, 0.0),
        ];
        let hole = [(7.0, 5.0), (7.0, 3.0), (3.0, 3.0), (3.0, 7.0), (7.0, 7.0)];
        let at = |e: u32, a: (f64, f64), b: (f64, f64), forward: bool| {
            let on = |x: f64| scale * x + if e == 13 { shift } else { 0.0 };
            seg(e, (on(a.0), a.1), (on(b.0), b.1), forward)
        };
        let ring = |e0: u32, pts: &[(f64, f64)]| -> Vec<EdgeUse> {
            (0..pts.len())
                .map(|i| (e0 + i as u32, pts[i], pts[(i + 1) % pts.len()]))
                .map(|(e, a, b)| at(e, a, b, true))
                .collect()
        };
        let mut uses = ring(1, &outer);
        uses.push(at(9, (10.0, 5.0), (7.0, 5.0), true));
        uses.extend(ring(11, &hole));
        uses.push(at(9, (7.0, 5.0), (10.0, 5.0), false));
        let s = ShellId::from_raw(0);
        FaceRecord::new(surface, [s, s], vec![LoopRecord::new(uses)])
    }

    /// The cut to a hole on a plane: the loop counter-clockwise, the run round the outside
    /// too and the run round the hole clockwise, so the loop keeps the outside and the hole
    /// becomes its own loop, the cut gone.
    #[test]
    fn a_cut_from_the_outside_to_a_hole_parts_them_by_their_areas() {
        let f = cut_to_a_hole(Surface::Plane(Plane::new(Frame::WORLD)), 1.0, 0.0);
        let got = taken(&f, &slits(&[9])).unwrap();
        let fwd = |e: &[u32]| e.iter().map(|&e| (e, true)).collect::<Vec<_>>();
        assert_eq!(
            ids(&got),
            vec![fwd(&[1, 2, 3, 4, 5]), fwd(&[11, 12, 13, 14, 15])]
        );
    }

    /// The cylinder of radius 2 about `z`: its `u` is a length, one turn of it [`ROUND`].
    fn cylinder() -> Surface {
        let r = Length::from_mm(2.0);
        Surface::Cylinder(scx_surface::Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap())
    }

    /// The same cut on a cylinder, both runs closed in uv well inside one turn (the uv a
    /// tenth of the plane's): parted as on the plane (PF6930, a bar's ridge touching a wall
    /// beside its rim).
    #[test]
    fn a_cut_to_a_hole_closed_in_uv_on_a_cylinder_parts_them_by_their_areas() {
        let got = taken(&cut_to_a_hole(cylinder(), 0.1, 0.0), &slits(&[9])).unwrap();
        let fwd = |e: &[u32]| e.iter().map(|&e| (e, true)).collect::<Vec<_>>();
        assert_eq!(
            ids(&got),
            vec![fwd(&[1, 2, 3, 4, 5]), fwd(&[11, 12, 13, 14, 15])]
        );
    }

    /// A hole's side written a period on, as where a run crosses the seam, keeps the cut: its
    /// sign in uv does not tell an outer loop from a hole (a torus wall holed across its seam
    /// once lost its hole's side this way; scx-boolean `pole_ball_union`).
    #[test]
    fn a_cut_to_a_hole_written_a_period_apart_is_left() {
        // the second's areas in uv have the signs of an outside and a hole: only the jump tells
        for (scale, shift) in [(0.1, ROUND), (1.0, -ROUND)] {
            let f = cut_to_a_hole(cylinder(), scale, shift);
            assert!(taken(&f, &slits(&[9])).is_none(), "{shift}");
        }
    }

    /// A sphere's cap cut from its rim to a hole, written up the seam, through the pole and
    /// down the seam a period on, whether the pole's use is there (its point closes no run) or the
    /// loop jumps the period at it: the run round the hole closes clear of the pole, clockwise, and
    /// becomes the hole (PF8449). Written the other way round it is no hole, and the cut stays.
    #[test]
    fn a_cut_in_a_cap_round_a_pole_parts_the_hole_that_closes() {
        let r = Length::from_mm(2.0);
        let ball = scx_surface::Sphere::new(Frame::WORLD, r, Sense::Forward).unwrap();
        // a sphere's `u` runs 0 to 1 round it, its `v` 0 to 1 from pole to pole
        let (t, top) = (1.0, 1.0);
        let clockwise = [(0.4, 0.7), (0.3, 0.7), (0.3, 0.8), (0.4, 0.8)];
        let counter = [(0.4, 0.7), (0.4, 0.8), (0.3, 0.8), (0.3, 0.7)];
        for (pole, hole) in [true, false]
            .map(|p| [(p, clockwise), (p, counter)])
            .concat()
        {
            let mut uses = vec![seg(1, (0.0, 0.5), (0.4, 0.5), true)];
            uses.push(seg(9, (0.4, 0.5), (0.4, 0.7), true));
            uses.extend((0..4).map(|i| seg(11 + i as u32, hole[i], hole[(i + 1) % 4], true)));
            uses.push(seg(9, (0.4, 0.7), (0.4, 0.5), false));
            uses.push(seg(2, (0.4, 0.5), (t, 0.5), true));
            uses.push(seg(3, (t, 0.5), (t, top), true));
            if pole {
                let at = UseGeom::Point(Point2::new(t, top));
                uses.push(EdgeUse::new(EdgeId::from_raw(4), Sense::Forward, at));
            }
            uses.push(seg(3, (0.0, top), (0.0, 0.5), false));
            let s = ShellId::from_raw(0);
            let loops = vec![LoopRecord::new(uses)];
            let f = FaceRecord::new(Surface::Sphere(ball), [s, s], loops);
            let got = taken(&f, &slits(&[9]));
            let edges = got.map(|l| ids(&l).into_iter().map(|l| l.len()).collect::<Vec<_>>());
            let parted = (hole == clockwise).then(|| vec![4 + usize::from(pole), 4]);
            assert_eq!(edges, parted, "pole {pole}");
        }
    }

    /// The same cut in a wedge of a cap on `surface`, from `v` 0.5 up two lines `us` of a turn
    /// round it to `v`, closed there by a line along `u` (edge 4) where `top`.
    fn cut_wedge(surface: Surface, us: [f64; 2], v: f64, top: bool) -> FaceRecord {
        let on = |x: f64| us[0] + x * (us[1] - us[0]);
        let (a, b, m, n) = (us[0], us[1], on(0.3), on(0.7));
        let hole = [(n, 0.7), (m, 0.7), (m, 0.8), (n, 0.8)];
        let mut uses = vec![seg(1, (a, 0.5), (n, 0.5), true)];
        uses.push(seg(9, (n, 0.5), (n, 0.7), true));
        uses.extend((0..4).map(|i| seg(11 + i as u32, hole[i], hole[(i + 1) % 4], true)));
        uses.push(seg(9, (n, 0.7), (n, 0.5), false));
        uses.push(seg(2, (n, 0.5), (b, 0.5), true));
        uses.push(seg(3, (b, 0.5), (b, v), true));
        if top {
            uses.push(seg(4, (b, v), (a, v), true));
        }
        uses.push(seg(5, (a, v), (a, 0.5), true));
        let s = ShellId::from_raw(0);
        FaceRecord::new(surface, [s, s], vec![LoopRecord::new(uses)])
    }

    /// Whether the wedge's outside run, as `rec` holds it, closes in uv clear of the pole
    /// ([`closes_in_uv`]), by the records of `d`.
    fn outside_closes(d: &Draft, rec: &FaceRecord) -> bool {
        let uses = rec.loops.iter().flat_map(|l| &l.uses);
        let outside: Vec<EdgeUse> = uses.filter(|u| u.edge.raw() < 9).cloned().collect();
        let dom = rec.surface.domain();
        let held = Held {
            t: d.tables(),
            zone: Length::from_mm(ZONE),
        };
        closes_in_uv(
            &rec.surface,
            &outside,
            [period(dom.u), period(dom.v)],
            &held,
        )
    }

    /// The sphere of radius 2 about the origin: near a pole `v` runs at `4 * sqrt(2)` mm, the
    /// end speed of a rational quarter circle over half a unit.
    fn ball() -> Surface {
        let r = Length::from_mm(2.0);
        Surface::Sphere(scx_surface::Sphere::new(Frame::WORLD, r, Sense::Forward).unwrap())
    }

    /// The same cut in a wedge of a cap, between two meridians 0.3 of a turn apart that meet at the
    /// pole with no use of it: under half a period, so no jump tells, and its outside does not
    /// close all the same (PF6930 review), also where the ends stand off the pole by less than their
    /// joint's budget, six zones with no record. Cut off below that it closes. The hole closes clear
    /// of the pole each time, clockwise, and is parted (PF8449).
    #[test]
    fn a_wedge_of_a_cap_closes_only_clear_of_the_pole_and_its_hole_is_parted() {
        // off the pole by 0; 5.7e-9; 1.41e-5, past the zone; 5.66e-5; 1.13e-4; and far
        for (v, closes) in [
            (1.0, false),
            (1.0 - 1e-9, false),
            (0.999_997_5, false),
            (0.999_99, false),
            (0.999_98, true),
            (0.9, true),
        ] {
            let f = cut_wedge(ball(), [0.0, 0.3], v, closes);
            assert_eq!(outside_closes(&Draft::new(), &f), closes, "up to {v}");
            let got = taken(&f, &slits(&[9]));
            assert_eq!(got.map(|l| l.len()), Some(2), "up to {v}");
        }
    }

    /// The wedge cut off 9.6e-4 mm below the pole: its outside closes with no record, and does not
    /// where one use that ends there, its edge or its vertex records 1e-3, for its end may then be
    /// the pole. The hole is parted each time.
    #[test]
    fn a_wedge_ending_within_its_records_of_the_pole_does_not_close() {
        let wide = || {
            let acc = scx_num::units::Accuracy::new(Length::from_mm(1e-3)).unwrap();
            let basis = scx_num::cert::Basis::Measured;
            Some(Arc::new(scx_num::cert::Recorded { acc, basis }))
        };
        for (what, closes) in [
            ("none", true),
            ("use", false),
            ("edge", false),
            ("vertex", false),
        ] {
            let mut rec = cut_wedge(ball(), [0.0, 0.3], 0.999_83, true);
            let mut d = Draft::new();
            let at = Point3::new(0.0, 0.0, 2.0);
            // edges 0 to 14, as the uses name them, 3 alone ending at `v`
            let [v, w] = [(); 2].map(|()| d.add_vertex(VertexRecord::new(at)).unwrap());
            for e in 0..15 {
                let ends = if e == 3 { [w, v] } else { [w, w] };
                d.add_edge_pending(ends).unwrap();
            }
            let e3 = EdgeId::from_raw(3);
            match what {
                "use" => {
                    let uses = rec.loops.iter_mut().flat_map(|l| &mut l.uses);
                    uses.filter(|u| u.edge == e3).for_each(|u| u.bound = wide());
                }
                "edge" => d.edge_mut(e3).unwrap().accuracy = wide(),
                "vertex" => d.vertex_mut(v).unwrap().accuracy = wide(),
                _ => {}
            }
            assert_eq!(outside_closes(&d, &rec), closes, "{what}");
            let got = taken_in(&d, &rec, &slits(&[9]));
            assert_eq!(got.map(|l| l.len()), Some(2), "{what}");
        }
    }

    /// The wedge on a flat cone's net, 20 by 2 at its rim and 1 high, about its narrow side: 6e-6
    /// short of the apex in `v` its ends lift within 4e-5 of it, while the line round the apex there
    /// is 2.4e-4 across. Its outside does not close; well below the apex it does. The hole is parted
    /// each time.
    #[test]
    fn a_wedge_of_a_flat_cone_net_closes_only_clear_of_the_apex() {
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let round = [
            (1., 0.),
            (1., 1.),
            (0., 1.),
            (-1., 1.),
            (-1., 0.),
            (-1., -1.),
            (0., -1.),
            (1., -1.),
            (1., 0.),
        ];
        let points = round
            .iter()
            .flat_map(|&(x, y)| [[20.0 * x, 2.0 * y, 0.0], [0.0, 0.0, 1.0]]);
        let weights = (0..9).flat_map(|i| [if i % 2 == 1 { h } else { 1.0 }; 2]);
        let u = vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.];
        let net = NurbsSurface::new(
            KnotVector::new(2, u).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(9, 2, points.collect()).unwrap(),
            Some(Net::new(9, 2, weights.collect()).unwrap()),
        )
        .unwrap()
        .with_periods();
        let cone = Surface::Nurbs(Arc::new(net));
        assert_eq!(cone.domain().u.period(), Some(1.0));
        for (v, closes) in [(1.0, false), (1.0 - 6e-6, false), (0.9, true)] {
            let f = cut_wedge(cone.clone(), [0.2, 0.3], v, closes);
            assert_eq!(outside_closes(&Draft::new(), &f), closes, "up to {v}");
            let got = taken(&f, &slits(&[9]));
            assert_eq!(got.map(|l| l.len()), Some(2), "up to {v}");
        }
    }

    /// A cut between a tube's two rims, each once round: neither run closes in uv, and the
    /// cut stays.
    #[test]
    fn a_cut_between_two_rims_round_a_cylinder_is_left() {
        let t = ROUND;
        let uses = vec![
            seg(1, (0.0, 0.0), (t, 0.0), true),
            seg(9, (0.0, 0.0), (0.0, 1.0), true),
            seg(2, (t, 1.0), (0.0, 1.0), true),
            seg(9, (0.0, 1.0), (0.0, 0.0), false),
        ];
        let s = ShellId::from_raw(0);
        let f = FaceRecord::new(cylinder(), [s, s], vec![LoopRecord::new(uses)]);
        assert!(taken(&f, &slits(&[9])).is_none());
    }

    /// A torus's wall whole, cut open along its two seams, with a hole a cut joins to one of
    /// them: the outer loop uses each seam once each way, a period apart, and is no spur. It
    /// stays the first loop, the hole after it.
    #[test]
    fn a_hole_cut_to_a_torus_s_seam_leaves_the_seams_the_first_loop() {
        let [r, tube] = [9.0, 3.0].map(Length::from_mm);
        let torus = scx_surface::Torus::new(Frame::WORLD, r, tube, Sense::Forward).unwrap();
        let t = 1.0; // a torus's `u` and `v` each run 0 to 1 round it
        let uses = vec![
            seg(1, (0.0, 0.0), (t, 0.0), true),
            seg(2, (t, 0.0), (t, 0.5), true),
            seg(9, (t, 0.5), (0.8, 0.5), true),
            seg(11, (0.8, 0.5), (0.6, 0.3), true),
            seg(12, (0.6, 0.3), (0.6, 0.7), true),
            seg(13, (0.6, 0.7), (0.8, 0.5), true),
            seg(9, (0.8, 0.5), (t, 0.5), false),
            seg(3, (t, 0.5), (t, t), true),
            seg(1, (t, t), (0.0, t), false),
            seg(3, (0.0, t), (0.0, 0.5), false),
            seg(2, (0.0, 0.5), (0.0, 0.0), false),
        ];
        let s = ShellId::from_raw(0);
        let loops = vec![LoopRecord::new(uses)];
        let f = FaceRecord::new(Surface::Torus(torus), [s, s], loops);
        let got = taken(&f, &slits(&[9])).unwrap();
        let edges: Vec<Vec<u32>> = ids(&got)
            .iter()
            .map(|l| l.iter().map(|&(e, _)| e).collect())
            .collect();
        assert_eq!(edges, vec![vec![3, 1, 3, 2, 1, 2], vec![11, 12, 13]]);
    }
}
