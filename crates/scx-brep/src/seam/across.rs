// Written for solidcorex. Apache-2.0.
//! A split seam put back across the face's holes: the inverse of [`super::chain`]. The turn
//! carried a seam that the face's own loops split as one edge, away from the holes it
//! crossed; the turn back puts the whole input ruling back and, where it crosses a hole, cuts
//! it there again, as the pin's `turn_seam` does when `seams_back` turns a seam to its input
//! ruling (`complete_merged_face_seam`: the crossed edges split, the seam's pieces inside the
//! hole dropped, the hole's loop merged into the seam's loop).
//!
//! Everything is decided from the draft before anything is written. Where the face's other
//! edges meet each piece of the seam is read in the face's own coordinates
//! ([`SeamPiece::meets`], row `PF7087`). The side of the face each loop crosses with says
//! which stretches of the seam lie in the face; those stay, the others go with the hole, and
//! the loops are joined at the cuts. A loop that touches the seam and does not cross it (row
//! `PF7166`) is joined to it there, on the side it lies on, and every stretch stays, but for one
//! that then has a loop on each side: it goes, and the seam ends at the touch (row `PF7082`). The seam
//! may be in any number of pieces, split by features, and a hole may take the vertex between
//! two of them, or a torus's corner, with it.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, GapError, Short, Surface, pcurve_edge_gap, pcurve_of};

use super::SeamError;
use super::read::{
    Bound, Contacts, EndOn, Found, Met, OnWall, SeamEdge, SeamUse, Stand, Turn, Undecided, Unread,
    closed_wall, is_slit,
};
use crate::draft::Draft;
use crate::id::{EdgeId, FaceId, VertexId};
use crate::paying::Free;
use crate::record::{EdgeShape, EdgeUse, LoopRecord, UseGeom};

/// Halvings of an edge's interval before a crossing count is given up.
const HALVINGS: u32 = 24;
/// Stretches searched for one edge before its crossings are given up.
const STRETCHES: usize = 4096;
/// Bisection steps for one proved crossing.
const ROOT_STEPS: u32 = 120;

/// Where `curve` over `over` crosses the ruling half-plane of `frame`: the plane through the
/// axis square to `y`, on the side of `x`, farther than `reach` from the axis. Each crossing
/// is proved single on its stretch ([`plane_crossings_at`]). Sorted. `None` where that proves
/// nothing, or a crossing stands within `reach` of the axis.
pub fn crossings(
    curve: &Curve,
    over: Extent1d,
    frame: &Frame,
    reach: f64,
) -> Option<Vec<(f64, bool)>> {
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let side = |t: f64| (curve.point(t) - o).dot(x);
    // A stretch wholly behind the axis holds none of the ruling.
    let behind = |iv: Extent1d| side(iv.min()) < 0.0 && curve.plane_crossings(iv, o, x) == Some(0);
    let mut out = Vec::new();
    for (t, up) in plane_crossings_at(curve, over, o, y, behind)? {
        let s = side(t);
        if s > reach {
            out.push((t, up));
        } else if s >= -reach {
            return None;
        }
    }
    Some(out)
}

/// Where `curve` over `over` crosses the plane through `at` square to `n`, and whether towards
/// `n`, but for the stretches `skip` names. Each crossing is proved single on its stretch (a
/// certified count of 1 with the ends on opposite sides), its parameter found by bisection.
/// Sorted. `None` where a stretch's count is not proved (a tangency, or a curve the count
/// cannot enclose), or a crossing lies at a stretch's end.
pub fn plane_crossings_at(
    curve: &Curve,
    over: Extent1d,
    at: Point3,
    n: Vec3,
    skip: impl Fn(Extent1d) -> bool,
) -> Option<Vec<(f64, bool)>> {
    let off = |t: f64| (curve.point(t) - at).dot(n);
    let mut out: Vec<(f64, bool)> = Vec::new();
    let mut left = vec![(over, 0_u32)];
    let mut searched = 0_usize;
    while let Some((iv, depth)) = left.pop() {
        searched += 1;
        if searched > STRETCHES {
            return None;
        }
        let (a, b) = (iv.min(), iv.max());
        let count = curve.plane_crossings(iv, at, n);
        if count == Some(0) || skip(iv) {
            continue;
        }
        if count == Some(1) {
            let (fa, fb) = (off(a), off(b));
            if fa == 0.0 || fb == 0.0 {
                return None;
            }
            if (fa > 0.0) != (fb > 0.0) {
                out.push((root(off, a, b, fa > 0.0), fb > 0.0));
            }
            continue;
        }
        if depth >= HALVINGS {
            return None;
        }
        let m = 0.5 * (a + b);
        left.push((Extent1d::new(m, b)?, depth + 1));
        left.push((Extent1d::new(a, m)?, depth + 1));
    }
    out.sort_by(|p, q| p.0.total_cmp(&q.0));
    Some(out)
}

/// The root of `f` on `[a, b]`, where `f(a)` and `f(b)` have opposite signs (`f(a) > 0` is
/// `above`), by bisection to the last bit or [`ROOT_STEPS`].
fn root(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64, above: bool) -> f64 {
    for _ in 0..ROOT_STEPS {
        let m = 0.5 * (a + b);
        if m <= a || m >= b {
            break;
        }
        let fm = f(m);
        if fm == 0.0 {
            return m;
        }
        if (fm > 0.0) == above {
            a = m;
        } else {
            b = m;
        }
    }
    0.5 * (a + b)
}

/// The crossings of `curve` over `over` with the ruling half-plane of `frame` that are not an
/// end on its plane (`end_on`): [`crossings`] between, and in each end's stretch proved to
/// cross the plane at most once, the one crossing found where it is farther than `zone` from
/// the end (nearer, it is the end's vertex). Sorted parameters; `None` where not proved
/// (row `PF2691`'s completed seam; row `PF6107`'s trim against a kept seam).
pub fn crossings_off_ends(
    curve: &Curve,
    over: Extent1d,
    frame: &Frame,
    zone: f64,
    end_on: [bool; 2],
) -> Option<Vec<f64>> {
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let off = |t: f64| (curve.point(t) - o).dot(y);
    let (a, b) = (over.min(), over.max());
    let mid = 0.5 * (a + b);
    let mut out = Vec::new();
    let mut lo = a;
    let mut hi = b;
    for (k, &on) in end_on.iter().enumerate() {
        if !on {
            continue;
        }
        let end = if k == 0 { a } else { b };
        let mut reach = mid;
        let mut ok = false;
        for _ in 0..HALVINGS {
            let iv = if k == 0 {
                Extent1d::new(end, reach)?
            } else {
                Extent1d::new(reach, end)?
            };
            if matches!(curve.plane_crossings(iv, o, y), Some(0 | 1)) {
                ok = true;
                break;
            }
            reach = 0.5 * (end + reach);
        }
        if !ok {
            return None;
        }
        let (fe, fr) = (off(end), off(reach));
        if fr == 0.0 {
            return None;
        }
        // At most one crossing in the stretch, where `off` changes sign.
        if fe != 0.0 && (fe > 0.0) != (fr > 0.0) {
            let t = if end < reach {
                root(off, end, reach, fe > 0.0)
            } else {
                root(off, reach, end, fr > 0.0)
            };
            let p = curve.point(t);
            if p.distance(curve.point(end)) > zone {
                let s = (p - o).dot(x);
                if s.abs() <= zone {
                    return None;
                }
                if s > 0.0 {
                    out.push(t);
                }
            }
        }
        if k == 0 {
            lo = reach;
        } else {
            hi = reach;
        }
    }
    if lo < hi {
        let iv = Extent1d::new(lo, hi)?;
        out.extend(
            crossings(curve, iv, frame, zone)?
                .into_iter()
                .map(|(t, _)| t),
        );
    }
    out.sort_by(f64::total_cmp);
    Some(out)
}

/// What a face's loop meets the seam with.
#[derive(Debug, Clone, Copy, PartialEq)]
enum By {
    /// The edge, at its parameter.
    Edge(EdgeId, f64),
    /// A vertex between two of the loop's edges.
    Vertex(VertexId),
}

/// One place where a piece meets a loop of the face.
#[derive(Debug, Clone, Copy)]
struct Cut {
    by: By,
    /// The piece's parameter.
    s: f64,
    /// The piece's end the crossing stands at, its vertex between two pieces of the seam.
    end: Option<usize>,
    /// What the loop does there.
    turn: Turn,
}

impl Cut {
    /// Whether the piece lies in the face just behind and just ahead of the cut along it.
    const fn kept(&self) -> [bool; 2] {
        match self.turn {
            Turn::Cross { ahead } => [!ahead, ahead],
            Turn::Touch { .. } => [true; 2],
        }
    }
}

/// One piece with its crossings in order along it.
#[derive(Debug, Clone)]
struct Pierced {
    seam: EdgeId,
    ends: [VertexId; 2],
    cuts: Vec<Cut>,
    /// Whether its first stretch lies in the face; the others alternate.
    kept: bool,
}

impl Pierced {
    /// Whether the stretch at each end lies in the face, `None` at a cut that stands there.
    fn states(&self) -> [Option<bool>; 2] {
        let last = self.cuts.last().map_or(self.kept, |c| c.kept()[1]);
        let mut out = [Some(self.kept), Some(last)];
        for (k, state) in out.iter_mut().enumerate() {
            let crossed = |c: &Cut| c.end == Some(k) && matches!(c.turn, Turn::Cross { .. });
            if self.cuts.iter().any(crossed) {
                *state = None;
            }
        }
        out
    }
}

/// A face's seam cut across its holes, decided: every piece with its crossings, and the
/// vertices of the pieces that go with the holes.
#[derive(Debug, Clone)]
pub(super) struct Across {
    pieces: Vec<Pierced>,
    gone: Vec<VertexId>,
    /// The seam's own ends on other edges of the face that it no longer reaches
    /// ([`Across::without`]).
    left: Vec<VertexId>,
}

impl Across {
    /// These cuts without the `j`th stretch of the `i`th piece, which goes as those in the holes do,
    /// and without the crossings at its ends: past each the piece is out of the face already, so the
    /// edge there is not split. At a touch the seam ends on the loop from its other side, as at a
    /// crossing. `None` where an end of it is a touch on the vertex between two pieces, or a vertex the
    /// seam runs on from.
    fn without(&self, draft: &Draft, face: FaceId, i: usize, j: usize) -> Option<Self> {
        let mut out = self.clone();
        let p = out.pieces.get_mut(i)?;
        let last = p.cuts.len();
        let mut past: Vec<usize> = Vec::new();
        for (k, cut) in [(0, j.checked_sub(1)), (1, (j < last).then_some(j))] {
            if let Some(at) = cut {
                let c = p.cuts.get_mut(at)?;
                match (c.turn, c.end) {
                    (Turn::Cross { .. }, _) => past.push(at),
                    // the stretch goes ahead of the touch (`k` 0) or behind it
                    (Turn::Touch { .. }, None) => c.turn = Turn::Cross { ahead: k == 1 },
                    (Turn::Touch { .. }, Some(_)) => return None,
                }
                continue;
            }
            let v = *p.ends.get(k)?;
            out.left.push(v);
            let seam = |e: EdgeId| self.pieces.iter().any(|p| p.seam == e);
            draft
                .face(face)?
                .record()
                .loops
                .iter()
                .flat_map(|l| &l.uses)
                .find(|u| {
                    !seam(u.edge) && draft.edge(u.edge).is_some_and(|e| e.ends().contains(&v))
                })?;
        }
        for at in past.into_iter().rev() {
            p.cuts.remove(at);
        }
        p.kept = p.cuts.first().is_some_and(|c| c.kept()[0]);
        Some(out)
    }
}

/// The pieces `shapes` of `face`'s seam, each with its shape on the surface `was` a turned seam
/// goes back to, for [`plan`]. `None` where one has no exact pcurve there.
pub(super) fn turned_edges(
    draft: &Draft,
    (face, was): (FaceId, &Surface),
    shapes: &[(EdgeId, EdgeShape)],
    res: Resolution,
) -> Option<Vec<SeamEdge>> {
    let wall = closed_wall(was);
    shapes
        .iter()
        .map(|(e, shape)| {
            let EdgeShape::Curve { curve, interval } = shape else {
                return None;
            };
            let pcurve = pcurve_of(curve, was, *interval, res).ok()?;
            let zone = res.zone().mm();
            // Its two uses there are this pcurve and its lift.
            let one = SeamUse {
                pcurve: &pcurve,
                gap: Bound::Proved(zone),
            };
            {
                let slit = is_slit(was, &draft.face(face)?.record().loops, *e);
                SeamEdge::new(draft, (&wall, slit), (*e, shape, [one; 2]), zone, &mut Free)
            }
        })
        .collect()
}

/// The cuts of `face`'s seam across its holes: `seams` are all the seam's pieces
/// ([`super::seam_edges`], or those a turned seam goes back to), the face's loops as the draft holds
/// them; `skip` are edges the pieces meet only at their ends; `back` is the surface a turned
/// seam's face goes back to.
/// Every piece is read against every other edge of the face: one the loops cross is cut at
/// each crossing, a crossing at a vertex of the loop or at a vertex between two pieces
/// included, and a piece wholly inside a hole goes with it. `None`: crossed nowhere, which is
/// proved, or true of the loops as their pcurves write them. The second answer is what the places of
/// the cuts owe: nothing without a cut.
///
/// # Errors
///
/// [`SeamError::Undecided`] where an edge's meeting with the seam is not decided or it runs along
/// it, or the crossings leave no one side of each piece in the face; [`SeamError::Unread`]
/// where the budget ran out or the caller asked to stop.
pub(super) fn plan(
    draft: &Draft,
    (face, back): (FaceId, Option<&Surface>),
    (seams, speeds): (&[SeamEdge], &mut super::SeamSpeeds),
    scratch: Option<&mut crate::op::Scratch>,
    skip: &[EdgeId],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Option<Across>, Vec<Owed>), SeamError> {
    let f = draft.face(face).ok_or(SeamError::Absent {
        entity: crate::Entity::Face(face),
    })?;
    let mut reading = Reading {
        draft,
        face,
        wall: back.unwrap_or_else(|| f.surface()),
        back: back.map(|_| res),
        loops: &f.record().loops,
        seams,
        speeds,
        scratch,
        skip,
        zone: res.zone().mm(),
        owed: Vec::new(),
        unproved: Vec::new(),
    };
    let mut meets: Vec<Meet> = Vec::new();
    for (i, s) in seams.iter().enumerate() {
        reading.meets(i, s, budget, stop, &mut meets)?;
    }
    let mut pieces: Vec<Pierced> = Vec::with_capacity(seams.len());
    for (s, mut cuts) in seams.iter().zip(reading.cuts(&meets)?) {
        let piece = &s.piece;
        cuts.sort_by(|a, b| a.s.total_cmp(&b.s));
        // The stretch between two cuts lies in the face or in a hole, the same read from
        // either, and they stand apart.
        for (a, b) in cuts.iter().zip(cuts.iter().skip(1)) {
            let gap = (piece.curve().point(b.s) - piece.curve().point(a.s)).length();
            if a.kept()[1] != b.kept()[0] || gap <= 2.0 * piece.reach() {
                let edge = match b.by {
                    By::Edge(e, _) => e,
                    By::Vertex(_) => s.edge,
                };
                return Err(reading.undecided(s, edge));
            }
        }
        pieces.push(Pierced {
            seam: s.edge,
            ends: s.ends,
            kept: cuts.first().is_none_or(|c| c.kept()[0]),
            cuts,
        });
    }
    if pieces.iter().all(|p| p.cuts.is_empty()) {
        return Ok((None, reading.owed));
    }
    let states_at = |all: &[Pierced], v: VertexId| -> Vec<Option<bool>> {
        all.iter()
            .flat_map(|p| p.states().into_iter().zip(p.ends))
            .filter(|&(_, x)| x == v)
            .map(|(s, _)| s)
            .collect()
    };
    // A piece no loop crosses lies in a hole where a piece it meets does, there.
    while let Some(i) = pieces.iter().position(|p| {
        p.kept
            && p.cuts.is_empty()
            && p.ends
                .iter()
                .any(|&v| states_at(&pieces, v).iter().any(|s| *s != Some(true)))
    }) {
        if let Some(p) = pieces.get_mut(i) {
            p.kept = false;
        }
    }
    let mut gone: Vec<VertexId> = Vec::new();
    for p in &pieces {
        for v in p.ends {
            let at = states_at(&pieces, v);
            if at.iter().all(|s| *s == Some(true)) {
                continue;
            }
            // Every stretch at the vertex is in the hole but the one a cut ends there, and
            // nothing else of the face stands on it.
            let undecided = |edge| SeamError::Undecided {
                face,
                seam: p.seam,
                edge,
            };
            if at.contains(&Some(true)) || at.iter().filter(|s| s.is_none()).count() > 1 {
                return Err(undecided(p.seam));
            }
            if let Some(edge) = reading.other_at(v) {
                return Err(undecided(edge));
            }
            if !gone.contains(&v) {
                gone.push(v);
            }
        }
    }
    let across = Across {
        pieces,
        gone,
        left: Vec::new(),
    };
    // Only the edges cut, and those that meet at a vertex cut, placed the cuts. At a vertex between two
    // pieces both were read for it.
    for x in core::mem::take(&mut reading.unproved) {
        let ends = draft.edge(x.edge).map(crate::view::Edge::ends);
        let at_vertex =
            |c: &Cut| matches!(c.by, By::Vertex(v) if ends.is_some_and(|e| e.contains(&v)));
        let mut cuts = across.pieces.iter().flat_map(|p| {
            let cuts = p
                .cuts
                .iter()
                .map(move |c| (p.seam == x.seam || c.end.is_some(), c));
            cuts.filter(|(read, _)| *read).map(|(_, c)| c)
        });
        let by_edge = |c: &Cut| matches!(c.by, By::Edge(e, _) if e == x.edge);
        let Some(cut) = cuts.find(|c| by_edge(c) || at_vertex(c)) else {
            continue;
        };
        // The side the edge comes to a vertex on is no better known than its reading.
        if at_vertex(cut) && (x.as_pcurve || x.owes.is_empty()) {
            return Err(SeamError::Undecided {
                face,
                seam: x.seam,
                edge: x.edge,
            });
        }
        for o in x.owes {
            reading.owe(Some(o));
        }
    }
    Ok((Some(across), reading.owed))
}

/// One place where a loop of the face meets a piece, before a joint of two pieces has one owner.
#[derive(Debug, Clone, Copy)]
struct Meet {
    /// The piece, by its place in [`Reading::seams`].
    piece: usize,
    by: By,
    /// Where the loop is there.
    at: Point3,
    stand: Stand,
    turn: Turn,
    /// The loop's edge.
    edge: EdgeId,
}

/// A reading of an edge against a piece that is not proved.
#[derive(Debug, Clone)]
struct Evidence {
    edge: EdgeId,
    /// The piece.
    seam: EdgeId,
    /// What it rests on: the edge's bound's debt, the wall's speed.
    owes: Vec<Owed>,
    /// Whether it holds for the pcurve only, not for every curve within its bound.
    as_pcurve: bool,
}

/// A use's two ends in its own sense: on the piece where it reaches it, and in the chart.
type UseEnds = [(Option<EndOn>, Point2); 2];

/// A face's loops as [`plan`] reads them.
struct Reading<'a> {
    draft: &'a Draft,
    face: FaceId,
    /// The surface the pcurves are read on: the face's own, or the one a turned seam goes back to.
    wall: &'a Surface,
    /// The resolution to write pcurves at on the surface a turned seam goes back to; `None`
    /// where the face's own pcurves are read.
    back: Option<Resolution>,
    loops: &'a [LoopRecord],
    seams: &'a [SeamEdge],
    speeds: &'a mut super::SeamSpeeds,
    scratch: Option<&'a mut crate::op::Scratch>,
    skip: &'a [EdgeId],
    zone: f64,
    /// What the readings so far owe, each once.
    owed: Vec<Owed>,
    /// The readings that are not proved. Only a cut placed by one owes for it.
    unproved: Vec<Evidence>,
}

impl Reading<'_> {
    const fn undecided(&self, seam: &SeamEdge, edge: EdgeId) -> SeamError {
        SeamError::Undecided {
            face: self.face,
            seam: seam.edge,
            edge,
        }
    }

    const fn unread(&self, stopped: bool) -> SeamError {
        SeamError::Unread {
            face: self.face,
            stopped,
        }
    }

    fn owe(&mut self, owed: Option<Owed>) {
        if let Some(o) = owed
            && !self.owed.contains(&o)
        {
            self.owed.push(o);
        }
    }

    fn is_seam(&self, e: EdgeId) -> bool {
        self.seams.iter().any(|s| s.edge == e)
    }

    /// An edge of the face at `v` that is no piece of the seam.
    fn other_at(&self, v: VertexId) -> Option<EdgeId> {
        self.loops
            .iter()
            .flat_map(|l| &l.uses)
            .map(|u| u.edge)
            .filter(|&e| !self.is_seam(e))
            .find(|&e| self.draft.edge(e).is_some_and(|e| e.ends().contains(&v)))
    }

    /// Whether `v` joins two ends of the seam's pieces and nothing else of the face.
    fn joins_two(&self, v: VertexId) -> bool {
        let ends = self
            .seams
            .iter()
            .flat_map(|s| s.ends)
            .filter(|&x| x == v)
            .count();
        ends == 2 && self.other_at(v).is_none()
    }

    /// Where the edge of `u` meets `seam`, its ends standing at `held`, and its pcurve's
    /// ends. Taken only where it is proved for every curve within the pcurve's bound, or where what
    /// it rests on has a name and is noted: a bound's own debt, or the reader's.
    fn met(
        &mut self,
        seam: &SeamEdge,
        u: &EdgeUse,
        held: [Option<Stand>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Contacts, [Point2; 2]), SeamError> {
        let edge = u.edge;
        let e = self.draft.edge(edge).ok_or(SeamError::Absent {
            entity: crate::Entity::Edge(edge),
        })?;
        let (curve, interval) = match e.shape().ok_or(SeamError::Pending { edge })? {
            EdgeShape::Curve { curve, interval } => (curve, *interval),
            // A pole or an apex: the vertex, which its neighbours read.
            EdgeShape::Collapsed => return Ok((Contacts::NONE, [Point2::ORIGIN; 2])),
        };
        let written;
        let (pcurve, gap, debt) = match (self.back, &u.geom) {
            // The face goes back to another surface: its pcurves there are not written yet.
            (Some(res), _) => {
                written = pcurve_of(curve, self.wall, interval, res)
                    .map_err(|_| self.undecided(seam, edge))?;
                (&written, Bound::Proved(self.zone), None)
            }
            (None, UseGeom::Pcurve { curve: pc, .. }) => {
                let debt = u.bound.as_ref().and_then(|b| b.basis.owes());
                (pc, Bound::of(u, self.zone), debt)
            }
            (None, UseGeom::Point(_)) => return Err(self.undecided(seam, edge)),
        };
        let ends = [interval.min(), interval.max()].map(|t| pcurve.point(t));
        let mut rail = OnWall {
            curve,
            pcurve,
            over: interval,
            gap,
            held,
        };
        // An edge that runs into the seam's own vertex along the seam is at that vertex from where it
        // comes within the zone of it for good: what it does there is finer than the body is.
        // perf: one enclosure of the pcurve per end at the seam's vertex, more only where it runs so.
        let runs = [0, 1].map(|k| {
            held.get(k).copied().flatten()?;
            seam.piece.runs_in(&rail, k, self.zone)
        });
        let [from, to] = runs;
        if let Some(rest) = Extent1d::new(
            from.unwrap_or_else(|| interval.min()),
            to.unwrap_or_else(|| interval.max()),
        ) && (from.is_some() || to.is_some())
        {
            rail.over = rest;
            for (h, run) in rail.held.iter_mut().zip(runs) {
                *h = h.filter(|_| run.is_none());
            }
        }
        let mut met = self.read(seam, &rail, budget, stop)?;
        let sampled = matches!(gap, Bound::Sampled(_));
        if matches!(met, Met::Undecided(_)) && sampled && debt.is_none() {
            // perf: a bound that was only measured or stated has no debt to name: it is proved here,
            // and the curve read within it.
            let aim = Aim::Width(self.zone);
            let proved = pcurve_edge_gap(self.wall, pcurve, curve, &interval, aim, budget, stop)
                .map_err(|e| match e {
                    GapError::Undecided {
                        why: Short::Exhausted(_),
                        ..
                    } => self.unread(false),
                    GapError::Undecided {
                        why: Short::Stopped,
                        ..
                    } => self.unread(true),
                    _ => self.undecided(seam, edge),
                })?;
            rail.gap = Bound::Proved(proved.upper());
            met = self.read(seam, &rail, budget, stop)?;
        }
        // A crossing read within a sampled bound is where the seam is cut: the bound is proved, and the
        // place with it, before the cut owes for it.
        // perf: one gap proof for each edge that crosses the seam and whose bound is sampled.
        let crosses = matches!(
            &met,
            Met::Undecided(Undecided { unproved: Some(p), .. })
                if matches!(&p.found, Found::Contacts(c) if !c.events.is_empty())
        );
        if sampled && debt.is_some() && crosses {
            let aim = Aim::Width(self.zone);
            // Half of what is left: where that is not enough the sampled bound is still there to read by.
            let mut half = Budget::new(budget.remaining() / 2);
            let gap = pcurve_edge_gap(self.wall, pcurve, curve, &interval, aim, &mut half, stop);
            budget.record(half.used());
            match gap {
                Ok(proved) => {
                    let given = rail.gap;
                    rail.gap = Bound::Proved(proved.upper());
                    let read = self.read(seam, &rail, budget, stop)?;
                    if !matches!(read, Met::Undecided(_)) {
                        met = read;
                    } else if proved.lower() > given.value() {
                        // The bound the first reading rests on is false.
                        return Err(self.undecided(seam, edge));
                    } else {
                        rail.gap = given;
                    }
                }
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(self.unread(true)),
                // Not proved: the sampled bound stands, and the cut owes for it.
                Err(_) => {}
            }
        }
        let mut contacts = match met {
            Met::Miss => Contacts::NONE,
            Met::Contacts(c) => c,
            Met::Undecided(Undecided {
                unproved: Some(p), ..
            }) => {
                let found = match p.found {
                    Found::Miss => Contacts::NONE,
                    Found::Contacts(c) => c,
                };
                let bound = debt.filter(|_| matches!(rail.gap, Bound::Sampled(_)));
                let owes: Vec<Owed> = [bound, p.owed].into_iter().flatten().collect();
                if !(found.events.is_empty() && found.along.is_empty()) {
                    // Where the pcurve crosses but the curve may not, the place is not known well enough
                    // to cut, nor where what the answer rests on has no name.
                    if p.as_pcurve || owes.is_empty() {
                        return Err(self.undecided(seam, edge));
                    }
                } else if let Some(o) = p.owed
                    && !seam
                        .piece
                        .misses_in_chart(&rail, budget, stop)
                        .map_err(|e| self.unread(matches!(e, Unread::Stopped)))?
                {
                    // Within its gap the edge could still cross. The face's loops are written by their
                    // pcurves: where those cross nowhere, proved in the chart, the seam stays whole and
                    // the edge's own bound stands in the body as it was. Else the miss owes what it rests on.
                    self.owe(Some(o));
                }
                self.unproved.push(Evidence {
                    edge,
                    seam: seam.edge,
                    owes,
                    as_pcurve: p.as_pcurve,
                });
                found
            }
            Met::Undecided(_) => return Err(self.undecided(seam, edge)),
        };
        for ((end, run), stand) in contacts.ends.iter_mut().zip(runs).zip(held) {
            if let (Some(_), Some(stand)) = (run, stand) {
                let side = end.map_or(0.0, |e| e.side);
                *end = Some(EndOn {
                    stand,
                    side,
                    on: true,
                });
            }
        }
        if contacts.along.is_empty() {
            Ok((contacts, ends))
        } else {
            Err(self.undecided(seam, edge))
        }
    }

    fn read(
        &mut self,
        seam: &SeamEdge,
        rail: &OnWall<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Met, SeamError> {
        seam.piece
            .meets_with(rail, budget, stop, self.speeds, self.scratch.as_deref_mut())
            .map_err(|e| match e {
                Unread::Exhausted => self.unread(false),
                Unread::Stopped => self.unread(true),
            })
    }

    /// Every place the face's loops meet `seam`, the piece numbered `i`, into `out`.
    fn meets(
        &mut self,
        i: usize,
        seam: &SeamEdge,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Vec<Meet>,
    ) -> Result<(), SeamError> {
        let (piece, seam_ends) = (&seam.piece, seam.ends);
        let mut crossed: Vec<EdgeId> = Vec::new();
        for l in self.loops {
            // Each use's ends in its own sense: on the piece, and in the chart. `None`: not read, a
            // piece of the seam or an edge that meets the seam only at its ends.
            let mut ends: Vec<Option<UseEnds>> = Vec::with_capacity(l.uses.len());
            for u in &l.uses {
                let forward = u.sense == Sense::Forward;
                if self.is_seam(u.edge) || self.skip.contains(&u.edge) {
                    ends.push(None);
                    continue;
                }
                let e = self.draft.edge(u.edge).ok_or(SeamError::Absent {
                    entity: crate::Entity::Edge(u.edge),
                })?;
                let held = e
                    .ends()
                    .map(|v| seam_ends.iter().position(|&x| x == v).map(Stand::End));
                let (met, [p, q]) = self.met(seam, u, held, budget, stop)?;
                let [a, b] = met.ends;
                ends.push(Some(if forward {
                    [(a, p), (b, q)]
                } else {
                    [(b, q), (a, p)]
                }));
                // A crossed edge the face uses twice is no hole's.
                if !met.events.is_empty() && crossed.contains(&u.edge) {
                    return Err(self.undecided(seam, u.edge));
                }
                if let (false, Some(EdgeShape::Curve { curve, .. })) =
                    (met.events.is_empty(), e.shape())
                {
                    crossed.push(u.edge);
                    out.extend(met.events.iter().map(|c| Meet {
                        piece: i,
                        by: By::Edge(u.edge, c.t),
                        at: curve.point(c.t),
                        stand: c.stand,
                        turn: match c.turn {
                            Turn::Cross { ahead } => Turn::Cross {
                                ahead: ahead == forward,
                            },
                            touch @ Turn::Touch { .. } => touch,
                        },
                        edge: u.edge,
                    }));
                }
            }
            // The loop's vertices on the piece that are not its ends.
            for (k, u) in l.uses.iter().enumerate() {
                let next = if k + 1 == l.uses.len() { 0 } else { k + 1 };
                let (Some(Some([_, (before, p)])), Some(Some([(after, q), _]))) =
                    (ends.get(k), ends.get(next))
                else {
                    continue;
                };
                let Some([_, v]) = span(self.draft, u) else {
                    return Err(self.undecided(seam, u.edge));
                };
                let across = |b: &EndOn, a: &EndOn| b.side * a.side < 0.0;
                if seam_ends.contains(&v) {
                    // The seam's own vertex, passed by a loop without the seam: it may stand on
                    // one side of it, never cross.
                    if matches!((before, after), (Some(b), Some(a)) if across(b, a)) {
                        return Err(self.undecided(seam, u.edge));
                    }
                    continue;
                }
                let (before, after) = match (before, after) {
                    (None, None) => continue,
                    (Some(b), Some(a)) => (b, a),
                    // Within the reach of one edge's end only: near, not on it. It passes by where
                    // both ends and the edge lie on one side.
                    (Some(x), None) | (None, Some(x))
                        if !x.on
                            && x.side != 0.0
                            && [p, q].iter().all(|p| piece.side_at(**p) * x.side > 0.0) =>
                    {
                        continue;
                    }
                    _ => return Err(self.undecided(seam, u.edge)),
                };
                let turn = if across(before, after) {
                    Turn::Cross {
                        ahead: after.side > 0.0,
                    }
                } else if before.side * after.side > 0.0 {
                    if !(before.on || after.on) {
                        // It passes by.
                        continue;
                    }
                    Turn::Touch { side: after.side }
                } else {
                    // An edge along the seam's line, or a pole's, has no side.
                    return Err(self.undecided(seam, u.edge));
                };
                let at = self
                    .draft
                    .vertex(v)
                    .ok_or(SeamError::Absent {
                        entity: crate::Entity::Vertex(v),
                    })?
                    .point();
                out.push(Meet {
                    piece: i,
                    by: By::Vertex(v),
                    at,
                    stand: after.stand,
                    turn,
                    edge: u.edge,
                });
            }
        }
        Ok(())
    }

    /// Whether the meeting numbered `i`, at the end `k` of its piece, is cut there and not on the
    /// piece it is joined to: a crossing on the piece it leaves in the face, a touch on the
    /// piece that ends there. Not decided where not both pieces read it, or both would cut it, or
    /// neither.
    fn owns(&self, meets: &[Meet], i: usize, m: &Meet, k: usize) -> Result<bool, SeamError> {
        let seam = self.seams.get(m.piece).ok_or(SeamError::SeamShape {
            face: self.face,
            edge: m.edge,
        })?;
        let undecided = self.undecided(seam, m.edge);
        let Some(&v) = seam.ends.get(k).filter(|&&v| self.joins_two(v)) else {
            return Err(undecided);
        };
        let same = |n: &Meet| match (m.by, n.by) {
            (By::Edge(e, _), By::Edge(f, _)) => {
                e == f && (m.at - n.at).length() <= 2.0 * seam.piece.reach()
            }
            (By::Vertex(v), By::Vertex(w)) => v == w,
            _ => false,
        };
        let mut others = meets.iter().enumerate().filter_map(|(j, n)| {
            let Stand::End(l) = n.stand else { return None };
            let there = self.seams.get(n.piece)?.ends.get(l) == Some(&v);
            (j != i && there && same(n)).then_some((j, l, n.turn))
        });
        let (Some((j, l, turn)), None) = (others.next(), others.next()) else {
            return Err(undecided);
        };
        match (m.turn, turn) {
            (Turn::Cross { ahead }, Turn::Cross { ahead: other }) => {
                let ours = ahead == (k == 0);
                if ours == (other == (l == 0)) {
                    return Err(undecided);
                }
                Ok(ours)
            }
            (Turn::Touch { .. }, Turn::Touch { .. }) => Ok(if k == l { i < j } else { k == 1 }),
            _ => Err(undecided),
        }
    }

    /// How far the loop's own point at `m` is known: its edge's record, and its vertex's where it
    /// is at one, no less than the zone.
    fn known(&self, m: &Meet) -> f64 {
        let edge = self
            .draft
            .edge(m.edge)
            .and_then(crate::view::Edge::accuracy);
        let vertex = match m.by {
            By::Edge(..) => None,
            By::Vertex(v) => self.draft.vertex(v).and_then(crate::view::Vertex::accuracy),
        };
        [edge, vertex]
            .into_iter()
            .flatten()
            .map(|a| a.acc.length().mm())
            .fold(self.zone, f64::max)
    }

    /// The cuts of each piece by `meets`, one at a joint of two pieces on one of them.
    fn cuts(&self, meets: &[Meet]) -> Result<Vec<Vec<Cut>>, SeamError> {
        let mut out: Vec<Vec<Cut>> = vec![Vec::new(); self.seams.len()];
        for (i, m) in meets.iter().enumerate() {
            let Some((seam, cuts)) = self.seams.get(m.piece).zip(out.get_mut(m.piece)) else {
                continue;
            };
            let (s, end) = match m.stand {
                Stand::Inside(s) => (s, None),
                Stand::End(k) => {
                    if !self.owns(meets, i, m, k)? {
                        continue;
                    }
                    let iv = seam.piece.interval();
                    (if k == 0 { iv.min() } else { iv.max() }, Some(k))
                }
            };
            // The reading is of the chart. The cut puts both curves on one vertex: they must come
            // together in space too, within what each is known to.
            let off = (m.at - seam.piece.curve().point(s)).length();
            if !(off <= seam.piece.reach() + self.known(m)) {
                return Err(self.undecided(seam, m.edge));
            }
            // A touch is no more than that nearness: past the reach the edge passes by.
            if matches!(m.turn, Turn::Touch { .. }) && off > seam.piece.reach() {
                continue;
            }
            cuts.push(Cut {
                by: m.by,
                s,
                end,
                turn: m.turn,
            });
        }
        Ok(out)
    }
}

/// The start and end vertices of `u` in its sense.
fn span(draft: &Draft, u: &EdgeUse) -> Option<[VertexId; 2]> {
    let [a, b] = draft.edge(u.edge)?.ends();
    Some(if u.sense == Sense::Forward {
        [a, b]
    } else {
        [b, a]
    })
}

/// Writes `a`'s cuts of the seam on `face`, whose records already hold the pieces with the
/// shapes [`plan`] read: the crossed edges split at their cuts, the pieces split at the same
/// places, the stretches inside the holes dropped and the others ended on the holes' vertices,
/// and the loops joined there ([`joined`]). The caller writes the pcurves.
///
/// A stretch of the seam with a different loop on each side has both its ends on both loops, and no
/// face's loops share a vertex: it cannot be kept on one face, so it is left out, with the crossings
/// that end it. The wall is one face without it: an edge that crosses the seam and comes back
/// leaves a strip of the wall across it, which only that stretch would part. Every stretch with one
/// loop on both sides stays, and the seam keeps its place. Of several stretches between the same
/// loops the first goes, and the others then have one loop on both sides.
///
/// The answer is the seam's own ends that went with a stretch, still vertices of the edges they stand
/// on: [`super::chain::join_inner`] joins those edges there once the pcurves are written.
///
/// # Errors
///
/// [`SeamError::Split`] where a table is full (the splits are decided inside their edges),
/// [`SeamError::Undecided`] where the loops do not join into one (the cut would part the
/// face), and [`SeamError::SeamShape`] where the records do not run as decided.
pub(super) fn write(
    draft: &mut Draft,
    face: FaceId,
    a: &Across,
) -> Result<Vec<VertexId>, SeamError> {
    let mut a = a.clone();
    let stretches: usize = a.pieces.iter().map(|p| p.cuts.len() + 1).sum();
    // perf: the draft is copied once, and once more for each stretch left out.
    for _ in 0..=stretches {
        let mut next = draft.clone();
        let between = write_as(&mut next, face, &a)?;
        if between.is_empty() {
            *draft = next;
            return Ok(a.left);
        }
        let Some(less) = between
            .iter()
            .find_map(|&(i, j)| a.without(draft, face, i, j))
        else {
            break;
        };
        a = less;
    }
    Err(a.pieces.first().map_or(
        SeamError::Absent {
            entity: crate::Entity::Face(face),
        },
        |p| SeamError::Undecided {
            face,
            seam: p.seam,
            edge: p.seam,
        },
    ))
}

/// [`write`] for these cuts as they are. The stretches, each by its piece and its place along it,
/// that lie between two loops where the loops do not join into one; the draft is then not to be used.
fn write_as(draft: &mut Draft, face: FaceId, a: &Across) -> Result<Vec<(usize, usize)>, SeamError> {
    let split = |cause| SeamError::Split { face, cause };
    // The crossed edges, each from its last cut back, so the edge keeps its first piece.
    let mut on_edges: Vec<(EdgeId, f64)> = a
        .pieces
        .iter()
        .flat_map(|p| &p.cuts)
        .filter_map(|c| match c.by {
            By::Edge(e, t) => Some((e, t)),
            By::Vertex(_) => None,
        })
        .collect();
    on_edges.sort_by(|p, q| p.0.cmp(&q.0).then(q.1.total_cmp(&p.1)));
    let mut at: Vec<(By, VertexId)> = Vec::with_capacity(on_edges.len());
    for (e, t) in on_edges {
        let (v, _) = draft.split_edge(e, t).map_err(split)?;
        at.push((By::Edge(e, t), v));
    }
    let vertex_of = |by: By| match by {
        By::Vertex(v) => Some(v),
        By::Edge(..) => at.iter().find(|(b, _)| *b == by).map(|(_, v)| *v),
    };
    let mut joints: Vec<Joint> = Vec::new();
    let mut dropped: Vec<EdgeId> = Vec::new();
    let mut gone: Vec<VertexId> = a.gone.clone();
    // A touch on the vertex between two pieces: both end on the loop's vertex instead.
    for p in &a.pieces {
        for c in &p.cuts {
            let (Turn::Touch { .. }, Some(k)) = (c.turn, c.end) else {
                continue;
            };
            let shape = || SeamError::SeamShape { face, edge: p.seam };
            let w = vertex_of(c.by).ok_or_else(shape)?;
            let v = *p.ends.get(k).ok_or_else(shape)?;
            for q in a.pieces.iter().filter(|q| q.ends.contains(&v)) {
                if let Some(e) = draft.edge_mut(q.seam) {
                    for end in e.ends.iter_mut().filter(|e| **e == v) {
                        *end = w;
                    }
                }
            }
            gone.push(v);
        }
    }
    let mut stretches: Vec<(EdgeId, (usize, usize))> = Vec::new();
    for (i, p) in a.pieces.iter().enumerate() {
        let shape = || SeamError::SeamShape { face, edge: p.seam };
        // The piece's stretches from the last back, each with the new vertices at its ends.
        let mut kept = p.cuts.last().map_or(p.kept, |c| c.kept()[1]);
        let mut to: Option<VertexId> = None;
        for (j, c) in p.cuts.iter().enumerate().rev() {
            let w = vertex_of(c.by).ok_or_else(shape)?;
            joints.push(Joint {
                at: w,
                side: match c.turn {
                    Turn::Cross { .. } => None,
                    Turn::Touch { side } => Some(side),
                },
            });
            if c.end == Some(1) {
                // No stretch past the piece's own end.
                (kept, to) = (c.kept()[0], Some(w));
                continue;
            }
            let after = if c.end == Some(0) {
                p.seam
            } else {
                let (v, e) = draft.split_edge(p.seam, c.s).map_err(split)?;
                gone.push(v);
                e
            };
            stretches.push((after, (i, j + 1)));
            end_on(draft, after, [Some(w), to], kept, &mut dropped);
            (kept, to) = (c.kept()[0], Some(w));
        }
        if p.cuts.first().is_none_or(|c| c.end != Some(0)) {
            stretches.push((p.seam, (i, 0)));
            end_on(draft, p.seam, [None, to], kept, &mut dropped);
        }
    }
    let loops = match joined(draft, face, a, &joints, &dropped)? {
        Joined::One(loops) => loops,
        Joined::Parted(between) => {
            let of = |e: &EdgeId| stretches.iter().find(|(s, _)| s == e).map(|(_, at)| *at);
            let found: Vec<_> = between.iter().filter_map(of).collect();
            if found.is_empty() {
                return Err(SeamError::Undecided {
                    face,
                    seam: a.pieces.first().map_or(EdgeId::from_raw(0), |p| p.seam),
                    edge: a.pieces.first().map_or(EdgeId::from_raw(0), |p| p.seam),
                });
            }
            return Ok(found);
        }
    };
    draft.edit_face(face, |r| r.loops = loops);
    for e in dropped {
        draft.remove_edge(e);
    }
    for v in gone {
        draft.remove_vertex(v);
    }
    Ok(Vec::new())
}

/// The stretch `e` ended on the vertices `to` where it is `kept`, else noted `dropped`.
fn end_on(
    draft: &mut Draft,
    e: EdgeId,
    to: [Option<VertexId>; 2],
    kept: bool,
    dropped: &mut Vec<EdgeId>,
) {
    if !kept {
        dropped.push(e);
    } else if let Some(g) = draft.edge_mut(e) {
        for (end, to) in g.ends.iter_mut().zip(to) {
            *end = to.unwrap_or(*end);
        }
    }
}

/// A vertex where a loop is joined to the seam.
#[derive(Debug, Clone, Copy)]
struct Joint {
    at: VertexId,
    /// The seam's side the loop lies on where it only touches there: the loop is joined to
    /// the seam's use on that side, and its use on the other runs on.
    side: Option<f64>,
}

/// One use of a loop the cuts touch, as [`joined`] walks it.
struct Walked<'a> {
    edge_use: &'a EdgeUse,
    ends: [VertexId; 2],
    /// Whether it is a stretch of the seam (the face uses its edge twice).
    seam: bool,
    dropped: bool,
    /// The use after it in its loop.
    next: usize,
}

/// What [`joined`] makes of a face's loops.
enum Joined {
    /// The face's loops, those touched one.
    One(Vec<LoopRecord>),
    /// They are two or more: the seam's stretches with a loop on each side.
    Parted(Vec<EdgeId>),
}

/// `face`'s loops with the `dropped` stretches left out and the others joined at `joints`: a
/// loop that reaches a joint goes on along the seam's stretch from it, and the seam that
/// reaches it goes on along the loop (at a touch, the seam's use on the loop's side only). A loop that
/// came to a stretch now dropped goes on past it, where the stretch's other use left off. The loops
/// touched become one, in the first one's place; the rest stay as they were.
fn joined(
    draft: &Draft,
    face: FaceId,
    a: &Across,
    joints: &[Joint],
    dropped: &[EdgeId],
) -> Result<Joined, SeamError> {
    let Some(seam) = a.pieces.first().map(|p| p.seam) else {
        return Ok(Joined::One(Vec::new()));
    };
    let shape = || SeamError::SeamShape { face, edge: seam };
    let rec = draft.face(face).ok_or_else(shape)?.record();
    let mut out: Vec<LoopRecord> = Vec::with_capacity(rec.loops.len());
    let mut place = None;
    let mut uses: Vec<Walked<'_>> = Vec::new();
    for l in &rec.loops {
        let ends: Vec<[VertexId; 2]> = l
            .uses
            .iter()
            .map(|u| span(draft, u))
            .collect::<Option<_>>()
            .ok_or_else(shape)?;
        let touched = l.uses.iter().any(|u| dropped.contains(&u.edge))
            || ends
                .iter()
                .flatten()
                .any(|v| joints.iter().any(|j| j.at == *v));
        if touched {
            let first = uses.len();
            for (i, (u, ends)) in l.uses.iter().zip(ends).enumerate() {
                uses.push(Walked {
                    edge_use: u,
                    ends,
                    seam: l.uses.iter().filter(|x| x.edge == u.edge).count() == 2,
                    dropped: dropped.contains(&u.edge),
                    next: first + if i + 1 == l.uses.len() { 0 } else { i + 1 },
                });
            }
            if place.is_some() {
                continue;
            }
            place = Some(out.len());
        }
        out.push(l.clone());
    }
    let live = uses.iter().filter(|u| !u.dropped).count();
    // The seam's use along it has the face on the side -1 of it, the one against it on 1.
    let beside = |x: &Walked<'_>, side: f64| (x.edge_use.sense == Sense::Forward) == (side < 0.0);
    let after = |u: &Walked<'_>| -> Option<usize> {
        let turns = joints
            .iter()
            .find(|j| j.at == u.ends[1] && (!u.seam || j.side.is_none_or(|side| beside(u, side))));
        if let Some(j) = turns {
            return uses.iter().position(|x| {
                !x.dropped
                    && x.ends[0] == u.ends[1]
                    && x.seam != u.seam
                    && (!x.seam || j.side.is_none_or(|side| beside(x, side)))
            });
        }
        let mut next = u.next;
        for _ in 0..uses.len() {
            let x = uses.get(next)?;
            if !x.dropped {
                return Some(next);
            }
            let twin = uses
                .iter()
                .enumerate()
                .find(|(i, y)| *i != next && y.edge_use.edge == x.edge_use.edge);
            next = twin?.1.next;
        }
        None
    };
    // Which loop each use is in, as they are walked.
    let mut of: Vec<Option<usize>> = vec![None; uses.len()];
    let mut run: Vec<EdgeUse> = Vec::with_capacity(live);
    let mut runs = 0_usize;
    while let Some(start) = (0..uses.len())
        .find(|&i| of.get(i) == Some(&None) && uses.get(i).is_some_and(|u| !u.dropped))
    {
        let mut i = start;
        loop {
            let u = uses.get(i).filter(|u| !u.dropped).ok_or_else(shape)?;
            // Each use comes after one other only.
            let mine = of.get_mut(i).filter(|o| o.is_none()).ok_or_else(shape)?;
            *mine = Some(runs);
            run.push(u.edge_use.clone());
            i = after(u).ok_or_else(shape)?;
            if i == start {
                break;
            }
        }
        runs += 1;
    }
    if runs == 0 {
        return Err(shape());
    }
    if runs > 1 {
        let sides = |e: EdgeId| {
            let on = uses
                .iter()
                .zip(&of)
                .filter(move |(u, _)| u.edge_use.edge == e);
            on.map(|(_, r)| *r).collect::<Vec<_>>()
        };
        let mut between: Vec<EdgeId> = Vec::new();
        for u in uses.iter().filter(|u| u.seam && !u.dropped) {
            let e = u.edge_use.edge;
            if !between.contains(&e) && matches!(sides(e).as_slice(), [a, b] if a != b) {
                between.push(e);
            }
        }
        return Ok(Joined::Parted(between));
    }
    if let Some(l) = place.and_then(|k| out.get_mut(k)) {
        *l = LoopRecord::new(run);
    }
    Ok(Joined::One(out))
}

#[cfg(test)]
mod tests {
    use super::super::read::seam_edges;
    use super::*;
    use crate::Document;
    use crate::id::ShellId;
    use crate::record::{EdgeGeom, FaceRecord, VertexRecord};
    use scx_curve::{Circle, Curve2, Line, Line2};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::fmath;
    use scx_num::units::Accuracy;
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::Cylinder;
    use std::sync::Arc;

    /// A circle of radius `r` about `centre` in the plane square to `z`, starting toward
    /// `x`, over its whole period.
    fn circle(centre: Point3, x: Vec3, r: f64) -> (Curve, Extent1d) {
        let f = Frame::new(centre, Vec3::Z, x).unwrap();
        let c: Curve = Circle::new(f, Length::from_mm(r), Sense::Forward)
            .unwrap()
            .into();
        let period = c.domain().period().unwrap();
        (c, Extent1d::new(0.0, period).unwrap())
    }

    fn found(curve: &Curve, over: Extent1d) -> Option<Vec<(Point3, bool)>> {
        crossings(curve, over, &Frame::WORLD, 1e-6)
            .map(|v| v.into_iter().map(|(t, up)| (curve.point(t), up)).collect())
    }

    #[test]
    fn a_hole_across_the_ruling_is_crossed_twice_once_each_way() {
        // A circle about (10, 0, 0), starting off the plane: it crosses y = 0 at x 11 and 9.
        let (c, over) = circle(Point3::new(10.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 0.0), 1.0);
        let got = found(&c, over).unwrap();
        assert_eq!(got.len(), 2, "{got:?}");
        let [(a, a_up), (b, b_up)] = got.as_slice() else {
            unreachable!()
        };
        assert!(a.y.abs() < 1e-12 && b.y.abs() < 1e-12, "{got:?}");
        assert!(
            (a.x - 9.0).abs() < 1e-9 && (b.x - 11.0).abs() < 1e-9,
            "{got:?}"
        );
        assert_ne!(a_up, b_up);
    }

    #[test]
    fn only_the_seams_half_of_the_plane_is_the_ruling() {
        // Behind the axis: none.
        let (c, over) = circle(Point3::new(-10.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 0.0), 1.0);
        assert_eq!(found(&c, over).unwrap(), Vec::new());
        // About the axis: once, at x 10.
        let (c, over) = circle(Point3::ORIGIN, Vec3::new(1.0, 1.0, 0.0), 10.0);
        let got = found(&c, over).unwrap();
        assert_eq!(got.len(), 1, "{got:?}");
        assert!(
            got.iter().all(|(p, _)| (p.x - 10.0).abs() < 1e-9),
            "{got:?}"
        );
    }

    #[test]
    fn a_touch_or_a_crossing_at_an_end_is_not_proved() {
        // Touching y = 0 at (10, 0, 0): no count proves it single.
        let (c, over) = circle(Point3::new(10.0, 1.0, 0.0), Vec3::X, 1.0);
        assert_eq!(found(&c, over), None);
        // Starting on the plane.
        let (c, over) = circle(Point3::new(10.0, 0.0, 0.0), Vec3::X, 1.0);
        assert_eq!(found(&c, over), None);
    }

    /// The debt the tests' sampled bounds owe.
    const DEBT: Owed = Owed::SampledTrace;

    /// An edge of a window: from its corner to the next, straight in the chart, or by these poles
    /// between; and the sampled gap recorded, `None` for one known to the zone.
    #[derive(Clone, Default)]
    struct Side {
        by: Vec<[f64; 2]>,
        sampled: Option<f64>,
        /// The curve goes by these instead of by the pcurve's poles.
        curve: Option<Vec<[f64; 2]>>,
    }

    fn sampled(gap: f64) -> Side {
        Side {
            sampled: Some(gap),
            ..Side::default()
        }
    }

    fn on(p: [f64; 2]) -> Point3 {
        let (s, c) = fmath::sin_cos(p[0]);
        Point3::new(c, s, p[1])
    }

    /// The polyline through `p`, a corner at each whole number.
    fn knots(n: usize) -> KnotVector {
        let mut k = vec![0.0];
        k.extend((0..n).map(|i| i as f64));
        k.push((n - 1) as f64);
        KnotVector::new(1, k).unwrap()
    }

    /// What [`plan`] says of a unit cylinder's wall from 0 to 9, its seam at the angle 0, with a window
    /// of these corners `(angle, height)` and sides. The corner `shared` is the seam's lower vertex.
    /// The corners go round with the angle first growing, and the loop runs against them, as a hole's
    /// does; its edges run with it where `back`, else against it.
    fn window(
        corners: &[[f64; 2]],
        sides: &[Side],
        shared: Option<usize>,
        back: bool,
    ) -> Result<(Option<usize>, Vec<Owed>), SeamError> {
        let mut d = Draft::new();
        let turn = core::f64::consts::TAU;
        let ends = [0.0, 9.0].map(|z| d.add_vertex(VertexRecord::new(on([0.0, z]))).unwrap());
        let edge = |d: &mut Draft, curve: Curve, over: [f64; 2], ends: [VertexId; 2]| {
            let interval = Extent1d::new(over[0], over[1]).unwrap();
            let shape = EdgeShape::Curve { curve, interval };
            d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let pcurve = |p: [f64; 2], v: [f64; 2], over: [f64; 2]| UseGeom::Pcurve {
            curve: Line2::new(Point2::new(p[0], p[1]), Vec2::new(v[0], v[1]))
                .unwrap()
                .into(),
            interval: Extent1d::new(over[0], over[1]).unwrap(),
        };
        let line = Line::new(on([0.0, 0.0]), Vec3::Z).unwrap();
        let seam = edge(&mut d, line.into(), [0.0, 9.0], ends);
        let rims = [0.0, 9.0].map(|z| circle(Point3::new(0.0, 0.0, z), Vec3::X, 1.0));
        let [low, high] = [0, 1].map(|k: usize| {
            let (c, over) = rims[k].clone();
            edge(&mut d, c, [over.min(), over.max()], [ends[k]; 2])
        });
        let period = rims[0].1.max();
        let outer = LoopRecord::new(vec![
            EdgeUse::new(
                low,
                Sense::Forward,
                pcurve([0.0, 0.0], [turn / period, 0.0], [0.0, period]),
            ),
            EdgeUse::new(
                seam,
                Sense::Forward,
                pcurve([turn, 0.0], [0.0, 1.0], [0.0, 9.0]),
            ),
            EdgeUse::new(
                high,
                Sense::Reversed,
                pcurve([0.0, 9.0], [turn / period, 0.0], [0.0, period]),
            ),
            EdgeUse::new(
                seam,
                Sense::Reversed,
                pcurve([0.0, 0.0], [0.0, 1.0], [0.0, 9.0]),
            ),
        ]);
        let ids: Vec<VertexId> = (corners.iter().enumerate())
            .map(|(i, &p)| {
                if shared == Some(i) {
                    ends[0]
                } else {
                    d.add_vertex(VertexRecord::new(on(p))).unwrap()
                }
            })
            .collect();
        let n = corners.len();
        let mut uses = Vec::new();
        for (i, side) in sides.iter().enumerate() {
            let j = (i + 1) % n;
            let through = |by: &[[f64; 2]]| {
                let mut p = vec![corners[i]];
                p.extend(by);
                p.push(corners[j]);
                if back {
                    p.reverse();
                }
                p
            };
            // Arcs between points on the wall 1e-3 apart in angle: 1.3e-7 off it.
            let fine = |p: &[[f64; 2]]| -> (Vec<[f64; 3]>, Vec<[f64; 2]>) {
                let mut uv = vec![p[0]];
                for w in p.windows(2) {
                    for k in 1..=512 {
                        let s = f64::from(k) / 512.0;
                        uv.push([0, 1].map(|x| w[0][x] + s * (w[1][x] - w[0][x])));
                    }
                }
                (
                    uv.iter().map(|&q| on(q)).map(|p| [p.x, p.y, p.z]).collect(),
                    uv,
                )
            };
            let given = through(&side.by);
            let shown = side
                .curve
                .as_ref()
                .map_or_else(|| given.clone(), |c| through(c));
            let ((points, _), (_, uv)) = (fine(&shown), fine(&given));
            let m = points.len();
            assert_eq!(m, uv.len(), "a corner of the curve for each of the pcurve");
            let over = [0.0, (m - 1) as f64];
            let curve = Curve::from(NurbsCurve::new(knots(m), points, None).unwrap());
            let e = edge(
                &mut d,
                curve,
                over,
                if back {
                    [ids[j], ids[i]]
                } else {
                    [ids[i], ids[j]]
                },
            );
            let mut u = EdgeUse::new(
                e,
                if back {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
                UseGeom::Pcurve {
                    curve: Curve2::Nurbs(Arc::new(NurbsCurve::new(knots(m), uv, None).unwrap())),
                    interval: Extent1d::new(over[0], over[1]).unwrap(),
                },
            );
            u.bound = side.sampled.map(|g| {
                Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(g)).unwrap(),
                    basis: Basis::Decided { owed: DEBT },
                })
            });
            uses.push(u);
        }
        uses.reverse();
        let wall = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let loops = vec![outer, LoopRecord::new(uses)];
        let face = d
            .add_face(FaceRecord::new(
                wall.into(),
                [ShellId::from_raw(0); 2],
                loops,
            ))
            .unwrap();
        let res = Document::default().resolution();
        let seams = seam_edges(&d, face, res.zone().mm()).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (a, owed) = plan(
            &d,
            (face, None),
            (&seams, &mut crate::seam::SeamSpeeds::default()),
            None,
            &[],
            res,
            &mut budget,
            &stop,
        )?;
        Ok((a.map(|a| a.pieces.iter().map(|p| p.cuts.len()).sum()), owed))
    }

    /// A window whose lower edge is two edges that meet on the seam, one from either side: neither
    /// crosses it between its ends, and their ends place the cut. It owes for both, whichever way they run;
    /// where only the pcurves say on which side they come, it is not decided.
    #[test]
    fn a_cut_at_a_vertex_owes_for_the_ends_that_place_it() {
        let corners = [[-0.2, 1.0], [0.0, 1.0], [0.2, 1.0], [0.2, 2.0], [-0.2, 2.0]];
        let with = |g: Side| {
            let none = Side::default();
            [g.clone(), g, none.clone(), none.clone(), none]
        };
        for back in [false, true] {
            let known = window(&corners, &with(Side::default()), None, back);
            assert_eq!(known, Ok((Some(2), vec![])), "{back}");
            let owing = window(&corners, &with(sampled(2e-6)), None, back);
            assert_eq!(owing, Ok((Some(2), vec![DEBT])), "{back}");
            let [_, right, up, over, down] = with(sampled(2e-6));
            // The curve crosses and comes back before the corner, and its pcurve does not.
            let left = Side {
                by: vec![[-0.02, 1.0]],
                sampled: Some(0.1),
                curve: Some(vec![[0.05, 1.0]]),
            };
            let loose = window(&corners, &[left, right, up, over, down], None, back);
            assert!(
                matches!(loose, Err(SeamError::Undecided { .. })),
                "{back}: {loose:?}"
            );
        }
    }

    /// A window with one corner at the seam, on one side of it. On the seam it is cut there and owes for
    /// the two edges; farther off than the reach it passes by, and owes nothing.
    #[test]
    fn a_corner_that_touches_the_seam_owes_and_one_that_passes_does_not() {
        for back in [false, true] {
            let at = |c: f64| {
                let corners = [[c, 1.0], [0.2, 0.8], [0.2, 1.2]];
                let sides = [sampled(2e-6), Side::default(), sampled(2e-6)];
                window(&corners, &sides, None, back)
            };
            assert_eq!(at(0.0), Ok((Some(1), vec![DEBT])), "{back}");
            assert_eq!(at(1.5e-5), Ok((None, vec![])), "{back}");
        }
    }

    /// An edge from the seam's own vertex that lies along the seam for 1, then leaves it, is not taken
    /// for one that starts there; nor one that leaves and comes back across it half way up.
    #[test]
    fn an_edge_along_the_seam_from_its_vertex_is_not_at_the_vertex() {
        let corners = [[0.0, 0.0], [0.1, 2.0], [0.2, 0.5]];
        let first = |by: Vec<[f64; 2]>| {
            let side = Side {
                by,
                ..Side::default()
            };
            window(
                &corners,
                &[side, Side::default(), Side::default()],
                Some(0),
                false,
            )
        };
        let along = first(vec![[0.0, 1.0]]);
        assert!(
            matches!(along, Err(SeamError::Undecided { .. })),
            "{along:?}"
        );
        let returns = first(vec![[4e-6, 0.4], [-4e-6, 0.8]]);
        assert!(
            matches!(returns, Err(SeamError::Undecided { .. })),
            "{returns:?}"
        );
        // Straight off the seam it starts there, and crosses nowhere.
        assert_eq!(first(vec![]), Ok((None, vec![])));
    }

    /// A window's upper edge recorded 2e-6 off its pcurve, and 0.03 off it half way to each corner: the
    /// proof finds the record false, and the reading within it does not stand.
    #[test]
    fn a_sampled_gap_proved_too_small_places_no_cut() {
        let corners = [[-0.02, 1.0], [0.02, 1.0], [0.02, 2.0], [-0.02, 2.0]];
        let none = Side::default();
        let upper = |bump: f64| Side {
            by: vec![[0.01, 2.0 + bump], [0.0, 2.0], [-0.01, 2.0 - bump]],
            sampled: Some(2e-6),
            curve: Some(vec![[0.01, 2.0], [0.0, 2.0], [-0.01, 2.0]]),
        };
        let with = |u: Side| {
            window(
                &corners,
                &[none.clone(), none.clone(), u, none.clone()],
                None,
                false,
            )
        };
        assert_eq!(with(upper(0.0)), Ok((Some(2), vec![])));
        let false_record = with(upper(0.03));
        assert!(
            matches!(false_record, Err(SeamError::Undecided { .. })),
            "{false_record:?}"
        );
    }
}
