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
//! two of them, or a torus's corner, with it. Where it takes a pole the seam ends at (row
//! `PF12538`: a bore through a ball beside its pole, its rim rounded over the pole), the pole's
//! line goes too, and the seam ends at the hole there: that loop is then once round the axis.

use std::collections::{BTreeMap, BTreeSet};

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
/// Uses read against a piece between two looks at the stop.
const BLOCK: usize = 128;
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
    /// The lines of the poles among `gone`, which only this face uses.
    lines: Vec<EdgeId>,
    /// The seam's own ends on other edges of the face that it no longer reaches
    /// ([`Across::without`]).
    left: Vec<VertexId>,
}

impl Across {
    /// Whether no loop crosses the seam: each only touches it, away from the vertices between its
    /// pieces.
    pub(super) fn touches_only(&self) -> bool {
        let touch = |c: &Cut| matches!(c.turn, Turn::Touch { .. }) && c.end.is_none();
        self.pieces.iter().flat_map(|p| &p.cuts).all(touch) && self.gone.is_empty()
    }

    /// These cuts without the `j`th stretch of the `i`th piece, which goes as those in the holes do,
    /// and without the crossings at its ends: past each the piece is out of the face already, so the
    /// edge there is not split. At a touch the seam ends on the loop from its other side, as at a
    /// crossing. Where the stretch ends at a vertex three or more of the seams' ends meet at (a
    /// torus's corner, row `PF12387`: both its seams run through one hole beside it), the others stay
    /// joined there. `None` where an end of it is a touch on the vertex between two pieces, or a
    /// vertex one other piece alone runs on from.
    fn without(&self, at: &AtVertices, i: usize, j: usize) -> Option<Self> {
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
            if at.others.contains(&v) {
                out.left.push(v);
            } else if at.live.get(&v).is_none_or(|&n| n < 3) {
                return None;
            }
        }
        for at in past.into_iter().rev() {
            p.cuts.remove(at);
        }
        p.kept = p.cuts.first().is_some_and(|c| c.kept()[0]);
        Some(out)
    }
}

/// What stands at the vertices of a face's seam where [`Across::without`] may end a stretch.
struct AtVertices {
    /// Those another edge of the face ends at.
    others: BTreeSet<VertexId>,
    /// How many of the pieces' ends lie in the face at each: one that went counts no more.
    live: BTreeMap<VertexId, usize>,
}

impl AtVertices {
    fn of(draft: &Draft, face: FaceId, a: &Across) -> Self {
        let seams: BTreeSet<EdgeId> = a.pieces.iter().map(|p| p.seam).collect();
        let uses = draft.face(face).map(|f| f.record().loops.iter());
        let others = (uses.into_iter().flatten().flat_map(|l| &l.uses))
            .filter(|u| !seams.contains(&u.edge))
            .filter_map(|u| draft.edge(u.edge))
            .flat_map(crate::Edge::ends)
            .collect();
        let mut live = BTreeMap::new();
        for (state, v) in (a.pieces.iter()).flat_map(|p| p.states().into_iter().zip(p.ends)) {
            if state == Some(true) {
                *live.entry(v).or_default() += 1;
            }
        }
        Self { others, live }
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
/// where the budget ran out or the caller asked to stop. The stop is asked at every piece and every
/// [`BLOCK`] uses read against it; where `pays`, each piece and each use read against one costs a unit
/// besides what the reading takes, and so does each step of what follows from the crossings.
pub(super) fn plan(
    draft: &Draft,
    (face, back): (FaceId, Option<&Surface>),
    (seams, speeds): (&[SeamEdge], &mut super::SeamSpeeds),
    scratch: Option<&mut crate::op::Scratch>,
    skip: &[EdgeId],
    res: Resolution,
    (budget, stop, pays): (&mut Budget, &Stop, bool),
) -> Result<(Option<Across>, Vec<Owed>), SeamError> {
    let f = draft.face(face).ok_or(SeamError::Absent {
        entity: crate::Entity::Face(face),
    })?;
    let mut reading = Reading {
        draft,
        face,
        wall: back.unwrap_or_else(|| f.surface()),
        back: back.map(|_| res),
        seams,
        others: BTreeMap::new(),
        joints: BTreeMap::new(),
        speeds,
        scratch,
        zone: res.zone().mm(),
        pays,
        owed: Vec::new(),
        unproved: Vec::new(),
    };
    let loops = reading.open(&f.record().loops, skip, budget, stop)?;
    let mut meets: Vec<Meet> = Vec::new();
    for (i, s) in seams.iter().enumerate() {
        reading.walk(1, budget, stop)?;
        reading.meets(i, s, &loops, (&mut *budget, stop), &mut meets)?;
    }
    let mut pieces: Vec<Pierced> = Vec::with_capacity(seams.len());
    for (s, mut cuts) in seams.iter().zip(reading.cuts(&meets, budget, stop)?) {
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
    // the pieces, their ends and their cuts, each once
    reading.walk(3 * pieces.len() + meets.len(), budget, stop)?;
    let mut states: Vec<[Option<bool>; 2]> = pieces.iter().map(Pierced::states).collect();
    // the pieces' ends at each vertex
    let mut at: BTreeMap<VertexId, Vec<(usize, usize)>> = BTreeMap::new();
    for (i, p) in pieces.iter().enumerate() {
        for (k, v) in p.ends.into_iter().enumerate() {
            at.entry(v).or_default().push((i, k));
        }
    }
    let states_at = |states: &[[Option<bool>; 2]], v: VertexId| -> Vec<Option<bool>> {
        let on = at.get(&v).into_iter().flatten();
        on.filter_map(|&(i, k)| states.get(i)?.get(k).copied())
            .collect()
    };
    // A piece no loop crosses lies in a hole where a piece it meets does, there: from each vertex where
    // one does it goes on over the uncut pieces, each vertex once.
    let mut left: Vec<VertexId> = (at.keys().copied())
        .filter(|&v| states_at(&states, v).iter().any(|s| *s != Some(true)))
        .collect();
    let mut seen: BTreeSet<VertexId> = left.iter().copied().collect();
    while let Some(v) = left.pop() {
        for &(i, _) in at.get(&v).into_iter().flatten() {
            let (Some(p), Some(state)) = (pieces.get_mut(i), states.get_mut(i)) else {
                continue;
            };
            if p.kept && p.cuts.is_empty() {
                p.kept = false;
                *state = [Some(false); 2];
                left.extend(p.ends.into_iter().filter(|&w| seen.insert(w)));
            }
        }
    }
    let mut gone: Vec<VertexId> = Vec::new();
    let mut poles: BTreeSet<VertexId> = BTreeSet::new();
    let mut asked: BTreeSet<VertexId> = BTreeSet::new();
    for p in &pieces {
        for v in p.ends {
            if !asked.insert(v) {
                continue;
            }
            let at = states_at(&states, v);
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
            if let Some(&edge) = reading.others.get(&v) {
                // a pole inside the hole: every stretch that comes to it is
                if !is_line(draft, edge) || at.contains(&None) {
                    return Err(undecided(edge));
                }
                poles.insert(v);
            }
            gone.push(v);
        }
    }
    let mut lines: Vec<EdgeId> = Vec::new();
    if !poles.is_empty() {
        for l in &f.record().loops {
            reading.walk(1, budget, stop)?;
            for some in l.uses.chunks(BLOCK) {
                reading.walk(some.len(), budget, stop)?;
                lines.extend(some.iter().map(|u| u.edge).filter(|&e| {
                    is_line(draft, e)
                        && (draft.edge(e))
                            .is_some_and(|e| e.ends().iter().all(|v| poles.contains(v)))
                }));
            }
        }
        // one another face stands on too is not this hole's to take
        for &edge in &lines {
            let mut own = draft.edge(edge).is_some();
            let fins = draft.edge(edge).into_iter().flat_map(crate::Edge::fins);
            for (n, on) in fins.enumerate() {
                if n % BLOCK == 0 {
                    reading.walk(BLOCK, budget, stop)?;
                }
                own = on.face == face;
                if !own {
                    break;
                }
            }
            if !own && let Some(s) = seams.first() {
                return Err(reading.undecided(s, edge));
            }
        }
    }
    let across = Across {
        pieces,
        gone,
        lines,
        left: Vec::new(),
    };
    // Only the edges cut, and those that meet at a vertex cut, placed the cuts. At a vertex between two
    // pieces both were read for it.
    let unproved = core::mem::take(&mut reading.unproved);
    reading.walk(unproved.len() + meets.len(), budget, stop)?;
    let placed = Placed::of(&across.pieces);
    for x in unproved {
        let ends = draft.edge(x.edge).map(crate::view::Edge::ends);
        let Some(at_vertex) = placed.first(x.seam, x.edge, ends) else {
            continue;
        };
        // The side the edge comes to a vertex on is no better known than its reading.
        if at_vertex && (x.as_pcurve || x.owes.is_empty()) {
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

/// What a cut stands on: an edge of a loop, or a vertex between two.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum On {
    Edge(EdgeId),
    Vertex(VertexId),
}

/// The first cut on each edge and vertex, by the place of its piece and its place along it.
#[derive(Debug, Default)]
struct Placed {
    /// Of the cuts of one piece.
    of_piece: BTreeMap<(EdgeId, On), (usize, usize)>,
    /// Of the cuts at a vertex between two pieces, any piece's.
    at_joints: BTreeMap<On, (usize, usize)>,
}

impl Placed {
    fn of(pieces: &[Pierced]) -> Self {
        let mut out = Self::default();
        for (i, p) in pieces.iter().enumerate() {
            for (k, c) in p.cuts.iter().enumerate() {
                let on = match c.by {
                    By::Edge(e, _) => On::Edge(e),
                    By::Vertex(v) => On::Vertex(v),
                };
                out.of_piece.entry((p.seam, on)).or_insert((i, k));
                if c.end.is_some() {
                    out.at_joints.entry(on).or_insert((i, k));
                }
            }
        }
        out
    }

    /// Whether the first cut the reading of `edge` (it ends at `ends`) against the piece `seam` had a
    /// part in stands on a vertex; `None` where it placed none.
    fn first(&self, seam: EdgeId, edge: EdgeId, ends: Option<[VertexId; 2]>) -> Option<bool> {
        let vertices = ends.into_iter().flatten().map(On::Vertex);
        core::iter::once(On::Edge(edge))
            .chain(vertices)
            .flat_map(|on| {
                let found = [self.of_piece.get(&(seam, on)), self.at_joints.get(&on)];
                let at_vertex = matches!(on, On::Vertex(_));
                found.map(|f| f.map(|&place| (place, at_vertex)))
            })
            .flatten()
            .min()
            .map(|(_, at_vertex)| at_vertex)
    }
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

/// A use [`plan`] reads against every piece: no piece itself, nor an edge the pieces meet only at their
/// ends.
struct Open<'a> {
    edge_use: &'a EdgeUse,
    /// The use after it in its loop, by its place among the loop's open ones; `None` where that is not
    /// open.
    next: Option<usize>,
}

/// A face's loops as [`plan`] reads them.
struct Reading<'a> {
    draft: &'a Draft,
    face: FaceId,
    /// The surface the pcurves are read on: the face's own, or the one a turned seam goes back to.
    wall: &'a Surface,
    /// The resolution to write pcurves at on the surface a turned seam goes back to; `None`
    /// where the face's own pcurves are read.
    back: Option<Resolution>,
    seams: &'a [SeamEdge],
    /// The first edge of the face at each vertex that is no piece of the seam.
    others: BTreeMap<VertexId, EdgeId>,
    /// How many of the pieces' ends stand at each vertex.
    joints: BTreeMap<VertexId, usize>,
    speeds: &'a mut super::SeamSpeeds,
    scratch: Option<&'a mut crate::op::Scratch>,
    zone: f64,
    /// Whether its walks are paid for.
    pays: bool,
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

    /// Asks the stop, and pays `n` units where the walks are paid for.
    fn walk(&self, n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), SeamError> {
        #[cfg(test)]
        tick(stop);
        stop.check().map_err(|_| self.unread(true))?;
        if self.pays {
            budget.charge(n as u64).map_err(|_| self.unread(false))?;
        }
        Ok(())
    }

    /// The open uses of each of the face's `loops` that has any, each use looked at once, and what
    /// stands at the vertices.
    fn open<'l>(
        &mut self,
        loops: &'l [LoopRecord],
        skip: &[EdgeId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Vec<Open<'l>>>, SeamError> {
        self.walk(self.seams.len() + skip.len() + loops.len(), budget, stop)?;
        let seams: BTreeSet<EdgeId> = self.seams.iter().map(|s| s.edge).collect();
        let skip: BTreeSet<EdgeId> = skip.iter().copied().collect();
        for v in self.seams.iter().flat_map(|s| s.ends) {
            *self.joints.entry(v).or_default() += 1;
        }
        let mut out = Vec::new();
        for l in loops {
            let mut open: Vec<(usize, Open<'l>)> = Vec::new();
            for (b, block) in l.uses.chunks(BLOCK).enumerate() {
                self.walk(block.len(), budget, stop)?;
                for (k, u) in block.iter().enumerate() {
                    if seams.contains(&u.edge) {
                        continue;
                    }
                    for v in self
                        .draft
                        .edge(u.edge)
                        .into_iter()
                        .flat_map(crate::Edge::ends)
                    {
                        let first = self.others.entry(v).or_insert(u.edge);
                        // a pole's line only where nothing else stands there
                        if is_line(self.draft, *first) {
                            *first = u.edge;
                        }
                    }
                    if !skip.contains(&u.edge) {
                        let next = None;
                        open.push((b * BLOCK + k, Open { edge_use: u, next }));
                    }
                }
            }
            let places: Vec<usize> = open.iter().map(|o| o.0).collect();
            let after = |i: usize, k: usize| {
                // the last use comes before the first
                let (to, place) = if k + 1 == l.uses.len() {
                    (0, 0)
                } else {
                    (i + 1, k + 1)
                };
                (places.get(to) == Some(&place)).then_some(to)
            };
            let open: Vec<Open<'l>> = (open.into_iter().enumerate())
                .map(|(i, (k, o))| Open {
                    next: after(i, k),
                    ..o
                })
                .collect();
            if !open.is_empty() {
                out.push(open);
            }
        }
        Ok(out)
    }

    /// Whether `v` joins two ends of the seam's pieces and nothing else of the face.
    fn joins_two(&self, v: VertexId) -> bool {
        self.joints.get(&v) == Some(&2) && !self.others.contains_key(&v)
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
        // perf: where the proved gap alone is in doubt it is measured, and the curve read once more: a use
        // with none recorded is given the whole zone, which beside a pole is far more than what an exact
        // pcurve stands off
        let doubted = |met: &Met| {
            matches!(met, Met::Undecided(u)
                if u.unproved.as_ref().is_none_or(|u| u.as_pcurve || u.owed.is_none()))
        };
        if doubted(&met)
            && let Bound::Proved(given) = rail.gap
        {
            let unread = |e| self.unread(matches!(e, Unread::Stopped));
            let gap = (seam.piece.gap_of(&rail, budget, stop)).map_err(unread)?;
            if let Some(gap) = gap.filter(|&gap| gap < given) {
                rail.gap = Bound::Proved(gap);
                met = self.read(seam, &rail, budget, stop)?;
            }
        }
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
            match pcurve_edge_gap(self.wall, pcurve, curve, &interval, aim, budget, stop) {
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
                // A budget that ran out says nothing of the bound: no cut is made on it.
                Err(_) if budget.charge(0).is_err() => return Err(self.unread(false)),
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

    /// Every place the open uses of the face's `loops` meet `seam`, the piece numbered `i`, into `out`.
    fn meets(
        &mut self,
        i: usize,
        seam: &SeamEdge,
        loops: &[Vec<Open<'_>>],
        (budget, stop): (&mut Budget, &Stop),
        out: &mut Vec<Meet>,
    ) -> Result<(), SeamError> {
        let (piece, seam_ends) = (&seam.piece, seam.ends);
        let mut crossed: BTreeSet<EdgeId> = BTreeSet::new();
        for l in loops {
            // Each use's ends in its own sense: on the piece, and in the chart.
            let mut ends: Vec<UseEnds> = Vec::with_capacity(l.len());
            for (k, u) in l.iter().map(|o| o.edge_use).enumerate() {
                if k % BLOCK == 0 {
                    self.walk(BLOCK.min(l.len() - k), budget, stop)?;
                }
                let forward = u.sense == Sense::Forward;
                let e = self.draft.edge(u.edge).ok_or(SeamError::Absent {
                    entity: crate::Entity::Edge(u.edge),
                })?;
                let held = e
                    .ends()
                    .map(|v| seam_ends.iter().position(|&x| x == v).map(Stand::End));
                let (met, [p, q]) = self.met(seam, u, held, budget, stop)?;
                let [a, b] = met.ends;
                ends.push(if forward {
                    [(a, p), (b, q)]
                } else {
                    [(b, q), (a, p)]
                });
                // A crossed edge the face uses twice is no hole's.
                if !met.events.is_empty() && crossed.contains(&u.edge) {
                    return Err(self.undecided(seam, u.edge));
                }
                if let (false, Some(EdgeShape::Curve { curve, .. })) =
                    (met.events.is_empty(), e.shape())
                {
                    crossed.insert(u.edge);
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
            for (o, [_, (before, p)]) in l.iter().zip(&ends) {
                let Some([(after, q), _]) = o.next.and_then(|n| ends.get(n)) else {
                    continue;
                };
                let u = o.edge_use;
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
    /// neither. `here` are the meetings at the vertex that end is.
    fn owns(
        &self,
        meets: &[Meet],
        here: &[usize],
        (i, m): (usize, &Meet),
        k: usize,
    ) -> Result<bool, SeamError> {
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
        let mut others = here.iter().filter_map(|&j| {
            let n = meets.get(j)?;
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
    fn cuts(
        &self,
        meets: &[Meet],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Vec<Cut>>, SeamError> {
        self.walk(self.seams.len() + meets.len(), budget, stop)?;
        let mut out: Vec<Vec<Cut>> = vec![Vec::new(); self.seams.len()];
        let vertex = |m: &Meet| match m.stand {
            Stand::Inside(_) => None,
            Stand::End(k) => self.seams.get(m.piece)?.ends.get(k).copied(),
        };
        let mut at_ends: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (i, m) in meets.iter().enumerate() {
            if let Some(v) = vertex(m) {
                at_ends.entry(v).or_default().push(i);
            }
        }
        for (i, m) in meets.iter().enumerate() {
            let Some((seam, cuts)) = self.seams.get(m.piece).zip(out.get_mut(m.piece)) else {
                continue;
            };
            let (s, end) = match m.stand {
                Stand::Inside(s) => (s, None),
                Stand::End(k) => {
                    let here = vertex(m).and_then(|v| at_ends.get(&v));
                    let here = here.map_or(&[][..], Vec::as_slice);
                    self.walk(here.len(), budget, stop)?;
                    if !self.owns(meets, here, (i, m), k)? {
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

/// Whether `e` is a pole's line: an edge that is one point.
fn is_line(draft: &Draft, e: EdgeId) -> bool {
    (draft.edge(e)).is_some_and(|e| matches!(e.shape(), Some(EdgeShape::Collapsed)))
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
/// face), [`SeamError::SeamShape`] where the records do not run as decided, and the first error of
/// `pay`. That is asked before each step for what it takes, and whether a stretch was left out already:
/// before each split and each walk of [`write_as`], and before each stretch is left out, for the draft's
/// edges, copied with it, the face's uses and the cuts.
pub(super) fn write(
    draft: &mut Draft,
    face: FaceId,
    a: &Across,
    pay: &mut dyn FnMut(usize, bool) -> Result<(), SeamError>,
) -> Result<Vec<VertexId>, SeamError> {
    let mut a = a.clone();
    let stretches: usize = a.pieces.iter().map(|p| p.cuts.len() + 1).sum();
    // perf: the draft is copied once, and once more for each stretch left out, paid for before.
    for tried in 0..=stretches {
        let mut next = draft.clone();
        let between = write_as(&mut next, face, &a, &mut |n| pay(n, tried > 0))?;
        if between.is_empty() {
            *draft = next;
            return Ok(a.left);
        }
        let loops = draft.face(face).map(|f| f.record().loops.as_slice());
        let loops = loops.unwrap_or_default();
        pay(loops.len(), true)?;
        let uses: usize = loops.iter().map(|l| l.uses.len()).sum();
        pay(draft.edge_slots() + uses + stretches, true)?;
        let at = AtVertices::of(draft, face, &a);
        let mut less = None;
        for (i, j) in between {
            // each try copies the cuts
            pay(stretches, true)?;
            less = a.without(&at, i, j);
            if less.is_some() {
                break;
            }
        }
        let Some(less) = less else {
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
/// `pay` is asked before each split and each walk over the face's uses, and ends it with its error.
// perf: a split goes over all the uses the face has by then, and adds to them: the work grows with the
// square of the cuts, and is paid for as such.
fn write_as(
    draft: &mut Draft,
    face: FaceId,
    a: &Across,
    pay: &mut dyn FnMut(usize) -> Result<(), SeamError>,
) -> Result<Vec<(usize, usize)>, SeamError> {
    let loops = draft.face(face).map(|f| f.record().loops.as_slice());
    let mut uses: usize = (loops.unwrap_or_default().iter().map(|l| l.uses.len())).sum();
    let cuts: usize = a.pieces.iter().map(|p| p.cuts.len()).sum();
    pay(a.pieces.len() + cuts)?;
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
    let along = |p: (EdgeId, f64), q: (EdgeId, f64)| p.0.cmp(&q.0).then(q.1.total_cmp(&p.1));
    on_edges.sort_by(|p, q| along(*p, *q));
    let mut at: Vec<((EdgeId, f64), VertexId)> = Vec::with_capacity(on_edges.len());
    for (e, t) in on_edges {
        let (v, _) = split(draft, face, (e, t), &mut uses, pay)?;
        at.push(((e, t), v));
    }
    let vertex_of = |by: By| match by {
        By::Vertex(v) => Some(v),
        By::Edge(e, t) => {
            let k = at.binary_search_by(|(b, _)| along(*b, (e, t))).ok()?;
            at.get(k).map(|(_, v)| *v)
        }
    };
    let mut joints: Vec<Joint> = Vec::new();
    let mut dropped: Vec<EdgeId> = a.lines.clone();
    let mut gone: Vec<VertexId> = a.gone.clone();
    let mut ending: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for (p, v) in a.pieces.iter().flat_map(|p| p.ends.map(|v| (p, v))) {
        ending.entry(v).or_default().push(p.seam);
    }
    // A touch on the vertex between two pieces: both end on the loop's vertex instead.
    for p in &a.pieces {
        for c in &p.cuts {
            let (Turn::Touch { .. }, Some(k)) = (c.turn, c.end) else {
                continue;
            };
            let shape = || SeamError::SeamShape { face, edge: p.seam };
            let w = vertex_of(c.by).ok_or_else(shape)?;
            let v = *p.ends.get(k).ok_or_else(shape)?;
            for &q in ending.get(&v).into_iter().flatten() {
                if let Some(e) = draft.edge_mut(q) {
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
                let (v, e) = split(draft, face, (p.seam, c.s), &mut uses, pay)?;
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
    pay(uses)?;
    let loops = match joined(draft, face, a, &joints, &dropped)? {
        Joined::One(loops) => loops,
        Joined::Parted(between) => {
            let of: BTreeMap<EdgeId, (usize, usize)> = stretches.into_iter().collect();
            let found: Vec<_> = (between.iter().filter_map(|e| of.get(e).copied())).collect();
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

/// [`Draft::split_edge`] of an edge of `face`, which has `uses`: paid for before by a look at each of
/// them and a copy of each. Then it has as many more as it uses the edge.
fn split(
    draft: &mut Draft,
    face: FaceId,
    (edge, t): (EdgeId, f64),
    uses: &mut usize,
    pay: &mut dyn FnMut(usize) -> Result<(), SeamError>,
) -> Result<(VertexId, EdgeId), SeamError> {
    pay(uses.saturating_mul(2))?;
    let more = draft.edge(edge).map_or(0, |e| {
        let on = e.fins().filter(|f| f.face == face);
        on.count()
    });
    let made = (draft.split_edge(edge, t)).map_err(|cause| SeamError::Split { face, cause })?;
    *uses += more;
    Ok(made)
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
    // its two uses may stand in two loops (row PF12387: a ring's loops once round its tube, where a
    // blend took a piece of its other seam)
    let mut times: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for u in rec.loops.iter().flat_map(|l| &l.uses) {
        *times.entry(u.edge).or_default() += 1;
    }
    let dropped: BTreeSet<EdgeId> = dropped.iter().copied().collect();
    let mut joints_at: BTreeMap<VertexId, Vec<Joint>> = BTreeMap::new();
    for &j in joints {
        joints_at.entry(j.at).or_default().push(j);
    }
    for l in &rec.loops {
        let ends: Vec<[VertexId; 2]> = l
            .uses
            .iter()
            .map(|u| span(draft, u))
            .collect::<Option<_>>()
            .ok_or_else(shape)?;
        let touched = l.uses.iter().any(|u| dropped.contains(&u.edge))
            || ends.iter().flatten().any(|v| joints_at.contains_key(v));
        if touched {
            let first = uses.len();
            for (i, (u, ends)) in l.uses.iter().zip(ends).enumerate() {
                uses.push(Walked {
                    edge_use: u,
                    ends,
                    seam: times.get(&u.edge) == Some(&2),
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
    let mut starting: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    let mut of_edge: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
    for (i, u) in uses.iter().enumerate() {
        starting.entry(u.ends[0]).or_default().push(i);
        of_edge.entry(u.edge_use.edge).or_default().push(i);
    }
    // The seam's use along it has the face on the side -1 of it, the one against it on 1.
    let beside = |x: &Walked<'_>, side: f64| (x.edge_use.sense == Sense::Forward) == (side < 0.0);
    let after = |u: &Walked<'_>| -> Option<usize> {
        let mut turns = joints_at.get(&u.ends[1]).into_iter().flatten();
        let turns = turns.find(|j| !u.seam || j.side.is_none_or(|side| beside(u, side)));
        if let Some(j) = turns {
            let mut from = starting.get(&u.ends[1]).into_iter().flatten().copied();
            return from.find(|&i| {
                uses.get(i).is_some_and(|x| {
                    !x.dropped
                        && x.seam != u.seam
                        && (!x.seam || j.side.is_none_or(|side| beside(x, side)))
                })
            });
        }
        let mut next = u.next;
        for _ in 0..uses.len() {
            let x = uses.get(next)?;
            if !x.dropped {
                return Some(next);
            }
            let mut twins = of_edge.get(&x.edge_use.edge)?.iter();
            next = uses.get(*twins.find(|i| **i != next)?)?.next;
        }
        None
    };
    // Which loop each use is in, as they are walked.
    let mut of: Vec<Option<usize>> = vec![None; uses.len()];
    let mut run: Vec<EdgeUse> = Vec::with_capacity(live);
    let mut runs = 0_usize;
    for start in 0..uses.len() {
        if of.get(start) != Some(&None) || uses.get(start).is_none_or(|u| u.dropped) {
            continue;
        }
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
            let on = of_edge.get(&e).into_iter().flatten();
            on.filter_map(|&i| of.get(i).copied()).collect::<Vec<_>>()
        };
        let mut between: Vec<EdgeId> = Vec::new();
        let mut asked: BTreeSet<EdgeId> = BTreeSet::new();
        for u in uses.iter().filter(|u| u.seam && !u.dropped) {
            let e = u.edge_use.edge;
            if asked.insert(e) && matches!(sides(e).as_slice(), [a, b] if a != b) {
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
pub(super) use tests::{Side, stopping_after, tick, walled};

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
    use std::sync::{Arc, Mutex};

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

    /// The runs stopped during a plan, each known by its own [`Stop`], and how many more looks
    /// [`Reading::walk`] takes at it before it is set.
    static LOOKS: Mutex<Vec<(usize, usize)>> = Mutex::new(Vec::new());

    /// Runs `f` with a stop that is set once it was looked at `looks` times.
    pub(in crate::seam) fn stopping_after<T>(
        looks: Option<usize>,
        f: impl FnOnce(&Stop) -> T,
    ) -> T {
        let stop = Stop::new();
        let key = std::ptr::from_ref(&stop) as usize;
        LOOKS.lock().unwrap().extend(looks.map(|n| (key, n)));
        let made = f(&stop);
        LOOKS.lock().unwrap().retain(|r| r.0 != key);
        made
    }

    /// Sets `stop` once as many looks as [`LOOKS`] says were taken.
    pub(in crate::seam) fn tick(stop: &Stop) {
        let key = std::ptr::from_ref(stop) as usize;
        let mut runs = LOOKS.lock().unwrap();
        if let Some(run) = runs.iter_mut().find(|r| r.0 == key) {
            match run.1.checked_sub(1) {
                Some(left) => run.1 = left,
                None => stop.set(),
            }
        }
    }

    /// The debt the tests' sampled bounds owe.
    const DEBT: Owed = Owed::SampledTrace;

    /// An edge of a window: from its corner to the next, straight in the chart, or by these poles
    /// between; and the sampled gap recorded, `None` for one known to the zone.
    #[derive(Clone, Default)]
    pub(in crate::seam) struct Side {
        pub(in crate::seam) by: Vec<[f64; 2]>,
        pub(in crate::seam) sampled: Option<f64>,
        /// The curve goes by these instead of by the pcurve's poles.
        pub(in crate::seam) curve: Option<Vec<[f64; 2]>>,
        /// How many chords the curve has from each pole to the next; `None` for 512.
        pub(in crate::seam) chords: Option<u32>,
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
        let (d, face) = walled(corners, sides, shared, back);
        planned(&d, face, &mut Budget::unlimited())
    }

    /// What [`plan`] says of this wall on this budget: how many cuts, and what they owe.
    fn planned(
        d: &Draft,
        face: FaceId,
        budget: &mut Budget,
    ) -> Result<(Option<usize>, Vec<Owed>), SeamError> {
        let res = Document::default().resolution();
        let seams = seam_edges(d, face, res.zone().mm()).unwrap();
        let stop = Stop::new();
        let (a, owed) = plan(
            d,
            (face, None),
            (&seams, &mut crate::seam::SeamSpeeds::default()),
            None,
            &[],
            res,
            (budget, &stop, true),
        )?;
        Ok((a.map(|a| a.pieces.iter().map(|p| p.cuts.len()).sum()), owed))
    }

    /// The wall of [`window`].
    pub(in crate::seam) fn walled(
        corners: &[[f64; 2]],
        sides: &[Side],
        shared: Option<usize>,
        back: bool,
    ) -> (Draft, FaceId) {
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
                    let chords = side.chords.unwrap_or(512);
                    for k in 1..=chords {
                        let s = f64::from(k) / f64::from(chords);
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
        (d, face)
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
                chords: None,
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

    /// The wall of [`window`] whose window's upper edge is recorded 2e-6 off its pcurve, and is `bump`
    /// off it half way to each corner. Its curve has `chords` chords from each pole to the next.
    fn bumped(bump: f64, chords: u32) -> (Draft, FaceId) {
        let corners = [[-0.02, 1.0], [0.02, 1.0], [0.02, 2.0], [-0.02, 2.0]];
        let none = Side::default();
        let upper = Side {
            chords: Some(chords),
            by: vec![[0.01, 2.0 + bump], [0.0, 2.0], [-0.01, 2.0 - bump]],
            sampled: Some(2e-6),
            curve: Some(vec![[0.01, 2.0], [0.0, 2.0], [-0.01, 2.0]]),
        };
        walled(
            &corners,
            &[none.clone(), none.clone(), upper, none],
            None,
            false,
        )
    }

    /// A window's upper edge recorded 2e-6 off its pcurve, and 0.03 off it half way to each corner: the
    /// proof finds the record false, and the reading within it does not stand.
    #[test]
    fn a_sampled_gap_proved_too_small_places_no_cut() {
        let with = |bump: f64| {
            let (d, face) = bumped(bump, 512);
            planned(&d, face, &mut Budget::unlimited())
        };
        assert_eq!(with(0.0), Ok((Some(2), vec![])));
        let false_record = with(0.03);
        assert!(
            matches!(false_record, Err(SeamError::Undecided { .. })),
            "{false_record:?}"
        );
    }

    /// The same two windows on every limit up to the whole work: each has the answer it has without a
    /// limit, or is out of budget. A limit too short for the proof places no cut on the record alone.
    #[test]
    fn a_short_limit_places_no_cut_on_an_unproved_gap() {
        for bump in [0.0, 0.03] {
            let (d, face) = bumped(bump, 16);
            let run = |grant: u64| {
                let mut budget = Budget::new(grant);
                (planned(&d, face, &mut budget), budget.used())
            };
            let (whole, all) = run(u64::MAX);
            for grant in 0..all {
                let got = run(grant).0;
                assert!(
                    matches!(got, Err(SeamError::Unread { stopped: false, .. })) || got == whole,
                    "{bump}, {grant} of {all}: {got:?}"
                );
            }
            assert_eq!(run(all), (whole, all), "{bump}");
        }
    }

    /// A wall whose seam is in 64 pieces, whole and with a window across it: the plan asks the stop at
    /// every piece, and ends wherever it is set; it ends as short on every grant below what it takes, and
    /// takes a unit or more for each piece and each use of the window read against it. The window's cuts
    /// are those of the seam in one piece, and the pieces inside it go.
    #[test]
    fn a_plan_over_many_pieces_is_paid_for_and_can_be_stopped() {
        const PIECES: usize = 64;
        let corners = [[-0.2, 1.0], [0.2, 1.0], [0.2, 7.0], [-0.2, 7.0]];
        let sides = [const {
            Side {
                by: Vec::new(),
                sampled: None,
                curve: None,
                chords: None,
            }
        }; 4];
        let res = Document::default().resolution();
        for open in [false, true] {
            let (mut d, face) = walled(&corners, &sides, None, false);
            if !open {
                d.edit_face(face, |f| f.loops.truncate(1)).unwrap();
            }
            let one = seam_edges(&d, face, res.zone().mm()).unwrap();
            let cuts: Vec<f64> = (1..PIECES)
                .map(|i| 9.0 * i as f64 / PIECES as f64)
                .collect();
            d.split_edge_at(one[0].edge, &cuts).unwrap();
            let seams = seam_edges(&d, face, res.zone().mm()).unwrap();
            assert_eq!(seams.len(), PIECES);
            let run = |grant: u64, looks: Option<usize>| {
                let (mut budget, stop) = (Budget::new(grant), Stop::new());
                let key = std::ptr::from_ref(&stop) as usize;
                LOOKS.lock().unwrap().extend(looks.map(|n| (key, n)));
                let of = (&mut budget, &stop, true);
                let got = plan(
                    &d,
                    (face, None),
                    (&seams, &mut crate::seam::SeamSpeeds::default()),
                    None,
                    &[],
                    res,
                    of,
                );
                LOOKS.lock().unwrap().retain(|r| r.0 != key);
                (got, budget.used())
            };
            let (whole, all) = run(u64::MAX, None);
            let whole = whole.unwrap().0;
            assert!(all >= (PIECES * if open { 5 } else { 1 }) as u64, "{all}");
            match whole {
                None => assert!(!open),
                Some(a) => {
                    assert!(open);
                    let cuts: usize = a.pieces.iter().map(|p| p.cuts.len()).sum();
                    let kept = a.pieces.iter().filter(|p| p.kept || !p.cuts.is_empty());
                    // 1 and 7 of 9 stand in the pieces 7 and 49 of 64
                    assert_eq!((cuts, kept.count()), (2, 8 + PIECES - 49));
                    assert_eq!(a.gone.len(), 42);
                }
            }
            for looks in 0..PIECES {
                let stopped = run(u64::MAX, Some(looks)).0;
                assert!(
                    matches!(stopped, Err(SeamError::Unread { stopped: true, .. })),
                    "{looks}"
                );
            }
            for part in 0..16 {
                let short = run(all * part / 16, None).0;
                assert!(
                    matches!(short, Err(SeamError::Unread { stopped: false, .. })),
                    "{part}"
                );
            }
        }
    }

    /// A window whose one side goes `n` times to and fro across the seam on its way up, and the plan of
    /// its cuts, `n` and one each for the sides below and above.
    fn zigzag(n: usize) -> (Draft, FaceId, Across) {
        const OFF: f64 = 5e-4;
        let corners = [[-3.0 * OFF, 1.0], [OFF, 1.0], [OFF, 7.0], [-3.0 * OFF, 7.0]];
        // chords of at most 1e-3 rad
        let plain = Side {
            chords: Some(2),
            ..Side::default()
        };
        let up = |i: usize| {
            let off = if i.is_multiple_of(2) { OFF } else { -OFF };
            [off, 1.0 + 6.0 * i as f64 / n as f64]
        };
        let side = Side {
            by: (1..n).map(up).collect(),
            ..plain.clone()
        };
        let sides = [plain.clone(), side, plain.clone(), plain];
        let (d, face) = walled(&corners, &sides, None, false);
        let res = Document::default().resolution();
        let seams = seam_edges(&d, face, res.zone().mm()).unwrap();
        let of = (&mut Budget::unlimited(), &Stop::new(), true);
        let a = plan(
            &d,
            (face, None),
            (&seams, &mut crate::seam::SeamSpeeds::default()),
            None,
            &[],
            res,
            of,
        )
        .unwrap()
        .0;
        (d, face, a.unwrap())
    }

    fn uses(d: &Draft, face: FaceId) -> usize {
        let loops = &d.face(face).unwrap().record().loops;
        loops.iter().map(|l| l.uses.len()).sum()
    }

    /// Every split goes over the uses the face has by then: with `c` cuts of an edge and `c` of the seam
    /// they are paid for one by one, each before it is made, as many as it goes over and copies. A payment
    /// refused is the last one asked.
    #[test]
    fn each_split_is_paid_for_by_the_uses_there_are_by_then() {
        let mut work = Vec::new();
        for n in [64, 128, 256] {
            let (d, face, a) = zigzag(n);
            let (u, c) = (uses(&d, face), n + 2);
            assert_eq!(u, 8);
            let run = |until: usize| {
                let (mut d, mut paid) = (d.clone(), Vec::new());
                let got = write_as(&mut d, face, &a, &mut |k| {
                    if paid.len() == until {
                        return Err(SeamError::Unread {
                            face,
                            stopped: true,
                        });
                    }
                    paid.push(k);
                    Ok(())
                });
                (got.map(|_| uses(&d, face)), paid)
            };
            let (whole, paid) = run(usize::MAX);
            // the edge's splits add a use each, the seam's two
            assert_eq!(whole, Ok(u + 3 * c));
            let edge = (0..c).map(|i| u + i);
            let seam = (0..c).map(|i| u + c + 2 * i);
            let over: Vec<usize> = edge.chain(seam).collect();
            let visited: usize = over.iter().sum();
            assert_eq!(visited, 2 * u * c + (5 * c * c - 3 * c) / 2);
            let splits: Vec<usize> = over.iter().map(|k| 2 * k).collect();
            assert_eq!(paid[1..=2 * c], splits);
            assert_eq!(paid.len(), 2 * c + 2);
            work.push(paid.iter().sum::<usize>());
            for until in (0..paid.len()).step_by(17) {
                let (stopped, asked) = run(until);
                assert!(matches!(stopped, Err(SeamError::Unread { .. })), "{until}");
                assert_eq!(asked, paid[..until]);
            }
        }
        // twice the cuts take about four times the work, and it says so
        for w in work.windows(2) {
            assert!(w[1] > 3 * w[0] && w[1] < 5 * w[0], "{work:?}");
        }
    }

    /// The same through the paid entry: a grant that covers the plan and a part of the writing ends in
    /// the writing, less than one split past the grant, and a stop is heard there; the draft stays as it
    /// was.
    #[test]
    fn a_short_grant_and_a_stop_end_inside_the_writing() {
        let doc = Document::default();
        let (d, face, a) = zigzag(128);
        let cut = |grant: u64, looks: Option<usize>| {
            let (mut next, mut budget, stop) = (d.clone(), Budget::new(grant), Stop::new());
            let key = std::ptr::from_ref(&stop) as usize;
            LOOKS.lock().unwrap().extend(looks.map(|n| (key, n)));
            let got =
                super::super::cut_across_holes_paid(&mut next, face, &doc, &mut budget, &stop);
            LOOKS.lock().unwrap().retain(|r| r.0 != key);
            assert_eq!(next.edge_slots(), d.edge_slots());
            assert_eq!(uses(&next, face), 8);
            (got, budget.used())
        };
        let mut writing = 0;
        let whole = write_as(&mut d.clone(), face, &a, &mut |k| {
            writing += k as u64;
            Ok(())
        });
        assert!(!whole.unwrap().is_empty(), "stretches between two loops");
        // the units paid at each look; the writing starts where a payment for its pieces and cuts is
        // followed by those of splits over 8, 9 and 10 uses
        let mut paid: Vec<u64> = (0..5).map(|looks| cut(u64::MAX, Some(looks)).1).collect();
        while !paid.ends_with(&[0, 131, 147, 165, 185].map(|k| k + paid[paid.len() - 5])) {
            assert!(paid.len() < 5000, "{paid:?}");
            paid.push(cut(u64::MAX, Some(paid.len())).1);
        }
        let before = paid.len() - 5;
        let start = paid[before];
        assert!(writing > 260 * 260, "{writing}");
        for part in 1..8 {
            let grant = start + writing * part / 8;
            let (short, used) = cut(grant, None);
            let ended = SeamError::Unread {
                face,
                stopped: false,
            };
            assert_eq!(short, Err(ended), "{part}");
            assert!(used < grant + 2 * (8 + 3 * 130), "{used} of {grant}");
        }
        for looks in (before..before + 260).step_by(13) {
            let (stopped, used) = cut(u64::MAX, Some(looks));
            let ended = SeamError::Unread {
                face,
                stopped: true,
            };
            assert_eq!(stopped, Err(ended), "{looks}");
            assert!(used <= start + writing, "{looks}: {used}");
        }
    }
}
