// Written for solidcorex. Apache-2.0.
//! The frames a section blend takes: from a polyline, or from a chain of a body's edges with
//! the support face's shape read along the leave direction, and the turns that pair open
//! sections end to nearer end.
//!
//! **Stations** are at even arc length along the chain or polyline, its two ends included. An
//! edge's arc length is a five-point Gauss rule over 16 equal pieces of its interval (exact for
//! a line and a circle, whose speeds are constant here, and to rounding for a smooth curve's
//! placement, which only places the stations); a station's parameter is found by bisection on
//! it. The placement is the sampling of the section, not a truth: the blend passes through
//! whatever stations it is given.
//!
//! **A frame** is the station's point, the leave direction in the support face's tangent plane
//! (`w`), and the curvature vector and its arc-length derivative of the face's curve through
//! the point along `w`. The uv is the support face's use's pcurve at the edge's parameter (the
//! pin projected the point back onto the surface); `S_u du + S_v dv = w` is solved by its
//! normal equations, and the derivatives up to third order are read on one span of the surface,
//! the face's own at the station ([`KeptSide`]): the one `w` runs into where it runs over the face,
//! the one behind it where it leaves the face. The span past a trimmed edge that lies on a knot
//! is no part of the face, and may bend another way.

use std::collections::BTreeSet;

use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, FaceId, Use, UseGeom};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{KeptSide, Leaving, Surface};

use super::error::{SheetBlendError, SheetBlendRefusal, SheetBlendUnsupported, refused};
use super::uses::{KNOTS_A_UNIT, READ, Uses, Work, unpaid};
use crate::blend::{EndOrder, MIN_STATIONS, SectionFrame};

/// The even pieces of an edge's interval its arc length is summed over, besides those its knots cut.
const PIECES: usize = 16;
/// The five-point Gauss-Legendre nodes on `[-1, 1]` and their weights.
const GAUSS: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];
/// Bisection steps placing a station within a piece: the piece's interval halved to below
/// one rounding of it.
const BISECTIONS: usize = 60;

fn finite(v: Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

/// The frames of a section given by `points` in order, the polyline through them: at
/// `stations` stations of even arc length along it, its first and last points included, each
/// the station's point with `leave` as given and no bend (nothing lies behind such a section
/// for the blend to continue). A point repeating the one before adds no length.
///
/// # Errors
///
/// [`SheetBlendRefusal::Stations`] for fewer than two stations or points;
/// [`SheetBlendRefusal::NotFinite`] for a point or `leave` that is not finite, or a polyline
/// whose length is not positive and finite.
pub fn point_frames(
    points: &[Point3],
    leave: Vec3,
    stations: usize,
) -> Result<Vec<SectionFrame>, SheetBlendError> {
    if stations < MIN_STATIONS {
        return Err(refused(SheetBlendRefusal::Stations { count: stations }));
    }
    if points.len() < 2 {
        return Err(refused(SheetBlendRefusal::Stations {
            count: points.len(),
        }));
    }
    if !(finite(leave) && points.iter().all(|p| p.is_finite())) {
        return Err(refused(SheetBlendRefusal::NotFinite));
    }
    let lengths: Vec<f64> = points.windows(2).map(dist).collect();
    let total: f64 = lengths.iter().sum();
    if !(total.is_finite() && total > 0.0) {
        return Err(refused(SheetBlendRefusal::NotFinite));
    }
    let frame = |p| SectionFrame {
        leave,
        ..SectionFrame::at(p)
    };
    let (mut walked, mut seg) = (0.0, 0);
    let mut out = Vec::with_capacity(stations);
    #[allow(clippy::cast_precision_loss)] // a count of stations
    let last = (stations - 1) as f64;
    for i in 0..stations {
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let want = total * i as f64 / last;
        while let Some(&l) = lengths.get(seg) {
            if walked + l < want && seg + 2 < points.len() {
                walked += l;
                seg += 1;
            } else {
                break;
            }
        }
        let p = match (i, points.get(seg), points.get(seg + 1), lengths.get(seg)) {
            (0, ..) => points.first().copied(),
            (i, ..) if i + 1 == stations => points.last().copied(),
            (_, Some(&a), Some(&b), Some(&l)) if l > 0.0 => {
                Some(a.lerp(b, ((want - walked) / l).clamp(0.0, 1.0)))
            }
            (_, Some(&a), ..) => Some(a),
            _ => None,
        };
        out.push(frame(p.ok_or(SheetBlendError::Defect {
            why: "a station past the polyline",
        })?));
    }
    Ok(out)
}

fn dist(w: &[Point3]) -> f64 {
    match w {
        [a, b] => a.distance(*b),
        _ => 0.0,
    }
}

/// Which open sections to turn so each runs the way the one before it does (after its own
/// turn): section `i` with ends `s, e` is turned when `|s - s'| + |e - e'| > |s - e'| + |e - s'|`
/// for the one before's ends `s', e'`. The first is never turned.
///
/// # Errors
///
/// [`SheetBlendRefusal::NotFinite`] for an end that is not finite;
/// [`SheetBlendUnsupported::ClosedSection`] for a section whose ends are within the
/// document's resolution of each other.
pub fn open_section_turns(
    ends: &[[Point3; 2]],
    doc: &Document,
) -> Result<Vec<bool>, SheetBlendError> {
    let zone = doc.resolution().zone().mm();
    let mut before: Option<[Point3; 2]> = None;
    let mut out = Vec::with_capacity(ends.len());
    for (section, &[s, e]) in ends.iter().enumerate() {
        if !(s.is_finite() && e.is_finite()) {
            return Err(refused(SheetBlendRefusal::NotFinite));
        }
        if s.distance(e) <= zone {
            return Err(SheetBlendError::Unsupported(
                SheetBlendUnsupported::ClosedSection { section },
            ));
        }
        let turn = before.is_some_and(|[ps, pe]| {
            s.distance(ps) + e.distance(pe) > s.distance(pe) + e.distance(ps)
        });
        before = Some(if turn { [e, s] } else { [s, e] });
        out.push(turn);
    }
    Ok(out)
}

/// The frames of a section held by position alone (an interior section, or an end at G0): the
/// chain `chain` of `body` at the stations [`section_frames`] puts on it (the same walk, the
/// same arc lengths), each the station's point leaving along `leave` made a unit vector, with
/// no bend (the pin's `section_positions`, #23379). No face is read, so `leave` may lie in none.
///
/// # Errors
///
/// [`SheetBlendRefusal::Stations`] for fewer than two stations;
/// [`SheetBlendRefusal::NotFinite`] for a `leave` that is not finite or of no length; the
/// chain's refusals ([`SheetBlendRefusal::NoChain`], [`SheetBlendRefusal::NotEdge`],
/// [`SheetBlendRefusal::NotChained`]).
pub fn section_positions(
    body: &Brep,
    chain: &[EdgeId],
    leave: Vec3,
    stations: usize,
) -> Result<Vec<SectionFrame>, SheetBlendError> {
    if stations < MIN_STATIONS {
        return Err(refused(SheetBlendRefusal::Stations { count: stations }));
    }
    if !finite(leave) {
        return Err(refused(SheetBlendRefusal::NotFinite));
    }
    let leave = leave
        .normalized()
        .map(Vec3::from)
        .ok_or(refused(SheetBlendRefusal::NotFinite))?;
    Ok(Walk::new(body, chain)?
        .stations(stations)?
        .iter()
        .map(|s| SectionFrame {
            leave,
            ..SectionFrame::at(s.p)
        })
        .collect())
}

/// The frames of a section that is the edge chain `chain` of `body`, leaving along `leave`:
/// at `stations` stations of even arc length, the chain's point and the shape of the support
/// face's curve along `leave` projected into its tangent plane.
///
/// The support face is the face bounding every chain edge whose tangent plane at the first
/// edge's middle keeps most of `leave` (the length of its projection, `leave` taken unit); it
/// must keep at least `min_in_plane` (in `[0, 1]`). A chain no one face bounds throughout (a
/// tube's rim along the halves of its wall) takes for each edge the face of its own keeping most
/// of `leave` at that edge's middle, and each station reads its edge's face.
///
/// # Errors
///
/// [`SheetBlendRefusal::Stations`], [`SheetBlendRefusal::NotFinite`] for a `leave` or
/// `min_in_plane` that is not finite, of no length or outside `[0, 1]`; the chain's refusals
/// ([`SheetBlendRefusal::NoChain`], [`SheetBlendRefusal::NotEdge`],
/// [`SheetBlendRefusal::NotChained`], [`SheetBlendRefusal::NoFace`]);
/// [`SheetBlendRefusal::NoSupport`] when no face keeps `min_in_plane` of `leave`, or `leave`
/// is normal to the support face at a station.
pub fn section_frames(
    body: &Brep,
    chain: &[EdgeId],
    leave: Vec3,
    stations: usize,
    min_in_plane: f64,
) -> Result<Vec<SectionFrame>, SheetBlendError> {
    // no side is chosen along a given direction, and the caller gives no budget
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let work = (&mut budget, &stop);
    frames_leaving(
        body,
        chain,
        leave,
        stations,
        min_in_plane,
        Leave::Along,
        work,
    )
}

/// The frames of a section that is the edge chain `chain` of `body`, leaving the support face
/// square to the chain on the side `toward` points to (the pin's `Leave::Across`): as
/// [`section_frames`], with the leave direction at each station the face's direction across
/// the chain (`n x t`, `n` the face's normal and `t` the chain's tangent there), out of the face
/// or over it all along the chain: the side `toward` lies on for the chain as a whole, out where
/// it lies on neither (a flat ring). A blend through these frames carries the face on past its
/// edge and meets faces that run square to the chain without a corner, wherever the other side
/// stands along the chain.
///
/// The support face is chosen as [`section_frames`] chooses it, by how much of `toward` its
/// tangent plane keeps. The face of a chain that runs once round a free boundary of one face (a
/// ring's rim, no seam) needs no minimum of it, also straight below the other sheet.
///
/// # Errors
///
/// As [`section_frames`], with [`SheetBlendRefusal::NoSupport`] also where the chain runs
/// along the support face's normal (no direction across it) at a station, and
/// [`SheetBlendError::Surface`] where `budget` runs out or `stop` is asked while the support
/// faces and the side are chosen.
pub fn section_frames_across(
    body: &Brep,
    chain: &[EdgeId],
    toward: Vec3,
    stations: usize,
    min_in_plane: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<SectionFrame>, SheetBlendError> {
    let work = (budget, stop);
    frames_leaving(
        body,
        chain,
        toward,
        stations,
        min_in_plane,
        Leave::Across,
        work,
    )
}

/// How a chain's frames leave their support face: along the given direction projected into
/// the tangent plane, or square to the chain on that direction's side (the pin's
/// `bridge::Leave`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Leave {
    /// Along the given direction.
    Along,
    /// Square to the chain, on the side the given direction lies on for the whole chain.
    Across,
}

fn frames_leaving(
    body: &Brep,
    chain: &[EdgeId],
    leave: Vec3,
    stations: usize,
    min_in_plane: f64,
    how: Leave,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Vec<SectionFrame>, SheetBlendError> {
    if stations < MIN_STATIONS {
        return Err(refused(SheetBlendRefusal::Stations { count: stations }));
    }
    if !(finite(leave) && min_in_plane.is_finite() && (0.0..=1.0).contains(&min_in_plane)) {
        return Err(refused(SheetBlendRefusal::NotFinite));
    }
    let leave = leave
        .normalized()
        .map(Vec3::from)
        .ok_or(refused(SheetBlendRefusal::NotFinite))?;
    let mut uses = Uses::new(body, budget, stop);
    let walk = match how {
        Leave::Along => Walk::new(body, chain)?,
        Leave::Across => Walk::paid(body, chain, &mut uses.work)?,
    };
    // One support face bounding every edge where there is one (the one keeping most of `leave`
    // at the first edge's middle); a chain along several faces (a tube's rim along the halves of
    // its wall) takes, for each edge, the face of its own that keeps most of `leave` at that
    // edge's middle (the pin's `support_faces`).
    let stations = walk.stations(stations)?;
    let common = if walk.faces.is_empty() {
        None
    } else {
        Some(walk.common_support(&mut uses, leave, min_in_plane, how)?)
    };
    let mut faces = Vec::new();
    let out = match how {
        // each run's face is looked for when a station falls on it
        Leave::Along => {
            faces.resize(walk.runs.len(), common);
            true
        }
        Leave::Across => {
            // the stations run on along the chain
            let mut next = stations.iter().peekable();
            for run in 0..walk.runs.len() {
                uses.work.charge(1)?;
                let mut stood = false;
                while next.next_if(|s| s.run <= run).is_some() {
                    uses.work.charge(1)?;
                    stood = true;
                }
                // a run no station falls on need not have a face that holds enough of `leave`,
                // but where its way is not determined, neither is what it says of the side the
                // chain is left on
                faces.push(match common {
                    Some(f) => Some(f),
                    None => match walk.own_support(&mut uses, run, leave, min_in_plane) {
                        Ok(f) => Some(f),
                        Err(e) if stood || e.ends_the_choice() => return Err(e),
                        Err(_) => None,
                    },
                });
            }
            walk.leaves_outward(&mut uses, faces.iter().copied(), leave)?
        }
    };
    stations
        .iter()
        .map(|s| {
            let slot = faces.get_mut(s.run).ok_or(SheetBlendError::Defect {
                why: "a station's run",
            })?;
            let face = match *slot {
                Some(f) => f,
                None => *slot.insert(walk.own_support(&mut uses, s.run, leave, min_in_plane)?),
            };
            let on = walk.on_face(body, face, s)?;
            let w = match how {
                Leave::Along => leave,
                Leave::Across => across(&on, out)?,
            };
            frame_at(on.surface, on.uv, s.p, w, &on.within)
        })
        .collect()
}

/// The direction square to the edge at `on` in the face's tangent plane, out of the face or, not
/// `out`, over it. An edge along the face's normal has none.
pub(super) fn across(on: &On<'_>, out: bool) -> Result<Vec3, SheetBlendError> {
    let w = on.outward().ok_or(refused(SheetBlendRefusal::NoSupport))?;
    Ok(if out { w } else { -w })
}

/// The frames of a section that is the edge chain `chain` of `body`, leaving the support face
/// outward across the chain: as [`section_frames`], with the leave direction at each station
/// the face's own direction out across the edge (square to it in the face's tangent plane,
/// away from the face), so a blend through the frames continues the face past its edge.
///
/// The support face is the face bounding every chain edge; where several do, the one whose
/// outward direction at the first edge's middle runs furthest along `toward` (the way the
/// blend goes). A face using an edge twice (a seam) is left across its first use.
///
/// # Errors
///
/// As [`section_frames`], with [`SheetBlendRefusal::NotFinite`] for a `toward` that is not
/// finite or of no length.
pub fn section_frames_outward(
    body: &Brep,
    chain: &[EdgeId],
    toward: Vec3,
    stations: usize,
) -> Result<Vec<SectionFrame>, SheetBlendError> {
    if stations < MIN_STATIONS {
        return Err(refused(SheetBlendRefusal::Stations { count: stations }));
    }
    if toward.normalized().is_none() || !finite(toward) {
        return Err(refused(SheetBlendRefusal::NotFinite));
    }
    // the caller gives no budget
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut uses = Uses::new(body, &mut budget, &stop);
    let walk = Walk::paid(body, chain, &mut uses.work)?;
    Ok(walk.outward(&mut uses, toward, stations)?.frames)
}

/// The frames of a walked chain that leaves a face outward, and what they were read from.
pub(super) struct Outward<'b> {
    /// The face left.
    pub(super) face: Face<'b>,
    /// Its first use of the chain's first edge.
    pub(super) used: Use<'b>,
    pub(super) stations: Vec<Station>,
    pub(super) frames: Vec<SectionFrame>,
}

impl Walk {
    /// [`section_frames_outward`] on this walk, for a blend that holds its order: a term above
    /// that order may be that of another panel where the face's side is not determined, and is not
    /// to be read. Each face asked for and each station is paid from `uses` before it is read.
    pub(super) fn outward<'b>(
        &self,
        uses: &mut Uses<'b, '_>,
        toward: Vec3,
        stations: usize,
    ) -> Result<Outward<'b>, SheetBlendError> {
        if stations < MIN_STATIONS {
            return Err(refused(SheetBlendRefusal::Stations { count: stations }));
        }
        let toward = Some(toward)
            .filter(|&t| finite(t))
            .and_then(Vec3::normalized)
            .map(Vec3::from)
            .ok_or(refused(SheetBlendRefusal::NotFinite))?;
        if self.faces.is_empty() {
            return Err(refused(SheetBlendRefusal::NoFace));
        }
        let middle = self.first_middle();
        let mut best: Option<(f64, FaceId)> = None;
        for &f in &self.faces {
            let Some(out) = self.stands(uses, f, &middle)?.and_then(|on| on.outward()) else {
                continue;
            };
            let along = out.dot(toward);
            if best.is_none_or(|(s, _)| along > s) {
                best = Some((along, f));
            }
        }
        let (_, face) = best.ok_or(refused(SheetBlendRefusal::NoFace))?;
        let first = self
            .runs
            .first()
            .ok_or(refused(SheetBlendRefusal::NoChain))?;
        let (left, used) = uses.on(face, first.edge)?;
        let at = self.stations_paid(stations, &mut uses.work)?;
        let mut frames = Vec::with_capacity(at.len());
        for s in &at {
            let run = self.runs.get(s.run).ok_or(SheetBlendError::Defect {
                why: "a station's run",
            })?;
            let (f, u) = uses.on(face, run.edge)?;
            let on = self.on_use(run, f, u, s)?;
            let w = on.outward().ok_or(refused(SheetBlendRefusal::NoSupport))?;
            frames.push(frame_at(on.surface, on.uv, s.p, w, &on.within)?);
        }
        Ok(Outward {
            face: left,
            used,
            stations: at,
            frames,
        })
    }
}

/// A station on a face it bounds.
pub(super) struct On<'b> {
    pub(super) surface: &'b Surface,
    /// Its place on the surface: the use's pcurve at the edge's parameter.
    pub(super) uv: Point2,
    /// The edge's tangent in the use's sense.
    pub(super) tangent: Vec3,
    /// 1 where the use runs along the edge's curve, -1 where back along it.
    pub(super) sense: f64,
    pub(super) within: KeptSide,
}

impl On<'_> {
    /// The surface's natural unit normal, on the face's side of a crease along the edge.
    pub(super) fn normal(&self) -> Option<Vec3> {
        self.within.normal(self.surface, self.uv)
    }

    /// The direction out of the face across the edge: the loops run counter-clockwise about the
    /// surface's natural normal `n`, so the face is on the left, `n x tangent`, and outward is
    /// `tangent x n`.
    pub(super) fn outward(&self) -> Option<Vec3> {
        let out = self.tangent.cross(self.normal()?);
        out.normalized().map(Vec3::from)
    }
}

/// One edge of a walked chain.
#[derive(Debug, Clone)]
pub(super) struct Run {
    pub(super) edge: EdgeId,
    pub(super) curve: Curve,
    pub(super) interval: Extent1d,
    /// Whether the chain runs against the edge's direction.
    pub(super) backwards: bool,
    /// The faces bounding this edge, in id order.
    faces: Vec<FaceId>,
    /// The pieces its arc length is summed over, from the run's start in the chain's direction.
    pieces: Vec<Piece>,
}

/// A station of a chain: its run, the edge's parameter and the point.
#[derive(Debug, Clone, Copy)]
pub(super) struct Station {
    pub(super) run: usize,
    pub(super) t: f64,
    pub(super) p: Point3,
}

/// An edge chain walked for its stations.
pub(super) struct Walk {
    pub(super) runs: Vec<Run>,
    /// The faces bounding every edge, in id order (none when the chain runs along several
    /// faces, each edge bounded by its own).
    pub(super) faces: Vec<FaceId>,
    /// The runs' arc lengths together.
    length: f64,
    /// The face the chain runs once round a boundary of: every edge is used once, by this face
    /// alone (no seam), no edge comes twice, and no vertex but the one the chain closes at.
    circuit: Option<FaceId>,
    /// What the frames read on it have to hold. Only the terms of that order are read on the
    /// face's own side where an edge's way is not determined ([`KeptSide::at`]).
    order: EndOrder,
}

impl Walk {
    /// Walks `chain` of `body`: each edge turned to run on from the one before (the first to
    /// run into the second), by its vertices.
    pub(super) fn new(body: &Brep, chain: &[EdgeId]) -> Result<Self, SheetBlendError> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = Work::new(&mut budget, &stop);
        Self::paid(body, chain, &mut work)
    }

    /// [`Walk::new`], a unit paid for each edge before it is read.
    pub(super) fn paid(
        body: &Brep,
        chain: &[EdgeId],
        work: &mut Work<'_>,
    ) -> Result<Self, SheetBlendError> {
        let first = *chain.first().ok_or(refused(SheetBlendRefusal::NoChain))?;
        let edge_of = |e: EdgeId| {
            body.edge(e)
                .ok_or_else(|| refused(SheetBlendRefusal::NotEdge(e)))
        };
        let mut runs: Vec<Run> = Vec::with_capacity(chain.len());
        let mut at = None;
        let mut faces: Option<Vec<FaceId>> = None;
        let mut length = 0.0;
        let mut circuit: Option<FaceId> = None;
        let (mut once, mut passed) = (true, (BTreeSet::new(), BTreeSet::new()));
        for (i, &e) in chain.iter().enumerate() {
            work.charge(1)?;
            let edge = edge_of(e)?;
            let [s, t] = edge.ends();
            let backwards = match at {
                Some(v) if v == s => false,
                Some(v) if v == t => true,
                Some(_) => return Err(refused(SheetBlendRefusal::NotChained { at: i })),
                None => match chain.get(1) {
                    Some(&next) => {
                        let [ns, nt] = edge_of(next)?.ends();
                        if t == ns || t == nt {
                            false
                        } else if s == ns || s == nt {
                            true
                        } else {
                            return Err(refused(SheetBlendRefusal::NotChained { at: 1 }));
                        }
                    }
                    None => false,
                },
            };
            at = Some(if backwards { s } else { t });
            // counted by fin: a seam is used twice by its one face
            let mut fins = edge.fins();
            once =
                once && match (fins.next(), fins.next()) {
                    (Some(fin), None) => *circuit.get_or_insert(fin.face) == fin.face,
                    _ => false,
                } && passed.0.insert(e)
                    && passed.1.insert(if backwards { t } else { s });
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Err(refused(SheetBlendRefusal::NotEdge(e)));
            };
            let mut own: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            own.sort_unstable();
            own.dedup();
            if own.is_empty() {
                return Err(refused(SheetBlendRefusal::NoFace));
            }
            faces = Some(match faces {
                None => own.clone(),
                Some(f) => f.into_iter().filter(|x| own.contains(x)).collect(),
            });
            let run = Run {
                faces: own,
                edge: e,
                curve: curve.clone(),
                interval: *interval,
                backwards,
                pieces: pieces_of(curve, *interval, backwards, work)?,
            };
            length += run.length();
            runs.push(run);
        }
        let faces = faces.unwrap_or_default();
        let start = edge_of(first)?.ends();
        let start = match runs.first() {
            Some(r) if r.backwards => start[1],
            _ => start[0],
        };
        Ok(Self {
            runs,
            faces,
            length,
            circuit: circuit.filter(|_| once && at == Some(start)),
            order: EndOrder::G3,
        })
    }

    /// The walk for frames that have to hold `order` alone.
    pub(super) fn holding(self, order: EndOrder) -> Self {
        Self { order, ..self }
    }

    /// The first edge's middle (by parameter), as a station.
    pub(super) fn first_middle(&self) -> Station {
        let (t, p) = self
            .runs
            .first()
            .map_or((0.0, Point3::new(0.0, 0.0, 0.0)), |r| {
                let t = 0.5 * (r.interval.min() + r.interval.max());
                (t, r.curve.point(t))
            });
        Station { run: 0, t, p }
    }

    /// The face of `from` whose tangent plane at `s` keeps most of the unit `leave`, at least
    /// `min_in_plane` of it.
    pub(super) fn support(
        &self,
        uses: &mut Uses<'_, '_>,
        from: &[FaceId],
        s: &Station,
        leave: Vec3,
        min_in_plane: f64,
    ) -> Result<FaceId, SheetBlendError> {
        let mut best: Option<(f64, FaceId)> = None;
        for &f in from {
            let keeps = self.stands(uses, f, s)?.and_then(|on| {
                let n = on.normal()?;
                Some((leave - n * leave.dot(n)).length())
            });
            let Some(keeps) = keeps else {
                continue;
            };
            if best.is_none_or(|(b, _)| keeps > b) {
                best = Some((keeps, f));
            }
        }
        match best {
            Some((keeps, f)) if keeps >= min_in_plane && keeps > 0.0 => Ok(f),
            _ => Err(refused(SheetBlendRefusal::NoSupport)),
        }
    }

    /// The one face that bounds the whole chain and holds enough of `toward` at the first edge's
    /// middle ([`Walk::support`]).
    ///
    /// Leaving [`Leave::Across`], the face of a chain that runs once round a free boundary of it
    /// needs no minimum projection (a ring under a hexagon whose middle is right above its own):
    /// there is no other face to choose, and [`Walk::leaves_outward`] says the side.
    pub(super) fn common_support(
        &self,
        uses: &mut Uses<'_, '_>,
        toward: Vec3,
        min_in_plane: f64,
        how: Leave,
    ) -> Result<FaceId, SheetBlendError> {
        let middle = self.first_middle();
        match self.support(uses, &self.faces, &middle, toward, min_in_plane) {
            Err(e) if !e.ends_the_choice() => match self.circuit {
                Some(face) if how == Leave::Across => Ok(face),
                _ => Err(e),
            },
            found => found,
        }
    }

    /// [`Walk::support`] of run `run` among its own faces, at its middle.
    pub(super) fn own_support(
        &self,
        uses: &mut Uses<'_, '_>,
        run: usize,
        leave: Vec3,
        min_in_plane: f64,
    ) -> Result<FaceId, SheetBlendError> {
        let r = self.runs.get(run).ok_or(SheetBlendError::Defect {
            why: "a station's run",
        })?;
        let t = 0.5 * (r.interval.min() + r.interval.max());
        let middle = Station {
            run,
            t,
            p: r.curve.point(t),
        };
        self.support(uses, &r.faces, &middle, leave, min_in_plane)
    }

    /// The total arc length.
    pub(super) const fn length(&self) -> f64 {
        self.length
    }

    /// `count` stations at even arc length, the chain's ends included.
    pub(super) fn stations(&self, count: usize) -> Result<Vec<Station>, SheetBlendError> {
        unpaid(|work| self.stations_paid(count, work))
    }

    /// [`Walk::stations`], each paid for before it is found.
    pub(super) fn stations_paid(
        &self,
        count: usize,
        work: &mut Work<'_>,
    ) -> Result<Vec<Station>, SheetBlendError> {
        let total = self.length();
        if !(total.is_finite() && total > 0.0) {
            return Err(refused(SheetBlendRefusal::NotFinite));
        }
        let mut out = Vec::new();
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let last = (count - 1) as f64;
        let (mut run, mut walked) = (0, 0.0);
        for i in 0..count {
            work.charge(READ)?;
            #[allow(clippy::cast_precision_loss)] // a count of stations
            let want = total * i as f64 / last;
            while let Some(r) = self.runs.get(run) {
                let l = r.length();
                if walked + l < want && run + 1 < self.runs.len() {
                    walked += l;
                    run += 1;
                } else {
                    break;
                }
            }
            let r = self.runs.get(run).ok_or(SheetBlendError::Defect {
                why: "a station past the chain",
            })?;
            let t = if i == 0 {
                r.chain_start()
            } else if i + 1 == count {
                r.chain_end()
            } else {
                r.parameter_at(want - walked)
            };
            out.push(Station {
                run,
                t,
                p: r.curve.point(t),
            });
        }
        Ok(out)
    }

    /// The station `s` on `face`, a face to be chosen from: `None` where it is none for the
    /// chain.
    ///
    /// # Errors
    ///
    /// [`SheetBlendRefusal::NoWay`]: the choice is then not decided, and the face is not passed
    /// over for another. [`SheetBlendError::Surface`] where `uses` has no budget left or is
    /// stopped.
    fn stands<'b>(
        &self,
        uses: &mut Uses<'b, '_>,
        face: FaceId,
        s: &Station,
    ) -> Result<Option<On<'b>>, SheetBlendError> {
        let run = self.runs.get(s.run).ok_or(SheetBlendError::Defect {
            why: "a station's run",
        })?;
        let on = uses.on(face, run.edge);
        match on.and_then(|(f, u)| self.on_use(run, f, u, s)) {
            Ok(on) => Ok(Some(on)),
            Err(e) if e.ends_the_choice() => Err(e),
            Err(_) => Ok(None),
        }
    }

    /// The station `s` on `face`.
    pub(super) fn on_face<'b>(
        &self,
        body: &'b Brep,
        face: FaceId,
        s: &Station,
    ) -> Result<On<'b>, SheetBlendError> {
        let run = self.runs.get(s.run).ok_or(SheetBlendError::Defect {
            why: "a station's run",
        })?;
        let f = body.face(face).ok_or(refused(SheetBlendRefusal::NoFace))?;
        let found = f.uses().find(|u| u.record().edge == run.edge);
        let u = found.ok_or(refused(SheetBlendRefusal::NoFace))?;
        self.on_use(run, f, u, s)
    }

    /// The station `s` of `run` on its use `u` of the face `f`.
    pub(super) fn on_use<'b>(
        &self,
        run: &Run,
        f: Face<'b>,
        u: Use<'b>,
        s: &Station,
    ) -> Result<On<'b>, SheetBlendError> {
        let sense = u.sense();
        let (uv, within) = match u.geom() {
            UseGeom::Pcurve { curve, .. } => {
                let most = self.order.conditions() - 1;
                let within = KeptSide::at(f.surface(), curve, run.interval, sense, s.t, most)
                    .map_err(|_| refused(SheetBlendRefusal::NoWay))?;
                (curve.point(s.t), within)
            }
            UseGeom::Point(p) => (*p, KeptSide::new([0.0; 2], None)),
        };
        Ok(On {
            surface: f.surface(),
            uv,
            tangent: run.direction(s.t) * sense.sign(),
            sense: sense.sign(),
            within,
        })
    }
}

impl Run {
    /// The curve's derivative at `t`, read inside the edge's interval: at its upper end from
    /// below, as the curve may go on past it another way.
    pub(super) fn direction(&self, t: f64) -> Vec3 {
        self.curve.jet::<1>(t, self.inside(t)).d[0]
    }

    /// The side of `t` that lies inside the edge's interval.
    fn inside(&self, t: f64) -> Approach {
        if t >= self.interval.max() {
            Approach::Below
        } else {
            Approach::Above
        }
    }

    /// Its arc length.
    pub(super) fn length(&self) -> f64 {
        self.pieces.last().map_or(0.0, |p| p.length)
    }

    /// The arc length from its chain start to the parameter `t` ([`Run::parameter_at`]'s
    /// inverse), held to the run's ends.
    pub(super) fn length_to(&self, t: f64) -> f64 {
        let t = t.clamp(self.interval.min(), self.interval.max());
        let passed = |p: &Piece| if self.backwards { p.end > t } else { p.end < t };
        let k = self.pieces.partition_point(passed);
        let (a, before) = self.piece_start(k);
        before + arc(&self.curve, a, t)
    }

    /// Where piece `k` starts, and the arc length up to there.
    fn piece_start(&self, k: usize) -> (f64, f64) {
        let before = k.checked_sub(1).and_then(|k| self.pieces.get(k));
        before.map_or_else(|| (self.chain_start(), 0.0), |p| (p.end, p.length))
    }

    pub(super) const fn chain_start(&self) -> f64 {
        if self.backwards {
            self.interval.max()
        } else {
            self.interval.min()
        }
    }

    pub(super) const fn chain_end(&self) -> f64 {
        if self.backwards {
            self.interval.min()
        } else {
            self.interval.max()
        }
    }

    /// The parameter `length` along the run from its chain start.
    pub(super) fn parameter_at(&self, length: f64) -> f64 {
        let last = self.pieces.len().saturating_sub(1);
        let piece = (self.pieces.partition_point(|p| p.length < length)).min(last);
        let (a, before) = self.piece_start(piece);
        let b = (self.pieces.get(piece)).map_or_else(|| self.chain_end(), |p| p.end);
        let (mut lo, mut hi) = (a, b);
        for _ in 0..BISECTIONS {
            let mid = 0.5 * (lo + hi);
            if before + arc(&self.curve, a, mid) < length {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }
}

/// A piece of an edge's interval, without a knot inside.
#[derive(Debug, Clone, Copy)]
struct Piece {
    /// Its end, in the chain's direction.
    end: f64,
    /// The arc length from the chain's start of the edge to there.
    length: f64,
}

/// The edge's interval in [`PIECES`] even pieces, cut also at a spline's knots: across one the
/// speed may turn sharply, which the rule over a piece misreads, and the stations beside it would
/// stand unevenly (#2637). The sum stays an estimate: the rule is not exact on a piece either.
/// The knots come in the chain's order and are merged with the even ends; every
/// [`KNOTS_A_UNIT`] knots and every [`PIECES`] pieces past the first are paid for before they are
/// read.
fn pieces_of(
    curve: &Curve,
    interval: Extent1d,
    backwards: bool,
    work: &mut Work<'_>,
) -> Result<Vec<Piece>, SheetBlendError> {
    let (min, max) = (interval.min(), interval.max());
    let (t0, t1) = if backwards { (max, min) } else { (min, max) };
    #[allow(clippy::cast_precision_loss)] // small counts
    let even = |i: usize| t0 + (t1 - t0) * (i as f64 / PIECES as f64);
    let before = |a: f64, b: f64| if backwards { a > b } else { a < b };
    // the knots inside the interval and the curve's domain, each as often as it is repeated
    let knots = match curve {
        Curve::Nurbs(c) => {
            let (low, high) = c.knot_vector().ends();
            let all = c.knots();
            let from = all.partition_point(|&k| k <= min.max(low));
            let to = all.partition_point(|&k| k < max.min(high));
            all.get(from..to).unwrap_or_default()
        }
        _ => &[],
    };
    let (mut read, mut due) = (0, KNOTS_A_UNIT);
    let (mut out, mut from, mut length) = (Vec::new(), t0, 0.0);
    for i in 1..=PIECES {
        let last = even(i);
        loop {
            // the next knot that lies past the last end, where one stands before this even end
            let mut end = last;
            while read < knots.len() {
                let at = if backwards {
                    knots.len() - 1 - read
                } else {
                    read
                };
                if read == due {
                    work.charge(1)?;
                    due += KNOTS_A_UNIT;
                }
                let Some(&knot) = knots.get(at) else { break };
                if !before(knot, last) {
                    break;
                }
                read += 1;
                if before(from, knot) {
                    end = knot;
                    break;
                }
            }
            if !out.is_empty() && out.len().is_multiple_of(PIECES) {
                work.charge(1)?;
            }
            length += arc(curve, from, end);
            out.push(Piece { end, length });
            from = end;
            #[allow(clippy::float_cmp)] // the value itself
            if end == last {
                break;
            }
        }
    }
    Ok(out)
}

/// The arc length from `a` to `b` (either order), by the five-point Gauss rule.
fn arc(curve: &Curve, a: f64, b: f64) -> f64 {
    let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
    let sum: f64 = GAUSS
        .iter()
        .map(|&(x, w)| w * curve.jet::<1>(m + h * x, Approach::Above).d[0].length())
        .sum();
    sum * h.abs()
}

/// The frame at `p` (on `surface` at `uv`) leaving along `leave` projected into the tangent
/// plane, the face lying as `within` says.
pub(super) fn frame_at(
    surface: &Surface,
    uv: Point2,
    p: Point3,
    leave: Vec3,
    within: &KeptSide,
) -> Result<SectionFrame, SheetBlendError> {
    frame_and_sides(surface, uv, p, leave, within).map(|(f, _)| f)
}

/// [`frame_at`], with the sides of the two parameters it was read on.
pub(super) fn frame_and_sides(
    surface: &Surface,
    uv: Point2,
    p: Point3,
    leave: Vec3,
    within: &KeptSide,
) -> Result<(SectionFrame, [Approach; 2]), SheetBlendError> {
    let Leaving {
        sides,
        leave: w,
        step: [du, dv],
    } = within
        .toward(surface, uv, leave)
        .map_err(|_| refused(SheetBlendRefusal::NoWay))?
        .ok_or(refused(SheetBlendRefusal::NoSupport))?;
    let j = surface.jet::<3>(uv, sides);
    let at = |i: usize, k: usize| {
        j.get(i, k).ok_or(SheetBlendError::Defect {
            why: "a surface jet's partial",
        })
    };
    let c1 = at(1, 0)? * du + at(0, 1)? * dv;
    let c2 = at(2, 0)? * (du * du) + at(1, 1)? * (2.0 * du * dv) + at(0, 2)? * (dv * dv);
    let c3 = at(3, 0)? * (du * du * du)
        + at(2, 1)? * (3.0 * du * du * dv)
        + at(1, 2)? * (3.0 * du * dv * dv)
        + at(0, 3)? * (dv * dv * dv);
    let (bend, bend_change) = shape(c1, c2, c3).ok_or(refused(SheetBlendRefusal::NoSupport))?;
    if !(finite(bend) && finite(bend_change)) {
        return Err(refused(SheetBlendRefusal::NotFinite));
    }
    let frame = SectionFrame {
        p,
        leave: w,
        bend,
        bend_change,
    };
    Ok((frame, sides))
}

/// The curvature vector of a curve with derivatives `c1`, `c2`, `c3` and its arc-length
/// derivative: with `sigma = |c1|` and `t = c1 / sigma`, `kappa = (c2 - t (t . c2)) / sigma^2`
/// and `d kappa / ds = (d kappa / d tau) / sigma`, each factor differentiated
/// (`sigma' = t . c2`, `t' = (c2 - t (t . c2)) / sigma`). `None` for a tangent of no length.
fn shape(c1: Vec3, c2: Vec3, c3: Vec3) -> Option<(Vec3, Vec3)> {
    let sigma = c1.length();
    if sigma.is_nan() || sigma <= 0.0 {
        return None;
    }
    let t = c1 * (1.0 / sigma);
    let a2 = t.dot(c2);
    let across = c2 - t * a2;
    let kappa = across * (1.0 / (sigma * sigma));
    let dt = across * (1.0 / sigma);
    let da2 = dt.dot(c2) + t.dot(c3);
    let dacross = c3 - dt * a2 - t * da2;
    let dkappa = dacross * (1.0 / (sigma * sigma)) - across * (2.0 * a2 / (sigma * sigma * sigma));
    Some((kappa, dkappa * (1.0 / sigma)))
}
