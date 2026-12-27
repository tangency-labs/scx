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
//! the face's own at the station ([`Within`]): the one `w` runs into where it runs over the face,
//! the one behind it where it leaves the face. The span past a trimmed edge that lies on a knot
//! is no part of the face, and may bend another way.

use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::error::{SheetBlendError, SheetBlendRefusal, SheetBlendUnsupported, refused};
use crate::blend::{MIN_STATIONS, SectionFrame};

/// Pieces of an edge's interval its arc length is summed over.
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
    frames_leaving(body, chain, leave, stations, min_in_plane, Leave::Along)
}

/// The frames of a section that is the edge chain `chain` of `body`, leaving the support face
/// square to the chain on the side `toward` points to (the pin's `Leave::Across`): as
/// [`section_frames`], with the leave direction at each station the face's direction across
/// the chain (`n x t`, `n` the face's normal and `t` the chain's tangent there) turned to keep
/// the side of `toward`'s projection into the tangent plane. A blend through these frames
/// carries the face on past its edge and meets faces that run square to the chain without a
/// corner, wherever the other side stands along the chain.
///
/// The support face is chosen as [`section_frames`] chooses it, by how much of `toward` its
/// tangent plane keeps.
///
/// # Errors
///
/// As [`section_frames`], with [`SheetBlendRefusal::NoSupport`] also where the chain runs
/// along the support face's normal (no direction across it) at a station.
pub fn section_frames_across(
    body: &Brep,
    chain: &[EdgeId],
    toward: Vec3,
    stations: usize,
    min_in_plane: f64,
) -> Result<Vec<SectionFrame>, SheetBlendError> {
    frames_leaving(body, chain, toward, stations, min_in_plane, Leave::Across)
}

/// How a chain's frames leave their support face: along the given direction projected into
/// the tangent plane, or square to the chain on that direction's side (the pin's
/// `bridge::Leave`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Leave {
    /// Along the given direction.
    Along,
    /// Square to the chain, on the given direction's side.
    Across,
}

fn frames_leaving(
    body: &Brep,
    chain: &[EdgeId],
    leave: Vec3,
    stations: usize,
    min_in_plane: f64,
    how: Leave,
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
    let walk = Walk::new(body, chain)?;
    // One support face bounding every edge where there is one (the one keeping most of `leave`
    // at the first edge's middle); a chain along several faces (a tube's rim along the halves of
    // its wall) takes, for each edge, the face of its own that keeps most of `leave` at that
    // edge's middle (the pin's `support_faces`).
    let stations = walk.stations(stations)?;
    let common = if walk.faces.is_empty() {
        None
    } else {
        Some(walk.support(body, &walk.faces, &walk.first_middle(), leave, min_in_plane)?)
    };
    let mut chosen: Vec<Option<FaceId>> = vec![None; walk.runs.len()];
    stations
        .iter()
        .map(|s| {
            let face = if let Some(f) = common {
                f
            } else {
                let slot = chosen.get_mut(s.run).ok_or(SheetBlendError::Defect {
                    why: "a station's run",
                })?;
                if slot.is_none() {
                    *slot = Some(walk.own_support(body, s.run, leave, min_in_plane)?);
                }
                slot.ok_or(SheetBlendError::Defect {
                    why: "a support face",
                })?
            };
            let (surface, uv, tangent) = walk.on_face(body, face, s)?;
            let w = match how {
                Leave::Along => leave,
                Leave::Across => across(surface, uv, tangent, leave)?,
            };
            frame_at(surface, uv, s.p, w, &walk.within(s, surface, uv, tangent)?)
        })
        .collect()
}

/// The direction square to an edge running along `tangent` at `uv` in the surface's tangent
/// plane, on the side `toward` (projected into that plane) points to (the pin's
/// `frames_on` across reading). `toward` normal to the surface, or a tangent along the normal,
/// has no such side or direction.
pub(super) fn across(
    surface: &Surface,
    uv: Point2,
    tangent: Vec3,
    toward: Vec3,
) -> Result<Vec3, SheetBlendError> {
    let n = Vec3::from(
        surface
            .normal(uv, [Approach::Above; 2])
            .ok_or(refused(SheetBlendRefusal::NoSupport))?,
    );
    let towards = (toward - n * toward.dot(n))
        .normalized()
        .map(Vec3::from)
        .ok_or(refused(SheetBlendRefusal::NoSupport))?;
    let out = tangent
        .cross(n)
        .normalized()
        .map(Vec3::from)
        .ok_or(refused(SheetBlendRefusal::NoSupport))?;
    Ok(if out.dot(towards) < 0.0 { -out } else { out })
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
    let toward = Some(toward)
        .filter(|&t| finite(t))
        .and_then(Vec3::normalized)
        .map(Vec3::from)
        .ok_or(refused(SheetBlendRefusal::NotFinite))?;
    let walk = Walk::new(body, chain)?;
    if walk.faces.is_empty() {
        return Err(refused(SheetBlendRefusal::NoFace));
    }
    let middle = walk.first_middle();
    let mut best: Option<(f64, FaceId)> = None;
    for &f in &walk.faces {
        let Ok((surface, uv, tangent)) = walk.on_face(body, f, &middle) else {
            continue;
        };
        let Some(out) = outward(surface, uv, tangent) else {
            continue;
        };
        let along = out.dot(toward);
        if best.is_none_or(|(s, _)| along > s) {
            best = Some((along, f));
        }
    }
    let (_, face) = best.ok_or(refused(SheetBlendRefusal::NoFace))?;
    walk.stations(stations)?
        .iter()
        .map(|s| {
            let (surface, uv, tangent) = walk.on_face(body, face, s)?;
            let w = outward(surface, uv, tangent).ok_or(refused(SheetBlendRefusal::NoSupport))?;
            frame_at(surface, uv, s.p, w, &walk.within(s, surface, uv, tangent)?)
        })
        .collect()
}

/// The direction out of a face across an edge whose use runs along `tangent` (in the use's
/// sense) at `uv`: the loops run counter-clockwise about the surface's natural normal `n`,
/// so the face is on the left, `n x tangent`, and outward is `tangent x n`.
pub(super) fn outward(surface: &Surface, uv: Point2, tangent: Vec3) -> Option<Vec3> {
    let n = Vec3::from(surface.normal(uv, [Approach::Above; 2])?);
    let out = tangent.cross(n);
    out.normalized().map(Vec3::from)
}

/// Where a face lies about a station on one of its edges.
#[derive(Debug, Clone, Copy)]
pub(super) struct Within {
    /// Out of the face, square to the edge in the tangent plane; `None` where the edge has no
    /// direction (its curve stands still there), and the span ahead is read.
    pub(super) out: Option<Vec3>,
    /// Along the edge from an end of it: the face lies that way and not the other, whatever
    /// the edge's slant in the surface's parameters. `None` between the ends.
    pub(super) along: Option<Vec3>,
}

/// How near an edge's end a station counts as on it, in lengths of the edge's interval.
const AT_END: f64 = 1e-9;

/// The least part of a direction in one parameter that says a way along it, as lengths in space
/// (a parameter's own scale says nothing): below it the direction runs along the other parameter.
const PART: f64 = 1e-9;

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
    /// The arc length at each piece's end, from the run's start in the chain's direction.
    lengths: [f64; PIECES],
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
}

impl Walk {
    /// Walks `chain` of `body`: each edge turned to run on from the one before (the first to
    /// run into the second), by its vertices.
    pub(super) fn new(body: &Brep, chain: &[EdgeId]) -> Result<Self, SheetBlendError> {
        let first = *chain.first().ok_or(refused(SheetBlendRefusal::NoChain))?;
        let edge_of = |e: EdgeId| {
            body.edge(e)
                .ok_or_else(|| refused(SheetBlendRefusal::NotEdge(e)))
        };
        let mut runs: Vec<Run> = Vec::with_capacity(chain.len());
        let mut at = None;
        let mut faces: Option<Vec<FaceId>> = None;
        for (i, &e) in chain.iter().enumerate() {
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
            runs.push(Run {
                faces: own,
                edge: e,
                curve: curve.clone(),
                interval: *interval,
                backwards,
                lengths: piece_lengths(curve, *interval, backwards),
            });
        }
        let faces = faces.unwrap_or_default();
        let _ = first;
        Ok(Self { runs, faces })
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
        body: &Brep,
        from: &[FaceId],
        s: &Station,
        leave: Vec3,
        min_in_plane: f64,
    ) -> Result<FaceId, SheetBlendError> {
        let mut best: Option<(f64, FaceId)> = None;
        for &f in from {
            let keeps = self.on_face(body, f, s).ok().and_then(|(surface, uv, _)| {
                let n = Vec3::from(surface.normal(uv, [Approach::Above; 2])?);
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

    /// [`Walk::support`] of run `run` among its own faces, at its middle.
    pub(super) fn own_support(
        &self,
        body: &Brep,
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
        self.support(body, &r.faces, &middle, leave, min_in_plane)
    }

    /// The total arc length.
    pub(super) fn length(&self) -> f64 {
        self.runs
            .iter()
            .map(|r| r.lengths.last().copied().unwrap_or(0.0))
            .sum()
    }

    /// `count` stations at even arc length, the chain's ends included.
    pub(super) fn stations(&self, count: usize) -> Result<Vec<Station>, SheetBlendError> {
        let total = self.length();
        if !(total.is_finite() && total > 0.0) {
            return Err(refused(SheetBlendRefusal::NotFinite));
        }
        let mut out = Vec::with_capacity(count);
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let last = (count - 1) as f64;
        let (mut run, mut walked) = (0, 0.0);
        for i in 0..count {
            #[allow(clippy::cast_precision_loss)] // a count of stations
            let want = total * i as f64 / last;
            while let Some(r) = self.runs.get(run) {
                let l = r.lengths.last().copied().unwrap_or(0.0);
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

    /// The support face's surface, the station's uv on it (its use's pcurve at the edge's
    /// parameter) and the edge's tangent there in the use's sense.
    pub(super) fn on_face<'b>(
        &self,
        body: &'b Brep,
        face: FaceId,
        s: &Station,
    ) -> Result<(&'b Surface, Point2, Vec3), SheetBlendError> {
        let run = self.runs.get(s.run).ok_or(SheetBlendError::Defect {
            why: "a station's run",
        })?;
        let f = body.face(face).ok_or(refused(SheetBlendRefusal::NoFace))?;
        let found = f.uses().find(|u| u.record().edge == run.edge);
        let u = found.ok_or(refused(SheetBlendRefusal::NoFace))?;
        let uv = match u.geom() {
            UseGeom::Pcurve { curve, .. } => curve.point(s.t),
            UseGeom::Point(p) => *p,
        };
        let d = run.direction(s.t);
        let tangent = match u.sense() {
            Sense::Forward => d,
            Sense::Reversed => -d,
        };
        Ok((f.surface(), uv, tangent))
    }

    /// Where the face lies about the station `s`, `tangent` and `uv` as [`Walk::on_face`] gives
    /// them.
    pub(super) fn within(
        &self,
        s: &Station,
        surface: &Surface,
        uv: Point2,
        tangent: Vec3,
    ) -> Result<Within, SheetBlendError> {
        let run = self.runs.get(s.run).ok_or(SheetBlendError::Defect {
            why: "a station's run",
        })?;
        let (lo, hi) = (run.interval.min(), run.interval.max());
        let near = (hi - lo) * AT_END;
        let d = run.direction(s.t);
        let along = if s.t - lo <= near {
            Some(d)
        } else if hi - s.t <= near {
            Some(-d)
        } else {
            None
        };
        Ok(Within {
            out: outward(surface, uv, tangent),
            along,
        })
    }
}

impl Run {
    /// The curve's derivative at `t`, read inside the edge's interval: at its upper end from
    /// below, as the curve may go on past it another way.
    pub(super) fn direction(&self, t: f64) -> Vec3 {
        let side = if t >= self.interval.max() {
            Approach::Below
        } else {
            Approach::Above
        };
        self.curve.jet::<1>(t, side).d[0]
    }

    /// Its arc length.
    pub(super) fn length(&self) -> f64 {
        self.lengths.last().copied().unwrap_or(0.0)
    }

    /// The arc length from its chain start to the parameter `t` ([`Run::parameter_at`]'s
    /// inverse).
    pub(super) fn length_to(&self, t: f64) -> f64 {
        let mut before = 0.0;
        for (k, &l) in self.lengths.iter().enumerate() {
            let (a, b) = piece_ends(self.interval, self.backwards, k);
            if (t - a) * (t - b) <= 0.0 {
                return before + arc(&self.curve, a, t);
            }
            before = l;
        }
        before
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
        let piece = self
            .lengths
            .iter()
            .position(|&l| l >= length)
            .unwrap_or(PIECES - 1);
        let before = match piece {
            0 => 0.0,
            k => self.lengths.get(k - 1).copied().unwrap_or(0.0),
        };
        let (a, b) = piece_ends(self.interval, self.backwards, piece);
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

/// Piece `k`'s parameters, in the chain's direction.
fn piece_ends(interval: Extent1d, backwards: bool, k: usize) -> (f64, f64) {
    let (t0, t1) = if backwards {
        (interval.max(), interval.min())
    } else {
        (interval.min(), interval.max())
    };
    #[allow(clippy::cast_precision_loss)] // small counts
    let at = |i: usize| t0 + (t1 - t0) * (i as f64 / PIECES as f64);
    (at(k), at(k + 1))
}

fn piece_lengths(curve: &Curve, interval: Extent1d, backwards: bool) -> [f64; PIECES] {
    let mut out = [0.0; PIECES];
    let mut sum = 0.0;
    for (k, o) in out.iter_mut().enumerate() {
        let (a, b) = piece_ends(interval, backwards, k);
        sum += arc(curve, a, b);
        *o = sum;
    }
    out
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
    within: &Within,
) -> Result<SectionFrame, SheetBlendError> {
    frame_and_sides(surface, uv, p, leave, within).map(|(f, _)| f)
}

/// [`frame_at`], with the sides of the two parameters it was read on.
pub(super) fn frame_and_sides(
    surface: &Surface,
    uv: Point2,
    p: Point3,
    leave: Vec3,
    within: &Within,
) -> Result<(SectionFrame, [Approach; 2]), SheetBlendError> {
    let mut sides = [Approach::Above; 2];
    for _ in 0..4 {
        let j = surface.jet::<3>(uv, sides);
        let at = |i: usize, k: usize| {
            j.get(i, k).ok_or(SheetBlendError::Defect {
                why: "a surface jet's partial",
            })
        };
        let (su, sv) = (at(1, 0)?, at(0, 1)?);
        let n = su
            .cross(sv)
            .normalized()
            .map(Vec3::from)
            .ok_or(refused(SheetBlendRefusal::NoSupport))?;
        let w = (leave - n * leave.dot(n))
            .normalized()
            .map(Vec3::from)
            .ok_or(refused(SheetBlendRefusal::NoSupport))?;
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = a * c - b * b;
        if det.is_nan() || det <= 0.0 {
            return Err(refused(SheetBlendRefusal::NoSupport));
        }
        let in_uv = |d: Vec3| {
            [
                (c * d.dot(su) - b * d.dot(sv)) / det,
                (a * d.dot(sv) - b * d.dot(su)) / det,
            ]
        };
        let [du, dv] = in_uv(w);
        let side = |d: f64, current| {
            if d < 0.0 {
                Approach::Below
            } else if d > 0.0 {
                Approach::Above
            } else {
                current
            }
        };
        // the way the face lies from here: ahead where `w` runs over it, else behind
        let own = if within.out.is_some_and(|out| w.dot(out) > 0.0) {
            let along = within.along.map_or([0.0; 2], in_uv);
            let [lu, lv] = [along[0].abs() * su.length(), along[1].abs() * sv.length()];
            let least = PART * fmath::hypot(lu, lv);
            [
                if lu > least { along[0] } else { -du },
                if lv > least { along[1] } else { -dv },
            ]
        } else {
            [du, dv]
        };
        let own = [side(own[0], sides[0]), side(own[1], sides[1])];
        if own != sides {
            sides = own;
            continue;
        }
        let c1 = su * du + sv * dv;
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
        return Ok((frame, sides));
    }
    Err(SheetBlendError::Defect {
        why: "no span of the face is consistent",
    })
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
