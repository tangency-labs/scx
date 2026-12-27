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
/// the chain (`n x t`, `n` the face's normal and `t` the chain's tangent there), out of the face
/// or over it all along the chain: the side `toward` lies on for the chain as a whole. A blend through these frames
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
    let faces = (0..walk.runs.len())
        .map(|run| common.map_or_else(|| walk.own_support(body, run, leave, min_in_plane), Ok))
        .collect::<Result<Vec<_>, _>>()?;
    let out = walk.leaves_outward(body, &faces, leave)?;
    stations
        .iter()
        .map(|s| {
            let face = *faces.get(s.run).ok_or(SheetBlendError::Defect {
                why: "a station's run",
            })?;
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
        let Some(out) = walk
            .on_face(body, f, &middle)
            .ok()
            .and_then(|on| on.outward())
        else {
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
            let on = walk.on_face(body, face, s)?;
            let w = on.outward().ok_or(refused(SheetBlendRefusal::NoSupport))?;
            frame_at(on.surface, on.uv, s.p, w, &on.within)
        })
        .collect()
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
    pub(super) within: Within,
}

impl On<'_> {
    /// The surface's natural unit normal, on the face's side of a crease along the edge.
    pub(super) fn normal(&self) -> Option<Vec3> {
        let j = self.surface.jet::<1>(self.uv, [Approach::Above; 2]);
        let scale = [j.get(1, 0)?.length(), j.get(0, 1)?.length()];
        let sides = self
            .within
            .sides(scale)
            .map(|s| s.unwrap_or(Approach::Above));
        self.surface.normal(self.uv, sides).map(Vec3::from)
    }

    /// The direction out of the face across the edge: the loops run counter-clockwise about the
    /// surface's natural normal `n`, so the face is on the left, `n x tangent`, and outward is
    /// `tangent x n`.
    pub(super) fn outward(&self) -> Option<Vec3> {
        let out = self.tangent.cross(self.normal()?);
        out.normalized().map(Vec3::from)
    }
}

/// Where a face lies about a station on one of its edges, read in the surface's parameters: a
/// loop runs with its face on the left there, whatever the surface does across the edge.
#[derive(Debug, Clone, Copy)]
pub(super) struct Within {
    /// The derivative of the edge's pcurve, in the use's sense.
    pub(super) along: [f64; 2],
    /// At an end of the edge, the way along it that the face lies: 1 on along `along`, -1 back.
    /// `None` between the ends.
    pub(super) end: Option<f64>,
}

impl Within {
    /// The side of each parameter the face lies on, `scale` the lengths of the surface's
    /// derivatives in the two. A parameter the edge does not change has the face on the edge's
    /// left; one it does change is passed along the edge, which at an end lies one way only, also
    /// where straight back into the face is past the next edge. `None` for one it changes between
    /// its ends: the face is on both sides.
    fn sides(&self, scale: [f64; 2]) -> [Option<Approach>; 2] {
        let [u, v] = self.along;
        let (lu, lv) = (u.abs() * scale[0], v.abs() * scale[1]);
        let least = PART * fmath::hypot(lu, lv);
        let side = |d: f64| {
            if d < 0.0 {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let pick = |runs: bool, d: f64, other: bool, left: f64| {
            if runs {
                self.end.map(|e| side(e * d))
            } else {
                other.then(|| side(left))
            }
        };
        [
            pick(lu > least, u, lv > least, -v),
            pick(lv > least, v, lu > least, u),
        ]
    }

    /// Whether the way `d` in the surface's parameters leaves the face, to the edge's right.
    fn leaves(&self, d: [f64; 2]) -> bool {
        self.along[0] * d[1] - self.along[1] * d[0] < 0.0
    }
}

/// How far a chain's parts that face one way and those that face the other can differ, as a part
/// of them all, and still cancel out: the chain then faces both ways alike.
const EVEN: f64 = 1e-3;

/// The angle off a chain (radians) that is only rounding: a direction no further to one side runs
/// along the chain.
const LEVEL: f64 = 1e-9;

/// How near an edge's end a station counts as on it, in lengths of the edge's interval.
const AT_END: f64 = 1e-9;

/// The least part of an edge's way in one parameter that says a side, as lengths in space (a
/// parameter's own scale says nothing): below it the edge runs along the other parameter.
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
            let keeps = self.on_face(body, f, s).ok().and_then(|on| {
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

    /// Whether a blend that leaves the chain square to it goes out of the faces `faces` (one a
    /// run), and not back over them: the side that `toward` lies on along the chain as a whole.
    /// One side for all of it: a rim that turns past a quarter from `toward` still leaves its
    /// face the same way there. Out where neither side is more towards it (a whole ring in a
    /// plane).
    pub(super) fn leaves_outward(
        &self,
        body: &Brep,
        faces: &[FaceId],
        toward: Vec3,
    ) -> Result<bool, SheetBlendError> {
        let (mut sum, mut size, mut length) = (0.0, 0.0, 0.0);
        for (run, (r, &face)) in self.runs.iter().zip(faces).enumerate() {
            for k in 0..PIECES {
                let (a, b) = piece_ends(r.interval, r.backwards, k);
                let t = 0.5 * (a + b);
                let s = Station {
                    run,
                    t,
                    p: r.curve.point(t),
                };
                let on = self.on_face(body, face, &s)?;
                let Some(n) = on.normal() else {
                    continue;
                };
                // `tangent x n` summed over the piece: its chord the way the use runs, whatever
                // the curve's speed and however far it turns
                let chord = r.curve.point(a.max(b)) - r.curve.point(a.min(b));
                let part = (chord * on.sense).cross(n).dot(toward);
                sum += part;
                size += part.abs();
                length += chord.length();
            }
        }
        Ok(sum >= -(EVEN * size).max(LEVEL * length * toward.length()))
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
        let (uv, along) = match u.geom() {
            UseGeom::Pcurve { curve, .. } => {
                let d = curve.jet::<1>(s.t, run.inside(s.t)).d[0];
                (curve.point(s.t), [d.x, d.y])
            }
            UseGeom::Point(p) => (*p, [0.0; 2]),
        };
        let sense = u.sense().sign();
        let (lo, hi) = (run.interval.min(), run.interval.max());
        let near = (hi - lo) * AT_END;
        let end = if s.t - lo <= near {
            Some(sense)
        } else if hi - s.t <= near {
            Some(-sense)
        } else {
            None
        };
        Ok(On {
            surface: f.surface(),
            uv,
            tangent: run.direction(s.t) * sense,
            sense,
            within: Within {
                along: along.map(|d| d * sense),
                end,
            },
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

/// The most a frame's sides are chosen again from what it reads on the ones before.
const TURNS: usize = 4;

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
    for turn in 0..=TURNS {
        let j = surface.jet::<3>(uv, sides);
        let at = |i: usize, k: usize| {
            j.get(i, k).ok_or(SheetBlendError::Defect {
                why: "a surface jet's partial",
            })
        };
        let (su, sv) = (at(1, 0)?, at(0, 1)?);
        // the face's own side of each parameter comes first: the part cut away can stand square
        // to `leave`
        let found = within.sides([su.length(), sv.length()]);
        let own = [found[0].unwrap_or(sides[0]), found[1].unwrap_or(sides[1])];
        if own != sides && turn < TURNS {
            sides = own;
            continue;
        }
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
        let du = (c * w.dot(su) - b * w.dot(sv)) / det;
        let dv = (a * w.dot(sv) - b * w.dot(su)) / det;
        let side = |d: f64, current| {
            if d < 0.0 {
                Approach::Below
            } else if d > 0.0 {
                Approach::Above
            } else {
                current
            }
        };
        // where the face is on both sides of a parameter, the one `w` runs into, or comes from
        // where it leaves the face, is read, the last tried where a crease across the edge gives
        // neither
        let way = if within.leaves([du, dv]) {
            [-du, -dv]
        } else {
            [du, dv]
        };
        let own = [
            found[0].unwrap_or_else(|| side(way[0], sides[0])),
            found[1].unwrap_or_else(|| side(way[1], sides[1])),
        ];
        if own != sides && turn < TURNS {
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
        why: "a frame's sides",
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
