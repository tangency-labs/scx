// Written for solidcorex. Apache-2.0.
//! [`edge_comb`] and [`iso_comb`]: the curvature vectors a comb is drawn from, along an edge's
//! curve and along a parameter line of a face (research 74 §52, the pin's `edge_comb` and
//! `iso_comb`).
//!
//! A tooth is a point and a vector of the curvature there, per mm. Along a curve the vector is
//! `kappa N`, towards the centre of curvature, from the first two derivatives:
//! `(C' x C'') x C' / |C'|^4` (zero where the curve is straight). Along a parameter line of a
//! surface it is the normal curvature times the surface's unit normal, `(n . S_tt / |S_t|^2) n`:
//! the part of the line's curvature the surface itself causes. The vector does not depend on the
//! sign of `n`.
//!
//! **No tooth is made up.** A station where the curve has no tangent (a cusp) or the surface no
//! normal or tangent along the line (a pole within the body's resolution, as
//! `Surface::collapse` decides it, or partials parallel to their rounding) has no tooth: it is left out, and each tooth names
//! its parameter, so a caller sees where the comb has a gap. The stations are `teeth` even
//! steps of the parameter, the ends included; a closed edge's end is its start, so it takes
//! `teeth` steps and the start once.
//!
//! One budget unit is charged for each station, and `stop` is polled before each.

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::above;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::geom::ABOVE;
use crate::reach::finite;

/// A tooth of a curvature comb.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tooth {
    /// The running parameter the tooth stands at: the edge curve's, or the iso line's.
    pub at: f64,
    /// Where the tooth stands.
    pub point: Point3,
    /// The curvature vector, per mm. Its length is the curvature.
    pub curvature: Vec3,
}

/// Which parameter line of a surface runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Running {
    /// `u` runs and `v` is fixed.
    U,
    /// `v` runs and `u` is fixed.
    V,
}

/// The parameter at station `i` of `steps` between `lo` and `hi`, the end exactly.
fn station(lo: f64, hi: f64, i: usize, steps: usize) -> f64 {
    if i == steps {
        hi
    } else {
        lo + (hi - lo) * (i as f64 / steps as f64)
    }
}

fn count(teeth: usize) -> Result<(), BodyqError> {
    if teeth < 2 {
        return Err(BodyqError::Refused(BodyqRefusal::Count));
    }
    Ok(())
}

/// The curvature comb of `edge`: [`Tooth`]s at `teeth` even steps of its curve's interval.
///
/// # Errors
///
/// Refused for an edge the body does not have, a collapsed edge, or fewer than two teeth
/// ([`Count`](BodyqRefusal::Count)). Exhausted or cancelled by `budget` and `stop`.
pub fn edge_comb(
    body: &Brep,
    edge: EdgeId,
    teeth: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Tooth>, BodyqError> {
    count(teeth)?;
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }))?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(BodyqError::Refused(BodyqRefusal::Collapsed { edge }));
    };
    let [v0, v1] = e.ends();
    let steps = if v0 == v1 { teeth } else { teeth - 1 };
    let mut out = Vec::with_capacity(teeth);
    for i in 0..teeth {
        stop.check()?;
        budget.charge(1)?;
        let t = station(interval.min(), interval.max(), i, steps);
        let j = curve.jet::<2>(t, Approach::Above);
        let [d1, d2] = j.d;
        let s2 = d1.dot(d1);
        if !s2.is_finite() || s2 <= 0.0 {
            continue;
        }
        let curvature = d1.cross(d2).cross(d1) * (1.0 / (s2 * s2));
        if j.point.is_finite() && curvature.is_finite() {
            out.push(Tooth {
                at: t,
                point: j.point,
                curvature,
            });
        }
    }
    Ok(out)
}

/// The comb along a parameter line of `face`'s surface: the `running` parameter over `span`
/// at the other held at `fixed`, [`Tooth`]s at `teeth` even steps of the span.
///
/// # Errors
///
/// Refused for a face the body does not have, a parameter that is not finite, or fewer than
/// two teeth. Exhausted or cancelled by `budget` and `stop`.
/// [`Defect::Surface`](crate::BodyqDefect::Surface) when the pole test refuses a station (a
/// NURBS station whose held parameter lies past the knots).
pub fn iso_comb(
    body: &Brep,
    face: FaceId,
    running: Running,
    fixed: f64,
    span: [f64; 2],
    teeth: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Tooth>, BodyqError> {
    count(teeth)?;
    let [s0, s1] = span;
    finite(fixed)?;
    finite(s0)?;
    finite(s1)?;
    let f = body
        .face(face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }))?;
    let surface = f.surface();
    let zone = body.resolution().zone().mm();
    let mut out = Vec::with_capacity(teeth);
    for i in 0..teeth {
        stop.check()?;
        budget.charge(1)?;
        let s = station(s0, s1, i, teeth - 1);
        let uv = match running {
            Running::U => Point2::new(s, fixed),
            Running::V => Point2::new(fixed, s),
        };
        let j = surface.jet::<2>(uv, ABOVE);
        let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
            continue;
        };
        let (along, bend) = match running {
            Running::U => (su, j.get(2, 0)),
            Running::V => (sv, j.get(0, 2)),
        };
        let Some(bend) = bend else { continue };
        let speed2 = along.dot(along);
        let Some(n) = su.cross(sv).normalized() else {
            continue;
        };
        let n = n.as_vec();
        // a pole within the resolution (certified on a NURBS net, closed form on the
        // analytic kinds), or partials parallel to their rounding: no comb tooth
        let collapsed = surface
            .may_collapse(uv, zone)
            .map_err(|_| BodyqError::Defect(BodyqDefect::Surface { face }))?;
        let (e, g, ff) = (su.dot(su), sv.dot(sv), su.dot(sv));
        if collapsed || !above(e * g - ff * ff, 1e-24 * (e * g)) {
            continue;
        }
        let curvature = n * (n.dot(bend) / speed2);
        let point = j.point().to_point();
        if point.is_finite() && curvature.is_finite() {
            out.push(Tooth {
                at: s,
                point,
                curvature,
            });
        }
    }
    Ok(out)
}

/// Samples along each edge for the first, coarse look for the edge nearest a point.
const PICK_SAMPLES: usize = 32;
/// Edges (nearest by the coarse look) whose distance is then found exactly.
const PICK_REFINED: usize = 8;
/// How far an edge's nearest of [`PICK_SAMPLES`] + 1 even samples is from a point.
struct Coarse {
    far: f64,
}

/// Edge `e`'s nearest sample to `at`. `None` for a periodic face's own seam (an
/// edge whose uses are all on one face, the face meeting itself), a collapsed edge (a pole), a
/// cusp at its middle (no tangent there), or a curve that gives no finite sample.
fn coarse_near(e: scx_brep::Edge<'_>, at: Point3) -> Option<Coarse> {
    let first = e.uses().next().map(|u| u.face().id());
    let seam = e.uses().len() >= 2 && e.uses().all(|u| Some(u.face().id()) == first);
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let (t0, t1) = (interval.min(), interval.max());
    let mid = curve.jet::<1>(0.5 * (t0 + t1), Approach::Above);
    let [d1] = mid.d;
    if seam || !(d1.dot(d1) > 0.0 && d1.is_finite()) {
        return None;
    }
    let far = (0..=PICK_SAMPLES)
        .map(|k| {
            curve
                .point(t0 + (t1 - t0) * (k as f64 / PICK_SAMPLES as f64))
                .distance(at)
        })
        .filter(|d| d.is_finite())
        .min_by(f64::total_cmp)?;
    Some(Coarse { far })
}

/// The edge of `body` nearest `at` and its distance: the distance to the edge's own curve over
/// its interval ([`edge_distance`](crate::edge_distance), exact), not to a tessellation. A periodic face's own seam and a collapsed
/// edge (a pole) are not edges a comb is drawn on. `None` when the body has no such edge.
///
/// The edges are ranked by [`PICK_SAMPLES`] samples first and the nearest [`PICK_REFINED`] are
/// then measured exactly (the pin's `comb_edge_near`). An edge whose curve the exact foot does
/// not take (a NURBS curve the inversion refuses) keeps its sampled distance, an upper bound.
///
/// `budget` is charged as [`edge_distance`](crate::edge_distance) charges it.
///
/// # Errors
///
/// Refused for a point that is not finite ([`NotFinite`](BodyqRefusal::NotFinite)).
pub fn comb_edge_near(
    body: &Brep,
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, EdgeId)>, BodyqError> {
    crate::reach::finite_point(at)?;
    let mut coarse: Vec<(f64, EdgeId)> = body
        .edges()
        .filter_map(|e| coarse_near(e, at).map(|c| (c.far, e.id())))
        .collect();
    coarse.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut best: Option<(f64, EdgeId)> = None;
    for &(far, id) in coarse.iter().take(PICK_REFINED) {
        let d = match crate::edge_distance(body, id, at, budget, stop) {
            Ok(d) => d.mm(),
            Err(BodyqError::Unsupported(_)) => far,
            Err(e) => return Err(e),
        };
        if best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, id));
        }
    }
    Ok(best)
}

/// The point of `edge` at the middle of its parameter interval, on the edge's own curve: on
/// that edge alone, clear of the vertices it shares with the edges beside it. `None` for an
/// edge the body does not have or one collapsed to a point.
#[must_use]
pub fn edge_middle(body: &Brep, edge: EdgeId) -> Option<Point3> {
    let e = body.edge(edge)?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let p = curve.point(0.5 * (interval.min() + interval.max()));
    p.is_finite().then_some(p)
}
