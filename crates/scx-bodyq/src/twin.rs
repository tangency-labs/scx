// Written for solidcorex. Apache-2.0.
//! The NURBS twin of a body (row PF4726): the same body with each analytic or procedural
//! face's surface replaced by its exact NURBS image over the face's uv box, in the same uv
//! ([`Surface::to_nurbs`]), so every pcurve, edge and vertex still holds and the ids stay.
//!
//! The twin is the same point set as the body, so any operation should give the same result
//! on both, up to the faces' recorded accuracy: a twin that refuses, or builds another
//! volume, shows an operation reading a surface's kind where it should read its geometry
//! (a merge that compares surfaces by kind, a closed form taken only for an analytic face).
//! Runners rerun cases on twins; tests build twins of their bodies.
//!
//! **The box.** The image is taken over the face's [`uv_box`](scx_brep::Face::uv_box),
//! intersected with the surface's domain: a bounded direction (a procedural surface's
//! generator, a cone's apex side) is cut to its ends. A bounded direction of an analytic
//! kind (a sphere's latitude) is taken whole, as the pin images a sphere pole to pole
//! (PF6005, PF6006). A face that goes all round a periodic
//! direction once has a box a rounding past the turn; its image is taken over the one whole
//! period from a start of the surface's periods inside that box, so the image closes on
//! itself as the surface does (PF5451; a second image, taken once the kind has accepted the
//! box). Any other periodic box is not cut: a face whose
//! loops cross a seam has a box that starts or ends a rounding past the turn, which the
//! kinds' images take within their turn's slack (PF3011). A box the kind refuses as more
//! than one turn keeps its face ([`Kept::PastTurn`]): cutting it to one period would leave
//! the loops past the cut off the image (PF4789: a cone's full turn ending past its domain,
//! a pipe's face whose loops sit either side of the seam).
//!
//! The uv box encloses the loops, so where a face ends at a joint of its surface's net the box
//! passes the joint by a rounding; the image keeps no span of that rounding
//! ([`Surface::to_nurbs_about`], PF7771), within the face's accuracy and the body's resolution.
//!
//! **What stays.** A NURBS face stays (it is its own image); a procedural surface with no
//! exact net (a sweep: [`ProceduralError::Inexact`](scx_surface::ProceduralError)) stays and
//! is listed as kept with the reason; so does a face with no bounded uv box, and every face
//! the caller asks to keep.

use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId, FinishCause};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{ProceduralError, Surface, SurfaceError};

/// Why a face of a twin keeps its own surface.
#[derive(Debug, Clone, PartialEq)]
pub enum Kept {
    /// The caller asked for it.
    Asked,
    /// It is a NURBS surface already.
    Nurbs,
    /// A procedural surface with no exact NURBS net (a sweep).
    Inexact,
    /// The face has no bounded uv box to take the image over.
    NoBox,
    /// The face's uv box runs past one turn of a periodic direction, more than the kind's
    /// image takes, so no image in the same uv holds all its loops.
    PastTurn,
}

/// A body's NURBS twin, and what it rewrote.
#[derive(Debug, Clone)]
pub struct Twin {
    /// The twin.
    pub body: Brep,
    /// The faces whose surface is now a NURBS image, in id order.
    pub rewritten: Vec<FaceId>,
    /// The faces left as they were, with why, in id order.
    pub kept: Vec<(FaceId, Kept)>,
}

/// Why no twin was made.
#[derive(Debug, Clone, PartialEq)]
pub enum TwinError {
    /// A face's image refused for another reason than a missing exact net.
    Image {
        /// The face.
        face: FaceId,
        /// The box it was taken over.
        over: Extent2d,
        /// The surface's refusal.
        cause: SurfaceError,
    },
    /// The rewritten body did not finish.
    Finish(FinishCause),
}

impl std::fmt::Display for TwinError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Image { cause, .. } => {
                write!(f, "a face has no NURBS image over its uv box: {cause}")
            }
            Self::Finish(c) => write!(f, "the twin does not finish: {c}"),
        }
    }
}

impl std::error::Error for TwinError {}

/// `body` with every analytic and procedural face's surface rewritten as its exact NURBS
/// image (module docs), but the faces in `keep`, under `body`'s resolution.
///
/// # Errors
///
/// [`TwinError::Image`] where a kind refuses its image over the face's box (other than a
/// sweep's missing exact net), and [`TwinError::Finish`] where the rewritten draft does not
/// finish (which a true image never causes: it is a finding).
pub fn nurbs_twin(body: &Brep, keep: &[FaceId]) -> Result<Twin, TwinError> {
    let mut swaps: Vec<(FaceId, Surface)> = Vec::new();
    let mut kept: Vec<(FaceId, Kept)> = Vec::new();
    for f in body.faces() {
        let id = f.id();
        let s = f.surface();
        if keep.contains(&id) {
            kept.push((id, Kept::Asked));
            continue;
        }
        if matches!(s, Surface::Nurbs(_)) {
            kept.push((id, Kept::Nurbs));
            continue;
        }
        let Some(over) = f
            .uv_box()
            .and_then(|b| in_domain(s, b))
            .map(|b| whole_bounded(s, b))
        else {
            kept.push((id, Kept::NoBox));
            continue;
        };
        // the face's own reach, and how far its image may lie from it
        let held = f.uv_extent().unwrap_or(over);
        let zone = body.resolution().zone().mm();
        let within = f.accuracy().map_or(zone, |a| a.length().mm().min(zone));
        match s.to_nurbs_about(&over, &held, within) {
            Ok(n) => {
                // The kind took the box, so it is at most one turn past by a rounding. Where
                // it goes all round, the image is taken again over the whole turn, which
                // closes (PF5451). perf: a second image for such a face; the twin is for
                // test modes and runners only, never product code.
                let n = match whole_turns(s, over) {
                    Some(turn) => s.to_nurbs(&turn).map_err(|cause| TwinError::Image {
                        face: id,
                        over: turn,
                        cause,
                    })?,
                    None => n,
                };
                swaps.push((id, Surface::Nurbs(Arc::new(n))));
            }
            Err(SurfaceError::Procedural(ProceduralError::Inexact { .. })) => {
                kept.push((id, Kept::Inexact));
            }
            Err(SurfaceError::OutsideDomain { axis, .. }) if periodic(s, axis) => {
                kept.push((id, Kept::PastTurn));
            }
            Err(cause) => {
                return Err(TwinError::Image {
                    face: id,
                    over,
                    cause,
                });
            }
        }
    }
    let rewritten: Vec<FaceId> = swaps.iter().map(|(id, _)| *id).collect();
    let mut draft = body.edit();
    for (id, s) in swaps {
        if let Some(rec) = draft.face_mut(id) {
            rec.surface = s;
        }
    }
    let doc = Document::with_resolution(body.resolution());
    let (twin, _) = draft.finish(&doc).map_err(|u| TwinError::Finish(u.cause))?;
    kept.sort_by_key(|(id, _)| *id);
    Ok(Twin {
        body: twin,
        rewritten,
        kept,
    })
}

/// The twin of `body` with only `faces` rewritten: [`nurbs_twin`] keeping every other face
/// (a test's support on its NURBS image while the rest of the body stays as made).
///
/// # Errors
///
/// As [`nurbs_twin`].
pub fn nurbs_twin_of(body: &Brep, faces: &[FaceId]) -> Result<Twin, TwinError> {
    let keep: Vec<FaceId> = body
        .faces()
        .filter_map(|f| Some(f.id()).filter(|id| !faces.contains(id)))
        .collect();
    nurbs_twin(body, &keep)
}

/// `b` cut to `s`'s domain: a bounded end taken in, a periodic direction left as it is
/// (module docs). `None` when nothing bounded is left.
fn in_domain(s: &Surface, b: Extent2d) -> Option<Extent2d> {
    let d = s.domain();
    let u = cut(d.u, b.x_interval())?;
    let v = cut(d.v, b.y_interval())?;
    Some(Extent2d::from_intervals(u, v))
}

fn cut(d: ParamDomain, x: Extent1d) -> Option<Extent1d> {
    let (lo, hi) = (x.min(), x.max());
    if !(lo.is_finite() && hi.is_finite()) {
        return None;
    }
    match d {
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => Some(x),
        ParamDomain::Bounded(e) => Extent1d::new(lo.max(e.min()), hi.min(e.max())),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(lo.max(from), hi),
        ParamDomain::AtMost { to, .. } => Extent1d::new(lo, hi.min(to)),
    }
}

/// `over` with each bounded direction of an analytic kind's domain (a sphere's latitude, pole
/// to pole) taken whole, as the pin's `turn_to_nurbs` converts a sphere to its natural NURB
/// over its whole domain (`with_nurb`: the surface of revolution's base, latitude -90 to 90),
/// not over the face (rows PF6005, PF6006). The same point set on the face either way, and the
/// same uv; past the face the image is the surface itself, so a blend whose support runs past
/// the face (a chamfer run on to a side edge past its vertex) stays on the sphere as it does
/// on the analytic face and on the pin's image, not on a continuation of a patch cut to the
/// face. A procedural surface's image keeps the face's box (its net's generator is cut to its
/// ends already).
fn whole_bounded(s: &Surface, over: Extent2d) -> Extent2d {
    if matches!(s, Surface::Procedural(_)) {
        return over;
    }
    let d = s.domain();
    let whole = |x: Extent1d, d: ParamDomain| match d {
        ParamDomain::Bounded(e) => e,
        _ => x,
    };
    Extent2d::from_intervals(whole(over.x_interval(), d.u), whole(over.y_interval(), d.v))
}

/// `over` with each periodic direction it spans whole (a face that goes all round once,
/// whose box is one period plus the rounding of its loops' ends, PF3011) taken as the one
/// period from a start of the surface's periods inside the box, so the image closes on
/// itself as the surface does (PF5451). `None` when no direction is changed. Called only on
/// a box the kind took, so it is at most a rounding past one turn (a box of more is kept,
/// PF4789).
fn whole_turns(s: &Surface, over: Extent2d) -> Option<Extent2d> {
    let d = s.domain();
    let turn = |x: Extent1d, d: ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } if x.length() >= period => {
            let start = base + period * ((x.min() - base) / period).ceil();
            Extent1d::new(start, start + period).filter(|t| t.max() <= x.max())
        }
        _ => None,
    };
    let (u, v) = (turn(over.x_interval(), d.u), turn(over.y_interval(), d.v));
    if u.is_none() && v.is_none() {
        return None;
    }
    Some(Extent2d::from_intervals(
        u.unwrap_or_else(|| over.x_interval()),
        v.unwrap_or_else(|| over.y_interval()),
    ))
}

/// Whether `s` is periodic along `axis`.
fn periodic(s: &Surface, axis: ParamAxis) -> bool {
    let d = s.domain();
    let a = match axis {
        ParamAxis::U => d.u,
        ParamAxis::V => d.v,
    };
    matches!(a, ParamDomain::Periodic { .. })
}

impl scx_brep::Located for TwinError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Image { face, .. } => face.loci(),
            Self::Finish(c0) => c0.loci(),
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    fn pipe() -> Surface {
        let c = Cylinder::new(Frame::WORLD, Length::from_mm(8.0), Sense::Forward).unwrap();
        Surface::Cylinder(c)
    }

    /// PF4789: a periodic direction is not cut to one period (that left the loops past the cut
    /// off the image); a box past one turn is refused by the kind as outside its domain, along
    /// the periodic axis, which `nurbs_twin` reads as [`Kept::PastTurn`].
    #[test]
    fn a_box_past_one_turn_is_kept_not_cut() {
        let s = pipe();
        let turn = match s.domain().u {
            ParamDomain::Periodic { period, .. } => period,
            other => panic!("cylinder u: {other:?}"),
        };
        let wide = Extent2d::from_intervals(
            Extent1d::new(-0.25 * turn, 1.25 * turn).unwrap(),
            Extent1d::new(0.0, 10.0).unwrap(),
        );
        assert_eq!(in_domain(&s, wide), Some(wide));
        match s.to_nurbs(&wide) {
            Err(SurfaceError::OutsideDomain { axis, .. }) => assert!(periodic(&s, axis)),
            other => panic!("a box of 1.5 turns: {other:?}"),
        }
        let one = Extent2d::from_intervals(
            Extent1d::new(-0.25 * turn, 0.75 * turn).unwrap(),
            Extent1d::new(0.0, 10.0).unwrap(),
        );
        assert!(s.to_nurbs(&in_domain(&s, one).unwrap()).is_ok());
    }
}
