// Written for solidcorex. Apache-2.0.
//! The NURBS twin of a body (row PF4726): the same body with each analytic or procedural
//! face's surface replaced by its exact NURBS image over the face's uv box, in the same uv
//! ([`Surface::to_nurbs`]), so every pcurve, edge and vertex still holds and the ids stay.
//!
//! The twin is the same point set as the body. An operation that stays on its inputs'
//! represented trims should give the same result on both, up to the faces' recorded
//! accuracy: a twin that refuses there, or builds another volume, shows an operation reading
//! a surface's kind where it should read its geometry (a merge that compares surfaces by
//! kind, a closed form taken only for an analytic face). Past the trims the two can differ by
//! design (an analytic face continued round its axis, a patch extended from its boundary), so
//! a difference is evidence to judge against the shape the user expects, not a verdict for
//! the analytic body. Runners rerun cases on twins; tests build twins of their bodies.
//!
//! **The box.** The image is taken over the face's [`uv_box`](scx_brep::Face::uv_box),
//! intersected with the surface's domain: a bounded direction (a procedural surface's
//! generator, a cone's apex side) is cut to its ends. A bounded direction of an analytic
//! kind (a sphere's latitude) is taken whole, as the pin images a sphere pole to pole
//! (PF6005, PF6006). A box a period or more long in a
//! periodic direction is imaged over one whole period, chosen by where the face's uvs (its
//! box) lie (PF5973):
//! - inside one turn from a start of the surface's periods (a face all round once, PF5451):
//!   that turn, so the image closes on itself as the surface does;
//! - inside one turn from elsewhere (a sheet bounded over `[P/4, 5P/4]`): the turn from the
//!   box's start, its own chart, so every uv of the face is on the image as it stands, where
//!   the receiving converter admits it (its width as computed at most a period);
//! - otherwise, chosen up front (a face whose loops sit either side of the seam, PF4789: a
//!   pipe's face; a box a rounding past a turn; a shifted chart one turn wide whose computed
//!   width is a rounding over a period): a turn from a start of the periods, closed across
//!   its ends ([`NurbsSurface::with_period`](scx_nurbs_surface::NurbsSurface::with_period)),
//!   so a uv past the cut is evaluated on it a period away (the pin's `turn_to_nurbs` takes
//!   each surface's NURB over its natural, periodic domain the same way). A point taken past
//!   an open chart's end by extrapolation is not on its image: the turn holds every uv.
//!
//! A box shorter than a period is not cut: a face whose loops cross a seam has a box that
//! starts or ends a rounding past the turn, which the kinds' images take within their
//! turn's slack (PF3011).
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
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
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
    /// The body has no such face ([`nurbs_image`]).
    NoFace(FaceId),
}

impl TwinError {
    /// The kind: a face's image as its surface's refusal, a stop and a spent budget too.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Image { cause, .. } => cause.kind(),
            Self::Finish(_) => ErrorKind::Defect,
            Self::NoFace(_) => ErrorKind::Refused,
        }
    }
}

impl std::fmt::Display for TwinError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Image { cause, .. } => {
                write!(f, "a face has no NURBS image over its uv box: {cause}")
            }
            Self::Finish(c) => write!(f, "the twin does not finish: {c}"),
            Self::NoFace(_) => f.write_str("no such face in the body"),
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
        if keep.contains(&id) {
            kept.push((id, Kept::Asked));
            continue;
        }
        match nurbs_image(body, id)? {
            Ok(n) => swaps.push((id, Surface::Nurbs(Arc::new(n)))),
            Err(why) => kept.push((id, why)),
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

/// The exact NURBS image of face `face` of `body` over its uv box, in the face's own uv (module
/// docs) and under `body`'s resolution: what [`nurbs_twin`] puts the face on; or why the face
/// keeps its surface.
///
/// # Errors
///
/// [`TwinError::NoFace`] for a face `body` does not hold; [`TwinError::Image`] where the kind
/// refuses its image over the box.
pub fn nurbs_image(body: &Brep, face: FaceId) -> Result<Result<NurbsSurface<3>, Kept>, TwinError> {
    let f = body.face(face).ok_or(TwinError::NoFace(face))?;
    let s = f.surface();
    if matches!(s, Surface::Nurbs(_)) {
        return Ok(Err(Kept::Nurbs));
    }
    let Some(over) = f
        .uv_box()
        .and_then(|b| in_domain(s, b))
        .map(|b| whole_bounded(s, b))
    else {
        return Ok(Err(Kept::NoBox));
    };
    // A face spanning a period or more (PF5451, PF5973) is imaged over one whole turn,
    // closed across its ends where its uvs run past that turn (`whole_turns`); the box
    // and axes are chosen first and the image's answer is read once, so a sweep's face
    // stays as `Kept::Inexact` whatever its box. perf: one image, where a face all round
    // took two before.
    let (over, axes) = whole_turns(s, over).unwrap_or((over, Vec::new()));
    let image = |cause| TwinError::Image { face, over, cause };
    // the face's own reach, and how far its image may lie from it
    let held = f.uv_extent().unwrap_or(over);
    let zone = body.resolution().zone().mm();
    let within = f.accuracy().map_or(zone, |a| a.length().mm().min(zone));
    match s.to_nurbs_about(&over, &held, within) {
        Ok(mut n) => {
            for axis in axes {
                n = n
                    .with_period(axis)
                    .map_err(|e| image(SurfaceError::Nurbs(e)))?;
            }
            Ok(Ok(n))
        }
        Err(SurfaceError::Procedural(ProceduralError::Inexact { .. })) => Ok(Err(Kept::Inexact)),
        Err(cause) => Err(image(cause)),
    }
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

/// The rounding of a closed loop's ends, relative to a period (PF3011): a box no further
/// than this either side of a turn from a start of the periods takes that turn.
const PAST_TURN: f64 = 1e-9;

/// `over` with each periodic direction it spans a period or more of taken as one turn `[a, b]`
/// the receiving converter admits (its computed width `b - a` at most the period), and the
/// directions whose uvs that turn does not hold, to be closed across their ends (module
/// docs, PF5973). `None` when no direction spans a period.
///
/// Per direction, in order, with `N` the turn from the start of the periods nearest the box's
/// start:
/// 1. `N`, open, if it holds the box;
/// 2. `N` closed across its ends, if the box lies in it to the rounding of a closed loop's
///    ends (`PAST_TURN`): the uvs the rounding puts past it are evaluated on it a period
///    away (extrapolating a chart past its end does not cover it);
/// 3. the box's own chart from its start, open, if that is admitted and holds the box;
/// 4. else, chosen up front, a turn from a start of the periods inside the box (or the one
///    before it) closed across its ends.
fn whole_turns(s: &Surface, over: Extent2d) -> Option<(Extent2d, Vec<ParamAxis>)> {
    let d = s.domain();
    let mut axes = Vec::new();
    let mut turn = |axis, x: Extent1d, d: ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } if x.length() >= period => {
            let (lo, hi) = (x.min(), x.max());
            let holds = |a: f64| {
                let b = a + period;
                (b - a <= period && a <= lo && hi <= b).then_some(b)
            };
            // a closed turn from `a`: its end a rounding in where `a + period` is wider than
            // a period as computed (the closed image's period is its domain's computed length)
            let mut closed = |a: f64| {
                let mut b = a + period;
                for _ in 0..4 {
                    if b - a <= period {
                        break;
                    }
                    b = b.next_down();
                }
                axes.push(axis);
                Extent1d::new(a, b)
            };
            let natural = base + period * ((lo - base) / period).round();
            if let Some(b) = holds(natural) {
                return Extent1d::new(natural, b);
            }
            let slack = period * PAST_TURN;
            if lo >= natural - slack && hi <= natural + period + slack {
                return closed(natural);
            }
            if let Some(b) = holds(lo) {
                return Extent1d::new(lo, b);
            }
            let start = base + period * ((lo - base) / period).ceil();
            closed(if start + period <= hi {
                start
            } else {
                start - period
            })
        }
        _ => None,
    };
    let u = turn(ParamAxis::U, over.x_interval(), d.u);
    let v = turn(ParamAxis::V, over.y_interval(), d.v);
    if u.is_none() && v.is_none() {
        return None;
    }
    let ext = Extent2d::from_intervals(
        u.unwrap_or_else(|| over.x_interval()),
        v.unwrap_or_else(|| over.y_interval()),
    );
    Some((ext, axes))
}

impl scx_brep::Located for TwinError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Image { face, .. } => face.loci(),
            Self::Finish(c0) => c0.loci(),
            Self::NoFace(c0) => c0.loci(),
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::Point2;
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    fn pipe() -> Surface {
        let c = Cylinder::new(Frame::WORLD, Length::from_mm(8.0), Sense::Forward).unwrap();
        Surface::Cylinder(c)
    }

    fn period(s: &Surface, axis: ParamAxis) -> f64 {
        let d = s.domain();
        match if axis == ParamAxis::U { d.u } else { d.v } {
            ParamDomain::Periodic { period, .. } => period,
            other => panic!("{axis:?}: {other:?}"),
        }
    }

    fn uv_box(u: (f64, f64), v: (f64, f64)) -> Extent2d {
        Extent2d::from_intervals(
            Extent1d::new(u.0, u.1).unwrap(),
            Extent1d::new(v.0, v.1).unwrap(),
        )
    }

    /// The image `whole_turns` gives over `over` meets the surface at a grid of the whole
    /// box (every uv the face's pcurves may hold) within 1e-9 mm; the turn and closed
    /// directions it took.
    fn imaged(s: &Surface, over: Extent2d) -> (Extent2d, Vec<ParamAxis>) {
        let (one, axes) = whole_turns(s, over).expect("a period spanned");
        let mut n = s.to_nurbs(&one).unwrap();
        for a in &axes {
            n = n.with_period(*a).unwrap();
        }
        let image = Surface::Nurbs(Arc::new(n));
        let (u, v) = (over.x_interval(), over.y_interval());
        for i in 0..=24 {
            for j in 0..=4 {
                let uv = Point2::new(
                    u.min() + u.length() * f64::from(i) / 24.0,
                    v.min() + v.length() * f64::from(j) / 4.0,
                );
                let gap = (image.point(uv) - s.point(uv)).length();
                assert!(gap < 1e-9, "{over:?} at {uv:?}: {gap}");
            }
        }
        (one, axes)
    }

    /// PF5973: a box past one turn (loops either side of the seam) is imaged over one whole
    /// period, closed across its ends: the image is the cylinder at every point of the box,
    /// the part past the turn included (evaluated a period away).
    #[test]
    fn a_box_past_one_turn_is_imaged_over_one_whole_period() {
        let s = pipe();
        let turn = match s.domain().u {
            ParamDomain::Periodic { period, .. } => period,
            other => panic!("cylinder u: {other:?}"),
        };
        let wide = Extent2d::from_intervals(
            Extent1d::new(-0.25 * turn, 1.25 * turn).unwrap(),
            Extent1d::new(0.0, 10.0).unwrap(),
        );
        let (one, axes) = whole_turns(&s, wide).expect("past one turn");
        assert_eq!(axes, [ParamAxis::U]);
        let u = one.x_interval();
        assert!((u.length() - turn).abs() < 1e-12 && u.min() >= wide.x_interval().min());
        assert_eq!(one.y_interval(), wide.y_interval());
        let n = s.to_nurbs(&one).unwrap().with_period(ParamAxis::U).unwrap();
        let image = Surface::Nurbs(Arc::new(n));
        for k in 0..=12 {
            let uv = Point2::new(-0.25 * turn + 1.5 * turn * f64::from(k) / 12.0, 3.0);
            let gap = (image.point(uv) - s.point(uv)).length();
            assert!(gap < 1e-9, "u = {}: {gap}", uv.x);
        }
        // less than one turn takes the plain image
        let part = Extent2d::from_intervals(
            Extent1d::new(-0.25 * turn, 0.5 * turn).unwrap(),
            Extent1d::new(0.0, 10.0).unwrap(),
        );
        assert_eq!(whole_turns(&s, part), None);
    }

    /// PF5973 (t2's probe): a drum side from a start of the periods keeps that turn, not
    /// closed; a sheet over one turn shifted a quarter, `[P/4, 5P/4]`, is imaged over its own
    /// turn (the aligned turn left its last quarter off the image, 1.49 mm at `1.125 P`).
    #[test]
    fn a_single_turn_is_imaged_over_the_turn_its_uvs_lie_in() {
        let s = pipe();
        let p = period(&s, ParamAxis::U);
        let (one, axes) = imaged(&s, uv_box((0.0, p), (0.0, 10.0)));
        assert!(
            axes.is_empty() && one.x_interval().min() == 0.0,
            "{one:?} {axes:?}"
        );
        let (one, axes) = imaged(&s, uv_box((0.25 * p, 1.25 * p), (0.0, 10.0)));
        assert!(axes.is_empty(), "{axes:?}");
        assert!((one.x_interval().min() - 0.25 * p).abs() < 1e-12, "{one:?}");
    }

    /// PF5973 (t2 1220zzKW): a box a rounding past a turn, `[0, P (1 + 0.5e-9)]`, is not held
    /// by the turn's chart (extrapolating past its end does not cover it): it is closed across
    /// its ends, as is a box `4e-9 P` past a turn from a start of the periods or a quarter on.
    #[test]
    fn a_box_any_way_past_a_turn_is_closed_across_its_ends() {
        let s = pipe();
        let p = period(&s, ParamAxis::U);
        let (one, axes) = imaged(&s, uv_box((0.0, p * (1.0 + 0.5e-9)), (0.0, 10.0)));
        assert_eq!(axes, [ParamAxis::U]);
        assert!(one.x_interval().min() == 0.0, "{one:?}");
        for at in [0.0, 0.25 * p] {
            let (_, axes) = imaged(&s, uv_box((at, at + p * (1.0 + 4e-9)), (0.0, 10.0)));
            assert_eq!(axes, [ParamAxis::U], "from {at}");
        }
    }

    /// PF5973 (t2 1220zzKW): a procedural revolution about `+Z` of the line `(1,0,0)-(1,0,1)`
    /// over `u = [1.2, 2.2]`: the shifted chart's computed width is `1.0000000000000002`, more
    /// than the period 1, which the converter refuses (`OutsideDomain(U)`). The natural turn
    /// `[1, 2]`, closed across its ends, is taken up front; starts 0.2 and 1.25 keep their own
    /// charts.
    #[test]
    fn a_shifted_turn_wider_than_a_period_as_computed_takes_the_natural_turn_closed() {
        use scx_curve::{Curve, Line};
        use scx_num::math::{Point3, Vec3};
        use scx_surface::{Definition, Procedural, Revolution};
        let line = Line::through(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0)).unwrap();
        let r = Revolution::new(
            &Curve::Line(line),
            Extent1d::new(0.0, 1.0).unwrap(),
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let s = Surface::Procedural(Arc::new(
            Procedural::new(Definition::Revolution(r)).unwrap(),
        ));
        let p = period(&s, ParamAxis::U);
        assert_eq!(p, 1.0);
        assert!(2.2 - 1.2 > p, "the control's rounding");
        let (one, axes) = imaged(&s, uv_box((1.2, 2.2), (0.0, 1.0)));
        assert_eq!(axes, [ParamAxis::U]);
        assert_eq!((one.x_interval().min(), one.x_interval().max()), (1.0, 2.0));
        for at in [0.2, 1.25] {
            let (one, axes) = imaged(&s, uv_box((at, at + 1.0), (0.0, 1.0)));
            assert!(axes.is_empty(), "from {at}: {axes:?}");
            assert_eq!(one.x_interval().min(), at);
        }
    }

    /// A doubly periodic face (a torus): `u` one turn shifted a quarter (its own turn), `v`
    /// past one turn (closed): the image is the torus over the whole box.
    #[test]
    fn a_torus_box_takes_each_direction_s_turn_by_its_own_coverage() {
        let t = scx_surface::Torus::new(
            Frame::WORLD,
            Length::from_mm(10.0),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap();
        let s = Surface::Torus(t);
        let (p, q) = (period(&s, ParamAxis::U), period(&s, ParamAxis::V));
        let (one, axes) = imaged(&s, uv_box((0.25 * p, 1.25 * p), (-0.1 * q, 1.1 * q)));
        assert_eq!(axes, [ParamAxis::V]);
        assert!((one.x_interval().min() - 0.25 * p).abs() < 1e-12, "{one:?}");
    }
}
