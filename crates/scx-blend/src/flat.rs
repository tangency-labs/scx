// Written for solidcorex. Apache-2.0.
//! Lines and planes written as NURBS (research 80, row `BL16n`): the crease trim takes a line
//! edge between two planes, and a body made by a loft or a Boolean with a loft writes its flat
//! walls as NURBS surfaces and their edges as NURBS curves. Each is read as the line or plane
//! it lies on only where that is proved, never sampled:
//!
//! - **A curve** lies on the line through its ends where every control point does: with
//!   positive weights the curve is a convex combination of its control points (Piegl and
//!   Tiller, *The NURBS Book*, §4.2, the strong convex hull property), so its distance from
//!   the line is no more than theirs. Their projections along the line must also run one way,
//!   so the curve covers the segment between its ends once and no more.
//! - **A surface** is a plane where [`scx_surface::recognize`]'s certificate proves it over the
//!   face's uv box within the approximation tolerance. The Booleans cannot meet a NURBS face
//!   with a plane on it (the pair is not resolved), so before them the trim puts each face so
//!   read on its plane ([`scx_local::replace_faces`]: the edges between planes become their
//!   exact lines, every vertex moves by no more than the tolerance).
//!
//! Anything else is not read: the caller refuses it by name, as before.
//!
//! **Corners (row `BL60`).** A corner refused `NotPlanar` only because its rounds' edges are
//! NURBS lines between NURBS planes ([`corner_flats`]) is not curved: the blend puts those
//! faces on their planes first ([`flatten`], the same [`scx_local::replace_faces`] and the
//! same vertex-move bound) and blends the body so made, whose corner the closed forms take.
//!
//! **The walls at an edge's ends (row `PF835`).** With the faces of the blended edges go the
//! NURBS planes at those edges' ends ([`Flats::at_ends`]), each proved as above, and no face
//! farther off. Beside a wall left a net, a line edge still on both stays as it is
//! ([`kept_lines`]); any other edge of a replaced face is met again, between two planes as
//! their line. A round that runs
//! out at a NURBS end face ([`crate::GeomError::RunOut`]), or whose cut by its net is not
//! traced ([`crate::GeomError::RibTrace`]), is blended again on the body so flattened
//! ([`run_out_flats`]): the pin continues the end face past its edge there, which a plane
//! does with no net. Every vertex and edge of a flattened face stays within the body's
//! resolution of where it was ([`flatten`]), and the result's [`Changes`] name each.

use core::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_boolean::{Repair, poles_stay, repaired};
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, Face, FaceId, FitCause, PcurveWriteError, UseGeom,
    VertexId,
};
use scx_curve::{Curve, CurveError, Line};
use scx_local::{LocalDefect, LocalError, LocalRefusal, ReplaceUnsupported};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Basis, Cert, Claim, Owed, Reads, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::predicates::orient3d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::certificate::{Analytic, Proof, on_analytic};
use scx_surface::no_width::{WEIGHT_SPLITS, weight_halves};
use scx_surface::{
    Aim, Definition, GapError, Plane, RecognizeKinds, Recognized, Short, Surface, SurfaceError,
    curve_surface_gap, normals_oppose, recognize, recognize_kinds,
};

use crate::balance::{noted, on_balance};
use crate::{Corner, CornerRoute, InsertError, Plan, SetbackWhy, TraceError};

/// The start and unit direction of the line `curve` lies on over `interval`, within `tol`
/// ([`Curve::line_within`]).
pub(crate) fn line_of(curve: &Curve, interval: Extent1d, tol: f64) -> Option<(Point3, Vec3)> {
    curve.line_within(interval, tol)
}

/// Why [`proved_plane`] stopped short.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Halt {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The call was stopped.
    Stopped,
}

impl From<Exhausted> for Halt {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for Halt {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

impl From<Halt> for TraceError {
    fn from(h: Halt) -> Self {
        match h {
            Halt::Exhausted(e) => e.into(),
            Halt::Stopped => Stopped.into(),
        }
    }
}

impl From<Halt> for InsertError {
    fn from(h: Halt) -> Self {
        match h {
            Halt::Exhausted(e) => e.into(),
            Halt::Stopped => Self::Stopped,
        }
    }
}

impl From<Halt> for crate::runout::Missed {
    fn from(h: Halt) -> Self {
        match h {
            Halt::Exhausted(e) => Self::Exhausted(e),
            Halt::Stopped => Self::Stopped,
        }
    }
}

impl From<Halt> for SurfaceError {
    fn from(h: Halt) -> Self {
        match h {
            Halt::Exhausted(e) => Self::Exhausted(e),
            Halt::Stopped => Self::Stopped,
        }
    }
}

impl From<Halt> for crate::PlanError {
    fn from(h: Halt) -> Self {
        match h {
            Halt::Exhausted(e) => e.into(),
            Halt::Stopped => Stopped.into(),
        }
    }
}

/// The plane `face`'s surface is: a plane as it is, or a NURBS surface proved within `acc`
/// of one over the whole face ([`cover`]) by
/// [`scx_surface::recognize`]'s certificate. `None` where none is proved, or for another
/// surface.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn proved_plane(
    body: &Brep,
    face: FaceId,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Plane>, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let s = f.surface();
    if let Surface::Plane(p) = s {
        return Ok(Some(*p));
    }
    if !matches!(s, Surface::Nurbs(_)) {
        return Ok(None);
    }
    let Some(over) = cover(f) else {
        return Ok(None);
    };
    plane_over(s, &over, acc, budget, stop)
}

/// Pays for the first read of `f`'s box before it is made: one unit for each use, and one for each pole of its
/// image, or of the 3-D spline its image is a chart of.
pub(crate) fn pay_boundary(f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    for u in f.uses() {
        pay(1 + u.geom().stored_points(), budget, stop)?;
    }
    Ok(())
}

/// `n` units, the stop looked at first.
pub(crate) fn pay(n: u64, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Stopped)?;
    budget.charge(n).map_err(Halt::Exhausted)
}

/// Pays for the stored numbers [`normal_at`] and [`whole_wall`] read of a net's face, once for both and
/// before either: [`pay_boundary`], and one unit for each pole of the net. Nothing for any other face.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn pay_wall(f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    let Surface::Nurbs(n) = f.surface() else {
        return Ok(());
    };
    pay_boundary(f, budget, stop)?;
    pay(n.points().points().len() as u64, budget, stop)
}

/// A box that holds all of `f` ([`Face::uv_reach_by`]), `paid` told of the refinement of its boundary
/// ([`Face::uv_box_by`]) before what the reach reads of it.
pub(crate) fn reach_paid(
    f: Face<'_>,
    mut paid: impl FnMut(u64) -> Result<(), Halt>,
) -> Result<Option<Extent2d>, Halt> {
    if f.uv_box_by(&mut paid)?.is_none() {
        return Ok(None);
    }
    f.uv_reach_by(paid)
}

/// [`cover`], `paid` told before each step what it reads: the uses and their stored numbers ([`pay_boundary`]), then
/// as [`reach_paid`], which on a closed net may read every use again for each side of the box.
pub(crate) fn cover_paid(
    f: Face<'_>,
    mut paid: impl FnMut(u64) -> Result<(), Halt>,
) -> Result<Option<Extent2d>, Halt> {
    for u in f.uses() {
        paid(1 + u.geom().stored_points())?;
    }
    let reach = reach_paid(f, paid)?;
    Ok(reach.and_then(|b| clipped(f.surface(), b)))
}

/// The normal of the plane `face`'s surface is, a net's proved within `acc` of it over the face's box
/// ([`cover`], cut at the ends of the net), and whether it may be taken for the whole face's own side: always a
/// plane's, and a net's where every normal over that box is proved on that side and no part of the face
/// is on the net's continuation past an end ([`Face::uv_reach_by`]). `None` where no plane is proved.
/// What is read of the face is paid for before it is read, the first read of its box too.
///
/// # Errors
///
/// As [`proved_plane`].
// perf: PF9585: a use of a net's face is one unit, and one for each pole of its image, or of the 3-D
// spline its image is a chart of; a plane reads none
pub(crate) fn flat_normal(
    body: &Brep,
    face: FaceId,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec3, bool)>, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let s = f.surface();
    if let Surface::Plane(p) = s {
        return Ok(Some((p.normal(Point2::new(0.0, 0.0)).as_vec(), true)));
    }
    if !matches!(s, Surface::Nurbs(_)) {
        return Ok(None);
    }
    pay_boundary(f, budget, stop)?;
    let Some(over) = cover(f) else {
        return Ok(None);
    };
    let (n, sided) = match recognize_kinds(s, &over, acc, RecognizeKinds::Plane, budget, stop) {
        Ok(Some(
            ref r @ Recognized {
                surface: Surface::Plane(p),
                deviation,
                ..
            },
        )) if deviation <= acc.length() => (
            p.normal(Point2::new(0.0, 0.0)).as_vec(),
            r.owed.is_empty() && r.side_reaches_ends(),
        ),
        Err(SurfaceError::Exhausted(e)) => return Err(Halt::Exhausted(e)),
        Err(SurfaceError::Stopped) => return Err(Halt::Stopped),
        Ok(_) | Err(_) => return Ok(None),
    };
    let reach = f.uv_reach_by(|n| {
        stop.check().map_err(|_| Halt::Stopped)?;
        budget.charge(n).map_err(Halt::Exhausted)
    })?;
    let all = reach.is_some_and(|r| over.union(r) == over);
    Ok(Some((n, sided && all)))
}

/// [`proved_plane`] with the proved bound on the surface's distance from it over the face, zero
/// for a plane as it is.
///
/// # Errors
///
/// As [`proved_plane`].
pub(crate) fn plane_bound(
    body: &Brep,
    face: FaceId,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Plane, Length)>, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let s = f.surface();
    match (s, cover(f)) {
        (Surface::Plane(p), _) => Ok(Some((*p, Length::ZERO))),
        (Surface::Nurbs(_), Some(over)) => plane_bound_over(s, &over, acc, budget, stop),
        _ => Ok(None),
    }
}

/// Whether the net of `face` is proved within `acc` of `plane` and on its side over the whole face
/// ([`cover`]): the bounds of [`recognize_kinds`], read against this plane as stored, for one that is not
/// the plane they gave. `false` where either is not proved, and for a face on no net.
///
/// The box is cut at the ends of the net's domain, and a face that runs on past one, by a rounding of its
/// loops or by more, lies on the end span continued there. Both bounds are read on that strip too
/// ([`strips`]; t2's review 1296N).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn holds_net(
    body: &Brep,
    face: FaceId,
    plane: &Plane,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(false);
    };
    let s = f.surface();
    let (Some(over), Surface::Nurbs(n)) = (cover(f), s) else {
        return Ok(false);
    };
    let Some((reach, strips)) = strips(f, &over) else {
        return Ok(false);
    };
    let surface = Surface::Plane(*plane);
    let near = near_continued(s, &reach, !strips.is_empty(), &surface, acc, budget, stop)?;
    if !near {
        return Ok(false);
    }
    // no strip beside an end is left out (a `within` of zero), nor anything owed
    let side = match normals_oppose(&surface, s, &over, Length::ZERO, budget, stop) {
        Ok(side) => side.is_some_and(|x| !x.opposed && x.owed.is_empty() && x.short.is_none()),
        Err(SurfaceError::Exhausted(e)) => return Err(Halt::Exhausted(e)),
        Err(SurfaceError::Stopped) => return Err(Halt::Stopped),
        Err(_) => false,
    };
    if !side {
        return Ok(false);
    }
    let z = plane.frame().z().as_vec();
    for strip in &strips {
        if !faces_along(n, *strip, z, WEIGHT_SPLITS, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the net `s` is proved within `acc` of the plane `on` over `reach`: past the ends of its domain
/// where `continued`, on the end spans' own continuation, whose rounding ([`NurbsSurface::extended_within`])
/// is counted.
fn near_continued(
    s: &Surface,
    reach: &Extent2d,
    continued: bool,
    on: &Surface,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let (Surface::Nurbs(n), Some(kind)) = (s, Analytic::of(on)) else {
        return Ok(false);
    };
    let (whole, by) = if continued {
        // a direction that repeats is not continued: a face past its cut lies on another copy
        let d = n.domain();
        let to = |axis, have: Extent1d, e: Extent1d| match n.period(axis) {
            Some(_) => have,
            None => have.union(e),
        };
        let to = Extent2d::from_intervals(
            to(ParamAxis::U, d.x_interval(), reach.x_interval()),
            to(ParamAxis::V, d.y_interval(), reach.y_interval()),
        );
        match n.extended_within(to) {
            Ok((whole, Some(by))) => (Surface::Nurbs(Arc::new(whole)), by),
            Ok((_, None)) | Err(_) => return Ok(false),
        }
    } else {
        (s.clone(), 0.0)
    };
    let Ok(Surface::Nurbs(net)) = whole.restrict(*reach) else {
        return Ok(false);
    };
    match on_analytic(&net, &kind, acc, budget, stop) {
        Ok(Proof::Proved { bound }) => {
            Ok((Ivl::from(bound.mm()) + Ivl::from(by)).hi <= acc.length().mm())
        }
        Err(SurfaceError::Exhausted(e)) => Err(Halt::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(Halt::Stopped),
        Ok(_) | Err(_) => Ok(false),
    }
}

/// `over`, the box of `f` cut at the ends of its surface's domain ([`cover`]), carried on past each end
/// that a use of the face is not proved to stay within ([`scx_brep::UseGeom::stays`]), as far as the
/// loops' enclosures reach; and the strips past those ends, `u` and `v` each. `None` where a loop has no
/// finite enclosure.
fn strips(f: Face<'_>, over: &Extent2d) -> Option<(Extent2d, Vec<[Ivl; 2]>)> {
    let domain = f.surface().domain();
    let mut hull = [(f64::INFINITY, f64::NEG_INFINITY); 2];
    for u in f.uses() {
        let p = match u.geom() {
            UseGeom::Point(p) => [Ivl::from(p.x), Ivl::from(p.y)],
            UseGeom::Pcurve { curve, interval } => {
                let p = curve.enclose_over(interval.min(), interval.max());
                [p.x, p.y]
            }
        };
        for ((lo, hi), p) in hull.iter_mut().zip(p) {
            if !(p.lo.is_finite() && p.hi.is_finite()) {
                return None;
            }
            (*lo, *hi) = (lo.min(p.lo), hi.max(p.hi));
        }
    }
    let [hu, hv] = hull;
    let side = |axis, d: ParamDomain, (lo, hi): (f64, f64), (from, to): (f64, f64)| {
        let ParamDomain::Bounded(d) = d else {
            return ((lo, hi), [None; 2]);
        };
        let stays = |end: f64, above| f.uses().all(|u| u.geom().stays(axis, end, above));
        let before = (from < d.min() && !stays(d.min(), true)).then(|| Ivl::new(from, d.min()));
        let after = (to > d.max() && !stays(d.max(), false)).then(|| Ivl::new(d.max(), to));
        let reach = (before.map_or(lo, |s| s.lo), after.map_or(hi, |s| s.hi));
        (reach, [before, after])
    };
    let ((u0, u1), us) = side(ParamAxis::U, domain.u, (over.x_min(), over.x_max()), hu);
    let ((v0, v1), vs) = side(ParamAxis::V, domain.v, (over.y_min(), over.y_max()), hv);
    let reach = Extent2d::from_bounds(u0, v0, u1, v1)?;
    let (u, v) = (Ivl::new(u0, u1), Ivl::new(v0, v1));
    let along_v = us.into_iter().flatten().map(|s| [s, v]);
    let along_u = vs.into_iter().flatten().map(|s| [u, s]);
    Some((reach, along_v.chain(along_u).collect()))
}

/// Whether the natural normal (`S_u x S_v`) of `n`, its end spans continued past its domain, is proved on
/// the side of `z` all over `b`. A box the enclosure does not settle is halved, `splits` times at most.
fn faces_along(
    n: &NurbsSurface<3>,
    b: [Ivl; 2],
    z: Vec3,
    splits: u32,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    if stop.check().is_err() {
        return Err(Halt::Stopped);
    }
    budget.charge(1).map_err(Halt::Exhausted)?;
    let jet = n.partials_over_continued::<1>(b, 0, About::Middle).ok();
    let along = jet.and_then(|jet| {
        let vec = |[x, y, z]: [Ivl; 3]| Vec3::new(x, y, z);
        let (u, v) = (vec(jet.get(1, 0)?), vec(jet.get(0, 1)?));
        let z = Vec3::new(Ivl::from(z.x), Ivl::from(z.y), Ivl::from(z.z));
        Some(u.cross(v).dot(z).lo > 0.0)
    });
    if along == Some(true) {
        return Ok(true);
    }
    let Some(left) = splits.checked_sub(1) else {
        return Ok(false);
    };
    let d = n.domain();
    let whole = [
        Ivl::new(d.x_min(), d.x_max()),
        Ivl::new(d.y_min(), d.y_max()),
    ];
    for half in weight_halves(b, whole) {
        if !faces_along(n, half, z, left, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The unit natural normal (`S_u x S_v`) of the plane `face`'s surface is exactly, over the face
/// and past it: a plane, or a polynomial net all of whose control points lie in the plane of three
/// of its corners, compared exactly ([`orient3d`]). `None` for any other, one within a tolerance of
/// a plane ([`proved_plane`]) among them: that says nothing of the net past the face's uv box.
///
/// The corners give the plane, not its side: a regular patch can turn past a half turn between
/// them, `(1 + v)(1 - u^2, 2 u, 0)` over `u` in `[-2, 2]` (t2's review 1222zB). The side is the
/// one [`natural_side`] proves over the whole face ([`cover`]); `None` where it proves none.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn exact_plane(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let s = f.surface();
    let n = match s {
        Surface::Plane(p) => return Ok(Some(Vec3::from(p.frame().z()))),
        Surface::Nurbs(n) => n,
        _ => return Ok(None),
    };
    let Some(normal) = corners_plane(n) else {
        return Ok(None);
    };
    let Some(over) = cover(f) else {
        return Ok(None);
    };
    Ok(match natural_side(s, over, normal, budget, stop)? {
        Some(true) => Some(normal),
        Some(false) => Some(-normal),
        None => None,
    })
}

/// The most pieces [`natural_side`] reads: a net of a plane as makers write it is settled whole,
/// the patch of [`exact_plane`]'s doc in 5.
const SIDE_PIECES: usize = 256;

/// Whether the natural normal of `s`, a plane of unit normal `n`, is `n` (`true`) or its opposite
/// everywhere over `over`: of each piece, quartered until it is, a cone proved to hold every
/// normal ([`Surface::normal_cone_over`]), so `s` is regular there. `None` where a piece is not
/// settled within [`SIDE_PIECES`], or two pieces differ.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn natural_side(
    s: &Surface,
    over: Extent2d,
    n: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, Halt> {
    let (mut left, mut side, mut read) = (vec![over], None, 0);
    while let Some(r) = left.pop() {
        budget.charge(1).map_err(Halt::Exhausted)?;
        stop.check().map_err(|_| Halt::Stopped)?;
        read += 1;
        // the normals are `n` or `-n`, one of them within the cone's half angle of its axis,
        // which is below a quarter turn: the side is the axis's, read where rounding cannot turn it
        let along = s.normal_cone_over(r).map(|(axis, _)| axis.dot(n));
        if let Some(a) = along.filter(|a| a.abs() > 1e-6) {
            if side.is_some_and(|x| x != (a > 0.0)) {
                return Ok(None);
            }
            side = Some(a > 0.0);
            continue;
        }
        let (u, v) = (
            [r.x_min(), 0.5 * (r.x_min() + r.x_max()), r.x_max()],
            [r.y_min(), 0.5 * (r.y_min() + r.y_max()), r.y_max()],
        );
        let halves = |x: [f64; 3]| [[x[0], x[1]], [x[1], x[2]]];
        for [u0, u1] in halves(u) {
            for [v0, v1] in halves(v) {
                let Some(q) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                    return Ok(None);
                };
                left.push(q);
            }
        }
        if read + left.len() > SIDE_PIECES {
            return Ok(None);
        }
    }
    Ok(side)
}

/// A unit normal of the plane all of the control points of the polynomial net `n` lie in
/// exactly ([`orient3d`]), either way round; `None` where they lie in none, or for a rational net.
fn corners_plane(n: &NurbsSurface<3>) -> Option<Vec3> {
    if n.weights().is_some() {
        return None;
    }
    let points = n.points();
    let (rows, columns) = (points.nrows(), points.ncols());
    let at = |i: usize, j: usize| points.get(i, j).map(|&[x, y, z]| Point3::new(x, y, z));
    let (o, a, b) = (
        at(0, 0)?,
        at(rows.checked_sub(1)?, 0)?,
        at(0, columns.checked_sub(1)?)?,
    );
    let (u, v) = (a - o, b - o);
    let normal = u.cross(v);
    let size = normal.length();
    // corners in a line, or so nearly that their normal carries more than rounding
    if size.is_nan() || size <= 1e-3 * u.length() * v.length() {
        return None;
    }
    let flat = (0..rows).all(|i| {
        (0..columns).all(|j| at(i, j).is_some_and(|p| orient3d(o, a, b, p) == Ordering::Equal))
    });
    flat.then(|| normal * (1.0 / size))
}

/// The direction `face`'s surface is swept along exactly, over the face and past it: a
/// cylinder's axis, an extrusion's, or that of a net whose rulings are one translation
/// ([`scx_nurbs_surface::NurbsSurface::extrusion_axis`]). `None` for any other.
pub(crate) fn extruded_along(body: &Brep, face: FaceId) -> Option<Vec3> {
    match body.face(face)?.surface() {
        Surface::Cylinder(c) => Some(Vec3::from(c.frame().z())),
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(e) => Some(e.along()),
            _ => None,
        },
        Surface::Nurbs(n) => n.extrusion_axis(),
        _ => None,
    }
}

/// The plane or cylinder the surface of `f` is over the whole face: one as it is, or the one a net is
/// proved within `acc` of over a box that holds all of the face ([`Face::uv_reach_by`]), every normal
/// there on its side. `None` for any other surface, where nothing is proved, and where part of the face
/// may be on the net's continuation past an end or on another copy of a closed net, which the
/// certificate does not read.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
// perf: PF11516: the caller has paid for the stored numbers ([`pay_wall`]); the refinement of the boundary is
// paid part by part, the same whether it was read before, and the certificate pays for itself. An
// analytic face costs a clone
pub(crate) fn whole_wall(
    f: Face<'_>,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, Halt> {
    let s = f.surface();
    let n = match s {
        Surface::Plane(_) | Surface::Cylinder(_) => return Ok(Some(s.clone())),
        Surface::Nurbs(n) => n,
        _ => return Ok(None),
    };
    let Some(reach) = reach_paid(f, |n| pay(n, budget, stop))? else {
        return Ok(None);
    };
    // the box of a face all round a closed net is the turn between its knots, which holds every copy
    let holds = |axis: ParamAxis, e: Extent1d| {
        let (a, z) = n.knot_vector(axis).ends();
        (a <= e.min() && e.max() <= z) || (n.period(axis).is_some() && e.length() >= z - a)
    };
    if !(holds(ParamAxis::U, reach.x_interval()) && holds(ParamAxis::V, reach.y_interval())) {
        return Ok(None);
    }
    let Some(over) = clipped(s, reach) else {
        return Ok(None);
    };
    match recognize_kinds(s, &over, acc, RecognizeKinds::UpToCylinder, budget, stop) {
        Ok(Some(r))
            if r.owed.is_empty() && r.side_reaches_ends() && r.deviation <= acc.length() =>
        {
            Ok(Some(r.surface).filter(|w| matches!(w, Surface::Plane(_) | Surface::Cylinder(_))))
        }
        Err(SurfaceError::Exhausted(e)) => Err(Halt::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(Halt::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// Every normal of the surface of `f` itself, a net's too, at the places its loops give its corner `v`.
/// `None` where `v` is no corner of it, or the normal has no enclosure there. A net's stored numbers are
/// paid for before ([`pay_wall`]).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn normal_at(
    f: Face<'_>,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3<Ivl>>, Halt> {
    let mut out: Option<Vec3<Ivl>> = None;
    for u in f.uses() {
        stop.check().map_err(|_| Halt::Stopped)?;
        budget.charge(1).map_err(Halt::Exhausted)?;
        let [starts, ends] = [u.start(), u.end()].map(|w| w.id() == v);
        for (here, first) in [(starts, true), (ends, false)] {
            if !here {
                continue;
            }
            let p = match u.geom() {
                UseGeom::Point(p) => p.map(Ivl::from),
                UseGeom::Pcurve { curve, interval } => {
                    let low = (u.sense() == Sense::Forward) == first;
                    let t = if low { interval.min() } else { interval.max() };
                    curve.point_over(Ivl::from(t))
                }
            };
            // each place by itself: a corner on the seam of a closed surface has one on either side
            let b = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi);
            let Some(n) = b.and_then(|b| f.surface().normal_over(b)) else {
                return Ok(None);
            };
            out = Some(out.map_or(n, |o| {
                Vec3::new(o.x.hull(n.x), o.y.hull(n.y), o.z.hull(n.z))
            }));
        }
    }
    Ok(out)
}

/// `face`'s surface as what it is over the face: a NURBS surface proved within `tol` of a
/// plane, cylinder or cone over the whole face ([`cover`]; [`scx_surface::recognize`]'s certificate,
/// which also proves the normals agree) is read as that, any other surface as it is. For a
/// step that uses the surface on the face only. `None` for no such face.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
///
/// perf: one recognition per NURBS face read; an analytic face costs a clone.
pub(crate) fn read_as(
    body: &Brep,
    face: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let s = f.surface();
    if !matches!(s, Surface::Nurbs(_)) {
        return Ok(Some(s.clone()));
    }
    let (Some(over), Some(acc)) = (cover(f), Accuracy::new(Length::from_mm(tol))) else {
        return Ok(Some(s.clone()));
    };
    match recognize(s, &over, acc, budget, stop) {
        Ok(Some(Recognized {
            surface: r @ (Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)),
            deviation,
            owed,
            ..
        })) if owed.is_empty() && deviation <= acc.length() => Ok(Some(r)),
        Err(SurfaceError::Exhausted(e)) => Err(Halt::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(Halt::Stopped),
        Ok(_) | Err(_) => Ok(Some(s.clone())),
    }
}

/// The plane or the sphere the NURBS surface of `face` is proved to be within `tol` over the
/// whole face ([`cover`]; [`scx_surface::recognize`]'s certificate). `None` where neither is proved, or
/// for another surface.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
///
/// perf: one recognition a call.
pub(crate) fn proved_plane_or_ball(
    body: &Brep,
    face: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let s = f.surface();
    if !matches!(s, Surface::Nurbs(_)) {
        return Ok(None);
    }
    let (Some(over), Some(acc)) = (cover(f), Accuracy::new(Length::from_mm(tol))) else {
        return Ok(None);
    };
    match recognize(s, &over, acc, budget, stop) {
        Ok(Some(Recognized {
            surface: r @ (Surface::Plane(_) | Surface::Sphere(_)),
            deviation,
            owed,
            ..
        })) if owed.is_empty() && deviation <= acc.length() => Ok(Some(r)),
        Err(SurfaceError::Exhausted(e)) => Err(Halt::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(Halt::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// The plane `face`'s whole surface is, past the face too: a plane as it is, or a NURBS
/// surface proved within `tol` of one over its whole domain (the pin's `is_planar` on the
/// surface). For a step that uses the surface past the face. `None` for any other surface, a
/// net that leaves the plane past the face included. With it how far the net is from that
/// plane, at most (`0` for a plane).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
///
/// perf: one recognition per NURBS face read.
pub(crate) fn whole_plane(
    body: &Brep,
    face: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Plane, f64)>, Halt> {
    match body.face(face).map(Face::surface) {
        Some(Surface::Plane(p)) => Ok(Some((*p, 0.0))),
        Some(s @ Surface::Nurbs(n)) => match Accuracy::new(Length::from_mm(tol)) {
            Some(acc) => {
                Ok(plane_bound_over(s, &n.domain(), acc, budget, stop)?.map(|(p, d)| (p, d.mm())))
            }
            None => Ok(None),
        },
        _ => Ok(None),
    }
}

/// Pays for the stored trims a proof over the face `f` reads ([`cover`]) and fills what the face keeps of them; nothing
/// for a face that is no net, whose surface is read as it is.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn trims_paid(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), Halt> {
    let net = |x: &Face<'_>| matches!(x.surface(), Surface::Nurbs(_));
    let Some(face) = body.face(f).filter(net) else {
        return Ok(());
    };
    match face.read_region_within(budget, stop) {
        Err(CurveError::Exhausted(e)) => return Err(Halt::Exhausted(e)),
        Err(CurveError::Stopped) => return Err(Halt::Stopped),
        Ok(()) | Err(_) => {}
    }
    // once more for a side at the cut of a closed net
    for u in face.uses() {
        budget
            .charge(1 + u.geom().stored_points())
            .map_err(Halt::Exhausted)?;
        stop.check().map_err(|_| Halt::Stopped)?;
    }
    Ok(())
}

/// The face's uv box clipped to its surface's own domain, for a place on the face; a proof of
/// the whole face reads [`cover`]. `None` where there is no box, or nothing is left of it.
pub(crate) fn patch(f: Face<'_>) -> Option<Extent2d> {
    f.uv_box().and_then(|b| clipped(f.surface(), b))
}

/// [`patch`] with nothing of the face left out at the cut of a closed net
/// ([`Face::uv_cover`]): for a bound of the whole face.
pub(crate) fn cover(f: Face<'_>) -> Option<Extent2d> {
    f.uv_cover().and_then(|b| clipped(f.surface(), b))
}

/// The patch of the NURBS surface of `face` the face lies on, proved within `acc` of a plane
/// as [`proved_plane`] proves it, for a caller that reads the plane off the patch itself.
/// `None` where none is proved, or for another surface.
///
/// The box's sides are its loops' enclosures, rounded outward, so a face that ends on a knot
/// has a box a few roundings past it, onto a span the face is not on. Such a side is put on
/// the knot where the loops' own pcurves are proved to stay on the near side of it
/// ([`trimmed`]). Elsewhere the box is kept whole: nearness to a knot does not tell the
/// padding from the face.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn proved_patch(
    body: &Brep,
    face: FaceId,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let s = f.surface();
    let (Surface::Nurbs(n), Some(over)) = (s, cover(f)) else {
        return Ok(None);
    };
    let over = trimmed(f, n, &over);
    Ok(plane_over(s, &over, acc, budget, stop)?.map(|_| over))
}

/// `over`, the uv box of `f` on its net `n`, with each side put on the last knot inside it
/// where every pcurve of the face's loops is proved on the near side of that knot
/// ([`scx_brep::UseGeom::stays`]): the face lies within its outer loop, so nothing of it is left out.
///
/// A side at the end of the net's domain is left alone (a face with no outer loop has the
/// whole domain for its box, and its loops do not bound it), and so is a closed direction,
/// where a loop may lie a period off.
fn trimmed(f: Face<'_>, n: &NurbsSurface<3>, over: &Extent2d) -> Extent2d {
    let domain = f.surface().domain();
    let side = |axis: ParamAxis, d: ParamDomain, lo: f64, hi: f64| {
        let ParamDomain::Bounded(d) = d else {
            return (lo, hi);
        };
        let on = |k: f64, above: bool| f.uses().all(|u| u.geom().stays(axis, k, above));
        let inside = || n.knots(axis).iter().copied().filter(|k| lo < *k && *k < hi);
        let first = inside().next().filter(|k| d.min() < lo && on(*k, true));
        let last = inside()
            .next_back()
            .filter(|k| hi < d.max() && on(*k, false));
        (first.unwrap_or(lo), last.unwrap_or(hi))
    };
    let (u0, u1) = side(ParamAxis::U, domain.u, over.x_min(), over.x_max());
    let (v0, v1) = side(ParamAxis::V, domain.v, over.y_min(), over.y_max());
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or(*over)
}

/// `b` clipped to `s`'s own domain where that is bounded; `None` where nothing is left. Along a
/// period of a net a box as long as the net's turn, or longer, is put on the turn between its
/// knots, which holds every point of it (row `PF6060`): the box of a face all round is a
/// rounding past that turn, where a reader of the knots' own spans is not on the net.
pub(crate) fn clipped(s: &Surface, b: Extent2d) -> Option<Extent2d> {
    let dom = s.domain();
    let turn = |axis: ParamAxis| match s {
        Surface::Nurbs(n) if n.period(axis).is_some() => Some(n.knot_vector(axis).ends()),
        _ => None,
    };
    let clip = |lo: f64, hi: f64, d: ParamDomain, axis| match (d, turn(axis)) {
        (ParamDomain::Bounded(e), _) => (lo.max(e.min()), hi.min(e.max())),
        (_, Some((a, z))) if hi - lo >= z - a => (a, z),
        _ => (lo, hi),
    };
    let (u0, u1) = clip(b.x_min(), b.x_max(), dom.u, ParamAxis::U);
    let (v0, v1) = clip(b.y_min(), b.y_max(), dom.v, ParamAxis::V);
    Extent2d::from_bounds(u0, v0, u1, v1)
}

/// The plane the NURBS surface `s` is within `acc` of over `over`, proved by
/// [`scx_surface::recognize`]'s certificate; `None` where none is proved.
fn plane_over(
    s: &Surface,
    over: &Extent2d,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Plane>, Halt> {
    Ok(plane_bound_over(s, over, acc, budget, stop)?.map(|(p, _)| p))
}

/// [`plane_over`] with the proved bound.
pub(crate) fn plane_bound_over(
    s: &Surface,
    over: &Extent2d,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Plane, Length)>, Halt> {
    match recognize_kinds(s, over, acc, RecognizeKinds::Plane, budget, stop) {
        Ok(Some(
            ref r @ Recognized {
                surface: Surface::Plane(p),
                deviation,
                ..
            },
        )) if deviation <= acc.length() && r.side_reaches_ends() => Ok(Some((p, deviation))),
        Err(SurfaceError::Exhausted(e)) => Err(Halt::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(Halt::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// The surface of `kinds` the net `s` may be replaced by over `over`: within `acc` of it, and its
/// normals proved on the net's own side over all of `over`. [`scx_surface::recognize`] also
/// answers where that side is left owed on a piece, or on the strip beside an end drawn to a
/// point by rounding alone ([`scx_surface::Recognized::short`]): a net may turn over there however
/// near the surface it stays (t2 1224S), so such an answer is `None` here. Reading a net's place
/// alone does not need this ([`plane_over`]).
fn sided(
    s: &Surface,
    over: &Extent2d,
    acc: Accuracy,
    kinds: RecognizeKinds,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, Halt> {
    let r = named(s, over, acc, kinds, budget, stop)?;
    Ok(r.filter(|r| r.owed.is_empty() && r.side_reaches_ends())
        .map(|r| r.surface))
}

/// The surface of `kinds` the net `s` is proved within `acc` of over `over`, with what the proof of its
/// side left owed.
fn named(
    s: &Surface,
    over: &Extent2d,
    acc: Accuracy,
    kinds: RecognizeKinds,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Recognized>, Halt> {
    match recognize_kinds(s, over, acc, kinds, budget, stop) {
        Ok(r) => Ok(r.filter(|r| r.deviation <= acc.length())),
        Err(SurfaceError::Exhausted(e)) => Err(Halt::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(Halt::Stopped),
        Err(_) => Ok(None),
    }
}

/// The cone the NURBS face `face` is proved to be over the whole face, within the approximation tolerance; `None` where
/// it is not, or that is not told. Its edges are not asked, so the face may not be one to put there ([`Flats::wall`]).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn cone_named(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<scx_surface::Cone>, InsertError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    pay(1, budget, cx.stop)?;
    let over = cover_paid(f, |n| pay(n, budget, cx.stop))?;
    let (Some(over), Some(acc)) = (over, Accuracy::new(cx.doc.resolution().approx())) else {
        return Ok(None);
    };
    let kinds = RecognizeKinds::UpToCone;
    let found = named(f.surface(), &over, acc, kinds, budget, cx.stop)?;
    Ok(found.and_then(|r| match r.surface {
        Surface::Cone(c) if r.owed.is_empty() => Some(c),
        _ => None,
    }))
}

/// The kinds a wall is put on beside a rim that stays on its faces ([`Flats::wall`]).
const UP_TO_CYLINDER: RecognizeKinds = RecognizeKinds::UpToCylinder;

/// A cylinder, sphere or cone a face is put on, and the repair of its net where it was taken for one.
type Wall = (Surface, Option<Repair>);

/// What a face's surface is proved to be over a region ([`flatness_reaching`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Flatness {
    /// Within the accuracy of a plane over the region: a plane as it is, or a NURBS surface
    /// [`scx_surface::recognize`]'s certificate proves so (as [`proved_plane`]).
    Plane,
    /// Not within the accuracy of any plane over the region: four of its points there span a
    /// tetrahedron wider than twice the accuracy ([`spans_beyond_a_plane`]).
    Curved,
    /// Neither proved: not read.
    Unclassified,
}

/// Row PF5487: what `face`'s surface is over the region a decision at its uv point `at`
/// relies on: the whole face's box ([`Face::uv_cover`]) grown to hold `at`, clipped to the surface's own domain. A
/// plane certificate over the face alone does not reach a point off it, where a net may
/// curve; one over this region does. A plane is [`Flatness::Plane`] as it is; a NURBS
/// surface where the certificate proves it so; any surface ([`Surface::Plane`] aside)
/// [`Flatness::Curved`] where four of its points over the region prove no plane holds it;
/// else [`Flatness::Unclassified`], never read as either.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn flatness_reaching(
    body: &Brep,
    face: FaceId,
    at: Point2,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Flatness, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(Flatness::Unclassified);
    };
    let s = f.surface();
    if matches!(s, Surface::Plane(_)) {
        return Ok(Flatness::Plane);
    }
    let reach = Extent2d::from_bounds(at.x, at.y, at.x, at.y);
    let Some(over) = f
        .uv_cover()
        .zip(reach)
        .and_then(|(b, a)| clipped(s, b.union(a)))
    else {
        return Ok(Flatness::Unclassified);
    };
    if matches!(s, Surface::Nurbs(_)) && plane_over(s, &over, acc, budget, stop)?.is_some() {
        return Ok(Flatness::Plane);
    }
    budget.charge(1).map_err(Halt::Exhausted)?;
    if spans_beyond_a_plane(s, &over, acc) {
        Ok(Flatness::Curved)
    } else {
        Ok(Flatness::Unclassified)
    }
}

/// Whether `s` is proved not within `acc` of any plane over `over`: of its points at a 3 x 3
/// grid over `over` (corners, edge middles and the middle), four span a tetrahedron wider
/// than `2 acc`. A slab holding a tetrahedron is at least its width, the least of its four
/// heights and its three opposite edges' line distances (the width of a polytope is reached
/// at a face against a vertex or at two edges), each `6V` over a cross product's length (a
/// face's normal, or two edges'), so the width is `6V` over the longest of the seven. A
/// surface within `acc` of a plane lies in a slab `2 acc` wide.
///
/// Row PF5487 (t2 1218zf, 1218zr): the test is a bound, not a floating estimate. Each grid
/// point is enclosed from the surface's own inputs ([`Surface::box_over`] at the point:
/// interval arithmetic on the kind's formula, rounded outward, so a frame's origin, a
/// radius, a height or a net's control points and weights enter before any cancellation),
/// never from the returned coordinates; a point it cannot enclose is left out. `6V` and the
/// seven cross products are enclosed from those boxes: a quartet is a witness only where the
/// least `|6V|` in its enclosure is above the largest cross length times `2 acc`, rounded
/// up. A quartet whose test is inconclusive is passed over and the next one tried; none
/// proved, the surface is not proved curved. A curve between the grid's points is not seen
/// either.
fn spans_beyond_a_plane(s: &Surface, over: &Extent2d, acc: Accuracy) -> bool {
    let ticks = |lo: f64, hi: f64| [lo, 0.5 * (lo + hi), hi];
    let mut pts: Vec<[Ivl; 3]> = Vec::with_capacity(9);
    for u in ticks(over.x_min(), over.x_max()) {
        for v in ticks(over.y_min(), over.y_max()) {
            if let Some(p) = enclosed_point(s, u, v) {
                pts.push(p);
            }
        }
    }
    let slab = Ivl::from(2.0) * Ivl::from(acc.length().mm());
    if !slab.is_finite() {
        return false;
    }
    for (i, &a) in pts.iter().enumerate() {
        for (j, &b) in pts.iter().enumerate().skip(i + 1) {
            for (k, &c) in pts.iter().enumerate().skip(j + 1) {
                for &d in pts.iter().skip(k + 1) {
                    let (ab, ac, ad) = (minus(b, a), minus(c, a), minus(d, a));
                    let (bc, bd, cd) = (minus(c, b), minus(d, b), minus(d, c));
                    let six_v = dot(cross(ab, ac), ad).mig();
                    let longest = [
                        cross(ab, ac),
                        cross(ab, ad),
                        cross(ac, ad),
                        cross(bc, bd),
                        cross(ab, cd),
                        cross(ac, bd),
                        cross(ad, bc),
                    ]
                    .iter()
                    .map(|&x| dot(x, x).sqrt().hi)
                    .fold(0.0_f64, f64::max);
                    let beyond = (slab * Ivl::from(longest)).hi;
                    // NaN or an unbounded enclosure fails the test: inconclusive, try the next
                    if six_v > beyond {
                        return true;
                    }
                }
            }
        }
    }
    false
}

/// `s`'s exact point at `(u, v)` enclosed from its inputs ([`Surface::box_over`] over the
/// point); `None` where it cannot be enclosed or the enclosure is not finite.
fn enclosed_point(s: &Surface, u: f64, v: f64) -> Option<[Ivl; 3]> {
    let b = s.box_over(Extent2d::from_bounds(u, v, u, v)?)?;
    let (lo, hi) = (b.min(), b.max());
    let p = [
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    ];
    p.iter().all(|c| c.is_finite()).then_some(p)
}

/// `a - b` enclosed.
fn minus(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `a x b` enclosed.
pub(crate) fn cross(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `a . b` enclosed.
pub(crate) fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Faces to put on planes, each with its plane.
pub(crate) type OnPlanes = Vec<(FaceId, Surface)>;

/// The planes the crease trim stands on, by face: a plane face's own, and a NURBS face's
/// where one is proved ([`Flats::plane`]). Each NURBS face is read once.
#[derive(Default)]
pub(crate) struct Flats {
    /// Each NURBS face read so far and the chain that asked first, with its plane where one
    /// was proved.
    read: BTreeMap<FaceId, (usize, Option<Plane>)>,
    /// Nets read on planes given for them ([`Self::given`]), each with its natural normal.
    given: BTreeMap<FaceId, Plane>,
    /// The loops of the faces read so far ([`crate::opening`]).
    pub(crate) loops: crate::opening::Loops,
}

impl Flats {
    /// The planes `nets` were read on by a section ([`crate::on_edge::Touch::nets`]), whether or not
    /// geometry is promoted: what else is asked of those faces is read on the same ones.
    pub(crate) fn given(nets: &[(FaceId, Point3, Vec3)]) -> Self {
        let plane = |&(face, at, normal): &(FaceId, Point3, Vec3)| match crate::own_plane::surface(
            at, normal,
        )? {
            Surface::Plane(p) => Some((face, p)),
            _ => None,
        };
        Self {
            given: nets.iter().filter_map(plane).collect(),
            ..Self::default()
        }
    }

    /// `nets`, each with a point and the normal of its tangent plane, on which its caller has shown it
    /// to lie: for a question asked of the faces ([`Self::facing_read`]), promoted or not. No face is
    /// put on its plane from this value.
    pub(crate) fn seen(nets: &[(FaceId, Point3, Vec3)]) -> Self {
        let given = Self::given(nets).given;
        Self {
            read: given.into_iter().map(|(f, p)| (f, (0, Some(p)))).collect(),
            ..Self::default()
        }
    }

    /// The plane `face`'s surface is, for `chain`: a plane as it is, or a NURBS surface
    /// proved within the approximation tolerance of one, on the net's own side, over the
    /// whole face ([`cover`]: also what runs past the cut of a closed net): the face may be put
    /// on it ([`sided`]). `None` where none is proved.
    ///
    /// # Errors
    ///
    /// [`InsertError`] where the budget runs out or the call is stopped.
    pub(crate) fn plane(
        &mut self,
        body: &Brep,
        face: FaceId,
        chain: usize,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Plane>, InsertError> {
        let Some(f) = body.face(face) else {
            return Ok(None);
        };
        let s = f.surface();
        if let Surface::Plane(p) = s {
            return Ok(Some(*p));
        }
        // promotion (PF6194): with it disabled a NURBS face is not read as a plane, so
        // nothing is flattened and each caller keeps its own route or refusal
        if let Some(p) = self.given.get(&face) {
            return Ok(Some(*p));
        }
        if !matches!(s, Surface::Nurbs(_)) || !cx.promotes() {
            return Ok(None);
        }
        if let Some((_, p)) = self.read.get(&face) {
            return Ok(*p);
        }
        let Some(acc) = Accuracy::new(cx.doc.resolution().approx()) else {
            return Ok(None);
        };
        let p = match cover(f) {
            Some(over) => sided(s, &over, acc, RecognizeKinds::Plane, budget, cx.stop)?,
            None => None,
        };
        let p = p.and_then(|s| match s {
            Surface::Plane(p) => Some(p),
            _ => None,
        });
        self.read.insert(face, (chain, p));
        Ok(p)
    }

    /// Adds to `with` the NURBS planes at the ends of `edges`, each with its plane. A face
    /// not proved a plane is left as it is.
    fn at_ends(
        &mut self,
        body: &Brep,
        edges: &BTreeSet<EdgeId>,
        with: &mut BTreeMap<FaceId, Plane>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), InsertError> {
        let faces = faces_at_ends(body, edges, budget, cx.stop)?;
        self.planes_of(body, faces, with, budget, cx)
    }

    /// Adds to `with` the NURBS planes at `vertex`, each with its plane, as [`Self::at_ends`].
    fn at_vertex(
        &mut self,
        body: &Brep,
        vertex: VertexId,
        with: &mut BTreeMap<FaceId, Plane>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), InsertError> {
        let Some(v) = body.vertex(vertex) else {
            return Ok(());
        };
        let at: BTreeSet<FaceId> = v
            .edges()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect();
        self.planes_of(body, at, with, budget, cx)
    }

    /// Adds to `with` each face of `faces` read and proved a NURBS plane, with its plane.
    fn planes_of(
        &mut self,
        body: &Brep,
        faces: BTreeSet<FaceId>,
        with: &mut BTreeMap<FaceId, Plane>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), InsertError> {
        for face in faces {
            budget.charge(1)?;
            if let Some(p) = self.plane(body, face, 0, budget, cx)?
                && self.tried(face)
            {
                with.insert(face, p);
            }
        }
        Ok(())
    }

    /// The unit outward normal (away from the solid) of `face`, a plane or a NURBS face
    /// proved one ([`Self::plane`]); `None` for any other.
    ///
    /// # Errors
    ///
    /// As [`Self::plane`].
    pub(crate) fn outward(
        &mut self,
        body: &Brep,
        face: FaceId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Vec3>, InsertError> {
        if let Some(n) = crate::runout::outward(body, face) {
            return Ok(Some(n));
        }
        self.plane(body, face, 0, budget, cx)?;
        Ok(self.facing(body, face))
    }

    /// [`Self::outward`] of a face read already: a plane, or a NURBS face read and proved one.
    pub(crate) fn facing(&self, body: &Brep, face: FaceId) -> Option<Vec3> {
        if let Some(n) = crate::runout::outward(body, face) {
            return Some(n);
        }
        let p = self.get(face)?;
        // the plane faces the way the net does over the face
        let net = || -> Option<Vec3> {
            let f = body.face(face)?;
            let mid = patch(f)?.mid();
            let up = Vec3::from(f.surface().normal(mid, [scx_nurbs::Approach::Above; 2])?);
            let z = Vec3::from(p.frame().z());
            let z = if z.dot(up) < 0.0 { -z } else { z };
            let solid = f.shell(scx_brep::FaceSide::Front).region().is_solid();
            Some(if solid { -z } else { z })
        };
        net()
    }

    /// [`Self::facing`], or the face to read first ([`Self::plane`]): a NURBS face not asked yet,
    /// where the operation `promotes` nets to the planes they are.
    pub(crate) fn facing_read(
        &self,
        body: &Brep,
        face: FaceId,
        promotes: bool,
    ) -> Result<Option<Vec3>, FaceId> {
        let net = body
            .face(face)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)));
        if promotes && net && !self.tried(face) {
            return Err(face);
        }
        Ok(self.facing(body, face))
    }

    /// [`crate::corner::reflex_at`] of `face`, a plane or a net read and proved one, or the face to
    /// read first, as [`Self::facing_read`]. A net's front normal is its own at the vertex.
    pub(crate) fn reflex_read(
        &self,
        body: &Brep,
        face: FaceId,
        v: VertexId,
        promotes: bool,
    ) -> Result<Option<bool>, FaceId> {
        let Some(f) = body
            .face(face)
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        else {
            return Ok(crate::corner::reflex_at(body, face, v));
        };
        if promotes && !self.tried(face) {
            return Err(face);
        }
        if self.get(face).is_none() {
            return Ok(None);
        }
        Ok(crate::corner::net_normal_at(f, f.surface(), v)
            .and_then(|n| crate::corner::turns_right(body, f, n, v)))
    }

    /// Adds to `with` the NURBS planes at the ends of `edges`, as [`Self::at_ends`], each a
    /// face to put on its plane.
    pub(crate) fn round_edges(
        &mut self,
        body: &Brep,
        edges: &BTreeSet<EdgeId>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<OnPlanes, InsertError> {
        let mut with = BTreeMap::new();
        self.at_ends(body, edges, &mut with, budget, cx)?;
        Ok(surfaces(with))
    }

    /// The surface of `kinds` the NURBS face `face` is put on, a cylinder, a sphere or a cone (rows
    /// `PF7233` and `PF8857`): proved within the
    /// approximation tolerance of one over the whole face ([`cover`]; [`scx_surface::recognize`]'s
    /// certificate, its side proved all over as [`sided`] asks, or a sphere's with the net's rounded
    /// poles made points: [`repaired`]), its frame turned to the face's own seam and pole
    /// ([`turned_to`]), every edge of the face a line or circle proved to stay on it
    /// ([`stays_on`]) and with a record that lets it ([`record_allows`]), so the face is put there
    /// without tracing an edge again. `None` where any of it is not proved, and with promotion disabled.
    ///
    /// perf: a recognition per NURBS face at the ends of rounds put on planes, beside a turn of
    /// two nets on it, or beside a closed rim whose blend leaves its face.
    fn wall(
        body: &Brep,
        face: FaceId,
        kinds: RecognizeKinds,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Wall>, InsertError> {
        let Some(f) = body
            .face(face)
            .filter(|f| cx.promotes() && matches!(f.surface(), Surface::Nurbs(_)))
        else {
            return Ok(None);
        };
        budget.charge(1)?;
        let res = cx.doc.resolution().approx();
        let tol = res.mm();
        let (Some(over), Some(acc)) = (cover(f), Accuracy::new(res)) else {
            return Ok(None);
        };
        let Some(r) = named(f.surface(), &over, acc, kinds, budget, cx.stop)? else {
            return Ok(None);
        };
        if !matches!(
            r.surface,
            Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Cone(_)
        ) {
            return Ok(None);
        }
        // a sphere whose only debt is a rounded pole is taken for the net repaired, never as proved
        let repair = if r.owed.is_empty() && r.side_reaches_ends() {
            None
        } else {
            let made = match repaired(f, &r, &over, acc, budget, cx.stop) {
                Err(SurfaceError::Exhausted(e)) => return Err(Halt::Exhausted(e).into()),
                Err(_) => return Err(Halt::Stopped.into()),
                Ok(made) => made,
            };
            match made {
                Some(repair) => Some(repair),
                None => return Ok(None),
            }
        };
        let Some(s) = turned_to(body, face, &r.surface) else {
            return Ok(None);
        };
        if repair.is_some() && !poles_stay(f, &s, 0.5 * tol) {
            return Ok(None);
        }
        let zone = body.resolution().zone();
        Ok(edges_stay(f, &s, 0.5 * tol, zone, budget, cx.stop)?.then_some((s, repair)))
    }

    /// The plane or cylinder the net of `face` may be put on as it stands ([`put_on`]), for a caller
    /// whose blend stays on the face: proved over the whole of it ([`Self::plane`], [`Self::wall`],
    /// nothing owed and no pole repaired), the face proved not to run on past an end of the net, where
    /// nothing is read of it, and every edge of the face proved to stay on the form ([`edges_stay`]).
    /// `None` where any of it is not proved, for a face on no net, and with promotion disabled. What is
    /// read of the face is paid for before it is read.
    pub(crate) fn form(
        &mut self,
        body: &Brep,
        face: FaceId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Surface>, InsertError> {
        let Some(f) = body.face(face).filter(|_| cx.promotes()) else {
            return Ok(None);
        };
        let Surface::Nurbs(n) = f.surface() else {
            return Ok(None);
        };
        crate::by_radius::region(f, budget, cx.stop)?;
        let reach = f.uv_reach_by(|n| {
            cx.stop.check().map_err(|_| Halt::Stopped)?;
            budget.charge(n).map_err(Halt::Exhausted)
        })?;
        let (Some(over), Some(reach)) = (cover(f), reach) else {
            return Ok(None);
        };
        // past the cut of a closed net the face is on another copy of what was read
        let holds = |axis, a: Extent1d, b: Extent1d| n.period(axis).is_some() || a.union(b) == a;
        if !(holds(ParamAxis::U, over.x_interval(), reach.x_interval())
            && holds(ParamAxis::V, over.y_interval(), reach.y_interval()))
        {
            return Ok(None);
        }
        if let Some(p) = self.plane(body, face, 0, budget, cx)? {
            let (p, tol) = (Surface::Plane(p), cx.doc.resolution().approx().mm());
            let zone = body.resolution().zone();
            return Ok(edges_stay(f, &p, 0.5 * tol, zone, budget, cx.stop)?.then_some(p));
        }
        Ok(match Self::wall(body, face, UP_TO_CYLINDER, budget, cx)? {
            Some((s @ Surface::Cylinder(_), None)) => Some(s),
            _ => None,
        })
    }

    /// [`Self::form`], and the cylinder of a round that ends on another along an ellipse, where two
    /// rounds of a rim meet: that edge is proved to stay on it by the same gap ([`rim_edges_stay`]).
    pub(crate) fn rim_form(
        &mut self,
        body: &Brep,
        face: FaceId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Surface>, InsertError> {
        if let Some(form) = self.form(body, face, budget, cx)? {
            return Ok(Some(form));
        }
        let Some(f) = body
            .face(face)
            .filter(|f| cx.promotes() && matches!(f.surface(), Surface::Nurbs(_)))
        else {
            return Ok(None);
        };
        let tol = cx.doc.resolution().approx();
        let (Some(over), Some(acc)) = (cover(f), Accuracy::new(tol)) else {
            return Ok(None);
        };
        let Some(s @ Surface::Cylinder(_)) =
            sided(f.surface(), &over, acc, UP_TO_CYLINDER, budget, cx.stop)?
        else {
            return Ok(None);
        };
        let Some(s) = turned_to(body, face, &s) else {
            return Ok(None);
        };
        let zone = body.resolution().zone();
        Ok(rim_edges_stay(f, &s, 0.5 * tol.mm(), zone, budget, cx.stop)?.then_some(s))
    }

    /// Whether `face` has been read, as a NURBS face.
    pub(crate) fn tried(&self, face: FaceId) -> bool {
        self.read.contains_key(&face)
    }

    /// The plane of `face`, a NURBS face read and proved one.
    pub(crate) fn get(&self, face: FaceId) -> Option<&Plane> {
        self.read.get(&face).and_then(|(_, p)| p.as_ref())
    }

    /// The NURBS faces proved planes, each with its plane, and the first chain that stood
    /// on one: the faces the trim puts on their planes before its Booleans.
    pub(crate) fn proved(&self) -> (Vec<(FaceId, Surface)>, Option<usize>) {
        let mut first = None;
        let mut with = Vec::new();
        for (f, (chain, p)) in &self.read {
            if let Some(p) = p {
                with.push((*f, Surface::Plane(*p)));
                first = Some(first.map_or(*chain, |c: usize| c.min(*chain)));
            }
        }
        (with, first)
    }
}

/// The plane, cylinder or cone a wall of a round between walls can use without moving any edge.
/// Use the same whole-cover, side, seam and edge checks as [`Flats::wall`].
pub(crate) fn straight_surface(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Surface>, Halt> {
    let Some(f) = body
        .face(face)
        .filter(|f| cx.promotes() && matches!(f.surface(), Surface::Nurbs(_)))
    else {
        return Ok(None);
    };
    let tol = cx.doc.resolution().approx();
    let (Some(over), Some(acc)) = (cover(f), Accuracy::new(tol)) else {
        return Ok(None);
    };
    let Some(s) = sided(
        f.surface(),
        &over,
        acc,
        RecognizeKinds::UpToCone,
        budget,
        cx.stop,
    )?
    else {
        return Ok(None);
    };
    let s = match s {
        Surface::Plane(_) => s,
        Surface::Cylinder(_) | Surface::Cone(_) => {
            let Some(turned) = turned_to(body, face, &s) else {
                return Ok(None);
            };
            turned
        }
        _ => return Ok(None),
    };
    Ok(edges_stay(
        f,
        &s,
        0.5 * tol.mm(),
        body.resolution().zone(),
        budget,
        cx.stop,
    )?
    .then_some(s))
}

/// Whether every edge of `f` is proved to stay within `tol` of `s`, a plane, cylinder or
/// sphere, and has a record that lets it ([`record_allows`]): `f` can be put on `s` as it stands
/// ([`put_on`]), no edge met again, whatever the faces across its edges are. A line or circle
/// by [`stays_on`], a NURBS curve on a plane by [`hull_on`], a pole by its point.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped: each use is paid for, with the control
/// points of its curve, before it is read.
fn edges_stay(
    f: Face<'_>,
    s: &Surface,
    tol: f64,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    for u in f.uses() {
        stop.check().map_err(|_| Halt::Stopped)?;
        let e = u.edge();
        let poles = match e.shape() {
            EdgeShape::Curve { curve, .. } => crate::edge_reach::poles(curve),
            EdgeShape::Collapsed => 0,
        };
        budget.charge(1 + poles as u64).map_err(Halt::Exhausted)?;
        if !(e.accuracy().is_none_or(|r| record_allows(r, zone))
            && edge_on(e, s, tol, budget, stop)?)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// [`edges_stay`] on a cylinder, which an edge that is an ellipse is proved to stay on too.
///
/// # Errors
///
/// As [`edges_stay`].
fn rim_edges_stay(
    f: Face<'_>,
    s: &Surface,
    tol: f64,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    for u in f.uses() {
        stop.check().map_err(|_| Halt::Stopped)?;
        budget.charge(1).map_err(Halt::Exhausted)?;
        let e = u.edge();
        let stays = match e.shape() {
            EdgeShape::Curve {
                curve: curve @ Curve::Ellipse(_),
                interval,
            } => gap_within(curve, *interval, s, tol, budget, stop)?,
            _ => edge_on(e, s, tol, budget, stop)?,
        };
        if !(stays && e.accuracy().is_none_or(|r| record_allows(r, zone))) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the edge `e` is proved within `tol` of `s`, as [`edges_stay`] asks of each: by an
/// upper bound of its distance with the rounding in it (row PF8011).
///
/// # Errors
///
/// As [`edges_stay`].
fn edge_on(
    e: Edge<'_>,
    s: &Surface,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    Ok(match (e.shape(), s) {
        (
            EdgeShape::Curve {
                curve: Curve::Nurbs(c),
                ..
            },
            Surface::Plane(p),
        ) => hull_on(c, p, tol),
        (EdgeShape::Curve { curve, interval }, _) => {
            stays_within(curve, *interval, s, tol, budget, stop)?
        }
        // the pole, which the frame was turned to
        (EdgeShape::Collapsed, Surface::Sphere(b)) => {
            let (q, o) = (e.start().point(), b.frame().origin());
            let d = [(q.x, o.x), (q.y, o.y), (q.z, o.z)].map(|(q, o)| Ivl::from(q) - Ivl::from(o));
            let off = d.iter().fold(Ivl::from(0.0), |sum, d| sum + d.square());
            (off.sqrt() - Ivl::from(b.radius().mm())).mag() <= tol
        }
        (EdgeShape::Collapsed, _) => false,
    })
}

/// Whether an edge recorded as `r` may stay where a face of it is put on another surface within
/// the tolerance: a mark alone, which states no accuracy and keeps its debt, or a zero
/// [`put_on`] can retire ([`exact_on_its_faces`]), or a length it can state again
/// ([`left_of_a_proof`], `zone` the body's resolution). Any other record is of the surface it was
/// taken on.
fn record_allows(r: &Recorded, zone: Length) -> bool {
    r.stated().is_none() || exact_on_its_faces(r) || left_of_a_proof(r, zone).is_some()
}

/// The certificate of `r` where it is a length inside the resolution `zone` whose proof no longer
/// holds, as a turn of the body leaves (row PF8011), and says how far the edge is from its faces'
/// surfaces: `None` for any other record, and for an unproven zero.
fn left_of_a_proof(r: &Recorded, zone: Length) -> Option<Cert> {
    match r.basis {
        Basis::Unproven(c)
            if r.acc > Accuracy::ZERO
                && !r.tells(zone)
                && matches!(c.claim, Claim::CurveToIntersection | Claim::CurveOnSurfaces) =>
        {
            Some(c)
        }
        Basis::Unproven(_)
        | Basis::Certified(_)
        | Basis::Measured
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. }
        | Basis::Several(_) => None,
    }
}

/// What the edge `e`, which records the length `r` left of the proof `c` ([`left_of_a_proof`]),
/// records once a face of it is on `s`, `tol` the tolerance [`edges_stay`] proved half of: how far it is from each of its
/// faces' surfaces, no longer from where they meet, which moved with the face. The old length
/// still holds for the other faces, and for `s` too where the edge is proved within it
/// ([`edge_on`]); else it is `tol` where that is more. Unproven as it was: nothing here proves the other
/// faces' part.
///
/// # Errors
///
/// [`Halt`] where the budget runs out, the poles of a curve that is read included, or the call is stopped:
/// neither says that the length does not hold.
fn stated_again(
    e: Edge<'_>,
    (r, c): (&Recorded, Cert),
    s: &Surface,
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Recorded, Halt> {
    let old = r.acc.length();
    let holds = old >= tol.length() || {
        if let EdgeShape::Curve { curve, .. } = e.shape() {
            let poles = crate::edge_reach::poles(curve) as u64;
            budget.charge(poles).map_err(Halt::Exhausted)?;
        }
        edge_on(e, s, old.mm(), budget, stop)?
    };
    let acc = if holds { r.acc } else { tol };
    Ok(Recorded {
        acc,
        basis: Basis::Unproven(Cert {
            claim: Claim::CurveOnSurfaces,
            bound: acc.length(),
            method: c.method,
            reads: Reads::NONE,
        }),
    })
}

/// Whether `r` states that its edge lies on its faces' surfaces exactly: a zero measured, given,
/// or certified against them. Not an unproven one, whose missing proof would be lost with it, or
/// a certificate of another claim.
pub(crate) fn exact_on_its_faces(r: &Recorded) -> bool {
    r.stated() == Some(Accuracy::ZERO)
        && match r.basis {
            Basis::Measured | Basis::Stated => true,
            Basis::Certified(c) => {
                matches!(c.claim, Claim::CurveToIntersection | Claim::CurveOnSurfaces)
            }
            Basis::Unproven(_)
            | Basis::Sampled { .. }
            | Basis::Deferred { .. }
            | Basis::Decided { .. }
            | Basis::Several(_) => false,
        }
}

/// The cylinder, sphere or cone `s`, the same points, its frame turned so its seam is the seam edge
/// `face` has (used by it twice) and, on a sphere, its axis runs through the pole the face has
/// (its collapsed edge): a net's recognized frame starts anywhere round its axis, and a face
/// put on it would cross that seam away from its own edge. As it is where the face has none.
/// `None` for another kind, or a frame that cannot be made.
fn turned_to(body: &Brep, face: FaceId, s: &Surface) -> Option<Surface> {
    let (frame, radius) = match s {
        Surface::Cylinder(c) => (c.frame(), c.radius()),
        Surface::Sphere(b) => (b.frame(), b.radius()),
        Surface::Cone(c) => (c.frame(), c.radius()),
        _ => return None,
    };
    let origin = frame.origin();
    let edges: Vec<EdgeId> = body.face(face)?.uses().map(|u| u.record().edge).collect();
    let mut z: Vec3 = frame.z().into();
    if matches!(s, Surface::Sphere(_))
        && let Some(pole) = edges
            .iter()
            .filter_map(|e| body.edge(*e))
            .find(|e| matches!(e.shape(), EdgeShape::Collapsed))
    {
        // the axis' own sense is kept where it can be, so the stored pcurves turn least
        let to = (pole.start().point() - origin).normalized()?.as_vec();
        z = if to.dot(z) < 0.0 { to * -1.0 } else { to };
    }
    let seam = edges.iter().enumerate().find_map(|(i, e)| {
        if !edges.iter().skip(i + 1).any(|o| o == e) {
            return None;
        }
        match body.edge(*e)?.shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            EdgeShape::Collapsed => None,
        }
    });
    let x: Vec3 = match seam {
        Some(q) => {
            let d = q - origin;
            d - z * d.dot(z)
        }
        None => frame.x().into(),
    };
    // a pole's axis away from the recognized one leaves its x along it at worst
    if x.length() <= 1e-3 * radius.mm().min(1.0) {
        return None;
    }
    let turned = Frame::new(origin, z, x)?;
    match s {
        Surface::Cylinder(c) => scx_surface::Cylinder::new(turned, radius, c.sense())
            .ok()
            .map(Surface::Cylinder),
        Surface::Sphere(b) => scx_surface::Sphere::new(turned, radius, b.sense())
            .ok()
            .map(Surface::Sphere),
        Surface::Cone(c) => scx_surface::Cone::new(turned, radius, c.half_angle(), c.sense())
            .ok()
            .map(Surface::Cone),
        _ => None,
    }
}

/// The edges of `plan`'s one closed convex chain, where its rails leave their face or are off
/// it from the start (row `PF7241`): a ball pocket's rim chamfered past the plate's
/// side. Empty for any other plan.
fn leaving_rim(body: &Brep, plan: &Plan) -> BTreeSet<EdgeId> {
    let [one] = plan.chains() else {
        return BTreeSet::new();
    };
    let leaves = !plan.overflows().is_empty()
        && plan.overflows().iter().all(|o| {
            matches!(
                o,
                crate::Overflow::Leaves { .. } | crate::Overflow::Off { .. }
            )
        });
    if !(leaves && one.chain().is_closed() && one.bend() == crate::Bend::Convex) {
        return BTreeSet::new();
    }
    let links = one.chain().links().iter().flat_map(|l| l.pieces().iter());
    links.filter(|e| body.edge(*e).is_some()).collect()
}

/// The nets of the ends of the picked edges on the walls of openings ([`ends_on_openings`]),
/// each with the plane or cylinder it is.
#[derive(Default)]
struct OnOpening(BTreeMap<FaceId, Surface>);

/// The nets to put on the planes and cylinders they are before the blend of `asks`, where a run
/// of the picked edges ends on the wall of an opening cut through the part and that wall is a
/// net (row `PF7107`), with the first such end; `None` where there is none. Such an end has one
/// face across it, a NURBS surface proved a cylinder the part lies outside there, and the
/// edge's two faces are each a plane or a cylinder, as they are or proved ([`Flats::plane`],
/// [`Flats::wall`]), with every edge of each proved to stay on it ([`edges_stay`]), so the
/// change ([`put_on`]) meets no edge again and asks nothing of the faces across them. Where one
/// of these is not so proved the end is left on its nets. It is what
/// [`crate::past_opening::round_over_opening`]'s plan asks of the exact faces, read here
/// before anything is planned. The blend's size is not read: whether its rail passes over the
/// wall is a matter of the size, and the nets' own ends say so for some sizes only, so a small
/// blend that would end on the net is made on the closed forms as a large one is.
///
/// With them go the faces beside the wall, which bound what the opening took, each only where
/// it is proved the same way: one that is not stays the net it is, and a blend that needs it
/// (one past the opening) keeps its refusal.
///
/// perf: topology only, but at such an end on a net: then a recognition of each of those
/// faces (under 0.05 % of a round of 2 on a box of nets). The answer costs what the analytic
/// part's does: 0.84G instructions for a round of 5 where the nets took 0.74G, 0.07G for a
/// chamfer of 5 where they took 1.09G (release).
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
pub(crate) fn ends_on_openings(
    body: &Brep,
    asks: &[crate::BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(VertexId, OnPlanes)>, InsertError> {
    if !cx.promotes() {
        return Ok(None);
    }
    // the picked edges' vertices, each with how many of their ends it is and the last's edge
    let mut at: BTreeMap<VertexId, (usize, EdgeId)> = BTreeMap::new();
    for &e in asks.iter().flat_map(|a| &a.edges) {
        for v in body.edge(e).into_iter().flat_map(Edge::ends) {
            let seen = at.entry(v).or_insert((0, e));
            *seen = (seen.0 + 1, e);
        }
    }
    let mut flats = Flats::default();
    let mut found = OnOpening::default();
    let mut first = None;
    for (v, (n, edge)) in at {
        if n != 1 {
            continue;
        }
        let own = faces_beside(body, &BTreeSet::from([edge]));
        let across: Vec<FaceId> = faces_at_ends(body, &BTreeSet::from([edge]), budget, cx.stop)?
            .into_iter()
            .filter(|f| !own.contains(f) && touches(body, *f, v))
            .collect();
        let (&[wall], 2) = (across.as_slice(), own.len()) else {
            continue;
        };
        let Some((s, None)) = Flats::wall(body, wall, UP_TO_CYLINDER, budget, cx)? else {
            continue;
        };
        if !part_outside(body, wall, &s, v) {
            continue;
        }
        let mut on = OnOpening::default();
        on.0.insert(wall, s);
        let mut all = true;
        for face in own {
            all &= on.put(body, face, &mut flats, budget, cx)?;
        }
        if !all {
            continue;
        }
        let rims = body
            .face(wall)
            .into_iter()
            .flat_map(|f| f.uses().map(|u| u.record().edge).collect::<Vec<_>>())
            .collect();
        for face in faces_beside(body, &rims) {
            // one of another kind, or whose edges are not all proved to stay on its plane or
            // cylinder, is left as it is: the blend may not need it
            on.put(body, face, &mut flats, budget, cx)?;
        }
        first.get_or_insert(v);
        found.0.extend(on.0);
    }
    Ok(first.map(|v| (v, found.0.into_iter().collect())))
}

/// Whether `face` has the vertex `v`.
fn touches(body: &Brep, face: FaceId, v: VertexId) -> bool {
    body.vertex(v)
        .is_some_and(|v| v.edges().any(|e| e.fins().any(|f| f.face == face)))
}

impl OnOpening {
    /// Whether `face` is a plane or a cylinder, as it is or proved with every edge staying on
    /// it ([`edges_stay`]), a net among the faces to put on it.
    fn put(
        &mut self,
        body: &Brep,
        face: FaceId,
        flats: &mut Flats,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        match body.face(face).map(Face::surface) {
            Some(Surface::Plane(_) | Surface::Cylinder(_)) => return Ok(true),
            Some(Surface::Nurbs(_)) => {}
            _ => return Ok(false),
        }
        if self.0.contains_key(&face) {
            return Ok(true);
        }
        budget.charge(1)?;
        if let Some(p) = flats.plane(body, face, 0, budget, cx)? {
            let tol = cx.doc.resolution().approx().mm();
            let p = Surface::Plane(p);
            let zone = body.resolution().zone();
            let stays = match body.face(face) {
                Some(f) => edges_stay(f, &p, 0.5 * tol, zone, budget, cx.stop)?,
                None => false,
            };
            if stays {
                self.0.insert(face, p);
            }
            return Ok(stays);
        }
        match Flats::wall(body, face, UP_TO_CYLINDER, budget, cx)? {
            Some((s @ Surface::Cylinder(_), None)) => {
                self.0.insert(face, s);
                Ok(true)
            }
            _ => Ok(false),
        }
    }
}

/// Whether the part lies outside the cylinder `s`, which `face` is proved to be, at the vertex
/// `v`: `face`'s outward normal there leans toward the axis. `false` for another surface.
fn part_outside(body: &Brep, face: FaceId, s: &Surface, v: VertexId) -> bool {
    let (Surface::Cylinder(c), Some(v)) = (s, body.vertex(v)) else {
        return false;
    };
    let d = v.point() - c.frame().origin();
    let z: Vec3 = c.frame().z().into();
    let radial = d - z * d.dot(z);
    // `s` has the net's own side ([`sided`]), so the face's sense is the same for both
    let normal = radial * c.sense().sign();
    crate::chain::outward(body, face, normal).is_some_and(|n| n.dot(radial) < 0.0)
}

/// The faces of `edges`.
fn faces_beside(body: &Brep, edges: &BTreeSet<EdgeId>) -> BTreeSet<FaceId> {
    edges
        .iter()
        .filter_map(|e| body.edge(*e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect()
}

/// How many steps of [`faces_at_ends`] are one unit.
const ENDS_A_UNIT: u64 = 64;

/// The faces at the ends of `edges`: each vertex is walked once, however many of the edges meet there. A
/// unit for each [`ENDS_A_UNIT`] edges and fins, and the stop asked with it, before the next is read.
///
/// # Errors
///
/// [`Halt`].
fn faces_at_ends(
    body: &Brep,
    edges: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, Halt> {
    let mut walked = 0;
    let mut step = |n: u64| {
        walked += n;
        #[cfg(test)]
        crate::trace::sets_the_stop(stop, budget.used());
        crate::on_edge::walk(walked / ENDS_A_UNIT, budget, stop)?;
        walked %= ENDS_A_UNIT;
        Ok::<(), Halt>(())
    };
    let mut ends = BTreeSet::new();
    for &e in edges {
        step(1)?;
        ends.extend(body.edge(e).into_iter().flat_map(Edge::ends));
    }
    let mut faces = BTreeSet::new();
    for v in ends.into_iter().filter_map(|v| body.vertex(v)) {
        for e in v.edges() {
            step(1 + e.fins().len() as u64)?;
            #[cfg(test)]
            tests::reads_fins(stop, e.fins().len() as u64);
            faces.extend(e.fins().map(|f| f.face));
        }
    }
    Ok(faces)
}

/// Whether a corner so routed is one the flattened body may build: sent to the setback as
/// `NotPlanar` (row `BL60`), or a turn no builder takes on its nets (row `PT8`: chamfers on
/// NURBS planes whose side rails reach the sharp edge apart, which the plane side-face turn
/// takes once the faces are on their planes), or a cliff join no shape takes (row `PT17`: a
/// cliff written as a NURBS plane, which the pin's `plane_of` reads as its plane), or a round's
/// crowded end (row `PF6385`: its free cap is read on planes only).
pub(crate) fn flattens(route: &CornerRoute) -> bool {
    matches!(
        route,
        CornerRoute::ViaSetback {
            why: SetbackWhy::NotPlanar,
            ..
        } | CornerRoute::ViaSetback {
            event: crate::CornerEvent::End(crate::EndKind::OnEndFace),
            why: SetbackWhy::Crowded | SetbackWhy::NoEndSurface,
            ..
        } | CornerRoute::Unsupported {
            event: crate::CornerEvent::Turn(_) | crate::CornerEvent::Join(crate::JoinKind::Cliff),
            ..
        }
    )
}

/// Whether a corner so routed is a cliff join no shape takes ([`flattens`]).
fn cliff_refused(route: &CornerRoute) -> bool {
    matches!(
        route,
        CornerRoute::Unsupported {
            event: crate::CornerEvent::Join(crate::JoinKind::Cliff),
            ..
        }
    )
}

/// Whether `corner` is a convex N x N corner put on its planes where its faces are proved ones
/// (row `PF6552`). Two ridges crossing ([`crate::mixed::convex_nxn::crossing_class`]) are not:
/// they are set back on the nets themselves, promotion on or off (row `PF6266`).
fn convex_on_planes(body: &Brep, plan: &Plan, corner: &Corner, route: &CornerRoute) -> bool {
    *route == CornerRoute::ConvexNxN
        && !crate::mixed::convex_nxn::crossing_class(body, plan, corner)
}

/// Where one round ends at a corner between two end faces ([`Corner::same_side`], [`end_between`]).
struct Between {
    /// The round's edge.
    edge: EdgeId,
    /// Each support with the end face that goes on from it.
    pairs: [[FaceId; 2]; 2],
    /// Whether the edge the two end faces share leaves the corner towards the round.
    heads_in: bool,
    /// The cosine of the angle between the supports' ways in, square to the edge.
    spread: f64,
    /// How far back along the edge each end face's plane reaches the other support, for each
    /// length in from the edge: less than 0 for one that leans in.
    back: [f64; 2],
    /// The edge's length.
    long: f64,
}

impl Between {
    /// Whether the planes end the round of `ask` there: past the corner, where the edge the two
    /// share leaves towards the round, or before it, where one of the two leans in and the plane
    /// of the other, which stands out, leaves the farther support within the round's edge.
    fn on_planes(&self, ask: &crate::BlendAsk) -> bool {
        let [p, q] = self.back;
        self.heads_in || (p < 0.0 || q < 0.0) && foot(ask, self.spread) * p.max(q) < self.long
    }
}

/// How one round ends at `corner` between two end faces, read at the corner alone; `None` where it
/// does not end so.
///
/// Towards the round is towards the middle between the two supports, square to the round's edge:
/// each support's own way in is read from its side edge there. An end face's plane holds the shared
/// edge and its own support's side edge.
fn end_between(body: &Brep, corner: &Corner) -> Option<Between> {
    let [edge] = corner.blended() else {
        return None;
    };
    let edge = body.edge(*edge)?;
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let supports = <[FaceId; 2]>::try_from(faces).ok()?;
    corner.same_side(supports[0])?;
    let (shared, [f, g]) = crate::corner::two_end_faces(body, corner.others(), supports)?;
    let leaving = |x: EdgeId| crate::runout::leaving(body, x, corner.vertex());
    let (along, line) = (leaving(edge.id())?, leaving(shared)?);
    let mut sides = Vec::with_capacity(2);
    for &side in corner.others().iter().filter(|&&x| x != shared) {
        let t = leaving(side)?;
        sides.push((t, Vec3::from((t - along * t.dot(along)).normalized()?)));
    }
    let [(a, s), (b, t)] = <[(Vec3, Vec3); 2]>::try_from(sides).ok()?;
    let back = |own: Vec3, other: Vec3| {
        let normal = line.cross(own);
        -other.dot(normal) / along.dot(normal)
    };
    Some(Between {
        edge: edge.id(),
        pairs: [[supports[0], f], [supports[1], g]],
        heads_in: line.dot(s + t) > scx_local::TANGENT_ANGLE,
        spread: s.dot(t),
        back: [back(a, t), back(b, s)],
        long: (edge.end().point() - edge.start().point()).length(),
    })
}

/// What the ends between two end faces ask of a whole plan ([`between_flat_ends`]), read in one
/// pass when the first of them asks.
struct Picked {
    /// By edge, the ask of the first chain that runs over it ([`crate::corner::ask_of`]).
    asks: BTreeMap<EdgeId, usize>,
    /// By edge, the corners where it alone is blended, in the plan's order.
    ends: BTreeMap<EdgeId, Vec<usize>>,
}

impl Picked {
    /// `chains`: each chain's ask and the edges it runs over; `corners`: each corner's blended
    /// edges.
    ///
    /// perf: a unit and a look at the stop for every chain, every edge of one and every corner,
    /// those that give nothing too
    fn read<'a, E: IntoIterator<Item = EdgeId>>(
        chains: impl IntoIterator<Item = (usize, E)>,
        corners: impl IntoIterator<Item = &'a [EdgeId]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut step = || -> Result<(), InsertError> {
            stop.check().map_err(|_| Halt::Stopped)?;
            Ok(budget.charge(1)?)
        };
        let (mut asks, mut ends) = (BTreeMap::new(), BTreeMap::<_, Vec<usize>>::new());
        for (ask, edges) in chains {
            step()?;
            for e in edges {
                step()?;
                asks.entry(e).or_insert(ask);
            }
        }
        for (i, blended) in corners.into_iter().enumerate() {
            step()?;
            if let [e] = blended {
                ends.entry(*e).or_default().push(i);
            }
        }
        Ok(Self { asks, ends })
    }

    fn of(plan: &Plan, budget: &mut Budget, stop: &Stop) -> Result<Self, InsertError> {
        let chains = plan.chains().iter().map(|c| {
            let edges = c.chain().links().iter().flat_map(|l| l.pieces().iter());
            (c.ask(), edges)
        });
        Self::read(
            chains,
            plan.corners().iter().map(Corner::blended),
            budget,
            stop,
        )
    }
}

/// How far from its edge the blend of `ask` lands on two planes whose ways in make the angle of
/// cosine `between`: at most, for sizes other than a ball's and an equal chamfer's.
fn foot(ask: &crate::BlendAsk, between: f64) -> f64 {
    match (&ask.size, ask.section) {
        (crate::Size::Radius(r), scx_surface::blend::Section::Circle) => {
            r.mm() * ((1.0 + between) / (1.0 - between)).sqrt()
        }
        (crate::Size::Chamfer(crate::Chamfer::Equal(d)), _) => d.mm(),
        _ => crate::past_voids::reach(ask, -between),
    }
}

/// Whether the round that ends at `corner` between two end faces ([`end_between`]) is the planes'
/// to build or refuse: its net would be run on to be cut past its rails' ends, and the end faces
/// are flat and bend away from their supports. The supports are put on their planes whole, so the
/// same is asked of the round's other end where that lies between two end faces too.
///
/// Beside a curved end face, one that goes straight on from its support, and where both end faces
/// stand out from the supports, the round keeps its net: the planes' ends there refuse, or take
/// more or less than the part has to lose (a chamfer of 1.5 before walls of radius 150 that steepen
/// from 1 degree took 9.7 mm3 for 29.1, its net the 29.1). So does the round that an end face
/// standing out beside one that leans in would cut back past its whole edge.
///
/// perf: each support and end face read once as a plane, at such an end alone; the plan read once
/// for all of them, into `picked`, when the first asks
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
fn between_flat_ends(
    body: &Brep,
    plan: &Plan,
    asks: &[crate::BlendAsk],
    corner: &Corner,
    picked: &mut Option<Picked>,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(here) = end_between(body, corner) else {
        return Ok(false);
    };
    let picked = match picked {
        Some(p) => p,
        None => picked.insert(Picked::of(plan, budget, cx.stop)?),
    };
    let Some(ask) = picked.asks.get(&here.edge).and_then(|&i| asks.get(i)) else {
        return Ok(false);
    };
    let ends = picked.ends.get(&here.edge).into_iter().flatten();
    for at in ends.filter_map(|&i| plan.corners().get(i)) {
        budget.charge(1)?;
        let Some(end) = end_between(body, at) else {
            continue;
        };
        if !end.on_planes(ask) {
            return Ok(false);
        }
        for [support, end] in end.pairs {
            budget.charge(2)?;
            let (Some(p), Some(q)) = (
                flats.plane(body, support, 0, budget, cx)?,
                flats.plane(body, end, 0, budget, cx)?,
            ) else {
                return Ok(false);
            };
            let [p, q] = [p, q].map(|x| Vec3::from(x.frame().z()));
            if p.cross(q).length() <= scx_local::TANGENT_ANGLE {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// NURBS faces to put on their planes, cylinders and spheres, and the corner they are asked for by.
pub(crate) struct CornerFlats {
    /// The first corner whose faces are among them, in the plan's order.
    pub vertex: VertexId,
    /// Whether a turn of two net rounds that builds on its nets
    /// ([`crate::corner::turns_on_nets`]), or a convex N x N corner ([`convex_on_planes`], row
    /// `PF6552`), or an apex of four or more ([`crate::corner::apex_on_nets`], row `PF7984`), or
    /// an end between two flat end faces ([`between_flat_ends`]), is among the corners whose faces these are: the planes replace that route, and
    /// it is not tried after them.
    pub replaces: bool,
    /// Each face with its surface.
    pub with: OnPlanes,
    /// The faces of `with` whose net was taken for its sphere repaired.
    pub repairs: Vec<(FaceId, Repair)>,
}

impl CornerFlats {
    /// Notes each repair the edit made ([`scx_brep::op::WarningKind::PolesMadePoints`]).
    pub(crate) fn note_repairs(&self, cx: &mut Cx<'_>) {
        for (face, r) in &self.repairs {
            cx.scratch.note_warning(r.warning(*face));
        }
    }
}

/// The NURBS faces, each with its plane, at the corners of `plan` that `routes` send to the
/// setback as `NotPlanar` or refuse as a turn ([`flattens`]), or turn on two nets
/// ([`crate::corner::turns_on_nets`]), or that are convex N x N ([`convex_on_planes`]), or whose
/// crowded end the free cap would close on its nets ([`crate::free_cap::crowded_nets`], row
/// `PF6955`), or where a round ends between two flat end faces
/// ([`between_flat_ends`]), where every round at the corner is a line edge between planes once its NURBS curve is read as a line ([`line_of`]) and its NURBS faces as planes
/// ([`Flats::plane`]). A corner with a face or edge that is not so proved adds nothing, so
/// its refusal stands; a corner with no NURBS face adds nothing (it is refused for another
/// reason). With them come the NURBS planes at those rounds' ends ([`Flats::at_ends`]). At a
/// cliff join refused (row `PT17`) the NURBS planes at its vertex are put on their planes,
/// whatever its edges ([`Flats::at_vertex`]): the pin reads a planar B-spline face there as
/// its plane (`plane_of`, WR-635), and the cliff shapes take planes.
///
/// With the planes go the walls at those rounds' ends that are cylinders ([`Flats::wall`],
/// row `PF7233`): a round between two planes beside one whose wall is still a net is a turn no
/// builder takes. A turn of two nets on one such wall, its side rails apart, asks for the
/// cylinder itself: the closed forms stop the shallower round's rail on the deeper round,
/// where the nets' mitre left the floor's corner 0.081 past the slot's wall.
///
/// Sorted by face, each once. `None` where no corner adds a face. What the answer says of the
/// corners is read from those that added one, whatever the plan's order: a corner left on its
/// nets decides nothing.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
pub(crate) fn corner_flats<R>(
    body: &Brep,
    plan: &Plan,
    asks: &[crate::BlendAsk],
    routes: &[(R, CornerRoute)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<CornerFlats>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let mut from: Vec<(VertexId, bool)> = Vec::new();
    let mut flats = Flats::default();
    let mut picked = None;
    let mut with: BTreeMap<FaceId, Plane> = BTreeMap::new();
    let mut edges = BTreeSet::new();
    let mut walls: BTreeMap<FaceId, Wall> = BTreeMap::new();
    for (corner, (_, route)) in plan.corners().iter().zip(routes) {
        // a corner with a route of its own on its nets, which the planes replace
        let replaces = convex_on_planes(body, plan, corner, route)
            || crate::corner::turns_on_nets(body, plan, asks, corner, route)
            || crate::corner::apex_on_nets(body, plan, asks, corner, route);
        // a crowded end is its caller's to leave to the planes (row `PF6955`)
        let left = flattens(route) || crate::free_cap::crowded_nets(body, corner);
        let replaces = replaces
            || (!left
                && between_flat_ends(
                    body,
                    plan,
                    asks,
                    corner,
                    &mut picked,
                    &mut flats,
                    budget,
                    cx,
                )?);
        if !replaces && !left {
            // row PF7233: a turn of two nets on one curved wall that is a cylinder
            if let Some(shared) = crate::turn::nets_on_a_wall(body, plan, corner)
                && let Some(s) = Flats::wall(body, shared, UP_TO_CYLINDER, budget, cx)?
            {
                walls.insert(shared, s);
                edges.extend(corner.blended());
                from.push((corner.vertex(), true));
            }
            continue;
        }
        if cliff_refused(route) {
            let mut own = BTreeMap::new();
            flats.at_vertex(body, corner.vertex(), &mut own, budget, cx)?;
            if !own.is_empty() {
                from.push((corner.vertex(), replaces));
                with.extend(own);
            }
            continue;
        }
        let mut found: Vec<(FaceId, Plane)> = Vec::new();
        let mut all = true;
        'edges: for &e in corner.blended() {
            let Some(edge) = body.edge(e) else {
                all = false;
                break;
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                all = false;
                break;
            };
            let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            if faces.len() != 2 || line_of(curve, *interval, tol).is_none() {
                all = false;
                break;
            }
            for face in faces {
                budget.charge(1)?;
                let Some(p) = flats.plane(body, face, 0, budget, cx)? else {
                    all = false;
                    break 'edges;
                };
                if flats.tried(face) {
                    found.push((face, p));
                }
            }
        }
        if all {
            if !found.is_empty() {
                from.push((corner.vertex(), replaces));
            }
            with.extend(found);
            edges.extend(corner.blended());
        }
    }
    // row PF7241: a rim on a ball that is a net. Its blend past the face is no closed form's
    // while the ball is a net, and the traced sheet has no certified net over the ball; on
    // the sphere it is the analytic rim. Row PF8422: nor is it while the plate's planes are nets
    // beside a wall that is a quadric or torus already, and the sheet of a cylinder that is a net
    // is not taken past the plate's side: where every face of the rim is one of these or a
    // plane, the blend is the analytic rim's
    let rim = leaving_rim(body, plan);
    let mut on_rim: BTreeMap<FaceId, Wall> = BTreeMap::new();
    let (mut curved, mut exact) = (false, true);
    for face in faces_beside(body, &rim) {
        budget.charge(1)?;
        match body.face(face).map(Face::surface) {
            Some(Surface::Nurbs(_)) => {
                if let Some(s) = Flats::wall(body, face, RecognizeKinds::UpToCone, budget, cx)? {
                    curved = true;
                    on_rim.insert(face, s);
                } else if flats.plane(body, face, 0, budget, cx)?.is_none() {
                    exact = false;
                }
            }
            Some(Surface::Plane(_)) => {}
            Some(
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_),
            ) => curved = true,
            _ => exact = false,
        }
    }
    on_rim.retain(|_, (s, _)| exact || matches!(s, Surface::Sphere(_)));
    let ringed = (exact && curved) || !on_rim.is_empty();
    walls.extend(on_rim);
    if ringed {
        edges.extend(rim.iter().copied());
    }
    if ringed || !with.is_empty() || !walls.is_empty() {
        flats.at_ends(body, &edges, &mut with, budget, cx)?;
        for face in faces_at_ends(body, &edges, budget, cx.stop)? {
            if !with.contains_key(&face)
                && !walls.contains_key(&face)
                && let Some(s) = Flats::wall(body, face, UP_TO_CYLINDER, budget, cx)?
            {
                walls.insert(face, s);
            }
        }
    }
    // a rim's blend runs over the plate's sides and to their far edges, each read by the crease
    // trim: the planes beside the rim's faces and beside the faces its rails leave onto
    if ringed || (!rim.is_empty() && !walls.is_empty()) {
        let mut beside = faces_beside(body, &rim);
        beside.extend(plan.overflows().iter().filter_map(|o| match o {
            crate::Overflow::Leaves { leave, .. } => Some(leave.onto()),
            _ => None,
        }));
        let edges: BTreeSet<EdgeId> = beside
            .iter()
            .filter_map(|f| body.face(*f))
            .flat_map(|f| f.uses().map(|u| u.record().edge).collect::<Vec<_>>())
            .collect();
        flats.planes_of(body, faces_beside(body, &edges), &mut with, budget, cx)?;
    }
    // an analytic part has nothing to put, and is blended as it is
    if ringed
        && !(with.is_empty() && walls.is_empty())
        && let Some(e) = rim.first().and_then(|e| body.edge(*e))
    {
        from.push((e.start().id(), true));
    }
    let mut on = surfaces(with);
    let mut repairs = Vec::new();
    for (face, (s, repair)) in walls {
        repairs.extend(repair.map(|r| (face, r)));
        on.push((face, s));
    }
    on.sort_by_key(|(f, _)| *f);
    Ok(from.first().map(|&(vertex, _)| CornerFlats {
        vertex,
        replaces: from.iter().any(|&(_, replaces)| replaces),
        with: on,
        repairs,
    }))
}

/// The NURBS faces, each with its plane, to put on their planes where the round of `edge`
/// has no end on `face` ([`crate::GeomError::RunOut`], [`crate::GeomError::RibTrace`], row
/// `PF835`): the edge's own and those at its ends ([`Flats::at_ends`]), the end face among
/// them; and the edge's end on `face`.
/// `None` where `face` is no NURBS plane, or the edge is not a line between planes: the
/// refusal stands.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
pub(crate) fn run_out_flats(
    body: &Brep,
    edge: EdgeId,
    face: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<CornerFlats>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let net = body
        .face(face)
        .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)));
    let Some(e) = body.edge(edge).filter(|_| net) else {
        return Ok(None);
    };
    let straight = matches!(e.shape(), EdgeShape::Curve { curve, interval }
        if line_of(curve, *interval, tol).is_some());
    let end = [e.start(), e.end()]
        .into_iter()
        .find(|v| v.edges().any(|x| x.fins().any(|f| f.face == face)));
    let Some(end) = end.filter(|_| straight) else {
        return Ok(None);
    };
    let mut flats = Flats::default();
    for f in std::iter::once(face).chain(e.fins().map(|f| f.face)) {
        budget.charge(1)?;
        if flats.plane(body, f, 0, budget, cx)?.is_none() {
            return Ok(None);
        }
    }
    let mut with = BTreeMap::new();
    flats.at_ends(body, &[edge].into(), &mut with, budget, cx)?;
    Ok(Some(CornerFlats {
        vertex: end.id(),
        replaces: false,
        with: surfaces(with),
        repairs: Vec::new(),
    }))
}

/// The NURBS planes about `edges` for their run-out (row `PF1926`, the pin's
/// `straight_wedge` and `run_out::fits`, which read a face as a plane where it is planar
/// within the tolerance, `carried_face::plane_normal`): each face of the edges and each face
/// at their ends ([`Flats::at_ends`]), where one is proved. Empty where none is a NURBS
/// plane.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
pub(crate) fn run_on_flats(
    body: &Brep,
    edges: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<OnPlanes, InsertError> {
    let mut with = BTreeMap::new();
    Flats::default().at_ends(body, edges, &mut with, budget, cx)?;
    Ok(surfaces(with))
}

/// The NURBS planes a blend of `edges` meets where it runs into a wall (row `PF6951`): each
/// face of the edges, and each face across an edge of those, the walls standing on them, where
/// one is proved.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
pub(crate) fn wall_flats(
    body: &Brep,
    edges: impl IntoIterator<Item = EdgeId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<OnPlanes, InsertError> {
    let faces: BTreeSet<FaceId> = edges
        .into_iter()
        .filter_map(|e| body.edge(e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter_map(|f| body.face(f))
        .flat_map(|f| f.uses().map(scx_brep::Use::edge).collect::<Vec<_>>())
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect();
    let mut with = BTreeMap::new();
    Flats::default().planes_of(body, faces, &mut with, budget, cx)?;
    Ok(surfaces(with))
}

fn surfaces(with: BTreeMap<FaceId, Plane>) -> OnPlanes {
    with.into_iter()
        .map(|(f, p)| (f, Surface::Plane(p)))
        .collect()
}

/// `body` with each face of `with` (from [`corner_flats`]) put on its plane, and the edit's
/// changes.
///
/// # Errors
///
/// The [`scx_local::LocalError`] of a replacement that does not finish; an unsupported one
/// ([`ReplaceUnsupported::EdgeMoves`]) where a vertex of such a face
/// would move past `tol` (two near-parallel planes), or an edge of it past twice that (the
/// resolution: [`edge_stays`]).
pub(crate) fn flatten(
    body: &Brep,
    with: &[(FaceId, Surface)],
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Changes), LocalError> {
    // row PF7233: the walls first, on the body as it is: no edge or vertex moves
    let (walls, planes): (Vec<_>, Vec<_>) = with
        .iter()
        .cloned()
        .partition(|(_, s)| !matches!(s, Surface::Plane(_)));
    let put = if walls.is_empty() {
        None
    } else {
        Some(put_on(body, &walls, cx)?)
    };
    let (on, first) = match put {
        Some(put) if planes.is_empty() => return Ok(put),
        Some((b, first)) => (Some(b), Some(first)),
        None => (None, None),
    };
    let with = planes.as_slice();
    let on = on.as_ref().unwrap_or(body);
    let mut own = cx.budget();
    let given = noted(&mut own, cx, |own, cx| {
        kept_lines(on, with, tol, own, cx.stop)
    });
    let done = replaced(on, with, given, &mut own, cx)?;
    let changes = match first {
        Some(first) => first.then(done.changes, &done.body, |o| o),
        None => done.changes,
    };
    held_still(body, with, done.body, changes, tol)
}

/// [`flatten`] where a face of `with` may be beside a procedural one (an oval boss's leaning wall):
/// no replacement meets such a wall again, so the faces beside one are put on their surfaces with
/// every edge as it is ([`put_on`]), and the others flattened after them. The two edits are composed on
/// what the first steps left of the context's budget, and the work is noted in the scratch.
///
/// # Errors
///
/// Those of [`flatten`]; a budget spent or a stop in the composition.
pub(crate) fn flatten_beside_procedural(
    body: &Brep,
    with: &[(FaceId, Surface)],
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Changes), LocalError> {
    let procedural = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Procedural(_)))
    };
    let (beside, others): (Vec<_>, Vec<_>) = with.iter().cloned().partition(|(f, _)| {
        body.face(*f).is_some_and(|f| {
            f.uses()
                .any(|u| u.edge().fins().any(|x| procedural(x.face)))
        })
    });
    put_and_flattened(body, [&beside, &others], tol, cx)
}

/// [`flatten`] where a vertex may lie off the plane of a face at it by more than `tol`, as it may within the
/// body's resolution: at the narrow strip a Boolean leaves where a cylinder touches a wall. Met again the
/// planes would move it by more than [`flatten`] allows. So the edges of every face of `with` at such a vertex
/// stay as they are ([`put_on`]), and the others are flattened after them.
///
/// perf: #4685: a unit for each use of the faces of `with`, and one more where there is such a vertex
///
/// # Errors
///
/// Those of [`flatten`]; a budget spent or a stop.
pub(crate) fn flatten_holding(
    body: &Brep,
    with: &[(FaceId, Surface)],
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Changes), LocalError> {
    let mut own = cx.budget();
    let (held, others) = noted(&mut own, cx, |own, cx| {
        let mut pay = || {
            cx.stop.check().map_err(|_| LocalError::Stopped)?;
            own.charge(1)
                .map_err(|e| LocalError::from(CurveError::Exhausted(e)))
        };
        let mut off: BTreeSet<VertexId> = BTreeSet::new();
        for (face, s) in with {
            let Surface::Plane(plane) = s else { continue };
            let (o, n) = (plane.frame().origin(), Vec3::from(plane.frame().z()));
            for u in body.face(*face).into_iter().flat_map(Face::uses) {
                pay()?;
                let e = u.edge();
                let far = [e.start(), e.end()]
                    .into_iter()
                    .filter(|v| (v.point() - o).dot(n).abs() > tol);
                off.extend(far.map(scx_brep::Vertex::id));
            }
        }
        let (mut held, mut others) = (Vec::new(), Vec::new());
        for (face, s) in with {
            let mut at = false;
            if !off.is_empty() {
                for u in body.face(*face).into_iter().flat_map(Face::uses) {
                    pay()?;
                    at |= u.edge().ends().iter().any(|v| off.contains(v));
                }
            }
            let to = if at { &mut held } else { &mut others };
            to.push((*face, s.clone()));
        }
        Ok::<_, LocalError>((held, others))
    })?;
    put_and_flattened(body, [&held, &others], tol, cx)
}

/// `body` with the faces `beside` on their surfaces, every edge as it is ([`put_on`]), and then `others`
/// flattened. The two edits are composed on what the first steps left of the context's budget, and the work is
/// noted in the scratch.
///
/// # Errors
///
/// Those of [`flatten`]; a budget spent or a stop in the composition.
fn put_and_flattened(
    body: &Brep,
    [beside, others]: [&[(FaceId, Surface)]; 2],
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Changes), LocalError> {
    if beside.is_empty() {
        return flatten(body, others, tol, cx);
    }
    let since = cx.scratch.charged();
    let (on, first) = put_on(body, beside, cx)?;
    let (on, first) = held_still(body, beside, on, first, tol)?;
    if others.is_empty() {
        return Ok((on, first));
    }
    let (done, then) = flatten(&on, others, tol, cx)?;
    let mut budget = cx.budget();
    budget.record(cx.scratch.charged().saturating_sub(since));
    let spent = budget.uncounted();
    let mut meter = scx_local::Meter::new(&mut budget, cx.stop);
    let changes = first.then_by(then, &done, |o| o, |n| meter.spend(n));
    cx.scratch
        .note_charged(budget.uncounted().saturating_sub(spent));
    Ok((done, changes?))
}

/// [`flatten`] of faces put on planes alone, their edges kept as `given` ([`kept_lines`]).
///
/// # Errors
///
/// Those of [`flatten`].
pub(crate) fn flatten_given(
    body: &Brep,
    with: &[(FaceId, Surface)],
    given: BTreeMap<EdgeId, Curve>,
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Changes), LocalError> {
    let done = replaced(body, with, given, &mut cx.budget(), cx)?;
    held_still(body, with, done.body, done.changes, tol)
}

/// [`scx_local::replace_faces_given`] on what `budget` has left, its work charged there and noted in the
/// scratch once.
///
/// # Errors
///
/// The replacement's, or a spent budget.
pub(crate) fn replaced(
    body: &Brep,
    with: &[(FaceId, Surface)],
    given: BTreeMap<EdgeId, Curve>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_local::Replaced>, LocalError> {
    on_balance(
        budget,
        cx,
        |cx| scx_local::replace_faces_given(body, with, given, cx),
        |r| r.as_ref().map_or(0, |d| d.report.work),
    )
    .map_err(|Exhausted { limit }| {
        LocalError::Boolean(scx_boolean::BooleanError::Exhausted { limit })
    })?
}

/// `at`, `body` with the faces `with` on their planes, where no edge or face moved past `tol`.
fn held_still(
    body: &Brep,
    with: &[(FaceId, Surface)],
    at: Brep,
    changes: Changes,
    tol: f64,
) -> Result<(Brep, Changes), LocalError> {
    for (face, _) in with {
        let moved = crate::crease::moved(body, &at, *face, tol);
        let mut edges = body
            .face(*face)
            .into_iter()
            .flat_map(|f| f.uses().map(|u| u.record().edge).collect::<Vec<_>>());
        if let Some(edge) = edges.find(|e| moved || !edge_stays(body, &at, *e, tol)) {
            return Err(ReplaceUnsupported::EdgeMoves { edge }.into());
        }
    }
    Ok((at, changes))
}

/// `body` with each face of `walls` on the cylinder or sphere [`Flats::wall`] proved it, or the
/// plane or cylinder [`ends_on_openings`] did, and the edit's changes. Every edge of such a face is proved to stay on it, so none is met again: the
/// surface is changed and the face's pcurves are written again from its edges, whose curves and
/// vertices stay as they are.
///
/// An edge that stated it lay on its faces exactly ([`exact_on_its_faces`]) did so of the net:
/// off the new surface by up to half the tolerance, it is left with no record, which says it is
/// within the body's resolution. A mark alone stays, with its debt. A length a turn left of a proof,
/// which the volume closes the edge's other faces by, is stated again to hold for the new surface
/// too ([`stated_again`]).
///
/// # Errors
///
/// [`LocalError::Stopped`] where the call is stopped, the budget's where a fit runs out of it,
/// and the writer's or the finish's own cause where a pcurve is not written or the body does
/// not finish.
pub(crate) fn put_on(
    body: &Brep,
    walls: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<(Brep, Changes), LocalError> {
    noted(&mut cx.budget(), cx, |own, cx| {
        put_on_under(body, walls, own, cx)
    })
}

/// [`put_on`] on the caller's budget, shared with the proof and the filling.
pub(crate) fn put_on_under(
    body: &Brep,
    walls: &[(FaceId, Surface)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Brep, Changes), LocalError> {
    let zone = body.resolution().zone();
    let tol = cx.doc.resolution().approx();
    let mut d = body.edit();
    for (face, s) in walls {
        d.face_mut(*face)
            .ok_or(LocalRefusal::NoFace(*face))?
            .surface = s.clone();
        for u in body.face(*face).into_iter().flat_map(Face::uses) {
            cx.stop.check().map_err(|_| LocalError::Stopped)?;
            budget.charge(1).map_err(CurveError::Exhausted)?;
            let e = u.edge();
            let Some(edge) = d.edge_mut(e.id()) else {
                continue;
            };
            // as the draft has it: another wall of the edge may have stated it again
            let Some(r) = edge.accuracy.as_deref().copied() else {
                continue;
            };
            if exact_on_its_faces(&r) {
                edge.accuracy = None;
            } else if let (Some(c), Some(tol)) = (left_of_a_proof(&r, zone), Accuracy::new(tol)) {
                let now =
                    stated_again(e, (&r, c), s, tol, budget, cx.stop).map_err(|h| match h {
                        Halt::Exhausted(e) => CurveError::Exhausted(e).into(),
                        Halt::Stopped => LocalError::Stopped,
                    })?;
                edge.accuracy = Some(Arc::new(now));
            }
        }
        d.write_pcurves_fitting(*face, cx.doc, cx.settings.proofs, budget, cx.stop)
            .map_err(|e| match e {
                _ if cx.stop.is_set() => LocalError::Stopped,
                PcurveWriteError::Fit {
                    cause: FitCause::Stopped,
                    ..
                } => LocalError::Stopped,
                PcurveWriteError::Fit {
                    cause: FitCause::Exhausted(e),
                    ..
                } => CurveError::Exhausted(e).into(),
                e => LocalDefect::Pcurves(e).into(),
            })?;
    }
    d.finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause).into())
}

/// The lines, circles and ellipses of the edges between a face of `with` and a face left on another kind
/// than a plane, or one in the same plane, where the curve is still on the new plane: taken as they are
/// instead of traced again ([`flatten`], and the crease trim's own replacement). A circle (a post's top rim
/// beside its wall, row `PF7233`) traced again is not the curve it was, which [`edge_stays`]
/// refuses; it is kept where all of it is within `tol / 2` of the plane ([`stays_on`]). So is an ellipse
/// (a round of varying radius ended on a wall, row `PF9730`: traced again it moved 2e-8), and any
/// other NURBS curve (the foot of a bowed wall, row `PF7037`), by its control points
/// ([`hull_on`]). A trace of such a line has thousands of control points, and every later step
/// reads them all. Where the line is the net's own side, the plane is off it by rounding:
/// the two may cross partway along it, and a trace ends there, short of the edge's end.
///
/// Every distance is proved over the whole edge, none is read at samples. The curve is in the
/// hull of its control points, which are all within `tol / 2` of the line through its ends
/// ([`line_of`]); a line's own curve is kept. Both the line's ends are within `tol / 2` of the
/// plane, so all of it between them is. The edge records no accuracy past the body's
/// resolution, so its old curve was within that of the net, and the pcurve writer bounds the line's own
/// distance to the net when it fits it there, as for any edge.
///
/// An edge that records a sampled foot ([`Owed::NurbsEdgeFoot`]) says nothing of its curve: the
/// record keeps one code of those joined in it. It is kept only as the curve it is, and only
/// where that curve is proved within the zone of every face it bounds ([`on_its_faces`]). The
/// replacement leaves the record on it ([`scx_brep::op::rewrite`]).
pub(crate) fn kept_lines(
    body: &Brep,
    with: &[(FaceId, Surface)],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> BTreeMap<EdgeId, Curve> {
    let on: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
    let mut given = BTreeMap::new();
    for &face in on.keys() {
        let Some(f) = body.face(face) else {
            continue;
        };
        for u in f.uses() {
            let id = u.record().edge;
            let Some(e) = body.edge(id) else {
                continue;
            };
            let zone = body.resolution().zone();
            let recorded = match e.accuracy() {
                None => false,
                // a fact inside the resolution says no more than none (row PF8011)
                Some(r) if !r.beyond(zone) => false,
                Some(r)
                    if r.basis.owed() == Some(Owed::NurbsEdgeFoot) && r.acc.length() <= zone =>
                {
                    true
                }
                Some(_) => continue,
            };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            // two planes meet in their line again; beside any other surface the curve the edge
            // has is taken, and between two faces of one plane, which meet in no line of their own (#4597)
            let normal = |g: FaceId| {
                let own = body.face(g).map(Face::surface);
                match on.get(&g).copied().or(own) {
                    Some(Surface::Plane(p)) => Some(Vec3::from(p.frame().z())),
                    _ => None,
                }
            };
            let mine = normal(face);
            let takes = e
                .fins()
                .filter(|x| x.face != face)
                .any(|x| match (mine, normal(x.face)) {
                    (Some(a), Some(b)) => a.cross(b).length() <= crate::crease::SMOOTH,
                    (_, other) => other.is_none() && !on.contains_key(&x.face),
                });
            if !takes {
                continue;
            }
            let straight = line_of(curve, *interval, 0.5 * tol);
            let read = match (curve, straight) {
                (Curve::Circle(_) | Curve::Ellipse(_) | Curve::Line(_), _)
                | (Curve::Nurbs(_), None) => Some(curve.clone()),
                (_, Some((a, dir))) => Line::new(a, dir).ok().map(Curve::Line),
                _ => None,
            };
            // the old curve's own ends decide: it is within half the tolerance of its line
            let mut stays = |s: &Surface| match (curve, s) {
                (Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_), _) => {
                    stays_on(curve, *interval, s, 0.5 * tol, budget, stop)
                }
                (Curve::Nurbs(c), Surface::Plane(p)) if straight.is_none() => {
                    hull_on(c, p, 0.5 * tol)
                }
                (_, Surface::Plane(_)) => {
                    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
                    Line::through(ends[0], ends[1]).is_ok_and(|l| {
                        let whole = Extent1d::new(0.0, 1.0);
                        whole.is_some_and(|i| {
                            stays_on(&Curve::Line(l), i, s, 0.5 * tol, budget, stop)
                        })
                    })
                }
                _ => false,
            };
            if let Some(read) = read
                && e.fins().filter_map(|x| on.get(&x.face)).all(|s| stays(s))
                && (!recorded || (read == *curve && on_its_faces(e, zone.mm(), budget, stop)))
            {
                given.insert(id, read);
            }
        }
    }
    given
}

/// Whether all of `c` is proved within `tol` of the plane `p`. A point of it is the quotient of
/// one blend of the stored numerators and weights, so with positive weights it is as near the
/// plane as they are: each numerator `H` of weight `w` within `w tol` of it, `|n . (H - w o)| <=
/// w tol |n|` for the plane's origin `o` and normal `n`, enclosed. The control points do not say
/// it: `H` is their rounded product with `w`. `false` where rounding leaves it open.
///
/// Asked of both normals the frame gives: its `x` and `y` crossed, square to the points the
/// surface's own parameters give, and its stored `z`, which every certified gap from a plane is
/// read along (row PF8011, t2 1264W). They differ by rounding, more than a small length far out.
fn hull_on(c: &NurbsCurve<3>, p: &Plane, tol: f64) -> bool {
    let enclosed = |v: Vec3| [v.x, v.y, v.z].map(Ivl::from);
    let dot = |[a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]| a * x + b * y + c * z;
    let f = p.frame();
    let o = enclosed(f.origin() - Point3::ORIGIN);
    // the frame's z is square to the plane's own directions but for rounding
    let ([a, b, c0], [x, y, z]) = (enclosed(f.x().into()), enclosed(f.y().into()));
    let n = [b * z - c0 * y, c0 * x - a * z, a * y - b * x];
    let along = [n, enclosed(f.z().into())].map(|n| (n, Ivl::from(tol) * dot(n, n).sqrt()));
    let near = |h: &[f64; 3], w: f64| {
        let w = Ivl::from(w);
        let mut off = h.map(Ivl::from);
        for (x, o) in off.iter_mut().zip(o) {
            *x = *x - w * o;
        }
        w.is_positive()
            && along.iter().all(|&(n, reach)| {
                let (height, most) = (dot(n, off), w * reach);
                height.is_finite() && most.is_finite() && height.mag() <= most.lo
            })
    };
    match (c.weighted_points(), c.weights()) {
        (Some(h), Some(w)) => h.len() == w.len() && h.iter().zip(w).all(|(h, w)| near(h, *w)),
        _ => c.points().iter().all(|q| near(q, 1.0)),
    }
}

/// Whether the curve of `e` is proved within `zone` of the surface of every face it bounds
/// ([`scx_brep::need::face_gap`]), whatever the edge records. `false` too where the search ends
/// early: the edge is then met again, as one that records any other accuracy.
fn on_its_faces(e: Edge<'_>, zone: f64, budget: &mut Budget, stop: &Stop) -> bool {
    // perf: PF7037: one certified search per face, for an edge that records a sampled foot
    let gap = scx_brep::need::face_gap(e, 0.5 * zone, 0.0, budget, stop);
    matches!(gap, Ok(Some(g)) if g <= zone)
}

/// Whether the line, circle or ellipse `curve`, over `over`, is proved within `tol` of the plane,
/// a line or circle of the cylinder or cone, or a circle of the sphere `s`, all along (row `PF7233`): the upper end of the certified
/// gap ([`curve_surface_gap`]) is. A distance read in plain floating point can cancel to zero
/// beside a far axis (row PF8011, t2 1263B). `false` for any other pair, and where the gap is
/// not settled within `tol`, the budget's end and a stop included.
///
/// perf: a line's gap is closed, and a circle's square to the axis; any other is one search.
fn stays_on(
    curve: &Curve,
    over: Extent1d,
    s: &Surface,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    stays_within(curve, over, s, tol, budget, stop).unwrap_or(false)
}

/// [`stays_on`], the budget's end and a stop told apart from a gap that is too wide.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped before the gap is settled, whatever was
/// reached by then.
fn stays_within(
    curve: &Curve,
    over: Extent1d,
    s: &Surface,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let reads = matches!(
        (curve, s),
        (
            Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_),
            Surface::Plane(_)
        ) | (
            Curve::Line(_) | Curve::Circle(_),
            Surface::Cylinder(_) | Surface::Cone(_)
        ) | (Curve::Circle(_), Surface::Sphere(_))
    );
    if !reads {
        return Ok(false);
    }
    gap_within(curve, over, s, tol, budget, stop)
}

/// Whether the certified gap of `curve` over `over` to `s` is within `tol`.
///
/// # Errors
///
/// As [`stays_within`].
fn gap_within(
    curve: &Curve,
    over: Extent1d,
    s: &Surface,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    match curve_surface_gap(curve, &over, s, Aim::near(tol), budget, stop) {
        Ok(b) => Ok(b.upper() <= tol),
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => Err(Halt::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(Halt::Stopped),
        Err(GapError::Undecided { reached, .. }) => Ok(reached.upper() <= tol),
        Err(_) => Ok(false),
    }
}

/// Whether `a` and `b` are one curve, each piece's end within `tol` of the other's: the curve
/// between the two ends' parameters is boxed. A replacement inverts a kept curve's ends anew
/// (row PF7037), so they differ by rounding, and on a circle or an ellipse by whole turns.
fn same_piece(a: &EdgeShape, b: &EdgeShape, tol: f64) -> bool {
    let (
        EdgeShape::Curve {
            curve: c,
            interval: i,
        },
        EdgeShape::Curve {
            curve: d,
            interval: j,
        },
    ) = (a, b)
    else {
        return false;
    };
    let turns = match c {
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let turn = core::f64::consts::TAU;
            ((j.min() - i.min()) / turn).round() * turn
        }
        _ => 0.0,
    };
    let near = |s: f64, t: f64| {
        let x = c.enclose_over(s.min(t), s.max(t));
        let d2: f64 = [x.x, x.y, x.z]
            .iter()
            .map(|x| (x.hi - x.lo) * (x.hi - x.lo))
            .sum();
        // NaN: not near
        d2 <= tol * tol
    };
    c == d && near(i.min(), j.min() - turns) && near(i.max(), j.max() - turns)
}

/// Whether `edge`, its ends within `tol` of where they were, is within `2 tol` of its old
/// curve all along: the same curve, one curve over one piece ([`same_piece`]), or both proved
/// within `tol / 2` of the lines through their ends ([`line_of`]), which are within `tol` of
/// each other as their ends are.
fn edge_stays(before: &Brep, after: &Brep, edge: EdgeId, tol: f64) -> bool {
    let shape = |b: &Brep| b.edge(edge).map(|e| e.shape().clone());
    let line = |s: &EdgeShape| {
        matches!(s, EdgeShape::Curve { curve, interval }
            if line_of(curve, *interval, 0.5 * tol).is_some())
    };
    match (shape(before), shape(after)) {
        (Some(a), Some(b)) => a == b || same_piece(&a, &b, tol) || (line(&a) && line(&b)),
        _ => false,
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Document, UseGeom};
    use scx_curve::{Circle, Curve2, Line2};
    use scx_make::Span;
    use scx_num::budget::Stop;
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_planar::{Region, Segment};

    /// The fins [`faces_at_ends`] has read, for the stops (by address) asked about.
    static FINS_AT_ENDS: std::sync::Mutex<BTreeMap<usize, u64>> =
        std::sync::Mutex::new(BTreeMap::new());

    fn key(stop: &Stop) -> usize {
        core::ptr::from_ref(stop).addr()
    }

    pub(crate) fn reads_fins(stop: &Stop, n: u64) {
        if let Some(read) = FINS_AT_ENDS.lock().unwrap().get_mut(&key(stop)) {
            *read += n;
        }
    }

    /// What `run` gives on `stop`, and how many fins [`faces_at_ends`] read in it.
    pub(crate) fn fins_at_ends<T>(stop: &Stop, run: impl FnOnce(&Stop) -> T) -> (T, u64) {
        FINS_AT_ENDS.lock().unwrap().insert(key(stop), 0);
        let got = run(stop);
        let read = FINS_AT_ENDS.lock().unwrap().remove(&key(stop));
        (got, read.unwrap())
    }

    const TOL: f64 = 5e-6;

    /// A 10 cube stored as nets, its top bowed up by `bow` in the middle and flat along its sides.
    fn topped(bow: f64) -> (Brep, FaceId) {
        use scx_testkit::bodies::made;
        let doc = Document::default();
        let block = made::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let body = scx_bodyq::nurbs_twin(&block, &[]).unwrap().body;
        let f = (body.faces())
            .find(|f| f.uses().all(|u| (u.start().point().z - 10.0).abs() < 1e-9))
            .unwrap();
        let (id, s, over) = (f.id(), f.surface().clone(), f.uv_box().unwrap());
        let (x, y) = (over.x_interval(), over.y_interval());
        let (a, z) = (x.min(), x.max());
        let u = KnotVector::new(2, vec![a, a, a, z, z, z]).unwrap();
        let (c, w) = (y.min(), y.max());
        let v = KnotVector::new(2, vec![c, c, c, w, w, w]).unwrap();
        // the control points of `4 t (1 - t)` along the net, and of the same across
        let along = [0.0, 2.0, 0.0];
        let mut net = Vec::new();
        for (t, up) in [a, 0.5 * (a + z), z].into_iter().zip(along) {
            for (q, share) in [(c, 0.0), (0.5 * (c + w), 2.0), (w, 0.0)] {
                net.push((s.point(Point2::new(t, q)) + Vec3::Z * (up * share * bow)).to_array());
            }
        }
        let net = NurbsSurface::new(u, v, Net::new(3, 3, net).unwrap(), None).unwrap();
        let mut d = body.into_draft();
        d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
        (d.finish(&doc).unwrap().0, id)
    }

    fn whole(
        b: &Brep,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Surface>, Halt> {
        let acc = Accuracy::new(Length::from_mm(TOL)).unwrap();
        let f = b.face(f).unwrap();
        pay_wall(f, budget, stop)?;
        whole_wall(f, acc, budget, stop)
    }

    /// A flat net between a cubic wave and the same wave a hair above it, its boundary not read yet: that
    /// is refined for far more than its stored numbers come to.
    pub(crate) fn thin_wall() -> (Brep, FaceId) {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (long, up) = (200.0, 4e-5);
        let p = Point2::new;
        let sides = vec![
            Segment::cubic(
                p(0.0, 0.0),
                p(long, long),
                p(2.0 * long, -long),
                p(3.0 * long, 0.0),
            ),
            Segment::line(p(3.0 * long, 0.0), p(3.0 * long, up)),
            Segment::cubic(
                p(3.0 * long, up),
                p(2.0 * long, up - long),
                p(long, up + long),
                p(0.0, up),
            ),
            Segment::line(p(0.0, up), p(0.0, 0.0)),
        ];
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let made = scx_make::face(&plane, &scx_make::Bound::Region(region), &mut cx).unwrap();
        let id = made.faces;
        let over = made.body.face(id).unwrap().uv_box().unwrap();
        let mut fresh = made.body.edit();
        fresh.face_mut(id).unwrap().surface =
            Surface::Nurbs(Arc::new(plane.to_nurbs(&over).unwrap()));
        let done = fresh.finish_unoriented(&doc);
        (done.map_err(|u| u.cause).unwrap().0, id)
    }

    /// PF11516 (t2 1382H): the boundary of [`thin_wall`]: its stored numbers'
    /// price alone, one unit more, or a grant
    /// that ends in the refinement, or a stop there, ends the read with nothing kept, and a boundary read
    /// before is paid for as one read now.
    #[test]
    fn a_thin_walls_boundary_is_paid_for_to_its_end() {
        let stop = Stop::new();
        let id = thin_wall().1;
        let cold = || thin_wall().0;
        let kept = |b: &Brep| b.face(id).unwrap().uv_box_is_read();
        let b = cold();
        let mut stored = Budget::unlimited();
        pay_wall(b.face(id).unwrap(), &mut stored, &stop).unwrap();
        let stored = stored.used();
        assert!(!kept(&b));
        let mut parts = Vec::new();
        reach_paid(b.face(id).unwrap(), |n| {
            parts.push(n);
            Ok(())
        })
        .unwrap()
        .unwrap();
        let refined: u64 = parts.iter().sum();
        assert!(refined > 10 * stored, "{refined} over {stored}");
        for grant in [stored - 1, stored, stored + 1, stored + refined / 2] {
            let b = cold();
            let read = whole(&b, id, &mut Budget::new(grant), &stop);
            assert!(matches!(read, Err(Halt::Exhausted(_))), "{grant}: {read:?}");
            assert!(!kept(&b), "{grant}");
        }
        let (b, late) = (cold(), Stop::new());
        let (mut told, budget) = (0, &mut Budget::unlimited());
        let read = reach_paid(b.face(id).unwrap(), |n| {
            told += 1;
            if told == parts.len() / 2 {
                late.set();
            }
            pay(n, budget, &late)
        });
        assert!(matches!(read, Err(Halt::Stopped)), "{read:?}");
        assert_eq!(told, parts.len() / 2);
        assert!(!kept(&b));
        // cold, then warm
        let b = cold();
        let used = [false, true].map(|warm| {
            assert_eq!(kept(&b), warm);
            let mut budget = Budget::unlimited();
            let read = whole(&b, id, &mut budget, &stop).unwrap();
            assert!(matches!(read, Some(Surface::Plane(_))), "{read:?}");
            budget.used()
        });
        assert_eq!(used[0], used[1]);
        let short = whole(&b, id, &mut Budget::new(stored + refined - 1), &stop);
        assert!(matches!(short, Err(Halt::Exhausted(_))), "{short:?}");
    }

    /// A net is the plane it is proved to be over the face, and no plane where it bows out of it. (A face
    /// that runs on past an open end of its net is no body: `Draft::finish` refuses it.)
    #[test]
    fn a_net_is_a_wall_only_where_it_is_proved_one() {
        for (bow, plane) in [(0.0, true), (0.5 * TOL, true), (4.0 * TOL, false)] {
            let (body, f) = topped(bow);
            let read = whole(&body, f, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let is = matches!(read, Some(Surface::Plane(_)));
            assert_eq!(is, plane, "bow {bow}: {read:?}");
        }
    }

    /// PF11516 (t2 1379D): a face that passes the cut of its closed net lies on another copy there: not read, bowed there
    /// or not.
    #[test]
    fn a_wall_past_its_nets_cut_is_not_read() {
        use scx_nurbs_surface::ParamAxis;
        for (past, bow, plane) in [
            (0.0, 0.0, true),
            (1.0 / 128.0, 0.0, false),
            (1.0 / 128.0, 1e-3, false),
        ] {
            let (body, f) =
                crate::own_plane::tests::passing([8.0; 3], ParamAxis::U, 0.0, past, bow);
            let read = whole(&body, f, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let is = matches!(read, Some(Surface::Plane(_)));
            assert_eq!(is, plane, "past {past}, bow {bow}: {read:?}");
        }
    }

    /// What is read of a net's face is paid for before it is read, and where nothing is proved too: no
    /// grant short of the whole ends in an answer, and a stop is heard.
    #[test]
    fn a_wall_that_is_missed_is_paid_for() {
        for (bow, plane) in [(0.0, true), (4.0 * TOL, false)] {
            // the first read of a face's box is the dear one: each grant has a body of its own
            let all = {
                let (body, f) = topped(bow);
                let mut budget = Budget::unlimited();
                let read = whole(&body, f, &mut budget, &Stop::new()).unwrap();
                assert_eq!(read.is_some(), plane, "bow {bow}");
                budget.used()
            };
            // four sides and nine poles, then the certificate
            assert!(all > 13, "bow {bow}: {all}");
            for grant in [0, 3, 12, all - 1] {
                let (body, f) = topped(bow);
                let read = whole(&body, f, &mut Budget::new(grant), &Stop::new());
                assert!(matches!(read, Err(Halt::Exhausted(_))), "{grant}: {read:?}");
                let boxed = body.face(f).unwrap().uv_box_is_read();
                assert!(grant > 3 || !boxed, "the box read on a grant of {grant}");
            }
            let (body, f) = topped(bow);
            let read = whole(&body, f, &mut Budget::new(all), &Stop::new()).unwrap();
            assert_eq!(read.is_some(), plane, "bow {bow}");
        }
        let (body, f) = topped(0.0);
        let stop = Stop::new();
        stop.set();
        let read = whole(&body, f, &mut Budget::unlimited(), &stop);
        assert!(matches!(read, Err(Halt::Stopped)), "{read:?}");
    }

    /// The normal at a corner is read at that corner, on a net as on a cylinder: out from the axis, on
    /// either side of the seam.
    #[test]
    fn a_walls_normal_at_a_corner_is_its_own_there() {
        use scx_testkit::bodies::made;
        let mm = Length::from_mm;
        let doc = Document::default();
        let round = made::cylinder(&Frame::WORLD, mm(3.0), mm(5.0), &doc)
            .unwrap()
            .body;
        let net = scx_bodyq::nurbs_twin(&round, &[]).unwrap().body;
        for body in [&round, &net] {
            let wall = (body.faces())
                .find(|f| {
                    f.uses()
                        .any(|u| u.edge().start().point().z != u.edge().end().point().z)
                })
                .unwrap();
            for v in body.vertices() {
                let n = normal_at(wall, v.id(), &mut Budget::unlimited(), &Stop::new());
                let n = n.unwrap().unwrap();
                let p = v.point();
                let out = n.x * Ivl::from(p.x) + n.y * Ivl::from(p.y);
                let side = n.x * Ivl::from(p.y) - n.y * Ivl::from(p.x);
                assert!(out.lo > 0.0 && side.mag() < 1e-9 * out.lo, "{n:?}");
                assert!(n.z.mag() < 1e-9 * out.lo, "{n:?}");
            }
        }
        let far = body_corner_off(&round);
        let none = normal_at(far.0, far.1, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(none.is_none());
    }

    /// An end face of a cylinder and the corner on the other end.
    fn body_corner_off(b: &Brep) -> (Face<'_>, VertexId) {
        let f = b.faces().find(|f| f.uses().count() == 1).unwrap();
        let on = f.uses().next().unwrap().start().id();
        (f, b.vertices().find(|v| v.id() != on).unwrap().id())
    }

    /// A side of a plate on a closed net that runs 1/128 past its cut, its knots at 2^34, bowed only
    /// there (t2 1273Q): the uv box takes the rest off as a rounding, so the side was put on the
    /// plane of what is before the cut when a bore's rim beside it was chamfered past it, and the bow
    /// was gone. It is no plane, read first or again. Without the bow it is one, and the chamfer
    /// takes off the closed form.
    #[test]
    fn a_side_bowed_a_little_past_its_nets_cut_is_not_put_on_a_plane() {
        use scx_boolean::{BooleanOp, boolean};
        use scx_mass::{RelAccuracy, volume};
        use scx_nurbs_surface::ParamAxis;
        let mm = Length::from_mm;
        let far = scx_num::fmath::powi(2.0, 34);
        let vol = |b: &Brep| {
            let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
            let acc = RelAccuracy::new(1e-12).unwrap();
            volume(b, acc, scratch, budget, &Stop::new()).unwrap().value
        };
        for bow in [0.0, 1e-3] {
            let (doc, settings) = (Document::default(), Settings::new());
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            // the plate lies in x and z, 10 thick along y, the side at z = 30
            let (plate, _) = crate::own_plane::tests::passing(
                [40.0, 10.0, 30.0],
                ParamAxis::U,
                far,
                1.0 / 128.0,
                bow,
            );
            let axis = Frame::new(Point3::new(20.0, -5.0, 24.0), Vec3::Y, Vec3::X).unwrap();
            let bore = scx_make::cylinder(&axis, mm(5.0), mm(20.0), cx)
                .unwrap()
                .body;
            let body = boolean(&plate, &bore, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            let side = (body.faces())
                .find(|f| {
                    f.surface().domain().u.period().is_some()
                        && matches!(f.surface(), Surface::Nurbs(_))
                })
                .unwrap()
                .id();
            // every reader of what a net is over its face
            let acc = Accuracy::new(cx.doc.resolution().approx()).unwrap();
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let tol = acc.length().mm();
            let at = body.face(side).unwrap().uv_box().unwrap().mid();
            let read = [
                proved_plane(&body, side, acc, budget, stop)
                    .unwrap()
                    .is_some(),
                plane_bound(&body, side, acc, budget, stop)
                    .unwrap()
                    .is_some(),
                proved_plane_or_ball(&body, side, tol, budget, stop)
                    .unwrap()
                    .is_some(),
                proved_patch(&body, side, acc, budget, stop)
                    .unwrap()
                    .is_some(),
                matches!(
                    read_as(&body, side, tol, budget, stop),
                    Ok(Some(Surface::Plane(_)))
                ),
                flatness_reaching(&body, side, at, acc, budget, stop).unwrap() == Flatness::Plane,
            ];
            let mut flats = Flats::default();
            assert_eq!(read, [bow == 0.0; 6], "bow {bow}");
            for _ in 0..2 {
                let p = flats
                    .plane(&body, side, 0, &mut Budget::unlimited(), cx)
                    .unwrap();
                assert_eq!(p.is_some(), bow == 0.0, "bow {bow}: {p:?}");
            }
            let edges: Vec<EdgeId> = (body.edges())
                .filter(|e| match e.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        ..
                    } => (c.frame().origin().y - 10.0).abs() < 1e-9,
                    _ => false,
                })
                .map(Edge::id)
                .collect();
            assert!(!edges.is_empty(), "no rim");
            let ask = crate::BlendAsk {
                edges,
                size: crate::Size::Chamfer(crate::Chamfer::Equal(mm(2.0))),
                section: scx_surface::blend::Section::Chord,
            };
            let made = crate::blend(&body, &[ask], cx).map(|b| b.done.body);
            if bow == 0.0 {
                let taken = vol(&body) - vol(&made.unwrap());
                assert!((taken - 69.286_654).abs() < 1e-6, "{taken}");
            } else {
                // the trim has no pcurve on the net: refused, not built without the bow
                assert_eq!(made.unwrap_err().name(), "blend_crease");
            }
        }
    }

    /// Geometry promotion (PF6194): a block's NURBS twin's top face is read as its plane with
    /// promotion on, and not read at all with it disabled (so nothing is flattened); the
    /// block's own plane is read either way (its stored kind).
    #[test]
    fn a_twins_nurbs_plane_is_read_only_with_promotion() {
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let on = Settings::new();
        let off = on.with_geometry_promotion_disabled(true);
        let made = {
            let mut cx = Cx::new(&doc, &on, &mut scratch, &stop, &NoTrace);
            scx_make::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &mut cx).unwrap()
        };
        let top = made.faces.top;
        let twin = scx_bodyq::nurbs_twin(&made.body, &[]).unwrap().body;
        assert!(matches!(
            twin.face(top).unwrap().surface(),
            Surface::Nurbs(_)
        ));
        let mut read = |body: &Brep, settings: &Settings| {
            let cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
            Flats::default()
                .plane(body, top, 0, &mut Budget::unlimited(), &cx)
                .unwrap()
        };
        assert!(
            read(&twin, &on).is_some(),
            "the twin's top is proved its plane"
        );
        assert_eq!(read(&twin, &off), None, "promotion disabled: not read");
        assert!(
            read(&made.body, &off).is_some(),
            "a stored plane is not promotion"
        );
    }

    /// The twin of a block of 10 in nets, its side `bowed` bulged by a half in the middle, and its
    /// four top edges asked round.
    fn bowed_twin(bowed: usize) -> (Brep, [crate::BlendAsk; 1]) {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = scx_make::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &mut cx).unwrap();
        let twin = scx_bodyq::nurbs_twin(&made.body, &[]).unwrap().body;
        let side = twin.face(made.faces.sides[bowed]).unwrap();
        let (s, over) = (side.surface().clone(), side.uv_box().unwrap());
        let (i, j) = (over.x_interval(), over.y_interval());
        let out = (s.point(over.mid()) - Point3::new(5.0, 5.0, 5.0)) * 0.4;
        let knots = |e: Extent1d| {
            let (a, b) = (e.min(), e.max());
            KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap()
        };
        let mut points = Vec::new();
        for (a, u) in [0.0, 0.5, 1.0].into_iter().enumerate() {
            for (b, v) in [0.0, 0.5, 1.0].into_iter().enumerate() {
                let p = s.point(Point2::new(i.evaluate(u), j.evaluate(v)));
                let p = if (a, b) == (1, 1) { p + out } else { p };
                points.push(p.to_array());
            }
        }
        let net = Net::new(3, 3, points).unwrap();
        let net = NurbsSurface::new(knots(i), knots(j), net, None).unwrap();
        let edges = twin
            .edges()
            .filter(|e| e.fins().any(|f| f.face == made.faces.top))
            .map(Edge::id)
            .collect();
        let id = side.id();
        let mut d = twin.into_draft();
        d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
        let ask = crate::BlendAsk {
            edges,
            size: crate::Size::Radius(Length::from_mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        };
        (d.finish(&doc).unwrap().0, [ask])
    }

    /// Which corner asks for the planes, and whether they replace a route on the nets, is read
    /// from the corners whose nets are planes, wherever the plan has the others: the two beside
    /// the bowed side build on their nets and stay there, first in the plan or last.
    #[test]
    fn a_corner_left_on_its_nets_does_not_decide_for_the_others() {
        use crate::{CornerEvent, TurnKind};
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let builds = CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre));
        let refused = CornerRoute::Unsupported {
            event: CornerEvent::Turn(TurnKind::Mitre),
            row: "BL9",
        };
        let mut first_bowed = [false; 2];
        for side in 0..4 {
            let (body, asks) = bowed_twin(side);
            let mut budget = Budget::unlimited();
            let tol = doc.resolution().approx();
            let plan = crate::plan(&body, &asks, tol, &mut budget, &stop).unwrap();
            let flat = |c: &Corner| {
                let faces: BTreeSet<FaceId> = c
                    .blended()
                    .iter()
                    .flat_map(|e| body.edge(*e).unwrap().fins().map(|f| f.face))
                    .collect();
                faces.into_iter().all(|f| {
                    let Surface::Nurbs(n) = body.face(f).unwrap().surface() else {
                        panic!("no net");
                    };
                    n.points().nrows() != 3
                })
            };
            let corners = plan.corners();
            assert_eq!(corners.iter().filter(|c| flat(c)).count(), 2);
            let want = corners.iter().find(|c| flat(c)).unwrap().vertex();
            first_bowed[usize::from(!flat(&corners[0]))] = true;
            for (route, replaces) in [(&refused, false), (&builds, true)] {
                let routes: Vec<((), CornerRoute)> = corners
                    .iter()
                    .map(|c| ((), if flat(c) { route } else { &builds }.clone()))
                    .collect();
                let got = corner_flats(&body, &plan, &asks, &routes, &mut budget, &cx)
                    .unwrap()
                    .unwrap();
                assert_eq!((got.vertex, got.replaces), (want, replaces), "side {side}");
            }
        }
        assert_eq!(first_bowed, [true; 2], "both orders");
    }

    /// An edge of two chains is the first one's, a chain without an edge and a corner of no edge or
    /// of two give nothing, and each of them is paid for: a grant one short is refused wherever it
    /// runs out, and a stop is heeded. An edge of no chain is told from the index alone.
    #[test]
    fn the_first_chain_over_an_edge_is_its_owner() {
        let e = EdgeId::from_raw;
        let chains = || {
            [
                (4, vec![e(1), e(2)]),
                (9, vec![]),
                (7, vec![e(2), e(3)]),
                (4, vec![e(8)]),
            ]
        };
        let corners: [&[EdgeId]; 5] = [&[e(3)], &[], &[e(1), e(2)], &[e(1)], &[e(3)]];
        let read = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            Picked::read(chains(), corners, &mut budget, stop).map(|p| (p, budget.used()))
        };
        let stop = Stop::new();
        let whole = 4 + 5 + 5;
        let (picked, used) = read(whole, &stop).unwrap();
        assert_eq!(used, whole);
        let owners = [1, 2, 3, 8, 90].map(|i| picked.asks.get(&e(i)).copied());
        assert_eq!(owners, [Some(4), Some(4), Some(7), Some(4), None]);
        assert_eq!(
            picked.ends,
            BTreeMap::from([(e(1), vec![3]), (e(3), vec![0, 4])])
        );
        for short in 0..whole {
            let got = read(short, &stop).map(|(_, used)| used);
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{short}: {got:?}"
            );
        }
        stop.set();
        let got = read(whole, &stop).map(|(_, used)| used);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }

    /// A comb of `teeth` bars 10 wide and 8 high along x, whose tops and far walls lean in by 5
    /// degrees past x = 0, or go straight on; and the long top edge of each tooth's far wall.
    fn comb(teeth: u32, leaning: bool) -> (Brep, Vec<crate::BlendAsk>) {
        use scx_testkit::bodies::made;
        let doc = Document::default();
        let mm = Length::from_mm;
        let low = if leaning {
            5.0 * 0.087_488_663_525_924
        } else {
            0.0
        };
        let extruded = |at: Vec<[f64; 2]>, z: Vec3, span: [f64; 2]| {
            let next = at.iter().cycle().skip(1);
            let p = |q: &[f64; 2]| Point2::new(q[0], q[1]);
            let outline = at.iter().zip(next).map(|(a, b)| Segment::line(p(a), p(b)));
            let region = Region::new(outline.collect(), vec![], doc.resolution()).unwrap();
            let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), z, Vec3::X).unwrap();
            made::extrude(
                &region,
                &frame,
                made::Span::new(mm(span[0]), mm(span[1])),
                &doc,
            )
            .unwrap()
            .body
        };
        let wide = 20.0 * f64::from(teeth);
        let mut plan = vec![[-30.0, 0.0]];
        for y in (0..teeth).map(|i| 20.0 * f64::from(i)) {
            plan.extend([[5.0, y], [5.0, y + 10.0 - low]]);
            if leaning {
                plan.push([0.0, y + 10.0]);
            }
            plan.extend([[-20.0, y + 10.0], [-20.0, y + 20.0]]);
        }
        plan.push([-30.0, wide]);
        let mut side = vec![[-40.0, 0.0], [5.0, 0.0], [5.0, 8.0 - low]];
        if leaning {
            side.push([0.0, 8.0]);
        }
        side.push([-40.0, 8.0]);
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = scx_boolean::boolean(
            &extruded(plan, Vec3::Z, [-5.0, 20.0]),
            &extruded(side, Vec3::Y * -1.0, [-wide - 5.0, 5.0]),
            scx_boolean::BooleanOp::Intersect,
            &mut cx,
        )
        .unwrap()
        .body;
        let asks = (0..teeth)
            .map(|i| {
                let at = Point3::new(-10.0, 20.0 * f64::from(i) + 10.0, 8.0);
                let on = |e: &Edge| {
                    let [a, b] = [e.start().point(), e.end().point()];
                    let (ab, aq) = (b - a, at - a);
                    ab.cross(aq).length() < 1e-9 && ab.dot(aq) > 0.0 && (a - b).dot(at - b) > 0.0
                };
                crate::BlendAsk {
                    edges: body.edges().filter(|e| on(e)).map(Edge::id).collect(),
                    size: crate::Size::Radius(mm(1.0)),
                    section: scx_surface::blend::Section::Circle,
                }
            })
            .collect::<Vec<_>>();
        assert!(asks.iter().all(|a| a.edges.len() == 1), "one edge a tooth");
        (body, asks)
    }

    /// The plan is read once for all the ends between two end faces and not at all where there is
    /// none, so the work of a comb's bars grows as they do. A grant that ends before the work does,
    /// and a stop, end the call with their own refusals.
    #[test]
    fn the_plan_is_read_once_for_the_ends_between_two_end_faces() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let route = CornerRoute::Unsupported {
            event: crate::CornerEvent::End(crate::EndKind::OnEndFace),
            row: "BL14h",
        };
        let work = |teeth: u32, leaning: bool, limit: u64, cx: &Cx<'_>| {
            let (body, asks) = comb(teeth, leaning);
            let tol = doc.resolution().approx();
            let plan =
                crate::plan(&body, &asks, tol, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let (mut flats, mut picked) = (Flats::default(), None);
            let mut budget = Budget::new(limit);
            let mut between = 0;
            for c in plan.corners() {
                between += u32::from(between_flat_ends(
                    &body,
                    &plan,
                    &asks,
                    c,
                    &mut picked,
                    &mut flats,
                    &mut budget,
                    cx,
                )?);
            }
            let routes = vec![((), route.clone()); plan.corners().len()];
            let mut whole = Budget::new(limit);
            corner_flats(&body, &plan, &asks, &routes, &mut whole, cx)?;
            Ok::<_, InsertError>((between, picked.is_some(), budget.used(), whole.used()))
        };
        let all = u64::MAX;
        let (between, read, used, _) = work(3, false, all, &cx).unwrap();
        assert_eq!((between, read, used), (0, false, 0), "straight ends");
        let [a, b, c] = [4, 8, 16].map(|n| {
            let (between, read, used, whole) = work(n, true, all, &cx).unwrap();
            assert_eq!((between, read), (n, true), "{n} teeth");
            [used, whole]
        });
        for i in 0..2 {
            assert_eq!(c[i] - b[i], 2 * (b[i] - a[i]), "{a:?} {b:?} {c:?}");
        }
        let used = work(2, true, all, &cx).unwrap().2;
        for short in 0..used {
            let got = work(2, true, short, &cx);
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{short}: {got:?}"
            );
        }
        stop.set();
        let got = work(2, true, all, &cx);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }

    /// The net of `rows`, each of the points and weights of a clamped Bezier in `v`.
    fn bezier(rows: &[Vec<([f64; 3], f64)>]) -> Surface {
        let ends = |n: usize| {
            let knots = [vec![0.0; n], vec![1.0; n]].concat();
            KnotVector::new(n - 1, knots).unwrap()
        };
        let (nu, nv) = (rows.len(), rows[0].len());
        let (points, weights) = rows.iter().flatten().copied().unzip();
        let net = NurbsSurface::new(
            ends(nu),
            ends(nv),
            Net::new(nu, nv, points).unwrap(),
            Some(Net::new(nu, nv, weights).unwrap()),
        );
        Surface::Nurbs(Arc::new(net.unwrap()))
    }

    /// The plane net `(u (v - e), v, 1)` (t2 1224S): its signed area is `v - e`.
    fn planar_strip(e: f64) -> Surface {
        let row = |u: f64| vec![([-u * e, 0.0, 1.0], 1.0), ([u * (1.0 - e), 1.0, 1.0], 1.0)];
        bezier(&[row(0.0), row(1.0)])
    }

    /// An eighth of the ball of `r` about the origin, a quarter turn in `u` and its meridian in
    /// `v`, whose last point is `-e` off the axis: past the pole for `e > 0`.
    fn ball_strip(r: f64, e: f64) -> Surface {
        let mid = 0.5_f64.sqrt();
        let meridian = [(r, 0.0, 1.0), (r, r, mid), (-e, r, 1.0)];
        let turn = [(1.0, 0.0, 1.0), (1.0, 1.0, mid), (0.0, 1.0, 1.0)];
        let rows = turn.map(|(x, y, w)| {
            meridian
                .map(|(r, z, m)| ([r * x, r * y, z], w * m))
                .to_vec()
        });
        bezier(&rows)
    }

    /// t2 1224S (PF7233): a net within the tolerance of a plane or a sphere, but turned over in
    /// a strip beside a side drawn to a point by rounding, is not put there: `recognize` names
    /// the surface and leaves that strip's side unread. Drawn to the point exactly, it is: the
    /// ball of 8, whose pole's products are exact.
    #[test]
    fn a_net_turned_over_beside_a_rounded_pole_is_not_put_on_its_surface() {
        let acc = Accuracy::new(Length::from_mm(TOL)).unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let read = |s: &Surface| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let kinds = RecognizeKinds::UpToCylinder;
            let named = recognize_kinds(s, &over, acc, kinds, &mut budget, &stop).unwrap();
            let put = sided(s, &over, acc, kinds, &mut budget, &stop).unwrap();
            (named, put)
        };
        for (what, s) in [
            ("plane", planar_strip(1e-17)),
            ("plane", planar_strip(f64::EPSILON)),
            ("ball", ball_strip(8.0, 1e-17)),
            ("ball", ball_strip(8.0, 1e-15)),
            // a ball itself, but its pole's products `w P` round apart: its own side is not proved
            // there (a wall is put on the sphere for the net repaired, row PF7505)
            ("ball", ball_strip(10.0, 0.0)),
        ] {
            let (named, put) = read(&s);
            // either not named, or named with the strip left out of what its side is proved over
            assert!(
                named.is_none_or(|r| !r.side_reaches_ends()),
                "{what}: named"
            );
            assert_eq!(put, None, "{what}");
        }
        for (what, s) in [("plane", planar_strip(0.0)), ("ball", ball_strip(8.0, 0.0))] {
            let (_, put) = read(&s);
            assert!(put.is_some(), "{what}");
        }
    }

    /// A block of 10, its front (y = 0) a bilinear net, and the edge of its top and front,
    /// a quadratic whose middle control point is `lift` off the chord and which records
    /// `accuracy`: what [`kept_lines`] keeps of it, its top put on the plane through
    /// z = 10 + `drop[0]` at x = 0 and z = 10 + `drop[1]` at x = 10.
    fn kept(lift: Option<f64>, accuracy: Option<f64>, drop: [f64; 2]) -> Option<Curve> {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = scx_make::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &mut cx).unwrap();
        let (top, front) = (made.faces.top, made.faces.sides[0]);
        let edge = made
            .body
            .edges()
            .find(|e| e.fins().all(|f| f.face == top || f.face == front))
            .unwrap()
            .id();
        let mut d = made.body.into_draft();
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
        ];
        let net = NurbsSurface::new(knots(), knots(), Net::new(2, 2, net).unwrap(), None).unwrap();
        d.face_mut(front).unwrap().surface = Surface::Nurbs(Arc::new(net));
        let g = d.edge_mut(edge).unwrap();
        if let Some(lift) = lift {
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                panic!("the block's edge has a curve");
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            let pts = vec![[a.x, a.y, a.z], [5.0, 0.0, 10.0 + lift], [b.x, b.y, b.z]];
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            g.shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap())),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
        }
        g.accuracy = accuracy.map(|a| {
            Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(a)).unwrap(),
                basis: Basis::Measured,
            })
        });
        for f in [top, front] {
            d.write_pcurves_fitting(
                f,
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
        }
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let x = Vec3::new(10.0, 0.0, drop[1] - drop[0]);
        let z = x.cross(Vec3::new(0.0, 1.0, 0.0));
        let frame = Frame::new(Point3::new(0.0, 0.0, 10.0 + drop[0]), z, x).unwrap();
        let with = [(top, Surface::Plane(Plane::new(frame)))];
        let mut given = kept_lines(&body, &with, TOL, &mut Budget::unlimited(), &stop);
        let got = given.remove(&edge);
        assert!(given.is_empty(), "only the edge beside the net is given");
        got
    }

    const IN: f64 = 0.5 * TOL * 0.999;
    const OUT: f64 = 0.5 * TOL * 1.001;

    #[test]
    fn a_line_beside_a_net_is_kept_to_half_the_tolerance_of_its_old_curve() {
        for lift in [None, Some(0.0), Some(IN), Some(-IN)] {
            assert!(matches!(kept(lift, None, [0.0; 2]), Some(Curve::Line(_))));
        }
        for lift in [OUT, -OUT] {
            assert!(kept(Some(lift), None, [0.0; 2]).is_none());
        }
    }

    /// Either end alone decides: the plane tilts about the other.
    #[test]
    fn a_line_beside_a_net_is_kept_to_half_the_tolerance_of_the_new_plane() {
        for lift in [None, Some(0.0)] {
            for s in [1.0, -1.0] {
                for drop in [[IN, IN], [IN, 0.0], [0.0, IN], [IN, -IN]] {
                    assert!(kept(lift, None, drop.map(|d| s * d)).is_some(), "{drop:?}");
                }
                for drop in [[OUT, OUT], [OUT, 0.0], [0.0, OUT], [IN, -OUT]] {
                    assert!(kept(lift, None, drop.map(|d| s * d)).is_none(), "{drop:?}");
                }
            }
        }
    }

    /// Row PF7037: a circle whose ends are read again is the same piece where each moved less
    /// than the tolerance, whole turns on or not; past it, or on another circle, it is not.
    #[test]
    fn a_circle_s_piece_is_the_same_within_the_tolerance_at_its_ends() {
        use core::f64::consts::TAU;
        let arc = |r: f64, a: f64, b: f64| EdgeShape::Curve {
            curve: Curve::Circle(
                Circle::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap(),
            ),
            interval: Extent1d::new(a, b).unwrap(),
        };
        let old = arc(10.0, 1.0, 3.0);
        for (new, same) in [
            (arc(10.0, 1.0 + 1e-13, 3.0), true),
            (arc(10.0, 1.0 + TAU, 3.0 + TAU), true),
            (arc(10.0, 1.0, 3.0 + 0.09 * TOL), true),
            (arc(10.0, 1.0, 3.0 + 0.11 * TOL), false),
            (arc(10.0, 1.0 - 0.11 * TOL, 3.0), false),
            (arc(10.0, 1.0, 3.0 + TAU / 2.0), false),
            (arc(11.0, 1.0, 3.0), false),
        ] {
            assert_eq!(same_piece(&old, &new, TOL), same, "{new:?}");
        }
    }

    /// A quadratic over `[0, 1]` with its control points at (0, 0), (1, 1), (2, 0), all at `h`.
    fn arch(h: f64, lift: f64, weights: Option<Vec<f64>>) -> NurbsCurve<3> {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.0, h], [1.0, 1.0, h + lift], [2.0, 0.0, h]];
        NurbsCurve::new(knots, pts, weights).unwrap()
    }

    fn level(h: f64) -> Plane {
        let (o, z) = (Point3::new(0.0, 0.0, h), Vec3::new(0.0, 0.0, 1.0));
        Plane::new(Frame::new(o, z, Vec3::new(1.0, 0.0, 0.0)).unwrap())
    }

    /// Row PF7037: within half the tolerance to its control points, weighted or not.
    #[test]
    fn a_curve_is_on_a_plane_by_its_stored_poles() {
        for weights in [None, Some(vec![1.0, 3.0, 1.0]), Some(vec![0.1, 0.7, 0.3])] {
            for (lift, on) in [
                (0.0, true),
                (IN, true),
                (-IN, true),
                (OUT, false),
                (-OUT, false),
            ] {
                let c = arch(10.0, lift, weights.clone());
                assert_eq!(
                    hull_on(&c, &level(10.0), 0.5 * TOL),
                    on,
                    "{lift} {weights:?}"
                );
            }
        }
    }

    /// The control points are on the plane at `h`; the middle stored `w P` is at `middle`, not
    /// `w h`: the curve is not on the plane.
    fn stored_off(h: f64, weights: Vec<f64>, middle: f64) {
        let c = arch(h, 0.0, Some(weights));
        assert!(c.points().iter().all(|p| p[2] == h));
        assert_eq!(c.weighted_points().unwrap()[1][2], middle);
        assert!(!hull_on(&c, &level(h), 0.5 * TOL));
    }

    /// Row PF7037 (t2 1239T): at `h = 2^38 + 2^-14` the stored middle `3 h` is `2^-14` high, the
    /// curve `2^-16` at its middle.
    #[test]
    fn a_curve_whose_weighted_pole_rounds_off_the_plane_is_not_on_it() {
        let h = 274_877_906_944.0 + 1.0 / 16_384.0;
        let middle = 3.0 * 274_877_906_944.0 + 1.0 / 4_096.0;
        stored_off(h, vec![1.0, 3.0, 1.0], middle);
    }

    /// Row PF7037 (t2 1239T): weights `(2w, w, 2w)`, `w = 2^-1062`, at `h = 1 + 2^-13`: the
    /// stored middle `w h` is half a subnormal unit low, the curve `2^-13 / 3` at its middle.
    #[test]
    fn a_curve_of_subnormal_weights_off_the_plane_is_not_on_it() {
        let w = f64::from_bits(1 << 12);
        stored_off(1.0 + 1.0 / 8_192.0, vec![2.0 * w, w, 2.0 * w], w);
    }

    /// A block of 10 whose top and front (y = 0) meet in a parabola's arc, its middle control
    /// point 2 out, that is `off` farther out than the front's net at its top; the edge records no
    /// distance, owing a sampled span and a sampled foot, joined. The body, its top and the edge.
    fn bowed_front(off: f64) -> (Brep, FaceId, EdgeId) {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = scx_make::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &mut cx).unwrap();
        let (top, front) = (made.faces.top, made.faces.sides[0]);
        let edge = made
            .body
            .edges()
            .find(|e| e.fins().all(|f| f.face == top || f.face == front))
            .unwrap()
            .id();
        let mut d = made.body.into_draft();
        let quadratic = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        // straight at the bottom, the arc at the top
        let net = vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 10.0],
            [5.0, 0.0, 0.0],
            [5.0, -2.0, 10.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
        ];
        let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(quadratic(), up, Net::new(3, 2, net).unwrap(), None).unwrap();
        d.face_mut(front).unwrap().surface = Surface::Nurbs(Arc::new(net));
        let g = d.edge_mut(edge).unwrap();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            panic!("the block's edge has a curve");
        };
        let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
        let pts = vec![[a.x, a.y, a.z], [5.0, -2.0 - off, 10.0], [b.x, b.y, b.z]];
        g.shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(NurbsCurve::new(quadratic(), pts, None).unwrap())),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let owing = |owed| Basis::Sampled { owed };
        let basis = owing(Owed::TracedSpan).join(owing(Owed::NurbsEdgeFoot));
        assert_eq!(
            basis.owed(),
            Some(Owed::NurbsEdgeFoot),
            "the span's debt is not named"
        );
        let record = |acc| {
            let acc = Accuracy::new(Length::from_mm(acc)).unwrap();
            Some(Arc::new(Recorded { acc, basis }))
        };
        // the writer takes the curve so far off the net; the record then does not say it is
        g.accuracy = record(1e-3);
        for f in [top, front] {
            d.write_pcurves_fitting(
                f,
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
        }
        d.edge_mut(edge).unwrap().accuracy = record(0.0);
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, top, edge)
    }

    /// Row PF7037 (t2 1239T): an edge whose record joins a sampled foot with another debt is kept
    /// by its curve's proved distance from both faces, never by the code, and keeps the record.
    #[test]
    fn an_edge_owing_a_joined_foot_is_kept_by_its_proved_curve_with_its_debt() {
        let (body, top, edge) = bowed_front(0.0);
        let old = body.edge(edge).unwrap();
        assert!(on_its_faces(
            old,
            TOL,
            &mut Budget::unlimited(),
            &Stop::new()
        ));
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let with = [(top, Surface::Plane(level(10.0 - 0.5 * IN)))];
        let given = kept_lines(&body, &with, TOL, &mut Budget::unlimited(), &stop);
        assert!(given.contains_key(&edge));
        let (after, _) = flatten(&body, &with, TOL, &mut cx).unwrap();
        let new = after.edge(edge).unwrap();
        assert_eq!(new.accuracy().unwrap().basis, old.accuracy().unwrap().basis);
        let (EdgeShape::Curve { curve: a, .. }, EdgeShape::Curve { curve: b, .. }) =
            (old.shape(), new.shape())
        else {
            panic!("both have a curve");
        };
        assert_eq!(a, b);

        // the same record on a curve 1.5e-5 off the front's net at its middle, past the zone
        let (body, top, edge) = bowed_front(3e-5);
        let e = body.edge(edge).unwrap();
        assert_eq!(e.accuracy(), old.accuracy());
        let with = [(top, Surface::Plane(level(10.0)))];
        assert!(kept_lines(&body, &with, TOL, &mut Budget::unlimited(), &stop).is_empty());
    }

    /// Row PF8011 (t2 1260F): the block 10 x 10 x 10, its top the net z = 10 + d (1 - (x / 10)^2), level
    /// along x = 0, and the edge there on the net and the side x = 0 exactly, `d` over the plane
    /// z = 10. It records `r`. The body, its top and the edge.
    fn crowned(d: f64, r: Recorded) -> (Brep, FaceId, EdgeId) {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = scx_make::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &mut cx).unwrap();
        let top = made.faces.top;
        let edge = made
            .body
            .edges()
            .find(|e| {
                e.fins().any(|f| f.face == top)
                    && [e.start(), e.end()]
                        .iter()
                        .all(|v| v.point().x.abs() < 1e-9)
            })
            .unwrap()
            .id();
        let faces: Vec<_> = made.body.faces().map(Face::id).collect();
        let mut draft = made.body.into_draft();
        let bow = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = [(0.0, d), (5.0, d), (10.0, 0.0)]
            .into_iter()
            .flat_map(|(x, h)| [[x, 0.0, 10.0 + h], [x, 10.0, 10.0 + h]])
            .collect();
        let net = NurbsSurface::new(bow, along, Net::new(3, 2, net).unwrap(), None).unwrap();
        draft.face_mut(top).unwrap().surface = Surface::Nurbs(Arc::new(net));
        let g = draft.edge_mut(edge).unwrap();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            panic!("the block's edge has a curve");
        };
        let ends = [interval.min(), interval.max()].map(|t| {
            let q = curve.point(t);
            Point3::new(q.x, q.y, 10.0 + d)
        });
        g.shape = EdgeShape::Curve {
            curve: Curve::Line(Line::through(ends[0], ends[1]).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        g.accuracy = Some(Arc::new(r));
        for f in faces {
            draft
                .write_pcurves_fitting(
                    f,
                    &doc,
                    scx_brep::op::Proofs::Prove,
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap();
        }
        (
            draft.finish(&doc).map_err(|u| u.cause).unwrap().0,
            top,
            edge,
        )
    }

    /// Row PF8011 (t2 1260F): an edge exactly on its net and its side, and 1e-6 off the plane the net is put on. What
    /// a turn left of its proof is less than that, so it is stated again to hold for the plane;
    /// where it already does, it stays. Either way it no longer speaks of where the faces meet.
    #[test]
    fn a_length_left_of_a_proof_is_stated_again_for_the_new_surface() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (d, zone) = (1e-6, doc.resolution().zone());
        let unproven = |claim, a: f64| Recorded {
            acc: Accuracy::new(Length::from_mm(a)).unwrap(),
            basis: Basis::Unproven(Cert {
                claim,
                bound: Length::from_mm(a),
                method: scx_num::cert::Method::Interval,
                reads: Reads::NONE,
            }),
        };
        let plane = Surface::Plane(level(10.0));
        for claim in [Claim::CurveOnSurfaces, Claim::CurveToIntersection] {
            for (a, states) in [
                (0.1 * d, TOL),
                (0.9 * d, TOL),
                (1.5 * d, 1.5 * d),
                (8.0 * d, 8.0 * d),
            ] {
                let (body, top, edge) = crowned(d, unproven(claim, a));
                let (f, mut work) = (body.face(top).unwrap(), Budget::unlimited());
                assert!(edges_stay(f, &plane, 0.5 * TOL, zone, &mut work, &stop).unwrap());
                let (out, _) = put_on(&body, &[(top, plane.clone())], &mut cx).unwrap();
                let e = out.edge(edge).unwrap();
                let r = e.accuracy().unwrap();
                assert_eq!(
                    *r,
                    unproven(Claim::CurveOnSurfaces, states),
                    "{claim:?} {a}"
                );
                let gap = scx_brep::need::face_gap(e, 1e-9, 0.0, &mut Budget::unlimited(), &stop);
                let gap = gap.unwrap().unwrap();
                assert!(
                    gap > 0.99 * d && gap <= r.acc.length().mm(),
                    "{claim:?} {a}: {gap}"
                );
            }
        }
        // a zero, and a claim of something else, keep the net
        let end = Claim::EndsAtVertex(scx_num::cert::EdgeEnd::End);
        for r in [unproven(Claim::CurveOnSurfaces, 0.0), unproven(end, d)] {
            let (body, top, _) = crowned(d, r);
            let (f, mut work) = (body.face(top).unwrap(), Budget::unlimited());
            assert!(!edges_stay(f, &plane, 0.5 * TOL, zone, &mut work, &stop).unwrap());
        }
    }

    /// The cylinder of radius `r` about the parallel to z at `(x, 0)`.
    fn upright(x: f64, r: f64) -> Surface {
        let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let r = Length::from_mm(r);
        Surface::Cylinder(scx_surface::Cylinder::new(f, r, Sense::Forward).unwrap())
    }

    /// What a turn leaves of a proof that an edge is within `a` of its faces, and its certificate.
    fn left_length(a: f64) -> (Recorded, Cert) {
        let c = Cert {
            claim: Claim::CurveOnSurfaces,
            bound: Length::from_mm(a),
            method: scx_num::cert::Method::Interval,
            reads: Reads::NONE,
        };
        let left = Recorded {
            acc: Accuracy::new(Length::from_mm(a)).unwrap(),
            basis: Basis::Unproven(c),
        };
        (left, c)
    }

    /// `body` with its edge `edge` on `curve` over [0, 1], recording `r`.
    fn on_curve(body: &Brep, edge: EdgeId, curve: Curve, r: Recorded) -> Brep {
        let doc = Document::default();
        let mut d = body.edit();
        let g = d.edge_mut(edge).unwrap();
        g.shape = EdgeShape::Curve {
            curve,
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        g.accuracy = Some(Arc::new(r));
        for f in body.edge(edge).unwrap().fins() {
            d.write_pcurves_fitting(
                f.face,
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        }
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// Row PF8011 (t2 1264W): the edge (1024, t, h), `h = 2^-41 + 3 2^-48`, and a plane through the
    /// origin whose frame's `z` is (0, 0, 1) and whose `x` leans by 2^-51: the edge is `h` off it along
    /// `z`, and 3 2^-48 off its `x` and `y`. A length of 2^-46 does not hold for the plane, whether the
    /// edge is a line or a NURBS curve; one of 2^-40 does.
    #[test]
    fn a_length_left_of_a_proof_is_read_along_the_planes_own_z() {
        let two = |n: i32| scx_num::fmath::powi(2.0, n);
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let h = two(-41) + 3.0 * two(-48);
        let at = Frame::new(Point3::new(1014.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
        let sizes = [10.0, 1.0, 10.0].map(Length::from_mm);
        let made = scx_make::block(&at, sizes, &mut cx).unwrap();
        let top_right = |e: &Edge<'_>| {
            [e.start(), e.end()].iter().all(|v| {
                let q = v.point();
                (q.x - 1024.0).abs() < 1e-9 && q.z.abs() < 1e-9
            })
        };
        let old = made.body.edges().find(top_right).unwrap();
        let ends = [old.start(), old.end()].map(|v| [1024.0, v.point().y.round(), h]);
        let [a, b] = ends.map(|[x, y, z]| Point3::new(x, y, z));
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsCurve::new(knots, ends.to_vec(), None).unwrap();
        let curves = [
            Curve::Line(Line::through(a, b).unwrap()),
            Curve::Nurbs(Arc::new(net)),
        ];
        let lean = Vec3::new(1.0, 0.0, two(-51));
        let on = Plane::new(Frame::from_axes(Point3::ORIGIN, lean, Vec3::Z).unwrap());
        let on = Surface::Plane(on);
        let tol = Accuracy::new(Length::from_mm(TOL)).unwrap();
        for curve in curves {
            for (a, states) in [(two(-46), TOL), (two(-40), two(-40))] {
                let (left, c) = left_length(a);
                let body = on_curve(&made.body, old.id(), curve.clone(), left);
                let e = body.edge(old.id()).unwrap();
                let mut work = Budget::unlimited();
                let now = stated_again(e, (&left, c), &on, tol, &mut work, &stop).unwrap();
                assert_eq!(now.acc.length(), Length::from_mm(states), "{curve:?} {a}");
                // the poles are paid for before they are read
                if matches!(curve, Curve::Nurbs(_)) {
                    let short = stated_again(e, (&left, c), &on, tol, &mut Budget::new(1), &stop);
                    assert!(matches!(short, Err(Halt::Exhausted(_))));
                }
            }
        }
    }

    /// Row PF8011 (t2 1263B): the edge (2^-44, 0, t) is 2^-44 off the cylinder through the z axis,
    /// near its axis (radius 1) and far from it (radius 1024, where 1024 + 2^-44 rounds to 1024 and
    /// the distance read in plain floating point is zero). A length of a quarter of that does not
    /// hold for the cylinder; one of four times it does.
    #[test]
    fn a_length_left_of_a_proof_is_not_kept_on_a_distance_that_cancels() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = scx_make::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &mut cx).unwrap();
        let upright_edge = |e: &Edge<'_>| {
            [e.start(), e.end()].iter().all(|v| {
                let q = v.point();
                q.x.abs() < 1e-9 && q.y.abs() < 1e-9
            })
        };
        let old = made.body.edges().find(upright_edge).unwrap();
        let edge = old.id();
        let gap = scx_num::fmath::powi(2.0, -44);
        let [from, to] =
            [old.start(), old.end()].map(|v| Point3::new(gap, 0.0, v.point().z.round()));
        let line = Line::through(from, to).unwrap();
        for a in [0.25 * gap, 4.0 * gap] {
            let (left, c) = left_length(a);
            let body = on_curve(&made.body, edge, Curve::Line(line), left);
            let e = body.edge(edge).unwrap();
            for r in [1.0, 1024.0] {
                let (on, mut work) = (upright(-r, r), Budget::unlimited());
                let holds = a > gap;
                assert_eq!(
                    edge_on(e, &on, a, &mut work, &stop).unwrap(),
                    holds,
                    "{r} {a}"
                );
                let tol = Accuracy::new(Length::from_mm(TOL)).unwrap();
                let now = stated_again(e, (&left, c), &on, tol, &mut work, &stop).unwrap();
                let states = if holds { a } else { TOL };
                assert_eq!(now.acc.length(), Length::from_mm(states), "{r} {a}");
            }
        }
    }

    /// Row PF8011 (t2 1263B): at the approximation tolerance too. A line 2^-13 off a cylinder of
    /// radius 2^40, and one 2^-12 off a plane as far out, are not on them, though plain floating
    /// point reads zero for the cylinder; lines on them exactly are.
    #[test]
    fn a_line_off_a_far_surface_is_not_on_it() {
        let (r, off) = (
            scx_num::fmath::powi(2.0, 40),
            scx_num::fmath::powi(2.0, -13),
        );
        let far = Frame::new(Point3::new(r, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let at = |x: f64| Curve::Line(Line::new(Point3::new(x, 0.0, 0.0), Vec3::Z).unwrap());
        let on = |x: f64, s: &Surface| {
            let over = Extent1d::new(0.0, 10.0).unwrap();
            stays_on(
                &at(x),
                over,
                s,
                0.5 * TOL,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        assert!(!on(off, &upright(-r, r)));
        assert!(on(0.0, &upright(-r, r)));
        let plane = Surface::Plane(Plane::new(far));
        assert!(!on(r - 2.0 * off, &plane));
        assert!(on(r, &plane));
    }

    /// Row PF12055: a circle leaning by `t` on the cylinder of its radius `r` is `r (1 - cos t)` off it, at
    /// a quarter turn from its highest point: held to a little more, for a small lean and a wide one. A
    /// budget that runs out on the way to that is said at every grant short of the whole, whatever was
    /// reached by then; and a stop is said for a line on the cylinder, which is on it.
    #[test]
    fn a_search_that_is_halted_says_so_whatever_it_reached() {
        let at = Point3::new(-10.0, 0.0, 0.0);
        let on = upright(-10.0, 10.0);
        let read = |(t, more): (f64, f64), limit: u64| {
            let (s, c) = scx_num::fmath::sin_cos(t);
            let lean = Frame::new(at, Vec3::new(s, 0.0, c), Vec3::X).unwrap();
            let ring = Circle::new(lean, Length::from_mm(10.0), Sense::Forward).unwrap();
            let tol = 10.0 * (1.0 - c) * (1.0 + more);
            let over = Extent1d::new(-1.0, 5.0).unwrap();
            let (ring, stop, mut budget) = (Curve::Circle(ring), Stop::new(), Budget::new(limit));
            let got = stays_within(&ring, over, &on, tol, &mut budget, &stop);
            (got, budget.used())
        };
        for held in [(1e-4, 0.1), (0.3, 0.1), (0.3, 1e-3), (1.0, 1e-6)] {
            let (whole, work) = read(held, u64::MAX);
            assert!(whole.unwrap(), "{held:?}");
            assert!(work > 1, "{held:?}: {work}");
            for grant in 0..work {
                assert!(
                    matches!(read(held, grant).0, Err(Halt::Exhausted(_))),
                    "{held:?}: {grant} of {work}"
                );
            }
        }
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::Z).unwrap());
        let over = Extent1d::new(0.0, 10.0).unwrap();
        let stop = Stop::new();
        let on_it =
            |stop: &Stop| stays_within(&line, over, &on, 0.5 * TOL, &mut Budget::unlimited(), stop);
        assert!(on_it(&stop).unwrap());
        stop.set();
        assert!(matches!(on_it(&stop), Err(Halt::Stopped)));
    }

    #[test]
    fn an_edge_that_records_more_than_the_resolution_is_met_again() {
        for lift in [None, Some(0.0)] {
            assert!(kept(lift, None, [0.0; 2]).is_some());
            // the resolution itself, and less, say no more than none does (row PF8011)
            assert!(kept(lift, Some(1e-6), [0.0; 2]).is_some());
            assert!(kept(lift, Some(1e-5), [0.0; 2]).is_some());
            assert!(kept(lift, Some(1.1e-5), [0.0; 2]).is_none());
        }
    }

    /// t2 1218zf (PF5487): a strip of a cylinder of radius 100, U [0, 1e-4] by V [0, 1e4]. U
    /// is the arc parameter (quarter arcs over `pi r / 2`, rational, `2 sqrt 2 / pi` radians
    /// per unit of U over r at an arc's start), so the strip is about 9e-7 radians round and
    /// sags `100 (1 - cos 4.5e-7)`, about 1e-11: the grid's nine points lie in a slab far
    /// inside the `2e-5` of acc 1e-5. A floating triple product read a quartet of them 2.2e-5
    /// wide (a false Curved witness); its bound does not. The positive control: the same
    /// cylinder over U [0, 1], about 0.009 radians round, sags about 1e-3 and is proved
    /// curved.
    #[test]
    fn a_thin_strip_of_a_long_cylinder_is_not_proved_curved() {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let cyl =
            scx_surface::Cylinder::new(frame, Length::from_mm(100.0), Sense::Forward).unwrap();
        let s = Surface::Cylinder(cyl);
        let acc = Accuracy::new(Length::from_mm(1e-5)).unwrap();
        let strip = Extent2d::from_bounds(0.0, 0.0, 1e-4, 1e4).unwrap();
        assert!(!spans_beyond_a_plane(&s, &strip, acc));
        let wide = Extent2d::from_bounds(0.0, 0.0, 1.0, 1e4).unwrap();
        assert!(spans_beyond_a_plane(&s, &wide, acc));
    }

    /// t2 1218zr (PF5487): a strip near the origin of a cylinder of radius 3e11 whose axis is
    /// 3e11 away (frame origin (-1.8e11, -2.4e11, 0), x (0.6, 0.8, 0), so U = 0 is the origin),
    /// U [0, 2] by V [0, 20], acc 1e-5. Its second derivative in U is below 1.12 / r, so the
    /// strip is within `(1.12 / r) 2^2 / 8`, under 1.9e-12, of one plane. Its points evaluated
    /// in floating point have lost some 1e-5 to the cancellation of the origin against `r D(u)`:
    /// read from the returned coordinates, a quartet of them was 3.36e-5 wide against a slab
    /// of 2.0e-5 (a false Curved witness). Enclosed from the cylinder's own inputs, no quartet
    /// is proved wider: not Curved.
    #[test]
    fn a_strip_of_a_cylinder_far_from_its_axis_is_not_proved_curved() {
        let frame = Frame::new(
            Point3::new(-1.8e11, -2.4e11, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(3.0, 4.0, 0.0),
        )
        .unwrap();
        let cyl = scx_surface::Cylinder::new(frame, Length::from_mm(3e11), Sense::Forward).unwrap();
        let s = Surface::Cylinder(cyl);
        let acc = Accuracy::new(Length::from_mm(1e-5)).unwrap();
        let strip = Extent2d::from_bounds(0.0, 0.0, 2.0, 20.0).unwrap();
        assert!(!spans_beyond_a_plane(&s, &strip, acc));
    }

    /// The spacing of the doubles from 1/2 to 1, 2^-53.
    const STEP: f64 = 0.5 * f64::EPSILON;

    /// The far side of [`wall`]'s loop in uv.
    #[derive(Debug, Clone, Copy)]
    struct Far {
        /// The knot the net turns at, from 1/2 to 1.
        knot: f64,
        /// Where the side's ends are, in steps of 2^-53 past the knot.
        to: f64,
        /// How far the side bows out past its ends, in the same steps.
        bow: f64,
        /// The weights of its two ends where it is a rational line, which has no bow.
        weights: Option<[f64; 2]>,
    }

    impl Far {
        /// A side straight across at the knot 1/2.
        const AT_HALF: Self = Self {
            knot: 0.5,
            to: 0.0,
            bow: 0.0,
            weights: None,
        };
    }

    /// A prism over `z` 0..20 whose wall from `(0, 10)` is put on the degree-one net through
    /// `(0, 10)`, `(100, 10)`, `(164, 74)` and `(200, 110)`, the turn at the knot of `far` and
    /// the next knot 64 steps of 2^-53 on. The wall ends where the net is at `far.to`. Its loop
    /// is written in uv by hand, round `u` 0 to there and `v` 0..1, its far side a line, as
    /// the walls of PF6447 have it, or bowed out by a parabola, or a rational line. The edges in space are the prism's own: the uses record how
    /// far the loop may stand off them, 4 mm where it goes past the knot and 8 mm where a
    /// rational line runs along the edge at another speed. `reversed` has both parameters run
    /// the other way.
    fn wall(far: Far, reversed: bool) -> (Brep, FaceId) {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        // the net rises 1 mm in x and in y a step past the knot
        let end = Point2::new(100.0 + far.to, 10.0 + far.to);
        let to = far.knot + far.to * STEP;
        let corners = [
            Point2::new(0.0, 10.0),
            end,
            Point2::new(end.x, 40.0),
            Point2::new(0.0, 40.0),
        ];
        let sides = (0..4)
            .map(|k| Segment::line(corners[k], corners[(k + 1) % 4]))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
        let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx).unwrap();
        let near = |p: Point3, q: Point2| (p.x - q.x).abs().max((p.y - q.y).abs()) < 1e-9;
        let on_wall = |p: Point3| near(p, corners[0]) || near(p, end);
        let front = made
            .body
            .faces()
            .find(|f| {
                f.uses().all(|u| {
                    let e = made.body.edge(u.record().edge).unwrap();
                    on_wall(e.start().point()) && on_wall(e.end().point())
                })
            })
            .unwrap()
            .id();
        let turn = |x: f64| if reversed { 1.0 - x } else { x };
        let mut us = [0.0, 0.0, far.knot, far.knot + 64.0 * STEP, 1.0, 1.0]
            .map(turn)
            .to_vec();
        let mut rows = [[0.0, 10.0], [100.0, 10.0], [164.0, 74.0], [200.0, 110.0]];
        let mut zs = [0.0, 20.0];
        if reversed {
            us.reverse();
            rows.reverse();
            zs.reverse();
        }
        let pts = rows.iter().flat_map(|[x, y]| zs.map(|z| [*x, *y, z]));
        let net = NurbsSurface::new(
            KnotVector::new(1, us).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(4, 2, pts.collect()).unwrap(),
            None,
        )
        .unwrap();
        let at = |p: Point3| {
            let u = if p.x < 50.0 { 0.0 } else { to };
            let v = if p.z < 10.0 { 0.0 } else { 1.0 };
            [turn(u), turn(v)]
        };
        let ends: BTreeMap<EdgeId, (Extent1d, [[f64; 2]; 2])> = made
            .body
            .edges()
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve { interval, .. } => {
                    let ends = [e.start(), e.end()].map(|v| at(v.point()));
                    Some((e.id(), (*interval, ends)))
                }
                EdgeShape::Collapsed => None,
            })
            .collect();
        let mut d = made.body.into_draft();
        let f = d.face_mut(front).unwrap();
        f.surface = Surface::Nurbs(Arc::new(net));
        for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
            let (interval, [a, b]) = ends[&u.edge];
            let (t0, t1) = (interval.min(), interval.max());
            let at_far = a[0] == b[0] && a[0] == turn(to);
            let nurbs = |c| Curve2::Nurbs(Arc::new(c));
            let curve = if let Some(w) = far.weights.filter(|_| at_far) {
                let knots = KnotVector::new(1, vec![t0, t0, t1, t1]).unwrap();
                nurbs(NurbsCurve::new(knots, vec![a, b], Some(w.to_vec())).unwrap())
            } else if at_far && far.bow == 0.0 {
                let along = (b[1] - a[1]) / (t1 - t0);
                let start = Point2::new(a[0], a[1] - t0 * along);
                Curve2::Line(Line2::new(start, Vec2::new(0.0, along)).unwrap())
            } else {
                let mid = if at_far {
                    turn(to + 2.0 * far.bow * STEP)
                } else {
                    0.5 * (a[0] + b[0])
                };
                let pts = vec![a, [mid, 0.5 * (a[1] + b[1])], b];
                let knots = KnotVector::new(2, vec![t0, t0, t0, t1, t1, t1]).unwrap();
                nurbs(NurbsCurve::new(knots, pts, None).unwrap())
            };
            u.geom = UseGeom::Pcurve { curve, interval };
            let off = if far.weights.is_some() { 8.0 } else { 4.0 };
            if far.to > 0.0 || far.bow > 0.0 || far.weights.is_some() {
                u.bound = Some(Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(off)).unwrap(),
                    basis: Basis::Measured,
                }));
            }
        }
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, front)
    }

    /// The far side of the patch of [`wall`]'s face proved flat within 1e-10 mm, in steps of
    /// 2^-53 past the knot, and that of the face's uv box.
    fn reach(side: Far, reversed: bool) -> (Option<f64>, f64) {
        let (body, face) = wall(side, reversed);
        let far = |b: Extent2d| {
            let past = if reversed {
                (1.0 - side.knot) - b.x_min()
            } else {
                b.x_max() - side.knot
            };
            past / STEP
        };
        let acc = Accuracy::new(Length::from_mm(1e-10)).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = proved_patch(&body, face, acc, &mut budget, &stop).unwrap();
        (
            got.map(far),
            far(body.face(face).unwrap().uv_box().unwrap()),
        )
    }

    /// t2 1222oJ (PF6447): a face that ends on the knot its surface turns at has a uv box
    /// past the knot, by the outward rounding of its loop alone. Its pcurves prove it stops
    /// there, so its patch does.
    #[test]
    fn a_box_padded_past_a_knot_stops_at_the_knot_its_loop_stops_at() {
        for reversed in [false, true] {
            let (patch, padded) = reach(Far::AT_HALF, reversed);
            assert!(padded > 0.0, "{reversed}: the box is padded, {padded}");
            assert_eq!(patch, Some(0.0), "{reversed}");
        }
    }

    /// t2 1222oJ (PF6447): a face that runs two steps of 2^-53 past the same knot, at its ends
    /// or only where its side bows out between them, is 2 mm off the wall's plane there. The
    /// box is kept whole, so no patch of it is proved flat.
    #[test]
    fn a_face_past_a_knot_keeps_the_part_past_it() {
        for reversed in [false, true] {
            let ends = Far {
                to: 2.0,
                ..Far::AT_HALF
            };
            let between = Far {
                bow: 2.0,
                ..Far::AT_HALF
            };
            for far in [ends, between] {
                let what = format!("{reversed} {far:?}");
                let (body, face) = wall(far, reversed);
                let past = 0.5 + 2.0 * STEP;
                let u = if reversed { 1.0 - past } else { past };
                let p = body
                    .face(face)
                    .unwrap()
                    .surface()
                    .point(Point2::new(u, 0.0));
                assert_eq!((p.x, p.y), (102.0, 12.0), "{what}");
                assert_eq!(reach(far, reversed).0, None, "{what}");
                assert_whole(&body, face, &what);
            }
        }
    }

    /// Asserts that no side of the uv box of `face`, a net, is moved.
    fn assert_whole(body: &Brep, face: FaceId, what: &str) {
        let f = body.face(face).unwrap();
        let Surface::Nurbs(n) = f.surface() else {
            unreachable!("the wall is a net");
        };
        let whole = f.uv_box().unwrap();
        assert_eq!(trimmed(f, n, &whole), whole, "{what}");
    }

    /// t2 1222sC (PF6447): a rational side whose control points are both on the knot k = 0.6
    /// (the double, 2^-53/5 under 3/5) with weights 5 and 1. Its first homogeneous point is
    /// `5 k` rounded, 3, so the side starts at 3/5: past the knot by a fifth of a step, 0.2 mm
    /// in x and in y on the net. The box is kept whole.
    #[test]
    fn a_rational_side_that_crosses_the_knot_its_points_are_on_keeps_the_box() {
        let knot = 0.6;
        assert_eq!(5.0 * knot, 3.0);
        for reversed in [false, true] {
            for weights in [[5.0, 1.0], [1.0, 5.0]] {
                let far = Far {
                    knot,
                    weights: Some(weights),
                    ..Far::AT_HALF
                };
                let what = format!("{reversed} {far:?}");
                let (body, face) = wall(far, reversed);
                assert_eq!(reach(far, reversed).0, None, "{what}");
                assert_whole(&body, face, &what);
            }
        }
    }

    /// The same side with weights 4 and 1: `4 k` is a double, so the side is on the knot all
    /// along, and the patch stops there though the box is padded past it.
    #[test]
    fn a_rational_side_exactly_on_a_knot_stops_the_patch_there() {
        for reversed in [false, true] {
            for weights in [[4.0, 1.0], [1.0, 4.0]] {
                let far = Far {
                    knot: 0.6,
                    weights: Some(weights),
                    ..Far::AT_HALF
                };
                let (patch, padded) = reach(far, reversed);
                assert!(
                    padded > 0.0,
                    "{reversed} {far:?}: the box is padded, {padded}"
                );
                assert_eq!(patch, Some(0.0), "{reversed} {far:?}");
            }
        }
    }

    /// Row `PF6060`: the box of a face all round a net that repeats is put on the turn between the
    /// net's knots, a rounding past it at either end or on another copy; a shorter box, on any copy,
    /// is as given. A net with no period is cut to its ends.
    #[test]
    fn a_whole_turn_s_box_is_the_nets_own_turn() {
        use scx_num::frame::{Frame, Sense};
        let rod =
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let turn = core::f64::consts::TAU;
        let bounds = |a: f64, b: f64| Extent2d::from_bounds(a, 0.0, b, 1.0).unwrap();
        let open = rod.to_nurbs(&bounds(0.0, turn)).unwrap();
        let round = Surface::from(open.clone().with_period(ParamAxis::U).unwrap());
        for (a, b) in [
            (0.0, turn),
            (-1e-15, turn + 2e-15),
            (0.5, 0.5 + turn + 1e-9),
        ] {
            assert_eq!(clipped(&round, bounds(a, b)), Some(bounds(0.0, turn)));
        }
        for (a, b) in [(-1.0, 1.0), (turn, turn + 3.0)] {
            assert_eq!(clipped(&round, bounds(a, b)), Some(bounds(a, b)));
        }
        let cut = clipped(&Surface::from(open), bounds(-1.0, 1.0));
        assert_eq!(cut, Some(bounds(0.0, 1.0)));
    }
}
