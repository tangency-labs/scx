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

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Face, FaceId, FitCause, PcurveWriteError, UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2, CurveError, Line};
use scx_local::{LocalDefect, LocalError, LocalRefusal, ReplaceUnsupported};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::domain::ParamDomain;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::predicates::orient3d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    Definition, Plane, RecognizeKinds, Recognized, Surface, SurfaceError, recognize,
    recognize_kinds,
};

use crate::{Corner, CornerRoute, InsertError, Plan, SetbackWhy};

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

impl From<Halt> for crate::PlanError {
    fn from(h: Halt) -> Self {
        match h {
            Halt::Exhausted(e) => e.into(),
            Halt::Stopped => scx_num::budget::Stopped.into(),
        }
    }
}

/// The plane `face`'s surface is: a plane as it is, or a NURBS surface proved within `acc`
/// of one over the face's uv box (clipped to the surface's own domain) by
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
    let Some(over) = patch(f) else {
        return Ok(None);
    };
    plane_over(s, &over, acc, budget, stop)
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
    match (s, patch(f)) {
        (Surface::Plane(p), _) => Ok(Some((*p, Length::ZERO))),
        (Surface::Nurbs(_), Some(over)) => plane_bound_over(s, &over, acc, budget, stop),
        _ => Ok(None),
    }
}

/// The unit natural normal (`S_u x S_v`) of the plane `face`'s surface is exactly, over the face
/// and past it: a plane, or a polynomial net all of whose control points lie in the plane of three
/// of its corners, compared exactly ([`orient3d`]). `None` for any other, one within a tolerance of
/// a plane ([`proved_plane`]) among them: that says nothing of the net past the face's uv box.
///
/// The corners give the plane, not its side: a regular patch can turn past a half turn between
/// them, `(1 + v)(1 - u^2, 2 u, 0)` over `u` in `[-2, 2]` (t2's review 1222zB). The side is the
/// one [`natural_side`] proves over the face's uv box; `None` where it proves none.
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
    let Some(over) = f.uv_box().and_then(|b| clipped(s, b)) else {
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

/// `face`'s surface as what it is over the face: a NURBS surface proved within `tol` of a
/// plane, cylinder or cone over the face's uv box ([`scx_surface::recognize`]'s certificate,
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
    let (Some(over), Some(acc)) = (
        f.uv_box().and_then(|b| clipped(s, b)),
        Accuracy::new(Length::from_mm(tol)),
    ) else {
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

/// The plane `face`'s whole surface is, past the face too: a plane as it is, or a NURBS
/// surface proved within `tol` of one over its whole domain (the pin's `is_planar` on the
/// surface). For a step that uses the surface past the face. `None` for any other surface, a
/// net that leaves the plane past the face included.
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
) -> Result<Option<Plane>, Halt> {
    match body.face(face).map(Face::surface) {
        Some(Surface::Plane(p)) => Ok(Some(*p)),
        Some(s @ Surface::Nurbs(n)) => match Accuracy::new(Length::from_mm(tol)) {
            Some(acc) => plane_over(s, &n.domain(), acc, budget, stop),
            None => Ok(None),
        },
        _ => Ok(None),
    }
}

/// The patch of `f`'s surface [`proved_plane`] proves: the face's uv box clipped to the
/// surface's own domain. `None` where there is no box, or nothing is left of it.
pub(crate) fn patch(f: Face<'_>) -> Option<Extent2d> {
    f.uv_box().and_then(|b| clipped(f.surface(), b))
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
    let (Surface::Nurbs(n), Some(over)) = (s, patch(f)) else {
        return Ok(None);
    };
    let over = trimmed(f, n, &over);
    Ok(plane_over(s, &over, acc, budget, stop)?.map(|_| over))
}

/// `over`, the uv box of `f` on its net `n`, with each side put on the last knot inside it
/// where every pcurve of the face's loops is proved on the near side of that knot
/// ([`stays`]): the face lies within its outer loop, so nothing of it is left out.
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
        let on = |k: f64, above: bool| f.uses().all(|u| stays(u.geom(), axis, k, above));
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

/// Whether the whole of a use's image in uv is proved at `knot` or on one side of it along
/// `axis`: `above` it or below. A line is read at its two ends and a NURBS curve by its
/// control points (it lies in their hull), on the stored numbers with no rounding
/// ([`Expansion`]); any other kind by its enclosure.
///
/// A rational curve is `sum N_i q_i / sum N_i w_i` of its stored homogeneous points `q_i`, so
/// with positive weights it stays where every `q_i - knot w_i` does. Its points `P_i` do not
/// tell: `q_i = P_i w_i` and `P_i = q_i / w_i` are rounded, and a curve whose points are all
/// on the knot can cross it.
fn stays(geom: &UseGeom, axis: ParamAxis, knot: f64, above: bool) -> bool {
    let along = |x: f64, y: f64| match axis {
        ParamAxis::U => x,
        ParamAxis::V => y,
    };
    let side = |s: i32| if above { s >= 0 } else { s <= 0 };
    let near = |x: &Expansion| side(x.sub(&Expansion::of(knot)).sign());
    let (curve, over) = match geom {
        UseGeom::Point(p) => return near(&Expansion::of(along(p.x, p.y))),
        UseGeom::Pcurve { curve, interval } => (curve, *interval),
    };
    match curve {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            let (o, d) = (
                Expansion::of(along(o.x, o.y)),
                Expansion::of(along(d.x, d.y)),
            );
            [over.min(), over.max()]
                .iter()
                .all(|t| near(&o.add(&d.mul(&Expansion::of(*t)))))
        }
        Curve2::Nurbs(c)
            if c.domain().min() <= over.min()
                && over.max() <= c.domain().max()
                && c.weights().is_none_or(|w| w.iter().all(|w| *w > 0.0)) =>
        {
            match c.weighted_points().zip(c.weights()) {
                None => c
                    .points()
                    .iter()
                    .all(|p| near(&Expansion::of(along(p[0], p[1])))),
                Some((q, w)) => q.iter().zip(w).all(|(q, w)| {
                    let on = Expansion::of(knot).mul(&Expansion::of(*w));
                    side(Expansion::of(along(q[0], q[1])).sub(&on).sign())
                }),
            }
        }
        _ => {
            let p = curve.enclose_over(over.min(), over.max());
            let x = match axis {
                ParamAxis::U => p.x,
                ParamAxis::V => p.y,
            };
            if above { x.lo >= knot } else { x.hi <= knot }
        }
    }
}

/// `b` clipped to `s`'s own domain where that is bounded; `None` where nothing is left.
fn clipped(s: &Surface, b: Extent2d) -> Option<Extent2d> {
    let dom = s.domain();
    let clip = |lo: f64, hi: f64, d: ParamDomain| match d {
        ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
        _ => (lo, hi),
    };
    let (u0, u1) = clip(b.x_min(), b.x_max(), dom.u);
    let (v0, v1) = clip(b.y_min(), b.y_max(), dom.v);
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
fn plane_bound_over(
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
    match recognize_kinds(s, over, acc, kinds, budget, stop) {
        Ok(Some(r))
            if r.deviation <= acc.length() && r.owed.is_empty() && r.side_reaches_ends() =>
        {
            Ok(Some(r.surface))
        }
        Err(SurfaceError::Exhausted(e)) => Err(Halt::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(Halt::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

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
/// relies on: the face's uv box grown to hold `at`, clipped to the surface's own domain. A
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
        .uv_box()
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
fn cross(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `a . b` enclosed.
fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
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
}

impl Flats {
    /// The plane `face`'s surface is, for `chain`: a plane as it is, or a NURBS surface
    /// proved within the approximation tolerance of one, on the net's own side, over the
    /// face's uv box (clipped to the surface's own domain): the face may be put on it
    /// ([`sided`]). `None` where none is proved.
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
        if !matches!(s, Surface::Nurbs(_)) || !cx.promotes() {
            return Ok(None);
        }
        if let Some((_, p)) = self.read.get(&face) {
            return Ok(*p);
        }
        let Some(acc) = Accuracy::new(cx.doc.resolution().approx()) else {
            return Ok(None);
        };
        let p = match patch(f) {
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
        self.planes_of(body, faces_at_ends(body, edges), with, budget, cx)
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
        let Some(p) = self.plane(body, face, 0, budget, cx)? else {
            return Ok(None);
        };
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
        Ok(net())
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

    /// The cylinder or sphere the NURBS face `face` is put on (row `PF7233`): proved within the
    /// approximation tolerance of one over the face's uv box ([`scx_surface::recognize`]'s
    /// certificate, its side proved all over: [`sided`]), its frame turned to the face's own seam and pole
    /// ([`turned_to`]), every edge of the face a line or circle proved to stay on it
    /// ([`stays_on`]) and recording no accuracy, so the face is put there without tracing an
    /// edge again. `None` where any of it is not proved, and with promotion disabled.
    ///
    /// perf: a recognition per NURBS face at the ends of rounds put on planes, beside a turn of
    /// two nets on it, or beside a closed rim whose blend leaves its face.
    fn wall(
        body: &Brep,
        face: FaceId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Surface>, InsertError> {
        let Some(f) = body
            .face(face)
            .filter(|f| cx.promotes() && matches!(f.surface(), Surface::Nurbs(_)))
        else {
            return Ok(None);
        };
        budget.charge(1)?;
        let res = cx.doc.resolution().approx();
        let tol = res.mm();
        let (Some(over), Some(acc)) = (patch(f), Accuracy::new(res)) else {
            return Ok(None);
        };
        let kinds = RecognizeKinds::UpToCylinder;
        let Some(s @ (Surface::Cylinder(_) | Surface::Sphere(_))) =
            sided(f.surface(), &over, acc, kinds, budget, cx.stop)?
        else {
            return Ok(None);
        };
        let Some(s) = turned_to(body, face, &s) else {
            return Ok(None);
        };
        let stays = f.uses().all(|u| {
            body.edge(u.record().edge).is_some_and(|e| {
                e.accuracy().is_none()
                    && match (e.shape(), &s) {
                        (EdgeShape::Curve { curve, interval }, _) => {
                            stays_on(curve, *interval, &s, 0.5 * tol)
                        }
                        // the pole, which the frame was turned to
                        (EdgeShape::Collapsed, Surface::Sphere(b)) => {
                            let d = e.start().point() - b.frame().origin();
                            (d.length() - b.radius().mm()).abs() <= 0.5 * tol
                        }
                        (EdgeShape::Collapsed, _) => false,
                    }
            })
        });
        Ok(stays.then_some(s))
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

/// The cylinder or sphere `s`, the same points, its frame turned so its seam is the seam edge
/// `face` has (used by it twice) and, on a sphere, its axis runs through the pole the face has
/// (its collapsed edge): a net's recognized frame starts anywhere round its axis, and a face
/// put on it would cross that seam away from its own edge. As it is where the face has none.
/// `None` for another kind, or a frame that cannot be made.
fn turned_to(body: &Brep, face: FaceId, s: &Surface) -> Option<Surface> {
    let (frame, radius) = match s {
        Surface::Cylinder(c) => (c.frame(), c.radius()),
        Surface::Sphere(b) => (b.frame(), b.radius()),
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

/// The faces of `edges`.
fn faces_beside(body: &Brep, edges: &BTreeSet<EdgeId>) -> BTreeSet<FaceId> {
    edges
        .iter()
        .filter_map(|e| body.edge(*e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect()
}

/// The faces at the ends of `edges`.
fn faces_at_ends(body: &Brep, edges: &BTreeSet<EdgeId>) -> BTreeSet<FaceId> {
    edges
        .iter()
        .filter_map(|e| body.edge(*e))
        .flat_map(|e| [e.start(), e.end()])
        .flat_map(|v| v.edges().collect::<Vec<_>>())
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect()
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

/// NURBS faces to put on their planes, cylinders and spheres, and the corner they are asked for by.
pub(crate) struct CornerFlats {
    /// The first corner whose faces are among them, in the plan's order.
    pub vertex: VertexId,
    /// Whether a turn of two net rounds that builds on its nets
    /// ([`crate::corner::turns_on_nets`]), or a convex N x N corner ([`convex_on_planes`], row
    /// `PF6552`), is among the corners whose faces these are: the planes replace that route, and
    /// it is not tried after them.
    pub replaces: bool,
    /// Each face with its surface.
    pub with: OnPlanes,
}

/// The NURBS faces, each with its plane, at the corners of `plan` that `routes` send to the
/// setback as `NotPlanar` or refuse as a turn ([`flattens`]), or turn on two nets
/// ([`crate::corner::turns_on_nets`]), or that are convex N x N ([`convex_on_planes`]), or whose
/// crowded end the free cap would close on its nets ([`crate::free_cap::crowded_nets`], row
/// `PF6955`), where every round at the corner is a line edge between planes once its NURBS curve is read as a line ([`line_of`]) and its NURBS faces as planes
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
    let mut with: BTreeMap<FaceId, Plane> = BTreeMap::new();
    let mut edges = BTreeSet::new();
    let mut walls: BTreeMap<FaceId, Surface> = BTreeMap::new();
    for (corner, (_, route)) in plan.corners().iter().zip(routes) {
        // a corner with a route of its own on its nets, which the planes replace
        let replaces = convex_on_planes(body, plan, corner, route)
            || crate::corner::turns_on_nets(body, plan, asks, corner, route);
        // a crowded end is its caller's to leave to the planes (row `PF6955`)
        if !replaces && !flattens(route) && !crate::free_cap::crowded_nets(body, corner) {
            // row PF7233: a turn of two nets on one curved wall that is a cylinder
            if let Some(shared) = crate::turn::nets_on_a_wall(body, plan, corner)
                && let Some(s) = Flats::wall(body, shared, budget, cx)?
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
    // the sphere it is the analytic rim. Other walls keep the traced sheet (row PF6115)
    let rim = leaving_rim(body, plan);
    for face in faces_beside(body, &rim) {
        if let Some(s @ Surface::Sphere(_)) = Flats::wall(body, face, budget, cx)? {
            walls.insert(face, s);
            edges.extend(rim.iter().copied());
            if let Some(e) = rim.first().and_then(|e| body.edge(*e)) {
                from.push((e.start().id(), true));
            }
        }
    }
    if !with.is_empty() || !walls.is_empty() {
        flats.at_ends(body, &edges, &mut with, budget, cx)?;
        for face in faces_at_ends(body, &edges) {
            if !with.contains_key(&face)
                && !walls.contains_key(&face)
                && let Some(s) = Flats::wall(body, face, budget, cx)?
            {
                walls.insert(face, s);
            }
        }
    }
    // a rim's blend runs over the plate's sides and to their far edges, each read by the crease
    // trim: the planes beside the rim's faces and beside the faces its rails leave onto
    if !rim.is_empty() && !walls.is_empty() {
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
    let mut on = surfaces(with);
    on.extend(walls);
    on.sort_by_key(|(f, _)| *f);
    Ok(from.first().map(|&(vertex, _)| CornerFlats {
        vertex,
        replaces: from.iter().any(|&(_, replaces)| replaces),
        with: on,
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
    let given = kept_lines(on, with, tol);
    let mut done = scx_local::replace_faces_given(on, with, given, cx)?;
    if let Some(first) = first {
        done.changes = first.then(done.changes, &done.body, |o| o);
    }
    for (face, _) in with {
        let moved = crate::crease::moved(body, &done.body, *face, tol);
        let mut edges = body
            .face(*face)
            .into_iter()
            .flat_map(|f| f.uses().map(|u| u.record().edge).collect::<Vec<_>>());
        if let Some(edge) = edges.find(|e| moved || !edge_stays(body, &done.body, *e, tol)) {
            return Err(ReplaceUnsupported::EdgeMoves { edge }.into());
        }
    }
    Ok((done.body, done.changes))
}

/// `body` with each face of `walls` on the cylinder or sphere [`Flats::wall`] proved it, and the
/// edit's changes. Every edge of such a face is proved to stay on it, so none is met again: the
/// surface is changed and the face's pcurves are written again from its edges, which with every
/// vertex stay as they are.
///
/// # Errors
///
/// [`LocalError::Stopped`] where the call is stopped, the budget's where a fit runs out of it,
/// and the writer's or the finish's own cause where a pcurve is not written or the body does
/// not finish.
fn put_on(
    body: &Brep,
    walls: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<(Brep, Changes), LocalError> {
    let mut budget = cx.budget();
    let mut d = body.edit();
    for (face, s) in walls {
        d.face_mut(*face)
            .ok_or(LocalRefusal::NoFace(*face))?
            .surface = s.clone();
        d.write_pcurves_fitting(*face, cx.doc, cx.settings.proofs, &mut budget, cx.stop)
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

/// The lines and circles of the edges between a face of `with` and a face left on another kind
/// than a plane, where the curve is still on the new plane: taken as they are instead of traced
/// again ([`flatten`], and the crease trim's own replacement). A circle (a post's top rim
/// beside its wall, row `PF7233`) traced again is not the curve it was, which [`edge_stays`]
/// refuses; it is kept where all of it is within `tol / 2` of the plane ([`stays_on`]). A trace
/// of such a line has thousands of control points, and every later step reads them all. Where the line is the net's own side, the plane is off it by rounding:
/// the two may cross partway along it, and a trace ends there, short of the edge's end.
///
/// Every distance is proved over the whole edge, none is read at samples. The curve is in the
/// hull of its control points, which are all within `tol / 2` of the line through its ends
/// ([`line_of`]); a line's own curve is kept. Both the line's ends are within `tol / 2` of the
/// plane, so all of it between them is. The edge records no accuracy, so its old curve was
/// within the body's resolution of the net, and the pcurve writer bounds the line's own
/// distance to the net when it fits it there, as for any edge.
pub(crate) fn kept_lines(
    body: &Brep,
    with: &[(FaceId, Surface)],
    tol: f64,
) -> BTreeMap<EdgeId, Curve> {
    let on: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
    let mut given = BTreeMap::new();
    for &face in on.keys() {
        let Some(f) = body.face(face) else {
            continue;
        };
        for u in f.uses() {
            let id = u.record().edge;
            let Some(e) = body.edge(id).filter(|e| e.accuracy().is_none()) else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            // two planes meet in their line again; beside any other surface the curve the edge
            // has is taken
            let takes = e.fins().any(|x| {
                !on.contains_key(&x.face)
                    && body
                        .face(x.face)
                        .is_some_and(|g| !matches!(g.surface(), Surface::Plane(_)))
            });
            if !takes {
                continue;
            }
            let read = match curve {
                Curve::Circle(_) => Some(curve.clone()),
                _ => line_of(curve, *interval, 0.5 * tol).and_then(|(a, dir)| match curve {
                    Curve::Line(_) => Some(curve.clone()),
                    _ => Line::new(a, dir).ok().map(Curve::Line),
                }),
            };
            // the old curve's own ends decide: it is within half the tolerance of its line
            let stays = |s: &Surface| match (curve, s) {
                (Curve::Line(_) | Curve::Circle(_), _) => stays_on(curve, *interval, s, 0.5 * tol),
                (_, Surface::Plane(p)) => {
                    let z: Vec3 = p.frame().z().into();
                    [interval.min(), interval.max()]
                        .into_iter()
                        .all(|t| (curve.point(t) - p.frame().origin()).dot(z).abs() <= 0.5 * tol)
                }
                _ => false,
            };
            if let Some(read) = read
                && e.fins().filter_map(|x| on.get(&x.face)).all(|s| stays(s))
            {
                given.insert(id, read);
            }
        }
    }
    given
}

/// Whether the line or circle `curve`, over `over`, is proved within `tol` of the plane,
/// cylinder or sphere `s` all along (row `PF7233`), in closed form: a line where both its ends are
/// (their heights over a plane; on a cylinder both ends off its axis by its radius, on one
/// ruling), a circle by its centre, tilt and radius (on a sphere by its axis' distance from the
/// centre, its height and radius). `false` for any other pair.
fn stays_on(curve: &Curve, over: Extent1d, s: &Surface, tol: f64) -> bool {
    match (curve, s) {
        (Curve::Line(_), Surface::Plane(p)) => {
            let z: Vec3 = p.frame().z().into();
            [over.min(), over.max()]
                .into_iter()
                .all(|t| (curve.point(t) - p.frame().origin()).dot(z).abs() <= tol)
        }
        (Curve::Circle(c), Surface::Plane(p)) => {
            // the farthest point of the whole circle from the plane
            let z: Vec3 = p.frame().z().into();
            let tilt = c.frame().z().as_vec().cross(z).length();
            let lift = (c.frame().origin() - p.frame().origin()).dot(z).abs();
            lift + c.radius().mm() * tilt <= tol
        }
        (Curve::Line(_), Surface::Cylinder(cy)) => {
            // the two ends' vectors off the axis: near each other and of the radius' length,
            // so every point between them is as near the ruling through the first
            let z: Vec3 = cy.frame().z().into();
            let off = |t: f64| {
                let d = curve.point(t) - cy.frame().origin();
                d - z * d.dot(z)
            };
            let (a, b) = (off(over.min()), off(over.max()));
            (a.length() - cy.radius().mm()).abs() + (a - b).length() <= tol
        }
        (Curve::Circle(c), Surface::Cylinder(cy)) => {
            // each point is off the cylinder by no more than the centre is off the axis, the
            // radii differ, and the tilt shortens the circle across the axis
            let z: Vec3 = cy.frame().z().into();
            let d = c.frame().origin() - cy.frame().origin();
            let tilt = c.frame().z().as_vec().cross(z).length();
            (d - z * d.dot(z)).length()
                + (c.radius().mm() - cy.radius().mm()).abs()
                + c.radius().mm() * tilt * tilt
                <= tol
        }
        (Curve::Circle(c), Surface::Sphere(b)) => {
            // a point is off the centre by the hypotenuse of the circle's radius and height,
            // give or take how far the circle's axis passes the centre
            let n: Vec3 = c.frame().z().into();
            let d = c.frame().origin() - b.frame().origin();
            let h = d.dot(n);
            let aside = (d - n * h).length();
            let r = c.radius().mm();
            ((r * r + h * h).sqrt() - b.radius().mm()).abs() + aside <= tol
        }
        _ => false,
    }
}

/// Whether `a` and `b` are one circle over one arc: starts, turns apart or not, and lengths
/// within `tol` along it. A kept circle's ends are read again from the vertices, so its
/// interval may round differently or start a turn on.
fn same_arc(a: &EdgeShape, b: &EdgeShape, tol: f64) -> bool {
    let (
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval: i,
        },
        EdgeShape::Curve {
            curve: Curve::Circle(d),
            interval: j,
        },
    ) = (a, b)
    else {
        return false;
    };
    let apart = j.min() - i.min();
    let turns = (apart / core::f64::consts::TAU).round() * core::f64::consts::TAU;
    let r = c.radius().mm();
    c == d && r * (apart - turns).abs() <= tol && r * (j.length() - i.length()).abs() <= tol
}

/// Whether `edge`, its ends within `tol` of where they were, is within `2 tol` of its old
/// curve all along: the same curve, one circle over one arc ([`same_arc`]), or both proved
/// within `tol / 2` of the lines through their ends ([`line_of`]), which are within `tol` of
/// each other as their ends are.
fn edge_stays(before: &Brep, after: &Brep, edge: EdgeId, tol: f64) -> bool {
    let shape = |b: &Brep| b.edge(edge).map(|e| e.shape().clone());
    let line = |s: &EdgeShape| {
        matches!(s, EdgeShape::Curve { curve, interval }
            if line_of(curve, *interval, 0.5 * tol).is_some())
    };
    match (shape(before), shape(after)) {
        (Some(a), Some(b)) => a == b || same_arc(&a, &b, tol) || (line(&a) && line(&b)),
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_curve::Line2;
    use scx_make::Span;
    use scx_num::budget::Stop;
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_planar::{Region, Segment};

    const TOL: f64 = 5e-6;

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
            .map(scx_brep::Edge::id)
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
            // a ball itself, but its pole's products `w P` round apart: not told from the one
            // above, so refused too (row PF7505)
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
        let mut given = kept_lines(&body, &[(top, Surface::Plane(Plane::new(frame)))], TOL);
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

    #[test]
    fn an_edge_that_records_an_accuracy_is_met_again() {
        for lift in [None, Some(0.0)] {
            assert!(kept(lift, None, [0.0; 2]).is_some());
            assert!(kept(lift, Some(1e-5), [0.0; 2]).is_none());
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
        let cyl = scx_surface::Cylinder::new(
            frame,
            Length::from_mm(100.0),
            scx_num::frame::Sense::Forward,
        )
        .unwrap();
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
        let cyl = scx_surface::Cylinder::new(
            frame,
            Length::from_mm(3e11),
            scx_num::frame::Sense::Forward,
        )
        .unwrap();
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
}
