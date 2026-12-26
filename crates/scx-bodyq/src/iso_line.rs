// Written for solidcorex. Apache-2.0.
//! Isoparametric curves of a trimmed face (row KC-6): the curves of its surface along which
//! one parameter is held, each an exact curve, cut to the face by its trims.
//!
//! From SolidCraft's kernel crate at the pin (`crates/kernel/src/iso.rs`), which reads
//! solidcore's records itself today; here the same answers come from scx's own face.
//!
//! | SolidCraft | here |
//! |---|---|
//! | `FaceTrims::clip` / `ranges`: crossings of the line with every pcurve, paired from minus infinity; a pcurve span lying along the line kept (`lies_on`) | [`iso_pieces`]: the line cut where it meets a pcurve and each piece's middle placed by the face's boundary ([`Face::contains_uv`](scx_brep::Face::contains_uv)); a piece along the boundary (placed `Near`) is kept, as `lies_on` keeps it |
//! | `iso_record`: the record surface's line or circle, or its B-spline row; a revolved record and the blend, ball and sweep labels refused | [`iso_pieces`]: the surface's line or circle (its angle from `to_step`), a NURBS surface's row ([`NurbsSurface::iso`](scx_nurbs_surface::NurbsSurface::iso)), a revolution's, extrusion's or blend's exact NURBS image's row (same uv); another procedural surface's fitted net's row, with its distance from the surface |
//! | `iso_curves(body, face, at, along_u)` | [`iso_through`] |
//! | `iso_grid(body, face, count, chord)`: the curves and their points at a chord | [`iso_grid`]: the curves only; points along a curve are display work (the adapter samples them) |
//! | `shared_extent`: faces on the very same surface record spaced together | the same, faces whose surface is equal |
//! | errors as `KernelError::Invalid(String)` | typed refusals: [`OffFace`](BodyqRefusal::OffFace), [`IsoOutside`](BodyqRefusal::IsoOutside), [`IsoCount`](BodyqRefusal::IsoCount), [`Singular`](BodyqRefusal::Singular) |
//!
//! A face's loops lie in one lift of its surface's uv, inside the extent they reach, so every
//! iso line of a closed surface is one line across that extent, cut where it crosses the loops.

use std::sync::Arc;

use scx_brep::{Brep, Face, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::eft::fma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::sin_cos;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, norm3_upper, round_down, round_up};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::{Definition, Procedural, Surface};

use crate::comb::Running;
use crate::error::{BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::face_chart::rectangular_trim;
use crate::reach::{finite, finite_point};
use crate::trimmed_face::{NearPieces, line_spans};
use scx_brep::Entity;

/// Most iso curves each way [`iso_grid`] draws across one face (SolidCraft's
/// `MAX_ISO_COUNT`).
pub const MAX_ISO_COUNT: usize = 100;

/// One piece of an isoparametric curve of a face, inside the face.
#[derive(Debug, Clone, PartialEq)]
pub struct IsoPiece {
    /// The curve: a line, a circle, or a NURBS row. The surface's own where `fit` is `None`.
    pub curve: Curve,
    /// Where the surface has no exact net (a sweep, an offset, an in-volume image, a drafted
    /// wall), the curve is the row of the net fitted to it, and this is how far it lies from the
    /// surface's own line at the same share of `interval` as of `span`, with what that rests on: a certified bound, one
    /// its fit did not bring within its aim ([`Basis::Unproven`]), or for a net fitted without its
    /// proof an estimate that owes it ([`Basis::Deferred`]), which bounds nothing.
    /// [`scx_surface::pcurve_net_proof`] proves that one along the line. `None` for an exact
    /// curve (up to the rounding of the knot insertion).
    pub fit: Option<Recorded>,
    /// The piece's interval of the curve's own parameter, from the start of `span` to its end
    /// (a line's `0..1`, a circle's angles, a row's own parameter: the surface's, or on the net of
    /// a closed fitted surface the same less whole periods).
    pub interval: Extent1d,
    /// The surface parameter that runs along the piece, from its start to its end.
    pub span: Extent1d,
}

/// One curve of an iso grid ([`iso_grid`]).
#[derive(Debug, Clone, PartialEq)]
pub struct IsoGridLine {
    /// Which parameter runs along it.
    pub running: Running,
    /// The parameter held.
    pub fixed: f64,
    /// The piece inside the face.
    pub piece: IsoPiece,
}

/// A face and the extent its loops reach in uv, read once for any number of lines.
struct Trims<'a> {
    face: Face<'a>,
    bounds: Extent2d,
    rectangular: bool,
}

impl<'a> Trims<'a> {
    fn of(body: &'a Brep, id: FaceId) -> Result<Self, BodyqError> {
        let face = body
            .face(id)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(id),
            }))?;
        let bounds = face
            .uv_extent()
            .ok_or(BodyqError::Defect(BodyqDefect::NoUvBox { face: id }))?;
        Ok(Self {
            face,
            bounds,
            rectangular: rectangular_trim(body, id, bounds),
        })
    }

    /// The pieces of the line at `fixed` inside the face, each its curve.
    fn clip(
        &self,
        running: Running,
        fixed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<IsoPiece>, BodyqError> {
        let spans = line_spans(
            self.face,
            self.bounds,
            self.rectangular,
            running,
            fixed,
            NearPieces::Keep,
            budget,
            stop,
        )?;
        let mut out = Vec::new();
        for span in spans {
            match self.face.surface() {
                s @ Surface::Procedural(p) if !has_exact_image(p) => {
                    fitted_rows((s, p, self.face.id()), running, fixed, span, &mut out)?;
                }
                _ => out.push(iso_curve(self.face, running, fixed, span)?),
            }
        }
        Ok(out)
    }
}

/// The pieces, inside face `face` of `body`, of the parameter line of its surface whose other
/// parameter is held at `fixed`, in ascending order of the running one. Each is the exact
/// curve of that line, or on a surface with no exact net the row of its fitted one with how
/// far that lies from the surface ([`IsoPiece::fit`], row PF7868); such a line is in two pieces
/// where it runs over the end of a closed net. Empty for a line that misses the face.
///
/// # Errors
///
/// Refused for a face the body does not have, a `fixed` that is not finite, or a piece
/// through a pole or apex ([`Singular`](BodyqRefusal::Singular): no circle there); a
/// procedural face whose fitted net has no finite bound, or does not cover the line, is
/// [`Unsupported`](BodyqUnsupported::Nurbs); a
/// [`Defect`](BodyqDefect::NoUvSide) where the boundary cannot place a piece; Exhausted or
/// Cancelled.
pub fn iso_pieces(
    body: &Brep,
    face: FaceId,
    running: Running,
    fixed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<IsoPiece>, BodyqError> {
    Trims::of(body, face)?.clip(running, fixed, budget, stop)
}

/// The iso curve of face `face` of `body` through the point `at` on it, the pieces of it
/// inside the face ([`iso_pieces`]): `u` runs along it for [`Running::U`] (around a cylinder,
/// cone, sphere or torus), else `v`. `at` is taken onto the face's surface when it lies within
/// `1e-3` of the body's size plus `1e-6` mm of it (SolidCraft's `iso_curves` acceptance, kept
/// for a point picked off the display mesh), and its parameters are moved into the face's
/// extent by whole periods of a closed surface.
///
/// # Errors
///
/// Refused for a point that is not finite, one farther from the surface
/// ([`OffFace`](BodyqRefusal::OffFace)), or an iso curve wholly outside the face
/// ([`IsoOutside`](BodyqRefusal::IsoOutside)); those of [`iso_pieces`] and of the surface's
/// foot.
pub fn iso_through(
    body: &Brep,
    face: FaceId,
    at: Point3,
    running: Running,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<IsoPiece>, BodyqError> {
    finite_point(at)?;
    let trims = Trims::of(body, face)?;
    let surface = trims.face.surface();
    let mid = trims.bounds.mid();
    let foot = surface
        .invert(at, Some(mid), None, budget, stop)
        .map_err(|e| BodyqError::of_surface(e, face))?
        .into_foot();
    // SolidCraft's `iso_curves` acceptance: 1e-3 of the body's size plus 1e-6 mm.
    let accept = 1e-3 * vertex_size(body) + 1e-6;
    if foot.distance.is_nan() || foot.distance > accept {
        return Err(BodyqError::Refused(BodyqRefusal::OffFace { face }));
    }
    let domain = surface.domain();
    let (lo, hi) = (trims.bounds.min(), trims.bounds.max());
    let u = wrap(foot.at.x, lo.x, hi.x, domain.u);
    let v = wrap(foot.at.y, lo.y, hi.y, domain.v);
    let fixed = match running {
        Running::U => v,
        Running::V => u,
    };
    let out = trims.clip(running, fixed, budget, stop)?;
    if out.is_empty() {
        return Err(BodyqError::Refused(BodyqRefusal::IsoOutside { face }));
    }
    Ok(out)
}

/// The iso curves of face `face` of `body` for an isocurve analysis: `count` (1 to
/// [`MAX_ISO_COUNT`]) each way, the held parameter at `lo + k (hi - lo) / (count + 1)` for
/// `k = 1..=count` over the face's extent in uv, so neither side of the extent (the face's
/// boundary) is drawn. Faces of the body on an equal surface (a face a boss splits in two) are
/// spaced together, over the extent of all of them, so their curves are the same lines. Each
/// curve is cut to the face ([`iso_pieces`]). `u` running first, then `v`.
///
/// # Errors
///
/// Refused for a `count` outside the range ([`IsoCount`](BodyqRefusal::IsoCount)); those of
/// [`iso_pieces`].
pub fn iso_grid(
    body: &Brep,
    face: FaceId,
    count: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<IsoGridLine>, BodyqError> {
    if !(1..=MAX_ISO_COUNT).contains(&count) {
        return Err(BodyqError::Refused(BodyqRefusal::IsoCount { given: count }));
    }
    let trims = Trims::of(body, face)?;
    let shared = shared_extent(body, &trims)?;
    let (lo, hi) = (shared.min(), shared.max());
    let mut out = Vec::new();
    for running in [Running::U, Running::V] {
        let (a, b) = match running {
            Running::U => (lo.y, hi.y),
            Running::V => (lo.x, hi.x),
        };
        if b.is_nan() || a.is_nan() || b <= a {
            continue;
        }
        for k in 1..=count {
            stop.check()?;
            let fixed = a + (b - a) * (k as f64 / (count + 1) as f64);
            out.extend(
                trims
                    .clip(running, fixed, budget, stop)?
                    .into_iter()
                    .map(|piece| IsoGridLine {
                        running,
                        fixed,
                        piece,
                    }),
            );
        }
    }
    Ok(out)
}

/// The extent of the face together with every other face of the body on an equal surface:
/// the box round all their extents.
fn shared_extent(body: &Brep, trims: &Trims<'_>) -> Result<Extent2d, BodyqError> {
    let surface = trims.face.surface();
    let mut b = trims.bounds;
    for other in body.faces() {
        if other.id() == trims.face.id() || other.surface() != surface {
            continue;
        }
        let e = other
            .uv_extent()
            .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: other.id() }))?;
        b = b.union(e);
    }
    Ok(b)
}

/// The diagonal of the box round the body's vertices, 1 for none (SolidCraft's `Body::size`
/// of a B-rep body).
fn vertex_size(body: &Brep) -> f64 {
    let mut lo = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for v in body.vertices() {
        let p = v.point();
        lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    let d = (hi - lo).length();
    if d.is_finite() && d > 0.0 { d } else { 1.0 }
}

/// `x` moved into `[lo, hi]` by whole periods of a closed direction: the copy at or above
/// `lo`, or the one below it when that one is past `hi` (left as it is on an open direction).
fn wrap(x: f64, lo: f64, hi: f64, d: ParamDomain) -> f64 {
    let Some(p) = d.period().filter(|p| p.is_finite() && *p > 0.0) else {
        return x;
    };
    let y = lo + (x - lo).rem_euclid(p);
    if y > hi { y - p } else { y }
}

/// The exact curve of the line of `face`'s surface at `fixed` over `span` of the running
/// parameter.
fn iso_curve(
    face: Face<'_>,
    running: Running,
    fixed: f64,
    span: Extent1d,
) -> Result<IsoPiece, BodyqError> {
    finite(fixed)?;
    let id = face.id();
    let at = |t: f64| match running {
        Running::U => Point2::new(t, fixed),
        Running::V => Point2::new(fixed, t),
    };
    let (a, b) = (span.min(), span.max());
    let surface = face.surface();
    let line = || -> Result<IsoPiece, BodyqError> {
        let curve = Line::through(surface.point(at(a)), surface.point(at(b)))
            .map_err(|_| BodyqError::Refused(BodyqRefusal::Singular { face: id }))?;
        Ok(IsoPiece {
            fit: None,
            curve: Curve::Line(curve),
            interval: Extent1d::new(0.0, 1.0).ok_or_else(|| singular(id))?,
            span,
        })
    };
    // A circle about `centre` in the plane of `x` and `y` (unit, square), run from `x` towards
    // `y` by the angle; the piece's angles from `angle` at the span's ends.
    let circle = |centre: Point3, x: Vec3, y: Vec3, radius: f64, angle: &dyn Fn(f64) -> f64| {
        let frame = Frame::new(centre, x.cross(y), x).ok_or_else(|| singular(id))?;
        let c = Circle::new(frame, Length::from_mm(radius), Sense::Forward)
            .map_err(|_| singular(id))?;
        Ok(IsoPiece {
            fit: None,
            curve: Curve::Circle(c),
            interval: Extent1d::new(angle(a), angle(b)).ok_or_else(|| singular(id))?,
            span,
        })
    };
    let radial = |f: &Frame, angle: f64| {
        f.x().as_vec() * sin_cos(angle).1 + f.y().as_vec() * sin_cos(angle).0
    };
    match surface {
        Surface::Plane(_) => line(),
        Surface::Cylinder(c) => {
            let f = c.frame();
            let z = f.z().as_vec() * c.sense().sign();
            match running {
                Running::V => line(),
                Running::U => circle(
                    f.origin() + z * fixed,
                    f.x().as_vec(),
                    f.y().as_vec(),
                    c.radius().mm(),
                    &|u| c.to_step(Point2::new(u, fixed)).x,
                ),
            }
        }
        Surface::Cone(c) => {
            let f = c.frame();
            let z = f.z().as_vec() * c.sense().sign();
            match running {
                Running::V => line(),
                Running::U => circle(
                    f.origin() + z * fixed,
                    f.x().as_vec(),
                    f.y().as_vec(),
                    c.radius().mm() + c.slope() * fixed,
                    &|u| c.to_step(Point2::new(u, fixed)).x,
                ),
            }
        }
        Surface::Sphere(s) => {
            let f = s.frame();
            let z = f.z().as_vec() * s.sense().sign();
            let r = s.radius().mm();
            match running {
                Running::U => {
                    let lat = s.to_step(Point2::new(0.0, fixed)).y;
                    circle(
                        f.origin() + z * (r * sin_cos(lat).0),
                        f.x().as_vec(),
                        f.y().as_vec(),
                        r * sin_cos(lat).1,
                        &|u| s.to_step(Point2::new(u, fixed)).x,
                    )
                }
                Running::V => {
                    let d = radial(f, s.to_step(Point2::new(fixed, 0.0)).x);
                    circle(f.origin(), d, z, r, &|v| s.to_step(Point2::new(fixed, v)).y)
                }
            }
        }
        Surface::Torus(t) => {
            let f = t.frame();
            let z = f.z().as_vec() * t.sense().sign();
            let (big, small) = (t.major().mm(), t.minor().mm());
            match running {
                Running::U => {
                    let w = t.to_step(Point2::new(0.0, fixed)).y;
                    circle(
                        f.origin() + z * (small * sin_cos(w).0),
                        f.x().as_vec(),
                        f.y().as_vec(),
                        big + small * sin_cos(w).1,
                        &|u| t.to_step(Point2::new(u, fixed)).x,
                    )
                }
                Running::V => {
                    let d = radial(f, t.to_step(Point2::new(fixed, 0.0)).x);
                    circle(f.origin() + d * big, d, z, small, &|v| {
                        t.to_step(Point2::new(fixed, v)).y
                    })
                }
            }
        }
        Surface::Nurbs(n) => row(n, running, fixed, span, id),
        Surface::Procedural(_) => {
            match image_over(face, |p, bx| line_box(p, bx, running, fixed, span))? {
                Some(net) => row(&net, running, fixed, span, id),
                None => Err(BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                    at: Entity::Face(id),
                })),
            }
        }
        _ => Err(BodyqError::Unsupported(BodyqUnsupported::Nurbs {
            at: Entity::Face(id),
        })),
    }
}

/// The exact NURBS image, in the same uv, of a procedural face's surface over the face's uv
/// box: for a revolution, an extrusion or a blend, whose image is exact
/// ([`Procedural::to_nurbs`](scx_surface::Procedural::to_nurbs)); `None` for the other
/// definitions (a sweep, a fitted offset or in-volume image, a draft wall), whose net is a fit,
/// and for a face of another kind. Chosen by the definition up front.
///
/// No image holds more than a period, and the box of a face that runs a whole turn passes one by
/// the rounding of its loops' enclosures. A direction whose box is longer than its period is
/// read over the surface's own whole period instead, which holds every point of the box; the
/// image's domain says so. An iso line of such a face is read over [`line_box`].
///
/// # Errors
///
/// A [`Defect`](BodyqDefect::NoUvBox) for a face with no uv box; the image's errors.
pub(crate) fn exact_image(face: Face<'_>) -> Result<Option<NurbsSurface<3>>, BodyqError> {
    image_over(face, |p, bx| Some(whole_box(p, bx)))
}

/// `bx`, each direction longer than its period put as the surface's own whole period.
fn whole_box(p: &Procedural, bx: Extent2d) -> Extent2d {
    let (d, own) = (p.domain(), p.net().domain());
    let whole = |d: ParamDomain, range: Extent1d, own: Extent1d| {
        if over_a_period(d, range) { own } else { range }
    };
    Extent2d::from_intervals(
        whole(d.u, bx.x_interval(), own.x_interval()),
        whole(d.v, bx.y_interval(), own.y_interval()),
    )
}

/// The box to image for the line at `fixed` over `span` of the running parameter, both inside
/// `bx`: it holds both at the values given, never at a copy a period on, so the line's row over
/// `span` is the surface's there. A direction in which `bx` is longer than its period is cut
/// down to what the line needs: the running one to `span`, the held one to a stretch about
/// `fixed`. A `span` longer than the period stays so, and the image refuses it.
fn line_box(
    p: &Procedural,
    bx: Extent2d,
    running: Running,
    fixed: f64,
    span: Extent1d,
) -> Option<Extent2d> {
    let d = p.domain();
    let about = |d: ParamDomain, range: Extent1d| match d.period() {
        Some(period) if over_a_period(d, range) => {
            range.intersect(Extent1d::point(fixed)?.expanded(0.25 * period)?)
        }
        _ => Some(range),
    };
    let along = |d, range| if over_a_period(d, range) { span } else { range };
    let (u, v) = (bx.x_interval(), bx.y_interval());
    Some(match running {
        Running::U => Extent2d::from_intervals(along(d.u, u), about(d.v, v)?),
        Running::V => Extent2d::from_intervals(about(d.u, u)?, along(d.v, v)),
    })
}

/// Whether `range` of a direction is longer than the direction's period: more than one NURBS
/// image holds ([`Procedural::to_nurbs`](scx_surface::Procedural::to_nurbs) reads it so).
fn over_a_period(d: ParamDomain, range: Extent1d) -> bool {
    d.period().is_some_and(|p| range.max() - range.min() > p)
}

/// The exact image of a procedural face's surface over what `cut` makes of the face's uv box;
/// `None` where its definition has none ([`exact_image`]).
fn image_over(
    face: Face<'_>,
    cut: impl FnOnce(&Procedural, Extent2d) -> Option<Extent2d>,
) -> Result<Option<NurbsSurface<3>>, BodyqError> {
    let Surface::Procedural(p) = face.surface() else {
        return Ok(None);
    };
    if !has_exact_image(p) {
        return Ok(None);
    }
    let id = face.id();
    let over = face
        .uv_box()
        .and_then(|bx| cut(p, bx))
        .ok_or(BodyqError::Defect(BodyqDefect::NoUvBox { face: id }))?;
    p.to_nurbs(&over)
        .map(Some)
        .map_err(|e| BodyqError::of_surface(e, id))
}

/// Whether a definition has an exact NURBS image ([`exact_image`]).
const fn has_exact_image(p: &Procedural) -> bool {
    matches!(
        p.definition(),
        Definition::Revolution(_) | Definition::Extrusion(_) | Definition::Blend(_)
    )
}

/// The most rows one line is cut into at the ends of a closed net ([`fitted_rows`]): a line that
/// needs more is refused before any is made. A line of no more turns than this can need one more
/// row, where both its ends lie inside a turn.
const MOST_ROWS: usize = 64;

/// The rows of the net fitted to `p`, the `surface` of face `id`, along the line at `fixed` over
/// `span`, each with how far it lies from the surface ([`IsoPiece::fit`]): the net's distance as
/// the net states it, and what the line was moved by to be read there. A line over the end of a
/// net that closes is cut there: one row holds one period. Each piece is read where the net has
/// it, whole periods from where it was asked, and its interval says so ([`Home`]).
///
/// # Errors
///
/// Unsupported for a net with no finite bound, one that does not cover the line, a line that needs
/// more than [`MOST_ROWS`] rows, one so many turns out that its place in the net is lost to the
/// rounding of its parameters, or a row whose own rounding has no finite bound ([`inserted`]); the
/// row's.
fn fitted_rows(
    (surface, p, id): (&Surface, &Procedural, FaceId),
    running: Running,
    fixed: f64,
    span: Extent1d,
    out: &mut Vec<IsoPiece>,
) -> Result<(), BodyqError> {
    finite(fixed)?;
    let unsupported = || {
        BodyqError::Unsupported(BodyqUnsupported::Nurbs {
            at: Entity::Face(id),
        })
    };
    let stated = p.row_record().ok_or_else(unsupported)?;
    let (net, dom) = (p.net(), p.domain());
    let size = farthest(net);
    let along = |a: ParamAxis| match a {
        ParamAxis::U => Way::of(net.domain().x_interval(), dom.u.period()),
        ParamAxis::V => Way::of(net.domain().y_interval(), dom.v.period()),
    };
    let (run, held) = match running {
        Running::U => (along(ParamAxis::U), along(ParamAxis::V)),
        Running::V => (along(ParamAxis::V), along(ParamAxis::U)),
    };
    let at = held
        .home([fixed, fixed], held.turn(fixed).ok_or_else(unsupported)?)
        .ok_or_else(unsupported)?;
    let ends = run.cuts(span).ok_or_else(unsupported)?;
    for w in ends.windows(2) {
        let &[a, b] = w else { continue };
        let part = Extent1d::new(a, b).ok_or_else(unsupported)?;
        let home = run
            .turn(part.mid())
            .and_then(|k| run.home([a, b], k))
            .ok_or_else(unsupported)?;
        let moved = moved(surface, p, running, (home, at))
            .filter(|&m| m <= 8.0 * ROUNDING * size)
            .ok_or_else(unsupported)?;
        let mut piece = row(net, running, at.ends[0], part, id)?;
        piece.interval = Extent1d::new(home.ends[0], home.ends[1]).ok_or_else(unsupported)?;
        // three terms not below zero, each addition rounded up
        let Curve::Nurbs(curve) = &piece.curve else {
            return Err(unsupported());
        };
        let inserted = inserted(net, running, at.ends[0], curve).ok_or_else(unsupported)?;
        let off = round_up(round_up(p.net_pad() + moved) + inserted);
        piece.fit = Some(widened(stated, off).ok_or_else(unsupported)?);
        out.push(piece);
    }
    Ok(())
}

/// The share of a period, or of the parameter's size, that an end may lie past the net's by
/// rounding alone: such an end is no piece of its own. What it is moved by is charged ([`moved`]).
const ROUNDING: f64 = 1e-9;

/// One direction of a fitted net: its ends, and the period where the surface repeats.
#[derive(Clone, Copy)]
struct Way {
    own: Extent1d,
    period: Option<f64>,
}

/// Where the net has a stretch of the surface's parameter: its two ends on the net, the box that
/// holds them and the exact places asked for, whole periods taken off, and how far at most an
/// end is from its place. The points between, taken in the same share, are no farther.
#[derive(Clone, Copy)]
struct Home {
    ends: [f64; 2],
    over: Ivl,
    off: f64,
}

impl Way {
    const fn of(own: Extent1d, period: Option<f64>) -> Self {
        Self { own, period }
    }

    /// The whole turns `x` lies past the net's own, none within rounding of it; `None` where
    /// they cannot be counted.
    fn turn(self, x: f64) -> Option<f64> {
        /// Up to here every whole number is a double.
        const COUNTED: f64 = 1.0 / f64::EPSILON;
        let Some(q) = self.period else {
            return x.is_finite().then_some(0.0);
        };
        let (lo, hi) = (self.own.min(), self.own.max());
        if lo - ROUNDING * q <= x && x <= hi + ROUNDING * q {
            return Some(0.0);
        }
        let k = ((x - lo) / q).floor();
        if k.is_nan() || k.abs() >= COUNTED {
            return None;
        }
        // the quotient's rounding may be a turn off
        let back = fma(-k, q, x);
        Some(if back < lo {
            k - 1.0
        } else if back >= lo + q {
            k + 1.0
        } else {
            k
        })
    }

    /// The ends of `span` and between them the net's ends it runs over, in ascending order;
    /// `None` for more than [`MOST_ROWS`] pieces, or where two cuts are one double.
    fn cuts(self, span: Extent1d) -> Option<Vec<f64>> {
        let (a, b) = (span.min(), span.max());
        let mut ends = vec![a];
        if let Some(q) = self.period {
            let slack = ROUNDING * q;
            let (first, last) = (self.turn(a)?, self.turn(b)?);
            let count = last - first;
            // `count` turns make `count - 1` pieces or more: this only bounds the loop, the pieces
            // themselves are counted below
            if count.is_nan() || count > (MOST_ROWS + 1) as f64 {
                return None;
            }
            // a turn either side: which cuts lie inside is read off the cuts themselves
            let mut i = 0.0;
            while i <= count + 2.0 {
                let cut = fma(first - 1.0 + i, q, self.own.min());
                if a + slack < cut && cut < b - slack {
                    ends.push(cut);
                }
                i += 1.0;
            }
        }
        ends.push(b);
        // one more end than pieces
        if ends.len() > MOST_ROWS + 1 {
            return None;
        }
        let rising = ends.windows(2).all(|w| matches!(w, [x, y] if x < y));
        (rising || (ends.len() == 2 && a == b)).then_some(ends)
    }

    /// `ends` with `k` turns taken off, each put on the net where it lies past its end.
    fn home(self, ends: [f64; 2], k: f64) -> Option<Home> {
        let mut over: Option<Ivl> = None;
        let mut off = 0.0_f64;
        let ends = ends.map(|x| {
            let exact = match self.period {
                // one rounding of `x - k q`: its place is within a double either side
                Some(q) if k != 0.0 => {
                    let y = fma(-k, q, x);
                    Ivl::new(round_down(y), round_up(y))
                }
                _ => Ivl::from(x),
            };
            let on = exact.mid().clamp(self.own.min(), self.own.max());
            // nothing where the end stays as it is
            off = off.max(exact.sub_ulp(Ivl::from(on)).mag());
            let both = exact.hull(Ivl::from(on));
            over = Some(over.map_or(both, |o| o.hull(both)));
            on
        });
        let over = over.filter(|o| o.is_finite())?;
        off.is_finite().then_some(Home { ends, over, off })
    }
}

/// How far apart at most the surface's points are at the exact places of a line (`home` along
/// it, `at` across) and at the ends it was put on ([`Way::home`]): the parameters' change times
/// the partials enclosed over the box that holds both. In the net's box they are the net's, as
/// its own distance is counted where the line was asked; past its end the definition's. Zero
/// where nothing was moved; `None` where the partials have no finite enclosure.
fn moved(
    surface: &Surface,
    p: &Procedural,
    running: Running,
    (home, at): (Home, Home),
) -> Option<f64> {
    if home.off == 0.0 && at.off == 0.0 {
        return Some(0.0);
    }
    let (u, v) = match running {
        Running::U => (home, at),
        Running::V => (at, home),
    };
    let length = |d: [Ivl; 3]| {
        let [x, y, z] = d.map(|c| Ivl::from(c.mag()));
        (x * x + y * y + z * z).sqrt()
    };
    let over = Extent2d::from_bounds(u.over.lo, v.over.lo, u.over.hi, v.over.hi)?;
    let (su, sv) = if let Some((net, _)) = p.net_over(&over) {
        let jet = net
            .partials_over::<1>([u.over, v.over], 0, About::Middle)
            .ok()?;
        (length(jet.get(1, 0)?), length(jet.get(0, 1)?))
    } else {
        let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z].map(|d| surface.along(d, over));
        let (x, y, z) = (x?, y?, z?);
        (length([x.du, y.du, z.du]), length([x.dv, y.dv, z.dv]))
    };
    // a direction not moved costs nothing, whatever is known of its partial
    let share = |h: Home, s: Ivl| {
        if h.off == 0.0 {
            Ivl::from(0.0)
        } else {
            Ivl::from(h.off) * s
        }
    };
    let far = (share(u, su) + share(v, sv)).hi;
    far.is_finite().then_some(far)
}

/// How far at most `row`, the row of `net` at `fixed` as the knot insertion rounded it ([`row`]),
/// lies from the net's own line there, at any parameter; `None` where that has no finite bound.
///
/// The exact row has the homogeneous points `(Q_i, q_i) = sum_j N_j(fixed) (W_ij, w_ij)`, the basis
/// `N_j` enclosed, and the rounded one `(r_i P_i, r_i)`, on the same knots. For any `s > 0`, with `B_i`
/// their basis along the row and `C` a point of the rounded one, the exact point is off `C` by
///
/// `sum B_i q_i ((Q_i / q_i - P_i) + (P_i - C) (1 - s r_i / q_i)) / sum B_i q_i`
///
/// (the terms in `s` sum to nothing), a mean over weights `B_i q_i` that are not negative. `C` lies in
/// the hull of the `P_i`, so that is at most `max |Q_i / q_i - P_i| + 2 max |P_i| max |1 - s r_i / q_i|`.
/// `s` is the first point's `q / r`: weights that all lost the same share cost nothing by it.
///
/// It is taken from the row as it came out and not from a count of roundings: the insertion takes
/// `1 - a` for the far share, and a share lost there is as large as the ratio of the weights makes
/// it (review 1250Z).
fn inserted(
    net: &NurbsSurface<3>,
    running: Running,
    fixed: f64,
    row: &NurbsCurve<3>,
) -> Option<f64> {
    let held = match running {
        Running::U => ParamAxis::V,
        Running::V => ParamAxis::U,
    };
    let kv = net.knot_vector(held);
    let span = kv.span(fixed, Approach::Above).ok()?;
    let basis = net.basis_derivatives(held, span, fixed).ok()?;
    let basis = basis.first()?;
    let first = span.checked_sub(kv.degree())?;
    let stored = |i: usize, j: usize| {
        let (u, v) = match running {
            Running::U => (i, j),
            Running::V => (j, i),
        };
        match (net.weighted_points(), net.weights()) {
            (Some(p), Some(w)) => Some((*p.get(u, v)?, *w.get(u, v)?)),
            _ => Some((*net.points().get(u, v)?, 1.0)),
        }
    };
    let zero = Ivl::from(0.0);
    let (mut apart, mut size, mut uneven) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut scale: Option<Ivl> = None;
    for i in 0..row.points().len() {
        let (mut exact, mut weight) = ([zero; 3], zero);
        for (j, &n) in basis.iter().enumerate() {
            let (p, w) = stored(i, first + j)?;
            for (e, x) in exact.iter_mut().zip(p) {
                *e = *e + n * Ivl::from(x);
            }
            weight = weight + n * Ivl::from(w);
        }
        let (p, r) = match (row.weighted_points(), row.weights()) {
            (Some(p), Some(w)) => (*p.get(i)?, Ivl::from(*w.get(i)?)),
            _ => (*row.points().get(i)?, Ivl::from(1.0)),
        };
        // both rows of a net without weights have the weight one exactly
        if net.weights().is_none() {
            weight = Ivl::from(1.0);
        }
        if !weight.is_positive() || !r.is_positive() {
            return None;
        }
        let at = p.map(|x| Ivl::from(x) / r);
        let [x, y, z] = exact.map(|e| e / weight);
        let off = [x - at[0], y - at[1], z - at[2]];
        let s = *scale.get_or_insert_with(|| Ivl::from((weight / r).mid()));
        let share = Ivl::from(1.0) - s * r / weight;
        for (most, x) in [
            (&mut apart, norm3_upper(off.map(Ivl::mag))),
            (&mut size, norm3_upper(at.map(Ivl::mag))),
            (&mut uneven, share.mag()),
        ] {
            if !x.is_finite() {
                return None;
            }
            *most = most.max(x);
        }
    }
    let far = Ivl::from(apart) + Ivl::from(2.0) * Ivl::from(size) * Ivl::from(uneven);
    far.hi.is_finite().then_some(far.hi)
}

/// The largest coordinate of the control points of `net`.
fn farthest(net: &NurbsSurface<3>) -> f64 {
    net.points()
        .points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()))
}

/// `r` with the bound `mm`, on its own basis; `None` where that is not finite.
fn widened(mut r: Recorded, mm: f64) -> Option<Recorded> {
    let bound = Length::from_mm(mm);
    r.acc = Accuracy::new(bound)?;
    if let Basis::Certified(c) | Basis::Unproven(c) = &mut r.basis {
        c.bound = bound;
    }
    Some(r)
}

/// The row of a NURBS surface (or a procedural surface's exact image, in the same uv) at `fixed`:
/// exact up to the rounding of the knot insertion, its parameter the surface's own.
fn row(
    net: &NurbsSurface<3>,
    running: Running,
    fixed: f64,
    span: Extent1d,
    face: FaceId,
) -> Result<IsoPiece, BodyqError> {
    let axis = match running {
        Running::U => ParamAxis::V,
        Running::V => ParamAxis::U,
    };
    let curve = net
        .iso(axis, fixed)
        .map_err(|_| BodyqError::Defect(BodyqDefect::Surface { face }))?;
    Ok(IsoPiece {
        fit: None,
        curve: Curve::Nurbs(Arc::new(curve)),
        interval: span,
        span,
    })
}

const fn singular(face: FaceId) -> BodyqError {
    BodyqError::Refused(BodyqRefusal::Singular { face })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_num::frame::Frame;
    use scx_nurbs::KnotVector;
    use scx_surface::{Revolution, Screw, Sweep};

    /// Row PF7868: a coil's wire, a circle swept by a screw, whose net is a fit that closes round
    /// the wire. A line round the wire from half a turn before the net's end to half a turn past it
    /// comes in two rows, one either side of it, and so does one a few turns on; one within
    /// a turn in one. Each row lies from the coil's own points no farther than it states.
    #[test]
    fn a_line_over_the_end_of_a_closed_fitted_net_is_two_rows() {
        let wire = Circle::new(
            Frame::new(Point3::new(10.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap();
        let g = Curve::Circle(wire);
        let round = g.domain().period().unwrap();
        let turn = Extent1d::new(0.0, 3.0).unwrap();
        let res = scx_brep::Document::default().resolution();
        let screw = Screw::new(Point3::ORIGIN, Vec3::Z, 6.0, turn, None, res).unwrap();
        let sweep = Sweep::new(&g, Extent1d::new(0.0, round).unwrap(), screw).unwrap();
        let p = Procedural::new(sweep).unwrap();
        let q = p.domain().v.period().unwrap();
        let s = Surface::Procedural(Arc::new(p.clone()));
        let id = FaceId::from_raw(0);
        for (lo, hi, parts) in [
            (0.0, 1.0, 1),
            (0.25, 0.75, 1),
            (0.5, 1.5, 2),
            (-0.25, 0.25, 2),
            (3.5, 4.25, 2),
            (2.0, 2.5, 1),
            (-0.5, -0.125, 1),
            (3.625, 3.75, 1),
        ] {
            let span = Extent1d::new(lo * q, hi * q).unwrap();
            let mut got = Vec::new();
            fitted_rows((&s, &p, id), Running::V, 1.25, span, &mut got).unwrap();
            assert_eq!(got.len(), parts, "{lo}..{hi}: {got:?}");
            assert_eq!(got[0].span.min(), span.min());
            assert_eq!(got[parts - 1].span.max(), span.max());
            assert!(got.windows(2).all(|w| w[0].span.max() == w[1].span.min()));
            let own = p.net().domain().y_interval();
            for piece in &got {
                let fit = piece.fit.unwrap();
                assert!(matches!(fit.basis, Basis::Certified(_)), "{fit:?}");
                let within = fit.acc.length().mm();
                assert!(within > 0.0 && within <= 1e-5, "{lo}..{hi}: {within}");
                for k in 0..=64 {
                    let f = f64::from(k) / 64.0;
                    let t = piece.interval.min() + f * piece.interval.length();
                    assert!(own.min() <= t && t <= own.max(), "{lo}..{hi}: {t}");
                    // the surface where the line was asked, not where the net has it
                    let asked = piece.span.min() + f * piece.span.length();
                    let on = s.point(Point2::new(1.25, asked));
                    let off = piece.curve.point(t).distance(on);
                    assert!(off <= within, "{lo}..{hi} at {t}: {off} past {within}");
                }
            }
        }
    }

    /// A coil about `Z`, `round` its wire's radius and `far` its own: the surface, and its period
    /// round the wire.
    fn coil(far: f64, round: f64) -> (Surface, Procedural, f64) {
        let frame = Frame::new(Point3::new(far, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
        let wire = Circle::new(frame, Length::from_mm(round), Sense::Forward).unwrap();
        let g = Curve::Circle(wire);
        let whole = Extent1d::new(0.0, g.domain().period().unwrap()).unwrap();
        let turn = Extent1d::new(0.0, 3.0).unwrap();
        let res = scx_brep::Document::default().resolution();
        let screw = Screw::new(Point3::ORIGIN, Vec3::Z, 3.0 * round, turn, None, res).unwrap();
        let p = Procedural::new(Sweep::new(&g, whole, screw).unwrap()).unwrap();
        let q = p.domain().v.period().unwrap();
        (Surface::Procedural(Arc::new(p.clone())), p, q)
    }

    /// Review 1247G: a line over more turns than are drawn, and one so far out that a turn is
    /// lost to rounding, are refused at once; the most turns allowed are all given.
    #[test]
    fn a_line_over_too_many_turns_is_refused() {
        let (s, p, q) = coil(10.0, 2.0);
        let id = FaceId::from_raw(0);
        let far = 9_007_199_254_740_992.0 * q;
        for (lo, hi) in [
            (far, far + 32.0),
            (-far - 32.0, -far),
            (0.0, 1e6 * q),
            (0.0, f64::MAX),
        ] {
            let span = Extent1d::new(lo, hi).unwrap();
            let mut got = Vec::new();
            let e = fitted_rows((&s, &p, id), Running::V, 1.25, span, &mut got).unwrap_err();
            assert!(matches!(e, BodyqError::Unsupported(_)), "{lo}..{hi}: {e:?}");
            assert!(got.is_empty());
        }
        let span = Extent1d::new(0.0, 60.0 * q).unwrap();
        let mut got = Vec::new();
        fitted_rows((&s, &p, id), Running::V, 1.25, span, &mut got).unwrap();
        assert_eq!(got.len(), 60);
        assert!(got.windows(2).all(|w| w[0].span.max() == w[1].span.min()));
    }

    /// Review 1250Z: the limit is on the rows, whatever the turns: 64.5 turns from inside one are 65
    /// rows and refused; 64 from a turn's end are 64, and so are 63.5 from inside one.
    #[test]
    fn the_most_rows_are_counted_as_rows() {
        let way = Way::of(Extent1d::new(0.0, 1.0).unwrap(), Some(1.0));
        for (lo, hi, rows) in [
            (0.25, 64.75, None),
            (0.25, 64.25, None),
            (0.0, 64.0, Some(64)),
            (0.25, 63.75, Some(64)),
            (-0.5, 63.0, Some(64)),
            (-0.5, 63.5, None),
            (1.0, 65.0, Some(64)),
            (1.0, 65.5, None),
        ] {
            let cuts = way.cuts(Extent1d::new(lo, hi).unwrap());
            assert_eq!(cuts.map(|c| c.len() - 1), rows, "{lo}..{hi}");
        }
    }

    /// Review 1250Z: a line's profile with the weights `2^40` and 1 swept by a screw, held a double
    /// before its end. The insertion loses the first pole's whole share there, 6.1e-5 mm of the
    /// radius, at any scale of the two weights; the row says so, and says no more than that. With the
    /// weights equal it says a rounding.
    #[test]
    fn a_share_lost_by_the_insertion_is_stated() {
        let res = scx_brep::Document::default().resolution();
        let at = 1.0 - f64::EPSILON / 2.0;
        let sixteen = 1.0 / f64::from(1_u32 << 16);
        let big = f64::from(1_u32 << 20) * f64::from(1_u32 << 20);
        for (weights, lost) in [
            ([big, 1.0], true),
            ([big * sixteen, sixteen], true),
            ([1.0, 1.0 / big], true),
            ([1.0 / big, 1.0 / big / big], true),
            ([1.0, 1.0], false),
        ] {
            let knots = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
            let poles = vec![[11.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
            let g = NurbsCurve::new(knots, poles, Some(weights.to_vec())).unwrap();
            let g = Curve::Nurbs(Arc::new(g));
            let turn = Extent1d::new(0.0, 1.0).unwrap();
            let screw = Screw::new(Point3::ORIGIN, Vec3::Z, 6.0, turn, None, res).unwrap();
            let along = Extent1d::new(-1.0, 1.0).unwrap();
            let p = Procedural::new(Sweep::new(&g, along, screw).unwrap()).unwrap();
            let s = Surface::Procedural(Arc::new(p.clone()));
            assert_eq!(p.net().domain().y_interval(), along);
            let mut got = Vec::new();
            fitted_rows(
                (&s, &p, FaceId::from_raw(0)),
                Running::U,
                at,
                turn,
                &mut got,
            )
            .unwrap();
            let [piece] = &got[..] else {
                panic!("{got:?}");
            };
            // the first pole's share of the point, from the homogeneous sums
            let (a, b) = (weights[0] * (1.0 - at) / 2.0, weights[1] * (1.0 + at) / 2.0);
            let radius = 10.0 + a / (a + b);
            let within = piece.fit.unwrap().acc.length().mm();
            let mut most = 0.0_f64;
            for k in 0..=64 {
                let on = piece.curve.point(f64::from(k) / 64.0);
                most = most.max((scx_num::fmath::hypot(on.x, on.y) - radius).abs());
            }
            assert!(most <= within, "{weights:?}: {most} past {within}");
            let least = if lost { 6.1e-5 } else { 0.0 };
            assert!(most >= least, "{weights:?}: {most}");
            let more = within - p.net_pad();
            assert!(more <= least + 1e-7, "{weights:?}: {more}");
        }
    }

    /// Review 1247G: `2^42 + 1` turns out the product of the turns and a period of `2 pi` is a
    /// five hundredth off. A stretch there is put where the exact turns have it, to a rounding, and
    /// says how far off it may be; one cut at the turn's rounded end says the cut's own rounding.
    #[test]
    fn turns_are_taken_off_exactly() {
        let q = std::f64::consts::TAU;
        let way = Way::of(Extent1d::new(0.0, q).unwrap(), Some(q));
        let k = 4_398_046_511_105.0;
        let x = k * q;
        // `x` less the exact product, in two doubles
        let (p, e) = scx_num::eft::two_prod(k, q);
        assert!(p == x && e.abs() > 1e-3, "{e}");
        let asked = [x + 1.0, x + 2.0];
        assert_eq!(way.turn(x + 1.5), Some(k));
        let home = way.home(asked, k).unwrap();
        for (got, asked) in home.ends.into_iter().zip(asked) {
            let exact = (asked - p) - e;
            assert!((got - exact).abs() <= home.off, "{got} {exact}");
            assert!(home.over.lo <= exact && exact <= home.over.hi);
        }
        assert!(home.off <= 1e-15, "{}", home.off);
        // the turn's end is the double nearest it, and an end put on the net pays for that
        let ends = way.cuts(Extent1d::new(x - 1.0, x + 1.0).unwrap()).unwrap();
        assert_eq!(ends, [x - 1.0, x, x + 1.0]);
        let after = way.home([x, x + 1.0], k).unwrap();
        assert!(after.ends[0] >= 0.0 && after.off + after.ends[0] >= e.abs() * 0.999);
        let before = way.home([x - 1.0, x], k - 1.0).unwrap();
        assert!(before.ends[1] <= q && before.off + (q - before.ends[1]) >= e.abs() * 0.999);
        // a direction that does not repeat has no turns, and an end past it is as far as it is
        let open = Way::of(Extent1d::new(0.0, 1.0).unwrap(), None);
        assert_eq!(open.turn(7.0), Some(0.0));
        assert_eq!(open.home([0.5, 1.0], 0.0).unwrap().off, 0.0);
        let past = open.home([0.5, 1.25], 0.0).unwrap().off;
        assert!((0.25..0.250_000_1).contains(&past), "{past}");
    }

    /// Review 1247G: lines `2^42 + 1` turns out along the wire and across it lie on the coil
    /// where the turns put them, within what they state.
    #[test]
    fn a_line_many_turns_out_is_read_at_its_exact_place() {
        let (s, p, q) = coil(10.0, 2.0);
        let id = FaceId::from_raw(0);
        let k = 4_398_046_511_105.0;
        let x = k * q;
        let home = |v: f64| fma(-k, q, v);
        let mut got = Vec::new();
        let along = Extent1d::new(x + 0.25 * q, x + 0.75 * q).unwrap();
        fitted_rows((&s, &p, id), Running::V, 1.25, along, &mut got).unwrap();
        let across = Extent1d::new(0.5, 2.5).unwrap();
        fitted_rows((&s, &p, id), Running::U, x + 0.25 * q, across, &mut got).unwrap();
        let [round, over] = &got[..] else {
            panic!("{got:?}");
        };
        for i in 0..=64 {
            let f = f64::from(i) / 64.0;
            let mix = |a: f64, b: f64| a + f * (b - a);
            let at = |e: &IsoPiece| e.curve.point(mix(e.interval.min(), e.interval.max()));
            let v = mix(home(along.min()), home(along.max()));
            for (piece, uv) in [
                (round, Point2::new(1.25, v)),
                (over, Point2::new(mix(0.5, 2.5), home(x + 0.25 * q))),
            ] {
                let within = piece.fit.unwrap().acc.length().mm();
                let off = at(piece).distance(s.point(uv));
                assert!(within <= 1e-5 && off <= within, "{f}: {off} past {within}");
            }
        }
    }

    /// Review 1247G: a line that ends past the net's by less than a piece of its own, on a wire
    /// of radius 200: the end is put on the net's, and what that moves it by is stated. An end
    /// past by more is a piece of its own.
    #[test]
    fn an_end_put_on_the_nets_is_paid_for() {
        let (s, p, q) = coil(1000.0, 200.0);
        let id = FaceId::from_raw(0);
        for (past, parts) in [(0.0, 1), (5e-10, 1), (1e-6, 2)] {
            for (lo, hi) in [(0.5 * q, q + past * q), (-past * q, 0.5 * q)] {
                let span = Extent1d::new(lo, hi).unwrap();
                let mut got = Vec::new();
                fitted_rows((&s, &p, id), Running::V, 1.25, span, &mut got).unwrap();
                assert_eq!(got.len(), parts, "{lo}..{hi}");
                if parts == 2 {
                    continue;
                }
                let within = got[0].fit.unwrap().acc.length().mm();
                // the wire's length past the end, read at the circle's speed
                let arc = 200.0 * std::f64::consts::TAU * past;
                assert!(within >= p.net_pad() + arc, "{within} {arc}");
                assert!(within <= p.net_pad() + 8.0 * arc + 1e-9, "{within} {arc}");
                for (t, asked) in [(got[0].interval.min(), lo), (got[0].interval.max(), hi)] {
                    let off = got[0]
                        .curve
                        .point(t)
                        .distance(s.point(Point2::new(1.25, asked)));
                    assert!(off <= within, "{lo}..{hi}: {off} past {within}");
                }
            }
        }
    }

    /// Boxes longer than a turn by a rounding, by the cut and ten million turns from it: a line's
    /// image holds the span asked for whole, its ends the surface's points there, and so does a
    /// line held at any value of the box; the flat test's image holds a whole turn.
    #[test]
    fn a_box_over_a_turn_images_each_line_where_it_is_asked() {
        let (a, b) = (Point3::new(3.0, 0.0, 0.0), Point3::new(5.0, 0.0, 2.0));
        let g = Curve::Line(Line::through(a, b).unwrap());
        let along = Extent1d::new(0.0, 1.0).unwrap();
        let r = Revolution::new(&g, along, Point3::ORIGIN, Vec3::Z).unwrap();
        let p = Procedural::new(r).unwrap();
        let id = FaceId::from_raw(0);
        // A parameter's rounding far from the cut moves the point by its step times the turn.
        let far = 1e7;
        for (lo, hi, spans) in [
            (-1e-12, 1.0 + 1e-14, [[-1e-12, 0.25], [0.75, 1.0 + 1e-14]]),
            (
                far,
                far + 1.000_005,
                [[far + 0.999_999, far + 1.000_005], [far, far + 0.25]],
            ),
        ] {
            let bx = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
            assert!(p.to_nurbs(&bx).is_err(), "{lo}..{hi} is over a turn");
            let near = 1e-12 + 64.0 * f64::EPSILON * hi;
            for [s0, s1] in spans {
                let span = Extent1d::new(s0, s1).unwrap();
                let over = line_box(&p, bx, Running::U, 0.5, span).unwrap();
                let net = p.to_nurbs(&over).unwrap();
                let piece = row(&net, Running::U, 0.5, span, id).unwrap();
                assert_eq!((piece.span, piece.interval), (span, span));
                for t in [s0, span.mid(), s1] {
                    let gap = piece.curve.point(t).distance(p.point(Point2::new(t, 0.5)));
                    assert!(gap <= near, "{lo}..{hi} at {t}: {gap}");
                }
            }
            for fixed in [lo, 0.5 * lo + 0.5 * hi, hi] {
                let over = line_box(&p, bx, Running::V, fixed, along).unwrap();
                let net = p.to_nurbs(&over).unwrap();
                let piece = row(&net, Running::V, fixed, along, id).unwrap();
                for t in [0.0, 1.0] {
                    let gap = piece
                        .curve
                        .point(t)
                        .distance(p.point(Point2::new(fixed, t)));
                    assert!(gap <= near, "{lo}..{hi} held at {fixed}: {gap}");
                }
            }
            let turn = p.to_nurbs(&whole_box(&p, bx)).unwrap().domain();
            assert_eq!((turn.min().x, turn.max().x), (0.0, 1.0));
        }
        // A box of a turn or less is taken as it is, also across the cut.
        for (lo, hi) in [(-1e-12, 0.25), (0.75, 1.0 + 1e-12), (0.0, 1.0)] {
            let bx = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
            assert_eq!(whole_box(&p, bx), bx);
            assert_eq!(line_box(&p, bx, Running::U, 0.5, bx.x_interval()), Some(bx));
        }
        // More than a turn asked for in one line is refused, not cut.
        let bx = Extent2d::from_bounds(-1e-12, 0.0, 1.0 + 1e-14, 1.0).unwrap();
        let over = line_box(&p, bx, Running::U, 0.5, bx.x_interval()).unwrap();
        assert!(p.to_nurbs(&over).is_err());
    }
}
