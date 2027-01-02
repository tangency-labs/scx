// Written for solidcorex. Apache-2.0.
//! A face read on its surface and trims for a measure (PF1397): its parameter box, the spans
//! of an iso-u line inside it, its surface's point, outward normal and area scale at a
//! parameter, and points along its trims in uv.
//!
//! From solidcore at 303f928276: `topology::face::p4::TrimmedFace` (`new`, `uv_bounds`,
//! `v_spans`, `sample`, `boundary_samples`) and its ops wrapper `measure::TrimmedFace`
//! with `Body::with_trimmed_face`.
//!
//! | pin | here |
//! |---|---|
//! | `TrimmedFace::new(kernel, brep, face, outward)`: makes missing uv trims under a lock | [`trimmed_face`]: a body's face always has its pcurves, so it is a view of `&Brep` |
//! | `outer_faceuse`: `None` for material on both sides; a sheet takes its upward use | [`trimmed_face`] refuses [`NoMaterialSide`](BodyqRefusal::NoMaterialSide) for both sides solid; a sheet faces along its surface's normal |
//! | the box: the stored uv domain of a rectangular trim, else the hull of the trim curves | [`TrimmedFace::uv_bounds`]: the extent the loops reach ([`Face::uv_extent`]) |
//! | `v_spans`: `face_classify_uv_line` over the box, the `Face`-class intervals | [`TrimmedFace::v_spans`]: the line cut where it meets a pcurve, each piece's middle placed by [`Face::contains_uv`] |
//! | `sample`: refused outside the natural domain; at a pole the limit normal | [`TrimmedFace::sample`]: the same; a NURBS pole's limit normal approached from the box's middle, `None` at a cone's apex |
//! | `boundary_samples(n)`: `n` in `2..=257` per oriented trim curve | [`TrimmedFace::boundary_samples`]: the same per use, along its sense; a collapsed use is its one point |

use scx_brep::{Brep, Face, FaceId, FaceSide, UseGeom, UvSide};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::math::UnitVec3;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::comb::Running;
use crate::error::{BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::face_chart::rectangular_trim;
use crate::geom::ABOVE;
use crate::reach::finite;
use scx_brep::Entity;

/// The fewest and most samples per trim curve [`TrimmedFace::boundary_samples`] takes, the
/// pin's (`2..=257`).
pub const BOUNDARY_SAMPLES: std::ops::RangeInclusive<u16> = 2..=257;

/// A face's surface at one parameter ([`TrimmedFace::sample`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FaceSample {
    /// The point.
    pub point: Point3,
    /// The unit normal out of the face's material (along the surface's normal for a sheet);
    /// `None` where the surface has none from any side (a cone's apex).
    pub normal: Option<UnitVec3>,
    /// The area scale `|S_u x S_v|`, in mm² per unit of parameter area: zero at a pole.
    pub jacobian: f64,
    /// The proof `normal` owes: `None` for a surface's own normal or a pole's certified
    /// limit; [`Owed::PoleNormalMean`] where it is the pin's sampled mean beside a pole whose
    /// limit cannot be read ([`NurbsSurface::pole_normal_or_mean`]).
    ///
    /// [`NurbsSurface::pole_normal_or_mean`]: scx_nurbs_surface::NurbsSurface::pole_normal_or_mean
    pub normal_owed: Option<Owed>,
}

/// A body face read on its surface and trims ([`trimmed_face`]).
#[derive(Debug, Clone, Copy)]
pub struct TrimmedFace<'a> {
    face: Face<'a>,
    bounds: Extent2d,
    rectangular: bool,
    reversed: bool,
}

/// Face `face` of `body`, ready to measure on its surface and trims.
///
/// # Errors
///
/// Refused for a face the body does not have, or one with material on both sides
/// ([`NoMaterialSide`](BodyqRefusal::NoMaterialSide)); a
/// [`Defect`](BodyqDefect::NoUvBox) for a face whose loops reach no finite uv box of some
/// width in both directions.
pub fn trimmed_face(body: &Brep, face: FaceId) -> Result<TrimmedFace<'_>, BodyqError> {
    let f = body
        .face(face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }))?;
    let (front, back) = (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    );
    if front && back {
        return Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { face }));
    }
    let no_box = BodyqError::Defect(BodyqDefect::NoUvBox { face });
    let bounds = f.uv_extent().ok_or(no_box)?;
    let (lo, hi) = (bounds.min(), bounds.max());
    let widths = [hi.x - lo.x, hi.y - lo.y];
    if !widths.iter().all(|w| w.is_finite() && *w > 0.0) {
        return Err(no_box);
    }
    Ok(TrimmedFace {
        face: f,
        bounds,
        rectangular: rectangular_trim(body, face, bounds),
        reversed: front,
    })
}

impl TrimmedFace<'_> {
    /// The face's parameter box: the extent its loops reach in uv.
    #[must_use]
    pub const fn uv_bounds(&self) -> Extent2d {
        self.bounds
    }

    /// The spans, in ascending `v`, of the iso-u line at `u` inside the face, within the
    /// box's `v` range: empty for a `u` outside the box. The line is cut where it meets a
    /// pcurve (a crossing halved to adjacent floats, a touch to the rounding of the pcurve's largest
    /// parameter; a stretch of a pcurve along the line cut at its ends), and a piece is kept when its middle is proved inside the
    /// face; kept pieces that meet are one span. A piece too short for the boundary's
    /// enclosures to place ([`UvSide::Near`]) is left out, as the pin leaves out its
    /// on-the-boundary intervals. A rectangular trim is its whole box, as the pin's.
    /// One unit of work per piece of a pcurve looked at.
    ///
    /// # Errors
    ///
    /// Refused for a `u` that is not finite; a [`Defect`](BodyqDefect::NoUvSide) where the
    /// boundary cannot place a piece; Exhausted or Cancelled.
    pub fn v_spans(
        &self,
        u: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Extent1d>, BodyqError> {
        line_spans(
            self.face,
            self.bounds,
            self.rectangular,
            Running::V,
            u,
            NearPieces::Leave,
            budget,
            stop,
        )
    }

    /// The surface's point, normal out of the face's material and area scale at `uv`.
    /// Where the surface's partials are parallel (a pole), the area scale is zero and a NURBS
    /// surface's normal is its limit approached from the middle of the face's box.
    ///
    /// # Errors
    ///
    /// Refused for a `uv` that is not finite
    /// ([`NotFinite`](BodyqRefusal::NotFinite)) or outside the surface's domain
    /// ([`OutOfRange`](BodyqRefusal::OutOfRange)); a [`Defect`](BodyqDefect::Surface) for
    /// a surface whose partials there are not finite.
    pub fn sample(&self, uv: Point2) -> Result<FaceSample, BodyqError> {
        finite(uv.x)?;
        finite(uv.y)?;
        let surface = self.face.surface();
        let domain = surface.domain();
        if !(in_domain(domain.u, uv.x) && in_domain(domain.v, uv.y)) {
            return Err(BodyqError::Refused(BodyqRefusal::OutOfRange));
        }
        let defect = BodyqError::Defect(BodyqDefect::Surface {
            face: self.face.id(),
        });
        let jet = surface.jet::<1>(uv, ABOVE);
        let (su, sv) = (jet.get(1, 0).ok_or(defect)?, jet.get(0, 1).ok_or(defect)?);
        let area = su.cross(sv);
        let jacobian = area.length();
        if !(jet.point().length().is_finite() && jacobian.is_finite()) {
            return Err(defect);
        }
        // A route by the point, not a fallback: where the surface has no normal of its own
        // (a pole), the one asked for is the limit there.
        let (normal, normal_owed) = match surface.normal(uv, ABOVE) {
            Some(n) => (Some(n), None),
            None => self
                .pole_normal(surface, uv)
                .map_or((None, None), |(n, o)| (Some(n), o)),
        };
        let normal = normal.map(|n| if self.reversed { -n } else { n });
        Ok(FaceSample {
            point: jet.point().to_point(),
            normal,
            normal_owed,
            jacobian: if area.normalized().is_some() {
                jacobian
            } else {
                0.0
            },
        })
    }

    /// A NURBS surface's limit normal at a pole `uv`, approached from the middle of the box
    /// (the pin's `evaluate_surface_normal` there), and the proof it owes. Not a fallback
    /// after a failure: a surface with no normal at a point has none to give, and the limit
    /// is the one asked. Where the limit cannot be read (a pole of order above three), the
    /// pin's `evaluate_normal_at_singularity` mean, owed [`Owed::PoleNormalMean`]: the named
    /// fork [`NurbsSurface::pole_normal_or_mean`] (site pending; every mode). `None` where
    /// neither answers (a refusal the face sample reports as no normal, as before).
    ///
    /// [`NurbsSurface::pole_normal_or_mean`]: scx_nurbs_surface::NurbsSurface::pole_normal_or_mean
    fn pole_normal(&self, surface: &Surface, uv: Point2) -> Option<(UnitVec3, Option<Owed>)> {
        let Surface::Nurbs(n) = surface else {
            return None;
        };
        let mid = self.bounds.mid();
        let dir = [mid.x - uv.x, mid.y - uv.y];
        let pole = n.pole_normal_or_mean(uv.to_array(), dir, 0.0).ok()?;
        let [x, y, z] = pole.normal();
        UnitVec3::checked(Vec3::new(x, y, z)).map(|u| (u, pole.owed()))
    }

    /// Points of the face's trims in uv: `per_use` points along each pcurve use in its
    /// sense, evenly in its parameter, both ends included, loop by loop; a collapsed use is
    /// its one point. They help find extremes; they do not enclose them.
    ///
    /// # Errors
    ///
    /// Refused for a count outside [`BOUNDARY_SAMPLES`]
    /// ([`Items`](BodyqRefusal::Items)); Cancelled.
    pub fn boundary_samples(&self, per_use: u16, stop: &Stop) -> Result<Vec<Point2>, BodyqError> {
        if !BOUNDARY_SAMPLES.contains(&per_use) {
            return Err(BodyqError::Refused(BodyqRefusal::Items {
                given: usize::from(per_use),
            }));
        }
        let last = f64::from(per_use - 1);
        let mut out = Vec::new();
        for l in self.face.loops() {
            for us in l.uses() {
                stop.check()?;
                match us.geom() {
                    UseGeom::Pcurve { curve, interval } => {
                        let (a, b) = match us.sense() {
                            Sense::Forward => (interval.min(), interval.max()),
                            Sense::Reversed => (interval.max(), interval.min()),
                        };
                        out.extend((0..per_use).map(|i| {
                            let s = f64::from(i) / last;
                            curve.point(a + s * (b - a))
                        }));
                    }
                    UseGeom::Point(p) => out.push(*p),
                }
            }
        }
        Ok(out)
    }
}

/// Whether `x` lies in the parameter range `d` defines.
fn in_domain(d: ParamDomain, x: f64) -> bool {
    match d {
        ParamDomain::Bounded(e) => (e.min()..=e.max()).contains(&x),
        ParamDomain::AtLeast { from, .. } => x >= from,
        ParamDomain::AtMost { to, .. } => x <= to,
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => true,
    }
}

/// Whether [`line_spans`] keeps a piece the face's boundary cannot place
/// ([`UvSide::Near`]): a piece along the boundary, or one too short to place.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum NearPieces {
    /// Left out, as the pin's measures leave out their on-the-boundary intervals.
    Leave,
    /// Kept, as the pin's iso curves keep a line that runs along a trim (`TrimSpan::lies_on`).
    Keep,
}

/// The spans, in ascending order of the running parameter, of the parameter line of `face`
/// whose other parameter is held at `fixed` ([`Running`] names the one that runs), inside the
/// face and within `bounds` (the face's uv box): empty for a `fixed` outside the box. The line
/// is cut where it meets a pcurve (a crossing halved to adjacent floats, a touch to the rounding
/// of the pcurve's largest parameter; a stretch of a pcurve along the line cut at its ends), and a piece is kept when its middle is
/// proved inside the face, or placed [`UvSide::Near`] and `near` keeps it; kept pieces that
/// meet are one span. A `rectangular` trim is its whole box. One unit of work per piece of a
/// pcurve looked at.
///
/// # Errors
///
/// Refused for a `fixed` that is not finite; a [`Defect`](BodyqDefect::NoUvSide) where the
/// boundary cannot place a piece; Exhausted or Cancelled.
#[allow(clippy::too_many_arguments)]
pub(crate) fn line_spans(
    face: Face<'_>,
    bounds: Extent2d,
    rectangular: bool,
    running: Running,
    fixed: f64,
    near: NearPieces,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Extent1d>, BodyqError> {
    finite(fixed)?;
    let (lo, hi) = (bounds.min(), bounds.max());
    let held = Held(running);
    if !(held.of(lo)..=held.of(hi)).contains(&fixed) {
        return Ok(Vec::new());
    }
    let (r0, r1) = (held.along(lo), held.along(hi));
    let whole = Extent1d::new(r0, r1).into_iter();
    if rectangular {
        return Ok(whole.collect());
    }
    let scale = [lo.x, lo.y, hi.x, hi.y]
        .iter()
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    let mut cuts = vec![r0, r1];
    for l in face.loops() {
        for us in l.uses() {
            stop.check()?;
            if let UseGeom::Pcurve { curve, interval } = us.geom() {
                let settled = meetings(
                    curve, *interval, held, fixed, scale, budget, stop, &mut cuts,
                )?;
                if !settled {
                    return Err(BodyqError::Unsupported(BodyqUnsupported::LineUndecided {
                        face: face.id(),
                    }));
                }
            }
        }
    }
    cuts.retain(|t| (r0..=r1).contains(t));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let id = face.id();
    let mut spans: Vec<Extent1d> = Vec::new();
    for w in cuts.windows(2) {
        let [a, b] = *w else { continue };
        let side = face
            .contains_uv(held.point(fixed, 0.5 * a + 0.5 * b))
            .ok_or(BodyqError::Defect(BodyqDefect::NoUvSide { face: id }))?;
        let kept = side == UvSide::Inside || (side == UvSide::Near && near == NearPieces::Keep);
        if !kept {
            continue;
        }
        match spans.last_mut() {
            Some(last) if last.max() == a => {
                if let Some(joined) = Extent1d::new(last.min(), b) {
                    *last = joined;
                }
            }
            _ => spans.extend(Extent1d::new(a, b)),
        }
    }
    Ok(spans)
}

/// Which coordinate of a uv point a parameter line holds, and which runs.
#[derive(Debug, Clone, Copy)]
struct Held(Running);

impl Held {
    /// The held coordinate of `x` (`x.x` while `v` runs, `x.y` while `u` runs).
    const fn pick<T: Copy>(self, x: T, y: T) -> T {
        match self.0 {
            Running::V => x,
            Running::U => y,
        }
    }

    /// The running coordinate of `x`.
    const fn pick_along<T: Copy>(self, x: T, y: T) -> T {
        match self.0 {
            Running::V => y,
            Running::U => x,
        }
    }

    fn of(self, p: Point2) -> f64 {
        self.pick(p.x, p.y)
    }

    /// The greatest size of the running coordinate of `d`.
    fn along_mag(self, d: Vec2<Ivl>) -> f64 {
        self.pick_along(d.x, d.y).mag()
    }

    fn along(self, p: Point2) -> f64 {
        self.pick_along(p.x, p.y)
    }

    /// The uv point with the held coordinate `fixed` and the running one `t`.
    fn point(self, fixed: f64, t: f64) -> Point2 {
        match self.0 {
            Running::V => Point2::new(fixed, t),
            Running::U => Point2::new(t, fixed),
        }
    }
}

/// The short pieces of no bounded speed [`meetings`] looks at in one pcurve. Halving down to the
/// last floats beside 0 takes about 1100 pieces for one place: room for three.
const UNBOUNDED: u32 = 4096;

/// Pushes onto `cuts` the running coordinate of every place where `curve` over `over` meets
/// the parameter line whose `held` coordinate is `fixed`: pieces whose held enclosure misses
/// `fixed` are set aside; a piece whose held coordinate is monotone (its derivative's
/// enclosure signed) meets it at most once, found by halving to adjacent floats, with an end
/// whose enclosure holds `fixed` cut too (a meeting at a vertex that rounding puts past the
/// end); a piece whose held enclosure is within rounding of `scale` of `fixed` runs along
/// the line and is cut at both ends; others are halved. A piece no longer than the rounding of
/// the range's largest parameter, over which the curve is also bounded (by its speed, or by its
/// box) to run no farther along the line than the rounding of `scale`, is not halved: it is cut
/// once (a touch), at the range's own end if it starts or stops there, else at its middle. So a
/// meeting in it is within that rounding of its cut. One that short with a longer run is divided
/// at a spline's own knot inside it, if it has one: a spline may run its whole length over a knot
/// span far shorter than that rounding. A piece with no float between its ends is cut at one of
/// them, the curve's parameter placing it no better.
///
/// `false` where that does not place a meeting: a spline runs more than `sqrt(EPSILON) scale`
/// between two neighbouring floats, or a curve whose speed has no bound (an angle round a pole)
/// leaves more than [`UNBOUNDED`] short pieces to look at.
#[allow(clippy::too_many_arguments)]
fn meetings(
    curve: &Curve2,
    over: Extent1d,
    held: Held,
    fixed: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
    cuts: &mut Vec<f64>,
) -> Result<bool, BodyqError> {
    let rounding = gamma(8) * scale;
    // No range is longer than twice its largest parameter, so 53 halvings get there. Without it a
    // touch at the parameter 0 goes on through the floats next to 0, which are too many to walk.
    let least = f64::EPSILON * over.min().abs().max(over.max().abs());
    let mut unbounded = 0;
    let mut stack = vec![(over.min(), over.max())];
    while let Some((a, b)) = stack.pop() {
        budget.charge(1)?;
        stop.check()?;
        let whole = curve.enclose_over(a, b);
        let e = held.pick(whole.x, whole.y);
        if !(e.lo <= fixed && fixed <= e.hi) {
            continue;
        }
        if e.hi - e.lo <= gamma(8) * e.mag() + rounding {
            cuts.extend([held.along(curve.point(a)), held.along(curve.point(b))]);
            continue;
        }
        let dj = curve.enclose_jet_over(a, b).d[0];
        let d = held.pick(dj.x, dj.y);
        if d.lo > 0.0 || d.hi < 0.0 {
            for t in [a, b] {
                let end = curve.enclose_over(t, t);
                let end = held.pick(end.x, end.y);
                if end.lo <= fixed && fixed <= end.hi {
                    cuts.push(held.along(curve.point(t)));
                }
            }
            let f = |t: f64| held.of(curve.point(t)) - fixed;
            let (fa, fb) = (f(a), f(b));
            if fa.signum() != fb.signum() {
                cuts.push(held.along(curve.point(halve(a, b, fa < 0.0, &f))));
            }
            continue;
        }
        let m = 0.5 * a + 0.5 * b;
        let splits = a < m && m < b;
        let short = b - a <= least;
        let speed = held.along_mag(dj);
        let box_runs = {
            let along = held.pick_along(whole.x, whole.y);
            along.hi - along.lo
        };
        // `min` passes over a speed that is not a number
        let runs = ((b - a) * speed).min(box_runs);
        if !splits || short && runs <= rounding {
            if !splits && matches!(curve, Curve2::Nurbs(_)) && runs > f64::EPSILON.sqrt() * scale {
                return Ok(false);
            }
            let t = match () {
                () if splits && a == over.min() => a,
                () if splits && b == over.max() => b,
                () => m,
            };
            cuts.push(held.along(curve.point(t)));
            continue;
        }
        if short && !speed.is_finite() {
            unbounded += 1;
            if unbounded > UNBOUNDED {
                return Ok(false);
            }
        }
        let m = if short {
            match curve {
                Curve2::Nurbs(n) => n.knot_vector().middle_between(a, b).unwrap_or(m),
                _ => m,
            }
        } else {
            m
        };
        stack.push((m, b));
        stack.push((a, m));
    }
    Ok(true)
}

/// The one sign change of `f` in `[a, b]` (`f(a)` negative when `low_negative`), halved to
/// adjacent floats; the end whose value is nearer zero.
fn halve(mut a: f64, mut b: f64, low_negative: bool, f: &impl Fn(f64) -> f64) -> f64 {
    loop {
        let m = 0.5 * a + 0.5 * b;
        if !(a < m && m < b) {
            break;
        }
        let v = f(m);
        if v == 0.0 {
            return m;
        }
        if (v < 0.0) == low_negative {
            a = m;
        } else {
            b = m;
        }
    }
    if f(a).abs() <= f(b).abs() { a } else { b }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
    use std::sync::Arc;

    use scx_curve::{Chart, ChartKind, Circle2, Curve, Ellipse, Ellipse2, OnChart};
    use scx_num::frame::{Frame, Frame2};
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    const R: f64 = 2.0;

    fn spline(points: [[f64; 2]; 3], weights: Option<Vec<f64>>) -> Curve2 {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        Curve2::Nurbs(Arc::new(
            NurbsCurve::new(knots, points.to_vec(), weights).unwrap(),
        ))
    }

    /// Curves whose held coordinate is greatest, [`R`], at one parameter of their range: what
    /// runs, the curve, its range and that parameter.
    fn touching() -> Vec<(Running, Curve2, [f64; 2], f64)> {
        let mm = Length::from_mm;
        let mut out = Vec::new();
        for sense in [Sense::Forward, Sense::Reversed] {
            for (over, t) in [
                ([0.0, 1.5], 0.0),
                ([-1.5, 0.0], 0.0),
                ([-1.0, 1.0], 0.0),
                ([0.0, 1.5], 1e-8),
                ([0.0, 1.5], 0.7),
                ([2.0, 3.5], 3.5),
            ] {
                let turned: f64 = if sense == Sense::Forward { -t } else { t };
                let (sin, cos) = scx_num::fmath::sin_cos(turned);
                let x = Vec2::new(cos, sin);
                let frame = Frame2::new(Point2::new(0.0, 0.0), x).unwrap();
                let circle = Circle2::new(frame, mm(R), sense).unwrap();
                out.push((Running::V, Curve2::Circle(circle), over, t));
            }
            let ellipse = Ellipse2::new(Frame2::WORLD, mm(R), mm(5.0), sense).unwrap();
            out.push((Running::V, Curve2::Ellipse(ellipse), [0.0, 1.5], 0.0));
        }
        let half = Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]);
        for (curve, t) in [
            (spline([[R, 0.0], [R, R], [0.0, R]], half.clone()), 0.0),
            (spline([[0.0, R], [R, R], [R, 0.0]], half), 1.0),
            (spline([[R, 0.0], [R, R], [0.0, 2.0 * R]], None), 0.0),
            (
                spline([[0.0, 0.0], [2.0 * R, R], [0.0, 2.0 * R]], None),
                0.5,
            ),
        ] {
            out.push((Running::V, curve, [0.0, 1.0], t));
        }
        // A first knot span of 1e-13 in a range of 1: the curve runs 9e-3 over the rounding of 1.
        let h = 1e-13;
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, h, h, 1.0, 1.0, 1.0]).unwrap();
        let points = [[0.0, 0.0], [4.0, 2.0], [0.0, 4.0], [-1.0, 5.0], [-2.0, 6.0]];
        let quick = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
        out.push((
            Running::V,
            Curve2::Nurbs(Arc::new(quick)),
            [0.0, 1.0],
            0.5 * h,
        ));
        // The section of the cylinder of radius `R` by the plane `z = x`, on the cylinder's chart.
        let (o, z) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(-1.0, 0.0, 1.0));
        let frame = Frame::new(o, z, Vec3::new(1.0, 0.0, 1.0)).unwrap();
        let long = mm(R * core::f64::consts::SQRT_2);
        let section = Ellipse::new(frame, long, mm(R), Sense::Forward).unwrap();
        let kind = ChartKind::Cylinder { radius: mm(R) };
        let chart = Chart::new(Frame::WORLD, Sense::Forward, kind).unwrap();
        for over in [[0.0, 1.0], [-1.0, 0.0], [-1.0, 0.7]] {
            let [a, b] = over;
            let ends = [Point2::new(R * a, R), Point2::new(R * b, R)];
            let range = Extent1d::new(a, b).unwrap();
            let on = OnChart::new(Curve::Ellipse(section), chart, range, ends).unwrap();
            out.push((Running::U, Curve2::OnChart(Arc::new(on)), over, 0.0));
        }
        out
    }

    /// A line that touches a curve at its start, its end or between them, and the lines up to
    /// two floats either side, are read in a few hundred pieces, and each cut lies by the touch.
    #[test]
    fn a_touch_is_read_in_a_few_hundred_pieces_wherever_it_lies() {
        for (i, (running, curve, [a, b], t)) in touching().into_iter().enumerate() {
            let held = Held(running);
            let over = Extent1d::new(a, b).unwrap();
            let touch = held.along(curve.point(t));
            for (fixed, meets) in [
                (R.next_down().next_down(), true),
                (R.next_down(), true),
                (R, true),
                (R.next_up(), false),
                (R.next_up().next_up(), false),
            ] {
                // The largest coordinate just above the radius, where the rounding of the
                // curve's enclosure is the wider one, and far above it.
                for scale in [1.01 * R, 10.0 * R] {
                    let (mut budget, mut cuts) = (Budget::new(500), Vec::new());
                    let stop = Stop::new();
                    let done = meetings(
                        &curve,
                        over,
                        held,
                        fixed,
                        scale,
                        &mut budget,
                        &stop,
                        &mut cuts,
                    );
                    assert_eq!(done, Ok(true), "{i} at {fixed}");
                    assert!(!meets || !cuts.is_empty(), "{i} at {fixed}");
                    for cut in cuts {
                        assert!((cut - touch).abs() < 1e-6, "{i} at {fixed}: {cut}");
                    }
                }
            }
        }
    }

    /// A spline that runs from `(0, 0)` out to `u = 2` and back to `(0, 4)` over its first knot
    /// span, `[at, at + h]`, and on to `(-2, 6)`, over `[0, 1]`: `u = 8 s (1 - s)`, `v = 4 s` there.
    fn quick(at: f64, h: f64) -> Curve2 {
        let (mut knots, mut points) = (vec![0.0; 3], vec![[0.0, 0.0]]);
        if at > 0.0 {
            points = vec![[-2.0, 0.0], [-1.0, 0.0], [0.0, 0.0]];
            knots.extend([at, at]);
        }
        points.extend([[4.0, 2.0], [0.0, 4.0], [-1.0, 5.0], [-2.0, 6.0]]);
        knots.extend([at + h, at + h, 1.0, 1.0, 1.0]);
        let knots = KnotVector::new(2, knots).unwrap();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    fn read(curve: &Curve2, fixed: f64, work: u64) -> (Result<bool, BodyqError>, Vec<f64>) {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let (mut budget, mut cuts) = (Budget::new(work), Vec::new());
        let (held, stop) = (Held(Running::V), Stop::new());
        let done = meetings(curve, over, held, fixed, 6.0, &mut budget, &stop, &mut cuts);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        (done, cuts)
    }

    /// A spline that crosses a line twice, 2 apart, inside a knot span however short: both
    /// crossings are cut, and nothing else; and its touch at `u = 2` is cut by `v = 2`.
    #[test]
    fn two_crossings_in_a_short_knot_span_are_both_cut() {
        // `f64::from_bits((1023 - e) << 52)` is 2^-e
        for e in [
            1_u64, 20, 44, 52, 53, 60, 80, 100, 101, 103, 104, 105, 106, 119, 160, 300, 900,
        ] {
            let curve = quick(0.0, f64::from_bits((1023 - e) << 52));
            let (done, cuts) = read(&curve, 1.5, 500);
            assert_eq!(done, Ok(true), "2^-{e}");
            let [one, three] = cuts.as_slice() else {
                panic!("2^-{e}: {cuts:?}");
            };
            assert!((one - 1.0).abs() < 1e-14 && (three - 3.0).abs() < 1e-14);
            for fixed in [2.0_f64.next_down(), 2.0] {
                let (done, cuts) = read(&curve, fixed, 500);
                assert_eq!(done, Ok(true), "2^-{e}");
                assert!(!cuts.is_empty(), "2^-{e}");
                for cut in cuts {
                    assert!((cut - 2.0).abs() < 1e-6, "2^-{e}: {cut}");
                }
            }
        }
    }

    /// The same span between two neighbouring floats: no parameter says where the line meets it,
    /// and it is not answered.
    #[test]
    fn a_span_with_no_float_inside_is_not_answered() {
        let (done, _) = read(&quick(0.5, 0.5_f64.next_up() - 0.5), 1.5, 500);
        assert_eq!(done, Ok(false));
    }
}
