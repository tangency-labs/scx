// Written for solidcorex. Apache-2.0.
//! Which side of a face the other body's material is on, where a face of the other body
//! meets it (research 72 §3.5 BQ2, §14.27): the Boolean's seeds (BO4).
//!
//! **Along a curve** ([`sides_along`]). Face `f` and the other body's face `g` meet along a
//! piece of their intersection. At a point `p` of it, with the curve's direction `T`, the
//! face runs off the curve along `w = n_f x T` (its *left*, seen from its front) and `-w`
//! (its *right*). Walking a distance `s` along `f` in direction `w`, the point's signed
//! height over `g` (along `g`'s natural normal `n_g`, positive in front) is, to second
//! order,
//!
//! ```text
//! d(s) = a s + b s^2,   a = w . n_g,
//!                       b = (II_f(w, w) (n_f . n_g) - II_g(w_g, w_g)) / 2,
//! ```
//!
//! where `II` is each surface's second fundamental form about its natural normal and `w_g`
//! is `w` projected into `g`'s tangent plane. The side of `g`, and so the other body's
//! region, on the left is the sign of `d` for small positive `s`, and on the right for
//! small negative `s`:
//!
//! - **A crossing** ([`Contact::Transversal`]): the sign of `a` on the left, the other on the
//!   right. A sample decides when the surfaces part by more than coincidence before the
//!   model meets `g` again, `a^2 > 4 |b| c` (SS4's depth rule, read locally), and `|a|` is
//!   past what the point's distance from either surface can turn the normals by.
//! - **A tangency** ([`Contact::Tangent`], SS4's one tangent piece where the surfaces part by
//!   no more than the tolerance): the sign of `b` on both sides. A sample decides when `b`
//!   is clear of rounding against the two curvatures, and of what the rounding of a NURBS
//!   surface's stored points can make of its second derivatives ([`Local::hidden`]); when it
//!   is not, the surfaces agree to second order across the curve and no side is read. Where
//!   the point is one of two crossings the tangency stands for and a face ends before the
//!   surfaces part by coincidence past the other, that side is not clear, and the other one is.
//!   The same where a net's knot lies on the way there: the model holds only on the piece whose
//!   bend it read at the point.
//!
//! Samples are taken at the span's middle, then its quarters, then its eighths (at most 7,
//! as BO2's); the first that decides answers. None deciding is
//! [`BodyqUnsupported::NoClearSide`], so the caller falls back to `classify_point`.
//!
//! **At a touch point** ([`side_at_touch`]): an isolated point where the faces touch. Both
//! normals are parallel there; the face lies on one side of `g` round the point when the
//! quadratic form `d(t) = (II_f(t, t) (n_f . n_g) - II_g(t, t)) / 2` over `f`'s tangent
//! plane is definite, and on that side.

use scx_brep::{Face, FaceSide, RegionId, Stage};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_ssi::analytic::Contact;
use scx_surface::Surface;

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::geom::ABOVE;

/// Where two faces of two bodies meet along a curve: a piece of their intersection, as
/// stage 4 of the Boolean keeps it (`scx-boolean`'s `Section`).
#[derive(Debug, Clone, Copy)]
pub struct Along<'a> {
    /// The curve, lying on both faces within `coincidence`.
    pub curve: &'a Curve,
    /// The piece's span of the curve's parameter, inside both faces.
    pub span: Extent1d,
    /// How the surfaces meet along it, as `scx_ssi::analytic::intersect` decided.
    pub contact: Contact,
    /// The pair's coincidence: `coincident(resolution, accuracy of f, accuracy of g)`, which
    /// the caller has per pair (a face's accuracy is derived in time linear in its uses).
    pub coincidence: Length,
}

/// The other body's region on each side of a face, along a curve.
///
/// *Left* is the side the face runs off the curve along `n x T`, where `n` is the face's
/// natural normal (towards its [`FaceSide::Front`]) and `T` the curve's direction of
/// increasing parameter: the face lies to the left of a use running along `T` seen from its
/// front, as a loop's uses run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Sides {
    /// The other body's region the face lies in on its left.
    pub left: RegionId,
    /// The other body's region the face lies in on its right.
    pub right: RegionId,
    /// Whether each side, left then right, is clear. One is not where a face ends, or the piece of a
    /// net read, before the two surfaces part there (the module's note on a tangency): the region is
    /// then the one past where they part, which the face may not reach.
    pub clear: [bool; 2],
}

/// The sample fractions of a span, in order: the middle, the quarters, the eighths (BO2's).
const SAMPLES: [f64; 7] = [0.5, 0.25, 0.75, 0.125, 0.375, 0.625, 0.875];

/// How far below the two curvatures `b` must stay to be rounding: a relative bound well
/// above the jets' few ulps.
const ROUNDING: f64 = 1e-9;

/// The other body's region on each side of `face` along `along`, where `other` (a face of
/// the other body) meets it (see the module's note for the method). `face` may be a
/// draft's face (only its surface and uv box are read); `other` is a finished operand's.
///
/// Two units of work per sample (one inversion onto each surface); `stop` is checked before
/// each. The same inputs give the same answer and work.
///
/// # Errors
///
/// - [`BodyqError::Unsupported`] with [`BodyqUnsupported::NoClearSide`] when no sample
///   decides: a crossing too shallow at every sample, surfaces agreeing to second order
///   across the curve, or no normal or tangent at any sample.
/// - [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`] from `budget` and `stop`.
/// - [`BodyqError::Defect`] when a face has no uv box or a NURBS surface's inversion fails
///   inside.
pub fn sides_along<S: Stage>(
    face: Face<'_, S>,
    other: Face<'_>,
    along: &Along<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sides, BodyqError> {
    let f = Sheet::of(face)?;
    let g = Sheet::of(other)?;
    match sides_on(&f, &g, along, budget, stop)? {
        Some(Read {
            sides: [left, right],
            clear,
        }) => Ok(Sides {
            left: other.shell(left).region().id(),
            right: other.shell(right).region().id(),
            clear,
        }),
        None => Err(no_clear_side(face, other)),
    }
}

/// The other body's region that `face` lies in round `at`, an isolated point where `other`
/// (a face of the other body) touches it (see the module's note for the method).
///
/// Two units of work (one inversion onto each surface).
///
/// # Errors
///
/// - [`BodyqError::Refused`] for a point with a coordinate that is not finite.
/// - [`BodyqError::Unsupported`] with [`BodyqUnsupported::NoClearSide`] when the face does
///   not lie on one side round the point: the form is indefinite (the surfaces cross there)
///   or within rounding of singular, or a surface has no normal there.
/// - [`BodyqError::Exhausted`], [`BodyqError::Cancelled`] and [`BodyqError::Defect`] as
///   [`sides_along`].
pub fn side_at_touch<S: Stage>(
    face: Face<'_, S>,
    other: Face<'_>,
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<RegionId, BodyqError> {
    if !(at.x.is_finite() && at.y.is_finite() && at.z.is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    let f = Sheet::of(face)?;
    let g = Sheet::of(other)?;
    match side_at(&f, &g, at, budget, stop)? {
        Some(side) => Ok(other.shell(side).region().id()),
        None => Err(no_clear_side(face, other)),
    }
}

fn no_clear_side<S: Stage>(face: Face<'_, S>, other: Face<'_>) -> BodyqError {
    BodyqError::Unsupported(BodyqUnsupported::NoClearSide {
        face: face.id(),
        other: other.id(),
    })
}

/// A surface and the uv window its feet are placed in (a face's uv box).
pub(crate) struct Sheet<'a> {
    pub(crate) surface: &'a Surface,
    pub(crate) window: Option<Extent2d>,
    /// The face, for errors.
    pub(crate) face: scx_brep::FaceId,
}

impl<'a> Sheet<'a> {
    fn of<S: Stage>(face: Face<'a, S>) -> Result<Self, BodyqError> {
        let window = face
            .uv_box()
            .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
        Ok(Self {
            surface: face.surface(),
            window: Some(window),
            face: face.id(),
        })
    }

    /// The surface's local shape at its foot of `p`: one unit of work. `None` where it has
    /// no normal, or its partials do not span the tangent plane (a pole).
    fn local(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Local>, BodyqError> {
        budget.charge(1)?;
        let foot = self
            .surface
            .invert(p, None, self.window.as_ref(), budget, stop)
            .map_err(|e| BodyqError::of_surface(e, self.face))?
            .into_foot();
        Ok(Local::at(self.surface, foot.at))
    }

    /// Whether the window runs on from `at` along the tangent vector `t` to its end, to first
    /// order (a window of a whole turn runs on past its seam).
    fn runs_on(&self, at: &Local, t: Vec3) -> bool {
        let [du, dv] = at.in_partials(t);
        let d = self.surface.domain();
        let within = |d: ParamDomain, w: Extent1d, x: f64| {
            w.contains_value(x, 0.0)
                || matches!(d, ParamDomain::Periodic { period, .. } if w.length() >= period)
        };
        self.window.as_ref().is_none_or(|w| {
            within(d.u, w.x_interval(), at.at.x + du) && within(d.v, w.y_interval(), at.at.y + dv)
        })
    }

    /// Whether the piece of a net that `at` was read on (the one above a knot at `at`) holds all of the
    /// way along the tangent vector `t`, to first order: no knot on the way, whatever joins there. A
    /// closed form is one piece, and so is a procedural surface here, whose kinks are not asked.
    // perf: a search of the knots, only for a net beside one of two crossings that a tangency stands for.
    fn one_piece(&self, at: &Local, t: Vec3) -> bool {
        let Surface::Nurbs(net) = self.surface else {
            return true;
        };
        let step = at.in_partials(t);
        [(ParamAxis::U, at.at.x), (ParamAxis::V, at.at.y)]
            .into_iter()
            .zip(step)
            .all(|((axis, x), d)| {
                // going down from a knot leaves the piece above it at once
                let lo = if d < 0.0 { x + d } else { x };
                let hi = if d < 0.0 { x.next_up() } else { x + d };
                d == 0.0 || !breaks_between(net, axis, lo, hi)
            })
    }
}

/// Whether a knot line of `net` across `axis` lies strictly between `lo` and `hi`, or none can be told
/// ([`Surface::piece_breaks`] lists them).
// perf: a binary search of the knots, on whichever copy of a closed net the way lies.
fn breaks_between(net: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> bool {
    if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
        return true;
    }
    net.knot_line_between(axis, lo, hi).unwrap_or(true)
}

/// A surface's normal and second fundamental form at a point.
#[derive(Debug, Clone, Copy)]
struct Local {
    /// The foot, in the surface's uv.
    at: Point2,
    /// The natural unit normal.
    n: Vec3,
    su: Vec3,
    sv: Vec3,
    /// `S_uu . n`, `S_uv . n`, `S_vv . n`.
    l: f64,
    m: f64,
    nn: f64,
    /// The first fundamental form `E`, `F`, `G` and its determinant.
    e: f64,
    f: f64,
    g: f64,
    det: f64,
}

impl Local {
    /// The shape at `uv`. Where the partials do not span the tangent plane (a sphere's pole,
    /// a NURBS surface's collapsed edge), the form is read a step [`NUDGE`] into the domain
    /// (its own normal there, which the curvature of the small `u` circle needs), with the
    /// normal at `uv` kept: exact on a sphere (every direction is a principal one), and off
    /// by the step times the curvature's change elsewhere.
    fn at(s: &Surface, uv: Point2) -> Option<Self> {
        let n = s.normal(uv, ABOVE)?.as_vec();
        Self::form(s, uv).or_else(|| {
            let shape = Self::form(s, inward(s, uv))?;
            Some(Self { at: uv, n, ..shape })
        })
    }

    fn form(s: &Surface, uv: Point2) -> Option<Self> {
        let n = s.normal(uv, ABOVE)?.as_vec();
        let j = s.jet::<2>(uv, ABOVE);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = e * g - f * f;
        // Partials too near parallel to solve for a tangent's coordinates.
        if det.is_nan() || det <= 1e-24 * (e * g) || !det.is_finite() {
            return None;
        }
        Some(Self {
            at: uv,
            n,
            su,
            sv,
            l: suu.dot(n),
            m: suv.dot(n),
            nn: svv.dot(n),
            e,
            f,
            g,
            det,
        })
    }

    /// The tangent vector `t` in the partials (its part along the normal is ignored).
    fn in_partials(&self, t: Vec3) -> [f64; 2] {
        let (tu, tv) = (t.dot(self.su), t.dot(self.sv));
        [
            (self.g * tu - self.f * tv) / self.det,
            (self.e * tv - self.f * tu) / self.det,
        ]
    }

    /// `II(t, t)` for a tangent vector `t` (its part along the normal is ignored).
    fn second(&self, t: Vec3) -> f64 {
        let [alpha, beta] = self.in_partials(t);
        alpha * alpha * self.l + 2.0 * alpha * beta * self.m + beta * beta * self.nn
    }

    /// How large `II(t, t)` of a surface that is flat along `t` may read by rounding alone: 0
    /// for a closed form, whose curvature is a stored number. A NURBS surface's second
    /// derivatives are sums of its points by the basis's, whose absolute values sum to at most
    /// `4 p (p - 1) / h^2` over a span of width `h` (`2 p / h` for a first derivative, twice
    /// the degree over the least knot difference at each step), so points known to a rounding
    /// `r` leave `r` times that. Where the span past a flat one leaves a plane with equal
    /// curvature, turned off the axes, `b` is all of this kind (PF7486: 1e-16 to either side,
    /// which seeded a plate's wall inside the box it leaves).
    // perf: one pass over a net's points per sample of a tangent curve on a NURBS face.
    fn hidden(&self, s: &Surface, t: Vec3) -> f64 {
        let Surface::Nurbs(n) = s else { return 0.0 };
        let size = n
            .points()
            .rows()
            .flatten()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        let uneven = n.weights().map_or(1.0, |w| {
            let (lo, hi) = w
                .rows()
                .flatten()
                .fold((f64::INFINITY, 0.0_f64), |(lo, hi), &w| {
                    (lo.min(w), hi.max(w))
                });
            hi / lo
        });
        let r = rounding_of_copies(size).mm() * uneven;
        // The sums of the basis's first and second derivatives, in absolute value.
        let sums = |axis: ParamAxis, x: f64| {
            let p = n.degree(axis);
            let k = n.knots(axis);
            let above = k
                .partition_point(|&k| k <= x)
                .min(k.len().saturating_sub(p + 1))
                .max(p + 1);
            let h = match (above.checked_sub(1).and_then(|i| k.get(i)), k.get(above)) {
                (Some(a), Some(b)) if b > a => b - a,
                _ => return (f64::INFINITY, f64::INFINITY),
            };
            #[expect(clippy::cast_precision_loss, reason = "a degree")]
            let p = p as f64;
            (2.0 * p / h, 4.0 * p * (p - 1.0).max(0.0) / (h * h))
        };
        let ((u1, u2), (v1, v2)) = (sums(ParamAxis::U, self.at.x), sums(ParamAxis::V, self.at.y));
        let (tu, tv) = (t.dot(self.su), t.dot(self.sv));
        let alpha = ((self.g * tu - self.f * tv) / self.det).abs();
        let beta = ((self.e * tv - self.f * tu) / self.det).abs();
        r * (alpha * alpha * u2 + 2.0 * alpha * beta * u1 * v1 + beta * beta * v2)
    }
}

/// How far into the domain a pole's form is read, in uv (a quarter turn per unit on the
/// analytic kinds, D13): `1e-5` keeps the solve's rounding (about `1e-16 / NUDGE`) well
/// below [`ROUNDING`].
const NUDGE: f64 = 1e-5;

/// `uv` stepped [`NUDGE`] towards the middle of each bounded direction of the surface's
/// domain, and up in each other direction.
fn inward(s: &Surface, uv: Point2) -> Point2 {
    let step = |d: ParamDomain, x: f64| match d {
        ParamDomain::Bounded(e) if x > e.mid() => x - NUDGE,
        _ => x + NUDGE,
    };
    let d = s.domain();
    Point2::new(step(d.u, uv.x), step(d.v, uv.y))
}

/// The side of `g` in front of a positive height.
const fn side_of(positive: bool) -> FaceSide {
    if positive {
        FaceSide::Front
    } else {
        FaceSide::Back
    }
}

/// The sides of `g` that a face lies on, left then right, and whether each is clear
/// ([`Sides::clear`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Read {
    pub(crate) sides: [FaceSide; 2],
    pub(crate) clear: [bool; 2],
}

/// The side of `g` that `f` lies on, left then right, along `along`, and whether each is
/// clear ([`Sides::clear`]); `None` when no sample decides.
pub(crate) fn sides_on(
    f: &Sheet<'_>,
    g: &Sheet<'_>,
    along: &Along<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Read>, BodyqError> {
    let c = along.coincidence.mm().max(0.0);
    let (t0, len) = (along.span.min(), along.span.length());
    for k in SAMPLES {
        stop.check()?;
        let t = t0 + len * k;
        let jet = along.curve.jet::<1>(t, Approach::Above);
        let p = jet.point;
        let [dir] = jet.d;
        let (Some(lf), Some(lg)) = (f.local(p, budget, stop)?, g.local(p, budget, stop)?) else {
            continue;
        };
        let Some(w) = lf.n.cross(dir).normalized() else {
            continue;
        };
        let w = w.as_vec();
        let a = w.dot(lg.n);
        let kf = lf.second(w);
        let wg = w - lg.n * a;
        let kg = lg.second(wg);
        let b = 0.5 * (kf * lf.n.dot(lg.n) - kg);
        let curvature = kf.abs() + kg.abs();
        // The point lies within `c` of both surfaces, which turns each normal by up to its
        // curvature times `c`: past that, and parting by more than `c` before meeting again,
        // the surfaces cross. Each bend may be `hidden` larger than it reads.
        let clear = |hidden: f64| {
            a.abs() > (curvature + 2.0 * hidden) * c && a * a > 4.0 * (b.abs() + hidden) * c
        };
        let crossing = || {
            let left = side_of(a > 0.0);
            Read {
                sides: [left, left.other()],
                clear: [true; 2],
            }
        };
        match along.contact {
            Contact::Transversal => {
                if clear(0.0) {
                    return Ok(Some(crossing()));
                }
            }
            Contact::Tangent => {
                let hidden = 0.5 * (lf.hidden(f.surface, w) + lg.hidden(g.surface, wg));
                // PF1743: a piece stage 4 labels tangent (a crossing within the pin's 2
                // degrees) that clearly crosses at the sample is read as the crossing it is. A
                // slope of rounding alone (1e-14) is one only against a bend read as exactly
                // none, which `hidden` stops (PF7486).
                if clear(hidden) {
                    return Ok(Some(crossing()));
                }
                // PF7411: a sample past what the point's error turns the normals by is one
                // crossing of two that part by no more than `c` between them. Towards the
                // second the side is `b`'s only past it, where the surfaces part by `c`: where a
                // face ends before that (a spline wall whose rim is the second crossing) that
                // side is not clear. Away from it the surfaces part at once, `b`'s way.
                let mut sure = [true; 2];
                if a.abs() > curvature * c && b != 0.0 {
                    let past = -0.5 * a / b * (1.0 + (1.0 + 4.0 * b.abs() * c / (a * a)).sqrt());
                    // PF12231: nor where another piece of a net begins on the way, of which the bend read
                    // at `p` says nothing (a spline wall that comes back out of a plane just past the
                    // knot at which it starts to bend).
                    let holds =
                        |s: &Sheet<'_>, at: &Local, t: Vec3| s.runs_on(at, t) && s.one_piece(at, t);
                    if !holds(f, &lf, w * past) || !holds(g, &lg, wg * past) {
                        // `w` points to the left
                        sure = [past < 0.0, past > 0.0];
                    }
                }
                if b.abs() > ROUNDING * curvature + hidden {
                    let both = side_of(b > 0.0);
                    return Ok(Some(Read {
                        sides: [both; 2],
                        clear: sure,
                    }));
                }
            }
        }
    }
    Ok(None)
}

/// The side of `g` that `f` lies on round the touch point `at`; `None` when it does not lie
/// on one side clearly.
pub(crate) fn side_at(
    f: &Sheet<'_>,
    g: &Sheet<'_>,
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceSide>, BodyqError> {
    stop.check()?;
    let (Some(lf), Some(lg)) = (f.local(at, budget, stop)?, g.local(at, budget, stop)?) else {
        return Ok(None);
    };
    // An orthonormal basis of f's tangent plane.
    let Some(e1) = lf.su.normalized() else {
        return Ok(None);
    };
    let e1 = e1.as_vec();
    let e2 = lf.n.cross(e1);
    let dot = lf.n.dot(lg.n);
    let q = |t: Vec3| {
        let tg = t - lg.n * t.dot(lg.n);
        let (kf, kg) = (lf.second(t), lg.second(tg));
        (0.5 * (kf * dot - kg), kf.abs() + kg.abs())
    };
    let (q11, s1) = q(e1);
    let (q22, s2) = q(e2);
    let (qd, _) = q(e1 + e2);
    // The polarisation of the form: q(e1 + e2) = q11 + 2 q12 + q22.
    let q12 = 0.5 * (qd - q11 - q22);
    // The eigenvalues of [[q11, q12], [q12, q22]].
    let mean = 0.5 * (q11 + q22);
    let half = (0.25 * (q11 - q22) * (q11 - q22) + q12 * q12).sqrt();
    let (lo, hi) = (mean - half, mean + half);
    let floor = ROUNDING * (s1 + s2);
    if lo > floor {
        Ok(Some(FaceSide::Front))
    } else if hi < -floor {
        Ok(Some(FaceSide::Back))
    } else {
        Ok(None)
    }
}

#[cfg(test)]
impl<'a> Sheet<'a> {
    /// A whole surface, for the tests.
    pub(crate) const fn whole(surface: &'a Surface) -> Self {
        Self {
            surface,
            window: None,
            face: scx_brep::FaceId::from_raw(0),
        }
    }
}

#[cfg(test)]
#[path = "side_tests.rs"]
mod tests;
