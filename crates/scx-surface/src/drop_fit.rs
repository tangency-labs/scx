// Written for solidcorex. Apache-2.0.
//! A curve dropped square onto a surface where its drop has no closed form ([`fit_drop`]):
//! the drop fitted as a cubic B-spline, its distance from the exact drop proved (row PF2963;
//! the pin's `drop_curves`, `solidcore-ops/src/sweep.rs`, over `DropAndTrimCurve` and
//! `LiftCurve`).
//!
//! The drop takes each point `p` of the curve to its foot on the surface, the nearest point,
//! which every kind here gives in closed form in `p`'s meridian half-plane:
//!
//! | surface | foot of `p` (`q = p - o`, `h = q . z`, `w = q - h z`) | no single foot |
//! |---|---|---|
//! | cylinder, radius `r` | `o + h z + r w / abs(w)` | on the axis |
//! | sphere, radius `r` | `o + r q / abs(q)` | at the centre |
//! | ring torus, radii `R > r` | `c + r (p - c) / abs(p - c)`, `c = o + R w / abs(w)` the near centre | on the axis or on the centre circle |
//!
//! [`fit_drop`] fits `foot(curve(t))` over the curve's extent with FT3's halving search
//! ([`fit_within`]) at the curve's own parameter, every span's distance from it certified
//! (the foot is evaluated over intervals and jets as the fit's certificate asks), within the
//! approximation tolerance, half the zone (the pin drops within its `tolerance` and lifts
//! within it again). The fit leaves and reaches its ends along the drop's own tangent there,
//! so the drop of a closed curve closes smoothly. The fit is the whole drop in one piece: the
//! surface's seam is the face's to cut, not the drop's (the imprint fits the pcurve).
//!
//! A curve that meets the set of no single foot has a drop that is not a curve there:
//! [`DropFitError::NoSingleFoot`] where a sample of the curve is within the zone of it,
//! [`DropFitError::Unproven`] where the search ends short of the aim (a curve that passes
//! close to it).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `DropAndTrimCurve` over the face's parameter box: a march of drop points, each span accepted by its sampled `TestSpanAccuracy`, split where the drop leaves the box or crosses the seam | the foot in closed form at every parameter, one fit over the curve's extent, each span's distance proved; no box (the faces' trims cut the drop) |
//! | `LiftCurve` of each traced uv curve to 3-D within `tolerance` | the fit is in 3-D; its pcurve is the imprint's ([`fit_pcurve`](crate::fit_pcurve)) |
//! | a cone, a NURBS or another parametric surface | not taken here: [`DropFitError::NoFitter`] |

use std::sync::Arc;

use scx_curve::{Curve, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_num::trig::Trig;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, fit_within};

use crate::Surface;
use crate::pcurve::{CurveKind, DENSE, SurfaceKind};
use crate::project::Projected;

/// Why [`fit_drop`] gives no drop.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum DropFitError {
    /// The surface is not one the fitter takes (a cone, a spindle torus, a NURBS or another
    /// parametric surface): the drop still needs a fitter there.
    NoFitter {
        /// The curve's kind.
        curve: CurveKind,
        /// The surface's kind.
        surface: SurfaceKind,
    },
    /// A point of the curve is within the zone of the points with no single foot (a
    /// cylinder's or torus's axis, a sphere's centre, a torus's centre circle).
    NoSingleFoot,
    /// The fit's search ended with its bound past the approximation tolerance.
    Unproven {
        /// The fit's bound.
        bound: f64,
        /// Why the search stopped.
        ended: Ended,
    },
    /// The fitter refused, ran out of budget or was stopped.
    Fit(FitError),
}

impl From<FitError> for DropFitError {
    fn from(e: FitError) -> Self {
        Self::Fit(e)
    }
}

/// The closed-form foot of each kind [`fit_drop`] takes: `o` and `z` the axis, `r` the
/// radius, `major` a torus's major radius.
#[derive(Clone, Copy, Debug)]
enum Foot {
    Cylinder {
        o: Point3,
        z: Vec3,
        r: f64,
    },
    Sphere {
        o: Point3,
        r: f64,
    },
    Torus {
        o: Point3,
        z: Vec3,
        major: f64,
        r: f64,
    },
}

impl Foot {
    fn of(s: &Surface) -> Option<Self> {
        match s {
            Surface::Cylinder(c) => {
                let a = c.axes();
                Some(Self::Cylinder {
                    o: a.o,
                    z: a.z,
                    r: c.radius().mm(),
                })
            }
            Surface::Sphere(sp) => Some(Self::Sphere {
                o: sp.axes().o,
                r: sp.radius().mm(),
            }),
            // A ring torus: a spindle's near meridian circle crosses the other's.
            Surface::Torus(t) if t.major().mm() > t.minor().mm() => {
                let a = t.axes();
                Some(Self::Torus {
                    o: a.o,
                    z: a.z,
                    major: t.major().mm(),
                    r: t.minor().mm(),
                })
            }
            _ => None,
        }
    }

    /// The foot of `p` over any scalar (module docs' table).
    fn at<T: Trig>(self, p: [T; 3]) -> [T; 3] {
        let lift = |v: Point3| [T::lift(v.x), T::lift(v.y), T::lift(v.z)];
        let sub = |a: [T; 3], b: [T; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let len = |a: [T; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        // `a + k b`
        let along =
            |a: [T; 3], k: T, b: [T; 3]| [a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2]];
        // `q - (q . z) z` and `q . z`
        let split = |q: [T; 3], z: Vec3| {
            let z = [T::lift(z.x), T::lift(z.y), T::lift(z.z)];
            let h = q[0] * z[0] + q[1] * z[1] + q[2] * z[2];
            ([q[0] - h * z[0], q[1] - h * z[1], q[2] - h * z[2]], h, z)
        };
        match self {
            Self::Cylinder { o, z, r } => {
                let o = lift(o);
                let (w, h, z) = split(sub(p, o), z);
                let k = T::lift(r) / len(w);
                along(along(o, h, z), k, w)
            }
            Self::Sphere { o, r } => {
                let o = lift(o);
                let q = sub(p, o);
                along(o, T::lift(r) / len(q), q)
            }
            Self::Torus { o, z, major, r } => {
                let o = lift(o);
                let (w, _, _) = split(sub(p, o), z);
                let c = along(o, T::lift(major) / len(w), w);
                let d = sub(p, c);
                along(c, T::lift(r) / len(d), d)
            }
        }
    }

    /// How far `p` stands from the points with no single foot.
    fn clearance(self, p: Point3) -> f64 {
        let off_axis = |o: Point3, z: Vec3| {
            let q = p - o;
            (q - z * q.dot(z)).length()
        };
        match self {
            Self::Cylinder { o, z, .. } => off_axis(o, z),
            Self::Sphere { o, .. } => (p - o).length(),
            Self::Torus { o, z, major, .. } => {
                let q = p - o;
                let h = q.dot(z);
                let rho = (q - z * h).length();
                rho.min(scx_num::fmath::hypot(rho - major, h))
            }
        }
    }
}

/// `foot(curve(t))` over the extent, for the fit.
struct Dropped<'a> {
    foot: Foot,
    curve: &'a Curve,
    over: Extent1d,
    breaks: Vec<f64>,
}

impl CurveFn<3> for Dropped<'_> {
    fn domain(&self) -> Extent1d {
        self.over
    }

    fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let p = self.curve.point_over(t);
        self.foot.at([p.x, p.y, p.z])
    }
}

/// `c` over `ce` dropped onto `s` (each point to its nearest point on the surface), fitted
/// where [`drop_curve`](crate::drop_curve) has no closed form (module docs): one piece, a
/// cubic B-spline at `c`'s own parameter over `ce`, within `res.approx()` of the exact drop
/// at every parameter, proved.
///
/// # Errors
///
/// [`DropFitError::NoFitter`] for a cone, a spindle torus, a NURBS or another parametric
/// surface; [`DropFitError::NoSingleFoot`] for a curve that meets (within the zone) the
/// points with no single foot; [`DropFitError::Unproven`] when the search ends past the aim;
/// [`DropFitError::Fit`] for the fitter's refusals, the budget and the stop flag.
pub fn fit_drop(
    c: &Curve,
    ce: Extent1d,
    s: &Surface,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Projected, DropFitError> {
    let Some(foot) = Foot::of(s) else {
        return Err(DropFitError::NoFitter {
            curve: CurveKind::of(c),
            surface: SurfaceKind::of(s),
        });
    };
    let zone = res.zone().mm();
    // A cheap early answer for a curve through the set of no single foot, where the fit
    // would halve on to its cap or meet a point with no foot: the clearance's least value,
    // read at even samples and each local least one refined by a golden-section search
    // over its two neighbouring steps. The certificate below decides the rest.
    if least_clearance(foot, c, ce) <= zone {
        return Err(DropFitError::NoSingleFoot);
    }
    let breaks = match c {
        Curve::Nurbs(n) => n
            .knots()
            .iter()
            .copied()
            .filter(|&k| ce.min() < k && k < ce.max())
            .collect(),
        _ => Vec::new(),
    };
    let source = Dropped {
        foot,
        curve: c,
        over: ce,
        breaks,
    };
    // The drop's own tangent at an end, from its jet.
    let held = |t: f64| {
        let d = source
            .eval(Jet2::variable(Ivl::from(t)))
            .map(|x| x.d1.mid());
        let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        (n.is_finite() && n > 0.0).then_some(d)
    };
    let aim = FitAim {
        within: res.approx().mm(),
        degree: 3,
        start: held(ce.min()),
        end: held(ce.max()),
    };
    let fitted = match fit_within(&source, &aim, budget, stop) {
        // The foot is undefined only on the set of no single foot.
        Err(FitError::SourceNotFinite { .. }) => return Err(DropFitError::NoSingleFoot),
        r => r?,
    };
    if fitted.ended != Ended::Within {
        return Err(DropFitError::Unproven {
            bound: fitted.bound,
            ended: fitted.ended,
        });
    }
    Ok(Projected {
        curve: Curve::Nurbs(Arc::new(fitted.curve)),
        extent: ce,
        from: ce,
        kept: Some(ParamShift::NONE),
    })
}

/// The least clearance of the curve over `ce`: [`DENSE`] even samples, each sample lower
/// than both neighbours refined by golden section over the steps either side (the clearance
/// is a distance, continuous along the curve).
fn least_clearance(foot: Foot, c: &Curve, ce: Extent1d) -> f64 {
    const STEPS: usize = 48;
    #[allow(clippy::cast_precision_loss)]
    let at = |i: usize| ce.min() + (ce.max() - ce.min()) * (i as f64) / ((DENSE - 1) as f64);
    let f = |t: f64| foot.clearance(c.point(t));
    let v: Vec<f64> = (0..DENSE).map(|i| f(at(i))).collect();
    let mut least = v.iter().copied().fold(f64::INFINITY, f64::min);
    let g = (5f64.sqrt() - 1.0) / 2.0;
    for (i, &here) in v.iter().enumerate() {
        let lo = i.saturating_sub(1);
        let hi = (i + 1).min(DENSE - 1);
        let beside = |j: usize| v.get(j).copied().unwrap_or(f64::INFINITY);
        if beside(lo) < here || beside(hi) < here {
            continue;
        }
        let (mut a, mut b) = (at(lo), at(hi));
        let (mut x, mut y) = (b - g * (b - a), a + g * (b - a));
        let (mut fx, mut fy) = (f(x), f(y));
        for _ in 0..STEPS {
            if fx < fy {
                b = y;
                (y, fy) = (x, fx);
                x = b - g * (b - a);
                fx = f(x);
            } else {
                a = x;
                (x, fx) = (y, fy);
                y = a + g * (b - a);
                fy = f(y);
            }
        }
        least = least.min(fx).min(fy);
    }
    least
}
