// Written for solidcorex. Apache-2.0.
//! The tacnode of a ring torus and a cylinder square to its axis (pin
//! `intersect/surface_intersector/p3.rs::SurfaceIntersector::step_on_torus_cylinder_tacnode`,
//! #30927): the cylinder's extreme generator touches the torus's flat top or bottom circle at
//! one point `P*`, the radii differ, and two smooth branches of the intersection meet there
//! tangentially, all four half-branches ending at `P*`.
//!
//! Both surfaces share their tangent plane at `P*` and have zero normal curvature along the
//! cylinder's axis there, so their relative second fundamental form is semi-definite: the
//! survey's node judge proves neither a touch nor a crossing ([`touch_end::Contact`]) and the
//! square about `P*` stays unresolved. The pin reads the geometry instead: in the frame at `P*`
//! with `e_x` along the cylinder's axis, `e_y` toward the torus's axis and `e_z` into both
//! bodies, `z = s^2` gives `y(s) = tau s sqrt(2 r_c - s^2)`, `rho(s) = R + sigma s sqrt(2 r_t -
//! s^2)` and `x^2 = (a_t + a_c)(2 R + a_t - a_c)`, increasing in `s` near 0, so each branch
//! runs to `x = 0`, the contact. Here the contact is a touch end of the march
//! ([`TouchEnd`]): the point the four half-branches arrive at and are joined, as at a proved
//! crossing node. The test is the pin's, with its rounding (`gamma(64)` of the scale).
//!
//! [`touch_end::Contact`]: super::touch_end::Contact

use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos, hypot};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, SurfaceError};

use super::touch_end::TouchEnd;
use crate::error::SsiError;

/// The contact `P*` of a torus and a cylinder meeting in a tacnode, and the reach about it
/// within which the branches lie within the coincidence of the cylinder's generator through
/// it.
#[derive(Clone, Copy, Debug)]
pub(super) struct Tacnode {
    star: Point3,
    /// The pin's frame at `P*`: along the cylinder's axis, toward the torus's axis, into
    /// both bodies.
    e: [Vec3; 3],
    major: f64,
    r_t: f64,
    r_c: f64,
    /// The pin's `z_max`: the depth into the bodies its branch reading holds to.
    z_max: f64,
    tol: f64,
    reach: f64,
    /// The pin's rounding of the scale (`gamma(64)`), within which its step takes a point
    /// as on a surface.
    rounding: f64,
}

impl Tacnode {
    /// The tacnode of `a` and `b` (either order) at coincidence `tol`, by the pin's test:
    /// a ring torus (`R > r_t`) and a cylinder whose axis is square to the torus's at the
    /// distance `R` from it, the cylinder's generator nearest the torus's equator plane on
    /// its top or bottom circle (`s_a +- r_c = +- r_t`), the radii apart, each equality
    /// within the pin's rounding. `None` for any other pair.
    pub(super) fn of(a: &Surface, b: &Surface, tol: f64) -> Option<Self> {
        let ((Surface::Cylinder(c), Surface::Torus(t)) | (Surface::Torus(t), Surface::Cylinder(c))) =
            (a, b)
        else {
            return None;
        };
        let (cf, tf) = (c.frame(), t.frame());
        let (r_c, major, r_t) = (c.radius().mm(), t.major().mm(), t.minor().mm());
        let (axial, around) = (cf.z().as_vec(), tf.z().as_vec());
        let centres = tf.origin() - cf.origin();
        let c0 = cf.origin() + axial * centres.dot(axial);
        let delta = c0 - tf.origin();
        let s_a = delta.dot(around);
        let v_rad = delta - around * s_a;
        let sep = v_rad.length();
        let origin = |p: Point3| (p - Point3::new(0.0, 0.0, 0.0)).length();
        let rounding = gamma(64) * (1.0 + major + r_c + origin(cf.origin()) + origin(tf.origin()));
        // The pin's test, its orthonormal-axes checks implied by scx's frames.
        let tacnode = major > r_t
            && r_t > rounding
            && r_c > rounding
            && (r_c - r_t).abs() > rounding
            && rounding < tol
            && sep > rounding
            && axial.dot(around).abs() <= gamma(32)
            && (sep - major).abs() <= rounding;
        if !tacnode {
            return None;
        }
        let s_t = if ((s_a + r_c) - r_t).abs() <= rounding {
            1.0
        } else if ((s_a - r_c) + r_t).abs() <= rounding {
            -1.0
        } else {
            return None;
        };
        let star = tf.origin() + v_rad + around * (s_t * r_t);
        // The reach: near `P*` a branch leaves the generator through it as `|y| = x^2
        // sqrt(2 r_c) / slope`, `slope = 2 R (sigma sqrt(2 r_t) + tau sqrt(2 r_c))` the pin's
        // `slope0` of the branch's signs, so every branch lies within `tol` of the generator,
        // and of the others, out to `x = sqrt(tol slope / sqrt(2 r_c))` from `P*`, the least
        // positive slope's. Within it the branches are not told apart at the coincidence.
        let (qt, qc) = ((2.0 * r_t).sqrt(), (2.0 * r_c).sqrt());
        let slope = [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0)]
            .into_iter()
            .map(|(sigma, tau)| 2.0 * major * (sigma * qt + tau * qc))
            .filter(|s| s.is_finite() && *s > rounding)
            .reduce(f64::min)?;
        let reach = (tol * slope / qc).sqrt();
        let z_max = if r_c > major {
            r_t.min(r_c).min(r_c - (r_c * r_c - major * major).sqrt())
        } else {
            r_t.min(r_c)
        };
        let e = [axial, -v_rad / sep, -around * s_t];
        reach.is_finite().then_some(Self {
            star,
            e,
            major,
            r_t,
            r_c,
            z_max,
            tol,
            reach,
            rounding,
        })
    }

    /// The contact `P*`.
    pub(super) const fn star(&self) -> Point3 {
        self.star
    }

    /// Whether the square of middle `at` and size `size` lies in the pin's zone of the
    /// tacnode, where its tracer reads the branches by the closed form instead of its local
    /// solve: in the pin's frame at `P*`, at a depth `0 < z < z_max` into the bodies, on both
    /// surfaces within the coincidence (the pin's `cyl_err` and `tor_err`, widened by the
    /// square's size) and their normals within its 5 degrees. The survey's squares there
    /// lie on the contact's branches, which the node judge cannot resolve.
    pub(super) fn holds(&self, at: Point3, size: f64) -> bool {
        let d = at - self.star;
        let [x, y, z] = self.e.map(|e| d.dot(e));
        let slack = self.tol + size;
        if !(z > -slack && z < self.z_max) {
            return false;
        }
        let (major, r_t, r_c) = (self.major, self.r_t, self.r_c);
        let rho = hypot(x, major - y);
        let cyl_err = (hypot(y, z - r_c) - r_c).abs();
        let tor_err = (hypot(rho - major, z - r_t) - r_t).abs();
        if cyl_err > slack || tor_err > slack || rho <= 0.0 {
            return false;
        }
        // The normals' directions in the frame: the cylinder's from its axis `(y, z) = (0,
        // r_c)`, the torus's from its tube's centre circle, radius `major` about `(x, y) =
        // (0, major)` at `z = r_t`.
        let n_c = Vec3::new(0.0, y, z - r_c);
        let k = (rho - major) / rho;
        let n_t = Vec3::new(x * k, (y - major) * k, z - r_t);
        let (lc, lt) = (n_c.length(), n_t.length());
        if !(lc > 0.0 && lt > 0.0) {
            return false;
        }
        let five_deg = 5.0_f64.to_radians();
        n_c.dot(n_t).abs() >= cos(five_deg) * lc * lt
    }

    /// The point of the branch through `p` (in the zone, off `P*`) at `x` along the
    /// cylinder's axis from `P*`, and its tangent: the pin's closed-form step
    /// (`step_on_torus_cylinder_tacnode`). The branch's signs are read at `p` as the pin reads
    /// them at its previous point (`sigma` outside or inside the torus's centre circle, `tau`
    /// the side of `P*` across the axis); `s` (`z = s^2`) solves `(a_t + a_c)(2 R + a_t - a_c)
    /// = x^2` by the pin's safeguarded Newton steps, at most 40, to its bars. `None` where the
    /// pin's step gives none (no root bracketed in `(0, sqrt(z_max)]`, a branch whose slope
    /// at `P*` is not positive, or no convergence).
    pub(super) fn branch_point(&self, p: Point3, x: f64) -> Option<(Point3, Vec3)> {
        let d = p - self.star;
        let [old_x, old_y, _] = self.e.map(|e| d.dot(e));
        let (major, r_t, r_c) = (self.major, self.r_t, self.r_c);
        let sigma = if hypot(old_x, major - old_y) >= major {
            1.0
        } else {
            -1.0
        };
        let tau = if old_y >= 0.0 { 1.0 } else { -1.0 };
        let slope0 = 2.0 * major * (sigma * (2.0 * r_t).sqrt() + tau * (2.0 * r_c).sqrt());
        let [e_x, e_y, e_z] = self.e;
        if x == 0.0 {
            return Some((self.star, e_x));
        }
        if !slope0.is_finite() || slope0 <= gamma(64) {
            return None;
        }
        let x2 = x * x;
        let s_max = self.z_max.sqrt();
        let eval = |s: f64| -> Option<(f64, f64, f64, f64)> {
            let rad_c = 2.0 * r_c - s * s;
            let rad_t = 2.0 * r_t - s * s;
            if !(rad_c > 0.0 && rad_t > 0.0) {
                return None;
            }
            let (sc, st) = (rad_c.sqrt(), rad_t.sqrt());
            let a_c = tau * s * sc;
            let a_t = sigma * s * st;
            let f = (a_t + a_c) * (2.0 * major + a_t - a_c) - x2;
            let da_c = tau * (2.0 * r_c - 2.0 * s * s) / sc;
            let da_t = sigma * (2.0 * r_t - 2.0 * s * s) / st;
            let fp = 2.0 * (major + a_t) * da_t + 2.0 * (major - a_c) * da_c;
            Some((f, fp, a_c, da_c))
        };
        let (mut lo, mut hi) = (0.0, s_max);
        if eval(hi)?.0 <= 0.0 {
            return None;
        }
        let mut s = (x2 / slope0).min(0.5 * s_max);
        let mut solved = None;
        for _ in 0..40 {
            let (f, fp, a_c, da_c) = eval(s)?;
            if f < 0.0 {
                lo = s;
            } else {
                hi = s;
            }
            if f.abs() <= gamma(32) * (x2 + 1e-30) || (hi - lo) <= gamma(16) * (1.0 + s) {
                solved = Some((s, fp, a_c, da_c));
                break;
            }
            let cand = if fp > 0.0 {
                s - f / fp
            } else {
                0.5 * (lo + hi)
            };
            s = if cand > lo && cand < hi {
                cand
            } else {
                0.5 * (lo + hi)
            };
        }
        let (s, fp, y, dy_ds) = solved?;
        if !fp.is_finite() || fp <= 0.0 {
            return None;
        }
        let dy_dx = (2.0 * x / fp) * dy_ds;
        let dz_dx = (2.0 * x / fp) * (2.0 * s);
        let point = self.star + e_x * x + e_y * y + e_z * (s * s);
        Some((point, e_x + e_y * dy_dx + e_z * dz_dx))
    }

    /// How far each of `points` (a span's, in the zone) lies from the branch through `off`
    /// (the span's end farther from `P*`), by the closed form ([`Self::branch_point`]): the
    /// distance from the branch's point at the same `x` along the cylinder's axis, which is at
    /// least the distance from the branch. The branches meet the surfaces at angles that
    /// vanish towards `P*`, so a first-order reading of the distance to the intersection
    /// (a residual over the sine of the angle) grows there past what the curve's distance
    /// from its branch is; the closed form reads that distance itself. `None` where the
    /// closed form gives no point for one of them.
    pub(super) fn off_branch<const N: usize>(
        &self,
        points: &[Point3; N],
        off: Point3,
    ) -> Option<[f64; N]> {
        let mut out = [0.0; N];
        for (p, d) in points.iter().zip(&mut out) {
            let (q, _) = self.branch_point(off, self.along(*p))?;
            *d = (*p - q).length();
        }
        Some(out)
    }

    /// The pin's rounding of the scale, within which its step takes the closed form's point
    /// as on a surface (`local_point_solve_0`'s value at most it).
    pub(super) const fn rounding(&self) -> f64 {
        self.rounding
    }

    /// The cylinder's axis, along which every half-branch arrives at `P*` (the closed form's
    /// tangent at `x = 0`).
    pub(super) const fn axis(&self) -> Vec3 {
        self.e[0]
    }

    /// `p`'s coordinate along the cylinder's axis from `P*`.
    pub(super) fn along(&self, p: Point3) -> f64 {
        (p - self.star).dot(self.e[0])
    }

    /// Whether `p` lies within the reach of the contact, made one of the touch ends `ends`.
    pub(super) fn owns(&self, ends: &[TouchEnd], p: Point3) -> bool {
        ends.iter().any(|e| e.point == self.star) && self.holds(p, 0.0)
    }

    /// The contact as a touch end of `surfaces` (in the march's order) over `extents`: its
    /// feet on both. `None` where either surface's foot of `P*` is not on it within the
    /// rounding of the reach (the contact lies off a face's extent).
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`] from the inversions.
    pub(super) fn end(
        &self,
        surfaces: [&Surface; 2],
        extents: [&Extent2d; 2],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<TouchEnd>, SsiError> {
        let mut uv = [Point2::new(0.0, 0.0); 2];
        for ((s, e), out) in surfaces.into_iter().zip(extents).zip(&mut uv) {
            let foot = match s.invert(self.star, None, Some(e), budget, stop) {
                Ok(f) => f.into_foot().at,
                Err(SurfaceError::Exhausted(x)) => return Err(SsiError::Budget(x)),
                Err(SurfaceError::Stopped) => return Err(SsiError::Stopped),
                Err(_) => return Ok(None),
            };
            if (s.point(foot) - self.star).length() > tol {
                return Ok(None);
            }
            *out = foot;
        }
        Ok(Some(TouchEnd {
            bend: None,
            point: self.star,
            uv,
            err: self.reach,
            by: self.reach,
            held: 0.0,
            chart: None,
            crossed: 0,
            owes: false,
            along: None,
        }))
    }
}
