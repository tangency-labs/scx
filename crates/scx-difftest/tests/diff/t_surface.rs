// Written for solidcorex. Apache-2.0.
//! `scx-surface`'s analytic kinds against their closed forms, function by function:
//! `point`, `normal`, `jet` (to order 2, both sides of a break), `to_step` and `from_step`
//! (80 QK15; until then against the pin's canonical surfaces).
//!
//! The truth ([`truth`]) is testkit's analytic surface in double-double, parameterised as
//! STEP is (ISO 10303-42), at the STEP parameter of the spec's uv. scx's parameter is an
//! affine map of STEP's in each direction, so a partial `(i, j)` is STEP's times the map's
//! slopes `du^i dv^j`:
//! - plane: STEP's own (over `[-10, 10]^2`);
//! - cylinder: `u` the arc length `r alpha`, `v` the height (`[0, 2 pi r]` by `[0, 6]`);
//! - cone: `u` the turn `alpha / 2 pi`, `v` the height (`[0, 1]` by `[0, h]`);
//! - sphere: `u` the turn, `v` from the south pole, `(beta + pi / 2) / pi`;
//! - torus: both turns.
//!
//! A [`Sense::Reversed`] kind is the mirror image in its frame's xy plane of the forward
//! one at the same uv (D14): the truth's frame has `z` negated. The normal is
//! `S_u x S_v`, unit, where that is not zero, and the sphere's outward radial (inward when
//! reversed) at a pole. `to_step` is the map above (angles in degrees here, as the test
//! states them), and `from_step` its inverse: a round trip from the spec's uv.
//!
//! The analytic surfaces are smooth and periodic, so the jet does not depend on the side
//! asked for at a break or a seam: from either side it is the closed form (the pin's NURB
//! clamped at the seam instead, which the test excused as a pin defect before QK15).
//!
//! Floats agree to `1e-12` relative or `1e-11` absolute: the inputs are of size 1 to 30,
//! and a point's coordinate near zero carries the rounding of the others.

use crate::harness::{Gen, Law, SplitMix64, Tol};

use scx_base::hash::Rng;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

pub const TOL: Tol = Tol {
    rel: 1e-12,
    abs: 1e-11,
};

/// The plane's sampled square, and the bounded cylinders' and cones' height.
const PLANE: f64 = 10.0;
const HEIGHT: f64 = 6.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    Plane,
    Cylinder {
        r: f64,
    },
    /// Radius at `v = 0`, half-angle in radians, height of the pin's bounded cone.
    Cone {
        r: f64,
        a: f64,
        h: f64,
    },
    Sphere {
        r: f64,
    },
    Torus {
        big: f64,
        small: f64,
    },
}

/// One input: a kind in a frame (origin, z, x), a sense, a parameter and the side at a
/// break in each direction (`true`: from above).
#[derive(Clone, Debug)]
pub struct Spec {
    pub kind: Kind,
    pub frame: [[f64; 3]; 3],
    pub reversed: bool,
    pub uv: (f64, f64),
    pub above: (bool, bool),
}

impl Spec {
    pub(crate) fn frame(&self) -> Frame {
        let [o, z, x] = self.frame;
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(z[0], z[1], z[2]),
            Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap()
    }

    pub(crate) fn sense(&self) -> Sense {
        if self.reversed {
            Sense::Reversed
        } else {
            Sense::Forward
        }
    }

    pub(crate) fn uv(&self) -> Point2 {
        Point2::new(self.uv.0, self.uv.1)
    }

    /// STEP's parameter at the same place in the domain, as the pin takes it: angles in
    /// degrees.
    fn step_degrees(&self) -> (f64, f64) {
        let (fu, fv) = self.fractions();
        match self.kind {
            Kind::Plane => self.uv,
            Kind::Cylinder { .. } | Kind::Cone { .. } => (360.0 * fu, self.uv.1),
            Kind::Sphere { .. } => (360.0 * fu, 180.0 * fv - 90.0),
            Kind::Torus { .. } => (360.0 * fu, 360.0 * fv),
        }
    }

    /// The same jet across the seam, when `uv` is on a periodic direction's seam and its
    /// side looks off the domain there (from below at the start, from above at the end):
    /// the spec at the seam's other end, whose side looks onto the domain.
    pub fn across_seam(&self) -> Option<Spec> {
        let period_u = match self.kind {
            Kind::Plane => return None,
            Kind::Cylinder { r } => 2.0 * core::f64::consts::PI * r,
            Kind::Cone { .. } | Kind::Sphere { .. } | Kind::Torus { .. } => 1.0,
        };
        let period_v = matches!(self.kind, Kind::Torus { .. }).then_some(1.0);
        let across = |t: f64, period: f64, above: bool| match (t, above) {
            (0.0, false) => Some(period),
            (t, true) if t == period => Some(0.0),
            _ => None,
        };
        let u = across(self.uv.0, period_u, self.above.0);
        let v = period_v.and_then(|p| across(self.uv.1, p, self.above.1));
        if u.is_none() && v.is_none() {
            return None;
        }
        let mut t = self.clone();
        t.uv = (u.unwrap_or(self.uv.0), v.unwrap_or(self.uv.1));
        Some(t)
    }

    /// Where `uv` is in the sampled ranges, `[0, 1]` each.
    fn fractions(&self) -> (f64, f64) {
        let (u, v) = self.uv;
        match self.kind {
            Kind::Plane => ((u + PLANE) / (2.0 * PLANE), (v + PLANE) / (2.0 * PLANE)),
            Kind::Cylinder { r } => (u / (2.0 * core::f64::consts::PI * r), v / HEIGHT),
            Kind::Cone { h, .. } => (u, v / h),
            Kind::Sphere { .. } | Kind::Torus { .. } => (u, v),
        }
    }
}

/// A fraction of `[0, 1]`, on one of `n` breaks a time in three.
fn frac(rng: &mut SplitMix64, n: usize) -> f64 {
    if rng.below(3) == 0 {
        rng.below(n + 1) as f64 / n as f64
    } else {
        rng.uniform(0.0, 1.0)
    }
}

impl Gen for Spec {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut out = Vec::new();
        let mut frames = Rng::new(rng.next_u64());
        for i in 0..250 {
            let f = scx_testkit::sample::frame(&mut frames, 10.0);
            let kind = match i % 5 {
                0 => Kind::Plane,
                1 => Kind::Cylinder {
                    r: rng.uniform(0.5, 5.0),
                },
                2 => {
                    let r = rng.uniform(0.5, 5.0);
                    let a = rng.uniform(0.1, 1.3) * if rng.below(2) == 0 { 1.0 } else { -1.0 };
                    // A height whose top circle has a positive radius.
                    let k = scx_num::fmath::tan(a);
                    let h = if r + k * HEIGHT > 0.2 {
                        HEIGHT
                    } else {
                        0.8 * r / -k
                    };
                    Kind::Cone { r, a, h }
                }
                3 => Kind::Sphere {
                    r: rng.uniform(0.5, 5.0),
                },
                _ => {
                    let big = rng.uniform(2.0, 5.0);
                    Kind::Torus {
                        big,
                        small: big * rng.uniform(0.1, 0.9),
                    }
                }
            };
            let (fu, fv) = match kind {
                Kind::Plane => (rng.uniform(0.0, 1.0), rng.uniform(0.0, 1.0)),
                Kind::Cylinder { .. } | Kind::Cone { .. } => (frac(rng, 4), frac(rng, 1)),
                Kind::Sphere { .. } => (frac(rng, 4), frac(rng, 2)),
                Kind::Torus { .. } => (frac(rng, 4), frac(rng, 4)),
            };
            let uv = match kind {
                Kind::Plane => (PLANE * (2.0 * fu - 1.0), PLANE * (2.0 * fv - 1.0)),
                Kind::Cylinder { r } => (2.0 * core::f64::consts::PI * r * fu, HEIGHT * fv),
                Kind::Cone { h, .. } => (fu, h * fv),
                Kind::Sphere { .. } | Kind::Torus { .. } => (fu, fv),
            };
            out.push(Spec {
                kind,
                frame: [f.origin, f.z, f.x],
                reversed: rng.below(2) == 0,
                uv,
                above: (rng.below(2) == 0, rng.below(2) == 0),
            });
        }
        out
    }
}

/// scx's side.
pub mod x {
    use super::{Approach, Cone, Cylinder, Kind, Length, Plane, Point2, Spec, Sphere, Torus};

    pub enum S {
        Plane(Plane),
        Cylinder(Cylinder),
        Cone(Cone),
        Sphere(Sphere),
        Torus(Torus),
    }

    pub fn build(s: &Spec) -> S {
        let (f, sense, mm) = (s.frame(), s.sense(), Length::from_mm);
        match s.kind {
            Kind::Plane => S::Plane(Plane::new(f)),
            Kind::Cylinder { r } => S::Cylinder(Cylinder::new(f, mm(r), sense).unwrap()),
            Kind::Cone { r, a, .. } => S::Cone(Cone::new(f, mm(r), a, sense).unwrap()),
            Kind::Sphere { r } => S::Sphere(Sphere::new(f, mm(r), sense).unwrap()),
            Kind::Torus { big, small } => {
                S::Torus(Torus::new(f, mm(big), mm(small), sense).unwrap())
            }
        }
    }

    macro_rules! each {
        ($s:expr, $k:ident => $e:expr) => {
            match $s {
                S::Plane($k) => $e,
                S::Cylinder($k) => $e,
                S::Cone($k) => $e,
                S::Sphere($k) => $e,
                S::Torus($k) => $e,
            }
        };
    }

    pub fn point(s: &Spec) -> [f64; 3] {
        let p = each!(build(s), k => k.point(s.uv()));
        [p.x, p.y, p.z]
    }

    pub fn normal(s: &Spec) -> Option<[f64; 3]> {
        let n = match build(s) {
            S::Plane(k) => Some(*k.normal(s.uv())),
            S::Cylinder(k) => Some(*k.normal(s.uv())),
            S::Cone(k) => k.normal(s.uv()).map(|n| *n),
            S::Sphere(k) => Some(*k.normal(s.uv())),
            S::Torus(k) => Some(*k.normal(s.uv())),
        };
        n.map(|n| [n.x, n.y, n.z])
    }

    fn side(above: bool) -> Approach {
        if above {
            Approach::Above
        } else {
            Approach::Below
        }
    }

    /// The partials `(i, j)`, `i + j <= 2`, `i` outer.
    pub fn jet(s: &Spec) -> Vec<[f64; 3]> {
        let sides = [side(s.above.0), side(s.above.1)];
        let j = each!(build(s), k => k.jet::<2>(s.uv(), sides));
        let mut out = Vec::new();
        for i in 0..=2 {
            for k in 0..=2 - i {
                let d = j.get(i, k).unwrap_or_default();
                out.push([d.x, d.y, d.z]);
            }
        }
        out
    }

    fn degrees(s: &Spec, p: Point2) -> (f64, f64) {
        let d = 180.0 / core::f64::consts::PI;
        match s.kind {
            Kind::Plane => (p.x, p.y),
            Kind::Cylinder { .. } | Kind::Cone { .. } => (p.x * d, p.y),
            Kind::Sphere { .. } | Kind::Torus { .. } => (p.x * d, p.y * d),
        }
    }

    pub fn to_step(s: &Spec) -> (f64, f64) {
        let st = each!(build(s), k => k.to_step(s.uv()));
        degrees(s, st)
    }

    pub fn from_step(s: &Spec) -> (f64, f64) {
        let (a, b) = s.step_degrees();
        let r = core::f64::consts::PI / 180.0;
        let st = match s.kind {
            Kind::Plane => Point2::new(a, b),
            Kind::Cylinder { .. } | Kind::Cone { .. } => Point2::new(a * r, b),
            Kind::Sphere { .. } | Kind::Torus { .. } => Point2::new(a * r, b * r),
        };
        let uv = each!(build(s), k => k.from_step(st));
        (uv.x, uv.y)
    }
}

/// The closed forms the tests hold scx to (80 QK15).
pub mod truth {
    use super::{Kind, Spec, TOL};
    use scx_testkit::analytic::{self, Frame as KFrame, V3};
    use scx_testkit::dd::{self, Dd};

    /// One direction of scx's parameter (research 63 D13): STEP's own, or equal
    /// standard-form rational quadratic quarter arcs `span` long from the angle `start`
    /// (`half`: two of them, the sphere's latitude, the end arcs continued past the ends).
    #[derive(Clone, Copy)]
    enum Dir {
        Linear,
        Arcs { span: f64, start: Dd, half: bool },
    }

    fn tan_pi_8() -> Dd {
        let (s, c) = dd::sin_cos(dd::consts().pi / 8.0);
        s / c
    }

    impl Dir {
        fn turn(period: f64) -> Dir {
            Dir::Arcs {
                span: period / 4.0,
                start: Dd::new(0.0),
                half: false,
            }
        }

        /// The arc `t` is on, from the side `above` where `t` is on a break (within
        /// `1e-12` of the span: scx's breaks and the spec's are each a rounding of the
        /// same `k span`), and `t`'s place on it, `[0, 1]`.
        fn arc(span: f64, half: bool, t: f64, above: bool) -> (i64, Dd) {
            let x = t / span;
            let m = x.round();
            let mut k = if (x - m).abs() <= 1e-12 {
                if above { m } else { m - 1.0 }
            } else {
                x.floor()
            } as i64;
            if half {
                k = k.clamp(0, 1);
            }
            (k, (Dd::new(t) - Dd::new(k as f64) * span) / span)
        }

        /// STEP's parameter at `t` and its first two derivatives in `t`, from the side
        /// `above` at a break.
        fn jet(self, t: f64, above: bool) -> [Dd; 3] {
            match self {
                Dir::Linear => [Dd::new(t), Dd::new(1.0), Dd::new(0.0)],
                Dir::Arcs { span, start, half } => {
                    // On an arc, `angle = start + k pi/2 + pi/4 + 2 atan(w)`,
                    // `w = (2 s - 1) tan(pi/8)`, `s = (t - k span) / span`.
                    let (k, s) = Dir::arc(span, half, t, above);
                    let c = tan_pi_8();
                    let w = (s * 2.0 - Dd::new(1.0)) * c;
                    let q = Dd::new(1.0) + w * w;
                    let pi = dd::consts().pi;
                    let angle = start + pi * (k as f64 / 2.0) + pi / 4.0 + dd::atan(w) * 2.0;
                    let d1 = c * 4.0 / span / q;
                    let d2 = -(c * c * w * 16.0) / (span * span) / (q * q);
                    [angle, d1, d2]
                }
            }
        }

        /// `t` at STEP's parameter `x`: the arc holding `x` (the end arcs past a half
        /// turn's ends), `t = span (k + 1/2 + tan(psi / 2) / (2 tan(pi/8)))` with `psi` the
        /// angle from the arc's middle.
        fn inverse(self, x: Dd) -> Dd {
            match self {
                Dir::Linear => x,
                Dir::Arcs { span, start, half } => {
                    let pi = dd::consts().pi;
                    let rel = x - start;
                    let mut k = (rel / (pi / 2.0)).hi.floor() as i64;
                    if half {
                        k = k.clamp(0, 1);
                    }
                    let psi = rel - pi * (k as f64 / 2.0) - pi / 4.0;
                    let (sh, ch) = dd::sin_cos(psi * 0.5);
                    (Dd::new(k as f64 + 0.5) + sh / ch / (tan_pi_8() * 2.0)) * span
                }
            }
        }
    }

    /// The two directions of the spec's kind.
    fn dirs(s: &Spec) -> (Dir, Dir) {
        let tau = 1.0;
        match s.kind {
            Kind::Plane => (Dir::Linear, Dir::Linear),
            Kind::Cylinder { r } => (Dir::turn(2.0 * core::f64::consts::PI * r), Dir::Linear),
            Kind::Cone { .. } => (Dir::turn(tau), Dir::Linear),
            Kind::Sphere { .. } => (
                Dir::turn(tau),
                Dir::Arcs {
                    span: 0.5,
                    start: -dd::consts().pio2,
                    half: true,
                },
            ),
            Kind::Torus { .. } => (Dir::turn(tau), Dir::turn(tau)),
        }
    }

    /// The partials `(i, j)`, `i + j <= 2`, `i` outer, in scx's parameter, from the
    /// spec's sides: STEP's partials (testkit's analytic surface, double-double) by the
    /// chain rule through each direction's map.
    pub fn jet(s: &Spec) -> Vec<V3> {
        let f = s.frame();
        let sign = if s.reversed { -1.0 } else { 1.0 };
        let frame = KFrame {
            origin: f.origin().to_array(),
            x: f.x().as_vec().to_array(),
            y: f.y().as_vec().to_array(),
            z: (f.z().as_vec() * sign).to_array(),
        };
        let (du, dv) = dirs(s);
        let [a, a1, a2] = du.jet(s.uv.0, s.above.0);
        let [b, b1, b2] = dv.jet(s.uv.1, s.above.1);
        let at = (a, b);
        let d = match s.kind {
            Kind::Plane => analytic::Plane { frame }.derivs(at, 2),
            Kind::Cylinder { r } => analytic::Cylinder { frame, radius: r }.derivs(at, 2),
            Kind::Cone { r, a, .. } => analytic::Cone {
                frame,
                radius: r,
                semi_angle: a,
            }
            .derivs(at, 2),
            Kind::Sphere { r } => analytic::Sphere { frame, radius: r }.derivs(at, 2),
            Kind::Torus { big, small } => analytic::Torus {
                frame,
                major: big,
                minor: small,
            }
            .derivs(at, 2),
        };
        let f = |i, j| d.get(i, j).copied().unwrap_or([Dd::new(f64::NAN); 3]);
        let comb = |terms: &[(V3, Dd)]| -> V3 {
            core::array::from_fn(|c| {
                terms
                    .iter()
                    .fold(Dd::new(0.0), |acc, (v, k)| acc + v[c] * *k)
            })
        };
        vec![
            f(0, 0),
            comb(&[(f(0, 1), b1)]),
            comb(&[(f(0, 2), b1 * b1), (f(0, 1), b2)]),
            comb(&[(f(1, 0), a1)]),
            comb(&[(f(1, 1), a1 * b1)]),
            comb(&[(f(2, 0), a1 * a1), (f(1, 0), a2)]),
        ]
    }

    fn cross(a: V3, b: V3) -> V3 {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    }

    fn unit(v: V3) -> [f64; 3] {
        let l = dd::dot(&v, &v).sqrt();
        v.map(|c| (c / l).to_f64())
    }

    /// The unit normal: `S_u x S_v` where it is not zero; the sphere's radial at a pole.
    pub fn normal(s: &Spec) -> Option<[f64; 3]> {
        let j = jet(s);
        let n = cross(j[3], j[1]);
        let size = dd::dot(&j[3], &j[3]).hi.max(dd::dot(&j[1], &j[1]).hi);
        if dd::dot(&n, &n).hi > 1e-20 * size * size {
            return Some(unit(n));
        }
        let Kind::Sphere { .. } = s.kind else {
            return None;
        };
        let o = dd::lift(s.frame().origin().to_array());
        let sign = if s.reversed { -1.0 } else { 1.0 };
        Some(unit([0, 1, 2].map(|i| (j[0][i] - o[i]) * sign)))
    }

    /// STEP's parameter at the spec's uv, angles in degrees.
    pub fn to_step(s: &Spec) -> (f64, f64) {
        let (du, dv) = dirs(s);
        let deg = |d: Dir, x: Dd| match d {
            Dir::Linear => x.to_f64(),
            Dir::Arcs { .. } => (x * 180.0 / dd::consts().pi).to_f64(),
        };
        let [a, ..] = du.jet(s.uv.0, true);
        let [b, ..] = dv.jet(s.uv.1, true);
        (deg(du, a), deg(dv, b))
    }

    /// scx's uv at the STEP parameter `from_step` is given (the spec's `step_degrees` in
    /// radians, as scx's side converts it).
    pub fn from_step(s: &Spec) -> (f64, f64) {
        let (du, dv) = dirs(s);
        let (a, b) = s.step_degrees();
        let rad = |d: Dir, x: f64| match d {
            Dir::Linear => Dd::new(x),
            Dir::Arcs { .. } => Dd::new(x * (core::f64::consts::PI / 180.0)),
        };
        (
            du.inverse(rad(du, a)).to_f64(),
            dv.inverse(rad(dv, b)).to_f64(),
        )
    }

    fn agree<'a>(got: impl IntoIterator<Item = &'a f64>, want: &[f64]) -> Result<(), String> {
        let got: Vec<f64> = got.into_iter().copied().collect();
        if got.len() == want.len() && got.iter().zip(want).all(|(&a, &b)| TOL.floats_agree(a, b)) {
            Ok(())
        } else {
            Err(format!("the closed form is {want:?}"))
        }
    }

    pub fn point_law() -> super::Law<(Spec,), [f64; 3]> {
        super::Law::new("the closed form", |(s,), got| {
            agree(got, &dd::round(jet(s)[0]))
        })
    }

    pub fn normal_law() -> super::Law<(Spec,), Option<[f64; 3]>> {
        super::Law::new(
            "the unit S_u x S_v (a sphere's radial at a pole)",
            |(s,), got| {
                let want = normal(s).ok_or("no closed-form normal")?;
                let got = got.as_ref().ok_or("scx gave no normal")?;
                agree(got, &want)
            },
        )
    }

    pub fn jet_law() -> super::Law<(Spec,), Vec<[f64; 3]>> {
        super::Law::new("the closed-form partials, either side", |(s,), got| {
            let want: Vec<f64> = jet(s).into_iter().flat_map(dd::round).collect();
            agree(got.iter().flatten(), &want)
        })
    }

    pub fn to_step_law() -> super::Law<(Spec,), (f64, f64)> {
        super::Law::new("STEP's parameter, closed form", |(s,), got| {
            let w = to_step(s);
            agree(&[got.0, got.1], &[w.0, w.1])
        })
    }

    pub fn from_step_law() -> super::Law<(Spec,), (f64, f64)> {
        super::Law::new("the closed-form inverse of the uv map", |(s,), got| {
            let w = from_step(s);
            agree(&[got.0, got.1], &[w.0, w.1])
        })
    }
}

crate::holds!(surface_point, truth::point_law, |s: Spec| x::point(&s));
crate::holds!(surface_normal, truth::normal_law, |s: Spec| x::normal(&s));
crate::holds!(surface_jet, truth::jet_law, |s: Spec| x::jet(&s));
crate::holds!(surface_to_step, truth::to_step_law, |s: Spec| x::to_step(
    &s
));
crate::holds!(surface_from_step, truth::from_step_law, |s: Spec| {
    x::from_step(&s)
});
