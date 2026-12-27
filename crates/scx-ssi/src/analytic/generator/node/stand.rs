// Written for solidcorex. Apache-2.0.
//! How far the section of a cone and a cylinder stands from that of the pair they round (row
//! PF6725, [`super`]): the generator and the conic that crosses it at the node.
//!
//! **The class's cylinder**, of the same radius `r`, has its axis along the cone's generator `d`,
//! on the cone's normal at the node `N`. Let `p` be a point of the cone off the generator, `rho`
//! its distance from it. The plane through `p` and the generator cuts the cone in one more ruling
//! through the apex `A`, and the class's cylinder in one more ruling; those two meet at the
//! conic's point `p*`, `rho*` off the generator. The class's `|p - axis|^2 - r^2` is
//! `rho (rho - rho*)`, and `rho` grows along the ruling as `R = |p - A|` does, so with
//! `delta = |p - p*|` it is, exactly,
//!
//! `f_0(p) = +- rho^2 delta / R`.
//!
//! **The stored cylinder's** axis runs, over the abscissa `x` along `d` from the node, `v(x)` off the
//! class's: `a + theta x` along the cone's normal and `b` across. (Its tilt is in the plane of the
//! two axes, the generator being the nearest to it there.) A point of the stored pair's section is
//! on the stored cylinder, so with `V` the most `|v|` over the extents
//!
//! `|f_0(p)| <= 2 r |a + theta x| + 2 rho V + V^2 + 4 r^2 theta^2`.
//!
//! **The section stands within `s` of the class's** when no point of it has `rho > s` and
//! `delta > s`. Take one that has. Where the bound above is at most `s^2` over all the extents,
//! `rho |rho - rho*| <= s^2` leaves `rho* <= 2 rho`. The conic's abscissa is `r zeta cos^2 phi / c =
//! zeta rho*^2 / (4 r c)` off the node's, so `|x| <= delta + zeta rho^2 / (r c)`, and `|p* - A| <=
//! n + 2 rho + zeta rho^2 / (r c) = m(rho)`, `n = r c / zeta` the node's distance from the apex. As
//! `delta / R >= s / (m(rho) + s)`, each term of the bound over `rho^2 delta / R` is at most:
//! - `2 r |a| + V^2 + 4 r^2 theta^2`: over `s^3 / (m(s) + s)`;
//! - `2 rho V`: `2 V` over the least of `s rho / (m(rho) + s)`, at `rho = s` or at the farthest,
//!   `2 r + 2 V` (it rises to `rho^2 = (n + s) n` and falls after);
//! - `2 r |theta| delta`: `2 r |theta| R / s^2`, `R` the most over the extents;
//! - `2 |theta| zeta rho^2 / c`: `2 |theta| (zeta / c) (m(2 r + 2 V) + s) / s`.
//!
//! Where they add up to less than one there is no such point ([`Stand::share`]). Nothing here is
//! to first order. The first term is the one that counts: a cylinder `a` off the class's crosses
//! the cone `(2 r a n)^(1/3)` off the generator and the conic together, 1e-5 at `a` = 1e-16 for the slender
//! rod of the row (`r` 0.5, `n` 10). So `a` is read from the stored numbers in twice their precision
//! ([`Stand::of`]), and a pair whose own rounding is wider is not answered here.
//!
//! **The stored walls are not quite round.** Everything above is said of an exact cone and cylinder.
//! A stored one is `O + h Z + f (c X + s Y)`, `f` the radius at the height `h`, with `(c, s)` as long as
//! the arcs' stored middle direction makes it, `l = sqrt 2 fl(1 / sqrt 2)`, on every arc alike, and `X`, `Y`,
//! `Z` unit and square only to the rounding. The common length is in the radii and the slope, exactly.
//! The rest is charged ([`Rough`]): along the direction `(c, s)` the radius square to the axis is `f` times
//! `1 + m / 2` to `m^2 + t^2`, where `m = |c X + s Y|^2 - 1` and `t = (c X + s Y) . Z`, and the height is off by
//! `h (|Z| - 1) + f t` to second order, which on a cone moves the radius by `k` times as much. `|m|` is at
//! most `e = max(||X|^2 - 1|, ||Y|^2 - 1|) + |X . Y|` and `|t|` at most `T = |(X . Z, Y . Z)|`; between two
//! directions `D` apart `m` differs by at most `2 e D` and `t` by at most `T D`.
//!
//! At the generator's own direction the wall is off by what it is off there: the cylinder's radius is
//! read with it, the cone's error `w_0` is added to `|a|`. Away from it by `D` it is off by `g f D` more, `g =
//! e + |k| T` (and `T^2`, for the part of the second order). A point `rho` off the generator has `f D <=
//! pi rho sqrt(1 + k^2)`: the plane of the axis and the generator is `f sin D` from it, and past a quarter turn
//! the generator is `f / sqrt(1 + k^2)` or more. So a point of the stored section stands within the cone's
//! whole error of a point `p` of the exact cone, whose distance from the stored cylinder's axis is `r` to
//! `w_0 + sigma rho`, `sigma` the two walls' `pi g sqrt(1 + k^2)` together, and the bound on `f_0(p)` holds with
//! `|a| + w_0` for `|a|` and `V + w_0 + 2 r sigma` for `V`: what is added covers `2 r (w_0 + sigma rho)`, the
//! square of `w_0 + sigma rho` and its product with `2 V`, as `rho <= 2 r + 2 V` and `sigma` is far under one. The
//! distances asked of `p` are the cone's whole error more for the point itself.
//!
//! **Past a distance `t` from the node** ([`Stand::apart`]) the section is far closer. There
//! `max(rho, delta) >= t / (3 + zeta / c)`, since `|p - N| <= delta + rho* (1 + zeta / (2 c))` and
//! `rho* <= rho + delta`; and `rho^2 delta <= R (K + 2 rho V)`, `K` the bound's terms without `rho`. So
//! either `rho` or `delta` is at least that `l`, and the other at most `R (K / l^2 + 2 V / l)` for `delta`,
//! `2 V R / l + sqrt(K R / l)` for `rho`.

use core::f64::consts::FRAC_1_SQRT_2;

use scx_num::certified::gamma;
use scx_num::expansion::Expansion;
use scx_num::vector3d::Vec3;

use super::super::super::clip::Axes;
use super::super::super::coaxial::{Form, Revolution};
use super::local::Local;

pub(super) use scx_num::expansion::{
    ExactVec3 as Exact, cross3 as cross, difference3 as from, dot3 as dot, vec3 as vec,
};

/// `num / den` as two doubles, within [`TWICE`] of itself.
fn ratio(num: &Expansion, den: &Expansion) -> Expansion {
    let q = Expansion::of(num.quotient(den));
    let rest = num.sub(&q.mul(den)).quotient(den);
    q.add(&Expansion::of(rest))
}

/// The square root of a value above zero as two doubles, within [`TWICE`] of itself (one step of
/// Newton's from the double).
fn root(x: &Expansion) -> Expansion {
    let s = Expansion::of(x.quotient(&Expansion::of(1.0)).sqrt());
    let rest = x.sub(&s.mul(&s)).quotient(&s.add(&s));
    s.add(&Expansion::of(rest))
}

/// More than the relative error of a few [`ratio`]s and [`root`]s of one another: each is within
/// a few units of `2^-104`. `2^-96`.
const TWICE: f64 = 1.262_177_448_353_619e-29;

/// How the stored cylinder stands from the class's (module docs).
#[derive(Clone, Copy, Debug)]
pub(in crate::analytic::generator) struct Stand {
    r: f64,
    /// `|a|`, `|b|` and `|theta|` at most.
    a: f64,
    b: f64,
    theta: f64,
    /// The node's distance from the apex and `zeta / c`.
    n: f64,
    slope: f64,
    /// What the walls being not quite round adds to `V`.
    loose: f64,
    /// The most a point of the stored cone is from the exact one.
    rough: f64,
    /// The most a point of both extents stands from the apex.
    far: f64,
    /// The class's node and curves in the pair's own place.
    local: Local,
}

/// How far a stored wall is from round (module docs).
struct Rough {
    /// `m / 2` and `|t|` along the generator's own direction.
    own: [f64; 2],
    /// `e`, `T` and `||Z| - 1|` at most.
    all: [f64; 3],
}

impl Rough {
    /// Of the wall on `axes`, `out` the direction from its axis to the generator, any length.
    fn of(axes: &Axes, out: Vec3) -> Self {
        let one = Expansion::of(1.0);
        let read = |x: &Expansion| x.quotient(&one);
        let (x, y, z) = (vec(axes.x), vec(axes.y), vec(axes.z));
        let unit = |v: &Exact| read(&dot(v, v).sub(&one));
        let (xx, yy, xy) = (unit(&x), unit(&y), read(&dot(&x, &y)));
        let (xz, yz) = (read(&dot(&x, &z)), read(&dot(&y, &z)));
        let (c, s) = (out.dot(axes.x), out.dot(axes.y));
        let l = scx_num::fmath::hypot(c, s);
        let (c, s) = (c / l, s / l);
        Self {
            own: [
                0.5 * (c * c * xx + 2.0 * c * s * xy + s * s * yy),
                (c * xz + s * yz).abs(),
            ],
            all: [
                xx.abs().max(yy.abs()) + xy.abs(),
                xz.abs() + yz.abs(),
                unit(&z).abs(),
            ],
        }
    }

    /// What the first order leaves, over the radius: the squares, and the direction's own rounding,
    /// `gamma(16)` at most, times what turning it changes.
    fn second(&self) -> f64 {
        let [e, t, long] = self.all;
        let sum = e + t + long;
        4.0 * sum * sum + gamma(16) * 2.0 * sum
    }

    /// `g`.
    fn turning(&self, k: f64) -> f64 {
        let [e, t, _] = self.all;
        e + k * t + self.second()
    }

    /// The most a cone of slope `k`, its radii at most `f` and its heights at most `h`, is off along the
    /// generator, and anywhere.
    fn cone(&self, f: f64, h: f64, k: f64) -> [f64; 2] {
        let [e, t, long] = self.all;
        let [own, lean] = self.own;
        [(own.abs(), lean), (0.5 * e, t)]
            .map(|(m, t)| f * (m + k * t + self.second()) + k * h * (long + self.second()))
    }
}

impl Stand {
    /// The stored pair's, with the cylinder's axis on the side `side` (the sign of `mu_0`) of the
    /// generator, both extents read to `tol`. `None` where the axes are parallel.
    pub(in crate::analytic::generator) fn of(
        cone: &Revolution,
        cyl: &Revolution,
        side: f64,
        tol: f64,
    ) -> Option<Self> {
        // `l^2`, of the arcs' stored middle direction.
        let long = Expansion::of(FRAC_1_SQRT_2);
        let long = long.mul(&long).mul(&Expansion::of(2.0));
        let (Form::Cone { r: r0, k }, Form::Cylinder { r }) = (cone.form, cyl.form) else {
            return None;
        };
        let up = cyl.axes.z.dot(cone.axes.z).signum();
        let (z, g) = (vec(cone.axes.z), vec(cyl.axes.z * up));
        let w = from(cyl.axes.o, cone.axes.o);
        let (zz, gg, zg) = (dot(&z, &z), dot(&g, &g), dot(&z, &g));
        // `|z x g|^2`, by Lagrange.
        let xx = zz.mul(&gg).sub(&zg.mul(&zg));
        if xx.sign() <= 0 || k == 0.0 {
            return None;
        }
        let one = Expansion::of(1.0);
        let read = |x: &Expansion| x.quotient(&one);
        // The generator from either axis, in the plane of the two.
        let across_g = cone.axes.z - cyl.axes.z * cyl.axes.z.dot(cone.axes.z);
        let across_z = cyl.axes.z - cone.axes.z * cyl.axes.z.dot(cone.axes.z);
        let round_rod = Rough::of(&cyl.axes, across_g);
        let round_cone = Rough::of(&cone.axes, across_z);
        let slope = k.abs();
        // `tan alpha' - |k|`, `alpha'` the axes' own angle: a difference of squares, exact over the sum.
        let tan = read(&xx).sqrt() / read(&zg);
        let kk = Expansion::of(k).mul(&Expansion::of(k)).mul(&long);
        let lean = xx.sub(&kk.mul(&zg.mul(&zg))).quotient(&zg.mul(&zg)) / (tan + slope);
        let theta = lean / (1.0 + slope * tan);
        // `(o_c - A) . n`, `n` square to the cylinder's axis in the plane of the two, from the cone's
        // axis outwards: `(w . z g . g - w . g z . g) / (|z x g| |g|) + (r_0 / k) |z x g| / (|z| |g|)`.
        let (across, zl, gl) = (root(&xx), root(&zz), root(&gg));
        let own = dot(&w, &z).mul(&gg).sub(&dot(&w, &g).mul(&zg));
        let own = ratio(&own, &across.mul(&gl));
        let apex = ratio(
            &Expansion::of(r0).mul(&across),
            &Expansion::of(k).mul(&zl).mul(&gl),
        );
        let off = own
            .add(&apex)
            .sub(&Expansion::of(side * r).mul(&root(&long)))
            // The cylinder's radius as it is along the generator.
            .sub(&Expansion::of(side * r * round_rod.own[0]));
        let size = read(&own).abs() + read(&apex).abs() + r;
        // The node, up the generator from the apex on the side the cone bends to the cylinder.
        let n = r / slope;
        let cos = 1.0 / scx_num::fmath::hypot(1.0, k);
        // The half angle's tangent is rounded once, to a unit in its last place: that turns the
        // generator by as much and moves it by as much times the node's height over the frame.
        let round = 2.0 * f64::EPSILON * slope;
        let height = side * n * cos - r0 / k;
        let up_to = 1.0 + gamma(64);
        let a = (read(&off) - side * n * theta).abs()
            + gamma(16) * n * theta.abs()
            + TWICE * size
            + size * theta * theta
            + round * height.abs();
        let [h0, h1] = cone.heights;
        let [along, whole] = round_cone.cone(
            (r0 + k * h0).abs().max((r0 + k * h1).abs()) + slope * tol,
            h0.abs().max(h1.abs()) + tol,
            slope,
        );
        let a = a + along + r * round_rod.second();
        let turning = round_cone.turning(slope) + round_rod.turning(0.0);
        let loose = along + 2.0 * r * core::f64::consts::PI * turning / cos;
        let b = dot(&w, &cross(&z, &g)).quotient(&across).abs();
        let [h0, h1] = cone.heights.map(|h| (h + r0 / k).abs());
        let (rough, far) = (whole * up_to, ((h0.max(h1) + tol) / cos + tol) * up_to);
        let defect = |r: &Rough| r.all.iter().sum::<f64>() + r.second();
        let defect = defect(&round_cone).max(defect(&round_rod));
        let local = Local::of(cone, cyl, side, defect, [rough, far + n])?;
        Some(Self {
            r,
            a: a * up_to,
            b: b * up_to,
            theta: (theta.abs() + round) * up_to,
            n,
            slope,
            loose: loose * up_to,
            rough,
            far,
            local,
        })
    }

    /// The most a point of the stored cone is from the exact one (module docs).
    pub(super) const fn rough(&self) -> f64 {
        self.rough
    }

    /// The class's node and curves in the pair's own place.
    pub(super) const fn local(&self) -> &Local {
        &self.local
    }

    /// The most a point of the generator inside both extents stands from the node.
    pub(super) const fn reach(&self) -> f64 {
        self.far + self.n
    }

    /// `V`: the most the cylinder's axis stands from the class's over the extents.
    fn wide(&self) -> f64 {
        self.a + self.b + self.theta * (self.far + self.n) + self.loose
    }

    /// `K`: the most of the bound on `|f_0|` that does not grow with `rho`, over the extents.
    fn fixed(&self) -> f64 {
        let (r, theta, v) = (self.r, self.theta, self.wide());
        let along = self.a + theta * (self.far + self.n);
        2.0 * r * along + v * v + 4.0 * r * r * theta * theta
    }

    /// How much of the distance `s` the section uses up: under one, no point of it stands further
    /// than `s` from both the generator and the conic (module docs). Infinite where the bound does
    /// not reach.
    pub(super) fn share(&self, s: f64) -> f64 {
        let Self {
            r,
            a,
            theta,
            n,
            slope,
            far,
            ..
        } = *self;
        let v = self.wide();
        // Not a number is no bound either.
        let most = 2.0 * r + 2.0 * v;
        let reaches = self.fixed() + 2.0 * most * v <= s * s;
        if !reaches {
            return f64::INFINITY;
        }
        let m = |rho: f64| n + 2.0 * rho + slope * rho * rho / r + s;
        let turned = 2.0 * r * theta;
        ((2.0 * r * a + v * v + turned * turned) * m(s) / (s * s * s)
            + 2.0 * v * (m(s) / (s * s)).max(m(most) / (s * most))
            + turned * far / (s * s)
            + 2.0 * theta * slope * m(most) / s)
            * (1.0 + gamma(64))
    }

    /// The distances from the conic, and from the generator, within one of which every point of the
    /// section stands that is `t` or more from the node (module docs).
    pub(super) fn apart(&self, t: f64) -> [f64; 2] {
        let least = t / (3.0 + self.slope);
        let up_to = 1.0 + gamma(64);
        let (fixed, turned) = (self.fixed() * self.far, 2.0 * self.wide() * self.far);
        [
            (fixed / (least * least) + turned / least) * up_to,
            (turned / least + (fixed / least).sqrt()) * up_to,
        ]
    }
}

#[cfg(test)]
mod tests {
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_surface::{Cone, Cylinder, Surface};

    use super::*;

    /// The slender cone of the row and its rod, `off` further along the cone's normal.
    fn slender(off: f64) -> Stand {
        let (k, r) = (-0.05_f64, 0.5);
        let s = scx_num::fmath::hypot(k, 1.0);
        let (d, n) = ([k / s, 0.0, 1.0 / s], [1.0 / s, 0.0, -k / s]);
        let at = |i: usize, base: f64| base - (r + off) * n[i];
        let o = Point3::new(at(0, r + k * -0.9), 0.0, at(2, -0.9));
        let x = Vec3::new(1.0, 0.0, 0.0);
        let up = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let along = Frame::new(o, Vec3::new(d[0], d[1], d[2]), x).unwrap();
        let mm = Length::from_mm(r);
        let cone = Cone::new(up, mm, scx_num::fmath::atan(k), Sense::Forward).unwrap();
        let rod = Cylinder::new(along, mm, Sense::Forward).unwrap();
        let of = |s: Surface, [from, to]: [Point2; 2]| {
            Revolution::of(&s, &Extent2d::spanning(from, to).unwrap()).unwrap()
        };
        let span = |h: f64| {
            [
                Point2::new(0.0, 0.0),
                Point2::new(core::f64::consts::TAU, h),
            ]
        };
        let turns = span(9.0).map(|q| cone.from_step(q));
        let cone = of(Surface::Cone(cone), turns);
        let turns = span(10.8).map(|q| rod.from_step(q));
        let rod = of(Surface::Cylinder(rod), turns);
        Stand::of(&cone, &rod, -1.0, 1e-5).unwrap()
    }

    /// The row's pair as stored is 9.1199e-17 off the class at the node and tilted 4.7920e-18 (the same
    /// numbers in 60 digits, the rod's x axis and the arcs' stored middle direction in them), which a double cannot tell
    /// from zero; moved by 1e-14 it is that far. The half angle's tangent may be off by two units
    /// of its last place, 2.2204e-17, over the node's height 0.012477.
    #[test]
    fn the_stand_is_read_below_a_double() {
        let s = slender(0.0);
        assert!(
            (s.a - (9.1199e-17 + 2.2204e-17 * 0.012477)).abs() <= 1e-20,
            "{s:?}"
        );
        assert!(
            (s.theta - (4.7920e-18 + 2.2204e-17)).abs() <= 1e-20,
            "{s:?}"
        );
        assert!(s.b == 0.0, "{s:?}");
        assert!(s.share(1e-5) < 1.0, "{}", s.share(1e-5));
        for off in [1e-14, -1e-14] {
            let s = slender(off);
            assert!((s.a - 1e-14).abs() <= 3e-16, "{off}: {s:?}");
            assert!(s.share(1e-5) > 1.0, "{off}");
        }
    }
}
