// Written for solidcorex. Apache-2.0.
//! Two cones tangent along a generator they share (row PF4222): a profile's line swept by
//! two arcs in a row, joined smoothly, is a cone about each arc's axis, and the two meet the
//! profile's plane at the joint in that line. Both axes lie in that plane, so the cones'
//! normals along the line are both square to it and the line's direction: the walls are
//! tangent all along it (a bend's sides swept apart, module `bent` of scx-make, united with
//! the next bend's).
//!
//! **The class.** With the apexes `A` and `B` and `d_0` the unit from `A` to `B`, `a`'s
//! generator nearest `d_0` runs along `d = sigma cos alpha_a z_a + sin alpha_a e` (`e` the
//! unit radial direction of `d_0` square to `z_a`, `sigma` the sign of `d_0 . z_a`): it lies
//! on `a` to the rounding, and `n`, the unit part of `z_a` square to `d`, is `a`'s normal
//! along it. The ideal `b'` has its apex `B' = A + s d` (`s = (B - A) . d`), its half angle
//! `b`'s, and its axis the one of `+- (cos alpha_b d +- sin alpha_b n)` nearest `z_b`: it holds
//! the generator with its normal along `+- n` there, so `a` and `b'` are tangent along it.
//! Turning `b` about its apex onto `b'`'s axis and sliding it onto `B'` moves no point of its
//! extent by more than the turn times the extent's farthest from the apex plus `|B - B'|`.
//! Where that is within the tolerance less the rounding (as Miller-Goldman's move is in
//! [`super::quadric`]), the pair is this class: the generator lies on `a` and within the move
//! of `b`.
//!
//! **The rest.** The two cones meet in a quartic holding the generator twice (they are
//! tangent along it), so the rest is a conic, found from the pencil of planes through the
//! generator (Levin's): the plane along `e(phi) = cos phi n + sin phi w`, `w = d x n`, cuts
//! each cone in one more generator, `d + lambda e` from its apex with `lambda = -2 (d . z)
//! (n . z) cos phi / ((n . z)^2 cos^2 phi - cos^2 alpha)` (a generator `v` of a cone has
//! `(v . z)^2 = cos^2 alpha |v|^2`; `w . z = 0` for both), and those two meet at
//! `A + s (rho_a d + e) / (rho_a - rho_b)`, `rho = 1 / lambda`. With `t = tan phi`, `sigma_a`
//! as above, `tau` the sign of `b'`'s axis along `n` times its sign along `d`, and `k` each
//! cone's slope (`|k| = tan alpha`):
//!
//! `P(t) = A + s ((sigma_a (1 / |k_a| - |k_a|) + sigma_a t^2 / |k_a|) d + 2 n + 2 t w) / (P + Q + Q t^2)`,
//!
//! `P = tau |k_b| - sigma_a |k_a|`, `Q = sigma_a / |k_a| - tau / |k_b|`. At `t` to either
//! infinity (the tangent plane) it meets the generator at `A + s sigma_a d / (|k_a| Q)`;
//! where `P + Q` and `Q` have opposite signs it runs off to infinity (a hyperbola).
//!
//! **The answer.** The rest's pieces inside both extents are read as the cone and cylinder's
//! are ([`super::generator::rest_spans`]). Where none is left, `b'` meets `a` inside the
//! extents only along the generator, tangent, so it lies on one side of `a` there, and `b`
//! within the move of it: the walls part across the crescent between them by no more than
//! the move, and the answer is the generator alone, clipped to both extents, `Tangent` (the
//! depth rule of [`super`], as a cylinder within its turn bound of one lying on one side of a
//! cone is in [`super::generator`], PF3431). Where some is left, the rest is a plane section
//! of `a` (a conic lies in a plane: the one through its points on the generator and at
//! `t = 0`, along `w`), so it is added as [`super::section::cone`] cuts `a` by that plane,
//! `Transversal`, cut where it meets the generator (a branch point: the surfaces are tangent
//! there), and both are clipped to both extents. A move past the tolerance, a rest
//! [`super::generator::rest_spans`] cannot isolate or a section [`super::section::cone`]
//! refuses, is [`Closed::General`]: traced as before. The pin traces the whole pair (its
//! quadric intersector solves cones only on parallel axes); Miller-Goldman's closed form
//! (the cones share an inscribed sphere about where their axes meet) leaves a touch along a
//! generator to the general path, its sections' depth rule not measuring it.

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Surface};

use super::Contact::Tangent;
use super::Intersection;
use super::clip::Clip;
use super::coaxial::{Form, Revolution};
use super::generator::{Degree, rest_spans};
use super::section::{self, Found};

/// Two cones tangent along a shared generator (module docs), `a` over `ae` the first: the
/// generator, clipped, and where the rest reaches both extents, `a`'s section by the rest's
/// plane, cut where it meets the generator. `General` for every other pair.
pub(super) fn shared(
    (a, ae): (&Surface, &Extent2d),
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
) -> Closed<Intersection> {
    let Surface::Cone(cone) = a else {
        return Closed::General;
    };
    let Some(g) = class(ra, rb, tol) else {
        return Closed::General;
    };
    let Some(spans) = rest_spans(g.apex, &g.num, g.den, Degree::Quadratic, clip) else {
        return Closed::General;
    };
    let mut found = Found::default();
    if found.line(g.apex, g.d, Tangent).is_none() {
        return Closed::General;
    }
    if !spans.is_empty() {
        // The rest crosses inside both extents: `a`'s section by its plane (on `b'` too, so
        // within the move of `b`), from the generator, where the surfaces are tangent, on.
        let shared = found.raws.len();
        if section::cone(cone, ae, g.plane, g.meet, tol, &mut found).is_none() {
            return Closed::General;
        }
        let rest = found.raws.get(shared..).unwrap_or_default();
        if !section::cone_touches_held(cone, ae, (g.plane, g.meet), rest, tol) {
            return Closed::General;
        }
        found.branches.push(g.meet);
    }
    section::clipped(clip, found, tol)
}

/// The pair moved onto the class: the shared generator `apex + s d` and the rest.
#[derive(Clone, Copy, Debug)]
struct Shared {
    apex: Point3,
    d: Vec3,
    /// The rest's `P(t) - apex = num(t) / den(t)`, lowest first (module docs).
    num: [Vec3; 4],
    den: [f64; 4],
    /// Where the rest meets the generator (`t` to either infinity), and the unit normal of
    /// the rest's plane: square to `w`, the rest's direction there and at `t = 0`.
    meet: Point3,
    plane: Vec3,
}

/// The shared generator and the rest of `a` and the ideal `b'`, when moving `b` onto `b'`
/// stays within the tolerance less the rounding (module docs).
fn class(ra: &Revolution, rb: &Revolution, tol: f64) -> Option<Shared> {
    let (Form::Cone { r: r_a, k: k_a }, Form::Cone { r: r_b, k: k_b }) = (ra.form, rb.form) else {
        return None;
    };
    if k_a == 0.0 || k_b == 0.0 {
        return None;
    }
    let a = ra.axes.point([0.0, 0.0, -r_a / k_a]);
    let b = rb.axes.point([0.0, 0.0, -r_b / k_b]);
    let (za, zb) = (ra.axes.z, rb.axes.z);
    let d0 = *(b - a).normalized()?;
    let h = d0.dot(za);
    if h == 0.0 {
        return None;
    }
    let sigma = h.signum();
    let (ta, tb) = (k_a.abs(), k_b.abs());
    let (ca, cb) = (1.0 / fmath::hypot(1.0, ta), 1.0 / fmath::hypot(1.0, tb));
    let e = *(d0 - za * h).normalized()?;
    let d = *(za * (sigma * ca) + e * (ta * ca)).normalized()?;
    let n = *(za - d * za.dot(d)).normalized()?;
    let w = d.cross(n);
    let s = (b - a).dot(d);
    let apex_b = a + d * s;
    // `b'`'s axis: of `+- (cos alpha_b d +- sin alpha_b n)`, the one nearest `z_b`.
    let (zb_ideal, tau) = [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)]
        .into_iter()
        .map(|(along, side)| ((d * cb + n * (side * tb * cb)) * along, side))
        .max_by(|x, y| x.0.dot(zb).total_cmp(&y.0.dot(zb)))?;
    let turn = fmath::atan2(zb.cross(zb_ideal).length(), zb.dot(zb_ideal));
    let far = b.distance(rb.axes.o) + rb.reach;
    let shift = b.distance(apex_b);
    let rounding =
        16.0 * f64::EPSILON * (a.to_vec().length().max(b.to_vec().length()) + ra.reach + rb.reach);
    if turn * far + shift > tol - rounding {
        return None;
    }
    let p = tau * tb - sigma * ta;
    let q = sigma / ta - tau / tb;
    let num = [
        (d * (sigma * (1.0 / ta - ta)) + n * 2.0) * s,
        w * (2.0 * s),
        d * (sigma * s / ta),
        Vec3::ZERO,
    ];
    let den = [p + q, 0.0, q, 0.0];
    if q == 0.0 || p + q == 0.0 {
        return None;
    }
    let meet = a + d * (sigma * s / (ta * q));
    let start = a + num[0] / (p + q);
    let plane = *w.cross(start - meet).normalized()?;
    Some(Shared {
        apex: a,
        d,
        num,
        den,
        meet,
        plane,
    })
}

#[cfg(test)]
mod tests {
    use scx_curve::Curve;
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Accuracy, Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cone, Surface};

    use super::super::coaxial::Revolution;
    use super::super::generator::rest_at;
    use super::super::{Contact, Intersection, IntersectionCurve, intersect};
    use super::class;

    /// A cone through the circle of `r` about `o` square to `z` (`x` its frame's x), slope `k`.
    fn cone(o: Point3, z: Vec3, x: Vec3, r: f64, k: f64) -> Surface {
        Surface::Cone(
            Cone::new(
                Frame::new(o, z, x).unwrap(),
                Length::from_mm(r),
                fmath::atan(k),
                Sense::Forward,
            )
            .unwrap(),
        )
    }

    /// Two arcs in a row in the plane `y = 0`, joined smoothly at the origin where the path
    /// runs along `y`: the profile's line from `(1, 0, 0)` to `(1, 0, 2)` swept about the first
    /// arc's axis (through `(5, 0, 0)` along `(-1, 0, 2)` turned by `lean`) backwards, about
    /// the second's (through `(-3, 0, 0)` along `(1, 0, 3)`) forwards: cones about each axis
    /// through the line, tangent along it, the first's extent on `y < 0`, the second's on
    /// `y > 0` near the line.
    fn arcs_in_a_row(lean: f64) -> [(Surface, Extent2d); 2] {
        arcs_in_a_row_over(
            [
                (5.0, Vec3::new(-1.0, fmath::sin(lean), 2.0)),
                (-3.0, Vec3::new(1.0, 0.0, 3.0)),
            ],
            0.0,
            [[-0.1, 0.0], [0.0, 0.1]],
            [0.0, 1.0],
        )
    }

    /// [`arcs_in_a_row`] about the axes through `(x, 0, 0)` along each `z`, the line from
    /// `(1, 0, z0)` to `(1, 0, z0 + 2)`, over the turns `u` (each a turn over `[0, 1]`) and the
    /// multiples `h` of each cone's height along the line.
    fn arcs_in_a_row_over(
        axes: [(f64, Vec3); 2],
        z0: f64,
        u: [[f64; 2]; 2],
        h: [f64; 2],
    ) -> [(Surface, Extent2d); 2] {
        let line = |o: Point3, z: Vec3| {
            // The cone about `o + h z` holding the line through (1, 0, 0) along z.
            let z = *z.normalized().unwrap();
            let p = Point3::new(1.0, 0.0, z0);
            let q = Point3::new(1.0, 0.0, z0 + 2.0);
            let (hp, hq) = ((p - o).dot(z), (q - o).dot(z));
            let (rp, rq) = (((p - o) - z * hp).length(), ((q - o) - z * hq).length());
            let k = (rq - rp) / (hq - hp);
            let x = *((p - o) - z * hp).normalized().unwrap();
            (cone(o + z * hp, z, x, rp, k), hq - hp)
        };
        let [(xa, za), (xb, zb)] = axes;
        let (a, ha) = line(Point3::new(xa, 0.0, 0.0), za);
        let (b, hb) = line(Point3::new(xb, 0.0, 0.0), zb);
        // u a turn over [0, 1] from the frame's x (through the line): the first back by a
        // tenth of a turn, the second on.
        let ea = Extent2d::spanning(
            Point2::new(u[0][0], h[0] * ha),
            Point2::new(u[0][1], h[1] * ha),
        )
        .unwrap();
        let eb = Extent2d::spanning(
            Point2::new(u[1][0], h[0] * hb),
            Point2::new(u[1][1], h[1] * hb),
        )
        .unwrap();
        [(a, ea), (b, eb)]
    }

    /// The rest's points lie on both cones of the tangent pair, over `t` from -50 to 50.
    #[test]
    fn the_rest_lies_on_both_cones() {
        let [(a, ae), (b, be)] = arcs_in_a_row(0.0);
        let (ra, rb) = (
            Revolution::of(&a, &ae).unwrap(),
            Revolution::of(&b, &be).unwrap(),
        );
        let g = class(&ra, &rb, 1e-9).unwrap();
        let on = |rev: &Revolution, q: Point3| {
            let [x, y, z] = rev.axes.local(q);
            let super::Form::Cone { r, k } = rev.form else {
                panic!()
            };
            (fmath::hypot(x, y) - (r + k * z).abs()).abs()
        };
        for i in -50..=50 {
            let q = rest_at(g.apex, &g.num, g.den, f64::from(i) / 5.0);
            let scale = 1.0 + q.to_vec().length();
            assert!(on(&ra, q) <= 1e-12 * scale, "a {i}: {q:?}");
            assert!(on(&rb, q) <= 1e-12 * scale, "b {i}: {q:?}");
        }
    }

    /// The arcs' cones meet along the profile's line alone inside their extents: one
    /// `Tangent` line from `(1, 0, 0)` to `(1, 0, 2)`, either order (before: `General`, and
    /// the corner join traced it, PF4222). Leaning the first axis out of the profile's plane
    /// by 1e-4 turns the walls apart past the tolerance: `General`.
    #[test]
    fn arcs_in_a_row_touch_along_the_profile_line() {
        let acc = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let [(a, ae), (b, be)] = arcs_in_a_row(0.0);
        for x in [
            intersect(&a, &ae, &b, &be, [acc, acc], res),
            intersect(&b, &be, &a, &ae, [acc, acc], res),
        ] {
            let Some(Intersection::Pieces { curves, .. }) = x.as_solved() else {
                panic!("{x:?}")
            };
            let [piece] = curves.as_slice() else {
                panic!("{curves:?}")
            };
            assert_eq!(piece.contact, Contact::Tangent);
            let Curve::Line(l) = &piece.curve else {
                panic!("{piece:?}")
            };
            let ends = [piece.span.min(), piece.span.max()].map(|t| l.point(t));
            for p in ends {
                assert!((p.x - 1.0).abs() <= 1e-12 && p.y.abs() <= 1e-12, "{ends:?}");
            }
            let (lo, hi) = (ends[0].z.min(ends[1].z), ends[0].z.max(ends[1].z));
            assert!(lo.abs() <= 1e-12 && (hi - 2.0).abs() <= 1e-12, "{ends:?}");
        }
        let [(a, ae), (b, be)] = arcs_in_a_row(1e-4);
        let (ra, rb) = (
            Revolution::of(&a, &ae).unwrap(),
            Revolution::of(&b, &be).unwrap(),
        );
        assert!(class(&ra, &rb, 1e-5).is_none());
    }

    /// Cones about axes through `(5, 0, 0)` along `(-1, 0, 1)` and `(-10, 0, 0)` along `(1, 0,
    /// 3)`, their apexes at `z = 4` and `33` on the line `x = 1, y = 0`, the rest meeting it at
    /// `z = 11.25`: over a fifth of a turn either side of it and `z` from 9 to 13, the rest
    /// crosses inside both extents: the line, `Tangent`, split where the rest meets it, and
    /// `a`'s section by the rest's plane, `Transversal`, each point of it on both cones
    /// (before: `General`, traced).
    #[test]
    fn arcs_in_a_row_wider_cross_along_their_rest_too() {
        let acc = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let [(a, ae), (b, be)] = arcs_in_a_row_over(
            [
                (5.0, Vec3::new(-1.0, 0.0, 1.0)),
                (-10.0, Vec3::new(1.0, 0.0, 3.0)),
            ],
            9.0,
            [[-0.2, 0.2], [-0.2, 0.2]],
            [0.0, 2.0],
        );
        let (ra, rb) = (
            Revolution::of(&a, &ae).unwrap(),
            Revolution::of(&b, &be).unwrap(),
        );
        let on = |rev: &Revolution, q: Point3| {
            let [x, y, z] = rev.axes.local(q);
            let super::Form::Cone { r, k } = rev.form else {
                panic!()
            };
            (fmath::hypot(x, y) - (r + k * z).abs()).abs()
        };
        for x in [
            intersect(&a, &ae, &b, &be, [acc, acc], res),
            intersect(&b, &be, &a, &ae, [acc, acc], res),
        ] {
            let Some(Intersection::Pieces { curves, .. }) = x.as_solved() else {
                panic!("{x:?}")
            };
            let lines: Vec<_> = curves
                .iter()
                .filter(|p| matches!(p.curve, Curve::Line(_)) && p.contact == Contact::Tangent)
                .collect();
            assert_eq!(lines.len(), 2, "{curves:?}");
            let split = |p: &&IntersectionCurve| {
                [p.span.min(), p.span.max()]
                    .map(|t| p.curve.point(t))
                    .into_iter()
                    .any(|q| q.distance(Point3::new(1.0, 0.0, 11.25)) <= 1e-9)
            };
            assert!(lines.iter().all(split), "{curves:?}");
            assert!(
                curves.iter().any(|p| p.contact == Contact::Transversal),
                "{curves:?}"
            );
            for p in curves {
                for i in 0..=8 {
                    let t = p.span.min() + (p.span.max() - p.span.min()) * f64::from(i) / 8.0;
                    let q = p.curve.point(t);
                    assert!(on(&ra, q) <= 1e-9 && on(&rb, q) <= 1e-9, "{p:?} at {t}");
                }
            }
        }
    }
}
