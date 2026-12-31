// Written for solidcorex. Apache-2.0.
//! solidcore's round on the crease between two twisted faces of a ruled loft (batch D3 of row
//! PF5057, #30537) restated on [`scx_blend::blend`], measured against the closed form of what
//! the round removes (solidcore's `RhombusLoft`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_make::loft::{Loft, LoftRules, Section as LoftSection, loft};
use scx_num::fmath;

use crate::sc::{edge_at, frame, polygon, rel, round, sound, vol, with_cx};
use crate::sc_d3_rounds::gauss;

/// The ruled loft from the rhombus with half-diagonals (`a0`, `b0`) along x and y at z = 0 to
/// the one with (`a1`, `b1`) at z = `h`, and the round of its crease in the plane y = 0 on
/// the x > 0 side. The side face in x, y >= 0 is the bilinear patch
/// `S(u, v) = (a (1 - u), b u, h v)` with `a = a0 + (a1 - a0) v` and `b = b0 + (b1 - b0) v`;
/// its neighbour across the crease (u = 0) is its mirror image in y = 0. The two are planes
/// when `a1 / a0 = b1 / b0` and twisted otherwise.
#[derive(Clone, Copy)]
struct RhombusLoft {
    a0: f64,
    b0: f64,
    a1: f64,
    b1: f64,
    h: f64,
}

/// A station of [`RhombusLoft`]'s round: the rail's `u`, the ball's centre and its derivative
/// along the height parameter, and the face's unit normal at the contact and its derivative.
struct CreaseStation {
    u: f64,
    centre: [f64; 3],
    centre_dv: [f64; 3],
    normal: [f64; 3],
    normal_dv: [f64; 3],
}

impl RhombusLoft {
    /// The loft as scx builds it: the two rhombi lofted with nothing else asked, ruled.
    fn body(self) -> Brep {
        let section = |a: f64, b: f64, z: f64| {
            LoftSection::new(
                frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                polygon(&[[a, 0.0], [0.0, b], [-a, 0.0], [0.0, -b]]),
            )
        };
        with_cx(|cx| {
            loft(
                &[
                    section(self.a0, self.b0, 0.0),
                    section(self.a1, self.b1, self.h),
                ],
                &Loft::new(LoftRules::as_saved()),
                cx,
            )
            .unwrap()
            .body
        })
    }

    /// The half-diagonals at the height parameter `v`.
    fn half(self, v: f64) -> (f64, f64) {
        (
            self.a0 + (self.a1 - self.a0) * v,
            self.b0 + (self.b1 - self.b0) * v,
        )
    }

    /// The face's outward normal `S_u x S_v` at (u, v), its length, and the unit normal's
    /// derivatives along u and v.
    fn normal(self, u: f64, v: f64) -> ([f64; 3], [f64; 3], [f64; 3]) {
        let (da, db, h) = (self.a1 - self.a0, self.b1 - self.b0, self.h);
        let (a, b) = self.half(v);
        let big = [b * h, a * h, -a * db * u - b * da * (1.0 - u)];
        let length = (big[0] * big[0] + big[1] * big[1] + big[2] * big[2]).sqrt();
        let n = big.map(|c| c / length);
        // the derivative of a unit vector: the part of the derivative square to it
        let unit_d = |d: [f64; 3]| {
            let along = n[0] * d[0] + n[1] * d[1] + n[2] * d[2];
            [0, 1, 2].map(|i| (d[i] - n[i] * along) / length)
        };
        (
            n,
            unit_d([0.0, 0.0, b * da - a * db]),
            unit_d([db * h, da * h, -da * db]),
        )
    }

    /// The round's station at the height parameter `v`. The ball of radius `r` on both faces
    /// has its centre `m = S - r n` in the mirror plane: the rail's u is the root of
    /// `b u - r n_y = 0`, by Newton's method from the flat estimate `r / b`.
    fn station(self, r: f64, v: f64) -> CreaseStation {
        let (da, db, h) = (self.a1 - self.a0, self.b1 - self.b0, self.h);
        let (a, b) = self.half(v);
        let mut u = r / b;
        for _ in 0..60 {
            let (n, n_du, _) = self.normal(u, v);
            let step = (b * u - r * n[1]) / (b - r * n_du[1]);
            u -= step;
            if step.abs() < 1e-15 {
                break;
            }
        }
        let (n, n_du, n_dv) = self.normal(u, v);
        // the rail's u along v, from the root's equation
        let u_dv = -(db * u - r * n_dv[1]) / (b - r * n_du[1]);
        let point = [a * (1.0 - u), b * u, h * v];
        let point_dv = [-a * u_dv + da * (1.0 - u), b * u_dv + db * u, h];
        let normal_dv = [0, 1, 2].map(|i| n_du[i] * u_dv + n_dv[i]);
        CreaseStation {
            u,
            centre: [0, 1, 2].map(|i| point[i] - r * n[i]),
            centre_dv: [0, 1, 2].map(|i| point_dv[i] - r * normal_dv[i]),
            normal: n,
            normal_dv,
        }
    }

    /// The round's surface at the station `v` and the fraction `sigma` of its half angle:
    /// the canal surface `X = m + r d`, `d = cos(phi) e + sin(phi) y`, `phi = sigma phi0`,
    /// where `sin(phi0) = n_y` and `e` is the unit vector of `(n_x, 0, n_z)` (the contacts
    /// are at `phi = +-phi0`; `m'` is square to both contact normals, so to `e` and y).
    /// Returns `X`'s height and `x d_x r J phi0`, the flux of `F = (x, 0, 0)` through the
    /// surface per unit of v and sigma: `X_v x X_phi = r J d` with
    /// `J = |m'| + r cos(phi) (e' . m' / |m'|)`.
    fn canal(self, r: f64, v: f64, sigma: f64) -> (f64, f64) {
        let s = self.station(r, v);
        let (n, dn, m, dm) = (s.normal, s.normal_dv, s.centre, s.centre_dv);
        let c = fmath::hypot(n[0], n[2]);
        let phi0 = fmath::asin(n[1]);
        let e = [n[0] / c, n[2] / c];
        let along = e[0] * dn[0] + e[1] * dn[2];
        let e_dv = [(dn[0] - e[0] * along) / c, (dn[2] - e[1] * along) / c];
        let speed = fmath::hypot(dm[0], dm[2]);
        let phi = sigma * phi0;
        let d_x = fmath::cos(phi) * e[0];
        let x = m[0] + r * d_x;
        let z = m[2] + r * fmath::cos(phi) * e[1];
        let jacobian = speed + r * fmath::cos(phi) * (e_dv[0] * dm[0] + e_dv[1] * dm[2]) / speed;
        (z, x * d_x * r * jacobian * phi0)
    }

    /// What the round of radius `r` removes: the region between the two faces' strips from
    /// the crease to the rails, the canal surface and the planes z = 0 and z = h. By the
    /// divergence theorem with `F = (x, 0, 0)` (no flux through the two planes), it is the
    /// flux out through the two strips, `2 h int a b (u_r - u_r^2 / 2) dv` over v in
    /// [0, 1] (`x N_x = a (1 - u) b h` over u up to the rail), less the flux through the
    /// canal surface between the planes: twice the integral of [`Self::canal`]'s second
    /// value over sigma in [0, 1] and v between the roots of `X_z = 0` and `X_z = h` (the
    /// bilinear patch runs on past v in [0, 1], and the canal surface with it). Each
    /// integral by a 40-point Gauss-Legendre rule (80 points give the same 12 digits).
    fn round_removes(self, r: f64) -> f64 {
        let strips = 2.0
            * self.h
            * gauss(
                &|v| {
                    let (a, b) = self.half(v);
                    let u = self.station(r, v).u;
                    a * b * (u - 0.5 * u * u)
                },
                0.0,
                1.0,
                40,
                1,
            );
        // where the canal surface's line at `sigma` crosses the height z, from `v`
        let crossing = |sigma: f64, z: f64, mut v: f64| {
            for _ in 0..80 {
                let slope =
                    (self.canal(r, v + 1e-6, sigma).0 - self.canal(r, v - 1e-6, sigma).0) / 2e-6;
                let step = (self.canal(r, v, sigma).0 - z) / slope;
                v -= step;
                if step.abs() < 1e-15 {
                    break;
                }
            }
            v
        };
        let canal = gauss(
            &|sigma| {
                let (v0, v1) = (crossing(sigma, 0.0, 0.0), crossing(sigma, self.h, 1.0));
                gauss(&|v| self.canal(r, v, sigma).1, v0, v1, 40, 1)
            },
            0.0,
            1.0,
            40,
            1,
        );
        strips - 2.0 * canal
    }
}

/// solidcore's
/// `a_round_on_the_crease_between_two_twisted_loft_faces_ends_its_trace_where_it_closes_up`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #30537): a round on the crease between two
/// twisted faces of a ruled loft from the rhombus with half-diagonals (40, 20) at z = 0 to the
/// square with (10, 10) at z = 30; continued past the square the two faces become tangent on
/// the line x = 0, z = 40, where the round's two contacts become one. The round builds at
/// 0.1, 0.75 and 3, the right way up and upside down, as one face on a sound body (7, 15, 10)
/// from (6, 12, 8), and removes [`RhombusLoft::round_removes`] within the round's tolerance
/// (4e-5) over its face: `4e-5 pi r sqrt(1800)`. The closed form is checked on the loft to the
/// rhombus (10, 5), whose faces are planes an angle theta = acos(-1 / 3) apart: its round
/// removes the prism `r^2 (tan(theta / 2) - theta / 2) sqrt(1800)`. The pin's further checks
/// of the rails against the faces read its record's face surfaces; the volume and counts here
/// are the geometry's.
#[test]
#[ignore = "PF5105: the Full check leaves the round undecided"]
fn a_round_on_the_crease_between_two_twisted_loft_faces_ends_its_trace_where_it_closes_up() {
    const TOL: f64 = 4e-5;
    let planar = RhombusLoft {
        a0: 40.0,
        b0: 20.0,
        a1: 10.0,
        b1: 5.0,
        h: 30.0,
    };
    let theta = fmath::acos(-1.0_f64 / 3.0);
    let prism = 0.75 * 0.75 * (fmath::tan(0.5 * theta) - 0.5 * theta) * 1800.0_f64.sqrt();
    assert!(
        (planar.round_removes(0.75) - prism).abs() < 1e-9,
        "{} {prism}",
        planar.round_removes(0.75)
    );
    let twisted = RhombusLoft {
        a0: 40.0,
        b0: 20.0,
        a1: 10.0,
        b1: 10.0,
        h: 30.0,
    };
    let upside_down = RhombusLoft {
        a0: 10.0,
        b0: 10.0,
        a1: 40.0,
        b1: 20.0,
        h: 30.0,
    };
    let counts = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
    for (name, loft) in [("twisted", twisted), ("upside down", upside_down)] {
        let b = loft.body();
        let before = vol(&b);
        assert!(rel(before, 24_000.0) < 1e-12, "{name}: {before}");
        assert_eq!(counts(&b), (6, 12, 8), "{name}");
        let (a_mid, _) = loft.half(0.5);
        let crease = edge_at(&b, [a_mid, 0.0, 0.5 * loft.h]);
        for r in [0.1, 0.75, 3.0] {
            let case = format!("{name} r {r}");
            let made = round(&b, &[crease], r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made);
            assert_eq!(counts(&made), (7, 15, 10), "{case}");
            let removed = before - vol(&made);
            let want = loft.round_removes(r);
            let allowed = TOL * PI * r * 1800.0_f64.sqrt();
            assert!(
                (removed - want).abs() < allowed,
                "{case}: removed {removed:.9}, {want:.9} within {allowed:.1e}"
            );
        }
    }
}
