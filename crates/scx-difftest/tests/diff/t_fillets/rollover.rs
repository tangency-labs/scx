// Written for solidcorex. Apache-2.0.
//! Truth for the narrowing wall's roll-overs across the end face (row PF1377, the pin's
//! `tangent_rollover.rs::a_round_whose_roll_over_crosses_the_end_face_stays_refused_naming_the_radius_reaching_its_side_edge`,
//! SolidCraft #15767). The pin refuses these six rounds as too large (its corner does not build
//! a rolled piece whose seam crosses the end face); scx builds them. Which is right is decided
//! here by an independent integral of the volume the rolling ball takes off.
//!
//! **The part** (the pin's `narrowing_wall_between(a, b)`): a bar along y from -16 to 16, its
//! section x = 0..10, z = 0..7 with the corner (10, 7) rounded 3 about x = 7, z = 4; all below
//! the plane `z = c + s y` cut away (`s = (b - a) / 32`, `c = a + 16 s`). The round is on the
//! edge between that plane and the wall x = 10.
//!
//! **The oracle.** The round of an edge is the rolling ball's: what it keeps is the union of
//! the balls of radius `r` that fit in the part, so a point of the part near the edge is taken
//! off exactly when it lies farther than `r` from every centre that fits. Near the edge the
//! part, run on past its end faces, is the plane's upper half-space and a prism along y of the
//! rounded section, so the centres that fit there are `E = H ∩ D`: `H` the half-space `r`
//! above the plane, `D` the section eroded by `r` (its corner rounded `3 - r`), both convex.
//! The distance from a point to `E` is that to `D`'s nearest point where it lies in `H`, to
//! `H`'s where it lies in `D`, else to the nearest point of the curve `∂H ∩ ∂D` (the spine:
//! the flat wall's straight line, then over the arc), found by a scan and golden section along
//! the curve. The end faces cut the round where it runs past them, as an end face cuts any
//! round, so the volume is the integral over `-16 <= y <= 16` of each y-slice's area taken
//! off: between the plane and the ball's reach, in x from where the reach leaves the plane to
//! where it meets the wall or the arc (each found by bisection), and from there to the wall in
//! closed form under the arc. Each slice's area is taken by Gauss-Legendre in a cosine
//! variable (the reach meets the plane and the wall at a right angle, a square root at each
//! end), the slices by adaptive Gauss-Legendre in y. No piece of it is the blend's code.
//!
//! On the straight stretch the slice's area is `(1 - pi / 4) r^2 q`, `q = sqrt(1 + s^2)` (the
//! section square to the edge, over the slices' slant): the oracle is checked against that.

use std::f64::consts::PI;

use scx_num::fmath::{asin, cos, hypot, sin};

/// One of the pin test's narrowing walls with its round: `(a, b, r)`.
#[derive(Clone, Copy)]
pub struct Wall {
    pub a: f64,
    pub b: f64,
    pub r: f64,
}

impl Wall {
    fn s(self) -> f64 {
        (self.b - self.a) / 32.0
    }
    fn c(self) -> f64 {
        self.a + 16.0 * self.s()
    }
    fn q(self) -> f64 {
        (1.0 + self.s() * self.s()).sqrt()
    }
    /// The cut plane's height at y.
    fn plane(self, y: f64) -> f64 {
        self.c() + self.s() * y
    }
    /// The eroded section's nearest point to (x, z).
    fn onto_d(self, x: f64, z: f64) -> (f64, f64) {
        let rr = 3.0 - self.r;
        if z <= 4.0 {
            (x.min(10.0 - self.r), z.min(7.0 - self.r))
        } else if x <= 7.0 {
            (x, z.min(7.0 - self.r))
        } else {
            let d = hypot(x - 7.0, z - 4.0);
            if d <= rr {
                (x, z)
            } else {
                (7.0 + (x - 7.0) * rr / d, 4.0 + (z - 4.0) * rr / d)
            }
        }
    }
    fn in_d(self, x: f64, z: f64) -> bool {
        let (px, pz) = self.onto_d(x, z);
        px == x && pz == z
    }
    /// The eroded section's boundary at arc length `sigma` (0 at (10 - r, 4), up the flat
    /// wall's line below, over the arc, then along the top's line).
    fn rim(self, sigma: f64) -> (f64, f64) {
        let rr = 3.0 - self.r;
        let arc = rr * PI / 2.0;
        if sigma <= 0.0 {
            (10.0 - self.r, 4.0 + sigma)
        } else if sigma <= arc {
            let phi = sigma / rr;
            (7.0 + rr * cos(phi), 4.0 + rr * sin(phi))
        } else {
            (7.0 - (sigma - arc), 7.0 - self.r)
        }
    }
    /// The distance from p to the centres that fit.
    fn to_centres(self, p: [f64; 3]) -> f64 {
        let (s, q, r) = (self.s(), self.q(), self.r);
        let lift = self.c() + r * q;
        let above = |y: f64, z: f64| z - s * y - lift;
        let (dx, dz) = self.onto_d(p[0], p[2]);
        if above(p[1], dz) >= 0.0 {
            return hypot(p[0] - dx, p[2] - dz);
        }
        let f = above(p[1], p[2]) / q;
        if f < 0.0 {
            let h = [p[0], p[1] + f * (-s) / q, p[2] - f / q];
            if self.in_d(h[0], h[2]) {
                return -f;
            }
        }
        // on the spine: the rim's point at sigma, at the y where it is r above the plane
        let d2 = |sigma: f64| {
            let (x, z) = self.rim(sigma);
            let y = (z - lift) / s;
            (p[0] - x) * (p[0] - x) + (p[1] - y) * (p[1] - y) + (p[2] - z) * (p[2] - z)
        };
        let z0 = s * p[1] + lift;
        let s0 = if z0 <= 4.0 {
            z0 - 4.0
        } else {
            let rr = 3.0 - r;
            rr * asin(((z0 - 4.0) / rr).clamp(-1.0, 1.0))
        };
        let span = 2.0 * (r + 1.0) * s + 0.5;
        let n = 24;
        let mut best = (f64::INFINITY, s0);
        for k in 0..=n {
            let t = s0 - span + 2.0 * span * f64::from(k) / f64::from(n);
            let v = d2(t);
            if v < best.0 {
                best = (v, t);
            }
        }
        let h = 2.0 * span / f64::from(n);
        let (mut lo, mut hi) = (best.1 - h, best.1 + h);
        let g = 0.5 * (5.0_f64.sqrt() - 1.0);
        for _ in 0..60 {
            let m1 = hi - g * (hi - lo);
            let m2 = lo + g * (hi - lo);
            if d2(m1) < d2(m2) {
                hi = m2;
            } else {
                lo = m1;
            }
        }
        d2(0.5 * (lo + hi)).sqrt()
    }
    fn taken(self, x: f64, y: f64, z: f64) -> bool {
        self.to_centres([x, y, z]) > self.r
    }
    /// The part's top at x (x <= 10): the arc above z = 4.
    fn top(x: f64) -> f64 {
        if x <= 7.0 {
            7.0
        } else {
            4.0 + (9.0 - (x - 7.0) * (x - 7.0)).max(0.0).sqrt()
        }
    }
    /// The area taken off in the slice at y.
    fn slice(self, y: f64, gl: &[(f64, f64)]) -> f64 {
        let z0 = self.plane(y);
        let bisect = |mut lo: f64, mut hi: f64, at_lo: bool, pred: &dyn Fn(f64) -> bool| {
            for _ in 0..52 {
                let m = 0.5 * (lo + hi);
                if pred(m) == at_lo {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            0.5 * (lo + hi)
        };
        // A point of the plane is r from the half-space `H`, so it is kept exactly where its
        // foot there, `r / q` higher, lies in `D`: the reach leaves the plane where that
        // height's line leaves `D`. A point of the wall or the arc is r from `D`, so it is
        // kept exactly where its foot in `D`, r in, lies in `H`: the reach meets the wall at
        // `z0 + r q`, and the arc where the eroded arc reaches that height. (Both are found in
        // closed form: by a test, a point on the part is at r from the centres to rounding.)
        let (r, q) = (self.r, self.q());
        let rr = 3.0 - r;
        let zf = z0 + r / q;
        let x_lo = if zf <= 4.0 {
            10.0 - r
        } else {
            7.0 + (rr * rr - (zf - 4.0) * (zf - 4.0)).max(0.0).sqrt()
        };
        let zw = z0 + r * q;
        let x_cc = if zw <= 4.0 {
            10.0
        } else {
            let sin_phi = ((zw - 4.0) / rr).min(1.0);
            7.0 + 3.0 * (1.0 - sin_phi * sin_phi).sqrt()
        };
        let reach = |x: f64| {
            // before x_cc the top is kept (it is r from the centres), the plane taken
            bisect(z0, Self::top(x), true, &|z| self.taken(x, y, z)) - z0
        };
        // [x_lo, x_cc] in x = x_lo + w (1 - cos pi u) / 2: both ends' square roots smoothed
        let w = x_cc - x_lo;
        let pieces = 4;
        let mut area = 0.0;
        for k in 0..pieces {
            let (u0, u1) = (
                f64::from(k) / f64::from(pieces),
                f64::from(k + 1) / f64::from(pieces),
            );
            let (m, hw) = (0.5 * (u0 + u1), 0.5 * (u1 - u0));
            for &(t, wt) in gl {
                let u = m + hw * t;
                let x = x_lo + w * (1.0 - cos(PI * u)) / 2.0;
                let dx = w * PI * sin(PI * u) / 2.0;
                area += wt * hw * reach(x) * dx;
            }
        }
        // [x_cc, 10]: under the arc (or the wall's top), in closed form
        if x_cc < 10.0 {
            let prim = |x: f64| {
                let u = x - 7.0;
                4.0 * x
                    + 0.5 * u * (9.0 - u * u).max(0.0).sqrt()
                    + 4.5 * asin((u / 3.0).clamp(-1.0, 1.0))
                    - z0 * x
            };
            area += prim(10.0) - prim(x_cc);
        }
        area
    }
    /// The volume the round takes off between the end faces.
    pub fn taken_off(self) -> f64 {
        let gl = gauss_legendre(12);
        let f = |y: f64| self.slice(y, &gl);
        // On these six walls both rules stop at the straight cut: the short roll adds at most 4e-8 mm³.
        adaptive(&f, -16.0, 16.0, 1e-10, &gl, 0)
    }
    /// The straight stretch's slice area, `(1 - pi / 4) r^2 q`.
    pub fn straight_slice(self) -> f64 {
        (1.0 - PI / 4.0) * self.r * self.r * self.q()
    }
    /// A slice's area at y (for the check against the straight stretch).
    pub fn slice_at(self, y: f64) -> f64 {
        self.slice(y, &gauss_legendre(16))
    }
}

/// n-point Gauss-Legendre nodes and weights on [-1, 1], by Newton on P_n.
pub(super) fn gauss_legendre(n: u32) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(n as usize);
    for k in 1..=n {
        let mut x = cos(PI * (f64::from(k) - 0.25) / (f64::from(n) + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for j in 2..=n {
                let jf = f64::from(j);
                (p0, p1) = (p1, ((2.0 * jf - 1.0) * x * p1 - (jf - 1.0) * p0) / jf);
            }
            dp = f64::from(n) * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        out.push((x, 2.0 / ((1.0 - x * x) * dp * dp)));
    }
    out
}

fn rule(f: &dyn Fn(f64) -> f64, a: f64, b: f64, gl: &[(f64, f64)]) -> f64 {
    let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
    gl.iter().map(|&(t, w)| w * f(m + h * t)).sum::<f64>() * h
}

/// Adaptive Gauss-Legendre: an interval is split until its rule agrees with its halves'.
fn adaptive(
    f: &dyn Fn(f64) -> f64,
    a: f64,
    b: f64,
    tol: f64,
    gl: &[(f64, f64)],
    depth: u32,
) -> f64 {
    let whole = rule(f, a, b, gl);
    let m = 0.5 * (a + b);
    let halves = rule(f, a, m, gl) + rule(f, m, b, gl);
    if (whole - halves).abs() <= tol || depth >= 12 {
        return halves;
    }
    adaptive(f, a, m, tol / 2.0, gl, depth + 1) + adaptive(f, m, b, tol / 2.0, gl, depth + 1)
}

/// The six roll-overs: the case, the round's edge as `(a, b, r)`.
const CASES: [(&str, Wall); 6] = [
    (
        "pt-2c67ca2e1cd04406",
        Wall {
            a: 0.0,
            b: 3.95,
            r: 0.05,
        },
    ),
    (
        "pt-6d530d9364573fab",
        Wall {
            a: 2.0,
            b: 3.6,
            r: 0.4,
        },
    ),
    (
        "pt-81e094b4426e3dfc",
        Wall {
            a: 0.0,
            b: 3.0,
            r: 1.0,
        },
    ),
    (
        "pt-9e77ae63d633f203",
        Wall {
            a: 0.0,
            b: 2.0,
            r: 2.0,
        },
    ),
    (
        "pt-d87d10212735939a",
        Wall {
            a: 1.0,
            b: 3.9,
            r: 0.1,
        },
    ),
    (
        "pt-f3d913601ada4a64",
        Wall {
            a: 0.0,
            b: 3.8,
            r: 0.2,
        },
    ),
];

/// The oracle on the straight stretch, at the low end face, is the round's section over the
/// slices' slant.
#[test]
fn the_roll_over_oracle_holds_the_straight_round_s_section() {
    for (key, w) in CASES {
        let (got, want) = (w.slice_at(-16.0), w.straight_slice());
        assert!(
            (got - want).abs() <= 1e-10 * want.max(1.0),
            "{key}: {got} against {want}"
        );
    }
}

/// Row PF1377: each roll-over across the end face takes off what the rolling ball does. The
/// pin refuses all six (`TooLarge`, naming the radius reaching the side edge); the round is
/// well posed (the ball fits everywhere along the edge, the end face only cuts it), so the
/// refusal is the pin's gap, not a limit of the round.
#[test]
fn the_roll_overs_across_the_end_face_take_off_the_rolling_ball_s_volume() {
    let cs = super::pt_calls();
    for (key, w) in CASES {
        let c = cs.iter().find(|c| c.case == key && c.index == 0).unwrap();
        let o = super::open(&c.record).unwrap();
        let (asks, opts) = super::asks(c, &o).map_err(|l| l.why()).unwrap();
        let doc = super::Document::default();
        let settings = super::Settings::new().with_budget(super::BUDGET);
        let (mut scratch, stop) = (super::Scratch::new(), super::Stop::new());
        let mut cx = super::Cx::new(&doc, &settings, &mut scratch, &stop, &super::NoTrace);
        let d = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
            .unwrap_or_else(|e| panic!("{key}: {e:?}"));
        let removed =
            super::scx_volume(&o.body).unwrap() - super::scx_volume(&d.done.body).unwrap();
        assert_eq!(d.done.body.faces().len(), 8, "{key}");
        let want = w.taken_off();
        // scx is within 2.2e-11 on all six (12-06); the pin refuses them all as too large
        assert!(
            (removed - want).abs() <= 1e-9 * want.max(1.0),
            "{key}: removed {removed:.12} against the rolling ball's {want:.12}"
        );
    }
}

/// Keep the same wall and vary only the radius. At the end plane the straight
/// centre lies k = r hypot(1, 1/16) - 2 past the seam. The sag on D = 3 - r
/// is 9.998624e-6 then 1.000312e-5 mm, either side of the document zone.
/// Below it the cut is straight. Above it the roll adds 6.827574e-8 mm³.
/// Independently, slice parallel to the slope at distance r(1+t). In that
/// plane offset the ellipse (A D sin a, 3 - D cos a), A = sqrt(257), by
/// r sqrt(1-t²) along its outer normal. Integrate the extra depth over the
/// old wall and the straight cut up to the end plane, then over r dt.
#[test]
fn the_end_cut_keeps_only_a_roll_larger_than_the_zone() {
    let calls = super::pt_calls();
    let c = calls
        .iter()
        .find(|c| c.case == "pt-9e77ae63d633f203" && c.index == 0)
        .unwrap();
    let o = super::open(&c.record).unwrap();
    let (mut asks, opts) = super::asks(c, &o).map_err(|l| l.why()).unwrap();
    let doc = super::Document::default();
    let settings = super::Settings::new().with_budget(super::BUDGET);
    for (r, faces, want) in [
        (2.000_567, 8, 27.538_240_798_442_33),
        (2.000_568, 9, 27.538_268_397_160_863),
    ] {
        let [ask] = asks.as_mut_slice() else {
            panic!("expected one round")
        };
        ask.size = scx_blend::Size::Radius(super::Length::from_mm(r));
        let (mut scratch, stop) = (super::Scratch::new(), super::Stop::new());
        let mut cx = super::Cx::new(&doc, &settings, &mut scratch, &stop, &super::NoTrace);
        let d = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx).unwrap();
        assert_eq!(d.done.body.faces().len(), faces, "r {r}");
        let removed =
            super::scx_volume(&o.body).unwrap() - super::scx_volume(&d.done.body).unwrap();
        assert!(
            (removed - want).abs() <= 1e-9 * want,
            "r {r}: {removed} for {want}"
        );
    }
}
