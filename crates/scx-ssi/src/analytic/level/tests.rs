// Written for solidcorex. Apache-2.0.
//! Two level tubes of one radius against the tubes themselves: every point's distance from both
//! centre circles, the ends in closed form, and the whole section found on the way.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Surface, Torus};

use super::Pair;
use crate::SsiError;
use crate::analytic::{Contact, Intersection, IntersectionCurve, intersect};

const TOL: f64 = 1e-5;

/// A ring torus about a line along z, its extent the angles `u` round it from `seam` and the tube
/// angles `v`.
#[derive(Clone, Copy, Debug)]
struct Ring {
    o: Point3,
    major: f64,
    minor: f64,
    v: [f64; 2],
    u: [f64; 2],
    seam: f64,
    /// Whether its frame points down, so that its own tube angles run the other way.
    down: bool,
}

impl Ring {
    fn new(x: f64, major: f64, minor: f64) -> Self {
        Self {
            o: Point3::new(x, 0.0, 4.0),
            major,
            minor,
            v: [0.0, FRAC_PI_2],
            u: [0.0, TAU],
            seam: 0.0,
            down: false,
        }
    }

    fn surface(&self) -> (Surface, Extent2d) {
        let (s, c) = fmath::sin_cos(self.seam);
        let up = if self.down { -Vec3::Z } else { Vec3::Z };
        let t = Torus::new(
            Frame::new(self.o, up, Vec3::new(c, s, 0.0)).unwrap(),
            Length::from_mm(self.major),
            Length::from_mm(self.minor),
            Sense::Forward,
        )
        .unwrap();
        let [v0, v1] = if self.down {
            [-self.v[1], -self.v[0]]
        } else {
            self.v
        };
        let (lo, hi) = (
            t.from_step(Point2::new(self.u[0], v0)),
            t.from_step(Point2::new(self.u[1], v1)),
        );
        (
            Surface::Torus(t),
            Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
        )
    }

    /// `p`'s signed distance from the tube.
    fn off(&self, p: Point3) -> f64 {
        let v = p - self.o;
        fmath::hypot(fmath::hypot(v.x, v.y) - self.major, v.z) - self.minor
    }
}

fn solve(a: &Ring, b: &Ring) -> Closed<Intersection> {
    let ((sa, ea), (sb, eb)) = (a.surface(), b.surface());
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    intersect(&sa, &ea, &sb, &eb, [Accuracy::ZERO; 2], res)
}

/// The curves, each on both tubes to the distance it states.
fn curves(tag: &str, a: &Ring, b: &Ring) -> Vec<IntersectionCurve> {
    let found = match solve(a, b).as_solved() {
        Some(Intersection::Pieces { curves, points }) => {
            assert!(points.is_empty(), "{tag}: {points:?}");
            curves.clone()
        }
        other => panic!("{tag}: {other:?}"),
    };
    for c in &found {
        assert!(matches!(c.curve, Curve::Nurbs(_)), "{tag}");
        assert_eq!(c.contact, Contact::Transversal, "{tag}");
        let on = c.on_surfaces.unwrap().mm();
        assert!(on == c.near.mm() && on <= TOL / 64.0, "{tag}: {on}");
        for i in 0..=4000 {
            let t = c.span.min() + (c.span.max() - c.span.min()) * f64::from(i) / 4000.0;
            let p = c.curve.point(t);
            let off = a.off(p).abs().max(b.off(p).abs());
            assert!(off <= on, "{tag}: {off} off at {p:?}");
        }
    }
    found
}

fn ends(c: &IntersectionCurve) -> [Point3; 2] {
    [c.span.min(), c.span.max()].map(|t| c.curve.point(t))
}

/// The posts of radius `big` and `other`, `d` apart, rounded by `r`: the tubes of their top edges.
fn rounded(big: f64, other: f64, d: f64, r: f64) -> [Ring; 2] {
    [Ring::new(0.0, big - r, r), Ring::new(d, other - r, r)]
}

/// Where the walls of the posts cross, by the law of cosines, at the height the rounds start.
fn foot(big: f64, other: f64, d: f64) -> [f64; 2] {
    let x = (d * d + big * big - other * other) / (2.0 * d);
    [x, (big * big - x * x).sqrt()]
}

/// The rounds of two posts' top edges from half the size at which their circles touch to half as
/// much again, that size itself, and a rounding to a thousandth beside it. Short of it the section
/// is two curves from the circles' crossing down; at it and past it one, over the top.
#[test]
fn rounds_that_cross_touch_and_part() {
    for (big, other, d) in [(10.0, 10.0, 18.0), (10.0, 10.0, 19.9), (10.0, 6.0, 14.0)] {
        let half = 0.5 * (big + other - d);
        let [x, y] = foot(big, other, d);
        for by in [
            -0.5, -1e-2, -1e-4, -1e-6, -1e-9, -1e-12, 0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.5,
        ] {
            let r = half * (1.0 + by);
            for seam in [0.0, 37.0_f64.to_radians()] {
                for down in [false, true] {
                    let tag = format!("R{big} R{other} d {d} by {by} seam {seam} {down}");
                    let [a, b] = rounded(big, other, d, r).map(|t| Ring { seam, down, ..t });
                    let found = curves(&tag, &a, &b);
                    // How far under the tops the circles pass one another.
                    let short = half - r;
                    let one = short * r * 2.0 <= 1e-9 || short <= TOL;
                    assert_eq!(found.len(), if one { 1 } else { 2 }, "{tag}");
                    for c in &found {
                        for p in ends(c) {
                            let low = p.distance(Point3::new(x, y.copysign(p.y), 4.0));
                            // The circles' own crossing.
                            let [tx, ty] = foot(big - r, other - r, d);
                            let top = p.distance(Point3::new(tx, ty.copysign(p.y), 4.0 + r));
                            assert!(low <= TOL || (!one && top <= TOL), "{tag}: {p:?}");
                        }
                    }
                }
            }
        }
    }
}

/// The whole outsides of two tubes that stand apart meet in one closed curve, those of tubes whose
/// circles cross in two, from top to bottom; and the length is that of the section sampled.
#[test]
fn whole_outsides() {
    for (d, pieces) in [(19.0, 1), (18.0, 1), (17.0, 2)] {
        let outside = |x: f64| Ring {
            v: [-FRAC_PI_2, FRAC_PI_2],
            ..Ring::new(x, 9.0, 1.0)
        };
        let (a, b) = (outside(0.0), outside(d));
        let found = curves(&format!("d {d}"), &a, &b);
        assert_eq!(found.len(), pieces, "d {d}");
        for c in &found {
            let [p, q] = ends(c);
            assert_eq!(p == q, pieces == 1, "d {d}");
        }
        // The middle plane holds the section of two alike: `(rho - 9)^2 + w^2 = 1` over it.
        let steps = 200_000_u32;
        // The tube angle where that plane leaves the outside or the tube, and even steps there.
        let last = fmath::acos((0.5 * d - 9.0).max(0.0));
        let at = |i: u32| {
            let f = last * fmath::sin(-FRAC_PI_2 + PI * f64::from(i) / f64::from(steps));
            let rho = 9.0 + fmath::cos(f);
            let y = (rho * rho - 0.25 * d * d).max(0.0).sqrt();
            Point3::new(0.5 * d, y, fmath::sin(f))
        };
        let length: f64 = (1..=steps).map(|i| 2.0 * at(i - 1).distance(at(i))).sum();
        let got: f64 = found
            .iter()
            .map(|c| {
                let n = 20_000_u32;
                let p = |i: u32| {
                    let share = f64::from(i) / f64::from(n);
                    c.curve
                        .point(c.span.min() + (c.span.max() - c.span.min()) * share)
                };
                (1..=n).map(|i| p(i - 1).distance(p(i))).sum::<f64>()
            })
            .sum();
        assert!((got - length).abs() <= 1e-3, "d {d}: {got} vs {length}");
    }
}

/// An extent that ends short of the tops gives the two sides; one inside a centre circle, tubes of
/// two radii and tubes not level are left to the other methods.
#[test]
fn what_is_answered() {
    let [a, b] = rounded(10.0, 10.0, 18.0, 1.0);
    let short = |t: Ring| Ring { v: [0.0, 1.2], ..t };
    let found = curves("short of the tops", &short(a), &short(b));
    assert_eq!(found.len(), 2);
    for c in &found {
        let top = ends(c).map(|p| p.z).into_iter().fold(0.0, f64::max);
        assert!((top - 4.0 - fmath::sin(1.2)).abs() <= TOL, "{top}");
    }
    let general = |a: &Ring, b: &Ring| {
        super::section(
            &a.surface().0,
            &a.surface().1,
            &b.surface().0,
            &b.surface().1,
            TOL,
        )
        .is_none()
    };
    assert!(!general(&a, &b));
    let over = Ring {
        v: [0.0, FRAC_PI_2 + 0.1],
        ..b
    };
    assert!(general(&a, &over));
    assert!(general(
        &a,
        &Ring {
            major: 9.1,
            minor: 0.9,
            ..b
        }
    ));
    assert!(general(
        &a,
        &Ring {
            o: Point3::new(18.0, 0.0, 4.001),
            ..b
        }
    ));
}

/// Tubes anywhere: tilted, up to kilometres off, their radii and heights a rounding apart, either sense,
/// their extents parts of the outsides. Each curve stands no farther off either stored tube than it
/// states and within both extents, and holds every point of the section well inside both: at the
/// angle `u` round the first circle the two tubes' common distance `d` past the circles solves
/// `(M_0 + d)^2 + D^2 - 2 (M_0 + d) D cos u = (M_1 + d)^2`, which is linear in it.
#[test]
fn sections_of_tubes_anywhere() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut draw = |lo: f64, hi: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        #[allow(clippy::cast_precision_loss)] // the top 53 bits, exact
        let share = (state >> 11) as f64 / (1_u64 << 53) as f64;
        lo + (hi - lo) * share
    };
    let (mut solved, mut held) = (0, 0);
    for case in 0..1500 {
        let r = draw(0.1, 2.0);
        let (ma, mb) = (r + draw(0.05, 20.0), r + draw(0.05, 20.0));
        // From just off nested to just touching, some within a hair of the circles' touch.
        let (least, most) = ((ma - mb).abs(), ma + mb);
        let d = match case % 4 {
            0 => most + 2.0 * r * draw(0.0, 0.9),
            1 => most + fmath::exp(draw(-30.0, -5.0)) * draw(-1.0, 1.0),
            2 => least + fmath::exp(draw(-9.0, 0.0)),
            _ => least + (most - least) * draw(0.05, 1.0),
        };
        let far = [0.0, 100.0, 3000.0][case % 3];
        let z = Vec3::new(draw(-1.0, 1.0), draw(-1.0, 1.0), draw(-1.0, 1.0));
        let place = Frame::new(
            Point3::new(draw(-far, far), draw(-far, far), draw(-far, far)),
            z,
            Vec3::new(0.3, 0.2, 0.9),
        )
        .unwrap();
        let (x, y, up) = (*place.x(), *place.y(), Vec3::from(place.z()));
        let mut one = |o: Point3, m: f64, r: f64| {
            let turn = draw(0.0, TAU);
            let (s, c) = fmath::sin_cos(turn);
            let down = draw(0.0, 1.0) < 0.5;
            let sense = [Sense::Forward, Sense::Reversed][usize::from(draw(0.0, 1.0) < 0.5)];
            let axis = if down { -up } else { up };
            let t = Torus::new(
                Frame::new(o, axis, x * c + y * s).unwrap(),
                Length::from_mm(m),
                Length::from_mm(r),
                sense,
            )
            .unwrap();
            let (v0, v1) = (draw(-FRAC_PI_2, 0.2), draw(0.3, FRAC_PI_2));
            let (u0, wide) = (draw(0.0, 3.0), draw(1.0, TAU));
            let (lo, hi) = (
                t.from_step(Point2::new(u0, v0)),
                t.from_step(Point2::new(u0 + wide, v1)),
            );
            let e = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
            (t, e)
        };
        let (ta, ea) = one(place.origin(), ma, r);
        let (tb, eb) = one(place.origin() + x * d, mb, f64::from_bits(r.to_bits() + 1));
        // How far `p` is from the tube, and how far inside its extent, in millimetres.
        let off = |t: &Torus, p: Point3| {
            let v = p - t.frame().origin();
            let h = v.dot(Vec3::from(t.frame().z()));
            let rho = v.cross(Vec3::from(t.frame().z())).length();
            fmath::hypot(rho - t.major().mm(), h) - t.minor().mm()
        };
        let inside = |t: &Torus, e: &Extent2d, p: Point3| {
            let f = t.frame();
            let v = p - f.origin();
            let up = Vec3::from(f.z()) * t.sense().sign();
            let (px, py, h) = (v.dot(*f.x()), v.dot(*f.y()), v.dot(up));
            let rho = fmath::hypot(px, py);
            let (lo, hi) = (t.to_step(e.min()), t.to_step(e.max()));
            let round = (fmath::atan2(py, px) - lo.x).rem_euclid(TAU);
            let wide = hi.x - lo.x;
            let u = if round <= wide {
                round.min(wide - round)
            } else {
                -(round - wide).min(TAU - round)
            };
            let w = fmath::atan2(h, rho - t.major().mm());
            (u * rho).min((w - lo.y).min(hi.y - w) * t.minor().mm())
        };
        let (sa, sb) = (Surface::Torus(ta), Surface::Torus(tb));
        let Some(found) = super::section(&sa, &ea, &sb, &eb, TOL) else {
            continue;
        };
        solved += 1;
        let tag = format!("case {case}: {ta:?} {ea:?} {tb:?} {eb:?}");
        let curves = match found.as_solved() {
            Some(Intersection::Empty) => &[][..],
            Some(Intersection::Pieces { curves, points }) => {
                assert!(points.is_empty(), "{tag}");
                curves
            }
            _ => panic!("{tag}: {found:?}"),
        };
        let mut on_curves = Vec::new();
        for c in curves {
            let on = c.on_surfaces.unwrap().mm();
            assert!(on <= TOL / 64.0, "{tag}: {on}");
            for i in 0..=600 {
                let p = c
                    .curve
                    .point(c.span.min() + (c.span.max() - c.span.min()) * f64::from(i) / 600.0);
                for (t, e) in [(&ta, &ea), (&tb, &eb)] {
                    assert!(off(t, p).abs() <= on, "{tag}: {} at {p:?}", off(t, p));
                    let past = -inside(t, e, p);
                    // Over the top of circles that all but touch the curve runs on.
                    assert!(past <= 3.0 * TOL, "{tag}: {past} past at {p:?}");
                }
                on_curves.push(p);
            }
        }
        let step = curves
            .iter()
            .map(|c| (c.span.max() - c.span.min()) / 600.0)
            .fold(0.0, f64::max);
        for i in 0..400 {
            let u = TAU * (f64::from(i) + 0.5) / 400.0;
            let (s, c) = fmath::sin_cos(u);
            let out = (mb * mb - ma * ma - d * d + 2.0 * ma * d * c) / (2.0 * (ma - mb - d * c));
            if !(0.0..=r).contains(&out) {
                continue;
            }
            let w = (r * r - out * out).sqrt();
            for h in [w, -w] {
                let p = place.origin() + (x * c + y * s) * (ma + out) + up * h;
                if inside(&ta, &ea, p) < 3.0 * TOL || inside(&tb, &eb, p) < 3.0 * TOL {
                    continue;
                }
                held += 1;
                let near = on_curves
                    .iter()
                    .map(|q| q.distance(p))
                    .fold(f64::INFINITY, f64::min);
                assert!(near <= step + 1e-3, "{tag}: {p:?} missed by {near}");
            }
        }
    }
    assert!(solved > 1400 && held > 5000, "{solved} solved, {held} held");
}

/// A point at the angles `u` and `v` of the ring torus of radii `m` and `r` about `f`.
fn on(f: &Frame, [m, r]: [f64; 2], u: f64, v: f64) -> Point3 {
    let ((s, c), (h, k)) = (fmath::sin_cos(u), fmath::sin_cos(v));
    f.origin() + (*f.x() * c + *f.y() * s) * (m + r * k) + Vec3::from(f.z()) * (r * h)
}

/// The angles of `p` about the same, `u` in `[0, 2 pi)`, and its distance off it.
fn read(f: &Frame, [m, r]: [f64; 2], p: Point3) -> [f64; 3] {
    let v = p - f.origin();
    let (x, y, h) = (v.dot(*f.x()), v.dot(*f.y()), v.dot(Vec3::from(f.z())));
    let out = fmath::hypot(x, y) - m;
    [
        fmath::atan2(y, x).rem_euclid(TAU),
        fmath::atan2(h, out),
        fmath::hypot(out, h) - r,
    ]
}

/// A torus with the step angles `u` and `v` its extent spans, read as it is stored.
type Window = (Frame, [f64; 2], [f64; 2], [f64; 2]);

fn stored((f, [m, r], u, v): &Window) -> (Surface, Extent2d) {
    let t = Torus::new(*f, Length::from_mm(*m), Length::from_mm(*r), Sense::Forward).unwrap();
    let (lo, hi) = (
        t.from_step(Point2::new(u[0], v[0])),
        t.from_step(Point2::new(u[1], v[1])),
    );
    let e = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
    (Surface::Torus(t), e)
}

/// The points of the section of the tubes as stored, inside both windows by more than `clear`
/// radians: along `a`'s tube angle, the crossing with `b` beside the level one found by halving.
fn truth(a: &Window, b: &Window, clear: f64) -> Vec<Point3> {
    let ((fa, ra, ua, va), (fb, rb, ub, vb)) = (a, b);
    let d = (fb.origin() - fa.origin()).length();
    let within = |x: f64, [lo, hi]: [f64; 2]| x > lo + clear && x < hi - clear;
    let round = |x: f64, [lo, hi]: [f64; 2]| {
        let on = (x - lo).rem_euclid(TAU);
        on > clear && on < hi - lo - clear
    };
    let mut found = Vec::new();
    for i in 0..200 {
        let v = va[0] + (va[1] - va[0]) * (f64::from(i) + 0.5) / 200.0;
        let out = ra[1] * fmath::cos(v);
        let (p, q) = (ra[0] + out, rb[0] + out);
        let c = (d * d + p * p - q * q) / (2.0 * d * p);
        if c.abs() >= 1.0 {
            continue;
        }
        for side in [1.0, -1.0] {
            let off = |u: f64| read(fb, *rb, on(fa, *ra, side * u, v))[2];
            // from over `b`'s centre circle, inside its tube, out
            let near = (d * d + p * p - rb[0] * rb[0]) / (2.0 * d * p);
            let (mut lo, mut hi) = (fmath::acos(near.min(1.0)), fmath::acos(c) + 0.1);
            if off(lo) >= 0.0 || off(hi) <= 0.0 {
                continue;
            }
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if off(mid) > 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            let p = on(fa, *ra, side * hi, v);
            let [u, _, _] = read(fa, *ra, p);
            let [w, z, _] = read(fb, *rb, p);
            if round(u, *ua) && within(v, *va) && round(w, *ub) && within(z, *vb) {
                found.push(p);
            }
        }
    }
    found
}

/// Whether the section of the tubes as stored passes `p`, near both tubes' tops or under them: on
/// one tube within twice the tolerance of it, the other is crossed. No farther inside either centre circle
/// than the tolerance, past which the point is out of both windows. Of tubes exactly alike and level,
/// or so far out that the reading's own rounding is no less than what is asked, nothing is asked.
fn there(a: &Window, b: &Window, p: Point3) -> bool {
    let ((fa, [ma, r], ..), (fb, [mb, rb], ..)) = (a, b);
    let up = |f: &Frame| Vec3::from(f.z());
    let level = fa.origin().z == fb.origin().z && up(fa) == up(fb) && r == rb;
    if level || fa.origin().x.abs().max(fb.origin().x.abs()) > 1e3 {
        return true;
    }
    // the upright one of the two
    let ((f, m, r), (g, n, rb)) = if up(fa) == Vec3::Z {
        ((fa, ma, r), (fb, mb, rb))
    } else {
        ((fb, mb, rb), (fa, ma, r))
    };
    let side = (g.origin().x - f.origin().x).signum();
    let v = p - f.origin();
    let (mut under, mut over) = (false, false);
    for (i, k) in (-16_i32..=16).flat_map(|i| (-4_i32..=4).map(move |k| (i, k))) {
        let x = side * v.x + 2.0 * TOL * f64::from(i) / 16.0;
        let y = v.y + 2.0 * TOL * f64::from(k) / 4.0;
        let out = fmath::hypot(x, y) - m;
        let w = ((r - out) * (r + out)).max(0.0).sqrt();
        let q = f.origin() + Vec3::new(side * x, y, if v.z < 0.0 { -w } else { w });
        let far = q - g.origin();
        let beyond = fmath::hypot(far.dot(*g.x()), far.dot(*g.y())) - n;
        if out < -TOL || beyond < -TOL {
            continue;
        }
        let off = read(g, [*n, *rb], q)[2];
        under |= off <= 5e-14;
        over |= off >= -5e-14;
    }
    under && over
}

/// Whether the closed form answers the two windows; where it does, its curves hold every point of
/// `truth`.
fn answered(tag: &str, a: &Window, b: &Window, truth: &[Point3]) -> bool {
    let ((sa, ea), (sb, eb)) = (stored(a), stored(b));
    let Some(found) = super::section(&sa, &ea, &sb, &eb, TOL) else {
        return false;
    };
    let curves = match found.as_solved() {
        Some(Intersection::Empty) => &[][..],
        Some(Intersection::Pieces { curves, points }) => {
            for p in points {
                assert!(there(a, b, p.point), "{tag}: no section by {p:?}");
            }
            curves
        }
        _ => panic!("{tag}: {found:?}"),
    };
    let points: Vec<(Point3, f64)> = curves
        .iter()
        .flat_map(|c| {
            let step = (c.span.max() - c.span.min()) / 4000.0;
            (0..=4000).map(move |i| (c.curve.point(c.span.min() + step * f64::from(i)), step))
        })
        .collect();
    for (p, _) in points.iter().step_by(50) {
        assert!(there(a, b, *p), "{tag}: no section by {p:?}");
    }
    for p in truth {
        assert!(
            points
                .iter()
                .any(|(q, step)| q.distance(*p) <= step + 2.0 * TOL),
            "{tag}: {p:?} of the section is on none of {} curves",
            curves.len()
        );
    }
    true
}

/// Two rings of a ten and a one, the second `2^-26` higher: beside their tops that moves the section
/// by 1.3e-4, out of a narrow window. Never told empty, nor one piece where the window holds
/// another; the same windows on level rings are answered.
#[test]
fn a_lift_of_a_hair_beside_the_tops() {
    let ring =
        |x: f64, lift: f64| Frame::new(Point3::new(x, 0.0, 4.0 + lift), Vec3::Z, Vec3::X).unwrap();
    let r = [10.0, 1.0];
    let top = |from: f64, to: f64| [FRAC_PI_2 - from, FRAC_PI_2 - to];
    let lift = fmath::powi(2.0, -26);
    // where the section crosses the first ring at 5e-5 under its top
    let raised = 0.927_312_481_340_824_6;
    let level = fmath::acos(6.0 / (10.0 + fmath::sin(5e-5)));
    let mut control = 0;
    for half in [3e-6, 5e-6, 6e-6] {
        // the window about the crossing alone, and one that holds the other side's too
        for (high, at) in [(lift, raised), (0.0, level)] {
            for both in [false, true] {
                let to = if both { TAU - level + 1e-5 } else { at + half };
                let far = 1_000_000.0;
                let a = (ring(far, 0.0), r, [at - half, to], top(8e-5, 2e-5));
                let b = (ring(far + 12.0, high), r, [0.0, TAU], top(22e-5, 5e-5));
                let points = truth(&a, &b, 1e-7);
                assert!(!points.is_empty(), "{half} {high} {both}");
                for (one, two) in [(&a, &b), (&b, &a)] {
                    let tag = format!("half {half} lift {high} both {both}");
                    let told = answered(&tag, one, two, &points);
                    assert_eq!(told, high == 0.0, "{tag}");
                    control += usize::from(told);
                    // nor by the rest of the pair's methods
                    let ((sa, ea), (sb, eb)) = (stored(one), stored(two));
                    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
                    let found = intersect(&sa, &ea, &sb, &eb, [Accuracy::ZERO; 2], res);
                    assert!(
                        !matches!(found.as_solved(), Some(Intersection::Empty)),
                        "{tag}"
                    );
                }
            }
        }
    }
    assert_eq!(control, 12);
}

/// Narrow windows about a point of the section of tubes a hair off being level, alike and upright:
/// whatever the closed form answers holds all of the section of the tubes as stored.
#[test]
fn windows_on_tubes_a_hair_apart() {
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut draw = |lo: f64, hi: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        #[allow(clippy::cast_precision_loss)] // the top 53 bits, exact
        let share = (state >> 11) as f64 / (1_u64 << 53) as f64;
        lo + (hi - lo) * share
    };
    let (mut told, mut held, mut left, mut level) = (0, 0, 0, [0, 0]);
    for case in 0..3000 {
        let r = draw(0.2, 2.0);
        let (ma, mb) = (r + draw(0.5, 20.0), r + draw(0.5, 20.0));
        let (least, most) = ((ma - mb).abs(), ma + mb);
        let d = least + (most - least) * draw(0.1, 1.0);
        let far = [0.0, 100.0, 1e6][case % 3];
        let hair = |x: f64| fmath::exp(x) * f64::from(u8::from(case % 5 != 0));
        let (lift, wide, tilt) = (
            hair(draw(-37.0, -14.0)) * draw(-1.0, 1.0),
            hair(draw(-37.0, -14.0)) * draw(-1.0, 1.0),
            hair(draw(-37.0, -14.0)),
        );
        let fa = Frame::new(Point3::new(far, 0.0, 4.0), Vec3::Z, Vec3::X).unwrap();
        let fb = Frame::new(
            Point3::new(far + d, 0.0, 4.0 + lift),
            Vec3::new(0.3 * tilt, tilt, 1.0),
            Vec3::X,
        )
        .unwrap();
        // the middle of the windows, from the tops to a turn of 1.2 under them, and their sizes
        let v = FRAC_PI_2 - fmath::exp(draw(-11.0, 0.2));
        let small = fmath::exp(draw(-12.0, -1.0));
        let out = r * fmath::cos(v);
        let (p, q) = (ma + out, mb + out);
        let c = (d * d + p * p - q * q) / (2.0 * d * p);
        if c.abs() >= 0.999 {
            continue;
        }
        let u = fmath::acos(c) + small * draw(-2.0, 2.0);
        let high = |by: f64| (v + by).min(FRAC_PI_2);
        let (below, above) = (small * draw(0.2, 2.0), small * draw(0.2, 2.0));
        let a = (
            fa,
            [ma, r],
            [u - small, u + small * draw(0.5, 200.0)],
            [v - below, high(above)],
        );
        let b = (
            fb,
            [mb, r + wide],
            [0.0, TAU],
            [v - small * draw(0.2, 4.0), high(small * draw(0.2, 4.0))],
        );
        if a.2[1] - a.2[0] >= 6.0 {
            continue;
        }
        let points = truth(&a, &b, 3.0 * TOL / r);
        for (one, two) in [(&a, &b), (&b, &a)] {
            level[0] += usize::from(case % 5 == 0);
            let tag = format!("case {case} lift {lift:e} wide {wide:e} tilt {tilt:e}: {a:?} {b:?}");
            if answered(&tag, one, two, &points) {
                told += 1;
                level[1] += usize::from(case % 5 == 0);
                held += points.len();
            } else {
                left += 1;
            }
        }
    }
    assert!(
        told > 1500 && held > 100_000 && left > 100 && 10 * level[1] > 9 * level[0],
        "{told} told, {held} held, {left} left, level {level:?}"
    );
}

/// Two rings of a ten and a one whose centre circles touch, the second `2^-42` higher: beside the touch
/// neither top is over the other, and the section is two pieces that end 2.6e-3 either side of it. No
/// curve is told through the touch: it is unresolved, at once; level rings have one.
#[test]
fn a_lift_of_a_hair_where_the_circles_touch() {
    let ring = |x: f64, lift: f64| Frame::new(Point3::new(x, 0.0, lift), Vec3::Z, Vec3::X).unwrap();
    let (r, v) = ([10.0, 1.0], [FRAC_PI_2 - 0.01, FRAC_PI_2]);
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    for half in [4e-6, 0.01] {
        for lift in [0.0, fmath::powi(2.0, -42), -fmath::powi(2.0, -42)] {
            let a = (ring(0.0, 0.0), r, [-half, half], v);
            let b = (ring(20.0, lift), r, [0.0, TAU], v);
            let points = truth(&a, &b, 1e-6);
            // the narrow window holds none of the two pieces
            assert_eq!(points.is_empty(), half < 1e-3, "{half} {lift}");
            for (one, two) in [(&a, &b), (&b, &a)] {
                let tag = format!("half {half} lift {lift:e}");
                assert_eq!(answered(&tag, one, two, &points), lift == 0.0, "{tag}");
                let ((sa, ea), (sb, eb)) = (stored(one), stored(two));
                let found = intersect(&sa, &ea, &sb, &eb, [Accuracy::ZERO; 2], res);
                if lift == 0.0 {
                    let Some(Intersection::Pieces { curves, .. }) = found.as_solved() else {
                        panic!("{tag}: {found:?}");
                    };
                    let [c] = &curves[..] else {
                        panic!("{tag}: {} curves", curves.len());
                    };
                    assert_eq!(c.contact, Contact::Transversal, "{tag}");
                    continue;
                }
                assert!(found.as_solved().is_none(), "{tag}: {found:?}");
                // nor does the general method look for what it cannot tell; that nothing of the
                // section is in the narrow window it can
                let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
                let (acc, by) = ([Accuracy::ZERO; 2], res.approx());
                let told = crate::intersect(&sa, &ea, &sb, &eb, acc, res, by, &mut budget, &stop);
                if half < 1e-3 {
                    let Ok(crate::Answer::Traced(t)) = told else {
                        panic!("{tag}: {told:?}");
                    };
                    assert!(
                        t.branches.is_empty() && t.touches.is_empty(),
                        "{tag}: {t:?}"
                    );
                    continue;
                }
                let Err(SsiError::Unresolved { at, .. }) = told else {
                    panic!("{tag}: {told:?}");
                };
                assert!(
                    at.distance(Point3::new(10.0, 0.0, 1.0)) < 1e-9,
                    "{tag}: {at:?}"
                );
                assert_eq!(budget.used(), 0, "{tag}");
            }
        }
    }
}

/// Windows about the touch of circles that touch, or cross or stand apart by a little, on tubes a hair
/// off being level, alike and upright: what the closed form answers is all there and is all of it, and
/// it answers every level pair.
#[test]
fn windows_where_the_circles_nearly_touch() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut draw = |lo: f64, hi: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        #[allow(clippy::cast_precision_loss)] // the top 53 bits, exact
        let share = (state >> 11) as f64 / (1_u64 << 53) as f64;
        lo + (hi - lo) * share
    };
    let (mut told, mut left, mut level) = (0, 0, 0);
    for case in 0..2000 {
        let r = draw(0.2, 2.0);
        let (ma, mb) = (r + draw(0.5, 20.0), r + draw(0.5, 20.0));
        let past = [0.0, 1.0, -1.0, 1.0][case % 4] * fmath::exp(draw(-26.0, -2.0));
        let even = case % 5 == 0;
        let mut hair = || {
            if even {
                0.0
            } else {
                fmath::exp(draw(-37.0, -28.0))
            }
        };
        let (lift, wide, tilt) = (hair() - hair(), hair() - hair(), hair());
        let fa = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let fb = Frame::new(
            Point3::new(ma + mb + past, 0.0, lift),
            Vec3::new(0.3 * tilt, tilt, 1.0),
            Vec3::X,
        )
        .unwrap();
        let round = |draw: &mut dyn FnMut(f64, f64) -> f64| fmath::exp(draw(-13.0, -1.0));
        let u = [-round(&mut draw), round(&mut draw)];
        let (va, vb) = (fmath::exp(draw(-9.0, 0.3)), fmath::exp(draw(-9.0, 0.3)));
        let a = (fa, [ma, r], u, [FRAC_PI_2 - va, FRAC_PI_2]);
        let b = (fb, [mb, r + wide], [0.0, TAU], [FRAC_PI_2 - vb, FRAC_PI_2]);
        let points = truth(&a, &b, 3.0 * TOL / r);
        for (one, two) in [(&a, &b), (&b, &a)] {
            let tag = format!(
                "case {case} past {past:e} lift {lift:e} wide {wide:e} tilt {tilt:e}: {a:?} {b:?}"
            );
            let own = answered(&tag, one, two, &points);
            // where the windows reach under the middle, the section's highest place
            if even && 0.5 * past < r * fmath::sin(va.min(vb)) - 2.0 * TOL {
                assert!(own, "{tag}");
                level += 1;
            }
            told += usize::from(!even && own);
            left += usize::from(!even && !own);
        }
    }
    assert!(
        told > 200 && left > 200 && level > 600,
        "{told} told, {left} left, {level} level"
    );
}

/// The isolated points, no curve beside them.
fn points(tag: &str, a: &Ring, b: &Ring) -> Vec<Point3> {
    match solve(a, b).as_solved() {
        Some(Intersection::Empty) => Vec::new(),
        Some(Intersection::Pieces { curves, points }) => {
            assert!(curves.is_empty(), "{tag}: {curves:?}");
            points.iter().map(|p| p.point).collect()
        }
        other => panic!("{tag}: {other:?}"),
    }
}

/// Two extents that hold one place of the section between them, on a side of each, meet there: a
/// quarter of one tube above the line of centres and one of the other below it, up to an overlap
/// or a gap within the tolerance. An extent that starts at the wall where the section ends, and so
/// along it, is left to the general method.
#[test]
fn a_place_on_the_sides_of_both() {
    let outside = |x: f64, u: [f64; 2]| Ring {
        v: [-FRAC_PI_2, FRAC_PI_2],
        u,
        ..Ring::new(x, 9.0, 1.0)
    };
    for (d, high) in [(19.0, 0.75_f64.sqrt()), (18.0, 1.0)] {
        for (over, held) in [(0.0, true), (0.4, true), (-0.4, true), (-4.0, false)] {
            let tag = format!("d {d}, {over} over");
            let a = outside(0.0, [-over * TOL / 10.0, FRAC_PI_2]);
            let b = outside(d, [PI, 1.5 * PI]);
            let mut found = points(&tag, &a, &b);
            found.sort_by(|p, q| p.z.total_cmp(&q.z));
            let at = [-high, high].map(|w| Point3::new(0.5 * d, 0.0, 4.0 + w));
            assert_eq!(found.len(), if held { 2 } else { 0 }, "{tag}: {found:?}");
            for (p, q) in found.iter().zip(at) {
                assert!(p.distance(q) <= TOL, "{tag}: {p:?}");
            }
        }
    }
    let [a, b] = rounded(10.0, 10.0, 18.0, 1.0);
    let [x, y] = foot(10.0, 10.0, 18.0);
    let past = Ring {
        u: [fmath::atan2(y, x), PI],
        ..a
    };
    // A side that leaves along the section: an extent 2e-7 wider holds 4e-4 of it, so the pair is not
    // answered in closed form (module docs, "What the extents keep").
    let ((sa, ea), (sb, eb)) = (past.surface(), b.surface());
    assert!(super::section(&sa, &ea, &sb, &eb, TOL).is_none());
}

/// The tubes of [`a_lift_of_a_hair_where_the_circles_touch`] over windows that do not hold the gap at the
/// touch: far from it, on one side of it, within it, or the other tube's off it. Each is answered:
/// nothing, or the piece it holds. Only where both windows hold the gap, on any copy of the turn, is the
/// touch unresolved at once. A set stop is seen first in either case.
#[test]
fn windows_that_do_not_hold_the_touch() {
    let ring = |x: f64, lift: f64| Frame::new(Point3::new(x, 0.0, lift), Vec3::Z, Vec3::X).unwrap();
    let (r, v) = ([10.0, 1.0], [FRAC_PI_2 - 0.01, FRAC_PI_2]);
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    let (at, full) = ([-0.01, 0.01], [0.0, TAU]);
    let on = |[lo, hi]: [f64; 2], by: f64| [lo + by, hi + by];
    // the two windows round the circles, and the branches told: none where the touch is unresolved
    let cases = [
        (at, full, None),
        (on(at, TAU), full, None),
        (on(at, -TAU), on(at, PI), None),
        (at, on(at, -PI), None),
        ([3.1, 3.2], full, Some(0)),
        ([0.01, 0.02], full, Some(1)),
        (on([0.01, 0.02], TAU), full, Some(1)),
        ([-0.02, -0.01], full, Some(1)),
        ([-1e-4, 1e-4], full, Some(0)),
        (at, [0.0, 0.1], Some(0)),
        (at, on([0.002, 0.008], PI), Some(1)),
        (at, on([-1e-4, 1e-4], PI), Some(0)),
    ];
    for lift in [fmath::powi(2.0, -42), -fmath::powi(2.0, -42)] {
        for (ua, ub, want) in cases {
            let a = (ring(0.0, 0.0), r, ua, v);
            let b = (ring(20.0, lift), r, ub, v);
            for (one, two) in [(&a, &b), (&b, &a)] {
                let tag = format!("lift {lift:e} {ua:?} {ub:?}");
                let ((sa, ea), (sb, eb)) = (stored(one), stored(two));
                let (acc, by) = ([Accuracy::ZERO; 2], res.approx());
                let ask = |stop: &Stop| {
                    let mut budget = Budget::new(1_000_000);
                    let told =
                        crate::intersect(&sa, &ea, &sb, &eb, acc, res, by, &mut budget, stop);
                    (told, budget.used())
                };
                match (ask(&Stop::new()), want) {
                    ((Err(SsiError::Unresolved { at, .. }), 0), None) => {
                        let touch = Point3::new(10.0, 0.0, 1.0);
                        assert!(at.distance(touch) < 1e-9, "{tag}: {at:?}");
                    }
                    ((Ok(crate::Answer::Traced(t)), used), Some(n)) => {
                        assert_eq!(t.branches.len(), n, "{tag}: {t:?}");
                        assert!(t.touches.is_empty() && used < 1000, "{tag}: {used}");
                    }
                    (got, _) => panic!("{tag}: {got:?}"),
                }
                let stop = Stop::new();
                stop.set();
                let (told, _) = ask(&stop);
                assert!(matches!(told, Err(SsiError::Stopped)), "{tag}: {told:?}");
            }
        }
    }
}

/// A cubic that stays at one place of the hyperbola, as near as a double comes: what `bent` allows is
/// no less than it stands off, in exact arithmetic.
#[test]
fn a_place_beside_the_hyperbola_is_within_its_bound() {
    let of = |x: f64| Expansion::of(x);
    let mut hidden = 0;
    for (big, d) in [(10.0, 17.3), (7.1, 12.9), (25.7, 31.3)] {
        let (ta, tb) = (Ring::new(0.0, big, 1.0), Ring::new(d, 6.3, 1.0));
        let (Surface::Torus(ta), Surface::Torus(tb)) = (ta.surface().0, tb.surface().0) else {
            panic!("two tori");
        };
        let p = Pair::of(&ta, &tb, TOL).unwrap();
        let (a2, b2) = (of(p.a).mul(&of(p.a)), of(p.b).mul(&of(p.b)));
        for k in 0..400 {
            let y = f64::from(k) * 0.0173;
            let x = p.a * (1.0 + (y / p.b) * (y / p.b)).sqrt();
            let bent = p.bent(&[[x, y, 0.0]; 4]);
            // `|x^2 b^2 - a^2 b^2 - a^2 y^2|` against `bent |a| b^2`
            let (x2, y2) = (of(x).mul(&of(x)), of(y).mul(&of(y)));
            let off = x2.sub(&a2).mul(&b2).sub(&a2.mul(&y2));
            let off = if off.sign() < 0 { off.neg() } else { off };
            let most = of(bent).mul(&of(p.a.abs())).mul(&b2);
            assert!(off.sub(&most).sign() <= 0, "{big} {d} {k}: {bent:e}");
            hidden += usize::from(off.sign() > 0);
        }
    }
    assert!(hidden > 0);
}
