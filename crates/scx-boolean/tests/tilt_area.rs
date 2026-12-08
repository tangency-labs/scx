// Written for solidcorex. Apache-2.0.
//! The face areas of `boxC ∩ turned ∩ torus` (the algebra suite's parts) against closed-form
//! truth, in both orders of the intersection (research 82 §9, §10).
//!
//! Every face lies on a plane of a block or on the torus, and its area is computed here
//! without the kernel:
//!
//! - **On a plane**, along each line of a family across it, the face's points are where
//!   every other half-space holds (a linear bound) and the point is inside the torus (a
//!   quartic in the line's parameter, its roots isolated between those of its derivatives
//!   and bisected to rounding). The chord length is then exact to rounding.
//! - **On the torus**, along each circle of constant `v`, a half-space `n . p <= d` holds on
//!   an arc `a cos u + b sin u <= c`, in closed form; the face's length is the measure of
//!   the arcs' intersection, times `r (R + r cos v)`.
//!
//! The outer integral is split where the set's combinatorics change (which bound gives each
//! end), found by a scan and bisected to rounding, and each piece is integrated by
//! double-exponential (tanh-sinh) quadrature, which is exact to rounding for the
//! square-root ends where a set appears or vanishes. Two scans of different resolution must
//! agree to `1e-12` relative, so a missed change shows.
//!
//! Each order's face areas, grouped by carrier, must match truth within `1e-9` relative plus
//! the bound the faces' edges state (`groups`): their stated accuracy times their length,
//! with the area integration's own error. The field path's chords left every face on a
//! traced edge about `5e-9` below it (82 §9); its proved spans stand within the bar.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::print_stdout,
    clippy::cast_precision_loss,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::recipe::frame_turned;

/// The torus: centre, major and minor radius (axis `z`).
const C: [f64; 3] = [5.0; 3];
const R: f64 = 5.0;
const RM: f64 = 1.5;
/// boxC: corner and size.
const BOX_O: [f64; 3] = [3.0, -2.0, 4.0];
const BOX_S: [f64; 3] = [8.0, 6.0, 5.0];
/// turned: corner, axis, angle, edge.
const TURN_O: [f64; 3] = [2.0; 3];
const TURN_AXIS: [f64; 3] = [1.0; 3];
const TURN_ANGLE: f64 = 0.5;
const TURN_S: f64 = 7.0;
/// Relative agreement of each face group's area with truth.
const REL: f64 = 1e-9;

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn add(a: [f64; 3], b: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] + b[0] * s, a[1] + b[1] * s, a[2] + b[2] * s]
}

/// A half-space `n . p <= d`, `n` unit.
#[derive(Clone, Copy, Debug)]
struct Half {
    n: [f64; 3],
    d: f64,
}

/// The twelve half-spaces: boxC's six, then turned's six.
fn halves() -> Vec<Half> {
    let mut h = Vec::new();
    for k in 0..3 {
        let mut n = [0.0; 3];
        n[k] = 1.0;
        h.push(Half {
            n: n.map(|x| -x),
            d: -BOX_O[k],
        });
        h.push(Half {
            n,
            d: BOX_O[k] + BOX_S[k],
        });
    }
    let f = frame_turned(TURN_O, TURN_AXIS, TURN_ANGLE);
    for a in [f.x, f.y, f.z] {
        let ao = dot(a, TURN_O);
        h.push(Half {
            n: a.map(|x| -x),
            d: -ao,
        });
        h.push(Half {
            n: a,
            d: ao + TURN_S,
        });
    }
    h
}

/// A set of intervals with the label of the bound that gives each end.
type Set = Vec<(f64, f64, u32, u32)>;

fn meet(a: &Set, b: &Set) -> Set {
    let mut out = Vec::new();
    for &(al, ah, ail, aih) in a {
        for &(bl, bh, bil, bih) in b {
            let (lo, li) = if al >= bl { (al, ail) } else { (bl, bil) };
            let (hi, hj) = if ah <= bh { (ah, aih) } else { (bh, bih) };
            if lo < hi {
                out.push((lo, hi, li, hj));
            }
        }
    }
    out.sort_by(|x, y| x.0.total_cmp(&y.0));
    out
}

fn measure(s: &Set) -> f64 {
    s.iter().map(|&(l, h, ..)| h - l).sum()
}

fn signature(s: &Set) -> Vec<u32> {
    s.iter().flat_map(|&(_, _, a, b)| [a, b]).collect()
}

fn horner(c: &[f64], t: f64) -> f64 {
    c.iter().rev().fold(0.0, |acc, &x| acc * t + x)
}

/// The real roots of the polynomial `c` (ascending powers) in `[lo, hi]`, each between two
/// consecutive roots of its derivative, by bisection to rounding.
fn roots(c: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    let mut c = c.to_vec();
    while c.len() > 1 && c.last() == Some(&0.0) {
        c.pop();
    }
    if c.len() <= 1 {
        return Vec::new();
    }
    if c.len() == 2 {
        let t = -c[0] / c[1];
        return if (lo..=hi).contains(&t) {
            vec![t]
        } else {
            Vec::new()
        };
    }
    let dc: Vec<f64> = c
        .iter()
        .enumerate()
        .skip(1)
        .map(|(k, &x)| x * k as f64)
        .collect();
    let mut pts = vec![lo];
    pts.extend(roots(&dc, lo, hi));
    pts.push(hi);
    let mut out = Vec::new();
    for w in pts.windows(2) {
        let (mut a, mut b) = (w[0], w[1]);
        let (fa, fb) = (horner(&c, a), horner(&c, b));
        if fa == 0.0 {
            out.push(a);
            continue;
        }
        if fa * fb >= 0.0 {
            continue;
        }
        for _ in 0..200 {
            let m = 0.5 * (a + b);
            if m <= a || m >= b {
                break;
            }
            if (horner(&c, m) < 0.0) == (fa < 0.0) {
                a = m;
            } else {
                b = m;
            }
        }
        out.push(0.5 * (a + b));
    }
    out.dedup();
    out
}

fn mul(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut o = vec![0.0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            o[i + j] += x * y;
        }
    }
    o
}

/// Label of the torus's `k`-th root, of the domain's ends and of the circle's wrap.
const TORUS: u32 = 1000;
const DOMAIN: u32 = 2000;
const WRAP: u32 = 3000;

/// The points of the line `a + t e`, `t` in `[lo, hi]`, inside the torus.
fn torus_on_line(a: [f64; 3], e: [f64; 3], lo: f64, hi: f64) -> Set {
    let (x0, y0, z0) = (a[0] - C[0], a[1] - C[1], a[2] - C[2]);
    let rho2 = [
        x0 * x0 + y0 * y0,
        2.0 * (x0 * e[0] + y0 * e[1]),
        e[0] * e[0] + e[1] * e[1],
    ];
    let z2 = [z0 * z0, 2.0 * z0 * e[2], e[2] * e[2]];
    let q = [
        rho2[0] + z2[0] + R * R - RM * RM,
        rho2[1] + z2[1],
        rho2[2] + z2[2],
    ];
    let mut f = mul(&q, &q);
    for (k, r) in rho2.iter().enumerate() {
        f[k] -= 4.0 * R * R * r;
    }
    let mut pts = vec![lo];
    pts.extend(roots(&f, lo, hi));
    pts.push(hi);
    let mut out = Vec::new();
    for (k, w) in pts.windows(2).enumerate() {
        let m = 0.5 * (w[0] + w[1]);
        if horner(&f, m) <= 0.0 {
            let li = if k == 0 { DOMAIN } else { TORUS + k as u32 };
            let hj = if k + 2 == pts.len() {
                DOMAIN + 1
            } else {
                TORUS + k as u32 + 1
            };
            out.push((w[0], w[1], li, hj));
        }
    }
    out
}

/// The face set along the line `a + t e`, `t` in `[lo, hi]`, on the plane of half `skip`.
fn plane_line(hs: &[Half], skip: usize, a: [f64; 3], e: [f64; 3], lo: f64, hi: f64) -> Set {
    let mut s: Set = vec![(lo, hi, DOMAIN, DOMAIN + 1)];
    for (j, h) in hs.iter().enumerate() {
        if j == skip {
            continue;
        }
        let k = dot(h.n, e);
        let rhs = h.d - dot(h.n, a);
        let id = j as u32;
        let part: Set = if k.abs() < 1e-14 {
            if rhs >= 0.0 {
                continue;
            }
            Vec::new()
        } else if k > 0.0 {
            vec![(f64::NEG_INFINITY, rhs / k, DOMAIN, id)]
        } else {
            vec![(rhs / k, f64::INFINITY, id, DOMAIN)]
        };
        s = meet(&s, &part);
        if s.is_empty() {
            return s;
        }
    }
    meet(&s, &torus_on_line(a, e, lo, hi))
}

/// The face set on the torus circle of constant `v`, in `u` over `[0, 2 pi)`.
fn torus_circle(hs: &[Half], v: f64) -> Set {
    let rho = R + RM * fmath::cos(v);
    let zc = RM * fmath::sin(v);
    let mut s: Set = vec![(0.0, TAU, WRAP, WRAP)];
    for (j, h) in hs.iter().enumerate() {
        let (a, b) = (rho * h.n[0], rho * h.n[1]);
        let c = h.d - dot(h.n, C) - zc * h.n[2];
        let m = fmath::hypot(a, b);
        let id = 2 * j as u32;
        let part: Set = if m < 1e-14 {
            if c >= 0.0 {
                continue;
            }
            Vec::new()
        } else {
            let r = c / m;
            if r >= 1.0 {
                continue;
            }
            if r <= -1.0 {
                Vec::new()
            } else {
                let al = fmath::acos(r);
                let phi = fmath::atan2(b, a);
                let s0 = (phi + al).rem_euclid(TAU);
                let len = TAU - 2.0 * al;
                if s0 + len <= TAU {
                    vec![(s0, s0 + len, id, id + 1)]
                } else {
                    vec![(0.0, s0 + len - TAU, WRAP, id + 1), (s0, TAU, id, WRAP)]
                }
            }
        };
        s = meet(&s, &part);
        if s.is_empty() {
            return s;
        }
    }
    s
}

/// `integral f` over `[a, b]` by tanh-sinh, to about rounding.
fn tanh_sinh(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let half = 0.5 * (b - a);
    let node = |t: f64| -> f64 {
        let u = 0.5 * PI * fmath::sinh(t);
        let w = 0.5 * PI * fmath::cosh(t) / (fmath::cosh(u) * fmath::cosh(u));
        // Distance from the nearer end, in units of `half`, without cancellation.
        let dx = 1.0 / (fmath::exp(u.abs()) * fmath::cosh(u));
        let x = if u >= 0.0 {
            b - half * dx
        } else {
            a + half * dx
        };
        if x <= a || x >= b || w == 0.0 {
            0.0
        } else {
            w * f(x)
        }
    };
    let tmax = 3.5;
    let mut h = 1.0;
    let mut sum = node(0.0);
    let mut k = 1.0_f64;
    while k * h <= tmax {
        sum += node(k * h) + node(-k * h);
        k += 1.0;
    }
    let mut last = sum * h * half;
    for _ in 0..10 {
        h *= 0.5;
        let mut k = 1.0_f64;
        while k * h <= tmax {
            sum += node(k * h) + node(-k * h);
            k += 2.0;
        }
        let now = sum * h * half;
        if (now - last).abs() <= 1e-15 * now.abs() + 1e-300 {
            return now;
        }
        last = now;
    }
    last
}

/// `integral w(s) |set(s)| ds` over `[lo, hi]`, split where the set's signature changes,
/// the changes found by a scan of `n` steps and bisected to rounding.
fn integrate(set: &dyn Fn(f64) -> Set, w: &dyn Fn(f64) -> f64, lo: f64, hi: f64, n: usize) -> f64 {
    let sig = |s: f64| signature(&set(s));
    let mut cuts = vec![lo];
    let mut prev = (lo, sig(lo));
    for k in 1..=n {
        let s = lo + (hi - lo) * k as f64 / n as f64;
        let here = sig(s);
        let (mut a, mut sa) = prev.clone();
        while sa != here {
            // A change in (a, s]: bisect to the first one.
            let (mut l, mut r) = (a, s);
            loop {
                let m = 0.5 * (l + r);
                if m <= l || m >= r {
                    break;
                }
                if sig(m) == sa {
                    l = m;
                } else {
                    r = m;
                }
            }
            cuts.push(r);
            a = r;
            sa = sig(r);
        }
        prev = (s, here);
    }
    cuts.push(hi);
    let f = |s: f64| w(s) * measure(&set(s));
    cuts.windows(2)
        .filter(|c| c[1] > c[0])
        .map(|c| tanh_sinh(&f, c[0], c[1]))
        .sum()
}

/// A unit frame of the plane of `h`: a point on it and two orthonormal directions.
fn plane_frame(h: &Half) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let n = h.n;
    let base = add(C, n, h.d - dot(n, C));
    let pick = if n[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let e1 = add(pick, n, -dot(pick, n));
    let l = dot(e1, e1).sqrt();
    let e1 = e1.map(|x| x / l);
    let e2 = [
        n[1] * e1[2] - n[2] * e1[1],
        n[2] * e1[0] - n[0] * e1[2],
        n[0] * e1[1] - n[1] * e1[0],
    ];
    (base, e1, e2)
}

/// The truth: the area on each half's plane, then on the torus, with a scan of `n` steps.
fn truth(n: usize) -> Vec<f64> {
    let hs = halves();
    let span = 12.0;
    let mut out = Vec::new();
    for (i, h) in hs.iter().enumerate() {
        let (base, e1, e2) = plane_frame(h);
        let set = |s: f64| plane_line(&hs, i, add(base, e1, s), e2, -span, span);
        out.push(integrate(&set, &|_| 1.0, -span, span, n));
    }
    let set = |v: f64| torus_circle(&hs, v);
    out.push(integrate(
        &set,
        &|v| RM * (R + RM * fmath::cos(v)),
        -PI,
        PI,
        n,
    ));
    out
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn operands(doc: Document) -> [Brep; 3] {
    let at = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(z[0], z[1], z[2]),
            Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap()
    };
    let made = scx_testkit::bodies::made::block(
        &at(BOX_O, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        BOX_S.map(mm),
        &doc,
    )
    .unwrap()
    .body;
    let t = frame_turned(TURN_O, TURN_AXIS, TURN_ANGLE);
    let turned = scx_testkit::bodies::made::block(&at(t.origin, t.z, t.x), [mm(TURN_S); 3], &doc)
        .unwrap()
        .body;
    let torus = scx_testkit::bodies::made::torus(
        &at(C, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(R),
        mm(RM),
        &doc,
    )
    .unwrap()
    .body;
    [made, turned, torus]
}

fn meet_bodies(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Intersect, &mut cx).unwrap().body
}

/// The length of an edge's curve over its interval: a polyline of 2000 chords, which on
/// these edges is within 1e-6 of it relative, far below what the bound below needs.
fn edge_length(curve: &scx_curve::Curve, interval: scx_num::extent1d::Extent1d) -> f64 {
    let at = |i: usize| curve.point(interval.min() + interval.length() * i as f64 / 2000.0);
    (1..=2000).map(|i| (at(i) - at(i - 1)).length()).sum()
}

/// The body's face areas grouped as [`truth`] groups them, each with the bound its area may
/// stand off truth by.
///
/// The bound is derived, not chosen. A face's boundary is its edges, and each edge stands
/// within its stated accuracy of the true intersection (the certificate the trace gives it,
/// at most the bar the resolution sets). Moving a boundary curve by at most `a` everywhere
/// changes the area it bounds by at most `a` times its length, so the face's area is within
/// the sum over its edges of length times accuracy of the true face's, plus the area
/// integration's own stated error. An exact edge (a line or an arc) contributes nothing.
fn groups(body: &Brep, hs: &[Half]) -> Vec<(f64, f64)> {
    let mut out = vec![(0.0, 0.0); hs.len() + 1];
    let acc = RelAccuracy::new(1e-10).unwrap();
    for f in body.faces() {
        let a = face_area(
            f,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let k = match f.surface() {
            Surface::Torus(_) => hs.len(),
            Surface::Plane(p) => {
                let uv = Point2::new(0.0, 0.0);
                let nv = p.normal(uv).as_vec();
                let n = [nv.x, nv.y, nv.z];
                let q = p.point(uv);
                let q = [q.x, q.y, q.z];
                hs.iter()
                    .position(|h| {
                        dot(h.n, n).abs() > 1.0 - 1e-12 && (dot(h.n, q) - h.d).abs() < 1e-9
                    })
                    .unwrap_or_else(|| panic!("a plane face on no half's plane: {n:?} {q:?}"))
            }
            s => panic!("a face on {s:?}"),
        };
        let edges: f64 = f
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(|u| {
                let e = u.edge();
                let acc = e.accuracy().map_or(0.0, |r| r.acc.reveal_length().mm());
                match e.shape() {
                    scx_brep::EdgeShape::Curve { curve, interval } if acc > 0.0 => {
                        edge_length(curve, *interval) * acc
                    }
                    _ => 0.0,
                }
            })
            .sum();
        out[k].0 += a.value;
        out[k].1 += edges + a.error;
    }
    out
}

#[test]
fn tilt_area_faces_match_closed_form() {
    let hs = halves();
    let t = truth(6000);
    let t2 = truth(9001);
    for (k, (a, b)) in t.iter().zip(&t2).enumerate() {
        assert!(
            (a - b).abs() <= 1e-12 * a.abs().max(1.0),
            "truth group {k}: {a} vs {b} between the scans"
        );
    }
    let doc = Document::default();
    let [bx, turned, torus] = operands(doc);
    let left = meet_bodies(&meet_bodies(&bx, &turned), &torus);
    let right = meet_bodies(&bx, &meet_bodies(&turned, &torus));
    let mut bad = Vec::new();
    for (name, body) in [("(A∩B)∩C", &left), ("A∩(B∩C)", &right)] {
        let g = groups(body, &hs);
        for (k, (&(got, bound), &want)) in g.iter().zip(&t).enumerate() {
            let rel = if want == 0.0 {
                got.abs()
            } else {
                (got - want) / want
            };
            println!(
                "{name} group {k:2}: truth {want:.13} got {got:.13} rel {rel:+.3e} bound {bound:.3e}"
            );
            if (got - want).abs() > REL * want.abs() + bound {
                bad.push(format!(
                    "{name} group {k}: {got} vs truth {want} ({rel:+.3e}, bound {bound:.3e})"
                ));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
