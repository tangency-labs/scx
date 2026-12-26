// Written for solidcorex. Apache-2.0.
//! The closed bound of a path sweep's fit by its control rows (row PF4175, option B of the
//! 12-14 ruling): a profile `G(v)` that is a polynomial on each piece (a NURBS curve with no
//! weights, or a line) carried by a path motion is `F(u, v) = A(u) G(v) + b(u)` ([`PathMotion`]'s
//! definition is affine in the profile point: the twist, the scale, the frame and the place are
//! linear maps of `G - P0` and the rest is added), so on a box `[a, b] x [c, d]` inside one
//! piece of the profile and one leg of the path, with `G`'s Bernstein points `g_k` over
//! `[c, d]` and the fit's piece `S(u, v) = sum_k B_k(v) s_k(u)` in the same basis,
//!
//! `F - S = sum_k B_k(v) (A(u) g_k + b(u) - s_k(u))`,
//!
//! exactly: the `B_k` are at least 0 and sum to 1, so `|F - S|` is at most the largest
//! `|c_k(u) - s_k(u)|`, `c_k` the path of the point `g_k` (its rail), a bound in `u` alone per
//! control row. Where the fit's degree across is not the profile's, the lower is raised.
//!
//! Each row's distance is a Taylor form in `u` about the box's middle `m`, to the order its
//! series holds ([`Ser`], `K` coefficients): `c(u) = sum_(i < 5) c_i (u - m)^i + c_5(xi)
//! (u - m)^5`, the first five enclosed at `m` and the last over the box (Lagrange's remainder,
//! `xi` in the box; the motion is analytic on one leg). Less `s_k`, a polynomial of degree at
//! most 5 (the fit's along, [`NET_ALONG`](super::NET_ALONG) or
//! [`WINDOW_ALONG`](super::WINDOW_ALONG)), that is a polynomial of degree 5 whose coefficients
//! are enclosed for every `u` of the box, written in the Bernstein basis over `[a, b]`, its
//! value in the hull of its coefficients. The series are taken of the motion's frames (`b` and
//! the columns of `A`), once for a stretch of `u` ([`Framed`]), and each row's is their
//! combination by `g_k`'s coordinates. So the bound is the largest upper norm of the
//! coefficients of a tensor Bernstein form, degree 5 along and the profile's across: no branch
//! and bound, one series at the middle and one over the box per row.
//!
//! Everything is in [`Ivl`]: the profile's and the fit's Bernstein points carry their own
//! enclosures ([`NurbsCurve::bezier_points`], [`bezier::patch_on`]), the change of basis and
//! the raising of degrees are outward.
//!
//! **A conic profile** (a circle's or an ellipse's arc, row PF8132) is not a polynomial, but on
//! one of its quarter arcs it is one and a remainder: `G(v) = P(v) + r(v) (v - m)^5`, `P` its
//! Taylor polynomial about the box's middle `m` with the middle of the fifth coefficient's
//! enclosure over the box on top, and `r(v)` in that enclosure less its middle. The rows bound
//! `A(u) P(v) + b(u) - S(u, v)` as above, and `A(u) r(v) (v - m)^5`, enclosed over the whole
//! box, is added to every coefficient (the `B` sum to 1): it falls as the fifth power of the
//! box's width where the cubic fit's error falls as the fourth.
//!
//! A weighted NURBS profile, a screw's meridian or a screw's motion is not bounded so
//! ([`applies`], decided before any fit): it keeps the interval certificate.
//!
//! [`NurbsCurve::bezier_points`]: scx_nurbs::NurbsCurve::bezier_points

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::bezier;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::super::{Closed, Motion, Profile, Shape};
use super::{PathMotion, Source};
use crate::approximate::{ApproximateError, PieceBound, PieceProof};
use crate::blend::Ser;

/// The degree along `u` of a row's form: one less than the coefficients a [`Ser`] holds.
const ALONG: usize = 5;

/// The most degree across a profile may have here: [`scx_nurbs::MAX_DEGREE`].
const ACROSS: usize = scx_nurbs::MAX_DEGREE;

/// A point enclosed.
type V3 = [Ivl; 3];

/// `f` of two triples' coordinates, pair by pair.
fn by_coordinate<A: Copy, B: Copy, R>(a: &[A; 3], b: &[B; 3], f: impl Fn(A, B) -> R) -> [R; 3] {
    let ([a0, a1, a2], [b0, b1, b2]) = (*a, *b);
    [f(a0, b0), f(a1, b1), f(a2, b2)]
}

/// Whether `profile` carried by `motion`, fitted to degree `along` along it, is bounded by its
/// control rows (module docs): a path's motion, a polynomial profile or a conic, and a fit no
/// more than [`ALONG`] along.
pub(super) fn applies(profile: &Profile, motion: &Motion, along: usize) -> bool {
    matches!(motion, Motion::Path(_))
        && along <= ALONG
        && match &profile.shape {
            Shape::Closed(Closed::Line { .. } | Closed::Conic { .. }) => true,
            Shape::Nurbs(n) => !n.is_rational() && n.degree() <= ACROSS,
            Shape::Meridian(_) => false,
        }
}

/// The tensor Bernstein form of `F - S` over one box (module docs): degree [`ALONG`] along
/// `u`, `q` across, coefficient `(j, k)` at `j (q + 1) + k`; empty where the box could not be
/// bounded.
#[derive(Debug, Clone)]
pub(crate) struct Rows {
    e: Vec<V3>,
    q: usize,
    /// The share of the bound that is rounding (every computed number's), not the
    /// remainder's spread over the box.
    rounding: f64,
    /// The size of a conic's remainder in the bound (module docs): it bends across, and only
    /// a knot across takes it off (31 of its 32 parts).
    left: f64,
}

impl Rows {
    /// No bound: infinite, and all of it rounding, so the search's cascade leaves the cell to
    /// the interval certificate rather than halve it (`by_pieces`'s `forms_settle`).
    const fn none() -> Self {
        Self {
            e: Vec::new(),
            q: 0,
            rounding: f64::INFINITY,
            left: 0.0,
        }
    }

    /// The coefficient `(j, k)`; none past the row's end (`k` over `q`), which in the flat list
    /// is the next row's start.
    fn at(&self, j: usize, k: usize) -> Option<&V3> {
        (k <= self.q).then(|| self.e.get(j * (self.q + 1) + k))?
    }

    /// The largest upper norm of the coefficients: the bound.
    fn bound(&self) -> f64 {
        if self.e.is_empty() {
            return f64::INFINITY;
        }
        self.e.iter().fold(0.0_f64, |b, c| {
            let n = norm_hi(c);
            if n.is_nan() { f64::NAN } else { b.max(n) }
        })
    }

    /// How the error bends each way: `n (n - 1) / 8` times the largest second difference of
    /// the coefficients along that way (the interval measure's `h^2 / 8 sup |g_uu|`, read off
    /// the form). They steer the knots only.
    fn bends(&self) -> (f64, f64) {
        let q = self.q;
        let mut bu = 0.0_f64;
        let mut bv = 0.0_f64;
        let second = |a: &V3, b: &V3, c: &V3| {
            let ab = by_coordinate(a, b, |x, y| x.mid() - 2.0 * y.mid());
            let s = by_coordinate(&ab, c, |x, y| x + y.mid());
            (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt()
        };
        for j in 0..=ALONG {
            for k in 0..=q {
                if let (Some(a), Some(b), Some(c)) =
                    (self.at(j, k), self.at(j + 1, k), self.at(j + 2, k))
                {
                    bu = bu.max(second(a, b, c));
                }
                if let (Some(a), Some(b), Some(c)) =
                    (self.at(j, k), self.at(j, k + 1), self.at(j, k + 2))
                {
                    bv = bv.max(second(a, b, c));
                }
            }
        }
        #[allow(clippy::cast_precision_loss)] // degrees of at most MAX_DEGREE
        let (n, q) = (ALONG as f64, q as f64);
        (
            n * (n - 1.0) / 8.0 * bu,
            q * (q - 1.0) / 8.0 * bv + self.left,
        )
    }

    /// The four quarters, `(u, v)` halves `(low, low)`, `(low, high)`, `(high, low)`,
    /// `(high, high)`: de Casteljau's halving each way, outward.
    fn quarters(&self) -> [Self; 4] {
        if self.e.is_empty() {
            return [Self::none(), Self::none(), Self::none(), Self::none()];
        }
        let q = self.q;
        // Along u: each column k halved.
        let mut lo_u = self.e.clone();
        let mut hi_u = self.e.clone();
        for k in 0..=q {
            let col: Vec<V3> = (0..=ALONG).filter_map(|j| self.at(j, k).copied()).collect();
            let (l, h) = halve(&col);
            for j in 0..=ALONG {
                if let (Some(s), Some(&x)) = (lo_u.get_mut(j * (q + 1) + k), l.get(j)) {
                    *s = x;
                }
                if let (Some(s), Some(&x)) = (hi_u.get_mut(j * (q + 1) + k), h.get(j)) {
                    *s = x;
                }
            }
        }
        // Along v: each row j halved.
        let across = |e: &[V3]| -> (Vec<V3>, Vec<V3>) {
            let (mut l, mut h) = (e.to_vec(), e.to_vec());
            for j in 0..=ALONG {
                let row = e.get(j * (q + 1)..(j + 1) * (q + 1)).unwrap_or(&[]);
                let (a, b) = halve(row);
                if let Some(s) = l.get_mut(j * (q + 1)..(j + 1) * (q + 1)) {
                    s.copy_from_slice(&a);
                }
                if let Some(s) = h.get_mut(j * (q + 1)..(j + 1) * (q + 1)) {
                    s.copy_from_slice(&b);
                }
            }
            (l, h)
        };
        let ((a, b), (c, d)) = (across(&lo_u), across(&hi_u));
        let (rounding, left) = (self.rounding, self.left);
        [a, b, c, d].map(|e| Self {
            e,
            q,
            rounding,
            left,
        })
    }
}

/// The upper end of `|c|`.
fn norm_hi(c: &V3) -> f64 {
    let s = c.iter().fold(Ivl::from(0.0), |s, x| {
        let m = Ivl::from(x.mag());
        s + m * m
    });
    round_up(s.sqrt().hi)
}

/// The largest norm of the radii of `c`'s coordinates.
fn norm_rad(c: &V3) -> f64 {
    let s = c.iter().fold(Ivl::from(0.0), |s, x| {
        let r = Ivl::from(0.5 * (x.hi - x.lo));
        s + r * r
    });
    round_up(s.sqrt().hi)
}

/// De Casteljau's halving of a Bernstein polynomial (any length), outward: the halves'
/// coefficients enclose the exact halves' of every polynomial the coefficients enclose.
fn halve(c: &[V3]) -> (Vec<V3>, Vec<V3>) {
    let half = Ivl::from(0.5);
    let mut d = c.to_vec();
    let n = d.len();
    let mut lo = Vec::with_capacity(n);
    let mut hi = Vec::with_capacity(n);
    for r in 0..n {
        if let Some(&f) = d.first() {
            lo.push(f);
        }
        if let Some(&l) = d.get(n - 1 - r) {
            hi.push(l);
        }
        for i in 0..n.saturating_sub(r + 1) {
            if let (Some(&a), Some(&b)) = (d.get(i), d.get(i + 1))
                && let Some(s) = d.get_mut(i)
            {
                *s = by_coordinate(&a, &b, |x, y| (x + y) * half);
            }
        }
    }
    hi.reverse();
    (lo, hi)
}

/// `C(n, k)`, exact for the degrees here.
#[allow(clippy::cast_precision_loss)] // small
fn binomial(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    let mut b = 1.0;
    for i in 0..k {
        b = b * (n - i) as f64 / (i + 1) as f64;
    }
    b
}

/// The Bernstein points of degree `to` of the polynomial with points `c` (degree
/// `c.len() - 1 <= to`), outward.
fn raised(c: &[V3], to: usize) -> Vec<V3> {
    let Some(p) = c.len().checked_sub(1) else {
        return Vec::new();
    };
    if p >= to {
        return c.to_vec();
    }
    (0..=to)
        .map(|j| {
            let mut s = [Ivl::from(0.0); 3];
            for (i, ci) in c.iter().enumerate() {
                if i > j || j - i > to - p {
                    continue;
                }
                let w = Ivl::from(binomial(p, i) * binomial(to - p, j - i))
                    / Ivl::from(binomial(to, j));
                s = by_coordinate(&s, ci, |sx, cx| sx + w * cx);
            }
            s
        })
        .collect()
}

/// The Bernstein coefficients over `x` in `[0, 1]` of `sum_i a_i (u - m)^i` with
/// `u = a + h x`, `r = (m - a) / h`: `(u - m)^i = h^i (x - r)^i`, each power's Bernstein
/// coefficients of degree [`ALONG`] (`M_ji = sum_(m <= j) C(j, m) / C(n, m) C(i, m) (-r)^(i -
/// m)`) taken first, as narrow enclosures, and only then met with the coefficients: so a wide
/// one (the remainder's, over the box) is spread by `|M_ji|` (at most `max(r, 1 - r)^i`), not
/// by the expansion's every term.
fn bernstein(a: &[V3; ALONG + 1], h: Ivl, r: Ivl) -> [V3; ALONG + 1] {
    let nr = Ivl::from(0.0) - r;
    let power = |i: usize, m: usize| (0..i - m).fold(Ivl::from(1.0), |p, _| p * nr);
    let mut hp = Ivl::from(1.0);
    let alpha: [V3; ALONG + 1] = a.map(|ai| {
        let out = ai.map(|c| c * hp);
        hp = hp * h;
        out
    });
    core::array::from_fn(|j| {
        let mut s = [Ivl::from(0.0); 3];
        for (i, al) in alpha.iter().enumerate() {
            let mut w = Ivl::from(0.0);
            for m in 0..=j.min(i) {
                let c = Ivl::from(binomial(j, m) * binomial(i, m)) / Ivl::from(binomial(ALONG, m));
                w = w + c * power(i, m);
            }
            s = by_coordinate(&s, al, |sx, ax| sx + w * ax);
        }
        s
    })
}

/// The profile over a box as a polynomial's Bernstein points and, for a conic, what the
/// polynomial leaves (module docs).
struct Pieced {
    points: Vec<V3>,
    left: Option<Left>,
}

/// `r(v) (v - m)^5`: `r` in `by`, `(v - m)^5` in `power`, for every `v` of the box.
struct Left {
    by: V3,
    power: Ivl,
}

/// The middle of `[a, b]`, `None` where it is not strictly inside: between two neighbouring
/// floats it rounds to an end, and an end may be a break (a path's joint, a conic's quarter
/// arc), where the series there would be the next piece's. The boxes answer for such a cell.
fn inner_middle(a: f64, b: f64) -> Option<f64> {
    let mid = a + 0.5 * (b - a);
    (a < mid && mid < b).then_some(mid)
}

/// The conic arc `shape` over `[c, d]`, inside one quarter arc: its Taylor polynomial about
/// the middle in Bernstein form, and the remainder (module docs); `None` where the series is
/// not finite or there is no [`inner_middle`].
fn conic_points(shape: Closed, c: f64, d: f64) -> Option<Pieced> {
    let mid = inner_middle(c, d)?;
    let (z, one) = (Ivl::from(0.0), Ivl::from(1.0));
    let at = |t: Ivl| shape.point(Ser::of([t, one, z, z, z, z]), mid);
    let (point, over) = (at(Ivl::from(mid)), at(Ivl::new(c, d)));
    let coord = |p: &Point3<Ser>, i: usize| [p.x.at(i), p.y.at(i), p.z.at(i)];
    let last = coord(&over, ALONG);
    let taylor: [V3; ALONG + 1] = core::array::from_fn(|i| {
        if i < ALONG {
            coord(&point, i)
        } else {
            last.map(|x| Ivl::from(x.mid()))
        }
    });
    if !taylor
        .iter()
        .chain([&last])
        .flatten()
        .all(|x| x.is_finite())
    {
        return None;
    }
    let h = Ivl::from(d) - Ivl::from(c);
    let from = Ivl::new(c, d) - Ivl::from(mid);
    let power = (1..ALONG).fold(from, |p, _| p * from);
    Some(Pieced {
        points: bernstein(&taylor, h, (Ivl::from(mid) - Ivl::from(c)) / h).to_vec(),
        left: Some(Left {
            by: last.map(|x| x - Ivl::from(x.mid())),
            power,
        }),
    })
}

/// The profile over `[c, d]`, inside one of its pieces.
fn profile_points(profile: &Profile, c: f64, d: f64) -> Option<Pieced> {
    let polynomial = |points| Pieced { points, left: None };
    match &profile.shape {
        Shape::Closed(Closed::Line { o, d: dir }) => {
            let at = |t: f64| -> V3 {
                let t = Ivl::from(t);
                [
                    Ivl::from(o.x) + Ivl::from(dir.x) * t,
                    Ivl::from(o.y) + Ivl::from(dir.y) * t,
                    Ivl::from(o.z) + Ivl::from(dir.z) * t,
                ]
            };
            Some(polynomial(vec![at(c), at(d)]))
        }
        Shape::Closed(shape @ Closed::Conic { .. }) => conic_points(*shape, c, d),
        Shape::Nurbs(n) => n.bezier_points(c, d).map(polynomial),
        Shape::Meridian(_) => None,
    }
}

/// A motion run forward: a reversed one is read as its reverse at `-u`, the negation exact
/// in the series (the motion's own `0 - u` rounds its interval outward, which past a joint
/// reads the next piece's derivatives into the remainder); the side a point at a joint is
/// read from turns with it.
struct Forward<'a> {
    motion: Cow<'a, PathMotion>,
    flipped: bool,
    side: Approach,
}

impl<'a> Forward<'a> {
    fn new(m: &'a PathMotion) -> Self {
        if m.flipped() {
            Self {
                motion: Cow::Owned(m.reversed()),
                flipped: true,
                side: Approach::Below,
            }
        } else {
            Self {
                motion: Cow::Borrowed(m),
                flipped: false,
                side: Approach::Above,
            }
        }
    }
}

/// A vector's or a point's Bernstein coefficients along `u` over a stretch ([`bernstein`]).
type Along = [V3; ALONG + 1];

/// The motion over a stretch of `u`, as every row there reads it: it is affine in the profile
/// point, `F = p(u) + A(u) (g - start)`, so the series of `p` and of `A`'s three columns, taken
/// once, give each point's path as a combination of them.
#[derive(Debug)]
pub(super) struct Framed {
    /// The start point and `A`'s columns: their Taylor forms in Bernstein form.
    whole: [Along; 4],
    /// The same with each remainder's enclosure taken at its middle (the rounding alone).
    narrow: [Along; 4],
    /// `A`'s columns enclosed over the whole stretch.
    over: [V3; 3],
}

/// The most stretches [`Kept`] holds: a bound on memory (about 10 MB), not a tolerance.
const KEPT_CAP: usize = 1 << 12;

/// The frames built so far, by the bits of the stretch's ends: the cells beside each other
/// across, and the rounds of a search, ask for the same stretches of `u`. A kept value is the
/// one asked, bit for bit, so what is decided with it is unchanged. Emptied past [`KEPT_CAP`].
/// The map sits behind an uncontended lock so the source stays `Sync`; a held lock builds
/// afresh and keeps nothing (as the memo of `nurbs_hits`).
#[derive(Debug, Default)]
pub(super) struct Kept(Mutex<BTreeMap<[u64; 2], Option<Arc<Framed>>>>);

impl Kept {
    fn over(&self, m: &PathMotion, (a, b): (f64, f64)) -> Option<Arc<Framed>> {
        let key = [a.to_bits(), b.to_bits()];
        if let Some(f) = self.0.try_lock().ok().and_then(|k| k.get(&key).cloned()) {
            return f;
        }
        let f = framed(m, (a, b)).map(Arc::new);
        if let Ok(mut kept) = self.0.try_lock() {
            if kept.len() >= KEPT_CAP {
                kept.clear();
            }
            kept.insert(key, f.clone());
        }
        f
    }
}

/// [`Framed`] over `[a, b]`: the Taylor coefficients about the middle to the fourth, and the
/// fifth over the stretch; `None` where a series is not finite, the stretch spans a joint or
/// it has no [`inner_middle`].
fn framed(m: &PathMotion, (a, b): (f64, f64)) -> Option<Framed> {
    let forward = Forward::new(m);
    let z = Ivl::from(0.0);
    let var = |u: Ivl| {
        let (x, dx) = if forward.flipped {
            (-u, Ivl::from(-1.0))
        } else {
            (u, Ivl::from(1.0))
        };
        Ser::of([x, dx, z, z, z, z])
    };
    let at = |u: Ivl| {
        let (p, [x, y, w]) = forward.motion.frame_at(var(u), forward.side)?;
        Some([[p.x, p.y, p.z], x.to_array(), y.to_array(), w.to_array()])
    };
    let mid = inner_middle(a, b)?;
    let (point, over) = (at(Ivl::from(mid))?, at(Ivl::new(a, b))?);
    let taylor = |narrow: bool| -> [Along; 4] {
        core::array::from_fn(|c| {
            core::array::from_fn(|i| {
                let from = if i < ALONG { &point } else { &over };
                let x = from.get(c).map_or([Ivl::whole(); 3], |s| {
                    let [x, y, w] = s;
                    [x.at(i), y.at(i), w.at(i)]
                });
                if narrow && i == ALONG {
                    x.map(|x| Ivl::from(x.mid()))
                } else {
                    x
                }
            })
        })
    };
    let whole = taylor(false);
    if !whole.iter().flatten().flatten().all(|x| x.is_finite()) {
        return None;
    }
    let h = Ivl::from(b) - Ivl::from(a);
    let r = (Ivl::from(mid) - Ivl::from(a)) / h;
    let form = |t: [Along; 4]| t.map(|c| bernstein(&c, h, r));
    let [_, x, y, w] = &over;
    Some(Framed {
        whole: form(whole),
        narrow: form(taylor(true)),
        over: [x, y, w].map(|s| {
            let [x, y, w] = s;
            [x.at(0), y.at(0), w.at(0)]
        }),
    })
}

/// `p + A w`, or `A w` with no `p`: the columns `cols` by the coordinates of `w`.
fn combined(p: Option<&V3>, cols: [&V3; 3], w: &V3) -> V3 {
    let ([a, b, c], [x, y, z]) = (cols, *w);
    let carried = |i: usize| {
        let of = |v: &V3| v.get(i).copied().unwrap_or_else(Ivl::whole);
        let s = of(a) * x + of(b) * y + of(c) * z;
        p.map_or(s, |p| of(p) + s)
    };
    core::array::from_fn(carried)
}

/// The path of the profile point `g` over a stretch, `f` its frames from `start`.
fn rail(f: &[Along; 4], start: Point3, g: &V3) -> Along {
    let [p, x, y, z] = f;
    let w = by_coordinate(g, &start.to_array(), |g, s| g - Ivl::from(s));
    core::array::from_fn(|j| {
        let of = |c: &Along| c.get(j).copied().unwrap_or([Ivl::whole(); 3]);
        combined(Some(&of(p)), [&of(x), &of(y), &of(z)], &w)
    })
}

/// [`Rows`] of the fit `fit` against the sweep over the box `uv` (module docs).
fn rows(
    profile: &Profile,
    m: &PathMotion,
    kept: &Kept,
    fit: &NurbsSurface<3>,
    uv: Extent2d,
) -> Result<Rows, ApproximateError> {
    if fit.weights().is_some() {
        return Err(ApproximateError::Defect {
            why: "the row bound reads a polynomial fit",
        });
    }
    let (lo, hi) = (uv.min(), uv.max());
    let span = |axis, at: f64| {
        fit.knot_vector(axis)
            .span(at, Approach::Above)
            .map_err(ApproximateError::Knots)
    };
    let (su, sv) = (span(ParamAxis::U, lo.x)?, span(ParamAxis::V, lo.y)?);
    let Some(patch) = bezier::patch_on(
        fit,
        su,
        sv,
        Point2::new(lo.x, lo.y),
        Point2::new(hi.x, hi.y),
    ) else {
        return Ok(Rows::none());
    };
    let Some(Pieced { points: g, left }) = profile_points(profile, lo.y, hi.y) else {
        return Ok(Rows::none());
    };
    let (p, qs) = patch.degrees;
    let qg = g.len().saturating_sub(1);
    if p > ALONG {
        return Ok(Rows::none());
    }
    let q = qs.max(qg);
    let g = raised(&g, q);
    // The fit's points enclosed, raised to ALONG x q.
    let enclosed = |(h, e): &bezier::Hb| -> V3 {
        // the weight (one, the patch not rational) left out
        let ([h0, h1, h2, _], [e0, e1, e2, _]) = (*h, *e);
        let near = |hk: f64, ek: f64| Ivl::from(hk) + Ivl::new(-ek, ek);
        [near(h0, e0), near(h1, e1), near(h2, e2)]
    };
    let grid: Vec<V3> = patch.net.iter().map(enclosed).collect();
    // rows along v raised to q, then columns along u raised to ALONG
    let across: Vec<Vec<V3>> = (0..=p)
        .map(|i| raised(grid.get(i * (qs + 1)..(i + 1) * (qs + 1)).unwrap_or(&[]), q))
        .collect();
    let s: Vec<Vec<V3>> = (0..=q)
        .map(|k| {
            let col: Vec<V3> = across.iter().filter_map(|r| r.get(k).copied()).collect();
            raised(&col, ALONG)
        })
        .collect();
    let Some(frames) = kept.over(m, (lo.x, hi.x)) else {
        return Ok(Rows::none());
    };
    let mut e = vec![[Ivl::from(0.0); 3]; (ALONG + 1) * (q + 1)];
    let mut rounding = 0.0_f64;
    let left = left.map(|l| {
        let [x, y, z] = &frames.over;
        combined(None, [x, y, z], &l.by).map(|w| w * l.power)
    });
    for (k, gk) in g.iter().enumerate() {
        let beta = rail(&frames.whole, m.start, gk);
        // The rounding: the same with the remainder's enclosure taken at its middle.
        let beta_point = rail(&frames.narrow, m.start, gk);
        let sk = s.get(k).ok_or(ApproximateError::Defect {
            why: "the fit's rows are raised to the profile's degree",
        })?;
        for j in 0..=ALONG {
            let (Some(b), Some(bp), Some(sj)) = (beta.get(j), beta_point.get(j), sk.get(j)) else {
                continue;
            };
            let diff = by_coordinate(b, sj, |x, y| x - y);
            let diff_point = by_coordinate(bp, sj, |x, y| x - y);
            rounding = rounding.max(norm_rad(&diff_point));
            if let Some(slot) = e.get_mut(j * (q + 1) + k) {
                *slot = match &left {
                    None => diff,
                    Some(w) => by_coordinate(&diff, w, |x, y| x + y),
                };
            }
        }
    }
    Ok(Rows {
        e,
        q,
        rounding,
        left: left.as_ref().map_or(0.0, norm_hi),
    })
}

impl PieceBound for Source<'_> {
    type Forms = Rows;

    /// A piece's rows cost a few combinations of frames kept per stretch of `u`; the first
    /// boxes, interval jets of the whole definition.
    const FORMS_FIRST: bool = true;

    /// The rows' form over `uv` ([`rows`]); none for a source [`applies`] refuses (the search
    /// asks only for one it accepts).
    fn forms(&self, fit: &NurbsSurface<3>, uv: Extent2d) -> Result<Rows, ApproximateError> {
        match self.motion {
            Motion::Path(m) => rows(self.profile, m, &self.framed, fit, uv),
            Motion::Screw(_) => Ok(Rows::none()),
        }
    }

    fn proof(&self, forms: &Rows) -> PieceProof {
        let (bend_u, bend_v) = forms.bends();
        PieceProof {
            bound: forms.bound(),
            bend_u,
            bend_v,
            rounding: forms.rounding,
        }
    }

    fn quarters(&self, forms: &Rows) -> [Rows; 4] {
        forms.quarters()
    }
}

#[cfg(test)]
mod tests;
