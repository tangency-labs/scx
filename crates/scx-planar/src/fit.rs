// Written for solidcorex. Apache-2.0.
//! Fitting a free-form planar piece with lines and circular arcs, with a proved bound on
//! how far the arcs stand from the curve (research 79, the fitter DX4 left open).
//!
//! [`fit_piece`] takes a conic, a cubic or a Bézier of degree up to 9 (positive weights) and
//! gives [`Seg2`] lines and arcs, tangent-continuous (G1) where the curve is, every point of
//! the curve within `aim` of them and every point of them within `aim` of the curve; the bound
//! it proved comes back in [`Fitted::bound`]. [`fit_path`] fits each free-form piece of a path
//! and passes lines and arcs through.
//!
//! # The method
//!
//! 1. The curve is split where its curvature changes sign (a cubic or a higher Bézier: a
//!    sign change of `cross(B', B'')`, found on a grid and bisected). A conic has none. The
//!    split is for conditioning only: the bound below does not depend on it.
//! 2. A parameter range `[ta, tb]` is tried as, in turn, one line, one arc (through the two
//!    ends, tangent to the curve at the first, its end tangent within 1e-9 rad of the
//!    curve's), and a **G1 biarc**. The biarc takes the equal-tangent-length construction:
//!    with unit end tangents `T0`, `T1` and `V = P1 - P0`, the points `A = P0 + d T0` and
//!    `B = P1 - d T1` with `|A - B| = 2 d` make the junction `J = (A + B) / 2`, the two arcs
//!    tangent to `T0` at `P0`, to `AB` at `J` and to `T1` at `P1` (an S-shape included). `d`
//!    is the positive root of `2 (1 - c) d^2 + 2 (V.T) d - V.V = 0`, `c = T0.T1`, `T = T0 + T1`.
//! 3. A candidate is *certified* or the range is halved. Each arc must sweep at most a
//!    quarter turn, and the two a half turn together, so the chain is simple.
//!
//! # The bound
//!
//! For the stored arcs (centre, radius, start angle, sweep) and a parameter range, the curve's
//! homogeneous controls over the range are interval Bernstein controls (outward rounded, split
//! by interval de Casteljau). On each piece of the range, the distance from the curve to the
//! candidate is at most the least of:
//!
//! - when the box of the piece's projected controls (which holds the piece, the weights being
//!   positive) lies in the arc's wedge (two interval cross products have the right sign), so
//!   that the nearest point of the circle is on the arc: `|rho - r| <= |rho^2 - r^2| / r`, with
//!   `rho^2 - r^2 = P / W^2` and `P = (X - cx W)^2 + (Y - cy W)^2 - r^2 W^2` a polynomial whose
//!   Bernstein coefficients are computed from the controls (the line: `N / W`, `N` linear in
//!   them); the largest coefficient bounds `|P|`, the least weight control bounds `W`;
//! - the distance to an end of the arc over the box of the controls (the end caps).
//!
//! A piece is halved until its bound is within `aim` (or the depth or work budget runs out).
//! That gives *curve to arcs* at most `aim`. The other way follows by a projection argument:
//! the chain of arcs is simple (the sweeps above) and `aim` is below its least radius, so the
//! nearest-point map is continuous on the `aim`-tube of the chain; the curve lies in the tube,
//! starts and ends at the chain's ends, so its image is a continuous path along the chain from
//! one end to the other and covers it: every point of the chain is within `aim` of a point of
//! the curve. The trigonometry of the stored angles (`fmath`, about one ulp) is covered by a
//! margin of 16 ulps of the arc's coordinate scale, added to the reported bound.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `prism::fit::fit_loop`: a closed chain of mesh nodes as a circle or a polygon, a tolerance and no proof (the conversion certifies the section afterwards) | a free-form curve as lines and arcs with a proved two-sided bound |
//! | SolidCraft's bounded sampled line and arc fitter, "not an analytic, uniform error certificate" | none: no sampling decides a bound |

use core::fmt;

use scx_num::binomial::binomial;
use scx_num::certified::Verdict;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use crate::cert::{IP, Iv};
use scx_profile::Seg2;

/// Why a piece cannot be fitted.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FitError {
    /// A control point or a weight is not finite.
    NotFinite,
    /// The piece is a line or an arc (nothing to fit), or a kind with no fit.
    NotFreeForm,
    /// A weight is not above zero.
    Weight,
    /// The curve has no tangent at this parameter (a cusp, or all controls coincide).
    Singular {
        /// The parameter.
        t: f64,
    },
    /// The aim could not be met: the least bound proved over the finest ranges tried.
    AimUnreachable {
        /// The parameter range that failed, its start.
        at: f64,
        /// The bound proved there, or infinity when no box could be bounded.
        best: f64,
    },
    /// The fit needs more pieces, or more work, than the budget allows.
    Budget,
}

impl FitError {
    /// What the caller does next: a budget is `Exhausted`, the rest is the piece or the aim
    /// (`Refused`); a piece with no fit is `Unsupported`.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Budget => ErrorKind::Exhausted,
            Self::NotFreeForm => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite => "fit_not_finite",
            Self::NotFreeForm => "fit_not_free_form",
            Self::Weight => "fit_weight",
            Self::Singular { .. } => "fit_singular",
            Self::AimUnreachable { .. } => "fit_aim_unreachable",
            Self::Budget => "fit_budget",
        }
    }
}

impl fmt::Display for FitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("a control or weight is not finite"),
            Self::NotFreeForm => f.write_str("the piece is not a conic, a cubic or a Bezier"),
            Self::Weight => f.write_str("a weight is not above zero"),
            Self::Singular { t } => write!(f, "the curve has no tangent at t = {t}"),
            Self::AimUnreachable { at, best } => {
                write!(
                    f,
                    "the aim is not met at t = {at} (best proved bound {best})"
                )
            }
            Self::Budget => f.write_str("the fit needs more pieces or work than the budget"),
        }
    }
}

impl core::error::Error for FitError {}

/// What a fit may use.
#[derive(Debug, Clone, Copy)]
pub struct FitOptions {
    /// The distance the arcs stay within, both ways.
    pub aim: Resolution,
    /// The most pieces (lines and arcs) the result may have.
    pub max_pieces: usize,
    /// The most box bounds computed (a unit is one interval enclosure of the curve).
    pub max_work: u64,
}

impl FitOptions {
    /// The options for `aim` with the default budgets: 4,096 pieces and 4,000,000 boxes.
    #[must_use]
    pub const fn new(aim: Resolution) -> Self {
        Self {
            aim,
            max_pieces: 4096,
            max_work: 4_000_000,
        }
    }
}

/// A fitted piece.
#[derive(Debug, Clone, PartialEq)]
pub struct Fitted {
    /// The lines and arcs, in the curve's direction, each starting where the one before ends
    /// (to the rounding of the stored angles, inside [`Fitted::bound`]'s margin).
    pub pieces: Vec<Seg2>,
    /// A proved bound: every point of the curve is within it of the pieces, and every point of
    /// the pieces within it of the curve. At most the aim.
    pub bound: f64,
    /// The largest angle between a piece's end tangent and the curve's, in radians (zero up to
    /// rounding for a biarc; at most 1e-9 for a single arc taken in place of one).
    pub tangent_gap: f64,
    /// The parameters the curve was cut at, in `(0, 1)`: inflections and refinements, in order.
    pub cuts: Vec<f64>,
    /// The inflections among them.
    pub inflections: usize,
}

// ---- the curve -------------------------------------------------------------------------------

/// A homogeneous control: `(x w, y w, w)`.
#[derive(Debug, Clone, Copy)]
struct H {
    x: f64,
    y: f64,
    w: f64,
}

#[derive(Debug, Clone)]
struct Curve {
    h: Vec<H>,
    polynomial: bool,
}

fn curve_of(seg: &Seg2) -> Result<Curve, FitError> {
    let (pts, ws): (Vec<Point2>, Vec<f64>) = match seg {
        Seg2::Conic { a, apex, b, w } => (vec![*a, *apex, *b], vec![1.0, *w, 1.0]),
        Seg2::Cubic { p0, p1, p2, p3 } => (vec![*p0, *p1, *p2, *p3], vec![1.0; 4]),
        Seg2::Bezier(b) => (b.controls().to_vec(), vec![1.0; b.controls().len()]),
        _ => return Err(FitError::NotFreeForm),
    };
    if !pts.iter().all(|p| p.x.is_finite() && p.y.is_finite()) || !ws.iter().all(|w| w.is_finite())
    {
        return Err(FitError::NotFinite);
    }
    if ws.iter().any(|&w| w <= 0.0) {
        return Err(FitError::Weight);
    }
    let polynomial = ws.iter().all(|&w| w == 1.0);
    let h: Vec<H> = pts
        .iter()
        .zip(&ws)
        .map(|(p, &w)| H {
            x: p.x * w,
            y: p.y * w,
            w,
        })
        .collect();
    Ok(Curve { h, polynomial })
}

fn lerp_h(a: H, b: H, t: f64) -> H {
    H {
        x: a.x + (b.x - a.x) * t,
        y: a.y + (b.y - a.y) * t,
        w: a.w + (b.w - a.w) * t,
    }
}

/// The de Casteljau value of homogeneous controls at `t`.
fn casteljau(h: &[H], t: f64) -> Option<H> {
    let mut row: Vec<H> = h.to_vec();
    while row.len() > 1 {
        row = row
            .iter()
            .zip(row.iter().skip(1))
            .map(|(&a, &b)| lerp_h(a, b, t))
            .collect();
    }
    row.first().copied()
}

fn diffs(h: &[H], scale: f64) -> Vec<H> {
    h.iter()
        .zip(h.iter().skip(1))
        .map(|(a, b)| H {
            x: (b.x - a.x) * scale,
            y: (b.y - a.y) * scale,
            w: (b.w - a.w) * scale,
        })
        .collect()
}

impl Curve {
    fn degree(&self) -> usize {
        self.h.len().saturating_sub(1)
    }

    fn point(&self, t: f64) -> Option<Point2> {
        let v = casteljau(&self.h, t)?;
        Some(Point2::new(v.x / v.w, v.y / v.w))
    }

    /// `B'(t)` by the quotient rule on the homogeneous value and derivative.
    fn deriv(&self, t: f64) -> Option<(f64, f64)> {
        let n = self.degree() as f64;
        let v = casteljau(&self.h, t)?;
        let d = casteljau(&diffs(&self.h, n), t)?;
        let w2 = v.w * v.w;
        Some(((d.x * v.w - v.x * d.w) / w2, (d.y * v.w - v.y * d.w) / w2))
    }

    /// `B''(t)` of a polynomial curve.
    fn deriv2(&self, t: f64) -> Option<(f64, f64)> {
        let n = self.degree() as f64;
        let d1 = diffs(&self.h, n);
        let d2 = diffs(&d1, n - 1.0);
        let v = casteljau(&d2, t)?;
        Some((v.x, v.y))
    }

    /// The unit tangent at `t`; at an end a coincident leading control is skipped.
    fn tangent(&self, t: f64) -> Result<(f64, f64), FitError> {
        let unit = |x: f64, y: f64| {
            let l = fmath::hypot(x, y);
            (l.is_finite() && l > 0.0).then(|| (x / l, y / l))
        };
        if let Some((x, y)) = self.deriv(t).and_then(|(x, y)| unit(x, y)) {
            return Ok((x, y));
        }
        // At an end the derivative may vanish with coincident leading controls: the direction
        // is that of the first control that differs.
        let pts: Vec<(f64, f64)> = self.h.iter().map(|c| (c.x / c.w, c.y / c.w)).collect();
        let found = if t == 0.0 {
            pts.first()
                .and_then(|&(x0, y0)| pts.iter().skip(1).find_map(|&(x, y)| unit(x - x0, y - y0)))
        } else if t == 1.0 {
            pts.last().and_then(|&(x0, y0)| {
                pts.iter()
                    .rev()
                    .skip(1)
                    .find_map(|&(x, y)| unit(x0 - x, y0 - y))
            })
        } else {
            None
        };
        found.ok_or(FitError::Singular { t })
    }

    /// The homogeneous controls of the curve restricted to `[ta, tb]` within `[0, 1]`, as
    /// intervals (so the true sub-curve's controls are inside them).
    fn restrict(&self, ta: f64, tb: f64) -> Ctl {
        let mut ctl = Ctl::of(&self.h);
        if tb < 1.0 {
            ctl = ctl.split(Iv::exact(tb)).0;
        }
        if ta > 0.0 {
            // On `[0, tb]` the point `ta` is the parameter `ta / tb`.
            let s = if tb < 1.0 {
                Iv::exact(ta).div(Iv::exact(tb))
            } else {
                Iv::exact(ta)
            };
            ctl = ctl.split(s).1;
        }
        ctl
    }
}

/// Interval homogeneous controls of a Bézier piece.
#[derive(Debug, Clone)]
struct Ctl {
    x: Vec<Iv>,
    y: Vec<Iv>,
    w: Vec<Iv>,
}

fn split_row(row: &[Iv], t: Iv) -> (Vec<Iv>, Vec<Iv>) {
    let omt = Iv::exact(1.0) - t;
    let mut left = Vec::with_capacity(row.len());
    let mut right = Vec::with_capacity(row.len());
    let mut cur: Vec<Iv> = row.to_vec();
    while !cur.is_empty() {
        if let Some(&f) = cur.first() {
            left.push(f);
        }
        if let Some(&l) = cur.last() {
            right.push(l);
        }
        cur = cur
            .iter()
            .zip(cur.iter().skip(1))
            .map(|(&a, &b)| a * omt + b * t)
            .collect();
    }
    right.reverse();
    (left, right)
}

impl Ctl {
    fn of(h: &[H]) -> Self {
        Self {
            x: h.iter().map(|c| Iv::exact(c.x)).collect(),
            y: h.iter().map(|c| Iv::exact(c.y)).collect(),
            w: h.iter().map(|c| Iv::exact(c.w)).collect(),
        }
    }

    /// The pieces on `[0, t]` and `[t, 1]`, in their own parameters.
    fn split(&self, t: Iv) -> (Self, Self) {
        let (xl, xr) = split_row(&self.x, t);
        let (yl, yr) = split_row(&self.y, t);
        let (wl, wr) = split_row(&self.w, t);
        (
            Self {
                x: xl,
                y: yl,
                w: wl,
            },
            Self {
                x: xr,
                y: yr,
                w: wr,
            },
        )
    }

    fn halves(&self) -> (Self, Self) {
        self.split(Iv::exact(0.5))
    }

    /// The box of the projected controls: the piece is in their convex hull (positive weights).
    fn hull(&self) -> Option<IP> {
        let mut bx: Option<IP> = None;
        for ((x, y), w) in self.x.iter().zip(&self.y).zip(&self.w) {
            if w.pos() != Verdict::Yes {
                return None;
            }
            let p = IP {
                x: x.div(*w),
                y: y.div(*w),
            };
            bx = Some(match bx {
                None => p,
                Some(b) => IP {
                    x: b.x.hull(p.x),
                    y: b.y.hull(p.y),
                },
            });
        }
        bx
    }

    /// The least lower end of the weights (above 0 where the piece is bounded).
    fn w_min(&self) -> f64 {
        self.w.iter().map(|v| v.0.lo).fold(f64::INFINITY, f64::min)
    }
}

/// The Bernstein coefficients of the product of two polynomials given by theirs.
fn product(a: &[Iv], b: &[Iv]) -> Vec<Iv> {
    let (m, n) = (a.len().saturating_sub(1), b.len().saturating_sub(1));
    (0..=m + n)
        .map(|k| {
            let denom = Iv::exact(binomial(m + n, k));
            let mut acc = Iv::exact(0.0);
            for (i, ai) in a.iter().enumerate() {
                if let Some(j) = k.checked_sub(i)
                    && let Some(bj) = b.get(j)
                {
                    let num = Iv::exact(binomial(m, i) * binomial(n, j));
                    acc = acc + (*ai * *bj) * num.div(denom);
                }
            }
            acc
        })
        .collect()
}

fn max_abs(v: &[Iv]) -> f64 {
    v.iter().map(|c| c.0.hi.max(-c.0.lo)).fold(0.0, f64::max)
}

// ---- candidates ------------------------------------------------------------------------------

/// A line or an arc a fit proposes, with what the bound needs.
#[derive(Debug, Clone, Copy)]
enum Cand {
    Line {
        a: Point2,
        b: Point2,
        len: f64,
        dir: (f64, f64),
    },
    Arc {
        c: Point2,
        r: f64,
        start: f64,
        sweep: f64,
        /// Unit radial vectors at the start and end, as the stored angles give them.
        u0: (f64, f64),
        u1: (f64, f64),
        e0: Point2,
        e1: Point2,
    },
}

impl Cand {
    fn seg(&self) -> Seg2 {
        match *self {
            Self::Line { a, b, .. } => Seg2::Line { a, b },
            Self::Arc {
                c, r, start, sweep, ..
            } => Seg2::Arc {
                centre: c,
                radius: r,
                start,
                sweep,
            },
        }
    }

    /// The margin the stored angles' trigonometry needs.
    fn slack(&self) -> f64 {
        match *self {
            Self::Line { .. } => 0.0,
            Self::Arc { c, r, .. } => 16.0 * f64::EPSILON * (c.x.abs() + c.y.abs() + r),
        }
    }
}

fn line_cand(a: Point2, b: Point2) -> Option<Cand> {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let len = fmath::hypot(dx, dy);
    (len.is_finite() && len > 0.0).then_some(Cand::Line {
        a,
        b,
        len,
        dir: (dx / len, dy / len),
    })
}

/// The arc with centre `c`, radius `r`, from `p0` by `sweep` (its start angle from `p0`).
fn arc_cand(c: Point2, r: f64, p0: Point2, sweep: f64) -> Option<Cand> {
    if !(r.is_finite() && r > 0.0 && sweep.is_finite() && sweep != 0.0) {
        return None;
    }
    let start = fmath::atan2(p0.y - c.y, p0.x - c.x);
    let (s0, c0) = fmath::sin_cos(start);
    let (s1, c1) = fmath::sin_cos(start + sweep);
    Some(Cand::Arc {
        c,
        r,
        start,
        sweep,
        u0: (c0, s0),
        u1: (c1, s1),
        e0: Point2::new(c.x + r * c0, c.y + r * s0),
        e1: Point2::new(c.x + r * c1, c.y + r * s1),
    })
}

/// The arc from `p` with unit tangent `t` to `q`: centre and signed curvature radius, or
/// `None` when `q` is on the tangent line (a line).
fn arc_through(p: Point2, t: (f64, f64), q: Point2) -> Option<(Point2, f64, f64)> {
    let n = (-t.1, t.0);
    let (vx, vy) = (q.x - p.x, q.y - p.y);
    let nv = n.0 * vx + n.1 * vy;
    let chord2 = vx * vx + vy * vy;
    // Radius over chord at least 1e7: a line.
    if nv.is_nan() || nv.abs() <= 1e-14 * chord2.sqrt() {
        return None;
    }
    let k = chord2 / (2.0 * nv);
    let c = Point2::new(p.x + k * n.0, p.y + k * n.1);
    let sweep = {
        let (ux, uy) = (p.x - c.x, p.y - c.y);
        let (wx, wy) = (q.x - c.x, q.y - c.y);
        let a = fmath::atan2(ux * wy - uy * wx, ux * wx + uy * wy);
        // The sense is that of k (counter-clockwise for k > 0): the sweep has its sign.
        if k > 0.0 {
            if a <= 0.0 {
                a + core::f64::consts::TAU
            } else {
                a
            }
        } else if a >= 0.0 {
            a - core::f64::consts::TAU
        } else {
            a
        }
    };
    Some((c, k.abs(), sweep))
}

// ---- the bound -------------------------------------------------------------------------------

/// The distance of the piece of curve `ctl` to one candidate: an upper bound. Where the
/// box of its controls lies where the nearest point of the candidate's carrier is on the
/// candidate, the distance to the carrier, from the Bernstein bound of its residual
/// polynomial; everywhere, the distance to an end.
fn box_dev(cand: &Cand, ctl: &Ctl, bx: IP) -> f64 {
    let dist_to = |p: Point2| -> f64 {
        let g = bx.sub(IP::exact(p));
        (g.x.sq() + g.y.sq()).sqrt().hi()
    };
    let wmin = ctl.w_min();
    match *cand {
        Cand::Line { a, b: e, len, dir } => {
            let caps = dist_to(a).min(dist_to(e));
            let g = bx.sub(IP::exact(a));
            let d = (Iv::exact(dir.0), Iv::exact(dir.1));
            let proj = g.x * d.0 + g.y * d.1;
            if proj.0.lo >= 0.0 && proj.0.hi <= len && wmin > 0.0 {
                // `f = (dir.x (Y - a.y W) - dir.y (X - a.x W)) / W`.
                let n: Vec<Iv> = ctl
                    .x
                    .iter()
                    .zip(&ctl.y)
                    .zip(&ctl.w)
                    .map(|((x, y), w)| {
                        d.0 * (*y - Iv::exact(a.y) * *w) - d.1 * (*x - Iv::exact(a.x) * *w)
                    })
                    .collect();
                let dev = Iv::exact(max_abs(&n)).div(Iv::exact(wmin)).hi();
                dev.min(caps)
            } else {
                caps
            }
        }
        Cand::Arc {
            c,
            r,
            sweep,
            u0,
            u1,
            e0,
            e1,
            ..
        } => {
            let caps = dist_to(e0).min(dist_to(e1));
            let g = bx.sub(IP::exact(c));
            let s = if sweep > 0.0 { 1.0 } else { -1.0 };
            let cr = |u: (f64, f64)| (Iv::exact(u.0 * s) * g.y) - (Iv::exact(u.1 * s) * g.x);
            // The arc's wedge: from u0 forward, and not past u1.
            let inside = cr(u0).neg_sign() == Verdict::No && cr(u1).pos() == Verdict::No;
            if !inside || wmin <= 0.0 {
                return caps;
            }
            // `|rho - r| <= |rho^2 - r^2| / r` and `rho^2 - r^2 = P / W^2` with
            // `P = (X - cx W)^2 + (Y - cy W)^2 - r^2 W^2`.
            let qx: Vec<Iv> = ctl
                .x
                .iter()
                .zip(&ctl.w)
                .map(|(x, w)| *x - Iv::exact(c.x) * *w)
                .collect();
            let qy: Vec<Iv> = ctl
                .y
                .iter()
                .zip(&ctl.w)
                .map(|(y, w)| *y - Iv::exact(c.y) * *w)
                .collect();
            let (xx, yy, ww) = (
                product(&qx, &qx),
                product(&qy, &qy),
                product(&ctl.w, &ctl.w),
            );
            let r2 = Iv::exact(r) * Iv::exact(r);
            let p: Vec<Iv> = xx
                .iter()
                .zip(&yy)
                .zip(&ww)
                .map(|((a, b), w)| *a + *b - r2 * *w)
                .collect();
            let den = Iv::exact(wmin) * Iv::exact(wmin) * Iv::exact(r);
            let dev = Iv::exact(max_abs(&p)).div(den).hi();
            dev.min(caps)
        }
    }
}

struct Work {
    left: u64,
}

/// The bound proved for the candidates over `[ta, tb]` (the least over them on each box), or
/// `Err(best)` with the least bound at the depth limit. `Err(None)` when the work ran out.
fn certify(
    curve: &Curve,
    cands: &[Cand],
    ta: f64,
    tb: f64,
    aim: f64,
    work: &mut Work,
) -> Result<f64, Option<f64>> {
    let root = curve.restrict(ta, tb);
    let mut worst = 0.0_f64;
    let mut stack = vec![(root, 0_u32)];
    while let Some((ctl, depth)) = stack.pop() {
        if work.left == 0 {
            return Err(None);
        }
        work.left -= 1;
        let dev = ctl.hull().map_or(f64::INFINITY, |bx| {
            cands
                .iter()
                .map(|c| box_dev(c, &ctl, bx))
                .fold(f64::INFINITY, f64::min)
        });
        if dev <= aim {
            worst = worst.max(dev);
        } else if depth < 34 {
            let (l, r) = ctl.halves();
            stack.push((r, depth + 1));
            stack.push((l, depth + 1));
        } else {
            return Err(Some(dev));
        }
    }
    Ok(worst)
}

// ---- the fit ---------------------------------------------------------------------------------

struct Piece {
    cands: Vec<Cand>,
    bound: f64,
    tangent_gap: f64,
}

/// The biarc from `p0` (unit tangent `t0`) to `p1` (unit tangent `t1`).
fn biarc(p0: Point2, t0: (f64, f64), p1: Point2, t1: (f64, f64)) -> Option<[Cand; 2]> {
    let v = (p1.x - p0.x, p1.y - p0.y);
    let c = t0.0 * t1.0 + t0.1 * t1.1;
    let t = (t0.0 + t1.0, t0.1 + t1.1);
    let vt = v.0 * t.0 + v.1 * t.1;
    let vv = v.0 * v.0 + v.1 * v.1;
    if !(vv > 0.0 && vv.is_finite()) {
        return None;
    }
    let a = 2.0 * (1.0 - c);
    let disc = vt * vt + a * vv;
    if disc.is_nan() || disc < 0.0 {
        return None;
    }
    // The positive root of `a d^2 + 2 (V.T) d - V.V = 0`, in the form that does not cancel.
    let d = if vt >= 0.0 {
        vv / (vt + disc.sqrt())
    } else if a > 0.0 {
        (-vt + disc.sqrt()) / a
    } else {
        return None;
    };
    if !(d.is_finite() && d > 0.0) {
        return None;
    }
    let pa = (p0.x + d * t0.0, p0.y + d * t0.1);
    let pb = (p1.x - d * t1.0, p1.y - d * t1.1);
    let j = Point2::new(0.5 * (pa.0 + pb.0), 0.5 * (pa.1 + pb.1));
    let first = one_arc(p0, t0, j)?;
    // The second arc, found backwards from `p1` (tangent `-t1`) to `j`, then run forwards.
    let second = match arc_through(p1, (-t1.0, -t1.1), j) {
        Some((c2, r2, sweep2)) => arc_cand(c2, r2, j, -sweep2)?,
        None => line_cand(j, p1)?,
    };
    Some([first, second])
}

/// One arc from `p` with unit tangent `t` to `q` (or the line if `q` is on the tangent).
fn one_arc(p: Point2, t: (f64, f64), q: Point2) -> Option<Cand> {
    match arc_through(p, t, q) {
        Some((c, r, sweep)) => arc_cand(c, r, p, sweep),
        None => line_cand(p, q),
    }
}

fn fit_range(
    curve: &Curve,
    ta: f64,
    tb: f64,
    aim: f64,
    work: &mut Work,
) -> Result<Option<Piece>, FitError> {
    let (Some(p0), Some(p1)) = (curve.point(ta), curve.point(tb)) else {
        return Err(FitError::NotFinite);
    };
    let (t0, t1) = (curve.tangent(ta)?, curve.tangent(tb)?);
    let quarter = core::f64::consts::FRAC_PI_2 * (1.0 + 1e-12);
    let reach_ok = |cs: &[Cand], bound: f64| {
        cs.iter().all(|c| match *c {
            Cand::Arc { r, .. } => bound < r,
            Cand::Line { .. } => true,
        })
    };
    let total_ok = |cs: &[Cand]| {
        cs.iter()
            .map(|c| match *c {
                Cand::Arc { sweep, .. } => sweep.abs(),
                Cand::Line { .. } => 0.0,
            })
            .sum::<f64>()
            <= core::f64::consts::PI
    };
    let each_ok = |cs: &[Cand]| {
        cs.iter().all(|c| match *c {
            Cand::Arc { sweep, .. } => sweep.abs() <= quarter,
            Cand::Line { .. } => true,
        })
    };
    // 1. One line; 2. one arc whose end tangent is the curve's; 3. a biarc.
    let mut options: Vec<Vec<Cand>> = Vec::new();
    if arc_through(p0, t0, p1).is_none()
        && let Some(l) = line_cand(p0, p1)
    {
        options.push(vec![l]);
    }
    if let Some(a @ Cand::Arc { c, sweep, .. }) = one_arc(p0, t0, p1) {
        let u = (p1.x - c.x, p1.y - c.y);
        let l = fmath::hypot(u.0, u.1);
        let tangent = if sweep > 0.0 {
            (-u.1 / l, u.0 / l)
        } else {
            (u.1 / l, -u.0 / l)
        };
        let cr = tangent.0 * t1.1 - tangent.1 * t1.0;
        let dt = tangent.0 * t1.0 + tangent.1 * t1.1;
        if cr.abs() <= 1e-9 && dt > 0.0 {
            options.push(vec![a]);
        }
    }
    if let Some(b) = biarc(p0, t0, p1, t1) {
        options.push(b.to_vec());
    }
    let mut last = f64::INFINITY;
    for cands in options {
        if !each_ok(&cands) || !total_ok(&cands) {
            continue;
        }
        match certify(curve, &cands, ta, tb, aim, work) {
            Ok(bound) => {
                let slack = cands.iter().map(Cand::slack).fold(0.0, f64::max);
                let bound = bound + slack;
                if bound <= aim && reach_ok(&cands, bound) {
                    let tangent_gap = if cands.len() == 1 {
                        end_tangent_gap(&cands, t1)
                    } else {
                        0.0
                    };
                    return Ok(Some(Piece {
                        cands,
                        bound,
                        tangent_gap,
                    }));
                }
            }
            Err(None) => return Err(FitError::Budget),
            Err(Some(d)) => last = last.min(d),
        }
    }
    let _ = last;
    Ok(None)
}

fn end_tangent_gap(cands: &[Cand], t1: (f64, f64)) -> f64 {
    match cands.last() {
        Some(&Cand::Arc { u1, sweep, .. }) => {
            let t = if sweep > 0.0 {
                (-u1.1, u1.0)
            } else {
                (u1.1, -u1.0)
            };
            fmath::atan2((t.0 * t1.1 - t.1 * t1.0).abs(), t.0 * t1.0 + t.1 * t1.1)
        }
        _ => 0.0,
    }
}

/// The parameters in `(0, 1)` where the curvature of a polynomial curve changes sign.
fn inflections(curve: &Curve) -> Vec<f64> {
    if !curve.polynomial || curve.degree() < 3 {
        return Vec::new();
    }
    let k = |t: f64| -> Option<f64> {
        let (dx, dy) = curve.deriv(t)?;
        let (ddx, ddy) = curve.deriv2(t)?;
        Some(dx * ddy - dy * ddx)
    };
    let n = 64 * curve.degree();
    let mut out = Vec::new();
    // The last sample with a sign: its sign and parameter. A zero sample has none, so a
    // root that falls on a sample is found between the signed samples either side of it.
    let mut last: Option<(bool, f64)> = None;
    for i in 0..=n {
        let t = i as f64 / n as f64;
        let Some(v) = k(t) else { continue };
        if v == 0.0 {
            continue;
        }
        let negative = v < 0.0;
        if let Some((was_negative, t_prev)) = last
            && was_negative != negative
        {
            let (mut lo, mut hi) = (t_prev, t);
            for _ in 0..80 {
                let m = 0.5 * (lo + hi);
                match k(m) {
                    Some(v) if v != 0.0 && (v < 0.0) == was_negative => lo = m,
                    _ => hi = m,
                }
            }
            let root = 0.5 * (lo + hi);
            if root > 0.0 && root < 1.0 {
                out.push(root);
            }
        }
        last = Some((negative, t));
    }
    out
}

/// Fit one free-form piece: a conic, a cubic or a Bézier with positive weights.
///
/// # Errors
///
/// [`FitError`]: a piece that is not free-form, not finite or with a weight that is not
/// positive; a curve with no tangent where one is needed; an aim that no refinement within the
/// depth reaches; or the budget.
pub fn fit_piece(seg: &Seg2, options: &FitOptions) -> Result<Fitted, FitError> {
    let curve = curve_of(seg)?;
    let aim = options.aim.zone().mm();
    let infl = inflections(&curve);
    let inflection_count = infl.len();
    let mut breaks = vec![0.0];
    breaks.extend(infl.iter().copied());
    breaks.push(1.0);
    let mut work = Work {
        left: options.max_work,
    };
    let mut pieces: Vec<Seg2> = Vec::new();
    let mut cuts: Vec<f64> = infl;
    let mut bound = 0.0_f64;
    let mut tangent_gap = 0.0_f64;
    for pair in breaks.windows(2) {
        let &[ta, tb] = pair else { continue };
        // Ranges to fit, left to right.
        let mut stack = vec![(ta, tb, 0_u32)];
        while let Some((a, b, depth)) = stack.pop() {
            if let Some(p) = fit_range(&curve, a, b, aim, &mut work)? {
                bound = bound.max(p.bound);
                tangent_gap = tangent_gap.max(p.tangent_gap);
                pieces.extend(p.cands.iter().map(Cand::seg));
                if pieces.len() > options.max_pieces {
                    return Err(FitError::Budget);
                }
            } else {
                let m = 0.5 * (a + b);
                if depth >= 40 || !(m > a && m < b) {
                    return Err(FitError::AimUnreachable {
                        at: a,
                        best: f64::INFINITY,
                    });
                }
                cuts.push(m);
                stack.push((m, b, depth + 1));
                stack.push((a, m, depth + 1));
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    Ok(Fitted {
        pieces,
        bound,
        tangent_gap,
        cuts,
        inflections: inflection_count,
    })
}

/// What [`fit_path`] made.
#[derive(Debug, Clone, PartialEq)]
pub struct FittedPath {
    /// Every piece in order: lines and arcs as given, free-form pieces as their fit; each with
    /// the index of the original piece it came from.
    pub pieces: Vec<(usize, Seg2)>,
    /// The largest bound proved over the fitted pieces (zero when none was fitted).
    pub bound: f64,
}

/// Fit every free-form piece of a path, passing lines and arcs through unchanged.
///
/// # Errors
///
/// The piece's index and its [`FitError`].
pub fn fit_path(pieces: &[Seg2], options: &FitOptions) -> Result<FittedPath, (usize, FitError)> {
    let mut out = Vec::with_capacity(pieces.len());
    let mut bound = 0.0_f64;
    for (i, seg) in pieces.iter().enumerate() {
        match seg {
            Seg2::Line { .. } | Seg2::Arc { .. } => out.push((i, *seg)),
            _ => {
                let f = fit_piece(seg, options).map_err(|e| (i, e))?;
                bound = bound.max(f.bound);
                out.extend(f.pieces.into_iter().map(|p| (i, p)));
                if out.len() > options.max_pieces {
                    return Err((i, FitError::Budget));
                }
            }
        }
    }
    Ok(FittedPath { pieces: out, bound })
}
