// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-kernel/src/offset/construction/sheets.rs`
// (`detect_pole`, `shift_and_zero_pole`, `smooth_pole_boundary`, `factored_reduced_normal`,
// the frame of `RegularityForms::new_pole`).
// Upstream record (verbatim from the first): Offset-sheet construction for B-spline faces:
// certified offset nets and their regularity.
// Changes: one factor for the net, kept in the net's own parameters (no `PoleSide`
// transposed, flipped or remapped copy); its frame's `e1` square to the axis `n` leans least
// along (the pin's: along the longest leaving direction); read by the offset
// (`scx-surface`) and by `certify_regular` alike.

//! The factor of a NURBS surface beside a smooth pole (rows `PF971`, `PF1106`).
//!
//! A side of the net's domain whose control points are one point `A` (to the pin's
//! `gamma(32)`) is a pole: every iso-line across it starts at `A`, and `S_u x S_v` vanishes
//! there. On the last span across the side (the band) the surface is `S = A + λ R`: `λ` is
//! affine across, 0 on the side and 1 at the band's other end (`λ_c = g`, `λ` constant
//! along), and `R = (X - A W) / (λ W)` is a rational patch with the surface's weights whose
//! numerators are the shifted net divided by `λ` exactly, row by row across
//! ([`Bernstein2::div_v1`]). From `S_u = λ R_u + λ_u R`, `S_v = λ R_v + λ_v R`,
//!
//! `S_u x S_v = λ m~`, `m~ = λ R_u x R_v + λ_v R_u x R + λ_u R x R_v`,
//!
//! so on the band the normal is `m~ / |m~|`, which on the side is the limit of the normals:
//! the pin's factored normal ([`PoleFactor::reduced`]).
//!
//! That limit is one direction only where the leaving directions (`R` on the side) lie in one
//! plane, the pin's `smooth_pole_boundary`: its normal `n` from the widest pair of the rows'
//! leaving directions, every one within `gamma(64)` of the largest off it, `n` on the side of
//! the surface's normal. A pole that is not smooth has no factor
//! ([`NurbsSurface::pole_factors`] leaves it out).
//!
//! A reader that takes the residual may take a pole whose fan leans off that plane
//! ([`NurbsSurface::leaning_pole_factors`], row `PF2515`): `n` is the widest pair's normal as
//! before, and each row's coefficient of `Q` along `n` on the side, zeroed before `Z` is
//! divided by `λ`, is carried in [`PoleFactor::residual`] as a side coefficient zeroed to its
//! tolerance is. The readings over boxes then hold the height within `ratio ρ² + lean ρ`,
//! the off-plane part in `lean`: a cone of half-angle `θ` about `n` reads `lean >= sin θ`.
//!
//! `R` is held in the frame `(e1, e2, n)`: `R = e1 P_x + e2 P_y + n λ Z`, its component along
//! `n` zero on the side and so divided by `λ` once more (the pin's rotation into the tangent
//! frame). The coefficients on the side that are set to zero before each division are within
//! the pin's tolerances of zero; [`PoleFactor::residual`] bounds what that, carried through
//! the divisions, moves the factor's numerators, as the pin carries it in its forms' errors.
//!
//! The readings over boxes ([`PoleFactor::plane_reading_over`], [`PoleFactor::reduced_over`])
//! read the surface `M = A + λ R`, `R` within [`PoleFactor::slack`] of the factor, and the face
//! lies within [`PoleFactor::face_gap`] of `M` (row `PF2515`). Exactly, along each row
//! across, `X - A W = λ Q + C B_side` with `C` the side's shifted coefficient set to zero and
//! `B_side <= 1` its basis function, so `S = M + C B_side / W` on the band: the side's spread
//! is a gap that does not vanish at the pole, at most `|C| / W`. With more than one span
//! across, the band's rows are recomputed by knot insertion ([`NurbsSurface::restrict`]), and
//! the band's surface lies within the insertion bound ([`insertion_gap`]) of the face's own;
//! the face past the band is not read (its reader proves it past the reach).
//!
//! A rational net whose side is one point in its Cartesian control points, bit for bit, but
//! whose stored homogeneous points `fl(A w)` round (a general `A` times a weight such as
//! `1/sqrt 2` needs up to 106 bits) is an exact pole of the surface `(P, w)` the net
//! represents: its factor is of that surface, the side's shifted coefficients zero exactly,
//! every other stored `fl(P w)` within its own rounding of `P w` (exact by `fma`) carried in
//! the residual, and [`PoleFactor::face_gap`] bounds how far the surface evaluated from the
//! stored points lies from it (row `PF2382`, setback3's corner patch).
//!
//! | solidcore at the pin (`sheets.rs`) | here |
//! |---|---|
//! | `detect_pole`, `shift_and_zero_pole`, `smooth_pole_boundary` | [`NurbsSurface::pole_factors`] |
//! | `factored_reduced_normal` | [`PoleFactor::reduced`], [`PoleFactor::normal_at`] |
//! | `PoleSide::{transpose, flip_v, to_v1_*, unmap_v1_*}` | none: the factor is in the net's own parameters |
//! | `PoleSide::touched_by` | [`PoleFactor::holds`] |
//! | `PoleSide::normal_sign` | the frame's `n`, put on the surface's normal's side once |

use scx_algo::bernstein::Bernstein2;
use scx_num::certified::gamma;
use scx_num::eft::fma;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::trig::Ranged;
use scx_nurbs::Approach;

use crate::{Net, NurbsSurface, ParamAxis};

/// A smooth pole of a NURBS surface and its factor over the band beside it (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct PoleFactor {
    /// The direction across the side.
    across: ParamAxis,
    /// The band across: the last span before the side.
    band: (f64, f64),
    /// The side's parameter across.
    end: f64,
    /// `λ_c`: `1 / h` from a side at the low end, `-1 / h` from one at the high end.
    slope: f64,
    /// `e1, e2, n`.
    frame: [[f64; 3]; 3],
    /// `(P_x, P_y, Z)` over the band, the whole domain along.
    factor: NurbsSurface<3>,
    /// A bound on what the zeroed side coefficients move the factor's numerators.
    residual: f64,
    /// The part of [`PoleFactor::residual`] in the plane's `P_x`, `P_y` (none of the `n`
    /// coefficients zeroed, which move `Z` alone): what the readings' parts in the plane take
    /// (row `PF2515`).
    plane_residual: f64,
    /// `max |P w - fl(P w)|` over the net where the side is one point in the Cartesian net
    /// (the factor is then of `(P, w)`), 0 otherwise: what the stored homogeneous points move
    /// each numerator of the surface evaluated from them ([`PoleFactor::face_gap`]).
    stored: f64,
    /// The largest shifted side coefficient set to zero (0 where the side is one point
    /// exactly): the band's numerators lie within it, per coordinate, of `A W + λ Q`
    /// ([`PoleFactor::face_gap`]).
    spread: f64,
    /// With more than one span across, how far the band's surface, its rows recomputed by
    /// knot insertion, lies from the face's own ([`insertion_gap`] over the net's least
    /// weight); 0 with one span ([`NurbsSurface::restrict`] then copies the net).
    inserted: f64,
    /// How far the factor was moved from its own side's point ([`PoleFactor::moved_to`],
    /// rounded up): 0 for a factor read where it lies.
    moved: f64,
    /// The pole `A`.
    apex: [f64; 3],
}

/// The surface over its pole's tangent plane over a box of the band
/// ([`PoleFactor::plane_reading_over`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlaneReading {
    /// `P = (P_x, P_y)` in the frame's `e1, e2`: each point's offset from the pole in the
    /// plane is `λ P`, so its direction there is `P`'s.
    pub along: [Ivl; 2],
    /// `Z / |P|²`, the height over the plane over the squared distance in it but for `lean`.
    pub ratio: Ivl,
    /// The height's part linear in the distance: at a point of the box at distance `ρ` from
    /// the pole in the plane, the height is within `lean ρ` of `ratio ρ²`.
    pub lean: f64,
}

/// `m~` over a box read about its corner on the side ([`PoleFactor::reduced_about_corner`]):
/// at every point of the box `m~ = m_0 + α m_1 + β m_2`, each `m_i` in its term and `α`, `β`
/// in the weights, all in the pole's frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CornerTerms {
    /// `m_0` (the corner's own), `m_1` (along), `m_2` (across), enclosed.
    pub terms: [[Ivl; 3]; 3],
    /// `α`'s and `β`'s ranges over the box: from zero to its width along and across.
    pub weights: [Ivl; 2],
}

impl CornerTerms {
    /// `m~` enclosed over the box: `m_0 + α m_1 + β m_2`.
    #[must_use]
    pub fn sum(&self) -> [Ivl; 3] {
        let [m0, m1, m2] = self.terms;
        let [a, b] = self.weights;
        combine(&[(Ivl::from(1.0), m0), (a, m1), (b, m2)])
    }
}

/// The slack of the true `R` and its partials against the factor's
/// ([`PoleFactor::slacks`]).
#[derive(Clone, Copy)]
struct Slack {
    /// `R`'s, in the plane.
    e0p: f64,
    /// `R`'s, along `n`.
    e0: f64,
    /// `R_u`'s and `R_v`'s, in the plane.
    plane: [f64; 2],
    /// `R_u`'s and `R_v`'s, along `n`.
    whole: [f64; 2],
}

/// How far, in numerator units, the surface of a band that [`NurbsSurface::restrict`] cuts
/// from `net` across (one split, degree `q` across) lies from `net`'s own surface, at most
/// (row `PF2462`). The split inserts the cut at most `q` times; each new homogeneous
/// coefficient is `α a + β b` of two before it, `α = (t - lo) / (hi - lo)` and `β = 1 - α`
/// (or `(hi - t) / (hi - lo)`), three roundings in `α`, one in `β` and three in the sum: with
/// `0 <= α <= 1`, at most `gamma(8)` times the largest coefficient `M` from the exact
/// combination, and an affine combination carries earlier errors without growing them, so
/// after `q` insertions every coefficient is within `e = gamma(8 q) M`, each weight within
/// `gamma(8 q) w_max`. By the basis' partition of unity the numerator `N` moves at most
/// `sqrt 3 e` (taken as `2 e`) and the weight `W` at most `gamma(8 q) w_max`; the point,
/// `|N' - S W'| / W' <= (|ΔN| + |S| |ΔW|) / W'`, `|S|` at most the largest Cartesian point
/// (the convex hull). What is returned is that numerator; its readers
/// ([`NurbsSurface::slice_gap`], [`PoleFactor::face_gap`]) divide by the least weight.
/// `None` where a coefficient is not finite.
pub(crate) fn insertion_gap(net: &NurbsSurface<3>, q: usize) -> Option<f64> {
    let e = gamma(8 * q);
    let homogeneous = net.weighted_points().unwrap_or_else(|| net.points());
    let m = homogeneous
        .points()
        .iter()
        .flatten()
        .try_fold(0.0_f64, |m, x| x.is_finite().then(|| m.max(x.abs())))?;
    let w_max = net.weights().map_or(Some(0.0), |w| {
        w.points()
            .iter()
            .try_fold(0.0_f64, |m, x| x.is_finite().then(|| m.max(x.abs())))
    })?;
    let s_max = net
        .points()
        .points()
        .iter()
        .map(|p| p.iter().map(|x| x.abs()).sum::<f64>())
        .fold(0.0_f64, f64::max);
    let g = (2.0 * e * m + s_max * e * w_max) * (1.0 + gamma(4));
    g.is_finite().then_some(g)
}

/// `c / (1 - v)` along a row across (degree `q` in `v`), the side at `v = 1` where `high` and
/// at `v = 0` otherwise; the side's coefficient must be zero.
fn divided(row: Vec<f64>, high: bool) -> Option<Bernstein2> {
    let q = row.len().checked_sub(1)?;
    let f = Bernstein2::new(0, q, row).ok()?;
    if high {
        f.div_v1()
    } else {
        f.flip_v().div_v1().map(|g| g.flip_v())
    }
}

/// `sum c_k v_k` of the vectors `v_k`.
fn combine<T: Ring>(terms: &[(T, [T; 3])]) -> [T; 3] {
    let mut out = [T::lift(0.0); 3];
    for &(c, v) in terms {
        for (o, x) in out.iter_mut().zip(v) {
            *o = *o + c * x;
        }
    }
    out
}

/// `a x b`.
pub(crate) fn cross<T: Ring>([a0, a1, a2]: [T; 3], [b0, b1, b2]: [T; 3]) -> [T; 3] {
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}

/// `a . b`.
pub(crate) fn dot<T: Ring>([a0, a1, a2]: [T; 3], [b0, b1, b2]: [T; 3]) -> T {
    a0 * b0 + a1 * b1 + a2 * b2
}

fn length(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

impl NurbsSurface<3> {
    /// The smooth poles of the surface, each with its factor (module docs of
    /// [`crate::pole_factor`]). A collapsed side that is not smooth (a cone's apex) has none.
    #[must_use]
    pub fn pole_factors(&self) -> Vec<PoleFactor> {
        self.poles_by(Fan::Plane)
    }

    /// Every collapsed side's factor, the leaving directions' part off the widest pair's
    /// plane carried in the residual rather than refused (module docs, row `PF2515`): for a
    /// reader that widens by the residual (the readings over boxes, whose `lean` then holds
    /// it). A cone's apex is factored too, its half-angle in `lean`. The offset and the
    /// regularity forms keep the pin's smooth rule ([`NurbsSurface::pole_factors`]).
    #[must_use]
    pub fn leaning_pole_factors(&self) -> Vec<PoleFactor> {
        self.poles_by(Fan::Leaning)
    }

    /// Every collapsed side's factor in the given frame `[e1, e2, n]` (orthonormal,
    /// right-handed: another factor's [`PoleFactor::frame`]), as
    /// [`NurbsSurface::leaning_pole_factors`] with the frame given rather than built from the
    /// widest pair's normal, the leaving directions' part along `n` carried in the residual
    /// alike (row `PF2624`: two faces collapsed to one point, read over one plane). A side
    /// whose surface's normal there points against `n` is turned as any factor is, to
    /// `[e1, -e2, -n]`. The whole frame is taken, not `n` alone, so a frame that was itself
    /// turned is matched bit for bit.
    #[must_use]
    pub fn pole_factors_about(&self, frame: [[f64; 3]; 3]) -> Vec<PoleFactor> {
        self.poles_by(Fan::About(frame))
    }

    fn poles_by(&self, fan: Fan) -> Vec<PoleFactor> {
        let mut out = Vec::new();
        for across in [ParamAxis::U, ParamAxis::V] {
            for high in [false, true] {
                if let Some(p) = PoleFactor::at(self, across, high, fan) {
                    out.push(p);
                }
            }
        }
        out
    }
}

/// Which collapsed sides [`PoleFactor::at`] factors.
#[derive(Clone, Copy, PartialEq)]
enum Fan {
    /// The pin's `smooth_pole_boundary`: the leaving directions in one plane to `gamma(64)`.
    Plane,
    /// Any fan, its part off the plane carried in the residual (row `PF2515`).
    Leaning,
    /// Any fan, in the given frame `[e1, e2, n]`, its part along `n` carried in the residual
    /// as [`Fan::Leaning`]'s (row `PF2624`).
    About([[f64; 3]; 3]),
}

impl PoleFactor {
    /// The pole on the side of `net` at the `high` or low end of `across`, if that side is one
    /// point and (by `fan`) smooth.
    #[allow(clippy::too_many_lines)]
    fn at(net: &NurbsSurface<3>, across: ParamAxis, high: bool, fan: Fan) -> Option<Self> {
        let kv = net.knot_vector(across);
        let (lo, hi) = kv.ends();
        let breaks: Vec<f64> = kv.breakpoints().map(|(t, _)| t).collect();
        let (band, end) = if high {
            ((breaks.iter().rev().copied().find(|&t| t < hi)?, hi), hi)
        } else {
            ((lo, breaks.iter().copied().find(|&t| t > lo)?), lo)
        };
        let h = band.1 - band.0;
        if !(h > 0.0 && h.is_finite()) {
            return None;
        }
        let slope = if high { -1.0 / h } else { 1.0 / h };
        let dom = net.domain();
        let uv = match across {
            ParamAxis::U => Extent2d::from_bounds(band.0, dom.y_min(), band.1, dom.y_max()),
            ParamAxis::V => Extent2d::from_bounds(dom.x_min(), band.0, dom.x_max(), band.1),
        }?;
        let piece = net.restrict(&uv).ok()?;
        let q = piece.degree(across);
        let pts = piece.weighted_points().unwrap_or_else(|| piece.points());
        let ws = piece.weights();
        let (rows, cols) = (pts.nrows(), pts.ncols());
        let (n_along, n_across) = match across {
            ParamAxis::U => (cols, rows),
            ParamAxis::V => (rows, cols),
        };
        if q == 0 || n_across != q + 1 {
            return None;
        }
        let index = |k: usize, j: usize| match across {
            ParamAxis::U => (j, k),
            ParamAxis::V => (k, j),
        };
        let at = |k: usize, j: usize| -> Option<([f64; 3], f64)> {
            let (i, jj) = index(k, j);
            let p = *pts.get(i, jj)?;
            let w = ws.map_or(Some(1.0), |w| w.get(i, jj).copied())?;
            (w > 0.0 && w.is_finite() && p.iter().all(|x| x.is_finite())).then_some((p, w))
        };
        let side = if high { q } else { 0 };
        // The pole: a unit weight's point where there is one, as the pin's `detect_pole`.
        let row = (0..n_along)
            .map(|k| at(k, side))
            .collect::<Option<Vec<_>>>()?;
        let (pr, wr) = row
            .iter()
            .copied()
            .find(|&(_, w)| w == 1.0)
            .or_else(|| row.first().copied())?;
        // A rational net whose side's Cartesian control points are one point bit for bit
        // (row `PF2382`, the 12-09 ruling): the surface the net represents, `(P, w)`, has
        // that point as its pole exactly, though its homogeneous points `fl(A w)` round. The
        // factor is then of `(P, w)`: the side's shifted coefficients are `(A - A) w = 0`
        // exactly, and every other stored `fl(P w)` is within its own rounding of `P w`
        // ([`fma`] gives it exactly), carried into the residual (`stored`).
        let cartesian = piece.points();
        let one_point = ws
            .and_then(|_| {
                (0..n_along)
                    .map(|k| {
                        let (i, j) = index(k, side);
                        cartesian.get(i, j).copied()
                    })
                    .collect::<Option<Vec<_>>>()
            })
            .and_then(|r| {
                let first = *r.first()?;
                r.iter().all(|&p| p == first).then_some(first)
            });
        let apex = match one_point {
            Some(a) => a,
            None => pr.map(|x| x * (1.0 / wr)),
        };
        if !apex.iter().all(|x| x.is_finite()) {
            return None;
        }
        // The largest shifted coefficient set to zero on the side (none where the side is one
        // point in the Cartesian net).
        let mut shift_res = 0.0_f64;
        for &(p, w) in &row {
            for (pc, cc) in p.into_iter().zip(apex) {
                let tol = gamma(32) * (pc.abs() + cc.abs() * w) + f64::MIN_POSITIVE;
                let miss = fma(-cc, w, pc).abs();
                if miss > tol {
                    return None;
                }
                if one_point.is_none() {
                    shift_res = shift_res.max(miss);
                }
            }
        }
        // `|P w - fl(P w)|` over the net, exact by [`fma`]: off the side, what the stored
        // homogeneous points move the factor's numerators from `(P, w)`'s (`stored_res`); over
        // the whole net, what they move the evaluated surface from it (`stored_all`).
        let (mut stored_res, mut stored_all) = (0.0_f64, 0.0_f64);
        if one_point.is_some() {
            for k in 0..n_along {
                for j in 0..=q {
                    let (i, jj) = index(k, j);
                    let (Some(p), Some((x, w))) = (cartesian.get(i, jj), at(k, j)) else {
                        return None;
                    };
                    for (pc, xc) in p.iter().zip(x) {
                        let d = fma(*pc, w, -xc).abs();
                        stored_all = stored_all.max(d);
                        if j != side {
                            stored_res = stored_res.max(d);
                        }
                    }
                }
            }
        }
        // `Q = (X - A W) / λ` along each row across, the side's coefficient set to zero (the
        // pin's `shift_and_zero_pole`), as its three coordinates of degree `q - 1`.
        let mut quotients: Vec<[Bernstein2; 3]> = Vec::with_capacity(n_along);
        for k in 0..n_along {
            let cells = (0..=q).map(|j| at(k, j)).collect::<Option<Vec<_>>>()?;
            let coordinate = |c: usize| -> Option<Bernstein2> {
                let shifted = cells
                    .iter()
                    .enumerate()
                    .map(|(j, &(p, w))| {
                        if j == side {
                            Some(0.0)
                        } else {
                            Some(fma(-*apex.get(c)?, w, *p.get(c)?))
                        }
                    })
                    .collect::<Option<Vec<_>>>()?;
                divided(shifted, high)
            };
            quotients.push([coordinate(0)?, coordinate(1)?, coordinate(2)?]);
        }
        // The leaving directions: `Q` on the side.
        let on_side = if high { q - 1 } else { 0 };
        let leaving: Vec<[f64; 3]> = quotients
            .iter()
            .map(|c| c.each_ref().map(|f| f.coefficients().get(on_side).copied()))
            .map(|c| match c {
                [Some(x), Some(y), Some(z)] => Some([x, y, z]),
                _ => None,
            })
            .collect::<Option<_>>()?;
        // The plane of the fan (the pin's `smooth_pole_boundary`): the widest pair's normal.
        let mut widest = ([0.0; 3], 0.0_f64);
        for (i, &a) in leaving.iter().enumerate() {
            for &b in leaving.iter().skip(i + 1) {
                let c = cross(a, b);
                let l = length(c);
                if l > widest.1 {
                    widest = (c, l);
                }
            }
        }
        if !(widest.1 > 0.0 && widest.1.is_finite()) {
            return None;
        }
        let n = match fan {
            Fan::About([_, _, n]) => n,
            Fan::Plane | Fan::Leaning => widest.0.map(|x| x / widest.1),
        };
        let largest = leaving.iter().map(|&v| length(v)).fold(0.0_f64, f64::max);
        let off = leaving
            .iter()
            .map(|&v| dot(v, n).abs())
            .fold(0.0_f64, f64::max);
        // a leaning fan's `n` part is zeroed below and carried in the residual (`z_res`)
        if fan == Fan::Plane && off > gamma(64) * largest + f64::MIN_POSITIVE {
            return None;
        }
        // A frame on the plane: `e1` square to `n` and to the axis `n` leans least along (the
        // given frame's for `Fan::About`).
        let [e1, e2] = if let Fan::About([e1, e2, _]) = fan {
            [e1, e2]
        } else {
            let [ax, ay, az] = n.map(f64::abs);
            let axis = if ax <= ay && ax <= az {
                [1.0, 0.0, 0.0]
            } else if ay <= az {
                [0.0, 1.0, 0.0]
            } else {
                [0.0, 0.0, 1.0]
            };
            let e1 = cross(n, axis);
            let e1 = e1.map(|x| x / length(e1));
            [e1, cross(n, e1)]
        };
        // `P_x`, `P_y` and `Z` along each row, each written in degree `q` with the weights.
        let along = |f: &Bernstein2| f.elevate(0, q).ok();
        let mut cells: Vec<Option<[f64; 3]>> = vec![None; rows * cols];
        let (mut z_res, mut size) = (0.0_f64, 0.0_f64);
        for (kk, qc) in quotients.iter().enumerate() {
            let at_j = |j: usize| -> [f64; 3] {
                qc.each_ref()
                    .map(|f| f.coefficients().get(j).copied().unwrap_or(f64::NAN))
            };
            let proj = |e: [f64; 3]| -> Vec<f64> { (0..q).map(|j| dot(at_j(j), e)).collect() };
            size = (0..q).flat_map(at_j).fold(size, |s, x| s.max(x.abs()));
            let px = along(&Bernstein2::new(0, q - 1, proj(e1)).ok()?)?;
            let py = along(&Bernstein2::new(0, q - 1, proj(e2)).ok()?)?;
            let mut qz = proj(n);
            let z = if q == 1 {
                // `Q`'s one coefficient across is the leaving direction, its `n` part dropped
                // with `Z = 0`: recorded, as the zeroed side coefficient is for `q > 1`
                z_res = qz.iter().fold(z_res, |m, c| m.max(c.abs()));
                Bernstein2::new(0, q, vec![0.0; q + 1]).ok()?
            } else {
                if let Some(c) = qz.get_mut(on_side) {
                    z_res = z_res.max(c.abs());
                    *c = 0.0;
                }
                along(&divided(qz, high)?)?
            };
            for j in 0..=q {
                let (i, jj) = index(kk, j);
                let get = |f: &Bernstein2| f.coefficients().get(j).copied();
                if let (Some(x), Some(y), Some(zz)) = (get(&px), get(&py), get(&z))
                    && let Some(cell) = cells.get_mut(i * cols + jj)
                {
                    *cell = Some([x, y, zz]);
                }
            }
        }
        let cells: Vec<[f64; 3]> = cells.into_iter().collect::<Option<_>>()?;
        // Each division by `λ` grows a carried error by at most the degree across (as
        // `Bounded::div_v1`); the projections and divisions round within `gamma(16)` of the
        // quotients' size.
        #[allow(clippy::cast_precision_loss)] // a degree, at most `MAX_DEGREE`
        let qf = q as f64;
        let first = qf * (shift_res + stored_res);
        let residual = (qf * (first + z_res) + gamma(16) * size) * (1.0 + gamma(16));
        // `P_x` and `P_y` carry no zeroed `n` coefficient (`z_res` moves `Z` alone)
        let plane_residual = (qf * first + gamma(16) * size) * (1.0 + gamma(16));
        if !residual.is_finite() {
            return None;
        }
        // With more than one span across, the band's rows are knot insertion's (at most `q`
        // insertions at the band's inner end), not the face's own.
        let inserted = if breaks.len() == 2 {
            0.0
        } else {
            let w_least = net
                .weights()
                .map_or(Some(1.0), |w| w.points().iter().copied().reduce(f64::min))?;
            if w_least.is_nan() || w_least <= 0.0 {
                return None;
            }
            insertion_gap(net, q)? / w_least * (1.0 + gamma(2))
        };
        let homogeneous = Net::new(rows, cols, cells).ok()?;
        let (ku, kv) = (
            piece.knot_vector(ParamAxis::U).clone(),
            piece.knot_vector(ParamAxis::V).clone(),
        );
        let factor = match ws {
            Some(w) => NurbsSurface::from_homogeneous(ku, kv, homogeneous, w.clone()).ok()?,
            None => NurbsSurface::new(ku, kv, homogeneous, None).ok()?,
        };
        let mut pole = Self {
            across,
            band,
            end,
            slope,
            frame: [e1, e2, n],
            factor,
            residual,
            plane_residual,
            stored: stored_all,
            spread: shift_res,
            inserted,
            moved: 0.0,
            apex,
        };
        // `n` on the surface's normal's side: `m~` on the side, at the middle of each span
        // along, the largest of them read (the pin's widest patch).
        let mut best = ([0.0; 3], 0.0_f64);
        let along_axis = match across {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let spans: Vec<f64> = pole
            .factor
            .knot_vector(along_axis)
            .breakpoints()
            .map(|(t, _)| t)
            .collect();
        let into = if high {
            Approach::Below
        } else {
            Approach::Above
        };
        for s in spans.windows(2) {
            let &[a, b] = s else { continue };
            let mid = 0.5 * (a + b);
            let (uv, side) = match across {
                ParamAxis::U => ([end, mid], [into, Approach::Above]),
                ParamAxis::V => ([mid, end], [Approach::Above, into]),
            };
            let Some(m) = pole.normal_at(uv, side) else {
                continue;
            };
            let l = length(m);
            if l > best.1 && l.is_finite() {
                best = (m, l);
            }
        }
        if best.1.is_nan() || best.1 <= 0.0 {
            return None;
        }
        let align = dot(best.0, n);
        if align.abs() < 0.5 * best.1 {
            return None;
        }
        if align < 0.0 {
            pole.flip()?;
        }
        Some(pole)
    }

    /// `n` turned, and `Z` with it: `R` is kept. `e2` and `P_y` turn too, so the frame stays
    /// right-handed (`e1 x e2 = n`): directions in the plane are read about `n`, so a
    /// left-handed frame would mirror every sector read about it (row `PF2462`, the chamfer's
    /// collapsed loft face, whose `n` is turned, read each face's sector as its complement).
    fn flip(&mut self) -> Option<()> {
        let [e1, e2, n] = self.frame;
        self.frame = [e1, e2.map(|x| -x), n.map(|x| -x)];
        let turned = self.factor.points().map(|&[x, y, z]| [x, -y, -z]);
        self.factor = self.factor.with_points(turned).ok()?;
        Some(())
    }

    /// `m~` at a point of the band, in `f64`; `None` where the factor is not evaluated there.
    #[must_use]
    pub fn normal_at(&self, uv: [f64; 2], side: [Approach; 2]) -> Option<[f64; 3]> {
        let j = self.factor.jet::<1>(uv, side).ok()?;
        let l = self.lambda(match self.across {
            ParamAxis::U => uv[0],
            ParamAxis::V => uv[1],
        });
        let (lu, lv) = match self.across {
            ParamAxis::U => (self.slope, 0.0),
            ParamAxis::V => (0.0, self.slope),
        };
        Some(self.reduced(j.point(), j.get(1, 0)?, j.get(0, 1)?, [l, lu, lv]))
    }

    /// The pole `A`: the side's one Cartesian control point where it is one bit for bit, else
    /// the pin's (a unit weight's point of the side).
    #[must_use]
    pub const fn apex(&self) -> [f64; 3] {
        self.apex
    }

    /// The direction across the side.
    #[must_use]
    pub const fn across(&self) -> ParamAxis {
        self.across
    }

    /// The band across the side: the last span before it.
    #[must_use]
    pub const fn band(&self) -> (f64, f64) {
        self.band
    }

    /// The side's parameter across.
    #[must_use]
    pub const fn end(&self) -> f64 {
        self.end
    }

    /// `λ_c`, the slope of `λ` across.
    #[must_use]
    pub const fn slope(&self) -> f64 {
        self.slope
    }

    /// The frame `[e1, e2, n]`, orthonormal and right-handed, `n` the pole's normal.
    #[must_use]
    pub const fn frame(&self) -> [[f64; 3]; 3] {
        self.frame
    }

    /// The factor `(P_x, P_y, Z)` over the band, with the surface's weights.
    #[must_use]
    pub const fn factor(&self) -> &NurbsSurface<3> {
        &self.factor
    }

    /// A bound on what the side's coefficients set to zero move the factor's numerators
    /// (module docs).
    #[must_use]
    pub const fn residual(&self) -> f64 {
        self.residual
    }

    /// How far, at most, the face (the surface evaluated from the net's stored homogeneous
    /// points) lies from the surface `M = A + λ R` the readings over boxes read, at any point of
    /// the band (module docs, row `PF2515`): the stored points' rounding where the side is one
    /// point in the Cartesian net (row `PF2382`), the side's spread `|C| / W`, and with more
    /// than one span across the insertion bound. 0 for a side one point exactly and one span
    /// across. `None` where a weight is not positive.
    ///
    /// A Euclidean distance: `stored` and `spread` are each the largest single coordinate
    /// moved (per coordinate, the numerators are a convex combination of the net's, so each
    /// moves by at most that), and a vector whose three coordinates are each within `m` is
    /// within `sqrt 3 m`, taken as `2 m`, so the numerators move by at most
    /// `2 (stored + spread)`, and the point by that over the least weight.
    #[must_use]
    pub fn face_gap(&self) -> Option<f64> {
        let numerators = 2.0 * (self.stored + self.spread);
        if numerators == 0.0 && self.inserted == 0.0 {
            return Some(self.moved);
        }
        let (w_least, _) = self.weight_range()?;
        let g = (numerators / w_least * (1.0 + gamma(4)) + self.inserted + self.moved)
            * (1.0 + gamma(3));
        g.is_finite().then_some(g)
    }

    /// The factor read about the point `apex` instead of its own pole: the surface it reads
    /// is `M` moved by `apex - A`, which leaves every reading over boxes as it is (they read
    /// `M - A = λ R`), and the face lies within [`PoleFactor::face_gap`] of the moved surface,
    /// the move's length (rounded up) added to the gap (row `PF2850`: two faces collapsed to
    /// one vertex whose poles round apart by a few ulps, read over one pole). `None` where the
    /// move is not finite.
    #[must_use]
    pub fn moved_to(&self, apex: [f64; 3]) -> Option<Self> {
        let [x, y, z] = [0, 1, 2].map(|i| {
            let (a, b) = (
                apex.get(i).copied().unwrap_or(f64::NAN),
                self.apex.get(i).copied().unwrap_or(f64::NAN),
            );
            a - b
        });
        // three squares, a sum and a root: within `gamma(4)` of the true length, and each
        // difference within an ulp of its own size
        let d = (x * x + y * y + z * z).sqrt() * (1.0 + gamma(6));
        if !d.is_finite() {
            return None;
        }
        let mut out = self.clone();
        out.apex = apex;
        out.moved += d;
        Some(out)
    }

    /// `λ` at the parameter across `c`.
    pub fn lambda<T: Ring>(&self, c: T) -> T {
        (c - T::lift(self.end)) * T::lift(self.slope)
    }

    /// Whether the band holds the box `uv` (the surface's uv), a point on the band's inner end
    /// read on the band's side.
    pub fn holds<T: Ranged>(&self, uv: [T; 2], side: [Approach; 2]) -> bool {
        let [(cu, su), (cv, sv)] = [(uv[0], side[0]), (uv[1], side[1])];
        let (c, s) = match self.across {
            ParamAxis::U => (cu, su),
            ParamAxis::V => (cv, sv),
        };
        let (lo, hi) = c.ends();
        if !(self.band.0 <= lo && hi <= self.band.1) {
            return false;
        }
        let high = self.end == self.band.1;
        // The inner end alone: the piece the side picks there.
        if lo == hi {
            if high && lo == self.band.0 {
                return s == Approach::Above;
            }
            if !high && lo == self.band.1 {
                return s == Approach::Below;
            }
        }
        true
    }

    /// The weights' least and largest control values, every weight positive (1 and 1
    /// without weights).
    fn weight_range(&self) -> Option<(f64, f64)> {
        let Some(w) = self.factor.weights() else {
            return Some((1.0, 1.0));
        };
        w.points()
            .iter()
            .copied()
            .try_fold((f64::INFINITY, 0.0_f64), |(lo, hi), x| {
                (x > 0.0 && x.is_finite()).then(|| (lo.min(x), hi.max(x)))
            })
    }

    /// `ε0`: how far, at most, the true `R` lies from `(P_x, P_y, λ Z)` at any point of the band
    /// (frame coordinates): the factor's homogeneous coefficients move by at most
    /// [`PoleFactor::residual`] (a zeroed `n` coefficient on the side enters `R_n` as such,
    /// `Z`'s own rounding times `λ <= 1`), so the rational point by at most that over the least
    /// weight. `R` is that of the surface read, `M = A + λ R` (module docs): the side's spread
    /// and the band's insertion are the face's gap from it ([`PoleFactor::face_gap`]), not
    /// part of `R`. `None` where the weights are not all positive.
    /// Returned as `(in the plane, along n)`: the plane's coordinates of `R` move by the
    /// plane's part of the residual alone (row `PF2515`).
    fn slack(&self) -> Option<(f64, f64)> {
        let (w_least, _) = self.weight_range()?;
        let e = self.residual / w_least * (1.0 + gamma(4));
        let ep = self.plane_residual / w_least * (1.0 + gamma(4));
        (e.is_finite() && ep.is_finite()).then_some((ep, e))
    }

    /// The surface over the pole's tangent plane, read over a box `uv` of the band (row
    /// `PF2382`, Reader A). With `M - A = λ R` (module docs; the face within
    /// [`PoleFactor::face_gap`] of `M`) and `R` within `ε0`
    /// ([`PoleFactor::slack`]) of `(P_x, P_y, λ Z)` in the frame, a point's offset in the
    /// plane is `λ (P + δP)` and its height over the plane `λ (λ Z + δn)`, `|δ| <= ε0`. With
    /// `ρ = λ |P + δP|` its distance from `A` in the plane, the height is
    /// `ρ² Z / |P + δP|² + ρ δn / |P + δP|`: `ratio ρ²` within `lean ρ`, `lean = ε0 / |P + δP|`.
    /// The linear part is not divided away: it is what a pole's plane tilted by rounding, or a
    /// leaning fan's part off the plane (row `PF2515`), leaves, and it does not vanish at the
    /// pole.
    /// `along` is `P` widened by `ε0`, so every point's direction in the plane is one of its.
    /// `None` where the box is not the band's
    /// ([`PoleFactor::holds`]), the factor is not enclosed there, or `|P + δP|` is not kept
    /// from zero.
    #[must_use]
    pub fn plane_reading_over(&self, uv: [Ivl; 2], side: [Approach; 2]) -> Option<PlaneReading> {
        if !self.holds(uv, side) {
            return None;
        }
        let (in_plane, along_n) = self.slack()?;
        let widen = |x: Ivl| Ivl::checked(x.lo - in_plane, x.hi + in_plane);
        // Two enclosures of the factor's point, each holding it, and so their common part
        // (row `PF2515`): the natural extension over a wide box of a net of high degree
        // (rig 1207's corner patch, degree 10 along) is far wider than the mean-value form
        // about the box's middle, which `m~` reads too ([`PoleFactor::reduced_over`]).
        let natural = self.factor.point_over(uv, side);
        let [px, py, z] = match self.factor.partials_over::<0>(uv, 0, crate::About::Middle) {
            Ok(j) => match j.get(0, 0) {
                Some(m) => {
                    let mut both = natural;
                    for (a, b) in both.iter_mut().zip(m.iter()) {
                        let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
                        // both hold the point: disjoint only if one is not finite
                        if lo <= hi {
                            *a = Ivl::new(lo, hi);
                        }
                    }
                    both
                }
                None => natural,
            },
            Err(_) => natural,
        };
        let (px, py) = (widen(px), widen(py));
        if ![px, py, z].iter().all(|x| x.is_finite()) {
            return None;
        }
        let p2 = px.sqr() + py.sqr();
        if p2.lo.is_nan() || p2.lo <= 0.0 {
            return None;
        }
        let lean = along_n / p2.lo.sqrt() * (1.0 + gamma(4));
        Some(PlaneReading {
            along: [px, py],
            ratio: z / p2,
            lean,
        })
    }

    /// `m~` enclosed over a box `uv` of the band, in the frame: `[m~ . e1, m~ . e2, m~ . n]`
    /// (module docs; row `PF2382`): `S_u x S_v = λ m~`,
    /// so on the band, where `λ > 0`, `m~` points along the surface's own normal, and on the
    /// side it is the normals' limit. Read from the true `R`, within `ε0` of
    /// `(P_x, P_y, λ Z)` ([`PoleFactor::slack`]), its partials within `ε1` of those of
    /// `(P_x, P_y, λ Z)` along each direction: the moved coefficients' differences over a
    /// knot span give the numerator's derivative within `2 p residual / L` (`p` the degree,
    /// `L` the least span), and the rational's `(N_u - R W_u) / W` adds `ε0 |W_u|`,
    /// `|W_u| <= 2 p (w_max - w_least) / L`, each part in the plane and along `n` with its own
    /// part of the residual ([`PoleFactor::slack`]). The products are formed in the frame,
    /// so `m~ . n`, a cross product's third coordinate, reads the plane's coordinates of `R`
    /// and its partials alone: a leaning fan's part along `n` moves the gradient, not the
    /// sign along `n` (row `PF2515`). It is `M`'s (module docs): the face's own normal
    /// is not read where the face lies off `M` ([`PoleFactor::face_gap`]). `None` where the
    /// box is not the band's, or the factor's partials are not enclosed there.
    #[must_use]
    pub fn reduced_over(&self, uv: [Ivl; 2], side: [Approach; 2]) -> Option<[Ivl; 3]> {
        if !self.holds(uv, side) {
            return None;
        }
        let Slack {
            e0p,
            e0,
            plane: [eup, evp],
            whole: [eu, ev],
        } = self.slacks()?;
        let j = self
            .factor
            .partials_over::<1>(uv, 0, crate::About::Middle)
            .ok()?;
        let [r, ru, rv] = [j.get(0, 0)?, j.get(1, 0)?, j.get(0, 1)?];
        let c = match self.across {
            ParamAxis::U => uv[0],
            ParamAxis::V => uv[1],
        };
        let l = self.lambda(c);
        let (lu, lv) = match self.across {
            ParamAxis::U => (Ivl::from(self.slope), Ivl::from(0.0)),
            ParamAxis::V => (Ivl::from(0.0), Ivl::from(self.slope)),
        };
        let pm = |x: Ivl, e: f64| Ivl::checked(x.lo - e, x.hi + e);
        // `(P_x, P_y, λ Z)` and its partials, each widened by what the true `R` may differ
        // (the error is not a multiple of `λ` in the `n` part, so `R` is formed here and the
        // shared `m~` of [`PoleFactor::reduced`] applied to it)
        let big = [pm(r[0], e0p), pm(r[1], e0p), pm(l * r[2], e0)];
        let bu = [
            pm(ru[0], eup),
            pm(ru[1], eup),
            pm(l * ru[2] + lu * r[2], eu),
        ];
        let bv = [
            pm(rv[0], evp),
            pm(rv[1], evp),
            pm(l * rv[2] + lv * r[2], ev),
        ];
        // in the frame (orthonormal, right-handed: a cross product's frame coordinates are
        // those of the frame coordinates' cross product)
        let m = combine(&[
            (l, cross(bu, bv)),
            (lv, cross(bu, big)),
            (lu, cross(big, bv)),
        ]);
        m.iter().all(|x| x.is_finite()).then_some(m)
    }

    /// `|P|² + (λ / λ_c) P . P_c` enclosed over a box `uv` of the band (row `PF2643`): the
    /// plane distance from the pole `ρ = λ |P|` grows with `λ` (away from the side) where it
    /// is positive, since `dρ²/dλ = 2 λ (|P|² + (λ / λ_c) P . P_c)`. `P` and `P_c` (the plane
    /// part of `R` and its partial across) are widened by their slack
    /// ([`PoleFactor::slack`]). `None` where the box is not the band's, or the factor's
    /// partials are not enclosed there.
    #[must_use]
    pub fn radial_over(&self, uv: [Ivl; 2], side: [Approach; 2]) -> Option<Ivl> {
        if !self.holds(uv, side) || self.slope == 0.0 {
            return None;
        }
        let Slack {
            e0p,
            plane: [eup, evp],
            ..
        } = self.slacks()?;
        let j = self
            .factor
            .partials_over::<1>(uv, 0, crate::About::Middle)
            .ok()?;
        let (r, rc, ec, c) = match self.across {
            ParamAxis::U => (j.get(0, 0)?, j.get(1, 0)?, eup, uv[0]),
            ParamAxis::V => (j.get(0, 0)?, j.get(0, 1)?, evp, uv[1]),
        };
        let pm = |x: Ivl, e: f64| Ivl::checked(x.lo - e, x.hi + e);
        let (px, py) = (pm(r[0], e0p), pm(r[1], e0p));
        let (cx, cy) = (pm(rc[0], ec), pm(rc[1], ec));
        // λ / λ_c = c - end
        let k = c - Ivl::from(self.end);
        let v = px.sqr() + py.sqr() + k * (px * cx + py * cy);
        v.is_finite().then_some(v)
    }

    /// `P + (λ / λ_c) P_c` enclosed over a box `uv` of the band, in the frame's `e1`, `e2` (row
    /// `PF2998`): along each along line the plane offset is `λ P`, whose partial across is
    /// `λ_c (P + (λ / λ_c) P_c)`, so this is the direction of the along line's projection to
    /// the plane, up to `λ_c`'s sign ([`PoleFactor::radial_over`] is its dot product with `P`).
    /// `P` and `P_c` are widened by their slack ([`PoleFactor::slack`]). `None` where the box is
    /// not the band's, or the factor's partials are not enclosed there.
    #[must_use]
    pub fn line_tangent_over(&self, uv: [Ivl; 2], side: [Approach; 2]) -> Option<[Ivl; 2]> {
        if !self.holds(uv, side) || self.slope == 0.0 {
            return None;
        }
        let Slack {
            e0p,
            plane: [eup, evp],
            ..
        } = self.slacks()?;
        let j = self
            .factor
            .partials_over::<1>(uv, 0, crate::About::Middle)
            .ok()?;
        let (r, rc, ec, c) = match self.across {
            ParamAxis::U => (j.get(0, 0)?, j.get(1, 0)?, eup, uv[0]),
            ParamAxis::V => (j.get(0, 0)?, j.get(0, 1)?, evp, uv[1]),
        };
        let pm = |x: Ivl, e: f64| Ivl::checked(x.lo - e, x.hi + e);
        let k = c - Ivl::from(self.end);
        let q = [
            pm(r[0], e0p) + k * pm(rc[0], ec),
            pm(r[1], e0p) + k * pm(rc[1], ec),
        ];
        q.iter().all(|x| x.is_finite()).then_some(q)
    }

    /// [`PoleFactor::slack`] and the partials' slack along `u` and `v`
    /// ([`PoleFactor::reduced_over`]): the moved coefficients' differences over a knot span
    /// give the numerator's derivative within `2 p residual / L` (`p` the degree, `L` the
    /// least span), and the rational's `(N_u - R W_u) / W` adds `ε0 |W_u|`,
    /// `|W_u| <= 2 p (w_max - w_least) / L`, each in the plane and along `n` with its own part
    /// of the residual.
    fn slacks(&self) -> Option<Slack> {
        let (e0p, e0) = self.slack()?;
        let (w_least, w_most) = self.weight_range()?;
        let grow = |axis: ParamAxis, residual: f64, e0: f64| -> Option<f64> {
            let kv = self.factor.knot_vector(axis);
            let breaks: Vec<f64> = kv.breakpoints().map(|(t, _)| t).collect();
            let least = breaks
                .windows(2)
                .map(|w| match w {
                    [a, b] => b - a,
                    _ => f64::INFINITY,
                })
                .fold(f64::INFINITY, f64::min);
            #[allow(clippy::cast_precision_loss)] // a degree, at most `MAX_DEGREE`
            let p = self.factor.degree(axis) as f64;
            let e1 = (2.0 * p * residual / least + e0 * 2.0 * p * (w_most - w_least) / least)
                / w_least
                * (1.0 + gamma(8));
            (e1.is_finite() && least > 0.0).then_some(e1)
        };
        Some(Slack {
            e0p,
            e0,
            plane: [
                grow(ParamAxis::U, self.plane_residual, e0p)?,
                grow(ParamAxis::V, self.plane_residual, e0p)?,
            ],
            whole: [
                grow(ParamAxis::U, self.residual, e0)?,
                grow(ParamAxis::V, self.residual, e0)?,
            ],
        })
    }

    /// `m~` over a box `uv` of the band one of whose corners lies on the side, at `along` (the
    /// box's least or greatest parameter along the side), read about that corner (row
    /// `PF2515`).
    ///
    /// Where the leaving directions stop turning at an end of the side (a corner patch whose
    /// side ends tangent to the edges leaving the pole there: rig 1207's F10), `R_t`, the
    /// partial along the side, vanishes at that corner but for the fit's error, and with it
    /// `m~`: a mean-value form about the box's middle cannot keep `m~ . n` from zero there,
    /// however narrow the box. Here `R_t` is expanded about the corner instead. With `t` the
    /// parameter along and `c` the one across, `λ_t = 0`, so `m~ = ± R_t x W`,
    /// `W = λ R_c + λ_c R` (`+` across `v`, `-` across `u`: the products of
    /// [`PoleFactor::reduced`] grouped). About the corner `(t_e, c_e)`, by the integral form
    /// along `t` and then along `c` on the box's edge `t = t_e`,
    /// `R_t = g_0 + α g_1 + β g_2`: `g_0 = R_t(t_e, c_e)` widened by `R_t`'s slack (the true
    /// `R`'s partial against the factor's, [`PoleFactor::reduced_over`]), `g_1 = σ_t R_tt`,
    /// `g_2 = σ_c R_tc` each in its enclosure over the box, `α = |t - t_e|`,
    /// `β = |c - c_e|` and `σ` the signs of `t - t_e` and `c - c_e` over the box. So
    /// `m~ = m_0 + α m_1 + β m_2`, `m_i = ± g_i x W` ([`CornerTerms`]), which is exact at the
    /// corner itself, where `R_t` is smallest: no width is traded.
    ///
    /// `R`'s `n` part is `λ Z`: `R_t . n = λ Z_t`, `R_tt . n = λ Z_tt`,
    /// `R_tc . n = λ Z_tc + λ_c Z_t`. The partials are read with the surface `C^1` across any
    /// knot line inside the box (the integral form needs `R_t` continuous). `None` where the
    /// box is not the band's, does not reach the side, `along` is not one of its ends along,
    /// or a partial is not enclosed.
    #[must_use]
    pub fn reduced_about_corner(
        &self,
        uv: [Ivl; 2],
        side: [Approach; 2],
        along: f64,
    ) -> Option<CornerTerms> {
        if !self.holds(uv, side) {
            return None;
        }
        let Slack {
            e0p,
            e0,
            plane: [eup, evp],
            whole: [eu, ev],
        } = self.slacks()?;
        // `t` along, `c` across; the jet's indices of `R_t`, `R_tt`, `R_tc` and `R_c`
        let (t_box, c_box, it, itt, itc, ic, (etp, et), (ecp, ec), turn) = match self.across {
            ParamAxis::V => (
                uv[0],
                uv[1],
                (1, 0),
                (2, 0),
                (1, 1),
                (0, 1),
                (eup, eu),
                (evp, ev),
                1.0,
            ),
            ParamAxis::U => (
                uv[1],
                uv[0],
                (0, 1),
                (0, 2),
                (1, 1),
                (1, 0),
                (evp, ev),
                (eup, eu),
                -1.0,
            ),
        };
        let sigma_t = if along == t_box.lo {
            1.0
        } else if along == t_box.hi {
            -1.0
        } else {
            return None;
        };
        let high = self.end == self.band.1;
        let c_end = if high { c_box.hi } else { c_box.lo };
        if c_end != self.end {
            return None;
        }
        let sigma_c = if high { -1.0 } else { 1.0 };
        let corner = match self.across {
            ParamAxis::V => [Ivl::from(along), Ivl::from(self.end)],
            ParamAxis::U => [Ivl::from(self.end), Ivl::from(along)],
        };
        let jc = self
            .factor
            .partials_over::<1>(corner, 0, crate::About::Middle)
            .ok()?;
        let j = self
            .factor
            .partials_over::<2>(uv, 1, crate::About::Middle)
            .ok()?;
        let rt0 = jc.get(it.0, it.1)?;
        let [r, rc, rtt, rtc, rt] = [
            j.get(0, 0)?,
            j.get(ic.0, ic.1)?,
            j.get(itt.0, itt.1)?,
            j.get(itc.0, itc.1)?,
            j.get(it.0, it.1)?,
        ];
        let l = self.lambda(c_box);
        let l0 = self.lambda(Ivl::from(self.end));
        let lc = Ivl::from(self.slope);
        let pm = |x: Ivl, e: f64| Ivl::checked(x.lo - e, x.hi + e);
        let st = Ivl::from(sigma_t);
        let sc = Ivl::from(sigma_c);
        let g0 = [pm(rt0[0], etp), pm(rt0[1], etp), pm(l0 * rt0[2], et)];
        let g1 = [st * rtt[0], st * rtt[1], st * (l * rtt[2])];
        let g2 = [sc * rtc[0], sc * rtc[1], sc * (l * rtc[2] + lc * rt[2])];
        let big = [pm(r[0], e0p), pm(r[1], e0p), pm(l * r[2], e0)];
        let bc = [
            pm(rc[0], ecp),
            pm(rc[1], ecp),
            pm(l * rc[2] + lc * r[2], ec),
        ];
        let w = combine(&[(l, bc), (lc, big)]);
        let t = Ivl::from(turn);
        let terms = [g0, g1, g2].map(|g| cross(g, w).map(|x| t * x));
        let weights = [
            Ivl::new(0.0, (t_box.hi - t_box.lo).abs()),
            Ivl::new(0.0, (c_box.hi - c_box.lo).abs()),
        ];
        (terms.iter().flatten().all(|x| x.is_finite()) && weights.iter().all(|x| x.is_finite()))
            .then_some(CornerTerms { terms, weights })
    }

    /// `x e1 + y e2 + z n`.
    pub fn world<T: Ring>(&self, [x, y, z]: [T; 3]) -> [T; 3] {
        let [e1, e2, n] = self.frame.map(|e| e.map(T::lift));
        combine(&[(x, e1), (y, e2), (z, n)])
    }

    /// `m~ = λ R_u x R_v + λ_v R_u x R + λ_u R x R_v` from the factor's `(P_x, P_y, Z)` and its
    /// partials and `[λ, λ_u, λ_v]`, in any ring (module docs).
    pub fn reduced<T: Ring>(
        &self,
        [rx, ry, rz]: [T; 3],
        [ux, uy, uz]: [T; 3],
        [vx, vy, vz]: [T; 3],
        [l, lu, lv]: [T; 3],
    ) -> [T; 3] {
        self.reduced_of(
            [rx, ry, l * rz],
            [ux, uy, l * uz + lu * rz],
            [vx, vy, l * vz + lv * rz],
            [l, lu, lv],
        )
    }

    /// `m~` from `R` and its partials in the frame (`[R . e1, R . e2, R . n]`), in the world
    /// ([`PoleFactor::reduced`]; [`PoleFactor::reduced_over`] forms the same products in the
    /// frame).
    fn reduced_of<T: Ring>(
        &self,
        r: [T; 3],
        ru: [T; 3],
        rv: [T; 3],
        [l, lu, lv]: [T; 3],
    ) -> [T; 3] {
        let big = self.world(r);
        let bu = self.world(ru);
        let bv = self.world(rv);
        let a = cross(bu, bv);
        let b = cross(bu, big);
        let c = cross(big, bv);
        combine(&[(l, a), (lv, b), (lu, c)])
    }
}

#[cfg(test)]
pub(crate) mod tests;
