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
//! `R` is held in the frame `(e1, e2, n)`: `R = e1 P_x + e2 P_y + n λ Z`, its component along
//! `n` zero on the side and so divided by `λ` once more (the pin's rotation into the tangent
//! frame). The coefficients on the side that are set to zero before each division are within
//! the pin's tolerances of zero; [`PoleFactor::residual`] bounds what that, carried through
//! the divisions, moves the factor's numerators, as the pin carries it in its forms' errors.
//!
//! A rational net whose side is one point in its Cartesian control points, bit for bit, but
//! whose stored homogeneous points `fl(A w)` round (a general `A` times a weight such as
//! `1/sqrt 2` needs up to 106 bits) is an exact pole of the surface `(P, w)` the net
//! represents: its factor is of that surface, the side's shifted coefficients zero exactly,
//! every other stored `fl(P w)` within its own rounding of `P w` (exact by `fma`) carried in
//! the residual, and [`PoleFactor::stored_gap`] bounds how far the surface evaluated from the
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
    /// The side's control points are one point exactly (no shifted coefficient set to zero:
    /// the homogeneous ones are `A w` exactly, or the Cartesian ones are `A` bit for bit and
    /// the factor is of the surface `(P, w)`, row `PF2382`'s 12-09 ruling): `S - A = λ R`
    /// holds with `R` within [`PoleFactor::residual`] of the factor, so the readings over
    /// boxes ([`PoleFactor::plane_reading_over`], [`PoleFactor::reduced_over`]) are given for
    /// these poles only.
    exact: bool,
    /// `max |P w - fl(P w)|` over the net where the side is one point in the Cartesian net
    /// (the factor is then of `(P, w)`), 0 otherwise: what the stored homogeneous points move
    /// each numerator of the surface evaluated from them ([`PoleFactor::stored_gap`]).
    stored: f64,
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
/// (the convex hull). What is returned is that numerator; [`PoleFactor::stored_gap`]
/// divides by the factor's least weight. `None` where a coefficient is not finite.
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
        let mut out = Vec::new();
        for across in [ParamAxis::U, ParamAxis::V] {
            for high in [false, true] {
                if let Some(p) = PoleFactor::at(self, across, high) {
                    out.push(p);
                }
            }
        }
        out
    }
}

impl PoleFactor {
    /// The pole on the side of `net` at the `high` or low end of `across`, if that side is one
    /// point and smooth.
    #[allow(clippy::too_many_lines)]
    fn at(net: &NurbsSurface<3>, across: ParamAxis, high: bool) -> Option<Self> {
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
        let n = widest.0.map(|x| x / widest.1);
        let largest = leaving.iter().map(|&v| length(v)).fold(0.0_f64, f64::max);
        let off = leaving
            .iter()
            .map(|&v| dot(v, n).abs())
            .fold(0.0_f64, f64::max);
        if off > gamma(64) * largest + f64::MIN_POSITIVE {
            return None;
        }
        // A frame on the plane: `e1` square to `n` and to the axis `n` leans least along.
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
        let e2 = cross(n, e1);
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
        if !residual.is_finite() {
            return None;
        }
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
            // one span across: `restrict` then copies the net, so the factor is of the face's
            // own control points, not of rows recomputed by knot insertion
            exact: shift_res == 0.0 && breaks.len() == 2,
            stored: stored_all,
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

    /// How far, at most, the surface evaluated from the net's stored homogeneous points lies
    /// from the surface `(P, w)` the factor is of, at any point: 0 unless the side is one
    /// point in the Cartesian net and the stored `fl(A w)` round (row `PF2382`; a numerator
    /// moved by at most `max |P w - fl(P w)|` moves the point by that over the least weight).
    /// `None` where a weight is not positive.
    #[must_use]
    pub fn stored_gap(&self) -> Option<f64> {
        if self.stored == 0.0 {
            return Some(0.0);
        }
        let (w_least, _) = self.weight_range()?;
        let g = self.stored / w_least * (1.0 + gamma(4));
        g.is_finite().then_some(g)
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
    /// weight. `None` where the pole is not exact or the weights are not all positive.
    fn slack(&self) -> Option<f64> {
        if !self.exact {
            return None;
        }
        let (w_least, _) = self.weight_range()?;
        let e = self.residual / w_least * (1.0 + gamma(4));
        e.is_finite().then_some(e)
    }

    /// The surface over the pole's tangent plane, read over a box `uv` of the band (row
    /// `PF2382`, Reader A). With `S - A = λ R` exactly (an exact pole) and `R` within `ε0`
    /// ([`PoleFactor::slack`]) of `(P_x, P_y, λ Z)` in the frame, a point's offset in the
    /// plane is `λ (P + δP)` and its height over the plane `λ (λ Z + δn)`, `|δ| <= ε0`. With
    /// `ρ = λ |P + δP|` its distance from `A` in the plane, the height is
    /// `ρ² Z / |P + δP|² + ρ δn / |P + δP|`: `ratio ρ²` within `lean ρ`, `lean = ε0 / |P + δP|`.
    /// The linear part is not divided away: it is what a pole's plane tilted by rounding, or a
    /// side coefficient zeroed to its tolerance, leaves, and it does not vanish at the pole.
    /// Exact poles are those whose side row is one point exactly and whose surface has one
    /// span across (the factor is then of the face's own control points).
    /// `along` is `P` widened by `ε0`, so every point's direction in the plane is one of its.
    /// `None` where the pole is not exact, the box is not the band's
    /// ([`PoleFactor::holds`]), the factor is not enclosed there, or `|P + δP|` is not kept
    /// from zero.
    #[must_use]
    pub fn plane_reading_over(&self, uv: [Ivl; 2], side: [Approach; 2]) -> Option<PlaneReading> {
        if !self.holds(uv, side) {
            return None;
        }
        let slack = self.slack()?;
        let widen = |x: Ivl| Ivl::checked(x.lo - slack, x.hi + slack);
        let [px, py, z] = self.factor.point_over(uv, side);
        let (px, py) = (widen(px), widen(py));
        if ![px, py, z].iter().all(|x| x.is_finite()) {
            return None;
        }
        let p2 = px.sqr() + py.sqr();
        if p2.lo.is_nan() || p2.lo <= 0.0 {
            return None;
        }
        let lean = slack / p2.lo.sqrt() * (1.0 + gamma(4));
        Some(PlaneReading {
            along: [px, py],
            ratio: z / p2,
            lean,
        })
    }

    /// `m~` enclosed over a box `uv` of the band (module docs; row `PF2382`): `S_u x S_v = λ m~`,
    /// so on the band, where `λ > 0`, `m~` points along the surface's own normal, and on the
    /// side it is the normals' limit. Read from the true `R`, within `ε0` of
    /// `(P_x, P_y, λ Z)` ([`PoleFactor::slack`]), its partials within `ε1` of those of
    /// `(P_x, P_y, λ Z)` along each direction: the moved coefficients' differences over a
    /// knot span give the numerator's derivative within `2 p residual / L` (`p` the degree,
    /// `L` the least span), and the rational's `(N_u - R W_u) / W` adds `ε0 |W_u|`,
    /// `|W_u| <= 2 p (w_max - w_least) / L`. `None` where the pole is not exact, the box is
    /// not the band's, or the factor's partials are not enclosed there.
    #[must_use]
    pub fn reduced_over(&self, uv: [Ivl; 2], side: [Approach; 2]) -> Option<[Ivl; 3]> {
        if !self.holds(uv, side) {
            return None;
        }
        let e0 = self.slack()?;
        let (w_least, w_most) = self.weight_range()?;
        let grow = |axis: ParamAxis| -> Option<f64> {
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
            let e1 = (2.0 * p * self.residual / least + e0 * 2.0 * p * (w_most - w_least) / least)
                / w_least
                * (1.0 + gamma(8));
            (e1.is_finite() && least > 0.0).then_some(e1)
        };
        let (eu, ev) = (grow(ParamAxis::U)?, grow(ParamAxis::V)?);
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
        let big = [pm(r[0], e0), pm(r[1], e0), pm(l * r[2], e0)];
        let bu = [pm(ru[0], eu), pm(ru[1], eu), pm(l * ru[2] + lu * r[2], eu)];
        let bv = [pm(rv[0], ev), pm(rv[1], ev), pm(l * rv[2] + lv * r[2], ev)];
        let m = self.reduced_of(big, bu, bv, [l, lu, lv]);
        m.iter().all(|x| x.is_finite()).then_some(m)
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

    /// `m~` from `R` and its partials in the frame (`[R . e1, R . e2, R . n]`), the one form
    /// [`PoleFactor::reduced`] and [`PoleFactor::reduced_over`] share.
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
