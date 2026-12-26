// Written for solidcorex. Apache-2.0.
// After solidcore at ba1011fe0d: `solidcore-kernel/src/offset/construction/sheets.rs`
// (`seam_normals_within`, `patches_meet`, `normals_align`, `joint_pairs` for the seam,
// `factored_reduced_normal`, `reduced_normal`, `detect_pole`, `shift_and_zero_pole`,
// `PoleSide`'s maps to `V1`).
// Upstream record (verbatim from the first): Offset-sheet construction for B-spline faces:
// certified offset nets and their regularity.
// Changes: the patches are the surface's `bernstein_patches` (boxes paired along the seam by
// their extent), the pole's side mapped onto `v = 1` by `Poly3`'s own `transpose_uv`/`flip_v`;
// a net whose normals' products pass the Bernstein degree bound is answered not proved
// before any is formed.

//! Whether the normals of a surface either side of its seam agree closely enough for its
//! offset to close there (row `PF3567`; the pin's `seam_normals_within`).
//!
//! A surface closed on itself along `axis` (its first row of control points its last) has an
//! offset by `d` that closes there too, to within `|d| |n_lo - n_hi|` at each point of the
//! seam, `n_lo` and `n_hi` the unit normals of the two sides. [`NurbsSurface::seam_normals_within`]
//! proves that bound below `tol / 2` everywhere along the seam, without samples: for each pair
//! of Bezier patches meeting across the seam, the reduced normals `el`, `er` restricted to
//! the seam edge (polynomials along it) satisfy `el . er > 0` and
//! `|el x er| <= s |el| |er|` with `s = tol / (2 sqrt 2 |d|)` (which bounds the chord
//! `|n_lo - n_hi| <= sqrt 2 s` for an angle under a right one), proved on the Bernstein
//! coefficients and by halving the edge (at most [`MAX_JOINT_PIECES`] pieces); a piece whose
//! end shows the bound broken is a crease, and no halving proves it.
//!
//! **Beside a pole** the reduced normal vanishes on the collapsed side, so a patch with one
//! side collapsed to one point reads the normal with that side's linear factor divided out. The
//! side is a clamped end of the net whose control points are all the same point `P`, each stored
//! product `w P` as that point rounds to it, so what is zeroed below is the rounding of `w P`
//! alone. The pin's
//! `detect_pole` takes a side to `gamma(32)`: the factored normals of a side only that near a
//! point are another surface's, and may agree over a crease (review 1274B). Such a side is read
//! by the plain normal, which nearly vanishes there and proves nothing it should not. Beside
//! a pole: the side moved onto `v = 1`, the net shifted by the
//! pole (`X - A w`, the side zeroed) and divided by `l = 1 - v` exactly, `Q`;
//! `m~ = l Q_u x Q_v - Q_u x Q` (with the weight's terms when rational), a positive multiple
//! of the normal inside the patch whose value on the side is the normals' limit there.
//!
//! **Rounding.** Each form is a few dozen operations on the normals' coefficients, every
//! coefficient a weighted mean of products: `gamma(64)` of `2 M`, `3 M` and `9 M^2` (`M` the
//! product of the two normals' largest coefficients) bound the cross product's, the dot's and
//! `|el|^2 |er|^2`'s, as the pin bounds them.
//!
//! | solidcore at the pin (`sheets.rs`) | here |
//! |---|---|
//! | `seam_normals_within(s, along_u, d, tol)` | [`NurbsSurface::seam_normals_within`] (`along_u` is [`ParamAxis::U`]) |
//! | `patches_meet`, `joint_pairs(ps, along_u, last, 0)` | `pairs`, `edges` |
//! | `normals_align`, `MAX_JOINT_PIECES` | `normals_align`, [`MAX_JOINT_PIECES`] |
//! | `factored_reduced_normal`, `reduced_normal` | `normal` |
//! | `detect_pole` | `poles`, `pole` (the net's own, exact) |
//! | `shift_and_zero_pole`, `PoleSide::{to_v1_*, unmap_v1_vec, normal_sign}` | `factored` |

use scx_algo::bernstein::{Bernstein2, Bernstein3, MAX_DEGREE, Poly3};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_nurbs::Approach;

use crate::{BernsteinForm, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// The most pieces a seam edge's normals are halved into before the seam is not proved
/// (the pin's `MAX_JOINT_PIECES`).
pub const MAX_JOINT_PIECES: usize = 256;

/// `x > 0` (false for NaN).
fn positive(x: f64) -> bool {
    x > 0.0
}

/// An algebra step the degree check before it makes infallible.
fn defect(_: scx_num::NumError) -> NurbsSurfaceError {
    NurbsSurfaceError::Defect {
        why: "a seam normal's product past the degree checked before it",
    }
}

impl NurbsSurface<3> {
    /// Whether the unit normals along the surface's two boundary edges across `axis` (at the
    /// low and the high end of its domain along `axis`) stay close enough for an offset by
    /// `d` to leave the seam between them within `tol / 2` everywhere along it,
    /// `|d| |n_lo - n_hi| <= tol / 2`, proved patch pair by patch pair ([module](self)). `true`
    /// when `d` is 0; `false` for `d` not finite, `tol` not above 0, a crease, or a bound not
    /// proved within [`MAX_JOINT_PIECES`] pieces of an edge. It does not ask whether the two
    /// edges are one: the caller knows the net closes there.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::bernstein_patches`].
    pub fn seam_normals_within(&self, axis: ParamAxis, d: f64, tol: f64) -> Result<bool> {
        if d == 0.0 && positive(tol) {
            return Ok(true);
        }
        let Some(s) = self.largest_sine(d, tol) else {
            return Ok(false);
        };
        let patches = self.bernstein_patches()?;
        let poles = self.poles();
        for (lo, hi) in pairs(&patches, axis) {
            let (el, er) = edges(&normal(hi, &poles)?, &normal(lo, &poles)?, axis);
            if !normals_align(el, er, axis, s)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether the unit normals of the surface's two sides at its interior knot line `knot`
    /// of `axis` stay close enough for its offset by `d` to stay joined there within
    /// `tol / 2`, `|d| |n_below - n_above| <= tol / 2`, over the whole span of the line that
    /// holds `at`, the other parameter: [`NurbsSurface::seam_normals_within`]'s proof on the
    /// two patches that meet there (row PF6129). `false` where it is not proved and where
    /// `knot` is no interior knot of the surface.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::bernstein_over`].
    pub fn line_normals_within(
        &self,
        axis: ParamAxis,
        knot: f64,
        at: f64,
        d: f64,
        tol: f64,
    ) -> Result<bool> {
        let Some(s) = self.largest_sine(d, tol) else {
            return Ok(false);
        };
        let other = match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let (ks, along) = (self.knots(axis), self.knots(other));
        let Ok(k) = self.knot_vector(other).span(at, Approach::Above) else {
            return Ok(false);
        };
        let first = ks.partition_point(|&q| q < knot);
        let (below, above) = (
            first.checked_sub(1).and_then(|i| ks.get(i)),
            ks.get(ks.partition_point(|&q| q <= knot)),
        );
        let (Some(&below), Some(&above), Some(&a), Some(&b)) =
            (below, above, along.get(k), along.get(k + 1))
        else {
            return Ok(false);
        };
        if ks.get(first) != Some(&knot) {
            return Ok(false);
        }
        let over = |lo: f64, hi: f64| match axis {
            ParamAxis::U => Extent2d::from_bounds(lo, a, hi, b),
            ParamAxis::V => Extent2d::from_bounds(a, lo, b, hi),
        };
        let (Some(below), Some(above)) = (over(below, knot), over(knot, above)) else {
            return Ok(false);
        };
        let below = (below, self.bernstein_over(&below)?);
        let above = (above, self.bernstein_over(&above)?);
        let poles = self.poles();
        let (el, er) = edges(&normal(&below, &poles)?, &normal(&above, &poles)?, axis);
        normals_align(el, er, axis, s)
    }

    /// The largest sine of the angle between two sides' normals for which an offset by `d`
    /// stays joined within `tol / 2` ([module](self)'s `s`); `None` for `d` 0 or not finite,
    /// `tol` not above 0, or a net past the degree the normals' products are formed at: a
    /// rational patch's normal is of degree `3 p - 1` and `|el|^2 |er|^2` of four times that.
    fn largest_sine(&self, d: f64, tol: f64) -> Option<f64> {
        let s = tol / (2.0 * core::f64::consts::SQRT_2 * d.abs());
        let most = self.degree(ParamAxis::U).max(self.degree(ParamAxis::V));
        (d.is_finite()
            && positive(tol)
            && s.is_finite()
            && positive(s)
            && 4 * (3 * most).saturating_sub(1) <= MAX_DEGREE)
            .then_some(s)
    }

    /// The sides of the net that are one point: clamped ends whose control points are all the
    /// same, each homogeneous point stored there the rounded product of that point and its weight.
    /// The patches are cut from the stored products, and a net made of products
    /// ([`NurbsSurface::from_homogeneous`]) may hold rows whose quotients round to one point and
    /// that no one point gives: what they differ by is the surface's own. Each with the parameter
    /// of its end.
    fn poles(&self) -> Vec<Pole> {
        let net = self.points();
        let (last_u, last_v) = (net.nrows().saturating_sub(1), net.ncols().saturating_sub(1));
        [Side::U0, Side::U1, Side::V0, Side::V1]
            .into_iter()
            .filter_map(|side| {
                let (axis, across) = match side {
                    Side::U0 | Side::U1 => (ParamAxis::U, last_v),
                    Side::V0 | Side::V1 => (ParamAxis::V, last_u),
                };
                let knots = self.knot_vector(axis);
                let (first, last) = knots.ends();
                let (at, end) = match side {
                    Side::U0 | Side::V0 => (0, first),
                    Side::U1 => (last_u, last),
                    Side::V1 => (last_v, last),
                };
                let point = |k: usize| match axis {
                    ParamAxis::U => net.get(at, k),
                    ParamAxis::V => net.get(k, at),
                };
                let apex = *point(0)?;
                let stored = |k: usize| {
                    let (i, j) = match axis {
                        ParamAxis::U => (at, k),
                        ParamAxis::V => (k, at),
                    };
                    let Some((products, weights)) = self.weighted_points().zip(self.weights())
                    else {
                        return true;
                    };
                    products
                        .get(i, j)
                        .zip(weights.get(i, j))
                        .is_some_and(|(x, &w)| *x == apex.map(|c| w * c))
                };
                let one = knots.is_clamped()
                    && (0..=across).all(|k| point(k) == Some(&apex) && stored(k));
                one.then_some(Pole { side, end, apex })
            })
            .collect()
    }
}

/// A side of a net that is one point ([`NurbsSurface::poles`]).
#[derive(Debug, Clone, Copy)]
struct Pole {
    side: Side,
    /// The parameter of the net's end there.
    end: f64,
    apex: [f64; 3],
}

/// A Bezier patch of the surface with its extent.
type Piece = (Extent2d, BernsteinForm<3>);

/// The patches either side of the seam across `axis`, paired by their extent along the
/// seam: the one at the domain's low end, then the one at its high end (the pin's
/// `joint_pairs(ps, along_u, last, 0)`, the last patches before the first).
fn pairs(patches: &[Piece], axis: ParamAxis) -> Vec<(&Piece, &Piece)> {
    let across = |b: &Extent2d| match axis {
        ParamAxis::U => (b.x_min(), b.x_max()),
        ParamAxis::V => (b.y_min(), b.y_max()),
    };
    let along = |b: &Extent2d| match axis {
        ParamAxis::U => (b.y_min(), b.y_max()),
        ParamAxis::V => (b.x_min(), b.x_max()),
    };
    let first = patches
        .iter()
        .map(|(b, _)| across(b).0)
        .fold(f64::INFINITY, f64::min);
    let last = patches
        .iter()
        .map(|(b, _)| across(b).1)
        .fold(f64::NEG_INFINITY, f64::max);
    patches
        .iter()
        .filter(|(b, _)| across(b).0 == first)
        .filter_map(|lo| {
            let b = &lo.0;
            let hi = patches
                .iter()
                .find(|(c, _)| across(c).1 == last && along(c) == along(b))?;
            Some((lo, hi))
        })
        .collect()
}

/// The normals `hi` (of the patch at the high end) and `lo` restricted to the seam edge: the
/// high patch's at its end across `axis`, the low one's at its start, each constant across.
fn edges(hi: &Bernstein3, lo: &Bernstein3, axis: ParamAxis) -> (Bernstein3, Bernstein3) {
    match axis {
        ParamAxis::U => (
            hi.restrict(1.0, 1.0, 0.0, 1.0),
            lo.restrict(0.0, 0.0, 0.0, 1.0),
        ),
        ParamAxis::V => (
            hi.restrict(0.0, 1.0, 1.0, 1.0),
            lo.restrict(0.0, 1.0, 0.0, 0.0),
        ),
    }
}

/// Whether two non-vanishing normal polynomials along their edge stay aligned everywhere:
/// `el . er > 0` and `|el x er| / (|el| |er|) <= s_limit`, proved by Bernstein subdivision
/// along the edge (the pin's `normals_align`).
fn normals_align(el: Bernstein3, er: Bernstein3, axis: ParamAxis, s_limit: f64) -> Result<bool> {
    let mut stack = vec![(el, er)];
    let mut pieces = 1_usize;
    let largest = |f: &Bernstein3| {
        [&f.x, &f.y, &f.z]
            .iter()
            .map(|g| g.max_abs_coefficient())
            .fold(0.0_f64, f64::max)
    };
    while let Some((a, c)) = stack.pop() {
        let dd = a.dot(&c).map_err(defect)?;
        let x = a.cross(&c).map_err(defect)?;
        let y = a
            .dot(&a)
            .map_err(defect)?
            .mul(&c.dot(&c).map_err(defect)?)
            .map_err(defect)?;
        // every coefficient of these forms is a weighted mean of products of the normals'
        // coefficients (the Bernstein product's weights sum to 1): at most 2 M for a
        // component of the cross product, 3 M for the dot and 9 M^2 for Y, with M the product
        // of the two normals' largest coefficients; each is formed in a few dozen operations
        // and the splits are convex combinations: gamma(64) of that bounds their rounding
        let m = largest(&a) * largest(&c);
        let (rc, rd, ry) = (
            gamma(64) * 2.0 * m,
            gamma(64) * 3.0 * m,
            gamma(64) * 9.0 * m * m,
        );
        // |n_L x n_R| over the piece: at most the norm of the components' largest
        // coefficients (each component within the hull of its coefficients)
        let cmax = [&x.x, &x.y, &x.z]
            .iter()
            .map(|f| {
                let c = f.max_abs_coefficient();
                c * c
            })
            .sum::<f64>()
            .sqrt();
        let floor = |v: f64| (v - ry).max(0.0).sqrt();
        if dd.min_coefficient() > rd && cmax + rc <= s_limit * floor(y.min_coefficient()) {
            continue;
        }
        // a jump at an end of the piece (its end values are coefficients): a crease, no
        // split proves it smooth
        let first = |f: &Bernstein2| f.coefficients().first().copied().unwrap_or(0.0);
        let last = |f: &Bernstein2| f.coefficients().last().copied().unwrap_or(0.0);
        let norm = |pick: &dyn Fn(&Bernstein2) -> f64| {
            [&x.x, &x.y, &x.z]
                .iter()
                .map(|f| {
                    let c = pick(f);
                    c * c
                })
                .sum::<f64>()
                .sqrt()
        };
        let creased = |dv: f64, cv: f64, yv: f64| dv <= -rd || cv - rc > s_limit * (yv + ry).sqrt();
        if creased(first(&dd), norm(&first), first(&y)) || creased(last(&dd), norm(&last), last(&y))
        {
            return Ok(false);
        }
        pieces = pieces.saturating_add(1);
        if pieces > MAX_JOINT_PIECES {
            return Ok(false);
        }
        // the edge runs across the other parameter: halve it along that one
        let halves = |f: &Bernstein3| {
            let sp = |g: &Bernstein2| match axis {
                ParamAxis::U => g.split_v(0.5),
                ParamAxis::V => g.split_u(0.5),
            };
            let ((x0, x1), (y0, y1), (z0, z1)) = (sp(&f.x), sp(&f.y), sp(&f.z));
            (Poly3::new(x0, y0, z0), Poly3::new(x1, y1, z1))
        };
        let (a0, a1) = halves(&a);
        let (c0, c1) = halves(&c);
        stack.push((a0, c0));
        stack.push((a1, c1));
    }
    Ok(true)
}

/// A side of a Bezier patch, `[0, 1]^2`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    U0,
    U1,
    V0,
    V1,
}

impl Side {
    /// Whether mapping this side onto `v = 1` swaps the parameters.
    const fn transpose(self) -> bool {
        matches!(self, Self::U0 | Self::U1)
    }

    /// Whether mapping this side onto `v = 1` reverses the second parameter after any swap.
    const fn flip(self) -> bool {
        matches!(self, Self::U0 | Self::V0)
    }

    /// The sign the normal takes under the map onto `v = 1`.
    const fn sign(self) -> f64 {
        match self {
            Self::V1 | Self::U0 => 1.0,
            Self::V0 | Self::U1 => -1.0,
        }
    }

    /// `f` with this side moved onto `v = 1`.
    fn to_v1(self, f: &Bernstein2) -> Bernstein2 {
        let g = if self.transpose() {
            f.transpose_uv()
        } else {
            f.clone()
        };
        if self.flip() { g.flip_v() } else { g }
    }

    /// [`Side::to_v1`] of each component.
    fn to_v1_3(self, p: &Bernstein3) -> Bernstein3 {
        let g = if self.transpose() {
            p.transpose_uv()
        } else {
            p.clone()
        };
        if self.flip() { g.flip_v() } else { g }
    }

    /// The inverse of [`Side::to_v1_3`].
    fn back_3(self, p: &Bernstein3) -> Bernstein3 {
        let g = if self.flip() { p.flip_v() } else { p.clone() };
        if self.transpose() {
            g.transpose_uv()
        } else {
            g
        }
    }

    /// Whether the coefficient `(i, j)` of a patch of degrees `(du, dv)` lies on this side.
    const fn holds(self, i: usize, j: usize, du: usize, dv: usize) -> bool {
        match self {
            Self::U0 => i == 0,
            Self::U1 => i == du,
            Self::V0 => j == 0,
            Self::V1 => j == dv,
        }
    }
}

/// The patch's numerators (of `w P` when rational) as one map, and its weight.
fn parts(form: &BernsteinForm<3>) -> Result<(Bernstein3, Option<&Bernstein2>)> {
    let [x, y, z] = form.coordinates() else {
        return Err(NurbsSurfaceError::Defect {
            why: "a surface's Bernstein form without three coordinates",
        });
    };
    Ok((Poly3::new(x.clone(), y.clone(), z.clone()), form.weight()))
}

/// The patch's reduced normal `N'` (`P_u x P_v`, or `w P_u x P_v - w_v P_u x P - w_u P x P_v`
/// for a rational one), or beside a pole the factored normal `m~` ([module](self); the pin's
/// `factored_reduced_normal`).
fn normal((over, form): &Piece, poles: &[Pole]) -> Result<Bernstein3> {
    let (p, w) = parts(form)?;
    if let Some((side, apex)) = pole(over, p.x.degrees(), poles)
        && let Some(m) = factored(&p, w, side, apex)?
    {
        return Ok(m);
    }
    let (pu, pv) = (p.deriv_u(), p.deriv_v());
    let n = pu.cross(&pv).map_err(defect)?;
    match w {
        None => Ok(n),
        Some(w) => {
            let a = n.mul_each(w).map_err(defect)?;
            let b = pu
                .cross(&p)
                .map_err(defect)?
                .mul_each(&w.deriv_v())
                .map_err(defect)?;
            let c = p
                .cross(&pv)
                .map_err(defect)?
                .mul_each(&w.deriv_u())
                .map_err(defect)?;
            a.sub(&b).map_err(defect)?.sub(&c).map_err(defect)
        }
    }
}

/// The one side of the patch over `over`, of degrees `(du, dv)`, that lies on one of the net's
/// `poles`, and its point; `None` for no side or more than one.
fn pole(over: &Extent2d, (du, dv): (usize, usize), poles: &[Pole]) -> Option<(Side, [f64; 3])> {
    if du == 0 || dv == 0 {
        return None;
    }
    let mut on = poles.iter().filter(|p| {
        let end = match p.side {
            Side::U0 => over.x_min(),
            Side::U1 => over.x_max(),
            Side::V0 => over.y_min(),
            Side::V1 => over.y_max(),
        };
        end == p.end
    });
    let found = on.next()?;
    on.next().is_none().then_some((found.side, found.apex))
}

/// The factored normal `m~` of a patch whose `side` is the point `apex` ([module](self); the
/// pin's `shift_and_zero_pole` and the factored branch of `factored_reduced_normal`); `None`
/// where the shifted net does not divide by `1 - v` exactly (the plain normal is read then,
/// as the pin reads it).
fn factored(
    p: &Bernstein3,
    w: Option<&Bernstein2>,
    side: Side,
    apex: [f64; 3],
) -> Result<Option<Bernstein3>> {
    let (du, dv) = p.x.degrees();
    let shifted = |f: &Bernstein2, a: f64| -> Result<Bernstein2> {
        let mut out = Vec::with_capacity(f.coefficients().len());
        for i in 0..=du {
            for j in 0..=dv {
                let k = i * (dv + 1) + j;
                let x = f.coefficients().get(k).copied().unwrap_or(0.0);
                let wk = w
                    .and_then(|w| w.coefficients().get(k).copied())
                    .unwrap_or(1.0);
                out.push(if side.holds(i, j, du, dv) {
                    0.0
                } else {
                    scx_num::eft::fma(-a, wk, x)
                });
            }
        }
        Bernstein2::new(du, dv, out).map_err(defect)
    };
    let moved = Poly3::new(
        shifted(&p.x, apex[0])?,
        shifted(&p.y, apex[1])?,
        shifted(&p.z, apex[2])?,
    );
    let Some(q) = side.to_v1_3(&moved).div_v1() else {
        return Ok(None);
    };
    let l = Bernstein2::one_minus_v();
    let (qu, qv) = (q.deriv_u(), q.deriv_v());
    let qu_x_qv = qu.cross(&qv).map_err(defect)?;
    let qu_x_q = qu.cross(&q).map_err(defect)?;
    let m = match w.map(|w| side.to_v1(w)) {
        None => qu_x_qv
            .mul_each(&l)
            .map_err(defect)?
            .sub(&qu_x_q)
            .map_err(defect)?,
        Some(w) => {
            let (wu, wv) = (w.deriv_u(), w.deriv_v());
            let lw = qu_x_qv
                .mul_each(&w.mul(&l).map_err(defect)?)
                .map_err(defect)?;
            let lwv_w = wv.mul(&l).map_err(defect)?.add(&w).map_err(defect)?;
            let second = qu_x_q.mul_each(&lwv_w).map_err(defect)?;
            let q_x_qv = q.cross(&qv).map_err(defect)?;
            let third = q_x_qv
                .mul_each(&wu.mul(&l).map_err(defect)?)
                .map_err(defect)?;
            lw.sub(&second)
                .map_err(defect)?
                .sub(&third)
                .map_err(defect)?
        }
    };
    Ok(Some(side.back_3(&m.scale(side.sign()))))
}

#[cfg(test)]
mod tests;
