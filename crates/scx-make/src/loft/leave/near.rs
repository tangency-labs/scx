// Written for solidcorex. Apache-2.0.
//! A loft's turned end kept near the free loft ([`Swell::Limited`], task `PF6128`; the
//! pin has no such rule).
//!
//! At a corner of an end section the turned derivative is the line both turned walls hold,
//! `1 / sin(θ/2)` long in the section's plane for a corner of angle `θ`. Its direction is what
//! the angle asks; its length runs away as the corner closes, and a polynomial skin that keeps
//! it swings far out of the sections. The derivative at the end is kept here and the skin is
//! drawn back to the free one away from it.
//!
//! **The blend.** With `P` the conditioned skin, `F` the free one (both homogeneous, on the
//! sections' own knots along `u`) and `t` the loft's parameter over `[0, 1]`,
//!
//! `E = P + K g F`, `g = t (1 − t)`, `K >= 0`,
//!
//! point and weight alike. As points `E` is the mean of `P` and `F` with the weights `w_P` and
//! `K g w_F`, so:
//! - `E − P = K g w_F (F − P) / (w_P + K g w_F)` vanishes to second order at both ends (`g`
//!   and `F − P` both vanish there): the end's points and its derivative at every `u` are
//!   `P`'s, the asked angle and strength;
//! - on a section between the ends `E` lies between two points each within its own skin's
//!   bound of the section's, so it is within the larger of the two bounds
//!   ([`Skinned::through`]) over the whole section, not at samples;
//! - every weight is positive where `P`'s and `F`'s are.
//!
//! **How near.** `D`, a third of the longest way a control point goes from the first section to
//! the last, times the larger strength (at least 1): the longest handle of a two-section loft
//! at that strength. `K` is the least the proof below takes for `|E − F| <= D` over the whole
//! skin; it is formed once, from the two nets, and nothing is built to choose it.
//!
//! **The proof.** `E − F = A / (w_F (w_P + K g w_F))` for `A = X_P w_F − X_F w_P` (`X` the
//! numerators), so it is enough that
//!
//! `|A| <= D (w_F w_P + K g w_F²)`.
//!
//! On each cell of the two nets' spans both sides are taken in tensor Bernstein form at one
//! degree, `t` is halved [`HALVINGS`] times, and on each piece the sides are compared
//! coefficient by coefficient, a vector coefficient by its length: the basis is nonnegative,
//! so the inequality holds all over the closed piece once it holds for each. Each coefficient
//! asks a least `K` (one of the right side's that `K` does not move can pay for nothing), and
//! `K` is the most any asks, 0 where none does; then `E` is `P`, bit for bit. The pieces keep
//! where along the loft `A` is long: a steep leave at a square corner, `t (1 − t)²` of its
//! length out, is near enough as it is.
//!
//! **Rounding.** Every coefficient carries its own, the two skins' rows on a section included
//! (nothing is divided out of `A`). `K` is formed for `D` less [`SPARE`] of it, and the blend as
//! computed is compared with the exact one, coefficient by coefficient: what it is off by at
//! any point must be within that spare, and is added to the skin's bound of its sections.
//!
//! So the points lie within `D` of the free loft at every corner angle, however long the
//! turned derivative is.

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3, product_rounding};
use scx_num::budget::{Stop, Stopped};
use scx_num::certified::gamma;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::bezier::{Patch, patch_on};
use scx_nurbs_surface::skin::Skinned;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::{Leave, LimitedSwell};

/// How often `t` is halved on each cell of the nets before the two sides are compared. Each
/// halving brings `K` nearer the least there is, from above; a near-cusp corner's is within a
/// tenth of it at three.
const HALVINGS: usize = 3;

/// The part of `D` left to the blend's own rounding: half of a double's digits, where the
/// blend is off by a few last ones.
const SPARE: f64 = 1.0 / 67_108_864.0;

/// `turned` drawn back to the free skin `free` ([module](self)); `turned` itself where it is
/// near enough already. With the limit it keeps. `None` where the bound cannot be formed (a
/// coefficient not finite, a weight not positive, a blend off by more than its spare).
///
/// # Errors
///
/// `stop`, asked before each cell of the two passes over the nets.
pub(super) fn near_free(
    turned: Skinned<3>,
    free: &Skinned<3>,
    far: f64,
    stop: &Stop,
) -> Result<Option<(Skinned<3>, LimitedSwell)>, Stopped> {
    let Some(k) = blend(&turned.surface, &free.surface, far, stop)? else {
        return Ok(None);
    };
    let limit = LimitedSwell {
        within: far,
        drawn_back: k > 0.0,
    };
    if !limit.drawn_back {
        return Ok(Some((turned, limit)));
    }
    let Some(surface) = blended(&turned.surface, &free.surface, k) else {
        return Ok(None);
    };
    let Some(off) = rounding(&surface, &turned.surface, &free.surface, k, stop)? else {
        return Ok(None);
    };
    let through = (turned.through.max(free.through) + off) * (1.0 + gamma(2));
    Ok((off <= SPARE * far).then_some((Skinned { surface, through }, limit)))
}

/// `D` ([module](self)).
pub(super) fn allowance(free: &NurbsSurface<3>, leaves: [Leave; 2]) -> Option<f64> {
    let net = free.points();
    let last = net.ncols().checked_sub(1)?;
    let mut far = 0.0_f64;
    for i in 0..net.nrows() {
        let (a, b) = (net.get(i, 0)?, net.get(i, last)?);
        far = far.max((Vec3::from_array(*b) - Vec3::from_array(*a)).length());
    }
    let strength = leaves.iter().fold(1.0_f64, |m, l| m.max(l.strength));
    Some(strength * far / 3.0)
}

/// `K` ([module](self)) for the turned skin `p` and the free one `f` within `far` of it.
pub(super) fn blend(
    p: &NurbsSurface<3>,
    f: &NurbsSurface<3>,
    far: f64,
    stop: &Stop,
) -> Result<Option<f64>, Stopped> {
    let far = far * (1.0 - SPARE);
    let most = over_cells(p, f, stop, |cell, most| {
        let sides = Sides::of(&cell.form(p)?, &cell.form(f)?, &cell.g()?)?;
        sides.most(far, HALVINGS, most)
    })?;
    Ok(most.filter(|k| k.is_finite()))
}

/// `each` over the cells of the two skins, given the most so far (0 at first) and returning the
/// new one; `None` where one gives none. `stop` is asked before each.
fn over_cells(
    p: &NurbsSurface<3>,
    f: &NurbsSurface<3>,
    stop: &Stop,
    mut each: impl FnMut(&Cell, f64) -> Option<f64>,
) -> Result<Option<f64>, Stopped> {
    let Some(cells) = cells(p, f) else {
        return Ok(None);
    };
    let mut most = 0.0_f64;
    for cell in &cells {
        stop.check()?;
        let Some(now) = each(cell, most) else {
            return Ok(None);
        };
        most = now;
    }
    Ok(Some(most))
}

/// The most a point of `made` is off `p + k g f`'s, `made` the blend as computed. With `X, w`
/// the exact blend's coordinates at a point and `X', w'` the computed ones, the points differ by
/// `((X' − X) − E (w' − w)) / w'`, and `E = X / w` is no farther from the origin than the
/// farthest control point of the two skins it is a mean of.
fn rounding(
    made: &NurbsSurface<3>,
    p: &NurbsSurface<3>,
    f: &NurbsSurface<3>,
    k: f64,
    stop: &Stop,
) -> Result<Option<f64>, Stopped> {
    let mut size = 0.0_f64;
    for s in [p, f] {
        let net = s.points();
        for point in net.points() {
            size = size.max(Vec3::from_array(*point).length());
        }
    }
    let most = |c: &Bounded| c.f.max_abs_coefficient() + c.err;
    over_cells(p, f, stop, |cell, off| {
        let (e, p, f) = (cell.form(made)?, cell.form(p)?, cell.form(f)?);
        let g = cell.g()?.scale(k);
        let gap = |e: &Bounded, p: &Bounded, f: &Bounded| -> Option<f64> {
            let exact = p.add(&f.mul(&g).ok()?).ok()?;
            Some(most(&e.sub(&exact).ok()?))
        };
        let x = Vec3::new(
            gap(&e.x.x, &p.x.x, &f.x.x)?,
            gap(&e.x.y, &p.x.y, &f.x.y)?,
            gap(&e.x.z, &p.x.z, &f.x.z)?,
        );
        let least = e.w.f.min_coefficient() - e.w.err;
        if least.is_nan() || least <= 0.0 {
            return None;
        }
        let here = (x.length() + size * gap(&e.w, &p.w, &f.w)?) / least * (1.0 + gamma(16));
        if here.is_nan() {
            return None;
        }
        Some(off.max(here))
    })
}

/// A box of the two skins' parameters inside one span of each along `u` and `v`.
struct Cell {
    lo: Point2,
    hi: Point2,
    /// `t` at the box's two ends along the loft.
    t: [f64; 2],
}

/// The cells of the union of the two skins' knots.
fn cells(p: &NurbsSurface<3>, f: &NurbsSurface<3>) -> Option<Vec<Cell>> {
    if p.knot_vector(ParamAxis::U) != f.knot_vector(ParamAxis::U) {
        return None;
    }
    let (pt, ft) = (p.knots(ParamAxis::V), f.knots(ParamAxis::V));
    let (v0, v1) = (*pt.first()?, *pt.last()?);
    let mut cuts: Vec<f64> = pt.iter().chain(ft).copied().collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut cells = Vec::new();
    for ends in cuts.windows(2) {
        let &[a, b] = ends else { return None };
        for pair in p.knots(ParamAxis::U).windows(2) {
            let &[ua, ub] = pair else { return None };
            if ua < ub {
                cells.push(Cell {
                    lo: Point2::new(ua, a),
                    hi: Point2::new(ub, b),
                    t: [a, b].map(|v| (v - v0) / (v1 - v0)),
                });
            }
        }
    }
    Some(cells)
}

impl Cell {
    /// `s` over the cell.
    fn form(&self, s: &NurbsSurface<3>) -> Option<Form> {
        let su = span_at(s.knots(ParamAxis::U), self.lo.x)?;
        let sv = span_at(s.knots(ParamAxis::V), self.lo.y)?;
        Form::of(&patch_on(s, su, sv, self.lo, self.hi)?)
    }

    /// `g = t (1 − t)` over the cell.
    fn g(&self) -> Option<Bounded> {
        let [a, b] = self.t;
        let line = |x: f64, y: f64| Bernstein2::new(1, 0, vec![x, y]).ok();
        let f = line(a, b)?.mul(&line(1.0 - a, 1.0 - b)?).ok()?;
        // Each coefficient is a few operations on numbers in [0, 1].
        let err = gamma(8) * f.max_abs_coefficient();
        Some(Bounded { f, err })
    }
}

/// The span of `t` that starts at or before `a` and ends past it.
fn span_at(t: &[f64], a: f64) -> Option<usize> {
    t.windows(2)
        .position(|w| matches!(*w, [x, y] if x <= a && a < y))
}

/// The numerators and the weight of a Bézier patch, with error bounds; the loft's parameter
/// first.
struct Form {
    x: Bounded3,
    w: Bounded,
}

impl Form {
    fn of(p: &Patch) -> Option<Self> {
        let (du, dv) = p.degrees;
        let one = |k: usize| -> Option<Bounded> {
            let c = p.net.iter().map(|(h, _)| h.get(k).copied());
            let err = p.net.iter().map(|(_, e)| e.get(k).copied());
            Some(Bounded {
                f: Bernstein2::new(du, dv, c.collect::<Option<_>>()?)
                    .ok()?
                    .transpose_uv(),
                err: err
                    .collect::<Option<Vec<_>>>()?
                    .into_iter()
                    .fold(0.0, f64::max),
            })
        };
        Some(Self {
            x: Poly3::new(one(0)?, one(1)?, one(2)?),
            w: one(3)?,
        })
    }
}

/// The inequality over one piece, its forms of one degree: `A`'s coordinates, `w_F w_P` and
/// `g w_F²`.
struct Sides([Bounded; 5]);

impl Sides {
    fn of(p: &Form, f: &Form, g: &Bounded) -> Option<Self> {
        let across = |p_x: &Bounded, f_x: &Bounded| -> Option<Bounded> {
            p_x.mul(&f.w).ok()?.sub(&f_x.mul(&p.w).ok()?).ok()
        };
        let all = [
            across(&p.x.x, &f.x.x)?,
            across(&p.x.y, &f.x.y)?,
            across(&p.x.z, &f.x.z)?,
            f.w.mul(&p.w).ok()?,
            f.w.mul(&f.w).ok()?.mul(g).ok()?,
        ];
        let (dt, du) = all.iter().fold((0, 0), |(t, u), c| {
            let (a, b) = c.f.degrees();
            (t.max(a), u.max(b))
        });
        let raised = |c: &Bounded| -> Option<Bounded> {
            // An elevated coefficient is a mean of the form's: the same error, and its rounding.
            Some(Bounded {
                f: c.f.elevate(dt, du).ok()?,
                err: c.err + gamma(product_rounding(dt, du)) * c.f.max_abs_coefficient(),
            })
        };
        let [x, y, z, own, drawn] = &all;
        Some(Self([
            raised(x)?,
            raised(y)?,
            raised(z)?,
            raised(own)?,
            raised(drawn)?,
        ]))
    }

    /// The least `K` every coefficient takes; `None` where one takes none.
    fn least(&self, far: f64) -> Option<f64> {
        let Self([x, y, z, own, drawn]) = self;
        let mut most = 0.0_f64;
        for (i, own_at) in own.f.coefficients().iter().enumerate() {
            let at = |c: &Bounded| c.f.coefficients().get(i).copied();
            let gap = Vec3::new(
                at(x)?.abs() + x.err,
                at(y)?.abs() + y.err,
                at(z)?.abs() + z.err,
            )
            .length();
            // The quotient's own few roundings.
            let past = gap * (1.0 + gamma(8)) / far - (own_at - own.err);
            if past.is_nan() {
                return None;
            }
            if past > 0.0 {
                let drawn = at(drawn)? - drawn.err;
                if drawn.is_nan() || drawn <= 0.0 {
                    return None;
                }
                most = most.max(past / drawn * (1.0 + gamma(4)));
            }
        }
        Some(most)
    }

    /// The larger of `so_far` and the most the pieces of `halvings` halvings take.
    // perf: a piece's coefficients are means of its whole's, so a whole that takes no more
    // than `so_far` is not halved; its pieces take no more either.
    fn most(&self, far: f64, halvings: usize, so_far: f64) -> Option<f64> {
        let whole = self.least(far);
        if let Some(k) = whole
            && (k <= so_far || halvings == 0)
        {
            return Some(k.max(so_far));
        }
        let left = halvings.checked_sub(1)?;
        let Self([x, y, z, own, drawn]) = self;
        let [[x0, x1], [y0, y1], [z0, z1], [o0, o1], [d0, d1]] =
            [x, y, z, own, drawn].map(Bounded::halves_u);
        let first = Self([x0, y0, z0, o0, d0]).most(far, left, so_far)?;
        Self([x1, y1, z1, o1, d1]).most(far, left, first)
    }
}

/// `p + k g f` ([module](self)): row by row along `v`, each the product and the sum of
/// polynomial curves in `(w x, w y, w z, w)`, so its knots are the two skins' and no smoother
/// or rougher than theirs.
fn blended(p: &NurbsSurface<3>, f: &NurbsSurface<3>, k: f64) -> Option<NurbsSurface<3>> {
    let v = p.knot_vector(ParamAxis::V);
    let (v0, v1) = (*v.knots().first()?, *v.knots().last()?);
    let ends = KnotVector::new(2, vec![v0, v0, v0, v1, v1, v1]).ok()?;
    let g = NurbsCurve::new(ends, vec![[0.0], [0.5 * k], [0.0]], None).ok()?;
    let mut knots = None::<KnotVector>;
    let rows = p.points().nrows();
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..rows {
        let drawn = homogeneous_row(f, i)?.times(&g).ok()?;
        let row = homogeneous_row(p, i)?.sum(&drawn).ok()?;
        if knots.get_or_insert_with(|| row.knot_vector().clone()) != row.knot_vector() {
            return None;
        }
        for &[x, y, z, w] in row.points() {
            points.push([x, y, z]);
            weights.push(w);
        }
    }
    let cols = points.len().checked_div(rows)?;
    NurbsSurface::from_homogeneous(
        p.knot_vector(ParamAxis::U).clone(),
        knots?,
        Net::new(rows, cols, points).ok()?,
        Net::new(rows, cols, weights).ok()?,
    )
    .ok()
}

/// Row `i` of `s` along `v` as a polynomial curve in `(w x, w y, w z, w)`.
fn homogeneous_row(s: &NurbsSurface<3>, i: usize) -> Option<NurbsCurve<4>> {
    let net = s.weighted_points().unwrap_or_else(|| s.points());
    let points = (0..net.ncols())
        .map(|j| {
            let &[x, y, z] = net.get(i, j)?;
            let w = match s.weights() {
                Some(w) => *w.get(i, j)?,
                None => 1.0,
            };
            Some([x, y, z, w])
        })
        .collect::<Option<Vec<_>>>()?;
    NurbsCurve::new(s.knot_vector(ParamAxis::V).clone(), points, None).ok()
}

#[cfg(test)]
mod tests {
    use super::super::{DEGREE, LeaveRule, Swell, conditions, free_on, left};
    use super::*;
    use crate::loft::error::End;
    use core::f64::consts::FRAC_1_SQRT_2;
    use scx_num::fmath;
    use scx_nurbs::{Approach, CompatibleCurves};
    use scx_nurbs_surface::fit::Edge;
    use scx_nurbs_surface::skin::{Skin, skin};

    /// Four rational quarters in z = `z` round from `(-c, -c)`, the control point between two
    /// corners `m` from the axis with the weight `w`.
    fn quarters(z: f64, c: f64, m: f64, w: f64) -> NurbsCurve<3> {
        let points = [
            [-c, -c],
            [0.0, -m],
            [c, -c],
            [m, 0.0],
            [c, c],
            [0.0, m],
            [-c, c],
            [-m, 0.0],
            [-c, -c],
        ];
        let knots = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        NurbsCurve::new(
            KnotVector::new(2, knots).unwrap(),
            points.iter().map(|&[x, y]| [x, y, z]).collect(),
            Some((0..9).map(|i| if i % 2 == 0 { 1.0 } else { w }).collect()),
        )
        .unwrap()
    }

    /// The circle of radius `r`.
    fn circle(z: f64, r: f64) -> NurbsCurve<3> {
        quarters(z, r * FRAC_1_SQRT_2, r / FRAC_1_SQRT_2, FRAC_1_SQRT_2)
    }

    /// The 20 x 20 square of arcs sagging in by `sag`: each spans twice `2 atan(sag / 10)`.
    fn concave(z: f64, sag: f64) -> NurbsCurve<3> {
        let (s, c) = fmath::sin_cos(2.0 * fmath::atan2(sag, 10.0));
        quarters(z, 10.0, 10.0 - 10.0 * s / c, c)
    }

    fn ask(degrees: f64, strength: f64) -> Leave {
        Leave {
            angle: degrees.to_radians(),
            strength,
        }
    }

    /// The free skin through `sections` at `v` and the skin turned by `leaves`, the free one
    /// on the turned one's rows.
    fn both(sections: &[NurbsCurve<3>], v: &[f64], leaves: [Leave; 2]) -> [Skinned<3>; 2] {
        let wires = CompatibleCurves::from_curves(sections).unwrap();
        let open = Skin::Open {
            start: Edge::Point,
            end: Edge::Point,
        };
        let free = skin(&wires, v, (v.len() - 1).min(DEGREE), &open).unwrap();
        let left = left(
            &wires,
            v,
            &free,
            leaves.into(),
            Swell::AsAsked,
            false,
            1e-5,
            &Stop::new(),
        );
        let turned = left.unwrap();
        assert_eq!(turned.limited, None);
        let turned = turned.skin;
        let on = conditions(&wires, &free, leaves, LeaveRule::AlongEnd, false).unwrap();
        let free = if on.raised {
            free_on(&on.rows, v, &free).unwrap()
        } else {
            free
        };
        [free, turned]
    }

    /// What [`near_free`] is given for the free skin `free`.
    fn most(free: &Skinned<3>, leaves: [Leave; 2]) -> f64 {
        allowance(&free.surface, leaves).unwrap()
    }

    fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> Vec3 {
        Vec3::from_array(s.point([u, v], [Approach::Above; 2]).unwrap())
    }

    /// The farthest two skins stand apart on a grid that meets every corner and section.
    fn apart(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> f64 {
        let mut most = 0.0_f64;
        for i in 0..=80 {
            for j in 0..=80 {
                let (u, v) = (f64::from(i) / 80.0, f64::from(j) / 80.0);
                most = most.max((at(a, u, v) - at(b, u, v)).length());
            }
        }
        most
    }

    /// The concave square's loft to a circle, at either end and with a circle between: it
    /// stands no farther from the free loft than a third of its longest way across, leaves its
    /// ends with the turned skin's own derivatives and keeps the section between.
    #[test]
    fn a_near_cusp_loft_stays_near_the_free_one() {
        let ends = [ask(15.0, 1.0), ask(30.0, 1.0)];
        // the corner's way to the circle: 10 - 5 / √2 in x and in y, 20 up
        let way = |r: f64| {
            let across = 10.0 - r * FRAC_1_SQRT_2;
            (2.0 * across * across + 400.0).sqrt()
        };
        for sag in [3.5, 4.0, 4.1] {
            let mut lofts = vec![
                (
                    vec![concave(0.0, sag), circle(20.0, 5.0)],
                    vec![0.0, 1.0],
                    ends,
                ),
                (
                    vec![circle(0.0, 5.0), concave(20.0, sag)],
                    vec![0.0, 1.0],
                    [ends[1], ends[0]],
                ),
            ];
            // (at sag 4.1 the turned skin through three sections half way apart is itself not
            // proved regular)
            if sag < 4.1 {
                lofts.push((
                    vec![concave(0.0, sag), circle(10.0, 8.0), circle(20.0, 5.0)],
                    vec![0.0, 0.5, 1.0],
                    ends,
                ));
            }
            for (sections, v, leaves) in lofts {
                let what = format!("sag {sag}, {} sections", sections.len());
                let [free, turned] = both(&sections, &v, leaves);
                let far = way(5.0) / 3.0;
                assert!((allowance(&free.surface, leaves).unwrap() - far).abs() < 1e-12 * far);
                let asked = apart(&turned.surface, &free.surface);
                let (near, limit) =
                    near_free(turned.clone(), &free, most(&free, leaves), &Stop::new())
                        .unwrap()
                        .unwrap();
                assert!((limit.within - far).abs() < 1e-12 * far);
                assert_eq!(limit.drawn_back, near.surface != turned.surface);
                let now = apart(&near.surface, &free.surface);
                assert!(now <= far, "{what}: {now} past {far}");
                // (at sag 3.5 the skin through three sections is near enough as turned)
                if asked > far {
                    assert!(now < asked, "{what}: {now} no nearer than {asked}");
                } else {
                    assert_eq!(near.surface, turned.surface, "{what}");
                }
                for end in [End::Start, End::End] {
                    let v = if end == End::Start { 0.0 } else { 1.0 };
                    let side = if end == End::Start {
                        Approach::Above
                    } else {
                        Approach::Below
                    };
                    for i in 0..=64 {
                        let u = f64::from(i) / 64.0;
                        let d = |s: &NurbsSurface<3>| {
                            let j = s.jet::<1>([u, v], [Approach::Above, side]).unwrap();
                            Vec3::from_array(j.get(0, 1).unwrap())
                        };
                        let (n, t) = (d(&near.surface), d(&turned.surface));
                        assert!((n - t).length() < 1e-10 * t.length(), "{what}: {n:?} {t:?}");
                    }
                }
                for (section, v) in sections.iter().zip(&v) {
                    for i in 0..=64 {
                        let u = f64::from(i) / 64.0;
                        let p = Vec3::from_array(section.point(u, Approach::Above).unwrap());
                        assert!((at(&near.surface, u, *v) - p).length() < 1e-12);
                    }
                }
            }
        }
    }

    /// `K` against the least there is: along a corner's seam both skins' weights are 1, so
    /// `|E − F| <= D` there asks `K = max (|P − F| / D − 1) / g`, taken on the points. `K` is no
    /// less and within a tenth of it.
    #[test]
    fn the_blend_is_the_corners() {
        let ends = [ask(15.0, 1.0), ask(30.0, 1.0)];
        for sag in [3.5, 4.0, 4.1] {
            let [free, turned] = both(&[concave(0.0, sag), circle(20.0, 5.0)], &[0.0, 1.0], ends);
            let far = allowance(&free.surface, ends).unwrap();
            let k = blend(&turned.surface, &free.surface, far, &Stop::new())
                .unwrap()
                .unwrap();
            let mut want = 0.0_f64;
            for i in 1..4096 {
                let t = f64::from(i) / 4096.0;
                let d = (at(&turned.surface, 0.25, t) - at(&free.surface, 0.25, t)).length();
                want = want.max((d / far - 1.0) / (t * (1.0 - t)));
            }
            assert!(want > 0.0, "sag {sag}");
            assert!(k >= want && k <= 1.1 * want, "sag {sag}: {k} for {want}");
        }
    }

    /// A square to an equal one 10 up, turned steeply at the first alone: a corner's way from
    /// the free loft is `10 t (1 − t)² (± sin α, ± sin α, cos α − 1)`, at most
    /// `(4 / 27) 10 √3 = 2.566`, inside `D = 10 / 3` at every angle, so the loft is the turned one.
    #[test]
    fn a_steep_square_is_the_turned_one() {
        let square = |z: f64| quarters(z, 5.0, 5.0, FRAC_1_SQRT_2);
        for degrees in [45.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0] {
            let leaves = [ask(degrees, 1.0), ask(0.0, 1.0)];
            let [free, turned] = both(&[square(0.0), square(10.0)], &[0.0, 1.0], leaves);
            let (sin, cos) = fmath::sin_cos(leaves[0].angle);
            for i in 0..=32 {
                let t = f64::from(i) / 32.0;
                let h = 10.0 * t * (1.0 - t) * (1.0 - t);
                let d = at(&turned.surface, 0.5, t) - at(&free.surface, 0.5, t);
                let want = Vec3::new(h * sin, h * sin, h * (cos - 1.0));
                assert!(
                    (d - want).length() < 1e-12,
                    "{degrees} at {t}: {d:?} {want:?}"
                );
            }
            let (near, limit) = near_free(turned.clone(), &free, most(&free, leaves), &Stop::new())
                .unwrap()
                .unwrap();
            assert_eq!(near.surface, turned.surface, "{degrees}");
            assert!(!limit.drawn_back);
        }
    }

    /// The blend as computed is the exact one within a bound far below its spare, and off by
    /// more once a control point is moved.
    #[test]
    fn the_blend_carries_its_rounding() {
        let ends = [ask(15.0, 1.0), ask(30.0, 1.0)];
        let sections = [concave(0.0, 4.0), circle(10.0, 8.0), circle(20.0, 5.0)];
        let [free, turned] = both(&sections, &[0.0, 0.5, 1.0], ends);
        let (p, f) = (&turned.surface, &free.surface);
        let far = allowance(f, ends).unwrap();
        let k = blend(p, f, far, &Stop::new()).unwrap().unwrap();
        let made = blended(p, f, k).unwrap();
        let off = rounding(&made, p, f, k, &Stop::new()).unwrap().unwrap();
        assert!(off > 0.0 && off < 1e-3 * SPARE * far, "{off}");
        let other = blended(p, f, k * (1.0 + 1e-6)).unwrap();
        let off = rounding(&other, p, f, k, &Stop::new()).unwrap().unwrap();
        assert!(off > SPARE * far, "{off}");
    }

    /// A loft that is near enough as turned is the turned one, bit for bit: a square's
    /// corners at 30 degrees, and a strength alone however large.
    #[test]
    fn a_loft_near_the_free_one_is_the_turned_one() {
        let c = FRAC_1_SQRT_2;
        // the 100 x 100 square, its sides' middle control points on them
        let square = quarters(0.0, 50.0, 50.0, c);
        let cases = [
            [ask(30.0, 1.0), ask(0.0, 1.0)],
            [ask(-30.0, 1.0), ask(45.0, 1.0)],
            [ask(0.0, 2.9), ask(0.0, 0.05)],
            [ask(0.0, 0.05), ask(0.0, 0.05)],
        ];
        for leaves in cases {
            let sections = [square.clone(), circle(80.0, 30.0)];
            let [free, turned] = both(&sections, &[0.0, 1.0], leaves);
            let (near, limit) = near_free(turned.clone(), &free, most(&free, leaves), &Stop::new())
                .unwrap()
                .unwrap();
            assert_eq!(near.surface, turned.surface, "{leaves:?}");
            assert!(!limit.drawn_back);
            assert_eq!(near.through.to_bits(), turned.through.to_bits());
        }
    }

    /// Where no end asks for a leave there is nothing to draw back.
    #[test]
    fn a_free_loft_is_drawn_nowhere() {
        let ends = [Leave::default(); 2];
        let [free, turned] = both(&[concave(0.0, 4.1), circle(20.0, 5.0)], &[0.0, 1.0], ends);
        let far = allowance(&free.surface, ends).unwrap();
        assert_eq!(
            blend(&turned.surface, &free.surface, far, &Stop::new()).unwrap(),
            Some(0.0)
        );
    }

    /// The passes over the nets end when asked to.
    #[test]
    fn a_stopped_limit_stops() {
        let ends = [ask(15.0, 1.0), ask(30.0, 1.0)];
        let [free, turned] = both(&[concave(0.0, 4.0), circle(20.0, 5.0)], &[0.0, 1.0], ends);
        let stop = Stop::new();
        stop.set();
        assert!(near_free(turned, &free, most(&free, ends), &stop).is_err());
    }
}
