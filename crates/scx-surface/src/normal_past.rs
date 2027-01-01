// Written for solidcorex. Apache-2.0. The net's test is ported from solidcore's
// `surface/surface/fold_certificate.rs` (`NetNormals::past`, #36095).
//! Whether a surface's normals turn more than an angle from a direction anywhere on a trimmed
//! box ([`Surface::normal_past_over`]).
//!
//! The box is cut into pieces, widest first. A piece is *within* the angle where no normal of
//! it turns further, *past* it where every one does. A net's piece is judged by `N . d` itself
//! against `cos(angle) |N| |d|`: `N = S_u x S_v` is a polynomial on a Bezier patch (times `w^4`
//! on a rational one), its Bernstein coefficients bound `N . d`, and `|N|` lies between `N . a`
//! and the length of `(N . a, |N x a|)` for `a` the direction of the normal at the piece's
//! middle. So a wall along `d` whose normals spread square to it is within a quarter turn at
//! once, where a cone about them reaches past it by its half angle. Any other piece is judged by
//! its normals' proved range ([`Surface::normal_angle_over`]'s), as wide as they are on a round
//! kind.
//!
//! A piece past the angle with a float strictly inside it that the caller places inside the trim
//! is the answer. One without, and one neither within nor past, is split; a piece proved off the
//! trim is dropped. A piece is split at its true middle, where its polynomials are, and that need
//! not be a float: a piece's ends are intervals ([`Cell`]), the trim is asked about the box
//! outside them and a witness lies between them, so no strip of the parameters is left out. The pin offers a piece's points until its tries run out and holds `Nowhere`
//! over the whole box; here it holds over the trim.

use std::collections::VecDeque;

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Half, Poly3};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::{above, gamma};
use scx_num::eft::two_sum;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::error::SurfaceError;
use crate::normal_angle::{cuts, rescale, scaled};
use crate::procedural::Definition;
use crate::surface::Surface;

/// The most times a piece is split (the pin's `PAST_SPLITS`).
const PAST_SPLITS: usize = 16;

/// The most pieces judged (the pin's `PAST_PIECES`): normals that reach the angle exactly leave
/// every piece undecided, and would be cut without end.
const PAST_PIECES: usize = 1 << 13;

/// What [`Surface::normal_past_over`] finds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NormalPast {
    /// Every normal on a piece of the surface about this point, inside the trim, turns more than
    /// the angle.
    Somewhere(Point2),
    /// No normal inside the trim does.
    Nowhere,
    /// Neither is proved.
    Unknown,
}

/// Where a trim lies about a surface's parameters.
pub trait Trim {
    /// Whether no point of `cell` is on the face, proved.
    fn is_off(&mut self, cell: Extent2d) -> bool;
    /// Whether `uv` is strictly inside the face, proved.
    fn is_inside(&mut self, uv: Point2) -> bool;
}

/// A [`Trim`] whose answers cost something: each is asked with the walk's own balance and stop.
pub trait PaidTrim {
    /// [`Trim::is_off`], paid for.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Exhausted`] or [`SurfaceError::Stopped`], which ends the walk.
    fn is_off(
        &mut self,
        cell: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SurfaceError>;
    /// [`Trim::is_inside`], paid for.
    ///
    /// # Errors
    ///
    /// As [`PaidTrim::is_off`].
    fn is_inside(
        &mut self,
        uv: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SurfaceError>;
}

/// A trim that charges nothing for its answers.
struct Free<'a>(&'a mut dyn Trim);

impl PaidTrim for Free<'_> {
    fn is_off(&mut self, cell: Extent2d, _: &mut Budget, _: &Stop) -> Result<bool, SurfaceError> {
        Ok(self.0.is_off(cell))
    }
    fn is_inside(&mut self, uv: Point2, _: &mut Budget, _: &Stop) -> Result<bool, SurfaceError> {
        Ok(self.0.is_inside(uv))
    }
}

/// How a piece's normals stand against the angle.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    Within,
    Past,
    Open,
}

/// A net's normal on a piece: `S_u x S_v` times a positive polynomial, over the piece as the unit
/// square.
type Normal = Bounded3;

/// The angle asked about: the scaled direction, the bounds of the angle's cosine and of the
/// direction's length.
struct Ask {
    angle: f64,
    d: Vec3,
    cos: [f64; 2],
    len: [f64; 2],
}

impl Surface {
    /// Whether the normal ([`Surface::normal`]'s sense) turns more than `angle` (radians) from
    /// `direction` anywhere over the part of `uv` inside `trim` (module docs). For the opposite
    /// sense pass `-direction`.
    ///
    /// [`NormalPast::Unknown`] for a direction of no length or not finite, an angle outside
    /// `0..=PI`, a `uv` not finite, normals that reach the angle exactly, and a piece still
    /// undecided after [`PAST_SPLITS`] splits or past [`PAST_PIECES`] pieces: a pole of a net,
    /// or a surface whose normals cannot be enclosed.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Exhausted`] when `budget` (one unit per piece) runs out,
    /// [`SurfaceError::Stopped`] when `stop` is set.
    pub fn normal_past_over(
        &self,
        uv: Extent2d,
        direction: Vec3,
        angle: f64,
        trim: &mut dyn Trim,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<NormalPast, SurfaceError> {
        self.normal_past_walk(uv, direction, angle, &mut Free(trim), budget, stop)
    }

    /// [`Surface::normal_past_over`] for a trim that is paid for its answers from the same `budget`.
    /// The answer is the same. A unit for each knot and each control point of the net is charged too,
    /// before the walk reads them.
    ///
    /// # Errors
    ///
    /// As [`Surface::normal_past_over`], and what `trim` gives.
    pub fn normal_past_over_paid(
        &self,
        uv: Extent2d,
        direction: Vec3,
        angle: f64,
        trim: &mut dyn PaidTrim,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<NormalPast, SurfaceError> {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        let net = match self {
            Self::Nurbs(n) => Some(&**n),
            Self::Procedural(p) => match p.definition() {
                Definition::Extrusion(_) => Some(p.net()),
                _ => p.exact_net(),
            },
            _ => None,
        };
        if let Some(n) = net {
            let knots = n.knots(ParamAxis::U).len() + n.knots(ParamAxis::V).len();
            let all = knots + n.points().points().len();
            budget.charge(all as u64).map_err(SurfaceError::Exhausted)?;
        }
        self.normal_past_walk(uv, direction, angle, trim, budget, stop)
    }

    fn normal_past_walk(
        &self,
        uv: Extent2d,
        direction: Vec3,
        angle: f64,
        trim: &mut dyn PaidTrim,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<NormalPast, SurfaceError> {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        let Some(d) = scaled(direction) else {
            return Ok(NormalPast::Unknown);
        };
        let (lo, hi) = (uv.min(), uv.max());
        let finite = [lo.x, lo.y, hi.x, hi.y].iter().all(|x| x.is_finite());
        if !(finite && (0.0..=core::f64::consts::PI).contains(&angle)) {
            return Ok(NormalPast::Unknown);
        }
        let (c, len) = (fmath::cos(angle), d.length());
        let ask = Ask {
            angle,
            d,
            cos: [c - gamma(4), c + gamma(4)],
            len: [len * (1.0 - gamma(4)), len * (1.0 + gamma(4))],
        };
        let (net, extra) = match self {
            Self::Nurbs(n) => (Some(&**n), 0.0),
            Self::Procedural(p) => match p.definition() {
                // the net's control points are the generator's moved along the direction: a few
                // roundings of the sizes added
                Definition::Extrusion(e) => {
                    let v = e.v_range();
                    let far = v.min().abs().max(v.max().abs());
                    (Some(p.net()), e.along().length() * far)
                }
                _ => (p.exact_net(), 0.0),
            },
            _ => (None, 0.0),
        };
        let rescaled = match self {
            Self::Nurbs(n) => rescale(n),
            Self::Procedural(p) => p.exact_net().and_then(rescale),
            _ => None,
        };
        let (surface, net) = match &rescaled {
            Some(s @ Self::Nurbs(n)) => (s, Some(&**n)),
            _ => (self, net),
        };
        let spans = [
            cuts(lo.x, hi.x, net.map(|n| n.knots(ParamAxis::U))),
            cuts(lo.y, hi.y, net.map(|n| n.knots(ParamAxis::V))),
        ];
        let mut form = |r: &Extent2d| net.and_then(|n| normal_on(n, r, extra));
        surface.past_on(&spans, &ask, &mut form, trim, budget, stop)
    }

    /// [`Surface::normal_past_over`] over the boxes of `spans`, each inside one span of a net;
    /// `form` gives the normal's polynomials over one, where it has any. It is asked for a box
    /// only once the box is read, charged and not off the trim.
    fn past_on(
        &self,
        spans: &[Vec<[f64; 2]>; 2],
        ask: &Ask,
        form: &mut dyn FnMut(&Extent2d) -> Option<Normal>,
        trim: &mut dyn PaidTrim,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<NormalPast, SurfaceError> {
        let split_v = !matches!(self, Self::Plane(_) | Self::Cylinder(_) | Self::Cone(_));
        let [us, vs] = spans;
        let mut whole = us
            .iter()
            .flat_map(|x| vs.iter().map(move |y| Cell::of(*x, *y)));
        let mut todo: VecDeque<(Cell, usize, Option<Normal>)> = VecDeque::new();
        let mut read = 0;
        let mut open = false;
        loop {
            // every span's box comes before any part of one: widest first
            let (cell, depth, given) = match whole.next() {
                Some(c) => (c, 0, None),
                None => match todo.pop_front() {
                    Some(piece) => piece,
                    None => break,
                },
            };
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            read += 1;
            if read > PAST_PIECES {
                return Ok(NormalPast::Unknown);
            }
            let Some(r) = cell.outer() else {
                open = true;
                continue;
            };
            if trim.is_off(r, budget, stop)? {
                continue;
            }
            let normal = if depth == 0 { form(&r) } else { given };
            let side = match &normal {
                Some(n) => ask.net_side(n).unwrap_or(Side::Open),
                None => match self.piece_range(r, ask.d) {
                    Some((_, up, _)) if up <= ask.angle => Side::Within,
                    Some((down, _, _)) if down > ask.angle => Side::Past,
                    _ => Side::Open,
                },
            };
            if side == Side::Within {
                continue;
            }
            if side == Side::Past
                && let Some(at) = cell.inner_point()
                && trim.is_inside(at, budget, stop)?
            {
                return Ok(NormalPast::Somewhere(at));
            }
            // a plane's one normal is no better known on a part of it
            let settled = side == Side::Open && matches!(self, Self::Plane(_));
            if depth >= PAST_SPLITS || settled {
                open = true;
                continue;
            }
            // the trim depends on both parameters, whatever the normal does
            let both = normal.is_some() || split_v || side == Side::Past;
            for (part, u, v) in cell.parts(both) {
                let normal = normal.as_ref().map(|n| n.map(|c| c.quarter(u, v)));
                todo.push_back((part, depth + 1, normal));
            }
        }
        Ok(if open {
            NormalPast::Unknown
        } else {
            NormalPast::Nowhere
        })
    }
}

/// A box of the parameters cut down by true halves: each end an interval that holds it, a point
/// while the halves are floats.
#[derive(Clone, Copy)]
struct Cell {
    u: [Ivl; 2],
    v: [Ivl; 2],
}

impl Cell {
    fn of(u: [f64; 2], v: [f64; 2]) -> Self {
        Self {
            u: u.map(Ivl::from),
            v: v.map(Ivl::from),
        }
    }

    /// The least box of floats known to hold it; `None` where an end is not finite.
    fn outer(&self) -> Option<Extent2d> {
        let ([a, b], [c, d]) = (self.u, self.v);
        Extent2d::from_bounds(a.lo, c.lo, b.hi, d.hi)
    }

    /// A float proved strictly inside it, near its middle.
    fn inner_point(&self) -> Option<Point2> {
        let between = |[a, b]: [Ivl; 2]| {
            let m = 0.5 * a.hi + 0.5 * b.lo;
            (a.hi < m && m < b.lo).then_some(m)
        };
        Some(Point2::new(between(self.u)?, between(self.v)?))
    }

    /// Its quarters, or its halves across `u`, with the halves of the unit square each is (the
    /// lower in `v` where that is not split).
    fn parts(self, both: bool) -> impl Iterator<Item = (Self, Half, Half)> {
        let halves = |[a, b]: [Ivl; 2]| {
            let m = Ivl::new(half_sum(a.lo, b.lo)[0], half_sum(a.hi, b.hi)[1]);
            [(Half::Lower, [a, m]), (Half::Upper, [m, b])]
        };
        let vs = if both {
            halves(self.v).to_vec()
        } else {
            vec![(Half::Lower, self.v)]
        };
        let us = halves(self.u);
        vs.into_iter()
            .flat_map(move |(q, v)| us.map(|(p, u)| (Self { u, v }, p, q)))
    }
}

/// Bounds of `(a + b) / 2`, equal where it is a float.
fn half_sum(a: f64, b: f64) -> [f64; 2] {
    let (s, e) = two_sum(a, b);
    let h = 0.5 * s;
    // the sum's error, and the halving's below the normal range
    let lo = if e < 0.0 || h + h > s {
        h.next_down()
    } else {
        h
    };
    let hi = if e > 0.0 || h + h < s { h.next_up() } else { h };
    [lo, hi]
}

/// The normal's polynomials over `r`, inside one span of `n`, whose control data is within a
/// few roundings of its own sizes and `extra` (times its weights) of the surface's. `None` for a
/// box outside the net's knots (a period on), a weight not proved positive, or degrees past the
/// polynomials' largest.
fn normal_on(n: &NurbsSurface<3>, r: &Extent2d, extra: f64) -> Option<Normal> {
    let form = n.bernstein_over(r).ok()?;
    let most = |xs: &mut dyn Iterator<Item = f64>| xs.fold(0.0_f64, |m, x| m.max(x.abs()));
    let heaviest = n
        .weights()
        .map_or(1.0, |w| most(&mut w.points().iter().copied()));
    let points = n.weighted_points().unwrap_or_else(|| n.points());
    let size = most(&mut points.points().iter().flatten().copied()) + extra * heaviest;
    // the splits at the box's ends, at most this many roundings (the pin's count), and the
    // control data's own
    let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let ops = gamma(16 * (p + q + 1));
    let bounded = |f: &Bernstein2, size: f64| Bounded {
        f: f.clone(),
        err: ops * size * (1.0 + gamma(2)),
    };
    let [x, y, z] = form.coordinates() else {
        return None;
    };
    let x = Poly3::new(bounded(x, size), bounded(y, size), bounded(z, size));
    let [du, dv] = match form.weight() {
        None => [x.deriv_u(), x.deriv_v()],
        Some(w) => {
            let w = bounded(w, heaviest);
            let positive = |c: &f64| above(*c, w.err);
            if !w.f.coefficients().iter().all(positive) {
                return None;
            }
            // `w X_u - w_u X = w^2 S_u`
            let part = |dx: Bounded3, dw: &Bounded| dx.mul_each(&w)?.sub(&x.mul_each(dw)?);
            [
                part(x.deriv_u(), &w.deriv_u()).ok()?,
                part(x.deriv_v(), &w.deriv_v()).ok()?,
            ]
        }
    };
    du.cross(&dv).ok()
}

/// The range of the exact polynomial `n . d` on the unit square, from its coefficients and their
/// bound; `None` where it is not finite.
fn along(n: &Normal, d: Vec3) -> Option<[f64; 2]> {
    let f = n.x.scale(d.x).add_scaled(&n.y, d.y).ok()?;
    let f = f.add_scaled(&n.z, d.z).ok()?;
    if !f.is_finite() {
        return None;
    }
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &c in f.f.coefficients() {
        let slack = gamma(2) * (c.abs() + f.err);
        lo = lo.min((c - f.err) - slack);
        hi = hi.max((c + f.err) + slack);
    }
    (lo.is_finite() && hi.is_finite()).then_some([lo, hi])
}

impl Ask {
    /// How the normals `n` stand against the angle; `None` where one may vanish.
    fn net_side(&self, n: &Normal) -> Option<Side> {
        let a = Vec3::new(
            n.x.f.eval(0.5, 0.5),
            n.y.f.eval(0.5, 0.5),
            n.z.f.eval(0.5, 0.5),
        );
        let size = a.length();
        if !(size.is_finite() && above(size, 0.0)) {
            return None;
        }
        // unit up to `gamma(4)`
        let a = a * (1.0 / size);
        let [least, most] = along(n, a)?;
        if !above(least, 0.0) {
            return None;
        }
        let mut across = 0.0_f64;
        for v in [
            Vec3::new(0.0, a.z, -a.y),
            Vec3::new(-a.z, 0.0, a.x),
            Vec3::new(a.y, -a.x, 0.0),
        ] {
            let [lo, hi] = along(n, v)?;
            across = fmath::hypot(across, lo.abs().max(hi.abs()));
        }
        // a value at or past the exact result of the few roundings that made it
        let up = |x: f64| x + x.abs() * gamma(8);
        let down = |x: f64| x - x.abs() * gamma(8);
        let short = down(down(least) * self.len[0]);
        let long = up(up(fmath::hypot(most, across)) * self.len[1]);
        let [lo, hi] = along(n, self.d)?;
        let [c_lo, c_hi] = self.cos;
        let most = up(c_hi * if c_hi >= 0.0 { long } else { short });
        let least = down(c_lo * if c_lo >= 0.0 { short } else { long });
        Some(if lo >= most {
            Side::Within
        } else if hi < least {
            Side::Past
        } else {
            Side::Open
        })
    }
}

#[cfg(test)]
#[path = "normal_past_tests.rs"]
mod tests;
