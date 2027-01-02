// Written for solidcorex. Apache-2.0.
//! The certificates of an order-2 fill at a corner of any mix of convexity (PF901 group 16; the
//! pin's `blend_setback/saddle.rs`, and `containment_kept` and `plane_bound` of its
//! `blend_setback.rs`). Everything here is decided by Bernstein coefficients on pieces halved
//! each way at most [`DEPTH`] times; nothing is sampled.
//!
//! - **No fold** ([`faces_one_way`]). With `S = X / w`, `(S_u x S_v) . d` has the sign of
//!   `E = d . (w X_u x X_v + w_v X x X_u + w_u X_v x X)` where `w > 0`. `E` proved at least
//!   `1e-9` of its largest coefficient over the whole patch, or at most its negative, makes the
//!   normal regular and of one sign against `d`: the outward normal of the patch's round (the
//!   bisector of its faces' normals), or of the corner for an interior part. Every patch has
//!   one sign, so the fill faces one way.
//! - **Off the faces** ([`clear_of_faces`]). Where the rounds on both sides of a face are of
//!   one convexity, the whole fill lies on the material's side of it (out of it at a concave
//!   one) within the tolerance, by the patches' hull or, past it, by the distance's own
//!   coefficients. A face between a convex and a concave round has no such side: the concave
//!   round rises off it where the convex one dips below (Varady and Rockwood 1997, §5, on
//!   setback vertex blending). There the fill must not reach the part of the face that is kept,
//!   and each piece is proved off it one of three ways: (a) beside a spring curve's half, its
//!   cross derivative in the plane points into the hole; (b) it lies on the vertex's side of
//!   the rails that bound the kept part, of both where the face's angle at the vertex is
//!   reflex, else of one; (c) it is the interior part's corner at the face's base point, on the
//!   hole's side of the spring curve's tangent there.

use scx_algo::bernstein::{Bernstein2, Bernstein3};
use scx_num::certified::gamma;
use scx_num::vector3d::{Point3, Vec3};

use super::{FacePlane, FillSide, HomNet, Work, algebra, with_next};
use crate::fill::{FillError, defect};

/// How many times a piece is halved each way.
const DEPTH: usize = 6;

/// The polynomial halved each way: `[u half][v half]`.
fn quarters(f: &Bernstein2) -> [[Bernstein2; 2]; 2] {
    let (low, high) = f.split_u(0.5);
    [low, high].map(|h| {
        let (low, high) = h.split_v(0.5);
        [low, high]
    })
}

/// `p . d`.
fn along(p: &Bernstein3, d: Vec3) -> Result<Bernstein2, FillError> {
    let s = p.x.scale(d.x).add_scaled(&p.y, d.y).map_err(algebra)?;
    s.add_scaled(&p.z, d.z).map_err(algebra)
}

/// `E`, of the sign of `(S_u x S_v) . d` (module docs).
fn normal_along(net: &HomNet, d: Vec3) -> Result<Bernstein2, FillError> {
    let (x, w) = net.polynomials()?;
    let (xu, xv) = (x.deriv_u(), x.deriv_v());
    let term = |a: &Bernstein3, b: &Bernstein3, w: &Bernstein2| {
        let c = along(&a.cross(b).map_err(algebra)?, d)?;
        c.mul(w).map_err(algebra)
    };
    let sum = term(&xu, &xv, &w)?.add(&term(&x, &xu, &w.deriv_v())?);
    let sum = sum.map_err(algebra)?.add(&term(&xv, &x, &w.deriv_u())?);
    sum.map_err(algebra)
}

/// Whether `f >= 0` on the whole square, proved. A corner's coefficient is a value of `f`, so
/// a negative one ends it.
fn nowhere_negative(f: Bernstein2, work: &mut Work<'_>) -> Result<bool, FillError> {
    let mut pieces = vec![(f, DEPTH)];
    while let Some((f, depth)) = pieces.pop() {
        work.unit()?;
        if f.min_coefficient() >= 0.0 {
            continue;
        }
        let (_, q) = f.degrees();
        let c = f.coefficients();
        let ends = c.len().checked_sub(q + 1);
        let corners = [Some(0), Some(q), ends, c.len().checked_sub(1)];
        let value = |i: &Option<usize>| i.and_then(|i| c.get(i)).is_some_and(|x| *x >= 0.0);
        if depth == 0 || !corners.iter().all(value) {
            return Ok(false);
        }
        pieces.extend(quarters(&f).into_iter().flatten().map(|f| (f, depth - 1)));
    }
    Ok(true)
}

/// The side the patch's normal is proved to keep against `d` over its whole square (module
/// docs): `Some(true)` with it, `Some(false)` against it, `None` neither.
pub(crate) fn proved_side(
    net: &HomNet,
    d: Vec3,
    work: &mut Work<'_>,
) -> Result<Option<bool>, FillError> {
    let e = normal_along(net, d)?;
    let margin = 1e-9 * e.max_abs_coefficient();
    if margin > 0.0 {
        let margin = Bernstein2::constant(-margin);
        for (with, sign) in [(true, 1.0), (false, -1.0)] {
            let f = e.scale(sign).add(&margin).map_err(algebra)?;
            if nowhere_negative(f, work)? {
                return Ok(Some(with));
            }
        }
    }
    Ok(None)
}

/// Whether every patch of the fill of `sides` is proved regular and facing one way against its
/// round's, or the corner's, outward normal (module docs).
pub(crate) fn faces_one_way(
    sides: &[FillSide],
    nets: &[HomNet],
    work: &mut Work<'_>,
) -> Result<bool, FillError> {
    let corner = sides.iter().fold(Vec3::ZERO, |s, x| s + x.face.normal);
    let outward = with_next(sides)
        .map(|(_, [a, b])| a.normal + b.normal)
        .chain(sides.iter().map(|_| corner));
    let mut facing = None;
    for (net, d) in nets.iter().zip(outward) {
        let Some(d) = d.normalized() else {
            return Ok(false);
        };
        let side = proved_side(net, d.as_vec(), work)?;
        if side.is_none() || facing.is_some_and(|f| Some(f) != side) {
            return Ok(false);
        }
        facing = side;
    }
    Ok(true)
}

/// Whether the fill of `sides` round `vertex` is proved, within `tolerance`, on the material's
/// side of each face between rounds of one convexity and off the kept part of each face between
/// rounds of two (module docs).
pub(crate) fn clear_of_faces(
    sides: &[FillSide],
    nets: &[HomNet],
    vertex: Point3,
    tolerance: f64,
    work: &mut Work<'_>,
) -> Result<bool, FillError> {
    let convex = sides
        .iter()
        .zip(nets)
        .map(|(s, net)| Ok(s.face.distance(net.first(0.0, 0.5)?.0) < 0.0))
        .collect::<Result<Vec<bool>, FillError>>()?;
    let before = convex.iter().cycle().skip(sides.len().saturating_sub(1));
    for (m, ((side, &after), &before)) in sides.iter().zip(&convex).zip(before).enumerate() {
        let clear = if before == after {
            let out = if after { 1.0 } else { -1.0 };
            let mut within = true;
            for net in nets {
                within = within && past_plane(net, side.face, out, tolerance, work)? <= tolerance;
            }
            within
        } else {
            clear_of_kept_face(nets, m, side.face, vertex, tolerance, work)?
        };
        if !clear {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A bound of how far the patch stands past `face`, on its outer side at `out` 1 and its inner
/// one at -1: its net's where that is within `tolerance`, else the distance's own.
///
/// The distance is `f / w`, both polynomials, so on a piece it is at most the largest ratio of
/// their coefficients. With `M` the largest `w_k sum_c |P_kc - O_c| |N_c|` and
/// `K = 8 + 6 (p + q)`, a coefficient of `f` is computed in 8 operations on terms of at most
/// `M` and a halving takes a rounded sum a degree, so each piece's coefficients are within
/// `gamma_K M` of their exact values and its weights within a relative `gamma_K`: the ratio
/// moves at most `3 gamma_(K + 2) M / (w_min (1 - gamma_K))`, which is added.
pub(crate) fn past_plane(
    net: &HomNet,
    face: FacePlane,
    out: f64,
    tolerance: f64,
    work: &mut Work<'_>,
) -> Result<f64, FillError> {
    let (mut f, mut most, mut least) = (Vec::with_capacity(net.pts.len()), 0.0_f64, f64::INFINITY);
    let mut hull = f64::NEG_INFINITY;
    for &[x, y, z, w] in &net.pts {
        let d = Point3::new(x / w, y / w, z / w) - face.point;
        let n = face.normal;
        most = most.max(w * (d.x * n.x).abs() + w * (d.y * n.y).abs() + w * (d.z * n.z).abs());
        least = least.min(w);
        let distance = out * d.dot(n);
        hull = hull.max(distance);
        f.push(w * distance);
    }
    if hull <= tolerance {
        return Ok(hull);
    }
    let ops = 8 + DEPTH * (net.p + net.q);
    let shrink = 1.0 - gamma(ops);
    if !(least > 0.0 && shrink > 0.0) {
        return Ok(f64::INFINITY);
    }
    let rounding = 3.0 * gamma(ops + 2) * most / (least * shrink);
    let f = Bernstein2::new(net.p, net.q, f).map_err(algebra)?;
    let (_, w) = net.polynomials()?;
    let mut worst = f64::NEG_INFINITY;
    let mut pieces = vec![(f, w, DEPTH)];
    while let Some((f, w, depth)) = pieces.pop() {
        work.unit()?;
        if w.min_coefficient() <= 0.0 {
            return Ok(f64::INFINITY);
        }
        let ratios = f.coefficients().iter().zip(w.coefficients());
        let hull = ratios.fold(f64::NEG_INFINITY, |m, (f, w)| m.max(f / w));
        if depth == 0 || hull + rounding <= tolerance {
            worst = worst.max(hull);
            continue;
        }
        let parts = quarters(&f).into_iter().flatten();
        let parts = parts.zip(quarters(&w).into_iter().flatten());
        pieces.extend(parts.map(|(f, w)| (f, w, depth - 1)));
    }
    Ok(worst + rounding)
}

/// A line in a face's plane, through `p` along `t`, and the side of it asked: `sign` times the
/// sign of `(x - p) x t . n` there is positive.
struct Line {
    p: Point3,
    t: Vec3,
    n: Vec3,
    sign: f64,
}

impl Line {
    /// The line with the side `x` lies on; `None` where it is on the line.
    fn toward(p: Point3, t: Vec3, n: Vec3, x: Point3) -> Option<Self> {
        let line = Self { p, t, n, sign: 1.0 };
        let sign = sign(line.side(x))?;
        Some(Self { sign, ..line })
    }

    fn side(&self, x: Point3) -> f64 {
        self.sign * (x - self.p).cross(self.t).dot(self.n)
    }

    /// The side times the weight over the patch, widened by `tolerance`: nonnegative where the
    /// patch lies on the side asked.
    fn form(&self, net: &HomNet, tolerance: f64) -> Result<Bernstein2, FillError> {
        let c = net.pts.iter().map(|&[x, y, z, w]| {
            let from = Vec3::new(x, y, z) - (self.p - Point3::ORIGIN) * w;
            self.sign * from.cross(self.t).dot(self.n) + tolerance * w
        });
        Bernstein2::new(net.p, net.q, c.collect()).map_err(algebra)
    }
}

/// 1 or -1; `None` for zero and for no number.
fn sign(x: f64) -> Option<f64> {
    (x.abs() > 0.0).then(|| x.signum())
}

/// A piece of a patch and what it is proved by.
struct Piece {
    /// The vertex's side of the rail of the round after the face, and of the one before.
    rails: [Bernstein2; 2],
    /// On the interior part's piece at the base point, the hole's side of the spring curve's
    /// tangent there.
    tangent: Option<Bernstein2>,
    /// On a piece beside a spring half, the cross derivative toward the hole.
    cross: Option<Bernstein2>,
    depth: usize,
}

/// Whether the fill is proved off the kept part of `face`, the one before setback patch `m`:
/// that patch's side `v = 0`, the side `v = 1` of the patch before and the corner `(1, 1)` of
/// interior part `m` are on it (module docs). `false` too where its rails or its spring curve
/// are degenerate at `vertex`.
pub(crate) fn clear_of_kept_face(
    nets: &[HomNet],
    m: usize,
    face: FacePlane,
    vertex: Point3,
    tolerance: f64,
    work: &mut Work<'_>,
) -> Result<bool, FillError> {
    let n = nets.len() / 2;
    let previous = (m + n).checked_sub(1).map_or(0, |i| i % n.max(1));
    let (Some(after), Some(before)) = (nets.get(m), nets.get(previous)) else {
        return Err(defect("a face of the fill"));
    };
    let normal = face.normal;
    // the rails, along the spring curve's ends, and its tangent at the base point
    let line = |net: &HomNet, u: f64, v: f64| -> Result<Option<Line>, FillError> {
        let (p, t, _) = net.first(u, v)?;
        Ok(Line::toward(p, t, normal, vertex))
    };
    // the hole's side across each spring half, from its middle toward the vertex: along v on
    // the patch after the face, against it on the one before
    let hole = |net: &HomNet, v: f64| -> Result<Option<f64>, FillError> {
        let (p, t, _) = net.first(0.5, v)?;
        Ok(sign(t.cross(vertex - p).dot(normal)))
    };
    let (Some(a), Some(b), Some(c)) = (
        line(after, 0.0, 0.0)?,
        line(before, 0.0, 1.0)?,
        line(after, 1.0, 0.0)?,
    ) else {
        return Ok(false);
    };
    let (Some(hole_after), Some(hole_before)) = (hole(after, 0.0)?, hole(before, 1.0)?) else {
        return Ok(false);
    };
    // the other rail's end on the vertex's side of this one: the face's kept part then lies
    // past either rail, else past both
    let reflex = a.side(b.p) > 0.0;
    for (i, net) in nets.iter().enumerate() {
        // the half of a patch beside the spring, and the hole's side there
        let spring = if i == m {
            Some((0, hole_after))
        } else if i == previous {
            Some((1, -hole_before))
        } else {
            None
        };
        let cross = match spring {
            Some((_, side)) => Some(normal_along(net, normal)?.scale(side)),
            None => None,
        };
        let tangent = if i == n + m {
            Some(c.form(net, tolerance)?)
        } else {
            None
        };
        let mut pieces = vec![Piece {
            rails: [a.form(net, tolerance)?, b.form(net, tolerance)?],
            tangent,
            cross,
            depth: DEPTH,
        }];
        while let Some(piece) = pieces.pop() {
            work.unit()?;
            let [a, b] = piece.rails.each_ref().map(|f| f.min_coefficient() >= 0.0);
            let rails = if reflex { a && b } else { a || b };
            let beside = piece.cross.as_ref();
            let tangent = piece.tangent.as_ref();
            if rails
                || beside.is_some_and(|f| f.min_coefficient() > 0.0)
                || tangent.is_some_and(|f| f.min_coefficient() >= 0.0)
            {
                continue;
            }
            if piece.depth == 0 {
                return Ok(false);
            }
            let [a, b] = piece.rails.each_ref().map(quarters);
            let mut tangent = piece.tangent.as_ref().map(quarters);
            let mut cross = piece.cross.as_ref().map(quarters);
            for (hu, (a, b)) in a.into_iter().zip(b).enumerate() {
                for (hv, (a, b)) in a.into_iter().zip(b).enumerate() {
                    let take = |q: &mut Option<[[Bernstein2; 2]; 2]>| {
                        let f = q.as_mut()?.get_mut(hu)?.get_mut(hv)?;
                        Some(core::mem::replace(f, Bernstein2::constant(0.0)))
                    };
                    let at_base = hu == 1 && hv == 1;
                    let at_spring = spring.is_some_and(|(half, _)| half == hv);
                    pieces.push(Piece {
                        rails: [a, b],
                        tangent: take(&mut tangent).filter(|_| at_base),
                        cross: take(&mut cross).filter(|_| at_spring),
                        depth: piece.depth - 1,
                    });
                }
            }
        }
    }
    Ok(true)
}

/// Whether every patch of a radial star fill (`2n` quads around `C`) is proved regular and
/// facing one way against its adjacent round's outward normal bisector.
pub(crate) fn star_faces_one_way(
    sides: &[FillSide],
    nets: &[HomNet],
    work: &mut Work<'_>,
) -> Result<bool, FillError> {
    let n = sides.len();
    let mut facing = None;
    for (k, net) in nets.iter().enumerate() {
        let m = if k % 2 == 0 { k / 2 } else { (k / 2 + 1) % n };
        let (Some(a), Some(b)) = (sides.get(m), sides.get((m + 1) % n)) else {
            return Err(defect("a round of the radial star fill"));
        };
        let Some(d) = (a.face.normal + b.face.normal).normalized() else {
            return Ok(false);
        };
        let side = proved_side(net, d.as_vec(), work)?;
        if side.is_none() || facing.is_some_and(|f| Some(f) != side) {
            return Ok(false);
        }
        facing = side;
    }
    Ok(true)
}

/// Whether a radial star fill around `vertex` is proved, within `tolerance`, on the material's
/// side of each same-convexity face and off the kept part of each mixed-convexity face.
pub(crate) fn star_clear_of_faces(
    sides: &[FillSide],
    nets: &[HomNet],
    vertex: Point3,
    tolerance: f64,
    work: &mut Work<'_>,
) -> Result<bool, FillError> {
    let n = sides.len();
    let convex = sides
        .iter()
        .enumerate()
        .map(|(m, s)| {
            let net = nets.get(2 * m).ok_or(defect("a radial star patch"))?;
            Ok(s.face.distance(net.first(1.0, 0.0)?.0) < 0.0)
        })
        .collect::<Result<Vec<bool>, FillError>>()?;
    let before = convex.iter().cycle().skip(n.saturating_sub(1));
    for (f, ((side, &after), &before)) in sides.iter().zip(&convex).zip(before).enumerate() {
        let clear = if before == after {
            let out = if after { 1.0 } else { -1.0 };
            let mut within = true;
            for net in nets {
                within = within && past_plane(net, side.face, out, tolerance, work)? <= tolerance;
            }
            within
        } else {
            star_clear_of_kept_face(nets, f, side.face, vertex, tolerance, work)?
        };
        if !clear {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Radial-star counterpart of [`clear_of_kept_face`]. Face `f` meets even quad `2*(f-1)` along
/// `v = 1` (with `B_f` at `(0, 1)` and `R_{f-1,1}` at `(1, 1)`) and odd quad `2*(f-1)+1` along
/// `u = 1` (with `B_f` at `(1, 0)` and `R_{f,0}` at `(1, 1)`).
fn star_clear_of_kept_face(
    nets: &[HomNet],
    f: usize,
    face: FacePlane,
    vertex: Point3,
    tolerance: f64,
    work: &mut Work<'_>,
) -> Result<bool, FillError> {
    let m2 = nets.len();
    let n = m2 / 2;
    let m_prev = (f + n - 1) % n;
    let even_idx = 2 * m_prev;
    let odd_idx = (even_idx + 1) % m2;
    let (Some(even), Some(odd)) = (nets.get(even_idx), nets.get(odd_idx)) else {
        return Err(defect("a face of the radial star fill"));
    };
    let normal = face.normal;
    let rail_even = {
        let (p, t, _) = even.first(1.0, 1.0)?;
        Line::toward(p, t, normal, vertex)
    };
    let rail_odd = {
        let (p, _, t) = odd.first(1.0, 1.0)?;
        Line::toward(p, t, normal, vertex)
    };
    let mid_tan = {
        let (p, t, _) = even.first(0.0, 1.0)?;
        Line::toward(p, t, normal, vertex)
    };
    let hole_even = {
        let (p, t, _) = even.first(0.5, 1.0)?;
        sign(t.cross(vertex - p).dot(normal))
    };
    let hole_odd = {
        let (p, _, t) = odd.first(1.0, 0.5)?;
        sign(t.cross(vertex - p).dot(normal))
    };
    let (Some(a), Some(b), Some(c), Some(h_even), Some(h_odd)) =
        (rail_even, rail_odd, mid_tan, hole_even, hole_odd)
    else {
        return Ok(false);
    };
    let reflex = a.side(b.p) > 0.0;
    for (i, net) in nets.iter().enumerate() {
        let spring_mode = if i == even_idx {
            // Spring is v = 1; interior is -S_v, so -(S_u x S_v).n matches h_even.
            Some((false, -h_even))
        } else if i == odd_idx {
            // Spring is u = 1; interior is -S_u, so +(S_u x S_v).n matches h_odd.
            Some((true, h_odd))
        } else {
            None
        };
        let cross = match spring_mode {
            Some((_, s)) => Some(normal_along(net, normal)?.scale(s)),
            None => None,
        };
        let tangent = if i == even_idx || i == odd_idx {
            Some(c.form(net, tolerance)?)
        } else {
            None
        };
        let mut pieces = vec![Piece {
            rails: [a.form(net, tolerance)?, b.form(net, tolerance)?],
            tangent,
            cross,
            depth: DEPTH,
        }];
        while let Some(piece) = pieces.pop() {
            work.unit()?;
            let [ra, rb] = piece.rails.each_ref().map(|ff| ff.min_coefficient() >= 0.0);
            let rails = if reflex { ra && rb } else { ra || rb };
            if rails
                || piece
                    .cross
                    .as_ref()
                    .is_some_and(|ff| ff.min_coefficient() > 0.0)
                || piece
                    .tangent
                    .as_ref()
                    .is_some_and(|ff| ff.min_coefficient() >= 0.0)
            {
                continue;
            }
            if piece.depth == 0 {
                return Ok(false);
            }
            let [qa, qb] = piece.rails.each_ref().map(quarters);
            let mut tangent = piece.tangent.as_ref().map(quarters);
            let mut cross = piece.cross.as_ref().map(quarters);
            for (hu, (qa_u, qb_u)) in qa.into_iter().zip(qb).enumerate() {
                for (hv, (ra_uv, rb_uv)) in qa_u.into_iter().zip(qb_u).enumerate() {
                    let take = |q: &mut Option<[[Bernstein2; 2]; 2]>| {
                        let ff = q.as_mut()?.get_mut(hu)?.get_mut(hv)?;
                        Some(core::mem::replace(ff, Bernstein2::constant(0.0)))
                    };
                    let at_base = match spring_mode {
                        Some((false, _)) => hu == 0 && hv == 1,
                        Some((true, _)) => hu == 1 && hv == 0,
                        None => false,
                    };
                    let at_spring = match spring_mode {
                        Some((false, _)) => hv == 1,
                        Some((true, _)) => hu == 1,
                        None => false,
                    };
                    pieces.push(Piece {
                        rails: [ra_uv, rb_uv],
                        tangent: take(&mut tangent).filter(|_| at_base),
                        cross: take(&mut cross).filter(|_| at_spring),
                        depth: piece.depth - 1,
                    });
                }
            }
        }
    }
    Ok(true)
}
