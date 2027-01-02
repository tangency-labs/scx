// Written for solidcorex. Apache-2.0.
//! Certified bounds over an edge for the local reach (offset-loops reach slice R1, research
//! 88): the pin's `offset_executive::reach` `interval_maximum`, `plane_distance`,
//! `quadric_distance_piece` and `point_distance`, the move of a replaced face's new plane or
//! axial quadric beside a kept face.
//!
//! [`Class`] is the pin's `Exact` for what scx can bound here: a plane, or a cone (a cylinder
//! at slope zero) or sphere as [`Axial`]. scx surfaces are typed, so the pin's `exact_class`
//! (a label proved on the NURBS form) is the kind itself ([`Implicit::of`]); every other kind
//! is not bounded here and the caller reads it at stations as before.
//!
//! [`edge_maximum`] is the pin's `edge_interval_maximum`: the edge's parameters cut at its
//! knots, each piece bounded ([`Piece::Value`]) or halved until it is, then the piece with
//! the largest bound halved while that bound exceeds the largest middle value found by more
//! than the tolerance. The answer is the largest bound left, which bounds every piece. The
//! pin's control-point hull bound for a plane (`edge_maximum`, `edge_pieces`, `euclidean`)
//! is the same branch and bound here on the curve's jets
//! ([`scx_curve::Curve::enclose_derivs_over`]): the plane's signed height is linear in the
//! point, so its second-order form is exact on a straight edge, as the hull of a line's two
//! control points is.

use scx_curve::Curve;
use scx_num::certified::{gamma, unit_error};
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, round_up};
use scx_num::jet::Jet2;
use scx_num::ring::Ring;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::general::Implicit;
use scx_ssi::general::axial::{Axial, fixed, mean_value};
use scx_surface::Surface;

use super::net;

/// The most halvings of an edge's parameter interval (the pin's `MAX_INTERVAL_HALVINGS`).
const MAX_HALVINGS: usize = 40;

/// The most parameter intervals of one edge looked at (the pin's `MAX_INTERVALS`).
const MAX_PIECES: usize = 1 << 14;

/// A plane: a point on it and its normal as stored (unit to rounding, the pin's `Tangent`
/// with `normal` and `raw` one vector: scx's plane is its frame's).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Tangent {
    pub(super) point: Vec3,
    pub(super) normal: Vec3,
}

/// A surface class the move is bounded on (module docs).
#[derive(Clone, Debug)]
pub(super) enum Class {
    Plane(Tangent),
    /// The quadric and its implicit form, whose zero set lies within
    /// [`Implicit::shift`] of the kind's surface.
    Quadric(Axial, Implicit),
}

impl Class {
    /// The class of `s`: a plane, cylinder, cone or sphere; `None` for any other kind.
    pub(super) fn of(s: &Surface) -> Option<Self> {
        if let Surface::Plane(p) = s {
            let f = p.frame();
            return Some(Self::Plane(Tangent {
                point: f.origin().to_vec(),
                normal: f.z().as_vec(),
            }));
        }
        let form = Implicit::of(s)?;
        Some(Self::Quadric(form.axial()?, form))
    }
}

/// The rounding of a unit normal and a height over it, relative to the distance of the
/// point from the plane's point: the height's dot product (`gamma_4`), the difference
/// (`gamma_1`), and each normal component within [`unit_error`] of exact (`sqrt 3 < 2`).
fn height_rounding() -> f64 {
    gamma(8) + 2.0 * unit_error()
}

/// An upper bound on the distance from `x` to the plane `a` (the pin's `plane_distance`).
pub(super) fn plane_distance(x: Vec3, a: Tangent) -> f64 {
    let d = x - a.point;
    d.dot(a.normal).abs() + height_rounding() * d.length() + f64::from_bits(1)
}

/// The signed distance of `p` from `q` along its meridian, before the scale: a cone's
/// `rho - (r + t z)` with its scale `1 + t^2`, a sphere's `|v| - r` with scale one, and the
/// height `z` (zero for a sphere).
fn signed(q: &Axial, p: Vec3<Jet2>) -> (Jet2, Ivl, Ivl) {
    let c = Jet2::lift;
    match *q {
        Axial::Cone {
            origin,
            axis,
            radius,
            slope,
        } => {
            let a = fixed(axis);
            let v = p - fixed(origin);
            let h = v.dot(a);
            let pv = v - a * h;
            let rho = pv.dot(pv).sqrt();
            let t = Ivl::from(slope);
            (
                rho - (c(radius) + c(slope) * h),
                Ivl::from(1.0) + t * t,
                h.f,
            )
        }
        Axial::Sphere { centre, radius } => {
            let v = p - fixed(centre);
            (v.dot(v).sqrt() - c(radius), Ivl::from(1.0), Ivl::from(0.0))
        }
    }
}

/// What the equation leaves out of the kind's surface over the box `x`: the frame's
/// rounding ([`Implicit::shift`]) and a cone's slope, `tan` of its half angle rounded once,
/// which moves its radius by at most `|z| |t| eps` at height `z`.
fn form_pad(q: &Axial, form: &Implicit, x: [Ivl; 3], h: Ivl) -> Option<f64> {
    let b = Extent3d::from_corners(
        Point3::new(x[0].lo, x[1].lo, x[2].lo),
        Point3::new(x[0].hi, x[1].hi, x[2].hi),
    )?;
    let slope = match *q {
        Axial::Cone { slope, .. } => round_up(h.mag() * slope.abs() * f64::EPSILON),
        Axial::Sphere { .. } => 0.0,
    };
    let pad = round_up(form.shift(form.reach(&b)) + slope);
    pad.is_finite().then_some(pad)
}

/// `g` over a piece by its second-order form about the middle, `g(tm) + g'(tm) dt +
/// g''(xi) dt^2 / 2`, met with the mean-value form ([`mean_value`]). The mean-value form
/// alone leaves an excess of the order of the piece's square, where a distance nearly the
/// same all along the edge (a round moved out by its radius) halves the edge into thousands
/// of pieces before its bound comes within the tolerance; this one's excess is of the order
/// of the cube.
fn second_order(over: Jet2, mid: Jet2, dt: Ivl) -> Ivl {
    let plain = mean_value(over, mid, dt);
    let taylor = mid.f + mid.d1 * dt + over.d2 * dt.square() * Ivl::from(0.5);
    let (lo, hi) = (plain.lo.max(taylor.lo), plain.hi.min(taylor.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { plain }
}

/// A piece's bound ([`edge_maximum`]): an upper bound over the piece and a value taken at its
/// middle (which steers the halving only), or not decided there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Piece {
    Value { upper: f64, lower: f64 },
    Unknown,
}

/// The farthest the surface of `c` lies from points of the piece `over` (the pin's
/// `quadric_distance_piece` for a quadric, `plane_distance` for a plane), each by its
/// second-order form about `mid` ([`second_order`]).
fn distance_piece(c: &Class, over: Vec3<Jet2>, mid: Vec3<Jet2>, dt: Ivl) -> Piece {
    match c {
        Class::Plane(t) => {
            // the signed height `n.(p - o)` by its second-order form, then the rounding of
            // the normal and the product as `plane_distance` counts it
            let n = fixed(t.normal);
            let (d, dm) = (over - fixed(t.point), mid - fixed(t.point));
            let enclosed = second_order(d.dot(n), dm.dot(n), dt);
            let far = (d.x.f * d.x.f + d.y.f * d.y.f + d.z.f * d.z.f).sqrt().hi;
            let upper =
                round_up(round_up(enclosed.mag() + height_rounding() * far) + f64::from_bits(1));
            if !(enclosed.is_finite() && upper.is_finite()) {
                return Piece::Unknown;
            }
            Piece::Value {
                upper,
                lower: dm.dot(n).f.mig(),
            }
        }
        Class::Quadric(q, form) => {
            let ((g, scale, h), (m, _, _)) = (signed(q, over), signed(q, mid));
            let enclosed = second_order(g, m, dt);
            // the scale's root, rounded down: dividing by it rounds the bound up
            let root = scale.sqrt().lo;
            let Some(pad) = form_pad(q, form, [over.x.f, over.y.f, over.z.f], h) else {
                return Piece::Unknown;
            };
            if !(enclosed.is_finite() && root > 0.0) {
                return Piece::Unknown;
            }
            Piece::Value {
                upper: round_up(round_up(enclosed.mag() / root) + pad),
                lower: m.f.mig() / root,
            }
        }
    }
}

/// A certified upper bound on the distance from `x` to the surface of `c` (the pin's
/// `point_distance`, a moved surface's move at a vertex); `None` where it is not finite.
pub(super) fn point_distance(x: Vec3, c: &Class) -> Option<f64> {
    let d = match c {
        Class::Plane(t) => plane_distance(x, *t),
        Class::Quadric(..) => {
            let p = fixed(x);
            match distance_piece(c, p, p, Ivl::from(0.0)) {
                Piece::Value { upper, .. } => upper,
                Piece::Unknown => return None,
            }
        }
    };
    d.is_finite().then_some(d)
}

/// The point of `curve` over `t` with its rate, enclosed (the pin's `point_and_tangent`'s
/// point; the second derivative carried as the jet's).
fn point_over(curve: &Curve, t: Ivl) -> Vec3<Jet2> {
    let j = curve.enclose_derivs_over::<2>(t);
    let (p, d1, d2) = (j.point, j.d[0], j.d[1]);
    Vec3::new(
        Jet2::new(p.x, d1.x, d2.x),
        Jet2::new(p.y, d1.y, d2.y),
        Jet2::new(p.z, d1.z, d2.z),
    )
}

/// `[lo, hi]` cut at the knots of a NURBS curve inside it: one piece per polynomial span,
/// as the mean-value form needs the point and its rate continuous on each (the pin's
/// `spans`); an analytic curve's is one piece.
fn spans(curve: &Curve, lo: f64, hi: f64) -> Vec<(f64, f64, usize)> {
    let mut ends = vec![lo];
    if let Curve::Nurbs(n) = curve {
        ends.extend(n.knots().iter().copied().filter(|&k| lo < k && k < hi));
        ends.dedup();
    }
    ends.push(hi);
    ends.windows(2)
        .filter_map(|w| match *w {
            [a, b] if a < b => Some((a, b, 0)),
            _ => None,
        })
        .collect()
}

/// A bounded piece `[t0, t1]`, ordered by its bound; `halvable` false where a halving left a
/// half undecided, so the piece keeps its own bound.
#[derive(Clone, Copy, Debug)]
struct Bounded {
    upper: f64,
    t0: f64,
    t1: f64,
    depth: usize,
    halvable: bool,
}

impl PartialEq for Bounded {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o).is_eq()
    }
}

impl Eq for Bounded {}

impl PartialOrd for Bounded {
    fn partial_cmp(&self, o: &Self) -> Option<core::cmp::Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for Bounded {
    fn cmp(&self, o: &Self) -> core::cmp::Ordering {
        self.upper.total_cmp(&o.upper)
    }
}

/// A certified upper bound on the farthest the surface of `c` lies from `curve` over
/// `[lo, hi]` (module docs; the pin's `edge_interval_maximum` at `Slack::Tolerance` with
/// its `plane_distance` and `quadric_distance_piece`). `None` where a piece is still
/// undecided past [`MAX_HALVINGS`] or [`MAX_PIECES`].
pub(super) fn edge_maximum(c: &Class, curve: &Curve, lo: f64, hi: f64, tol: f64) -> Option<f64> {
    edge_maximum_by(curve, lo, hi, tol, |t, tm| {
        let (over, mid) = (point_over(curve, t), point_over(curve, Ivl::from(tm)));
        distance_piece(c, over, mid, t - Ivl::from(tm))
    })
}

/// A certified upper bound on a quantity over `curve`'s `[lo, hi]`, `piece` bounding it
/// over a parameter piece `t` about its middle `tm` (module docs; the pin's
/// `edge_interval_maximum` at `Slack::Tolerance`). `None` where a piece is still undecided
/// past [`MAX_HALVINGS`] or [`MAX_PIECES`].
pub(super) fn edge_maximum_by(
    curve: &Curve,
    lo: f64,
    hi: f64,
    tol: f64,
    mut piece: impl FnMut(Ivl, f64) -> Piece,
) -> Option<f64> {
    let mut bound_of = |t0: f64, t1: f64| match piece(Ivl::new(t0, t1), 0.5 * (t0 + t1)) {
        Piece::Value { upper, .. } if !upper.is_finite() => Piece::Unknown,
        b => b,
    };
    let halves = |t0: f64, t1: f64, depth: usize| {
        let tm = 0.5 * (t0 + t1);
        (depth < MAX_HALVINGS && t0 < tm && tm < t1).then_some(tm)
    };
    let mut undecided = spans(curve, lo, hi);
    let (mut best, mut seen) = (0.0_f64, 0_usize);
    let mut bounded = std::collections::BinaryHeap::new();
    // every piece decided
    while let Some((t0, t1, depth)) = undecided.pop() {
        seen += 1;
        match bound_of(t0, t1) {
            Piece::Value { upper, lower } => {
                best = best.max(lower);
                bounded.push(Bounded {
                    upper,
                    t0,
                    t1,
                    depth,
                    halvable: true,
                });
            }
            Piece::Unknown => {
                let tm =
                    halves(t0, t1, depth).filter(|_| seen + undecided.len() + 2 <= MAX_PIECES)?;
                undecided.push((t0, tm, depth + 1));
                undecided.push((tm, t1, depth + 1));
            }
        }
    }
    // the largest bound tightened: it bounds every piece left
    while let Some(top) = bounded.pop() {
        let tm = halves(top.t0, top.t1, top.depth).filter(|_| seen + 2 <= MAX_PIECES);
        let Some(tm) = tm.filter(|_| top.halvable && top.upper > best + tol) else {
            return Some(top.upper);
        };
        seen += 2;
        let mut parts = Vec::with_capacity(2);
        let mut decided = true;
        for (t0, t1) in [(top.t0, tm), (tm, top.t1)] {
            match bound_of(t0, t1) {
                Piece::Value { upper, lower } => {
                    best = best.max(lower);
                    parts.push(Bounded {
                        upper,
                        t0,
                        t1,
                        depth: top.depth + 1,
                        halvable: true,
                    });
                }
                Piece::Unknown => decided = false,
            }
        }
        if decided {
            bounded.extend(parts);
        } else {
            bounded.push(Bounded {
                halvable: false,
                ..top
            });
        }
    }
    // an edge with no piece (an empty interval)
    Some(0.0)
}

/// The point of `curve` over `t` and its tangent (the point's rate), each with its rate,
/// enclosed (the pin's `point_and_tangent`).
fn moving_over(curve: &Curve, t: Ivl) -> (Vec3<Jet2>, Vec3<Jet2>) {
    let j = curve.enclose_derivs_over::<3>(t);
    let (p, d1, d2, d3) = (j.point.to_vec(), j.d[0], j.d[1], j.d[2]);
    let jet = |a: Vec3<Ivl>, b: Vec3<Ivl>, c: Vec3<Ivl>| {
        Vec3::new(
            Jet2::new(a.x, b.x, c.x),
            Jet2::new(a.y, b.y, c.y),
            Jet2::new(a.z, b.z, c.z),
        )
    };
    (jet(p, d1, d2), jet(d1, d2, d3))
}

/// The trace of a plane in an edge's normal section (the pin's `Trace`): the foot `x0` of
/// the edge point on it, its squared distance `foot2` from the point, and its direction
/// `u`, unit only within rounding (a point `x0 + tau u` is `|tau| |u|` from the foot), each
/// with its rate along the edge.
#[derive(Clone, Copy, Debug)]
struct Trace {
    x0: Vec3<Jet2>,
    foot2: Jet2,
    u: Vec3<Jet2>,
}

/// The trace of the plane `a` in the normal section of the edge at `p` across its tangent
/// `t` (the pin's `plane_trace`).
fn plane_trace(p: Vec3<Jet2>, t: Vec3<Jet2>, a: Tangent) -> Option<Trace> {
    let nu = fixed(a.normal);
    let h = (fixed(a.point) - p).dot(nu);
    section_trace(p, t, nu, h)
}

/// The trace of the plane `nu.(x - p) = h` in the normal section at `p` across `t` (the
/// pin's `section_trace`): the line along `d = nu x t` whose point nearest `p` is
/// `x0 = p + h (s nu - c t) / |d|^2` (`c = nu.t`, `s = t.t`), at
/// `|x0 - p|^2 = h^2 s / |d|^2`.
/// `None` where `|d|^2` is not certified apart from zero (the section within rounding of
/// parallel to the plane).
fn section_trace(p: Vec3<Jet2>, t: Vec3<Jet2>, nu: Vec3<Jet2>, h: Jet2) -> Option<Trace> {
    let c = nu.dot(t);
    let s = t.dot(t);
    let d = nu.cross(t);
    let dd = d.dot(d);
    if !dd.f.is_positive() {
        return None;
    }
    let x0 = p + (nu * s - t * c) * (h / dd);
    let length = dd.sqrt();
    Some(Trace {
        x0,
        foot2: h * h * s / dd,
        u: d * (Jet2::lift(1.0) / length),
    })
}

fn values(a: Vec3<Jet2>) -> Vec3<Ivl> {
    a.map(|x| x.f)
}

fn rates(a: Vec3<Jet2>) -> Vec3<Ivl> {
    a.map(|x| x.d1)
}

fn numbers(a: Vec3<Ivl>) -> Vec3 {
    a.map(Ivl::mid)
}

/// The reach over a piece where the plane `a` and the net meet in the edge's normal
/// sections (the pin's `plane_net_piece`): the plane's trace `x0(t) + tau u(t)` meets the
/// net at a `tau` proved for every section ([`net::line_meets_piece`]),
/// `sqrt(|x0 - p|^2 + tau^2 |u|^2)` from the edge point; the same at the middle steers the
/// halving.
///
/// The pin takes the linear predictor on a closed net and its plain box form
/// (`line_meets`) on an open one; the predictor proves the same root with a residual box of
/// the order of the piece's square, so it serves both here.
fn plane_net_piece(
    over: &(Vec3<Jet2>, Vec3<Jet2>),
    mid: &(Vec3<Jet2>, Vec3<Jet2>),
    dt: Ivl,
    a: Tangent,
    n: &net::Net<'_>,
    guess: &mut net::Guess,
) -> Piece {
    let (Some(line), Some(mline)) = (plane_trace(over.0, over.1, a), plane_trace(mid.0, mid.1, a))
    else {
        return Piece::Unknown;
    };
    let centred = |a: Vec3<Jet2>, m: Vec3<Jet2>| {
        Vec3::new(
            mean_value(a.x, m.x, dt),
            mean_value(a.y, m.y, dt),
            mean_value(a.z, m.z, dt),
        )
    };
    let u_over = centred(line.u, mline.u);
    let piece = net::LinePiece {
        x0_mid: values(mline.x0),
        u_mid: values(mline.u),
        x0_over: centred(line.x0, mline.x0),
        dx0_over: rates(line.x0),
        u_over,
        du_over: rates(line.u),
        mid_x0: numbers(values(mline.x0)),
        mid_u: numbers(values(mline.u)),
        mid_dx0: numbers(rates(mline.x0)),
        mid_du: numbers(rates(mline.u)),
        dt,
    };
    let Some((tau, tau_mid)) = net::line_meets_piece(n, &piece, guess) else {
        return Piece::Unknown;
    };
    // `|x0 + tau u - p|^2 = |x0 - p|^2 + tau^2 |u|^2` (`u` across the foot)
    let foot2 = mean_value(line.foot2, mline.foot2, dt).hi.max(0.0);
    let along = Ivl::from(tau.mag()) * Ivl::from(net::length_bound(u_over));
    let upper = (Ivl::from(foot2) + along * along).sqrt().hi;
    let lower = tau_mid.map_or(0.0, |t| {
        (mline.foot2.f.lo.max(0.0) + t.mig() * t.mig()).sqrt()
    });
    if upper.is_finite() {
        Piece::Value { upper, lower }
    } else {
        Piece::Unknown
    }
}

/// The reach over a piece where the quadric `q` and the net meet in the edge's normal
/// sections (the pin's `quadric_net_piece`, [`net::section_quadric_meets`]), the meeting on
/// the quadric's equation as the pin takes it.
fn quadric_net_piece(
    over: &(Vec3<Jet2>, Vec3<Jet2>),
    mid: &(Vec3<Jet2>, Vec3<Jet2>),
    dt: Ivl,
    q: &Axial,
    n: &net::Net<'_>,
    guess: &mut net::Guess,
) -> Piece {
    let moving = |&(p, t): &(Vec3<Jet2>, Vec3<Jet2>)| net::Moving {
        p: values(p),
        p_rate: rates(p),
        t: values(t),
        t_rate: rates(t),
    };
    match net::section_quadric_meets(n, q, &moving(over), &moving(mid), dt, guess) {
        Some((upper, lower)) => Piece::Value { upper, lower },
        None => Piece::Unknown,
    }
}

/// A certified upper bound on how far from `curve`'s `[lo, hi]` the new surface of class
/// `c` meets the kept net `n` in the edge's normal sections (the pin's reach for a plane
/// and a net, or a quadric and a net, by `edge_interval_maximum`); `guess` starts Newton
/// from the edge's start on the net. `None` where a piece is still undecided past the caps.
pub(super) fn edge_reach(
    c: &Class,
    n: &net::Net<'_>,
    curve: &Curve,
    lo: f64,
    hi: f64,
    tol: f64,
    guess: &mut net::Guess,
) -> Option<f64> {
    edge_maximum_by(curve, lo, hi, tol, |t, tm| {
        let (over, mid) = (moving_over(curve, t), moving_over(curve, Ivl::from(tm)));
        let dt = t - Ivl::from(tm);
        match c {
            Class::Plane(a) => plane_net_piece(&over, &mid, dt, *a, n, guess),
            Class::Quadric(q, _) => quadric_net_piece(&over, &mid, dt, q, n, guess),
        }
    })
}

#[cfg(test)]
mod tests;
