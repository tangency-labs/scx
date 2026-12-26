// Written for solidcorex. Apache-2.0.
//! Two NURBS patches of one plane (row PF2277), one of them a rectangle net: answered as the
//! plane and the other patch are ([`section`](super::section)), so a pair of flat NURBS faces
//! of one plane is answered as the same faces given as planes: the piece they share, a
//! degenerate one where they only share an edge (the pin's `two_coplanar_squares_sharing_an_edge_graze_in_that_edge`,
//! #27908, answers that edge as a tangent curve; both patches are one surface there, so here it
//! is the coincident piece, as for two planes).
//!
//! # The rectangle net as a plane
//!
//! A net of degree 1 both ways, two by two points, polynomial (or with one weight throughout),
//! is the bilinear map of its four corners `p00, p10, p01, p11` over `[u0, u1] x [v0, v1]`. With
//! `a = p10 - p00`, `b = p01 - p00`, the plane through `p00` with `x` along `a` and `z` along
//! `a x b` ([`Frame::new`]) maps `(X, Y)` to `p00 + X x + Y y`; read at `X = |a| s`,
//! `Y = |b| t` (`s`, `t` the fractions of the knot spans), it is bilinear in `(s, t)` too, so
//! the two differ by a bilinear map whose largest length over the square is at a corner. That
//! largest corner distance `d` (the net's skew, twist and rounding against the plane, in
//! intervals) is held to a quarter of the coincidence, as [`shared_rims`] holds its strips, with
//! what the products a rational net is made of stand off its points ([`NurbsSurface::as_polynomial`],
//! row PF9014) and what an extent past the net's knots adds to both: the plane read so is the net to
//! within it, and the uvs map back exactly by the inverse affine map.
//!
//! The other patch is taken where the whole net lies within a quarter of the coincidence of
//! that plane over the extent asked ([`Plane::holds_over`]: its weights positive, its stored points so near,
//! and what it goes on as past its knots), so the two are one
//! plane to within the coincidence. Only a coincident or an empty answer is taken; anything
//! else, and a pair the section does not answer, goes on as before.
//!
//! [`shared_rims`]: crate::general

use std::sync::Arc;

use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Closed, Plane, Surface};

use super::section::{Order, section};
use super::{Intersection, Overlap};

/// A rectangle net read as a plane: the net at `(u, v)` is the plane at
/// `((u - at[0]) scale[0], (v - at[1]) scale[1])` (module docs).
struct Flat {
    plane: Plane,
    at: [f64; 2],
    scale: [f64; 2],
}

impl Flat {
    /// `n` as a plane, where it is a rectangle net within `bar` of the plane read so over `e`; `None`
    /// otherwise.
    fn of(n: &NurbsSurface<3>, e: &Extent2d, bar: f64) -> Option<Self> {
        if n.degree(ParamAxis::U) != 1 || n.degree(ParamAxis::V) != 1 {
            return None;
        }
        let net = n.points();
        if net.nrows() != 2 || net.ncols() != 2 {
            return None;
        }
        if n.weights()
            .is_some_and(|w| !w.points().iter().all(|&w| w > 0.0))
        {
            return None;
        }
        // how far the net's points stand from the stored products it is made of
        let (_, apart) = n.as_polynomial()?;
        let span = |axis| {
            let k = n.knots(axis);
            Some((*k.first()?, *k.last()?))
        };
        let ((u0, u1), (v0, v1)) = (span(ParamAxis::U)?, span(ParamAxis::V)?);
        let p = |i, j| {
            net.get(i, j)
                .filter(|q| q.iter().all(|x| x.is_finite()))
                .map(|q| Point3::new(q[0], q[1], q[2]))
        };
        let (p00, p10, p01, p11) = (p(0, 0)?, p(1, 0)?, p(0, 1)?, p(1, 1)?);
        let (a, b) = (p10 - p00, p01 - p00);
        let frame = Frame::new(p00, a.cross(b), a)?;
        let (la, lb) = (a.length(), b.length());
        let scale = [la / (u1 - u0), lb / (v1 - v0)];
        if !(scale[0].is_finite() && scale[0] > 0.0 && scale[1].is_finite() && scale[1] > 0.0) {
            return None;
        }
        let (x, y) = (*frame.x(), *frame.y());
        // Each corner's distance from the plane's point at its uv, enclosed.
        let off = |q: Point3, s: f64, t: f64| {
            let c = |q: f64, o: f64, x: f64, y: f64| {
                Ivl::from(q)
                    - Ivl::from(o)
                    - Ivl::from(la) * Ivl::from(s) * Ivl::from(x)
                    - Ivl::from(lb) * Ivl::from(t) * Ivl::from(y)
            };
            let d = [
                c(q.x, p00.x, x.x, y.x),
                c(q.y, p00.y, x.y, y.y),
                c(q.z, p00.z, x.z, y.z),
            ];
            d.iter().map(|d| d.mag() * d.mag()).sum::<f64>().sqrt()
        };
        let d = off(p10, 1.0, 0.0)
            .max(off(p01, 0.0, 1.0))
            .max(off(p11, 1.0, 1.0));
        // Past the net's knots the two part on: a difference of `d` at the corners is at most
        // `(1 + 2 t)` times that a fraction `t` of the span past them, along each direction.
        let run_on = |lo: f64, hi: f64, (from, to): (f64, f64)| {
            let past = (Ivl::from(from) - Ivl::from(lo))
                .hi
                .max((Ivl::from(hi) - Ivl::from(to)).hi)
                .max(0.0);
            Ivl::from(1.0) + Ivl::from(2.0) * Ivl::from(past) / (Ivl::from(to) - Ivl::from(from))
        };
        let grown = run_on(e.x_min(), e.x_max(), (u0, u1)) * run_on(e.y_min(), e.y_max(), (v0, v1));
        // `sqrt` rounds: room for it. A NaN is not within.
        let off = Ivl::from(d * (1.0 + 4.0 * f64::EPSILON)) + Ivl::from(apart);
        let within = (off * grown).hi <= bar;
        if !within {
            return None;
        }
        Some(Self {
            plane: Plane::new(frame),
            at: [u0, v0],
            scale,
        })
    }

    /// The plane's extent over the net's `e`.
    fn extent(&self, e: &Extent2d) -> Option<Extent2d> {
        let (lo, hi) = (e.min(), e.max());
        Extent2d::from_bounds(
            (lo.x - self.at[0]) * self.scale[0],
            (lo.y - self.at[1]) * self.scale[1],
            (hi.x - self.at[0]) * self.scale[0],
            (hi.y - self.at[1]) * self.scale[1],
        )
    }

    /// The net's uv at the plane's `q`, inside `e`.
    fn back(&self, q: Point2, e: &Extent2d) -> Point2 {
        let (lo, hi) = (e.min(), e.max());
        Point2::new(
            (self.at[0] + q.x / self.scale[0]).clamp(lo.x, hi.x),
            (self.at[1] + q.y / self.scale[1]).clamp(lo.y, hi.y),
        )
    }
}

/// Where two NURBS patches of one plane meet, one of them a rectangle net (module docs):
/// `None` where the pair is not such, or the section answers neither a coincident piece nor
/// nothing. Two patches of one net are left to that net's own answer.
pub(super) fn coplanar(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: Length,
    res: Resolution,
) -> Option<Intersection> {
    let (Surface::Nurbs(na), Surface::Nurbs(nb)) = (a, b) else {
        return None;
    };
    if Arc::ptr_eq(na, nb) || na == nb {
        return None;
    }
    let bar = 0.25 * tol.mm();
    for flat_first in [true, false] {
        let (fl, fe, other, on, oe) = if flat_first {
            (na, ae, b, nb, be)
        } else {
            (nb, be, a, na, ae)
        };
        let Some(f) = Flat::of(fl, fe, bar) else {
            continue;
        };
        if !f.plane.holds_over(on, oe, Length::from_mm(bar)) {
            continue;
        }
        let pe = f.extent(fe)?;
        let answer = if flat_first {
            section(
                other,
                oe,
                &f.plane,
                &pe,
                tol,
                res,
                Order::PlaneFirst,
                super::Rims::default(),
                super::Beyond::default(),
            )
            .map(Intersection::swapped)
        } else {
            section(
                other,
                oe,
                &f.plane,
                &pe,
                tol,
                res,
                Order::PlaneSecond,
                super::Rims::default(),
                super::Beyond::default(),
            )
        };
        match answer {
            Closed::Solved(Intersection::Coincident(pieces)) => {
                return Some(Intersection::Coincident(
                    pieces
                        .into_iter()
                        .map(|o| {
                            let back =
                                |q: Vec<Point2>| q.into_iter().map(|q| f.back(q, fe)).collect();
                            if flat_first {
                                Overlap {
                                    on_a: back(o.on_a),
                                    on_b: o.on_b,
                                }
                            } else {
                                Overlap {
                                    on_a: o.on_a,
                                    on_b: back(o.on_b),
                                }
                            }
                        })
                        .collect(),
                ));
            }
            Closed::Solved(Intersection::Empty) => return Some(Intersection::Empty),
            _ => {}
        }
    }
    None
}
