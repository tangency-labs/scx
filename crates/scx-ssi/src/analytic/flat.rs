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
//! Two rectangle nets, one of them on the other's plane, are both read as planes, and the two
//! rectangles share what two planes' do ([`overlap::planes`]), cut on the plane that holds the
//! other. Read as a sweep of its side against the other's plane, a wall lying on another far from
//! the origin crosses it by its corners' rounding, along no line that means anything: that crossing
//! fell on the wall's rim or past it, and past it read as the two being apart
//! (row PF9811). What they share is measured on the nets as stored ([`paired`]): the
//! rectangles stand off them, and a touch is cut with the whole coincidence as slack.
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

use super::paired::{self, Bilinear};
use super::section::{Order, section};
use super::{Intersection, Overlap, overlap};

/// A rectangle net read as a plane: the net at `(u, v)` is the plane at
/// `((u - at[0]) scale[0], (v - at[1]) scale[1])` (module docs).
struct Flat {
    plane: Plane,
    at: [f64; 2],
    scale: [f64; 2],
    /// How far the net's stored products may put it off its points, over the extent asked.
    loose: f64,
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
        // the one span its points are the corners of: knots before and after it only shape the basis
        let [(u0, u1), (v0, v1)] =
            [ParamAxis::U, ParamAxis::V].map(|axis| n.knot_vector(axis).ends());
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
        // Past the net's domain the two part on: a difference of `d` at the corners is at most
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
        let off = (off * grown).hi;
        let within = off <= bar;
        if !within {
            return None;
        }
        Some(Self {
            plane: Plane::new(frame),
            at: [u0, v0],
            scale,
            loose: (Ivl::from(apart) * grown).hi,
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

/// The least cosine between two rectangle nets' normals at which both are read as planes: one
/// rectangle's image on the other's plane keeps half its area, so neither of its sides collapses.
/// Two walls on each other are at 1 but for their rounding; a strip narrower than the coincidence
/// lies on any plane through it, and what it shares is left to its section.
const LEAST_COS: f64 = 0.5;

/// `k` as it stands seen from `about`: its origin less that, its axes as they are.
fn moved(k: &Plane, about: Point3) -> Option<Plane> {
    let f = k.frame();
    let origin = Point3::ORIGIN + (f.origin() - about);
    Frame::from_axes(origin, f.x().as_vec(), f.z().as_vec())
        .ok()
        .map(Plane::new)
}

/// What reading two rectangle nets as two planes says of them.
enum Flats {
    /// They meet so, or are apart.
    Told(Intersection),
    /// They lie on each other's plane and are not proved apart, but no piece is proved within the
    /// coincidence: the general method's.
    Near,
    /// Neither lies on the other's plane, or their normals part by more than [`LEAST_COS`].
    No,
}

/// What two rectangle nets share where one of them lies on the other's plane within a quarter of the
/// coincidence.
///
/// The net held is the one carried onto the plane that holds it, whose rectangle cuts it: each point of
/// the piece is then a point of the one within its rim, and of the other as near as it is held. The
/// other way round nothing bounds how far the holding net stands off the held one's plane, for a held
/// strip says little about the plane it is read as.
///
/// The rectangles stand off the nets by up to a quarter of the coincidence each, so a piece is kept only where its pairs are measured within it on the
/// nets themselves ([`paired::within`]). The planes are read about one of their own corners, so that a
/// place far out rounds no gap between them. That no piece is found says nothing: the two are apart only
/// where that is proved ([`paired::apart`]).
fn two_flats(
    (p, na, ae): (&Flat, &NurbsSurface<3>, &Extent2d),
    (q, nb, be): (&Flat, &NurbsSurface<3>, &Extent2d),
    nets: &[Bilinear; 2],
    tol: Length,
) -> Flats {
    let bar = Length::from_mm(0.25 * tol.mm());
    let cos = p.plane.frame().z().dot(*q.plane.frame().z()).abs();
    if cos < LEAST_COS || cos.is_nan() {
        return Flats::No;
    }
    let (Some(pe), Some(qe)) = (p.extent(ae), q.extent(be)) else {
        return Flats::No;
    };
    let first = p.plane.holds_over(nb, be, bar);
    if !first && !q.plane.holds_over(na, ae, bar) {
        return Flats::No;
    }
    if paired::apart(nets, [ae, be], tol.mm()) {
        return Flats::Told(Intersection::Empty);
    }
    let about = p.plane.frame().origin();
    let (Some(k), Some(l)) = (moved(&p.plane, about), moved(&q.plane, about)) else {
        return Flats::Near;
    };
    // what the rectangles share when the one that is cut is grown by `slack`
    let shared = |slack: f64| {
        let o = if first {
            overlap::beside(&k, &pe, &l, &qe, slack)?
        } else {
            let o = overlap::beside(&l, &qe, &k, &pe, slack)?;
            Overlap {
                on_a: o.on_b,
                on_b: o.on_a,
            }
        };
        Some(Overlap {
            on_a: o.on_a.into_iter().map(|x| p.back(x, ae)).collect(),
            on_b: o.on_b.into_iter().map(|x| q.back(x, be)).collect(),
        })
    };
    // A touch is taken to twice the coincidence and cut on the nets: where the rectangles end it, by a
    // rounded place or by rounding which of two sides on one line is past the other, is not told.
    let piece = shared(0.0)
        .filter(|o| paired::has_width(nets, o, tol.mm()))
        .or_else(|| shared(2.0 * tol.mm()));
    let Some(piece) = piece else {
        return Flats::Near;
    };
    paired::within(nets, &piece, tol.mm()).map_or(Flats::Near, |pieces| {
        Flats::Told(Intersection::Coincident(pieces))
    })
}

/// Where two NURBS patches of one plane meet, one of them a rectangle net (module docs):
/// `None` where the pair is not such, or the section answers neither a coincident piece nor
/// nothing. [`Closed::General`] where two rectangle nets lie on one plane and what they share is not proved:
/// no other closed route measures them. Two patches of one net are left to that net's own answer.
pub(super) fn coplanar(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: Length,
    res: Resolution,
) -> Option<Closed<Intersection>> {
    let (Surface::Nurbs(na), Surface::Nurbs(nb)) = (a, b) else {
        return None;
    };
    if Arc::ptr_eq(na, nb) || na == nb {
        return None;
    }
    let bar = 0.25 * tol.mm();
    let flats = [Flat::of(na, ae, bar), Flat::of(nb, be, bar)];
    // Two rectangle nets are measured against each other whichever route answers them.
    let mut both = None;
    if let [Some(p), Some(q)] = &flats {
        let from = p.plane.frame().origin().to_array();
        let nets = [
            Bilinear::of(na, from, p.loose)?,
            Bilinear::of(nb, from, q.loose)?,
        ];
        let answer = two_flats((p, na, ae), (q, nb, be), &nets, tol);
        both = Some(nets);
        match answer {
            Flats::Told(answer) => return Some(Closed::Solved(answer)),
            Flats::Near => return Some(Closed::General),
            Flats::No => {}
        }
    }
    let mut doubt = false;
    for (flat_first, f) in [true, false].into_iter().zip(&flats) {
        let (fe, other, on, oe) = if flat_first {
            (ae, b, nb, be)
        } else {
            (be, a, na, ae)
        };
        let Some(f) = f else {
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
                let back = |q: Vec<Point2>| q.into_iter().map(|q| f.back(q, fe)).collect();
                let pieces = pieces.into_iter().map(|o| {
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
                });
                let measured: Option<Vec<Vec<Overlap>>> = match &both {
                    None => Some(vec![pieces.collect()]),
                    Some(nets) => pieces.map(|o| paired::within(nets, &o, tol.mm())).collect(),
                };
                if let Some(pieces) = measured {
                    return Some(Closed::Solved(Intersection::Coincident(pieces.concat())));
                }
                doubt = true;
            }
            // of two rectangle nets a crossing past a rim is no proof of their being apart
            Closed::Solved(Intersection::Empty)
                if (both.as_ref()).is_none_or(|nets| paired::apart(nets, [ae, be], tol.mm())) =>
            {
                return Some(Closed::Solved(Intersection::Empty));
            }
            Closed::Solved(Intersection::Empty) => doubt = true,
            _ => {}
        }
    }
    doubt.then_some(Closed::General)
}
