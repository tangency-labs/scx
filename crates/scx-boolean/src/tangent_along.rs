// Written for solidcorex. Apache-2.0.
//! The check of a stated [`Fact::TangentAlong`](crate::Fact::TangentAlong) or
//! [`Fact::CrossesAlong`](crate::Fact::CrossesAlong) in stage 4 (rows AR-24 and SD7): a plane
//! and a NURBS net that touches it along one rim, or crosses it there, meet nowhere else, so
//! the pair has no branch but the rim, which stage 2's edge-face tests already answer.
//!
//! # The proof
//!
//! Write `h(x) = n . (x - p0)` for the plane (unit normal `n`, through `p0`). The net's points
//! are `P_ij`, weights `w_ij`, with `j` the index across the rim. The direction across is
//! clamped, of degree `p >= 2`, and its end span at the rim a Bézier piece (its inner knot of
//! multiplicity `p` or more, or a single span): there its B-splines are the Bernstein
//! polynomials `B_j^p(x)`, `x` the parameter across from the rim scaled to `[0, 1]` over the
//! end span, and rows 0 and 1 have no support past it (a circular section split into
//! quadratic arcs at double knots, as a blend's net is, is such a direction). At a point of
//! the net, `h = Σ R_ij h(P_ij)`, with `R_ij` the rational basis.
//!
//! - The rim row and the row next to it (`j = 0, 1`: a surface tangent to the plane along its
//!   rim has both in the plane) have `|h| <= e`. Every other point of the whole net (every
//!   span along the rim, not only those over the face) has `s h >= m > 0` for one sign `s`.
//! - Then `s h >= -e + m W`, where `W = Σ_{j >= 2} R_ij` is the rational share of the rows
//!   off the plane. Past the end span `W = 1`, so `h` has no zero there. On it, with `r` the
//!   least weight over the greatest, `W >= r Σ_{j >= 2} B_j^p(x) = r P(X >= 2)` for
//!   `X ~ Bin(p, x)`. That tail grows with `p` and is `x^2` at `p = 2`, so `W >= r x^2`.
//! - A point of both surfaces has `h = 0`, so `x^2 <= e / (m r)`: it lies within
//!   `ρ = sqrt(e / (m r))` of the end span's length from the rim, within
//!   `δ = ρ L max |S_across|` of it in space (`L` the end span's length, the partial enclosed
//!   over the strip and the face's range along).
//! - **Crossing** ([`Contact::Crossing`], SD7: a ruled face standing on the plane along
//!   its rim, as a blend region's side face on a support): only the rim row has `|h| <= e`,
//!   every other point `s h >= m`, and the degree across is 1 or more. Then
//!   `W = Σ_{j >= 1} R_ij >= r (1 - B_0^p(x)) = r (1 - (1 - x)^p) >= r x`, so a common point
//!   has `x <= ρ = e / (m r)`, and `δ` is as above.
//! - **Beside** ([`Contact::Beside`], PF6891: the pipe of a ball rolled over a crease, against the
//!   face it comes off: tangent to the plane at one end of the crease, clear of it on the way
//!   to the other). The rim row has `|h| <= e`, the row next to it only `s h >= -e`, every
//!   other point `s h >= m`, and the degree across is 2 or more. The bound asks no more of that
//!   row than this: `s h = Σ R_ij s h(P_ij) >= -e Σ_{j <= 1} R_ij + m W >= -e + m W`, with the same
//!   `W = Σ_{j >= 2} R_ij >= r x^2`, so `x^2 <= e / (m r)` at a common point, at the tangent end and
//!   along the rest alike, and `δ` is as above. `e` is the most, rounded up, of `|h|` over the rim row
//!   and of `-s h` over the next, so a row that dips past the plane widens `δ` by the root of its dip
//!   and past the bar there is no proof. Nothing bounds that row's `s h` from above, so no height of
//!   the net over the strip follows ([`band_height`]).
//! - **A higher order** ([`Contact::Tangent`] with `order` k - 1, row PF7660: a curvature-continuous
//!   round against its support's plane, which it leaves by the third power of the distance or
//!   higher): rows `0..k` have `|h| <= e`, every other point `s h >= m`, and `W >= r x^k`. The strip is
//!   then wider for the same `e` (`x^k <= e / (m r)`), so past the bar the height of the net over it
//!   proves the pair clear instead ([`band_height`]). That is a height criterion: it says how near the
//!   plane the net stays where the two can meet, not how near the rim, and `δ` may be past the bar.
//! - `δ` at most a quarter of the pair's coincidence (the strip bar of the boundary plane
//!   test, row PF693): every point the pair could trace lies along the rim within the reach,
//!   that is along the net face's rim edges, which lie on the plane and which stage 2 tests
//!   against the plane face. So stage 4 has nothing to add, and the pair is skipped.
//!
//! The signs are read from every control point of the net, not only those over the faces'
//! boxes: a branch outside the face boxes is no branch of the pair, and one inside cannot be
//! hidden by a clip. Everything is in `Ivl`, the net's points and the plane's frame as
//! stored.
//!
//! # The stored numerators
//!
//! A rational net is evaluated from its stored numerators `X_ij`, the products `w_ij P_ij` rounded
//! ([`NurbsSurface::weighted_points`]), so its surface is `Σ R_ij X_ij / w_ij`, and `X_ij / w_ij` may stand
//! on the other side of the plane from `P_ij` (row PF7660: far from the origin by more than any
//! reach). Every `h(P_ij)` above is therefore read as the interval that holds both `h(P_ij)` and
//! `h(X_ij / w_ij)`: the rows in the plane, their dip, the least and the most of the rows off it,
//! and their one sign.
//!
//! # The face's own points
//!
//! The proof is of the net over its domain. A point of the face is one of those only up to a
//! gap `g`, and `g` is part of the claim, not only of the pair's accuracy (row PF6977):
//!
//! - A procedural face is read through its net ([`NetRead`]): `g` holds the net's bound and,
//!   where the face's box pokes past the net's cut, the strip `read_as` cut off there, whose
//!   points lie within it of points of the box kept.
//! - A net with no period runs on past its domain on its end pieces, where no control point
//!   bounds it. A face box that pokes past is charged how far its points there lie from the
//!   domain's end (`run_on`), added to `g`. Along a direction with a period the points past
//!   the cut are the net's own on another copy, and nothing is charged.
//!
//! - The plane face's own points are off the plane through its frame's origin square to its `Z`
//!   where the stored axes are not square to the bit: `past` is the most of `s h` over its box
//!   ([`Past::of_plane`], rows PF6891 and PF6987), 0 on a square frame.
//!
//! A common point `q` then has a net point within `g` of it, with `s h <= past + g`: so
//! `x^k <= (e + past + g) / (m r)`, `q` is within `δ + g` of the rim, and the face over the
//! strip within the band's height and `g` of the plane.

use std::cmp::Ordering;

use scx_num::eft::less_product;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::predicates::dot_sign;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::hull::Hulls;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::rim_plane::{hulls_in_domain, past_boxes, past_hulls, rim_plane};
use scx_surface::{Plane, Surface, one_period};

/// How a net stands on the plane along its rim: the rows from the rim that lie in it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Contact {
    /// Tangent along the rim to `order`: the rim row and the `order` next in the plane
    /// (degree `order + 1` or more across). A circular section's net touches to the first
    /// order; a G2 (G3) section's, curvature (third-order) continuous with the plane, to the
    /// second (third): its rim row and the two (three) next lie in it (row PF5204).
    Tangent {
        /// The order of contact, 1 or more.
        order: u8,
    },
    /// Crossing the plane along the rim: the rim row alone in it (degree 1 or more across).
    Crossing,
    /// Tangent to the plane at some of the rim and clear of it along the rest: the rim row in the plane,
    /// the next anywhere on the side of the rows past it (degree 2 or more across).
    Beside,
}

impl Contact {
    /// First-order tangency: a circular section's.
    pub(crate) const TANGENT: Self = Self::Tangent { order: 1 };

    /// The rows from the rim that need not stand off the plane.
    const fn rows(self) -> usize {
        match self {
            Self::Tangent { order } => order as usize + 1,
            Self::Beside => 2,
            Self::Crossing => 1,
        }
    }
}

/// The contacts [`stands_clear`] tries, the least rows in the plane first: a crossing, a
/// circular section's tangency, and a smooth section's (row PF7660), of its own order G2 to G4
/// ([`scx_surface::blend::SmoothOrder`]) and one more where both its supports are planes along
/// the section.
const CONTACTS: [Contact; 6] = [
    Contact::Crossing,
    Contact::TANGENT,
    Contact::Tangent { order: 2 },
    Contact::Tangent { order: 3 },
    Contact::Tangent { order: 4 },
    Contact::Tangent { order: 5 },
];

/// What the check of a contact along a rim found.
///
/// The check only ever proves: no outcome refutes the contact (PF2753). A control row
/// straddling the plane, a strip `rho` of the end span or wider, or a `delta` past the bar
/// are each an upper bound or a hull failing, not a common point off the rim: a net whose
/// control polygon crosses the plane can stay clear of it (row 3 of `net(4, z = [0, 0, 1,
/// -0.1, 6])` below `z = 0`, the surface `6x²(1-x)² - 0.4x³(1-x) + 6x⁴ > 0` off its rim).
/// So a stated fact this does not prove is unsupported, never false.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Tangent {
    /// The pair meets only along the net's rim, within `delta` of it.
    Proved {
        /// The bound in space on a common point's distance from the rim.
        delta: f64,
    },
    /// No proof here: a support that is not a plane, a net whose end span across is not a
    /// Bézier piece or of degree across below the contact's rows, rows off the plane not all
    /// strictly on one side, a strip as wide as the end span, a partial across not enclosed
    /// over the strip (a rational form not proved positive there, PF2736), or a `delta`
    /// past the bar.
    NoProof,
}

/// A face as [`meets_along`] reads it: the surface read for it, the box of it that stands for
/// the face's own, and how far a point of the face may lie from that box's points.
#[derive(Debug, Clone, Copy)]
pub(crate) struct NetRead<'a> {
    /// The surface read ([`scx_surface::read_as`]).
    net: &'a Surface,
    /// Its box.
    uv: Extent2d,
    /// The gap `g` of the module docs, before what `side` charges a box past the domain.
    gap: f64,
}

impl<'a> NetRead<'a> {
    /// The face on `surface` over `uv`, read as `read` ([`scx_surface::read_as`] of the
    /// two). `None` where its net's gap is `estimated`, no bound
    /// ([`scx_surface::Procedural::stated_estimate`]).
    pub(crate) fn of(
        surface: &Surface,
        uv: &Extent2d,
        read: (&'a Surface, f64),
        estimated: bool,
    ) -> Option<Self> {
        let (net, gap) = read;
        let (Surface::Procedural(_), Surface::Nurbs(n)) = (surface, net) else {
            return Some(Self { net, uv: *uv, gap });
        };
        if estimated {
            return None;
        }
        // The box `read_as` read: one period of it, less the strip past an end of a net that does
        // not repeat, which `gap` holds.
        let (window, have) = (one_period(surface, *uv), n.domain());
        // Where the net repeats the box is kept as it is: what lies past the seam is on the net's
        // copies, and the proofs read it there (row PF11101).
        let on_net = |axis: ParamAxis, e: Extent1d, knots: Extent1d| {
            if n.period(axis).is_some() {
                Some(e)
            } else {
                e.intersect(knots)
            }
        };
        let u = on_net(ParamAxis::U, window.x_interval(), have.x_interval())?;
        let v = on_net(ParamAxis::V, window.y_interval(), have.y_interval())?;
        let uv = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max())?;
        // `read_as` adds the strip to the bound in one rounded sum
        let gap = if gap > 0.0 { gap.next_up() } else { gap };
        Some(Self { net, uv, gap })
    }

    /// The surface read.
    pub(crate) const fn net(&self) -> &'a Surface {
        self.net
    }

    /// Its box.
    pub(crate) const fn uv(&self) -> &Extent2d {
        &self.uv
    }

    /// The gap `g` of the module docs whole, rounded up: how far a point of the face may lie from
    /// the net's points over its domain, what the box runs past an end with no period
    /// (`run_on`) included. `None` where the face is not read as a net, or that is not enclosed.
    pub(crate) fn strayed(&self) -> Option<f64> {
        let Surface::Nurbs(net) = self.net else {
            return None;
        };
        strayed(net, self.gap, &self.uv)
    }
}

/// `gap` and what `uv` runs past the end of `net` ([`run_on`]), rounded up; `None` where that is
/// no bound.
pub(crate) fn strayed(net: &NurbsSurface<3>, gap: f64, uv: &Extent2d) -> Option<f64> {
    let gap = (Ivl::from(gap) + run_on(net, uv)?).hi;
    (gap.is_finite() && gap >= 0.0).then_some(gap)
}

/// Whether `plane` (a face's, its box `plane_uv`) and the net face `read`, standing on each other as `contact` along a rim of
/// the net, meet only along it, to within a quarter of `reach` (module docs).
pub(crate) fn meets_along(
    plane: &Surface,
    plane_uv: &Extent2d,
    read: &NetRead<'_>,
    reach: f64,
    contact: Contact,
) -> Tangent {
    rim_met(plane, plane_uv, read, reach, contact)
        .map_or(Tangent::NoProof, |(_, _, delta)| Tangent::Proved { delta })
}

/// The rim [`meets_along`] proves the two meet along, the end row where the parameter named is at
/// its least (`false`) or greatest, with its `delta`.
pub(crate) fn rim_met(
    plane: &Surface,
    plane_uv: &Extent2d,
    read: &NetRead<'_>,
    reach: f64,
    contact: Contact,
) -> Option<(ParamAxis, bool, f64)> {
    let NetRead { net, uv, gap } = read;
    let (Surface::Plane(plane), Surface::Nurbs(net)) = (plane, *net) else {
        return None;
    };
    let net = (&**net, *gap);
    for axis in [ParamAxis::U, ParamAxis::V] {
        for high in [false, true] {
            if let Tangent::Proved { delta } =
                on_face(plane, plane_uv, net, uv, axis, high, reach, contact)
            {
                return Some((axis, high, delta));
            }
        }
    }
    None
}

/// How far the other face reaches past the plane of the proof, on the side of the net's rows off it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Past {
    /// The most `s h` over the other face, at least zero, rounded up.
    by: f64,
    /// The most `|h|` over the other face, on either side, rounded up: 0 on the plane itself,
    /// infinite where only `by` is known.
    within: f64,
}

impl Past {
    /// A face on the plane itself.
    const ON: Self = Self {
        by: 0.0,
        within: 0.0,
    };

    /// The points `o + u X + v Y` of `plane` over `uv`, past the plane through its origin `o` with its
    /// own axis `Z` as normal. The stored axes are square only up to rounding
    /// ([`Frame::from_axes`](scx_num::frame::Frame::from_axes)), so far from `o` the points leave that
    /// plane: `h = (u X.Z + v Y.Z) / |Z|`, zero only where both products are exactly zero.
    fn of_plane(plane: &Plane, uv: &Extent2d, s: f64) -> Option<Self> {
        let frame = plane.frame();
        let z = *frame.z();
        let rise = |a: Vec3, lo: f64, hi: f64| {
            (dot_sign(Point3::ORIGIN, Point3::new(a.x, a.y, a.z), z) != Ordering::Equal).then(
                || {
                    let dot = Ivl::from(a.x) * Ivl::from(z.x)
                        + Ivl::from(a.y) * Ivl::from(z.y)
                        + Ivl::from(a.z) * Ivl::from(z.z);
                    dot * Ivl::new(lo, hi)
                },
            )
        };
        let h = match (
            rise(*frame.x(), uv.x_min(), uv.x_max()),
            rise(*frame.y(), uv.y_min(), uv.y_max()),
        ) {
            (None, None) => return Some(Self::ON),
            (Some(h), None) | (None, Some(h)) => h,
            (Some(a), Some(b)) => a + b,
        } / length(z);
        let by = if s > 0.0 { h.hi } else { -h.lo };
        let within = h.mag();
        within.is_finite().then_some(Self {
            by: by.max(0.0),
            within,
        })
    }
}

/// The length of `z`, enclosed.
fn length(z: Vec3) -> Ivl {
    (Ivl::from(z.x) * Ivl::from(z.x)
        + Ivl::from(z.y) * Ivl::from(z.y)
        + Ivl::from(z.z) * Ivl::from(z.z))
    .sqrt()
}

/// The proof for the rim where the parameter `axis` crosses (the index across) is at its
/// least (`high` false) or greatest, against the plane through `o` with normal `z` (any
/// length). `beyond(s)`, given the sign `s` of the rows off the plane, bounds `s h` over
/// every point the net could share ([`Past::ON`] for a point on the plane; the other face's
/// reach past the plane, on either side, for [`stands_clear`]): `None` when it cannot be bounded. `gap` is how far a
/// point of the net's face may lie from the net's own over `uv` (module docs).
#[allow(clippy::too_many_arguments)] // the rim, the plane and the bar
fn side(
    (o, z): (Point3, Vec3),
    (net, gap): (&NurbsSurface<3>, f64),
    uv: &Extent2d,
    axis: ParamAxis,
    high: bool,
    reach: f64,
    contact: Contact,
    beyond: &dyn Fn(f64) -> Option<Past>,
) -> Tangent {
    let across = net.knot_vector(axis);
    let p = across.degree();
    let n_across = across.point_count();
    let rows = contact.rows();
    // The end span at the rim a Bézier piece across, of degree at least the rows in the plane
    // (module docs).
    let Some(end) = end_span(across.knots(), p, high).filter(|_| p >= rows && across.is_clamped())
    else {
        return Tangent::NoProof;
    };
    let nv = net.knot_vector(ParamAxis::V).point_count();
    let n_along = net
        .knot_vector(match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        })
        .point_count();
    let points = net.points().points();
    let rational = net
        .weights()
        .zip(net.weighted_points())
        .map(|(w, x)| (w.points(), x.points()));
    let h = |q: [f64; 3]| {
        (Ivl::from(q[0]) - Ivl::from(o.x)) * Ivl::from(z.x)
            + (Ivl::from(q[1]) - Ivl::from(o.y)) * Ivl::from(z.y)
            + (Ivl::from(q[2]) - Ivl::from(o.z)) * Ivl::from(z.z)
    };
    // The same of a stored numerator `q` over its weight, taken about `o` before anything rounds
    // (module docs, the stored numerators).
    let h_stored = |q: [f64; 3], w: f64| {
        let about = |q: f64, o: f64| {
            let (x, err) = less_product(q, o, w);
            Ivl::from(x) + Ivl::new(-err, err)
        };
        (about(q[0], o.x) * Ivl::from(z.x)
            + about(q[1], o.y) * Ivl::from(z.y)
            + about(q[2], o.z) * Ivl::from(z.z))
            / Ivl::from(w)
    };
    // The normal is the frame's z, a unit vector as stored: its length is enclosed so that
    // `h` is a distance to within that rounding.
    let len = length(z);
    let (mut e, mut m, mut sign) = (0.0_f64, f64::INFINITY, 0.0_f64);
    // the farthest row off the plane, for the band's height (row PF5204)
    let mut far = 0.0_f64;
    // the heights of the row next to the rim, where it need not lie in the plane
    let mut next = [f64::INFINITY, f64::NEG_INFINITY];
    let (mut wlo, mut whi) = (f64::INFINITY, 0.0_f64);
    for c in 0..n_across {
        // Rows counted from the rim.
        let from_rim = if high { n_across - 1 - c } else { c };
        for a in 0..n_along {
            let (i, j) = match axis {
                ParamAxis::U => (c, a),
                ParamAxis::V => (a, c),
            };
            let k = i * nv + j;
            let Some(&q) = points.get(k) else {
                return Tangent::NoProof;
            };
            let (w, height) = match rational {
                None => (1.0, h(q)),
                Some((weights, stored)) => {
                    let (Some(&w), Some(&x)) = (weights.get(k), stored.get(k)) else {
                        return Tangent::NoProof;
                    };
                    // perf: a second height a control point of a rational net
                    (w, h(q).hull(h_stored(x, w)))
                }
            };
            wlo = wlo.min(w);
            whi = whi.max(w);
            let d = height / len;
            if from_rim == 1 && contact == Contact::Beside {
                if d.lo.is_nan() || d.hi.is_nan() {
                    return Tangent::NoProof;
                }
                next = [next[0].min(d.lo), next[1].max(d.hi)];
                continue;
            }
            if from_rim < rows {
                e = e.max(d.mag());
                continue;
            }
            let (s, mag) = if d.lo > 0.0 {
                (1.0, d.lo)
            } else if d.hi < 0.0 {
                (-1.0, -d.hi)
            } else {
                return Tangent::NoProof;
            };
            // One sign over every span along the rim, not each span its own.
            if sign != 0.0 && s != sign {
                return Tangent::NoProof;
            }
            sign = s;
            m = m.min(mag);
            far = far.max(d.mag());
        }
    }
    if contact == Contact::Beside {
        // how far that row dips past the plane, away from the rows past it
        e = e.max(if sign > 0.0 { -next[0] } else { next[1] });
    }
    if !(sign != 0.0 && m > 0.0 && m.is_finite() && e.is_finite() && wlo > 0.0) {
        return Tangent::NoProof;
    }
    // The weights' share, a lower bound: the rational basis off the rim rows is at least
    // `ratio` times the polynomial one.
    let ratio = (Ivl::from(wlo) / Ivl::from(whi)).lo;
    // With `k` rows in the plane, `W >= ratio P(X >= k) >= ratio x^k` (`X ~ Bin(p, x)`, `p >= k`:
    // every one of `k` trials a success): `x^k <= e / (m ratio)`; crossing, `k = 1`.
    // A common point has `s h <= past.by` (zero on the plane): `m W <= e + past.by`.
    let Some(past) = beyond(sign).filter(|p| p.by.is_finite() && p.by >= 0.0) else {
        return Tangent::NoProof;
    };
    // A common point is one of the face's, within `gap` of the net's.
    let Some(gap) = strayed(net, gap, uv) else {
        return Tangent::NoProof;
    };
    let bound =
        (Ivl::from(e) + Ivl::from(past.by) + Ivl::from(gap)) / (Ivl::from(m) * Ivl::from(ratio));
    // `x^k <= bound` for `k` rows in the plane: `x <= bound^(1/k)`, its root proved an upper
    // bound by raising it back in `Ivl`.
    let rho = match contact.rows() {
        1 => bound.hi,
        2 => bound.sqrt().hi,
        k => root_above(bound.hi, k),
    };
    if !(rho.is_finite() && rho < 1.0) {
        return Tangent::NoProof;
    }
    let d = net.domain();
    let (lo, hi) = end;
    let span = (Ivl::from(hi) - Ivl::from(lo)).hi;
    let width = (Ivl::from(rho) * Ivl::from(span)).hi;
    // its inner end rounded away from the rim, so that it holds the whole width
    let strip = if high {
        Ivl::new((Ivl::from(hi) - Ivl::from(width)).lo.max(lo), hi)
    } else {
        Ivl::new(lo, (Ivl::from(lo) + Ivl::from(width)).hi.min(hi))
    };
    // Along: the face's box within the net's domain.
    let (alo, ahi, dlo, dhi) = match axis {
        ParamAxis::U => (
            uv.y_min(),
            uv.y_max(),
            d.y_interval().min(),
            d.y_interval().max(),
        ),
        ParamAxis::V => (
            uv.x_min(),
            uv.x_max(),
            d.x_interval().min(),
            d.x_interval().max(),
        ),
    };
    // A net periodic along the rim keeps the face box as it is (PF2733): it may run past the
    // cut or be a period or more wide, and `partials_over_copies` reads it copy for copy
    // (PF2736). Clamped, the wrapped part was never enclosed and `delta` bounded only the
    // rest. With no period the box is clamped to the domain: a point past it is within `gap`
    // of one on the domain's end, which the clamped box holds (`run_on`, PF6977).
    let along_axis = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let along = if net.period(along_axis).is_some() {
        Ivl::new(alo, ahi)
    } else {
        Ivl::new(alo.max(dlo), ahi.min(dhi))
    };
    if along.lo.is_nan() || along.hi.is_nan() || along.lo > along.hi {
        return Tangent::NoProof;
    }
    let b = match axis {
        ParamAxis::U => [strip, along],
        ParamAxis::V => [along, strip],
    };
    // Values only: `delta` is the strip's width times the most |S_across| at any point of
    // the strip, a mean-value form across (inside the domain, as `strip` is), none along.
    let Ok(jet) = net.partials_over_copies::<1>(b, About::Middle) else {
        return Tangent::NoProof;
    };
    let partial = match axis {
        ParamAxis::U => jet.get(1, 0),
        ParamAxis::V => jet.get(0, 1),
    };
    let Some(s) = partial else {
        return Tangent::NoProof;
    };
    let speed = Vec3::new(s[0], s[1], s[2]).norm().hi;
    let delta = (Ivl::from(width) * Ivl::from(speed) + Ivl::from(gap)).hi;
    if !delta.is_finite() {
        return Tangent::NoProof;
    }
    // the band, a height criterion (`delta` may be past the bar): only against a plane face, whose
    // coincidence it shows: the net's points over the strip and the face's own are each that near
    // the plane of the proof
    let band = contact != Contact::Beside
        && band_height(e, far, p, rows, rho, ratio).is_some_and(|b| {
            (Ivl::from(b) + Ivl::from(gap) + Ivl::from(past.within)).hi <= 0.25 * reach
        });
    if delta <= 0.25 * reach || band {
        Tangent::Proved { delta }
    } else {
        Tangent::NoProof
    }
}

/// How far a point of `net` over `uv` may lie from the net's points over the part of `uv` on
/// its domain: 0 where the box is on the domain, or past it only along a direction with a
/// period (the points there are the net's on another copy). Past an end with no period the
/// end pieces run on; a point there is reached from the nearest one on the domain along `u`,
/// then along `v`, each step at most the box's width past the end times the most of that
/// partial over it. `None` where the box misses the domain or a partial is not enclosed.
fn run_on(net: &NurbsSurface<3>, uv: &Extent2d) -> Option<Ivl> {
    let d = net.domain();
    let read = |axis: ParamAxis, e: Extent1d, d: Extent1d| {
        // on some copy: the whole domain holds every one
        if net.period(axis).is_some() {
            Some((d, d))
        } else {
            e.intersect(d).map(|on| (e, on))
        }
    };
    let (u, u_on) = read(ParamAxis::U, uv.x_interval(), d.x_interval())?;
    let (v, v_on) = read(ParamAxis::V, uv.y_interval(), d.y_interval())?;
    let ivl = |e: Extent1d| Ivl::new(e.min(), e.max());
    let mut gap = Ivl::from(0.0);
    for (axis, e, on) in [(ParamAxis::U, u, u_on), (ParamAxis::V, v, v_on)] {
        let mut most = Ivl::from(0.0);
        for (from, to) in [(e.min(), on.min()), (on.max(), e.max())] {
            if from >= to {
                continue;
            }
            let past = Ivl::new(from, to);
            let (b, along) = match axis {
                ParamAxis::U => ([past, ivl(v)], (1, 0)),
                ParamAxis::V => ([ivl(u_on), past], (0, 1)),
            };
            let jet = net.partials_over_continued::<1>(b, 0, About::Middle).ok()?;
            let s = jet.get(along.0, along.1)?;
            let step = (Ivl::from(to) - Ivl::from(from)) * Vec3::new(s[0], s[1], s[2]).norm();
            most = Ivl::from(most.hi.max(step.hi));
        }
        gap = gap + most;
    }
    Some(gap)
}

/// How far from the plane the net may stand over the strip `x <= rho` next to its rim, where
/// every common point lies (row PF5204): `|h| <= e + far W` there, and the share of the rows
/// off the plane `W <= P(X >= k) / ratio <= C(p, k) x^k / ratio` (`k` the rows in the plane;
/// `P(X >= k)` at most the union of the `C(p, k)` ways `k` trials succeed). Every common point
/// then lies in a band of the net within that height of the plane: where it is under the
/// bar, the pair meets along the rim up to the coincidence, as a circular net's band within
/// the reach of its plane does, though the points themselves are not placed within the reach
/// of the rim. A contact of high order needs it: with `h ~ x^(k)` and rows rounded `e` off
/// the plane the surfaces may truly cross `(e / m)^(1/k)` of the span from the rim (about
/// `3e-4` at `k = 4`), a distance no bound narrows, while the band there is under `1e-11`.
/// `None` where it does not bound.
fn band_height(e: f64, far: f64, p: usize, k: usize, rho: f64, ratio: f64) -> Option<f64> {
    let mut choose = Ivl::from(1.0);
    for i in 0..k {
        // C(p, k) = prod (p - i) / (i + 1)
        let (Ok(a), Ok(b)) = (u32::try_from(p.checked_sub(i)?), u32::try_from(i + 1)) else {
            return None;
        };
        choose = choose * Ivl::from(f64::from(a)) / Ivl::from(f64::from(b));
    }
    let mut xk = Ivl::from(1.0);
    for _ in 0..k {
        xk = xk * Ivl::from(rho);
    }
    let h = (Ivl::from(e) + Ivl::from(far) * choose * xk / Ivl::from(ratio)).hi;
    (h.is_finite() && ratio > 0.0).then_some(h)
}

/// [`side`] against the points of the plane face `plane` over its box `plane_uv`, read about its own
/// origin and normal.
#[allow(clippy::too_many_arguments)] // the two faces, the rim and the bar
fn on_face(
    plane: &Plane,
    plane_uv: &Extent2d,
    net: (&NurbsSurface<3>, f64),
    uv: &Extent2d,
    axis: ParamAxis,
    high: bool,
    reach: f64,
    contact: Contact,
) -> Tangent {
    let frame = plane.frame();
    let beyond = |s: f64| Past::of_plane(plane, plane_uv, s);
    let on = (frame.origin(), *frame.z());
    side(on, net, uv, axis, high, reach, contact, &beyond)
}

/// The bound `delta` in space on a common point's distance from a rim of `net` (a NURBS
/// face's surface, its box `uv`), where `net` and `other` (the other face's surface over its
/// box `other_uv`) are proved to meet only along that rim, to within a quarter of `reach`
/// (PF2714); `None` where no rim gives the proof: the net stands on the plane of one of its rim rows (crossing it, or
/// tangent to it, as [`meets_along`] proves for a plane face), and `other` lies on the far
/// side of that plane over its whole box, within `past` of it. A common point then has
/// `s h <= past`, and the proof of the module docs bounds it as before with `e + past` for
/// `e`. The plane is the rim row's own (its Newell normal, through its first point): any
/// plane would do, the proof checks it. A loft standing on a cylinder's end rim, whose
/// wall leaves the rim upward (square or tangent to the cylinder), meets the cylinder only
/// along the rim, which stage 2's edge-face tests answer.
///
/// A plane `other` is read as that plane too (PF6891): a straight rim, as the crease a ball's pipe
/// was rolled over, has none of its own. Its points over its box are bounded about it
/// ([`Past::of_plane`]), as a stored frame's axes are square only up to rounding.
pub(crate) fn stands_clear(
    read: &NetRead<'_>,
    other: &Surface,
    other_uv: Extent2d,
    reach: f64,
) -> Option<f64> {
    let NetRead { net, uv, gap } = read;
    let Surface::Nurbs(n) = *net else {
        return None;
    };
    let gap = *gap;
    // perf: one certified box per knot piece of the other face, read once and only after a
    // rim passed `side`'s sign test, for a pair the general intersector would otherwise
    // trace (PF2714); a NURBS other's Bézier hulls over its box with them (PF3608: kept on
    // the surface, shared with every later reader).
    let boxes: std::cell::OnceCell<Option<Vec<Extent3d>>> = std::cell::OnceCell::new();
    let hulls: std::cell::OnceCell<Option<Hulls>> = std::cell::OnceCell::new();
    let d = n.domain();
    for axis in [ParamAxis::U, ParamAxis::V] {
        for high in [false, true] {
            // The face reaches the rim: its boundary runs along it, so the rim is its edge
            // there and stage 2 answers it (no stated edge here, unlike `meets_along`).
            let (box_lo, box_hi, dom) = match axis {
                ParamAxis::U => (uv.x_min(), uv.x_max(), d.x_interval()),
                ParamAxis::V => (uv.y_min(), uv.y_max(), d.y_interval()),
            };
            let reaches = if high {
                box_hi >= dom.max()
            } else {
                box_lo <= dom.min()
            };
            if !reaches {
                continue;
            }
            if let Some((o, z)) = rim_plane(n, axis, high) {
                // The tighter of two bounds, each holding the other face over its box: its
                // pieces' boxes, read at their corners, and for a NURBS face its Bézier patches'
                // control points (convex hulls), read along the normal. A wall rising from the
                // plane along a rim of its own has its rim row on the plane and the rest of its
                // hull past it, which the hull bound reads as a rounding, where a box of an
                // oblique wall's piece reaches past the plane by its slant (PF3608: two lofted
                // bands on one section).
                let past = |s: f64| {
                    let b = boxes.get_or_init(|| other.piece_boxes(other_uv));
                    let by_boxes = past_boxes(b.as_deref()?, o, z, s)?;
                    let h = hulls.get_or_init(|| match other {
                        // Only over the net's own domain (`hulls_in_domain`).
                        Surface::Nurbs(m) => hulls_in_domain(m, &other_uv),
                        _ => None,
                    });
                    Some(match h.as_ref().and_then(|h| past_hulls(h, o, z, s)) {
                        Some(by_hulls) => by_hulls.min(by_boxes),
                        None => by_boxes,
                    })
                };
                // On both sides, so that a flat face held as a net shows a band (PF7660).
                let beyond = |s: f64| {
                    let by = past(s)?;
                    Some(Past {
                        by,
                        within: past(-s).map_or(f64::INFINITY, |other| by.max(other)),
                    })
                };
                for contact in CONTACTS {
                    if let Tangent::Proved { delta } =
                        side((o, z), (n, gap), uv, axis, high, reach, contact, &beyond)
                    {
                        return Some(delta);
                    }
                }
            }
            // perf: up to three passes over the net's control points for a rim against a plane
            // face, each ended at the first point on the wrong side, before a pair that the
            // general intersector would otherwise trace (PF6891: 0.2 to 0.3 s for a ball's pipe)
            if let Surface::Plane(plane) = other {
                for contact in CONTACTS.into_iter().chain([Contact::Beside]) {
                    if let Tangent::Proved { delta } =
                        on_face(plane, &other_uv, (n, gap), uv, axis, high, reach, contact)
                    {
                        return Some(delta);
                    }
                }
            }
        }
    }
    None
}

/// An upper bound of `b^(1/k)` (`b >= 0`, `k >= 1`), proved by raising it to the `k`th
/// power in [`Ivl`]; 0 at 0, and infinity where the rounded root is not one.
fn root_above(b: f64, k: usize) -> f64 {
    let Ok(n) = i32::try_from(k) else {
        return f64::INFINITY;
    };
    if !(b.is_finite() && b >= 0.0) || n < 1 {
        return f64::INFINITY;
    }
    if b <= 0.0 {
        return 0.0;
    }
    // a bound under 1e-280 read as 1e-280 (an upper bound), so that the interval power's
    // absolute widening (1e-300 a product, `scx_num::interval`) stays under the margin
    let b = b.max(1e-280);
    // one part in 1e12 over the rounded root covers its few ulps
    let r = scx_num::fmath::powf(b, 1.0 / f64::from(n)) * (1.0 + 1e-12);
    let mut up = Ivl::from(1.0);
    for _ in 0..k {
        up = up * Ivl::from(r);
    }
    if up.lo >= b { r } else { f64::INFINITY }
}

/// The end span across at the rim (its parameter range), when it is a Bézier piece: its
/// inner knot of multiplicity `p` or more (or the domain's other end), so that its B-splines
/// are the Bernstein polynomials and the rows 0 and 1 from the rim have no support past it.
fn end_span(k: &[f64], p: usize, high: bool) -> Option<(f64, f64)> {
    let n = k.len();
    if high {
        let b = *k.get(n.checked_sub(p + 1)?)?;
        let a = *k.get(n.checked_sub(p + 2)?)?;
        let inner = k.iter().filter(|&&x| x == a).count();
        let first = *k.first()?;
        (a < b && (a == first || inner >= p)).then_some((a, b))
    } else {
        let a = *k.get(p)?;
        let b = *k.get(p + 1)?;
        let inner = k.iter().filter(|&&x| x == b).count();
        let last = *k.last()?;
        (a < b && (b == last || inner >= p)).then_some((a, b))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_num::frame::Frame;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// [`super::stands_clear`] of a net that is its face's own surface.
    fn stands_clear(
        net: &Surface,
        uv: &Extent2d,
        other: &Surface,
        other_uv: Extent2d,
        reach: f64,
    ) -> Option<f64> {
        let read = NetRead {
            net,
            uv: *uv,
            gap: 0.0,
        };
        super::stands_clear(&read, other, other_uv, reach)
    }

    /// The plane `z = h`.
    fn plane(h: f64) -> Surface {
        Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, h),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ))
    }

    /// A net linear along `u` (x from 0 to 10) and of degree `p` across `v`, its row `j`
    /// across at `y = j`, `z = height(j)`; rational with the weight `w` on row 2.
    fn net(p: usize, height: impl Fn(usize) -> f64, w: Option<f64>) -> Surface {
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut k = vec![0.0; p + 1];
        k.extend(vec![1.0; p + 1]);
        let across = KnotVector::new(p, k).unwrap();
        let points: Vec<[f64; 3]> = [0.0, 10.0]
            .iter()
            .flat_map(|&x| (0..=p).map(move |j| (x, j)))
            .map(|(x, j)| [x, j as f64, height(j)])
            .collect();
        let weights = w.map(|w| {
            let ws = (0..2)
                .flat_map(|_| (0..=p).map(move |j| if j == 2 { w } else { 1.0 }))
                .collect();
            Net::new(2, p + 1, ws).unwrap()
        });
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(2, p + 1, points).unwrap(), weights).unwrap(),
        ))
    }

    /// Five rows across on `knots` of degree `p` (linear along), row `j` at `z = height(j)`.
    fn on_knots(p: usize, knots: Vec<f64>, height: impl Fn(usize) -> f64) -> Surface {
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(p, knots).unwrap();
        let points: Vec<[f64; 3]> = [0.0, 10.0]
            .iter()
            .flat_map(|&x| (0..5).map(move |j| (x, j)))
            .map(|(x, j)| [x, j as f64, height(j)])
            .collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(2, 5, points).unwrap(), None).unwrap(),
        ))
    }

    fn split(height: impl Fn(usize) -> f64) -> Surface {
        on_knots(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0], height)
    }

    fn simple(height: impl Fn(usize) -> f64) -> Surface {
        on_knots(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0], height)
    }

    /// [`super::meets_along`] of a face that is its net itself over `uv`.
    fn meets_along(
        plane: &Surface,
        net: &Surface,
        uv: &Extent2d,
        reach: f64,
        contact: Contact,
    ) -> Tangent {
        let read = NetRead::of(net, uv, (net, 0.0), false).unwrap();
        super::meets_along(plane, &square(), &read, reach, contact)
    }

    /// [`meets_along`], tangent to the first order.
    fn tangent_along(plane: &Surface, net: &Surface, uv: &Extent2d, reach: f64) -> Tangent {
        meets_along(plane, net, uv, reach, Contact::TANGENT)
    }

    fn whole() -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
    }

    const REACH: f64 = 1e-5;

    /// Proved with a strip of 0 up to outward rounding (subnormal-scale).
    fn nil(t: Tangent) -> bool {
        matches!(t, Tangent::Proved { delta } if (0.0..1e-100).contains(&delta))
    }

    /// Proved with a strip of 0 up to outward rounding, read through a root of order 3 or
    /// more of the least normal number (`2.2e-308^(1/4)`, about `1.2e-77`).
    fn tiny(t: Tangent) -> bool {
        matches!(t, Tangent::Proved { delta } if (0.0..1e-60).contains(&delta))
    }

    /// A net whose rim row and the next lie on the plane and whose other rows stand above it
    /// meets it only along the rim: exactly on the plane, `δ` is 0 up to the bound's outward
    /// rounding; rows a rounding off it
    /// give a strip of `sqrt(e / m)`, under the bar.
    #[test]
    fn a_net_tangent_to_a_plane_along_its_rim_meets_it_only_there() {
        let up = |j: usize| [0.0, 0.0, 1.0, 3.0, 6.0][j];
        for p in [2, 3, 4] {
            assert!(nil(tangent_along(
                &plane(0.0),
                &net(p, up, None),
                &whole(),
                REACH
            )));
        }
        // Rows 0 and 1 1e-15 off the plane: a strip about sqrt(1e-15) of the span wide.
        let off = |j: usize| if j < 2 { 1e-15 } else { up(j) };
        let Tangent::Proved { delta } =
            tangent_along(&plane(0.0), &net(4, off, None), &whole(), REACH)
        else {
            panic!("not proved");
        };
        assert!(delta > 0.0 && delta <= 0.25 * REACH, "delta {delta}");
        // The other rim, below the plane: the same.
        let down = |j: usize| -[6.0, 3.0, 1.0, 0.0, 0.0][j];
        assert!(matches!(
            tangent_along(&plane(0.0), &net(4, down, None), &whole(), REACH),
            Tangent::Proved { .. }
        ));
        // Two quadratic spans across at a double knot (a blend's split arc): the end span's
        // rows 0..2 are the piece's, rows 3 and 4 the far span's.
        assert!(nil(tangent_along(&plane(0.0), &split(up), &whole(), REACH)));
        // A single interior knot (multiplicity 1 < p): rows 0 and 1 reach past the end span.
        assert_eq!(
            tangent_along(&plane(0.0), &simple(up), &whole(), REACH),
            Tangent::NoProof
        );
        // Rational: the weights' ratio enters the bound (a weight of 4 on row 2 still proves).
        let Tangent::Proved { delta: dw } =
            tangent_along(&plane(0.0), &net(4, off, Some(4.0)), &whole(), REACH)
        else {
            panic!("rational not proved");
        };
        assert!(dw >= delta, "the ratio widens the strip: {dw} < {delta}");
    }

    /// A net touching the plane to the second order along its rim (row PF5204: a G2
    /// section's net on its support, its rim row and the two next in the plane, the others
    /// above) meets it only there, proved with the contact's order: `x^3 <= e / m`, so rows
    /// `1e-20` off give a strip `cbrt(1e-20)` (about `2.2e-7`) of the span wide, times the
    /// speed across (at most `p`, the rows a unit apart), under the bar. Read as a first-order
    /// contact, its third row on the plane is no proof; nor is a degree across under three.
    #[test]
    fn a_net_tangent_to_the_second_order_meets_the_plane_only_along_its_rim() {
        let second = Contact::Tangent { order: 2 };
        let up = |j: usize| [0.0, 0.0, 0.0, 1.0, 3.0][j];
        for p in [3, 4] {
            assert!(tiny(meets_along(
                &plane(0.0),
                &net(p, up, None),
                &whole(),
                REACH,
                second
            )));
            assert_eq!(
                meets_along(
                    &plane(0.0),
                    &net(p, up, None),
                    &whole(),
                    REACH,
                    Contact::TANGENT
                ),
                Tangent::NoProof
            );
        }
        assert_eq!(
            meets_along(&plane(0.0), &net(2, up, None), &whole(), REACH, second),
            Tangent::NoProof
        );
        let off = |j: usize| if j < 3 { 1e-20 } else { up(j) };
        let Tangent::Proved { delta } =
            meets_along(&plane(0.0), &net(4, off, None), &whole(), REACH, second)
        else {
            panic!("not proved");
        };
        let rho = scx_num::fmath::cbrt(1e-20);
        assert!(
            delta >= rho && delta <= 4.01 * rho && delta <= 0.25 * REACH,
            "delta {delta}"
        );
        // Third order (G3): rows 0..3 in the plane, degree 4.
        let g3 = |j: usize| [0.0, 0.0, 0.0, 0.0, 2.0][j];
        assert!(tiny(meets_along(
            &plane(0.0),
            &net(4, g3, None),
            &whole(),
            REACH,
            Contact::Tangent { order: 3 }
        )));
    }

    /// A G2 net between two planes (row PF5204): degree 7 across, its rim row and the three
    /// next on the plane (contact of order 3, `h^(n+2)` for n = 2), each rounded 1e-15 off it,
    /// the rows past at 0.1 to 1.6. The surfaces may truly cross `(1e-14)^(1/4)`, about
    /// `3.2e-4`, of the span from the rim, so the strip bound `delta` is past a quarter of the
    /// reach; but over that strip the net stands within `e + 1.6 C(7, 4) 1e-14`, about
    /// `5.6e-13`, of the plane: a band under the bar, proved by it. Read to the second order,
    /// row 3 on the plane is no proof.
    #[test]
    fn a_g2_net_between_planes_is_proved_by_its_band_not_its_strip() {
        let heights = [0.0, 0.0, 0.0, 0.0, 0.1, 0.4, 0.9, 1.6];
        let z = |j: usize| if j < 4 { 1e-15 } else { heights[j] };
        let n = net(7, z, None);
        let Tangent::Proved { delta } = meets_along(
            &plane(0.0),
            &n,
            &whole(),
            REACH,
            Contact::Tangent { order: 3 },
        ) else {
            panic!("not proved");
        };
        assert!(delta > 0.25 * REACH, "proved by the strip: {delta}");
        let rho = root_above(1e-15 / 0.1, 4);
        let band = band_height(1e-15, 1.6, 7, 4, rho, 1.0).unwrap();
        assert!(band > 1e-15 && band < 1e-12, "band {band}");
        assert_eq!(
            meets_along(
                &plane(0.0),
                &n,
                &whole(),
                REACH,
                Contact::Tangent { order: 2 }
            ),
            Tangent::NoProof
        );
        // A row past the plane's other side within the strip is no proof, band or not.
        let dip = |j: usize| if j == 4 { -0.1 } else { z(j) };
        assert_eq!(
            meets_along(
                &plane(0.0),
                &net(7, dip, None),
                &whole(),
                REACH,
                Contact::Tangent { order: 3 }
            ),
            Tangent::NoProof
        );
    }

    /// Row PF7660: a curvature round and a flat face on its rail's plane, no fact stated. The
    /// flat face is a plane, or a net lying in it (a body whose every face is one).
    #[test]
    fn a_smooth_rounds_net_stands_clear_of_a_flat_face_on_its_rail() {
        let heights = [0.0, 0.0, 0.0, 0.0, 0.1, 0.4, 0.9, 1.6];
        let z = |j: usize| if j < 4 { 1e-15 } else { heights[j] };
        for on in [plane(0.0), net(2, |_| 0.0, None)] {
            let over = whole();
            assert!(
                stands_clear(&bowed(7, z), &whole(), &on, over, REACH).is_some(),
                "{on:?}"
            );
            // It comes back through the plane past the rail: they do meet again.
            let back = |j: usize| if j == 7 { -0.5 } else { z(j) };
            assert_eq!(
                stands_clear(&bowed(7, back), &whole(), &on, over, REACH),
                None
            );
        }
    }

    /// A cubic across, linear along (y from 0 to 1), its rows at x = 0 to 3 with the heights `z` and
    /// the weights `w`, the rim at the low end or, `turned`, at the high one.
    fn rational_cubic(z: [f64; 4], w: [f64; 4], turned: bool) -> Surface {
        let across = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut rows = [0, 1, 2, 3];
        if turned {
            rows.reverse();
        }
        let points = rows
            .iter()
            .flat_map(|&j| [0.0, 1.0].map(|y| [j as f64, y, z[j]]))
            .collect();
        let weights = rows.iter().flat_map(|&j| [w[j]; 2]).collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(
                across,
                along,
                Net::new(4, 2, points).unwrap(),
                Some(Net::new(4, 2, weights).unwrap()),
            )
            .unwrap(),
        ))
    }

    /// The plane through (0, 0, `h`) whose normal is `z`, up or down.
    fn facing(h: f64, z: f64) -> Surface {
        plane_at([0.0, 0.0, h], [0.0, 0.0, z])
    }

    /// Row PF7660: three rows whose points lie in the plane and a fourth 2^-10 off it, 2^40 from the
    /// origin, where 1.5 times the plane's height is no double. The stored numerators of the two
    /// middle rows round to the other side, so the surface stands 4e-5 off the plane there at a
    /// quarter of the way and comes back through it well inside the face: the two are not clear of
    /// each other, whichever way the plane, the net or the rim is turned.
    #[test]
    fn rows_in_the_plane_whose_stored_numerators_leave_it_prove_nothing() {
        let (ulp, fall) = (
            scx_num::fmath::powi(2.0, -12),
            scx_num::fmath::powi(2.0, -10),
        );
        let h = scx_num::fmath::powi(2.0, 40) + ulp;
        // what the products round by, exactly: up by half an ulp of the plane's height
        assert_eq!((1.5 * h - h) - 0.5 * h, 0.5 * ulp);
        let over = Extent2d::from_bounds(-1.0, -1.0, 4.0, 2.0).unwrap();
        for side in [1.0, -1.0] {
            for normal in [1.0, -1.0] {
                for turned in [false, true] {
                    let what = format!("side {side} normal {normal} turned {turned}");
                    let on = facing(side * h, normal);
                    let heights = [h, h, h, h - fall].map(|z| side * z);
                    let n = rational_cubic(heights, [1.0, 1.5, 1.5, 1.0], turned);
                    assert_eq!(stands_clear(&n, &whole(), &on, over, REACH), None, "{what}");
                    // the row beside the rim alone rounded over: read as in the plane, and as
                    // free to leave it on the other rows' side
                    let heights = [h, h, h - fall, h - fall].map(|z| side * z);
                    let n = rational_cubic(heights, [1.0, 1.5, 1.0, 1.0], turned);
                    for contact in [Contact::TANGENT, Contact::Beside] {
                        assert_eq!(
                            meets_along(&on, &n, &whole(), REACH, contact),
                            Tangent::NoProof,
                            "{what} {contact:?}"
                        );
                    }
                }
            }
        }
    }

    /// The control of the last test: the same rational nets a part's size from the origin, whose
    /// products round too, are still proved clear.
    #[test]
    fn rational_rows_in_the_plane_near_the_origin_are_proved_clear() {
        let over = Extent2d::from_bounds(-1.0, -1.0, 4.0, 2.0).unwrap();
        // 1.3 times 10.1 is no double, nor is 0.7 times it
        assert_ne!(less_product(1.3 * 10.1, 10.1, 1.3).0, 0.0);
        for side in [1.0, -1.0] {
            for normal in [1.0, -1.0] {
                for turned in [false, true] {
                    let on = facing(side * 10.1, normal);
                    for heights in [[10.1, 10.1, 10.1, 9.1], [10.1, 10.1, 9.6, 9.1]] {
                        let heights = heights.map(|z| side * z);
                        let n = rational_cubic(heights, [1.0, 1.3, 0.7, 1.0], turned);
                        assert!(
                            stands_clear(&n, &whole(), &on, over, REACH).is_some(),
                            "{heights:?} normal {normal} turned {turned}"
                        );
                    }
                }
            }
        }
    }

    /// The root bound is above the root and within a few parts in 1e12 of it.
    #[test]
    fn root_above_bounds_the_root() {
        for (b, k) in [
            (8.0, 3),
            (1e-20, 3),
            (16.0, 4),
            (0.0, 3),
            (2.0, 5),
            (1e-279, 3),
        ] {
            let r = root_above(b, k);
            let exact = scx_num::fmath::powf(b, 1.0 / k as f64);
            assert!(
                r >= exact && r <= exact * (1.0 + 1e-11) + 1e-300,
                "{b} {k} {r}"
            );
        }
        // a bound under 1e-280 (here subnormal) reads as 1e-280: above its root, finite
        for b in [1e-320, 1e-300, 1e-285] {
            let sub = root_above(b, 3);
            assert!(sub >= scx_num::fmath::cbrt(b) && sub < 1e-90, "{b} {sub}");
        }
        assert_eq!(root_above(f64::NAN, 3), f64::INFINITY);
        assert_eq!(root_above(-1.0, 3), f64::INFINITY);
    }

    /// A net standing on the plane along its rim, crossing it (its rim row on the plane, the
    /// others on one side: a blend region's ruled side face on its support, SD7), meets it
    /// only there, degree 1 to 3 across; rows a rounding off it give a strip of `e / m`. Its
    /// next row on the plane too, or a row through it, is not a crossing contact.
    #[test]
    fn a_net_crossing_a_plane_along_its_rim_meets_it_only_there() {
        let up = |j: usize| [0.0, 1.0, 3.0, 6.0][j];
        let cross =
            |n: &Surface, h: f64| meets_along(&plane(h), n, &whole(), REACH, Contact::Crossing);
        for p in [1, 2, 3] {
            assert!(nil(cross(&net(p, up, None), 0.0)), "degree {p}");
        }
        let off = |j: usize| if j == 0 { 1e-15 } else { up(j) };
        let Tangent::Proved { delta } = cross(&net(3, off, Some(4.0)), 0.0) else {
            panic!("not proved");
        };
        assert!(delta > 0.0 && delta <= 0.25 * REACH, "delta {delta}");
        // A ruled face (degree 1 across) moved off by ten times the bar either way.
        for h in [10.0 * 0.25 * REACH, -10.0 * 0.25 * REACH, 0.5] {
            assert_eq!(
                cross(&net(1, up, None), h),
                Tangent::NoProof,
                "plane at {h}"
            );
        }
        // The next row on the plane too: a tangent contact, not a crossing one; a row below.
        let flat = |j: usize| [0.0, 0.0, 3.0, 6.0][j];
        assert_eq!(cross(&net(3, flat, None), 0.0), Tangent::NoProof);
        assert!(nil(meets_along(
            &plane(0.0),
            &net(3, flat, None),
            &whole(),
            REACH,
            Contact::TANGENT
        )));
        let both = |j: usize| [0.0, 1.0, -1.0, 6.0][j];
        assert_eq!(cross(&net(3, both, None), 0.0), Tangent::NoProof);
        // A crossing proof is no tangent one: a ruled face is not tangent along its rim.
        assert_eq!(
            meets_along(
                &plane(0.0),
                &net(1, up, None),
                &whole(),
                REACH,
                Contact::TANGENT
            ),
            Tangent::NoProof
        );
    }

    /// The plane moved off the tangent rows by ten times the bar's strip, through the net, or
    /// a row off it on both sides: no proof of a tangent contact (none refutes it: PF2753),
    /// as for surfaces this has no proof for.
    #[test]
    fn a_plane_off_the_rim_or_through_the_net_is_no_proof() {
        let up = |j: usize| [0.0, 0.0, 1.0, 3.0, 6.0][j];
        let n = net(4, up, None);
        for h in [10.0 * 0.25 * REACH, -10.0 * 0.25 * REACH, 0.5, 2.0] {
            assert_eq!(
                tangent_along(&plane(h), &n, &whole(), REACH),
                Tangent::NoProof,
                "plane at {h}"
            );
        }
        let both = |j: usize| [0.0, 0.0, 1.0, -1.0, 6.0][j];
        assert_eq!(
            tangent_along(&plane(0.0), &net(4, both, None), &whole(), REACH),
            Tangent::NoProof
        );
        // Not a plane, not a net, or a net of degree 1 across.
        assert_eq!(tangent_along(&n, &n, &whole(), REACH), Tangent::NoProof);
        assert_eq!(
            tangent_along(&plane(0.0), &plane(1.0), &whole(), REACH),
            Tangent::NoProof
        );
        assert_eq!(
            tangent_along(&plane(0.0), &net(1, |j| j as f64, None), &whole(), REACH),
            Tangent::NoProof
        );
    }

    /// A net of degree 2 along `u` (x = 0, 5, 10, its middle column bowed to y - 2, so each
    /// row across is a plane curve with area) and of degree `p` across `v`, row `j` at
    /// `y = j`, `z = height(j)`: its rim row `v = 0` lies in the plane `z = height(0)`.
    fn bowed(p: usize, height: impl Fn(usize) -> f64) -> Surface {
        let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut k = vec![0.0; p + 1];
        k.extend(vec![1.0; p + 1]);
        let across = KnotVector::new(p, k).unwrap();
        let points: Vec<[f64; 3]> = [(0.0, 0.0), (5.0, -2.0), (10.0, 0.0)]
            .iter()
            .flat_map(|&(x, bow)| (0..=p).map(move |j| (x, bow, j)))
            .map(|(x, bow, j)| [x, j as f64 + bow, height(j)])
            .collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(3, p + 1, points).unwrap(), None).unwrap(),
        ))
    }

    /// The plane through `o` with normal `z` (any direction not along x, for its frame).
    fn plane_at(o: [f64; 3], z: [f64; 3]) -> Surface {
        let x = if z[0].abs() > 0.5 {
            [0.0, 1.0, 0.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(o[0], o[1], o[2]),
                Vec3::new(z[0], z[1], z[2]),
                Vec3::new(x[0], x[1], x[2]),
            )
            .unwrap(),
        ))
    }

    /// A plane face's box: 20 x 20 about its origin.
    fn square() -> Extent2d {
        Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap()
    }

    /// The wall rising off its rim plane `z = 0`.
    fn rising() -> Surface {
        bowed(2, |j| j as f64)
    }

    #[test]
    fn a_net_standing_on_its_rim_plane_over_a_face_below_meets_it_only_there() {
        // Crossing the rim plane, the other face a plane below it.
        let below = plane_at([5.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
        let d = stands_clear(&rising(), &whole(), &below, square(), REACH);
        assert!(d.is_some_and(|d| d < 1e-12), "{d:?}");
        // Tangent to it (rows 0 and 1 in it), the other face touching it from below.
        let tangent = bowed(3, |j| if j < 2 { 0.0 } else { j as f64 });
        let touching = plane_at([5.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        assert!(stands_clear(&tangent, &whole(), &touching, square(), REACH).is_some());
        // A face of the net stopping short of the rim: its boundary is not the rim.
        let short = Extent2d::from_bounds(0.0, 0.1, 1.0, 1.0).unwrap();
        assert_eq!(
            stands_clear(&rising(), &short, &below, square(), REACH),
            None
        );
        // Not a NURBS net: no proof.
        assert!(stands_clear(&below, &square(), &rising(), whole(), REACH).is_none());
    }

    /// `size` times a ball's pipe beside the plane `z = 0`, as rolled over a crease: a straight rim on
    /// it, `x` from 0 to 10, the next row at `z = next` at its two ends and the rest at `z = rest`,
    /// `y = j` in row `j` across (one quadratic span, or two at a double knot for four numbers).
    fn beside(next: [f64; 2], rest: &[f64], size: f64) -> Surface {
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let knots = if rest.len() == 1 {
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]
        } else {
            vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]
        };
        let n = rest.len() + 2;
        let points: Vec<[f64; 3]> = [(0.0, next[0]), (10.0, next[1])]
            .into_iter()
            .flat_map(|(x, z)| {
                let zs = [0.0, z].into_iter().chain(rest.iter().copied());
                zs.enumerate()
                    .map(move |(j, z)| [x, j as f64, z].map(|c| c * size))
                    .collect::<Vec<_>>()
            })
            .collect();
        let across = KnotVector::new(2, knots).unwrap();
        let points = Net::new(2, n, points).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, points, None).unwrap(),
        ))
    }

    /// The strip's bound for [`beside`] against `z = h`, whole faces.
    fn clear(net: &Surface, h: f64) -> Option<f64> {
        let on = plane_at([5.0, 0.0, h], [0.0, 0.0, 1.0]);
        stands_clear(net, &whole(), &on, square(), REACH)
    }

    /// A pipe tangent to a plane at one end of its rim and clear of it on the way to the other
    /// (PF6891) meets it along the rim only: tangent at either end, on either side, at 2000 times the size.
    #[test]
    fn a_pipe_beside_a_plane_meets_it_only_along_its_rim() {
        for next in [[0.0, 3.0], [3.0, 0.0], [0.0, 0.0], [1.0, 3.0]] {
            for side in [1.0, -1.0] {
                for size in [1.0, 2000.0] {
                    let net = beside(next.map(|z| z * side), &[5.0 * side], size);
                    let d = clear(&net, 0.0);
                    assert!(
                        d.is_some_and(|d| d < 1e-100),
                        "{next:?} {side} {size}: {d:?}"
                    );
                }
            }
        }
    }

    /// A next row that dips `c` past the plane: `x^2 <= c / 5` at most `2 |(0, 1, 3)|` across is a
    /// quarter of the reach at `c = 7.8e-13`. Past that, and where the surface does cross the plane off
    /// its rim, nothing is proved; no more is proved of a row off the plane at 2000 times the size.
    #[test]
    fn a_pipe_whose_next_row_dips_past_the_plane_is_proved_up_to_the_bar() {
        for side in [1.0, -1.0] {
            let dips = |c: f64| beside([-c * side, 3.0 * side], &[5.0 * side], 1.0);
            let d = clear(&dips(7.5e-13), 0.0);
            assert!(d.is_some_and(|d| d > 2.4e-6 && d <= 0.25 * REACH), "{d:?}");
            for c in [8.1e-13, 1e-3, 0.5] {
                assert_eq!(clear(&dips(c), 0.0), None, "{c}");
            }
        }
        // the plane a rounding of its own height off the rim: 1e-15 is inside the bar, 4e-12 is not
        assert!(clear(&beside([0.0, 3.0], &[5.0], 1.0), 1e-15).is_some());
        assert_eq!(clear(&beside([0.0, 3.0], &[5.0], 2000.0), 4e-12), None);
    }

    /// A pipe that comes back to the plane away from its rim: its far row on it or past it, or a row
    /// of its next span.
    #[test]
    fn a_pipe_that_meets_the_plane_again_is_no_proof() {
        assert!(clear(&beside([0.0, 3.0], &[5.0, 5.0, 5.0], 1.0), 0.0).is_some());
        for rest in [&[0.0][..], &[-1.0], &[5.0, 1.0, -1.0], &[5.0, -9.0, 5.0]] {
            assert_eq!(clear(&beside([0.0, 3.0], rest, 1.0), 0.0), None, "{rest:?}");
        }
    }

    /// The plane face `o + u X + v Y` with the axes `x` and `z` kept as given.
    fn stored(o: [f64; 3], x: [f64; 3], z: [f64; 3]) -> Plane {
        let [o, x, z] = [o, x, z].map(|[a, b, c]| Vec3::new(a, b, c));
        Plane::new(Frame::from_axes(Point3::new(o.x, o.y, o.z), x, z).unwrap())
    }

    /// The net `(x, 2 t, a t^2)`, `x` from 0 to 10, its rim on `z = 0` and its next row there too.
    fn parabola(a: f64) -> NurbsSurface<3> {
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 10.0]
            .into_iter()
            .flat_map(|x| [[x, 0.0, 0.0], [x, 1.0, 0.0], [x, 2.0, a]])
            .collect();
        NurbsSurface::new(along, across, Net::new(2, 3, points).unwrap(), None).unwrap()
    }

    /// Each contact's bound for the rim `t = 0` of [`parabola`] against `on` over `uv`; the crossing
    /// contact has no proof for a net tangent to its plane, wherever the plane's points are.
    fn contacts(on: &Plane, uv: &Extent2d, net: &NurbsSurface<3>) -> [Tangent; 3] {
        [Contact::Crossing, Contact::TANGENT, Contact::Beside]
            .map(|c| on_face(on, uv, (net, 0.0), &whole(), ParamAxis::V, false, REACH, c))
    }

    /// Whether the whole decision proves it, the faces given in either order as stage 4 asks.
    fn either(on: &Plane, uv: Extent2d, net: &NurbsSurface<3>) -> [bool; 2] {
        let net = Surface::Nurbs(std::sync::Arc::new(net.clone()));
        let on = Surface::Plane(*on);
        let ask = |a: (&Surface, Extent2d), b: (&Surface, Extent2d)| {
            stands_clear(a.0, &a.1, b.0, b.1, REACH).is_some()
                || stands_clear(b.0, &b.1, a.0, a.1, REACH).is_some()
        };
        let (n, p) = ((&net, whole()), (&on, uv));
        [ask(n, p), ask(p, n)]
    }

    /// A stored frame's axes are square only up to rounding. With `X = (1, 0, 1e-15)` and `u` near `1e10`
    /// the plane's points are at `z = 1e-5`, off the plane through its origin square to `Z`: the net
    /// `(x, 2 t, t^2)` crosses them at `t = sqrt(1e-5)`, 0.00632 from its rim, and nothing may be proved.
    /// Turned about, `z = -1e-5` is clear of the net, and that is proved.
    #[test]
    fn a_plane_face_is_read_where_its_points_are_not_where_its_normal_says() {
        let uv = Extent2d::from_bounds(1e10, 0.0, 1e10 + 10.0, 2.0).unwrap();
        for side in [1.0, -1.0] {
            let net = parabola(side);
            let up = stored([-1e10, 0.0, 0.0], [1.0, 0.0, side * 1e-15], [0.0, 0.0, 1.0]);
            let past = Past::of_plane(&up, &uv, side).unwrap();
            assert!(
                past.within >= past.by && past.by >= 1e-5 && past.by < 1.001e-5,
                "{past:?}"
            );
            assert_eq!(contacts(&up, &uv, &net), [Tangent::NoProof; 3]);
            assert_eq!(either(&up, uv, &net), [false; 2]);
            let down = stored(
                [-1e10, 0.0, 0.0],
                [1.0, 0.0, -side * 1e-15],
                [0.0, 0.0, 1.0],
            );
            let past = Past::of_plane(&down, &uv, side).unwrap();
            assert!(past.by == 0.0 && past.within >= 1e-5, "{past:?}");
            let [crossing, tangent, beside] = contacts(&down, &uv, &net);
            assert_eq!(crossing, Tangent::NoProof);
            assert!(nil(tangent) && nil(beside), "{tangent:?} {beside:?}");
            assert_eq!(either(&down, uv, &net), [true; 2]);
        }
    }

    /// PF6987: the check of a stated contact reads the plane face where its points are, as the general
    /// proof does. On the plane of the test before, at `z = 1e-5` over its box, the net tangent along its
    /// rim meets it 0.00632 off the rim, and a wall standing on the rim 1e-5 up; neither is proved to
    /// meet it only along the rim, as both were with the height taken as zero.
    #[test]
    fn a_stated_contact_is_read_where_the_plane_faces_points_are() {
        let uv = Extent2d::from_bounds(1e10, 0.0, 1e10 + 10.0, 2.0).unwrap();
        let wall = net(1, |j| [0.0, 1.0][j], None);
        let round = Surface::Nurbs(std::sync::Arc::new(parabola(1.0)));
        let at = |lean: f64, n: &Surface, contact: Contact| {
            let on = stored([-1e10, 0.0, 0.0], [1.0, 0.0, lean], [0.0, 0.0, 1.0]);
            let read = NetRead::of(n, &whole(), (n, 0.0), false).unwrap();
            super::meets_along(&Surface::Plane(on), &uv, &read, REACH, contact)
        };
        for (n, contact) in [(&round, Contact::TANGENT), (&wall, Contact::Crossing)] {
            assert_eq!(at(1e-15, n, contact), Tangent::NoProof, "{contact:?}");
            // square to the bit, and leaning away: clear of the rows off the plane
            for lean in [0.0, -1e-15] {
                assert!(nil(at(lean, n, contact)), "{contact:?} {lean}");
            }
        }
    }

    /// The same net on frames as they are met: square to the bit, where the points are on the plane
    /// exactly, at any distance; and `X` a rounding off, where a face 10 from its origin is `1e-15` off.
    /// Then `x^2 <= 1e-15` leaves a strip `2 sqrt(1e-15)` wide, `6.3e-8`, and the proof holds.
    #[test]
    fn a_plane_face_near_its_origin_is_still_proved() {
        let net = parabola(1.0);
        for far in [0.0, 1e10] {
            let flat = stored([-far, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
            let uv = Extent2d::from_bounds(far, 0.0, far + 10.0, 2.0).unwrap();
            assert_eq!(Past::of_plane(&flat, &uv, 1.0), Some(Past::ON));
            let [_, tangent, beside] = contacts(&flat, &uv, &net);
            assert!(nil(tangent) && nil(beside), "{tangent:?} {beside:?}");
            assert_eq!(either(&flat, uv, &net), [true; 2]);
        }
        let uv = Extent2d::from_bounds(0.0, 0.0, 10.0, 2.0).unwrap();
        let near = stored([0.0; 3], [1.0, 0.0, 1e-16], [0.0, 0.0, 1.0]);
        let [_, tangent, beside] = contacts(&near, &uv, &net);
        for t in [tangent, beside] {
            assert!(
                matches!(t, Tangent::Proved { delta } if delta > 6.3e-8 && delta < 6.4e-8),
                "{t:?}"
            );
        }
        assert_eq!(either(&near, uv, &net), [true; 2]);
        // a face with no end has no bound off a frame that is not square to the bit
        let endless = Extent2d::from_bounds(f64::NEG_INFINITY, 0.0, f64::INFINITY, 2.0);
        assert!(endless.is_none_or(|uv| Past::of_plane(&near, &uv, 1.0).is_none()));
    }

    /// The height over the strip counts how far the plane face's own points stray from the plane, on
    /// either side: a net to the third order there, its strip too wide for the bar, is proved against a
    /// frame square to the bit and against one that leans by a rounding (`1e-12` over the face), and not
    /// against one that leans the face past a quarter of the reach.
    #[test]
    fn the_height_over_the_strip_counts_only_on_the_plane_itself() {
        let order = Contact::Tangent { order: 3 };
        let Surface::Nurbs(net) = net(4, |j| [1e-13, 1e-13, 1e-13, 1e-13, 1.0][j], None) else {
            panic!("a net");
        };
        let uv = Extent2d::from_bounds(1e3, 0.0, 1e3 + 10.0, 4.0).unwrap();
        let at = |lean: f64| {
            let on = stored([-1e3, 0.0, 0.0], [1.0, 0.0, lean], [0.0, 0.0, 1.0]);
            on_face(
                &on,
                &uv,
                (&net, 0.0),
                &whole(),
                ParamAxis::V,
                false,
                REACH,
                order,
            )
        };
        let far = Extent2d::from_bounds(1e10, 0.0, 1e10 + 10.0, 4.0).unwrap();
        let at_far = |lean: f64| {
            let on = stored([-1e10, 0.0, 0.0], [1.0, 0.0, lean], [0.0, 0.0, 1.0]);
            on_face(
                &on,
                &far,
                (&net, 0.0),
                &whole(),
                ParamAxis::V,
                false,
                REACH,
                order,
            )
        };
        assert!(matches!(at(0.0), Tangent::Proved { delta } if delta > REACH));
        assert!(matches!(at(-1e-15), Tangent::Proved { delta } if delta > REACH));
        assert!(matches!(at(1e-15), Tangent::Proved { delta } if delta > REACH));
        assert_eq!(at_far(-1e-15), Tangent::NoProof);
    }

    #[test]
    fn a_box_straddling_the_rim_plane_is_no_proof() {
        // The upright plane x = 5 reaches 10 past z = 0 (and past the planes x = 0, x = 10
        // of the net's other rims), so no rim bounds the common points.
        let upright = plane_at([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        assert_eq!(
            stands_clear(&rising(), &whole(), &upright, square(), REACH),
            None
        );
        // A plane below but tilted, its box crossing z = 0.
        let tilted = plane_at([5.0, 0.0, -1.0], [0.0, 0.5, 1.0]);
        assert_eq!(
            stands_clear(&rising(), &whole(), &tilted, square(), REACH),
            None
        );
    }

    #[test]
    fn a_net_leaving_its_rim_plane_on_both_sides_is_no_proof() {
        // Row 1 dips below the rim plane, row 2 rises above it.
        let dipping = bowed(2, |j| [0.0, -1.0, 2.0][j]);
        let below = plane_at([5.0, 0.0, -5.0], [0.0, 0.0, 1.0]);
        assert_eq!(
            stands_clear(&dipping, &whole(), &below, square(), REACH),
            None
        );
        // Falling from its rim to the far rim z = -2, through the other face at z = -1.5:
        // on the far side of neither rim's plane.
        let down = bowed(2, |j| -(j as f64));
        let between = plane_at([5.0, 0.0, -1.5], [0.0, 0.0, 1.0]);
        assert_eq!(
            stands_clear(&down, &whole(), &between, square(), REACH),
            None
        );
    }

    #[test]
    fn the_strip_past_a_quarter_of_the_reach_is_no_proof() {
        // The other face reaches 1e-7 past the rim plane, so a common point may lie a strip
        // off the rim: proved only where that strip is within a quarter of the reach.
        let past = plane_at([5.0, 0.0, 1e-7], [0.0, 0.0, 1.0]);
        let d = stands_clear(&rising(), &whole(), &past, square(), 1.0).unwrap();
        assert!(d > 1e-8 && d < 1e-6, "{d}");
        let bar = 4.0 * d;
        assert!(stands_clear(&rising(), &whole(), &past, square(), bar * (1.0 + 1e-9)).is_some());
        assert_eq!(
            stands_clear(&rising(), &whole(), &past, square(), bar * (1.0 - 1e-9)),
            None
        );
    }

    /// A wall of degree 1 across standing on the oblique plane through the origin with
    /// normal `(0, 0.6, 0.8)`: its rim row the bowed curve in the plane, its far row `h`
    /// along the normal and slid `slide` across the plane, so the wall leans.
    fn oblique(h: f64, slide: f64) -> Surface {
        let (e1, e2, n) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.8, -0.6),
            Vec3::new(0.0, 0.6, 0.8),
        );
        let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points: Vec<[f64; 3]> = [(0.0, 0.0), (5.0, -2.0), (10.0, 0.0)]
            .iter()
            .flat_map(|&(x, bow)| {
                [0.0, 1.0].map(move |j| e1 * x + e2 * (bow + j * slide) + n * (j * h))
            })
            .map(|p| [p.x, p.y, p.z])
            .collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(3, 2, points).unwrap(), None).unwrap(),
        ))
    }

    /// Two lofted bands on one section (PF3608, SolidCraft's #737 fin bands): a wall rising
    /// from an oblique plane and one falling from it along the same rim meet only along the
    /// rim. The boxes of the falling wall's pieces reach past the plane by its slant, too far
    /// for a proof; the control points of its patches lie on or below the plane, so the
    /// hull bound reads its reach as a rounding and the pair is proved, either way round.
    #[test]
    fn a_wall_leaving_an_oblique_rim_plane_is_bounded_by_its_hulls() {
        let (up, down) = (oblique(1.0, 0.5), oblique(-0.6, 0.3));
        for (net, other) in [(&up, &down), (&down, &up)] {
            let d = stands_clear(net, &whole(), other, whole(), REACH);
            assert!(d.is_some_and(|d| d < 1e-12), "{d:?}");
        }
        // The boxes alone: the falling wall's reach past the plane is its slant, not a
        // rounding.
        let Surface::Nurbs(n) = &up else {
            panic!("a net")
        };
        let (o, z) = rim_plane(n, ParamAxis::V, false).unwrap();
        let boxes = down.piece_boxes(whole()).unwrap();
        let by_boxes = past_boxes(&boxes, o, z, 1.0).unwrap();
        assert!(by_boxes > 0.1, "{by_boxes}");
        let Surface::Nurbs(m) = &down else {
            panic!("a net")
        };
        let by_hulls = past_hulls(&m.hulls_over(&whole()).unwrap(), o, z, 1.0).unwrap();
        assert!(by_hulls < 1e-12, "{by_hulls}");
        // A falling wall that dips back above the plane is still refused: the hulls bound
        // the reach, they do not hide it.
        let poking = oblique(0.6, 0.3);
        assert_eq!(stands_clear(&up, &whole(), &poking, whole(), REACH), None);
    }

    /// A wall of degree 2 along `x0 < x1` rising from the rim row at `x0` (its rim row y-z
    /// bowed through (0, 0.5)), the net of the box-past-the-domain tests.
    fn wall_at_x(x0: f64, x1: f64) -> Surface {
        let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points: Vec<[f64; 3]> = [(-5.0, 0.0), (0.0, 1.0), (5.0, 0.0)]
            .iter()
            .flat_map(|&(y, z)| [x0, x1].map(move |x| [x, y, z]))
            .collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(3, 2, points).unwrap(), None).unwrap(),
        ))
    }

    /// squeeze-review-1 (PF3608): the hull bound reads only the patches inside the other
    /// net's domain, so a face box past the domain is bounded by the piece boxes alone
    /// (as `hull_reach` in scx-bodyq): a periodic ring's lean column on the wrapped copy, or a
    /// clamped wall's continuation past its end, crosses the plane the hulls read as clear.
    #[test]
    fn a_face_box_past_the_others_domain_is_not_bounded_by_its_hulls() {
        let net = wall_at_x(20.0, 3000.0);
        let (ring1, ring2) = (ring(1), ring(2));
        for (other, uv) in [
            (&ring1, Extent2d::from_bounds(0.6, 0.0, 1.3, 1.0).unwrap()),
            (&ring2, Extent2d::from_bounds(-0.6, 0.0, 0.2, 1.0).unwrap()),
        ] {
            assert_eq!(
                stands_clear(&net, &whole(), other, uv, REACH),
                None,
                "{uv:?}"
            );
        }
        let up = oblique(1.0, 0.5);
        let down = oblique(-0.6, 0.3);
        for v in [-0.5, -1e-6] {
            let uv = Extent2d::from_bounds(0.0, v, 1.0, 1.0).unwrap();
            assert_eq!(
                stands_clear(&up, &whole(), &down, uv, REACH),
                None,
                "{uv:?}"
            );
        }
    }

    /// sa-review-1's ring (PF2733): a closed square wall of degree 1 along `u` (period 1,
    /// corners at u = 0, 0.25, 0.5, 0.75) and degree 2 across `v`, rows at z = 0, 1, 2; the
    /// column at `lean` leans out 1000 in x per row.
    fn ring(lean: usize) -> Surface {
        let corners = [
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (0.0, 0.0),
        ];
        let along = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points: Vec<[f64; 3]> = corners
            .iter()
            .enumerate()
            .flat_map(|(i, &(x, y))| (0..3_u8).map(move |j| (i, x, y, j)))
            .map(|(i, x, y, j)| {
                let out = if i % 4 == lean {
                    1000.0 * f64::from(j)
                } else {
                    0.0
                };
                [x + out, y, f64::from(j)]
            })
            .collect();
        let n = NurbsSurface::new(along, across, Net::new(5, 3, points).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap();
        Surface::Nurbs(std::sync::Arc::new(n))
    }

    #[test]
    fn a_face_box_past_a_periodic_nets_cut_is_enclosed_whole() {
        // The other face 1e-6 above the rim plane z = 0: the true crossing runs 1.4e-3 off
        // the rim at the leaning column. The face boxes reach it only past the cut.
        let above = plane_at([0.0, 0.0, 1e-6], [0.0, 0.0, 1.0]);
        let big = Extent2d::from_bounds(-1e4, -1e4, 1e4, 1e4).unwrap();
        let reach = 2e-5;
        let past_cut = Extent2d::from_bounds(0.5, 0.0, 1.3, 1.0).unwrap();
        assert_eq!(stands_clear(&ring(1), &past_cut, &above, big, reach), None);
        let before_cut = Extent2d::from_bounds(-0.3, 0.0, 0.2, 1.0).unwrap();
        assert_eq!(
            stands_clear(&ring(3), &before_cut, &above, big, reach),
            None
        );
        // The control: the lean inside the domain's box was always seen.
        let inside = Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap();
        assert_eq!(stands_clear(&ring(1), &inside, &above, big, reach), None);
        // The AR-24/SD7 path reads the same strip: a plane 1e-6 off the rim is no proof
        // past the cut either.
        let crossing =
            |uv: &Extent2d, lean| meets_along(&above, &ring(lean), uv, reach, Contact::Crossing);
        assert!(!matches!(crossing(&past_cut, 1), Tangent::Proved { .. }));
        assert!(!matches!(crossing(&before_cut, 3), Tangent::Proved { .. }));
        // A box wholly on the next copy, away from the lean (at u = 0.5), is read on its own
        // copy and proved: no blanket refusal of a box off the domain.
        let next_copy = Extent2d::from_bounds(1.05, 0.0, 1.2, 1.0).unwrap();
        assert!(stands_clear(&ring(2), &next_copy, &above, big, reach).is_some());
    }

    /// PF2736: a face box straddling the cut of a net periodic along the rim, or a period
    /// or more wide, is read copy for copy: the ring without a lean is proved on both, and
    /// a lean anywhere in the wrapped part is seen (the strip past the bar: no proof).
    /// Before, both boxes were refused (the enclosure of a box across the cut) and the other
    /// rims' refutations made the stated fact a false one; since PF2753 no rim refutes.
    #[test]
    fn a_face_box_across_a_periodic_nets_cut_or_a_period_wide_is_decided() {
        let above = plane_at([0.0, 0.0, 1e-6], [0.0, 0.0, 1.0]);
        let big = Extent2d::from_bounds(-1e4, -1e4, 1e4, 1e4).unwrap();
        let reach = 2e-5;
        // No column leans (4 is no index mod 4).
        let upright = 4;
        let crossing =
            |uv: &Extent2d, lean| meets_along(&above, &ring(lean), uv, reach, Contact::Crossing);
        let straddling = Extent2d::from_bounds(-0.2, 0.0, 0.2, 1.0).unwrap();
        let period_wide = Extent2d::from_bounds(-0.4, 0.0, 0.7, 1.0).unwrap();
        let twice = Extent2d::from_bounds(-1.5, 0.0, 1.5, 1.0).unwrap();
        for uv in [&straddling, &period_wide, &twice] {
            let Tangent::Proved { delta } = crossing(uv, upright) else {
                panic!("{uv:?}: {:?}", crossing(uv, upright));
            };
            // |S_v| about 2 over a strip about 1e-6 wide.
            assert!(
                delta > 1e-6 && delta <= 0.25 * reach,
                "{uv:?}: delta {delta}"
            );
            assert!(stands_clear(&ring(upright), uv, &above, big, reach).is_some());
        }
        // The lean at u = 0.75, on the copy before the cut: seen in the straddling box.
        assert_eq!(crossing(&straddling, 3), Tangent::NoProof);
        assert_eq!(crossing(&sa_review_past_cut(), 1), Tangent::NoProof);
        // Every lean is inside a box a period or more wide, the cut's column too.
        for lean in 0..4 {
            assert_eq!(
                crossing(&period_wide, lean),
                Tangent::NoProof,
                "lean {lean}"
            );
            assert_eq!(crossing(&twice, lean), Tangent::NoProof, "lean {lean}");
        }
        // A lean whose column's support (u in [0.25, 0.75]) misses the box leaves it proved.
        assert!(matches!(crossing(&straddling, 2), Tangent::Proved { .. }));
    }

    /// PF2753 (oc-review-1's probe): a net tangent to `z = 0` along `v = 0` whose control
    /// row 3 dips below the plane while the surface stays above it
    /// (`h = 6x²(1-x)² - 0.4x³(1-x) + 6x⁴ > 0` for `0 < x <= 1`) meets the plane only along
    /// its rim, so the stated fact is true: the check, whose hull cannot show it, is no
    /// proof, never a refutation (before, `Not`, and the Boolean refused it `FalseFact`).
    /// The surface's own points across, sampled, stay above the plane.
    #[test]
    fn a_true_tangency_whose_control_row_dips_below_the_plane_is_no_proof() {
        let z = |j: usize| [0.0, 0.0, 1.0, -0.1, 6.0][j];
        let n = net(4, z, None);
        let Surface::Nurbs(s) = &n else {
            panic!("a net")
        };
        let a = [scx_nurbs::Approach::Above, scx_nurbs::Approach::Above];
        for k in 1..=64_u8 {
            let v = f64::from(k) / 64.0;
            let h = s.point([0.5, v], a).unwrap()[2];
            assert!(h > 0.0, "the surface reaches the plane at v = {v}: {h}");
        }
        for contact in [Contact::TANGENT, Contact::Crossing] {
            assert_eq!(
                meets_along(&plane(0.0), &n, &whole(), REACH, contact),
                Tangent::NoProof,
                "{contact:?}"
            );
        }
        // The same net with row 3 on the plane's side is proved: only the hull differs.
        let above = |j: usize| [0.0, 0.0, 1.0, 0.1, 6.0][j];
        assert!(nil(tangent_along(
            &plane(0.0),
            &net(4, above, None),
            &whole(),
            REACH
        )));
    }

    /// sa-review-1's box past the cut: u in [0.5, 1.3].
    fn sa_review_past_cut() -> Extent2d {
        Extent2d::from_bounds(0.5, 0.0, 1.3, 1.0).unwrap()
    }

    /// PF2736: a rim that stands as the contact but whose partial across is not enclosed
    /// over the strip (a rational form over the whole face not proved positive) is no
    /// proof, as every other rim's: the stated fact is unsupported, not false. Degree 9 along `u` with weights 1000 at the ends and 0.001 between (the
    /// enclosure tests' `weights_not_proved_positive`), degree 2 across, rows at z = 0, 1, 2.
    #[test]
    fn a_rim_whose_partial_is_not_enclosed_is_no_proof_not_a_false_fact() {
        let along = KnotVector::new(9, [vec![0.0; 10], vec![1.0; 10]].concat()).unwrap();
        let across = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points: Vec<[f64; 3]> = (0..10_u8)
            .flat_map(|i| (0..3_u8).map(move |j| [f64::from(i), f64::from(j), f64::from(j)]))
            .collect();
        let weights: Vec<f64> = (0..10)
            .flat_map(|i| {
                let w = if i == 0 || i == 9 { 1000.0 } else { 0.001 };
                [w; 3]
            })
            .collect();
        let n = Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(
                along,
                across,
                Net::new(10, 3, points).unwrap(),
                Some(Net::new(10, 3, weights).unwrap()),
            )
            .unwrap(),
        ));
        assert_eq!(
            meets_along(&plane(0.0), &n, &whole(), REACH, Contact::Crossing),
            Tangent::NoProof
        );
        // A narrow face box along the rim is enclosed, and proved.
        let narrow = Extent2d::from_bounds(0.5, 0.0, 0.5, 1.0).unwrap();
        assert!(nil(meets_along(
            &plane(0.0),
            &n,
            &narrow,
            REACH,
            Contact::Crossing
        )));
    }

    /// The ring of degree 1 along (period 0.7) and degree 1 across: row 0 at z = -e (the
    /// rim, a rounding below the plane z = 0), row 1 = row 0 + (0, -1, 1 + e); the end
    /// column's row 1 moved by `gap` in -y (closed only to the stated scale).
    fn ring_of_period_0_7(e: f64, gap: f64) -> NurbsSurface<3> {
        use scx_nurbs_surface::ParamAxis;
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.175, 0.35, 0.525, 0.7, 0.7]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let cols = [(5.0, 0.0), (10.0, 0.0), (5.0, 10.0), (0.0, 0.0), (5.0, 0.0)];
        let mut points = Vec::new();
        for (i, &(x, y)) in cols.iter().enumerate() {
            let g = if i == 4 { gap } else { 0.0 };
            points.push([x, y, -e]);
            points.push([x, y - 1.0 - g, 1.0]);
        }
        NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None)
            .unwrap()
            .with_stated_period(ParamAxis::U)
            .unwrap()
    }

    /// PF2736 review (oc-review-1): a face box starting 1.8e-16 below copy 5's cut of a ring
    /// closed only to its stated scale (where lo / 0.7 rounds to 5). With the end side of
    /// the box dropped, the crossing was Proved with a bar the face's own common point at
    /// u = lo passed by 4.8e-8 of it. Whatever comes back, a proof must hold that point.
    #[test]
    fn a_box_just_below_a_copys_cut_proves_no_strip_its_face_passes() {
        use scx_nurbs::Approach;
        let n = ring_of_period_0_7(1e-9, 1e-7);
        let s = Surface::Nurbs(std::sync::Arc::new(n.clone()));
        let lo = 3.499_999_999_999_999_6_f64;
        assert!(lo < 3.5 && (lo / 0.7).floor() == 5.0);
        let uv = Extent2d::from_bounds(lo, 0.0, 3.6, 1.0).unwrap();
        // The face meets the plane at u = lo (read on the end side, as the evaluator reads
        // it) where the ruled column crosses z = 0; its distance from the rim there.
        let a = [Approach::Above, Approach::Above];
        let at = |p: [f64; 2]| n.point(p, a).unwrap();
        let (rim, top) = (at([lo, 0.0]), at([lo, 1.0]));
        let hit = at([lo, -rim[2] / (top[2] - rim[2])]);
        let dist = (0..3)
            .map(|c| (hit[c] - rim[c]) * (hit[c] - rim[c]))
            .sum::<f64>()
            .sqrt();
        // Bars a little above and below the true distance (a wide bar first gives the
        // scale): no proof may come back with a bar the face passes.
        let Tangent::Proved { delta } = meets_along(&plane(0.0), &s, &uv, 1.0, Contact::Crossing)
        else {
            panic!("no proof at a wide bar");
        };
        for reach in [
            4.0 * delta * (1.0 + 1e-9),
            4.0 * dist * (1.0 - 1e-9),
            4.0 * dist,
        ] {
            let got = meets_along(&plane(0.0), &s, &uv, reach, Contact::Crossing);
            assert!(
                !(matches!(got, Tangent::Proved { .. }) && dist > 0.25 * reach),
                "Proved {got:?} with bar {:e}, but the face meets the plane at u = {lo:?} \
                 {dist:e} from the rim",
                0.25 * reach
            );
        }
    }

    /// PF6977: a point of a face read through a net is only near the net's, and the claim holds that
    /// gap. The net `(x, t, z(t))` touches `z = 0` along `t = 0`; the face, `g` nearer the plane, meets
    /// it at `z(t) = g`, off the rim. The bound holds that point, and past the bar nothing is proved.
    #[test]
    fn the_gap_of_the_net_read_is_in_the_claim() {
        // z = 2 t^2 (Bernstein 0, 0, 2), y = 0, 1, 2: y = 2 t
        let n = net(2, |j| [0.0, 0.0, 2.0][j], None);
        let at = |gap: f64, reach: f64| {
            let read = NetRead::of(&n, &whole(), (&n, gap), false).unwrap();
            super::meets_along(&plane(0.0), &square(), &read, reach, Contact::TANGENT)
        };
        assert!(nil(at(0.0, REACH)));
        for gap in [1e-12, 1e-9, 1e-7] {
            let Tangent::Proved { delta } = at(gap, REACH) else {
                panic!("gap {gap}: not proved");
            };
            let off = 2.0 * (gap / 2.0).sqrt();
            assert!(delta >= off, "gap {gap}: {delta} < {off}");
        }
        // the face stands farther off the plane than a quarter of the reach over the strip
        assert_eq!(at(0.25 * REACH, REACH), Tangent::NoProof);
        // a crossing: the face's own rim is within the gap of the net's
        let n = net(1, |j| [0.0, 1.0][j], None);
        let read = NetRead::of(&n, &whole(), (&n, 1e-7), false).unwrap();
        let got = super::meets_along(&plane(0.0), &square(), &read, REACH, Contact::Crossing);
        assert!(
            matches!(got, Tangent::Proved { delta } if delta >= 2e-7),
            "{got:?}"
        );
    }

    /// A net of degree 2 along (`x = 10 u`) and 1 across, its rim a parabola on `z = 0`, its far row at the heights
    /// `1, 1, end`: over `u` the far row is at `(1 - u)^2 + 2 u (1 - u) + end u^2 = 1 - (1 - end) u^2`.
    fn sinking(end: f64) -> Surface {
        let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [(0.0, 0.0, 1.0), (5.0, -1.0, 1.0), (10.0, 0.0, end)]
            .into_iter()
            .flat_map(|(x, y, z)| [[x, y, 0.0], [x, y + 1.0, z]])
            .collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(3, 2, points).unwrap(), None).unwrap(),
        ))
    }

    /// PF6977: a net with no period runs on past its domain, where its control points say nothing. The
    /// face of `sinking(1e-3)` meets `z = 0` a second time, over its whole width, at
    /// `u = 1 / sqrt(0.999)`, 5.0e-4 past the end. A box that holds that line proves nothing; clamped
    /// to the domain, it was proved. A box that ends on the domain, or a rounding past it, is proved.
    #[test]
    fn a_second_contact_just_past_the_end_of_a_net_with_no_period_is_no_proof() {
        let n = sinking(1e-3);
        let Surface::Nurbs(net) = &n else {
            panic!("a net")
        };
        let again = 1.0 / 0.999_f64.sqrt();
        let above = [scx_nurbs::Approach::Above; 2];
        for v in [0.25, 1.0] {
            let q = net.point([again, v], above).unwrap();
            assert!(q[2].abs() < 1e-12, "{q:?}");
        }
        let at = |lo: f64, hi: f64| {
            let uv = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
            meets_along(&plane(0.0), &n, &uv, REACH, Contact::Crossing)
        };
        assert_eq!(at(0.5, 1.001), Tangent::NoProof);
        assert!(nil(at(0.5, 1.0)));
        for (lo, hi) in [
            (0.5, 1.0_f64.next_up()),
            (-1e-15, 0.5),
            (-1e-15, 1.0 + 1e-15),
        ] {
            assert!(
                matches!(at(lo, hi), Tangent::Proved { delta } if delta > 0.0 && delta < 1e-10),
                "{lo} {hi}: {:?}",
                at(lo, hi)
            );
        }
        // what a read of the face says of it, for the check against a cone too: `x` runs on by 10
        // a unit
        let strayed = |hi: f64| {
            let uv = Extent2d::from_bounds(0.5, 0.0, hi, 1.0).unwrap();
            NetRead::of(&n, &uv, (&n, 1e-7), false).unwrap().strayed()
        };
        // the read's own gap, rounded up
        assert!(strayed(1.0).is_some_and(|g| (1e-7..1.000_001e-7).contains(&g)));
        assert!(strayed(1.001).is_some_and(|g| g > 1e-2 && g < 2e-2));
        // a box off the domain altogether
        assert_eq!(at(1.2, 1.3), Tangent::NoProof);
        // the box past the rim itself: the face runs on through the plane there
        let below = Extent2d::from_bounds(0.0, -0.1, 0.5, 1.0).unwrap();
        assert_eq!(
            meets_along(&plane(0.0), &n, &below, REACH, Contact::Crossing),
            Tangent::NoProof
        );
        // the general proof reads the same strip
        let under = plane(0.0);
        let big = Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap();
        let past = Extent2d::from_bounds(0.5, 0.0, 1.001, 1.0).unwrap();
        let on = Extent2d::from_bounds(0.5, 0.0, 1.0, 1.0).unwrap();
        assert!(stands_clear(&n, &on, &under, big, REACH).is_some());
        assert_eq!(stands_clear(&n, &past, &under, big, REACH), None);
    }

    /// PF6977: on a net with a period the points past the cut are its own on the next copy. A ring whose
    /// wall comes back to the plane at the column just past the cut has it in its rows, and a box that
    /// reaches it only past the cut proves nothing; the upright ring is proved over the same box.
    #[test]
    fn a_second_contact_just_past_the_cut_of_a_net_with_a_period_is_no_proof() {
        let ring = |foot: f64| {
            let along =
                KnotVector::new(1, vec![0.0, 0.0, 0.001, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
            let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let corners = [
                (0.0, 0.0, 5.0),
                (0.04, 0.0, foot),
                (10.0, 0.0, 5.0),
                (10.0, 10.0, 5.0),
                (0.0, 10.0, 5.0),
                (0.0, 0.0, 5.0),
            ];
            let points = corners
                .into_iter()
                .flat_map(|(x, y, z)| [[x, y, 0.0], [x, y - 1.0, z]])
                .collect();
            Surface::Nurbs(std::sync::Arc::new(
                NurbsSurface::new(along, across, Net::new(6, 2, points).unwrap(), None)
                    .unwrap()
                    .with_period(ParamAxis::U)
                    .unwrap(),
            ))
        };
        let past = Extent2d::from_bounds(0.9, 0.0, 1.01, 1.0).unwrap();
        let at = |s: &Surface| meets_along(&plane(0.0), s, &past, REACH, Contact::Crossing);
        assert!(nil(at(&ring(5.0))));
        assert_eq!(at(&ring(0.0)), Tangent::NoProof);
        assert_eq!(at(&ring(-1.0)), Tangent::NoProof);
    }

    /// PF6977: a face of revolution read through its net, its box poking past the seam by `1e-9` of a
    /// turn: `read_as` cuts the strip off and holds it, `2 pi 5e-9`, in its gap. The claim holds it too,
    /// whether the net is marked with its period or not.
    #[test]
    fn the_strip_cut_off_at_a_seam_is_in_the_claim() {
        use scx_curve::Curve;
        use scx_num::budget::{Budget, Stop};
        use scx_surface::{Procedural, Revolution, read_as};
        // (5 + 2 t, 0, t^2) about Z: tangent to z = 0 along the circle of radius 5
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[5.0, 0.0, 0.0], [6.0, 0.0, 0.0], [7.0, 0.0, 1.0]];
        let g = Curve::Nurbs(std::sync::Arc::new(
            scx_nurbs::NurbsCurve::new(k, points, None).unwrap(),
        ));
        let turn = Revolution::new(
            &g,
            Extent1d::new(0.0, 1.0).unwrap(),
            Point3::ORIGIN,
            Vec3::Z,
        );
        let s = Surface::from(Procedural::new(turn.unwrap()).unwrap());
        for poke in [0.0, 1e-9] {
            let uv = Extent2d::from_bounds(-poke, 0.0, 0.5, 1.0).unwrap();
            let (net, gap) = read_as(
                &s,
                &uv,
                REACH,
                scx_num::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let strip = core::f64::consts::TAU * 5.0 * poke;
            assert!(matches!(*net, Surface::Nurbs(_)) && gap >= strip, "{gap}");
            let read = NetRead::of(&s, &uv, (&net, gap), false).unwrap();
            let got = super::meets_along(&plane(0.0), &square(), &read, REACH, Contact::TANGENT);
            // the face, `gap` nearer the plane, would meet it at t = sqrt(gap), 2 t from the rim
            assert!(
                matches!(got, Tangent::Proved { delta } if delta >= 2.0 * gap.sqrt()),
                "{poke}: {got:?}, gap {gap}"
            );
        }
    }
}
