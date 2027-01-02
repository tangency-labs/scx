// Written for solidcorex. Apache-2.0.
//! A net that touches a plane at one of its own corners and leaves it from there, slowly along one of
//! its edges (issue 3558): a round that runs on over the end of a curvature-continuous one, and the
//! flat face both leave. The round touches the plane where its first section ends, falls away from it
//! along the section by the square of the way, and along its other edge by the third power or higher.
//! The boolean asks it of a part standing on the flat face, and the check of what the two make: what
//! the one decided is one place the other never reads as a crossing.
//!
//! The fitted round may stand over the plane by a rounding of its fit for the first tenth of a
//! millimetre. The two then cross there, along a curve whose heights are all far under the coincidence,
//! and a general intersector has nothing to hold on to.
//!
//! # The proof
//!
//! Write `h` for a point's height over the plane, on the side the net leaves it to, and `g` for how far a
//! common point of the two faces may lie from the net's own point and past the plane (the face's
//! gap from its net, and the lean of the plane's stored axes): a common point has a point of the net with
//! `h <= g`. The net's Bézier patches are halved until each piece is one of two things, read from its
//! coefficients (`w h` and `w`, the weights `w` positive: `h` over the piece lies in their quotients'
//! hull):
//!
//! - **clear**: `h > g` all over, and `h` past half the bar below, so no common point is one of its own;
//! - **near**: `|h|`, with the gap and the lean, within a quarter of the coincidence all over (the bar).
//!
//! Every common point is then of a near piece. The near pieces are reached from the corner over near pieces
//! that share a point, and stop short of the other ends of the two sides that end there. That alone joins
//! no common points: a net may stay near the plane, clear of it, and cross it again further on. So each
//! piece where `h > g` is not proved has to be of the corner's own Bézier patch, a patch with a corner
//! farther from the plane than the coincidence, and its coefficients have to show one contact
//! ([`one_contact`]), for a side of it that ends at the corner:
//!
//! - **across**, away from that side, no row of heights is under the one before ([`rises`]): from a common
//!   point straight to the side every point is one too, so each hangs on a point of the side;
//! - **along** the side, from the corner, the coefficients of `w h - g w` are first at most zero and then
//!   above it, and the last is above. A polynomial has no more sign changes than its coefficients, so the
//!   side is within `g` over one stretch that begins at the corner and ends inside the patch, and nowhere
//!   after it. The same is asked of `w h` alone, the net's own contact.
//!
//! So the net and the plane meet in one connected place, up to the rounding of the net's own points, and
//! share no stretch of a side: a side on the plane for a stretch is on it for all of its span, whose last
//! coefficient is then not above.
//!
//! # The trims
//!
//! That is of the net and the plane, and the faces are parts of them: a rim that runs through the one
//! place can take its beginning away and leave a piece further on. What is proved of the two trimmed faces
//! is this: **no rim of either enters the place where the two surfaces meet, but within the coincidence of
//! the corner, so whatever the trimmed faces share is joined, inside both of them, to that corner**
//! ([`uncut`]). The place is covered by the near pieces that are not proved clear: on the net by their
//! boxes of parameters, on the plane by their control points' boxes, widened by a quarter of the
//! coincidence and the gap, in the plane's axes and in axes along the net's sides at the corner. Each rim
//! is halved until each piece of it is off the cover or beside the corner; on the net it may also run on a
//! side of the domain or past it, where it cuts nothing off. That is read with no allowance: a rim inside the
//! domain by a rounding is inside. A rim that runs along the place, through it or around a part of it has no
//! such pieces, and no answer is given.
//!
//! The caller asks that the corner is a point both faces have, and that they have none known elsewhere.
//!
//! No answer is given, and the pair is left to the search, for: a net that rises over the plane by more
//! than that quarter beside the corner (a piece neither clear nor near is halved until one is near off
//! the sides, or the pieces run out), or by a good part of it, for then a piece where the two may meet
//! can lie off the sides; one that comes back to the plane further on, near it or not; a contact
//! along a side or a part of one, which has its own proofs; and one along a line inside the net.
//!
//! The knots, the patches, the pieces and the search among the near ones are charged to the caller's
//! budget before they are read, and the stop is asked with each charge. Either comes out as itself
//! ([`Halted`]).

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::bezier::{Patch, patches_over};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::Plane;
use crate::one_to_one::Halted;

/// The most pieces read before the proof is given up, of the net and of the rims.
const PIECES: usize = 1024;

/// A rim of a face: its pcurve, and the stretch of it used.
pub type Rim<'a> = (&'a Curve2, Extent1d);

/// A piece of a patch: where it lies, and the coefficients of `w h`, `w x`, `w y` and `w` over it, `u` outer, `x`
/// and `y` along the plane's axes from its origin.
#[derive(Clone)]
struct Piece {
    /// Where it begins and ends in `u` and in `v`, each enclosed: the middles it was halved at are rounded.
    ends: [[Ivl; 2]; 2],
    /// Whether a corner of the patch it is a piece of is proved farther from the plane than the coincidence.
    leaves: bool,
    /// The patch it is a piece of, in the patches' order.
    patch: usize,
    h: Vec<Vec<Ivl>>,
    at: [Vec<Vec<Ivl>>; 2],
    w: Vec<Vec<Ivl>>,
}

impl Piece {
    /// `patch` over `plane`, whose normal has the length `len`, for the coincidence `reach`.
    /// `None` where a weight is not proved positive.
    fn of(patch: &Patch, (plane, len): (&Plane, Ivl), reach: f64) -> Option<Self> {
        let frame = plane.frame();
        let (o, axes) = (frame.origin(), [*frame.z(), *frame.x(), *frame.y()]);
        let q = patch.degrees.1;
        let (mut h, mut w) = (Vec::new(), Vec::new());
        let mut at = [Vec::new(), Vec::new()];
        for row in patch.net.chunks(q + 1) {
            let (mut hs, mut ws) = (Vec::new(), Vec::new());
            let (mut xs, mut ys) = (Vec::new(), Vec::new());
            for (c, e) in row {
                let [c0, c1, c2, c3] = *c;
                let [e0, e1, e2, e3] = *e;
                let [x, y, zz, weight] = [(c0, e0), (c1, e1), (c2, e2), (c3, e3)]
                    .map(|(c, e)| Ivl::from(c) + Ivl::new(-e, e));
                if !weight.is_positive() {
                    return None;
                }
                let [height, along_x, along_y] = axes.map(|z| {
                    (x - weight * Ivl::from(o.x)) * Ivl::from(z.x)
                        + (y - weight * Ivl::from(o.y)) * Ivl::from(z.y)
                        + (zz - weight * Ivl::from(o.z)) * Ivl::from(z.z)
                });
                hs.push(height / len);
                xs.push(along_x);
                ys.push(along_y);
                ws.push(weight);
            }
            h.push(hs);
            w.push(ws);
            let [x, y] = &mut at;
            x.push(xs);
            y.push(ys);
        }
        let ends = |r: &Vec<Ivl>| [r.first().copied(), r.last().copied()];
        let corners = |rows: &[Vec<Ivl>]| [rows.first().map(ends), rows.last().map(ends)];
        let leaves = (corners(&h).into_iter().flatten().flatten())
            .zip(corners(&w).into_iter().flatten().flatten())
            .any(|(h, w)| match (h, w) {
                (Some(h), Some(w)) => {
                    let by = Ivl::from(reach) * w;
                    (h - by).lo > 0.0 || (h + by).hi < 0.0
                }
                _ => false,
            });
        Some(Self {
            ends: [
                [Ivl::from(patch.lo.x), Ivl::from(patch.hi.x)],
                [Ivl::from(patch.lo.y), Ivl::from(patch.hi.y)],
            ],
            leaves,
            patch: 0,
            h,
            at,
            w,
        })
    }

    /// Whether `holds` of every pair of coefficients.
    fn all(&self, holds: impl Fn(Ivl, Ivl) -> bool) -> bool {
        self.h
            .iter()
            .flatten()
            .zip(self.w.iter().flatten())
            .all(|(h, w)| holds(*h, *w))
    }

    /// The most the heights change along `u` and along `v`: the piece is halved across the greater.
    fn changes(&self) -> [f64; 2] {
        let step = |a: &Ivl, b: &Ivl| (*a - *b).mag();
        let along_u = self
            .h
            .windows(2)
            .filter_map(|p| p.first().zip(p.last()))
            .flat_map(|(a, b)| a.iter().zip(b).map(|(a, b)| step(a, b)))
            .fold(0.0_f64, f64::max);
        let along_v = self
            .h
            .iter()
            .flat_map(|r| r.windows(2).filter_map(|p| p.first().zip(p.last())))
            .map(|(a, b)| step(a, b))
            .fold(0.0_f64, f64::max);
        [along_u, along_v]
    }

    /// The two halves, across `u` or `v`. `None` where the box has no middle left.
    fn halved(&self) -> Option<[Self; 2]> {
        let [along_u, along_v] = self.changes();
        let across_u = along_u > along_v;
        let [u, v] = self.ends;
        let [a, b] = if across_u { u } else { v };
        // the coefficients are those of the halves at the exact middle
        let mid = (a + b) * Ivl::from(0.5);
        if !(a.hi < mid.lo && mid.hi < b.lo) {
            return None;
        }
        let halves = |rows: &[Vec<Ivl>]| {
            if across_u {
                halved_rows(rows)
            } else {
                halved_columns(rows)
            }
        };
        let [x, y] = &self.at;
        let ([hl, hh], [wl, wh]) = (halves(&self.h), halves(&self.w));
        let ([xl, xh], [yl, yh]) = (halves(x), halves(y));
        let [low, high] =
            [[a, mid], [mid, b]].map(|half| if across_u { [half, v] } else { [u, half] });
        Some([
            Self {
                ends: low,
                leaves: self.leaves,
                patch: self.patch,
                h: hl,
                at: [xl, yl],
                w: wl,
            },
            Self {
                ends: high,
                leaves: self.leaves,
                patch: self.patch,
                h: hh,
                at: [xh, yh],
                w: wh,
            },
        ])
    }

    /// Its control points in the plane's axes.
    fn points(&self) -> impl Iterator<Item = [Ivl; 2]> + '_ {
        let [x, y] = &self.at;
        (x.iter().flatten())
            .zip(y.iter().flatten())
            .zip(self.w.iter().flatten())
            .map(|((x, y), w)| [*x / *w, *y / *w])
    }

    /// Its points at the ends of its sides, in the plane's axes.
    fn corners(&self) -> Option<[[Ivl; 2]; 4]> {
        let [x, y] = &self.at;
        let at = |rows: &[Vec<Ivl>]| {
            let (a, b) = (rows.first()?, rows.last()?);
            Some([*a.first()?, *a.last()?, *b.first()?, *b.last()?])
        };
        let ([x0, x1, x2, x3], [y0, y1, y2, y3]) = (at(x)?, at(y)?);
        let [w0, w1, w2, w3] = at(&self.w)?;
        Some(
            [(x0, y0, w0), (x1, y1, w1), (x2, y2, w2), (x3, y3, w3)]
                .map(|(x, y, w)| [x / w, y / w]),
        )
    }

    /// The box of its parameters, which holds all of it.
    fn over(&self) -> [Ivl; 2] {
        self.ends.map(|[a, b]| Ivl::new(a.lo, b.hi))
    }

    /// Whether the two boxes, ends included, share a point.
    fn meets(&self, o: &Self) -> bool {
        share_a_point(self.over(), o.over())
    }
}

/// Whether `x` is in `over`, its ends included.
fn holds(over: Ivl, x: f64) -> bool {
    over.lo <= x && x <= over.hi
}

/// Whether two boxes, ends included, share a point.
fn share_a_point(a: [Ivl; 2], b: [Ivl; 2]) -> bool {
    a.iter().zip(&b).all(|(a, b)| a.lo <= b.hi && b.lo <= a.hi)
}

/// The two halves of a row (de Casteljau at the middle).
fn halved(row: &[Ivl]) -> [Vec<Ivl>; 2] {
    let half = Ivl::from(0.5);
    let mut c = row.to_vec();
    let (mut low, mut high) = (Vec::new(), Vec::new());
    while let (Some(a), Some(b)) = (c.first(), c.last()) {
        low.push(*a);
        high.push(*b);
        c = c
            .windows(2)
            .map(|w| w.iter().fold(Ivl::from(0.0), |s, x| s + *x) * half)
            .collect();
    }
    high.reverse();
    [low, high]
}

/// Each row halved: the piece halved across `v`.
fn halved_columns(rows: &[Vec<Ivl>]) -> [Vec<Vec<Ivl>>; 2] {
    let (low, high) = rows
        .iter()
        .map(|r| {
            let [a, b] = halved(r);
            (a, b)
        })
        .unzip();
    [low, high]
}

/// Each column halved: the piece halved across `u`.
fn halved_rows(rows: &[Vec<Ivl>]) -> [Vec<Vec<Ivl>>; 2] {
    halved_columns(&turned(rows)).map(|h| turned(&h))
}

/// Rows for columns.
fn turned(rows: &[Vec<Ivl>]) -> Vec<Vec<Ivl>> {
    let n = rows.first().map_or(0, Vec::len);
    (0..n)
        .map(|j| rows.iter().filter_map(|r| r.get(j).copied()).collect())
        .collect()
}

/// The heights of the points `o + u X + v Y` of `plane` over `uv` over the plane through its origin
/// `o` with its own axis `Z` as normal, which the stored axes are square to only up to rounding.
fn lean(plane: &Plane, uv: &Extent2d) -> Ivl {
    let frame = plane.frame();
    let z = *frame.z();
    let rise = |a: Vec3, lo: f64, hi: f64| {
        let dot = Ivl::from(a.x) * Ivl::from(z.x)
            + Ivl::from(a.y) * Ivl::from(z.y)
            + Ivl::from(a.z) * Ivl::from(z.z);
        dot * Ivl::new(lo, hi)
    };
    (rise(*frame.x(), uv.x_min(), uv.x_max()) + rise(*frame.y(), uv.y_min(), uv.y_max()))
        / length(z)
}

/// The length of `z`, enclosed.
fn length(z: Vec3) -> Ivl {
    (Ivl::from(z.x).square() + Ivl::from(z.y).square() + Ivl::from(z.z).square()).sqrt()
}

/// The work of one patch or piece of `net`: a unit for each 16 coefficients, as a
/// [`Budget`]'s other callers charge theirs.
fn units(net: &NurbsSurface<3>) -> u64 {
    let of = |axis| net.degree(axis) as u64 + 1;
    (of(ParamAxis::U) * of(ParamAxis::V)).div_ceil(16)
}

/// The corner of `net` where alone a face on it touches a face on `plane`, up to a quarter of the
/// coincidence `reach` (module docs); `None` where no corner gives the proof. `uv` is the box of the
/// net's face, `gap` how far at most a point of that face lies from the net's points over its domain,
/// and `plane_uv` the plane face's box. `rims` are all the rims of the net's face, and of the plane's.
///
/// # Errors
///
/// [`Halted`] where `budget` ran out or `stop` is set.
pub fn touches_at(
    (net, uv, gap): (&NurbsSurface<3>, &Extent2d, f64),
    (plane, plane_uv): (&Plane, &Extent2d),
    rims: [&[Rim<'_>]; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, Halted> {
    let mut pay = |n: u64| {
        if stop.is_set() {
            return Err(Halted::Stopped);
        }
        budget.charge(n).map_err(Halted::Exhausted)
    };
    // a face or a plane read with no bound has no proof
    if !gap.is_finite() {
        return Ok(None);
    }
    pay(4)?;
    // a rim on another copy of the net, or past its pcurve's knots, is not read
    let read_whole = |(c, over): &Rim<'_>| match c {
        Curve2::Nurbs(n) => {
            let knots = n.domain();
            knots.min() <= over.min() && over.max() <= knots.max()
        }
        _ => true,
    };
    let periods = [ParamAxis::U, ParamAxis::V].map(|a| net.period(a).is_some());
    if periods.contains(&true) || !rims.iter().copied().flatten().all(read_whole) {
        return Ok(None);
    }
    let d = net.domain();
    let each = units(net);
    let frame = plane.frame();
    let (o, z) = (frame.origin(), *frame.z());
    let bar = 0.25 * reach;
    // the net's corners the face reaches along both sides
    let us = [
        (d.x_min(), uv.x_min() <= d.x_min()),
        (d.x_max(), uv.x_max() >= d.x_max()),
    ];
    let vs = [
        (d.y_min(), uv.y_min() <= d.y_min()),
        (d.y_max(), uv.y_max() >= d.y_max()),
    ];
    let corners = us
        .into_iter()
        .flat_map(|u| vs.into_iter().map(move |v| (u, v)))
        .filter(|(u, v)| u.1 && v.1)
        .map(|(u, v)| Point2::new(u.0, v.0));
    // perf: a point of each corner the face reaches, for a net beside a plane that the general
    // intersector would otherwise trace; then, where one is on the plane, the net's Bézier patches, which
    // the intersector would build, and the halving of the few that are not clear of it
    let mut read = None;
    for c in corners {
        // each from inside the domain
        let from = |low: bool| {
            if low {
                Approach::Above
            } else {
                Approach::Below
            }
        };
        let sides = [from(c.x <= d.x_min()), from(c.y <= d.y_min())];
        let Ok(p) = net.point([c.x, c.y], sides).map(Point3::from_array) else {
            continue;
        };
        if (p - o).dot(z).abs() > bar {
            continue;
        }
        let pieces = if let Some(pieces) = &read {
            pieces
        } else {
            let Some(pieces) = pieces_of(net, plane, reach, each, &mut pay)? else {
                return Ok(None);
            };
            read.insert(pieces)
        };
        let leaning = (gap, lean(plane, plane_uv), rounding_of(net, o));
        let place = leaves_from(pieces, (c, &d), leaning, bar, |n| {
            pay(each.saturating_mul(n))
        })?;
        let Some(place) = place else {
            continue;
        };
        let by = p - o;
        let at = [frame.x(), frame.y()].map(|a| by.dot(*a));
        if uncut(&place, (&d, rims), at, (bar + gap, reach), &mut pay)? {
            return Ok(Some(p));
        }
    }
    Ok(None)
}

/// The Bézier patches of `net` over `plane`, for the coincidence `reach`,
/// `each` the work of one;
/// `None` where one has no such form or a weight not proved positive.
fn pieces_of(
    net: &NurbsSurface<3>,
    plane: &Plane,
    reach: f64,
    each: u64,
    pay: &mut impl FnMut(u64) -> Result<(), Halted>,
) -> Result<Option<Vec<Piece>>, Halted> {
    let axes = [ParamAxis::U, ParamAxis::V];
    let knots: usize = axes.map(|a| net.knots(a).len()).iter().sum();
    pay((knots as u64).div_ceil(16))?;
    let [u, v] = axes.map(|a| {
        let spans = net.knots(a).windows(2).filter(|w| w.first() < w.last());
        spans.count() as u64
    });
    pay(u.saturating_mul(v).saturating_mul(each))?;
    let len = length(*plane.frame().z());
    let made = patches_over(net, &net.domain());
    Ok(made.and_then(|(_, _, all)| {
        let one = |(patch, p)| {
            Some(Piece {
                patch,
                ..Piece::of(p, (plane, len), reach)?
            })
        };
        all.iter().enumerate().map(one).collect()
    }))
}

/// How far the rounding of its own points may move `net` against a plane through `o`: 64 units in the
/// last place of the largest coordinate. Heights no farther apart than that are not told from one another.
fn rounding_of(net: &NurbsSurface<3>, o: Point3) -> f64 {
    let points = net.points().points().iter().flatten();
    let size = (points.copied().chain([o.x, o.y, o.z])).fold(0.0_f64, |m, x| m.max(x.abs()));
    64.0 * f64::EPSILON * size
}

/// Whether the heights `s h / w` never fall by more than `rounding` going across from the first row, along any line
/// of the patch. `None` where the weights aren't shown to be a product of one factor across and one along, as a
/// section's are all along a round: each row is then a curve of its own with the weights of the first, a point
/// across is a mean of the rows', and the mean moves towards the later rows all the way.
fn rises(h: &[Vec<Ivl>], w: &[Vec<Ivl>], s: f64, rounding: f64) -> Option<bool> {
    let first = w.first()?;
    let lead = *first.first()?;
    let least = first.iter().fold(f64::INFINITY, |m, w| m.min(w.lo));
    let steps = f64::from(u32::try_from(h.len().saturating_sub(1).max(1)).ok()?);
    // half of the rounding for the weights: all within a part `t` of the product move a mean of the heights by at
    // most `2 t / (1 - t)` of the highest
    let highest = (h.iter().flatten().zip(w.iter().flatten()))
        .fold(0.0_f64, |m, (h, w)| m.max(h.mag() / w.lo));
    let part = (rounding / (5.0 * highest.max(rounding))).min(1e-9);
    let slack = Ivl::from(0.5 * rounding) * Ivl::from(least) / Ivl::from(steps);
    let mut before: Option<Vec<Ivl>> = None;
    for (h, w) in h.iter().zip(w) {
        let factor = *w.first()? / lead;
        let product = |(w, of): (&Ivl, &Ivl)| (*w - factor * *of).mag() <= part * w.lo;
        if !(factor.is_positive() && w.iter().zip(first).all(product)) {
            return None;
        }
        let row: Vec<Ivl> = h.iter().map(|h| Ivl::from(s) * *h / factor).collect();
        if let Some(before) = before
            && !(row.iter().zip(&before)).all(|(h, b)| (*h - *b + slack).lo >= 0.0)
        {
            return Some(false);
        }
        before = Some(row);
    }
    Some(true)
}

/// Whether the patch `p` meets the plane, at heights `s h` up to `apart`, in one connected place that holds
/// its corner at the low or high ends `low` of `u` and `v`, and in no stretch of a side (module docs).
/// Heights within `rounding` of one another count as equal.
fn one_contact(p: &Piece, s: f64, apart: Ivl, rounding: f64, low: [bool; 2]) -> bool {
    // from the corner: rows along the side, the corner's first, each from the side on
    let from = |rows: &[Vec<Ivl>]| {
        let mut rows = rows.to_vec();
        if !low[0] {
            rows.reverse();
        }
        if !low[1] {
            for row in &mut rows {
                row.reverse();
            }
        }
        rows
    };
    let (h, w) = (from(&p.h), from(&p.w));
    let sides = [(turned(&h), turned(&w)), (h, w)];
    sides.iter().any(|(h, w)| {
        // `h[i][j]`: `i` across from the side `i = 0`, `j` along it from the corner
        let Some(rises) = rises(h, w, s, rounding) else {
            return false;
        };
        let leaves_once = |by: Ivl| {
            let by = by + Ivl::from(rounding);
            let (Some(h), Some(w)) = (h.first(), w.first()) else {
                return false;
            };
            let side = h.iter().zip(w).map(|(h, w)| Ivl::from(s) * *h - by * *w);
            let (mut met, mut left) = (false, false);
            for c in side {
                if c.lo > 0.0 {
                    left = true;
                } else if c.hi <= 0.0 && !left {
                    met = true;
                } else {
                    return false;
                }
            }
            met && left
        };
        rises && [Ivl::from(0.0), apart].into_iter().all(leaves_once)
    })
}

/// The proof for the corner at `c` of the net's domain `d`: the pieces that hold every place where the net is
/// at the plane. `None` where it is not given. `pay` charges that many pieces.
fn leaves_from(
    pieces: &[Piece],
    (c, d): (Point2, &Extent2d),
    (gap, lean, rounding): (f64, Ivl, f64),
    bar: f64,
    mut pay: impl FnMut(u64) -> Result<(), Halted>,
) -> Result<Option<Vec<Piece>>, Halted> {
    pay(pieces.len() as u64)?;
    // the side the net leaves the plane to, read where it is farthest from it
    let far = pieces
        .iter()
        .flat_map(|p| p.h.iter().flatten())
        .max_by(|a, b| a.mag().total_cmp(&b.mag()));
    let s = match far {
        Some(h) if h.lo > 0.0 => 1.0,
        Some(h) if h.hi < 0.0 => -1.0,
        _ => return Ok(None),
    };
    // the most of `s h` over the plane face, at least zero, and the most of `|h|`
    let past = (Ivl::from(s) * lean).hi.max(0.0);
    let apart = Ivl::from(past) + Ivl::from(gap);
    let clear = Ivl::from(apart.hi.max(0.5 * bar));
    let near = Ivl::from(bar) - Ivl::from(gap) - Ivl::from(lean.mag());
    if !(gap >= 0.0 && near.lo > 0.0 && clear.hi.is_finite()) {
        return Ok(None);
    }
    let over = |p: &Piece, by: Ivl| p.all(|h, w| (Ivl::from(s) * h - by * w).lo > 0.0);
    let is_clear = |p: &Piece| over(p, clear);
    let is_near = |p: &Piece| p.all(|h, w| (near * w - Ivl::from(h.mag())).lo >= 0.0);
    // the sides' other ends
    let far = Point2::new(
        if c.x > d.x_min() {
            d.x_min()
        } else {
            d.x_max()
        },
        if c.y > d.y_min() {
            d.y_min()
        } else {
            d.y_max()
        },
    );
    let [at_u, at_v] = [
        |p: &Piece, q: Point2| holds(p.over()[0], q.x),
        |p: &Piece, q: Point2| holds(p.over()[1], q.y),
    ];
    let home = pieces.iter().position(|p| at_u(p, c) && at_v(p, c));
    let mut open: Vec<Piece> = pieces.iter().filter(|p| !is_clear(p)).cloned().collect();
    let mut beside: Vec<Piece> = Vec::new();
    let mut read = 0;
    while let Some(p) = open.pop() {
        read += 1;
        if read > PIECES {
            return Ok(None);
        }
        pay(1)?;
        if is_near(&p) {
            let held = over(&p, apart) || (p.leaves && Some(p.patch) == home);
            if !held || at_u(&p, far) || at_v(&p, far) {
                return Ok(None);
            }
            beside.push(p);
            continue;
        }
        let Some(halves) = p.halved() else {
            return Ok(None);
        };
        open.extend(halves.into_iter().filter(|p| !is_clear(p)));
    }
    // one contact, in the corner's patch
    let Some(of) = home.and_then(|k| pieces.get(k)) else {
        return Ok(None);
    };
    pay(1)?;
    let [u, v] = of.over();
    if !one_contact(of, s, apart, rounding, [c.x <= u.lo, c.y <= v.lo]) {
        return Ok(None);
    }
    let place = beside.iter().filter(|p| !over(p, apart)).cloned().collect();
    // from the corner, over near pieces that share a point
    let (mut reached, mut rest): (Vec<Piece>, Vec<Piece>) =
        beside.into_iter().partition(|p| at_u(p, c) && at_v(p, c));
    while let Some(p) = reached.pop() {
        // a box test for each: far less than a piece's coefficients
        pay((rest.len() as u64).div_ceil(16))?;
        let (more, left) = rest.into_iter().partition(|q| q.meets(&p));
        rest = left;
        reached.extend::<Vec<Piece>>(more);
    }
    Ok(rest.is_empty().then_some(place))
}

/// Whether no rim enters `place`, the pieces of the net where it is at the plane, but within `reach` of
/// the corner, at `at` in the plane's axes (module docs, "The trims"). `d` is the net's domain, `rims` the
/// rims of the net's face and of the plane's, and `by` how far a common point may lie from the net's own. A unit
/// for 16 tests of a box.
fn uncut(
    place: &[Piece],
    (d, [on_net, on_plane]): (&Extent2d, [&[Rim<'_>]; 2]),
    at: [f64; 2],
    (by, reach): (f64, f64),
    pay: &mut impl FnMut(u64) -> Result<(), Halted>,
) -> Result<bool, Halted> {
    let each = (place.len() as u64).div_ceil(16).max(1);
    // the net's: off the pieces, or on a side of the domain or past it. No allowance: what is a rounding of the
    // domain's ends can be much of a short span, and of the place. A rim along a side is enclosed at it exactly
    let boxes: Vec<[Ivl; 2]> = place.iter().map(Piece::over).collect();
    let past = |x: Ivl, lo: f64, hi: f64| x.hi <= lo || x.lo >= hi;
    let free = |b: [Ivl; 2]| {
        let [u, v] = b;
        past(u, d.x_min(), d.x_max())
            || past(v, d.y_min(), d.y_max())
            || !boxes.iter().any(|p| share_a_point(*p, b))
    };
    if !all_free(on_net, free, each, pay)? {
        return Ok(false);
    }
    // the plane's: a box is off a piece where it is so in one of these axes: the plane's own, and those from
    // the corner to the other ends of the piece there, as the place lies along one of its sides
    pay(each.saturating_mul(3))?;
    let from = |[x, y]: [Ivl; 2]| {
        let [cx, cy] = at;
        [x - Ivl::from(cx), y - Ivl::from(cy)]
    };
    let size = |[x, y]: [f64; 2]| (x * x + y * y).sqrt();
    let mid = |p: [Ivl; 2]| from(p).map(Ivl::mid);
    // the ends of each piece's sides, with the one nearest the corner the corner itself
    let first = (place.iter().filter_map(Piece::corners))
        .map(|ends| ends.map(mid))
        .min_by(|a, b| {
            let least =
                |e: &[[f64; 2]; 4]| e.iter().map(|p| size(*p)).fold(f64::INFINITY, f64::min);
            least(a).total_cmp(&least(b))
        });
    let mut ways = vec![[1.0, 0.0]];
    for [x, y] in first.into_iter().flatten() {
        let long = size([x, y]);
        if long > reach {
            ways.push([x / long, y / long]);
        }
    }
    let turned = |p: [Ivl; 2], way: [f64; 2]| {
        let ([x, y], [c, s]) = (from(p), way.map(Ivl::from));
        [x * c + y * s, y * c - x * s]
    };
    let wide = Ivl::new(-by, by);
    let mut boxes: Vec<Vec<[Ivl; 2]>> = Vec::new();
    for p in place {
        let hull = |way: &[f64; 2]| {
            let all = p.points().map(|q| turned(q, *way));
            let hull = all.reduce(|[a, b], [c, d]| [a.hull(c), b.hull(d)])?;
            Some(hull.map(|x| x + wide))
        };
        let Some(of) = ways.iter().map(hull).collect() else {
            return Ok(false);
        };
        boxes.push(of);
    }
    let free = |b: [Ivl; 2]| {
        let [x, y] = from(b);
        let seen: Vec<[Ivl; 2]> = ways.iter().map(|w| turned(b, *w)).collect();
        (x.square() + y.square()).sqrt().hi <= reach
            || (boxes.iter()).all(|p| p.iter().zip(&seen).any(|(p, b)| !share_a_point(*p, *b)))
    };
    all_free(on_plane, free, each, pay)
}

/// Whether every rim comes apart, halved, into pieces whose boxes are all `free`. `each` is the work of one.
fn all_free(
    rims: &[Rim<'_>],
    free: impl Fn([Ivl; 2]) -> bool,
    each: u64,
    pay: &mut impl FnMut(u64) -> Result<(), Halted>,
) -> Result<bool, Halted> {
    let mut read = 0;
    for (c, over) in rims {
        let mut open = vec![(over.min(), over.max())];
        while let Some((a, b)) = open.pop() {
            read += 1;
            if read > PIECES {
                return Ok(false);
            }
            pay(each)?;
            let on = c.enclose_held_over(a, b);
            if free([on.x, on.y]) {
                continue;
            }
            let mid = f64::midpoint(a, b);
            if !(a < mid && mid < b) {
                return Ok(false);
            }
            open.extend([(mid, b), (a, mid)]);
        }
    }
    Ok(true)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_num::frame::Frame;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    const REACH: f64 = 1e-5;

    /// A net 10 by 10 over z = 0, cubic along u with these heights on its side v = 0, and 5 further to
    /// `side` (up 1, down -1) on the side v = 1.
    fn sheet(heights: [f64; 4], side: f64) -> NurbsSurface<3> {
        let along = KnotVector::new(3, [vec![0.0; 4], vec![1.0; 4]].concat()).unwrap();
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 1.0, 2.0, 3.0]
            .iter()
            .zip(heights)
            .flat_map(|(i, h)| [0.0, 1.0].map(|v| [i * 10.0 / 3.0, 10.0 * v, h + 5.0 * side * v]))
            .collect();
        NurbsSurface::new(along, across, Net::new(4, 2, points).unwrap(), None).unwrap()
    }

    /// The corner [`touches_at`] finds for the face of `net` over `uv`, its points within `gap` of it,
    /// on the plane z = 0. Neither has a rim near the corner but the net's own sides.
    fn corner(net: &NurbsSurface<3>, uv: [f64; 4], gap: f64) -> Option<Point3> {
        corner_cut(net, uv, gap, [&[], &[]])
    }

    /// The same with these rims, each from a point to another.
    fn corner_cut(
        net: &NurbsSurface<3>,
        uv: [f64; 4],
        gap: f64,
        rims: [&[[[f64; 2]; 2]]; 2],
    ) -> Option<Point3> {
        let lines = rims.map(|all| {
            let line = |[[a, b], [c, d]]: &[[f64; 2]; 2]| {
                let way = scx_num::vector2d::Vec2::new(c - a, d - b);
                Curve2::Line(scx_curve::Line2::new(Point2::new(*a, *b), way).unwrap())
            };
            all.iter().map(line).collect::<Vec<_>>()
        });
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let rims = lines.each_ref().map(|all| {
            let used = all.iter().map(|c| (c, over));
            used.collect::<Vec<Rim<'_>>>()
        });
        let [own, flat] = &rims;
        let plane = Plane::new(Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap());
        let of = |[a, b, c, d]: [f64; 4]| Extent2d::from_bounds(a, b, c, d).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        touches_at(
            (net, &of(uv), gap),
            (&plane, &of([-50.0, -50.0, 50.0, 50.0])),
            [own, flat],
            REACH,
            &mut budget,
            &stop,
        )
        .unwrap()
    }

    /// The patches and the pieces are charged; one unit short, or stopped, no corner is found.
    #[test]
    fn the_work_is_charged_and_stops() {
        let net = sheet([0.0, 1e-4, 1e-4, -5.0], -1.0);
        let plane = Plane::new(Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap());
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let wide = Extent2d::from_bounds(-50.0, -50.0, 50.0, 50.0).unwrap();
        let line = |u: f64, v: f64| {
            Curve2::Line(
                scx_curve::Line2::new(Point2::new(0.0, 0.0), scx_num::vector2d::Vec2::new(u, v))
                    .unwrap(),
            )
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let (side, out) = (line(1.0, 0.0), line(-40.0, -3.0));
        let (rim, flat) = ([(&side, over)], [(&out, over)]);
        let ask = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let at = touches_at(
                (&net, &uv, 0.0),
                (&plane, &wide),
                [&rim, &flat],
                REACH,
                &mut budget,
                stop,
            );
            (at, budget.used())
        };
        let (at, used) = ask(u64::MAX, &Stop::new());
        assert_eq!(at, Ok(Some(Point3::ORIGIN)));
        assert!((3..200).contains(&used), "{used}");
        assert_eq!(ask(used, &Stop::new()), (at, used));
        for short in 0..used {
            let got = ask(short, &Stop::new()).0;
            assert!(matches!(got, Err(Halted::Exhausted(_))), "{short}: {got:?}");
        }
        let stopped = Stop::new();
        stopped.set();
        assert_eq!(ask(u64::MAX, &stopped).0, Err(Halted::Stopped));
    }

    const WHOLE: [f64; 4] = [0.0, 0.0, 1.0, 1.0];

    #[test]
    fn a_net_that_falls_away_from_its_corner() {
        for s in [1.0, -1.0] {
            let net = sheet([0.0, 0.0, 0.0, 5.0 * s], s);
            assert_eq!(corner(&net, WHOLE, 0.0), Some(Point3::ORIGIN), "{s}");
            assert_eq!(corner(&net, WHOLE, 1e-7), Some(Point3::ORIGIN), "{s}");
        }
    }

    /// `h = 3e u (1 - u) - 5 u^3`: up to 9e-7 over the plane for e = 1e-4, and 4.6e-3 for e = 0.03.
    #[test]
    fn a_net_over_the_plane_by_a_rounding_and_by_more() {
        let over = |e: f64| corner(&sheet([0.0, e, e, -5.0], -1.0), WHOLE, 0.0);
        assert_eq!(over(1e-4), Some(Point3::ORIGIN));
        // 2.60e-6, a quarter of the coincidence being 2.5e-6
        assert_eq!(over(2.05e-4), None);
        assert_eq!(over(0.03), None);
    }

    /// `h = -10 u (u - 0.6)^2`: on the plane at the corner and again at u = 0.6; the second time by
    /// 6e-7 over it, then by 6e-7 short of it, both within the coincidence.
    #[test]
    fn a_net_that_comes_back_to_the_plane() {
        for lift in [0.0, 1e-6, -1e-6] {
            let net = sheet([0.0, -1.2 + lift, 1.6 + lift, -1.6], -1.0);
            assert_eq!(corner(&net, WHOLE, 0.0), None, "{lift}");
        }
    }

    /// Flat and on the plane over its first `flat` of 10 both ways, then falling away by the square: the
    /// two share that square of it, though it is reached from the corner and ends short of the sides' ends.
    #[test]
    fn a_net_that_lies_on_the_plane_for_a_stretch_is_not_a_corner() {
        for flat in [0.4, 0.1, 0.01] {
            // the last two: 8e-6 off the plane at the end of the flat, within the coincidence
            for lift in [0.0, 1e-7, -1e-7, 8e-6 / flat, -8e-6 / flat] {
                let kv = || {
                    let k = vec![0.0, 0.0, 0.0, flat, 1.0, 1.0, 1.0];
                    KnotVector::new(2, k).unwrap()
                };
                // the points of a quadratic over those knots: at 0, flat / 2, (flat + 1) / 2 and 1
                let at = [0.0, flat / 2.0, f64::midpoint(flat, 1.0), 1.0];
                let fall = [0.0, 0.0, 0.0, 2.0];
                let points = (0..4)
                    .flat_map(|i| (0..4).map(move |j| (i, j)))
                    .map(|(i, j)| {
                        let h = lift * at[i] - fall[i] - fall[j];
                        [10.0 * at[i], 10.0 * at[j], h]
                    })
                    .collect();
                let net = Net::new(4, 4, points).unwrap();
                let net = NurbsSurface::new(kv(), kv(), net, None).unwrap();
                assert_eq!(corner(&net, WHOLE, 0.0), None, "{flat} {lift}");
            }
        }
    }

    /// `h = -1e-4 v^2` across and the third power along: within a quarter of the coincidence over a sixth of
    /// the way across, and ten times the coincidence off at its end.
    #[test]
    fn a_net_that_falls_away_slowly_across() {
        let along = KnotVector::new(3, [vec![0.0; 4], vec![1.0; 4]].concat()).unwrap();
        let across = KnotVector::new(2, [vec![0.0; 3], vec![1.0; 3]].concat()).unwrap();
        let points = [0.0, 0.0, 0.0, -5.0]
            .iter()
            .enumerate()
            .flat_map(|(i, h)| {
                [0.0, 0.0, -1e-4]
                    .iter()
                    .enumerate()
                    .map(move |(j, fall)| [i as f64 * 10.0 / 3.0, j as f64 * 5.0, h + fall])
            })
            .collect();
        let net = Net::new(4, 3, points).unwrap();
        let net = NurbsSurface::new(along, across, net, None).unwrap();
        assert_eq!(corner(&net, WHOLE, 0.0), Some(Point3::ORIGIN));
    }

    /// Two spans along, the heights `h` of the side v = 0, and `across` more at v = 1, by the square. With `swapped` the
    /// two directions change places. The middle row has the weight `middle`, as a round's section has.
    fn leaf(h: [f64; 5], across: f64, middle: f64, swapped: bool) -> NurbsSurface<3> {
        let long = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let short = KnotVector::new(2, [vec![0.0; 3], vec![1.0; 3]].concat()).unwrap();
        let at = |i: usize, j: usize| {
            let z = h[i] + if j == 2 { across } else { 0.0 };
            [2.5 * i as f64, 5.0 * j as f64, z]
        };
        let weight = |j: usize| if j == 1 { middle } else { 1.0 };
        if swapped {
            let points = (0..3).flat_map(|j| (0..5).map(move |i| (i, j)));
            let points = points.map(|(i, j)| at(i, j)).collect();
            let weights = (0..3).flat_map(|j| [weight(j); 5]).collect();
            let weights = Net::new(3, 5, weights).unwrap();
            NurbsSurface::new(short, long, Net::new(3, 5, points).unwrap(), Some(weights)).unwrap()
        } else {
            let points = (0..5).flat_map(|i| (0..3).map(move |j| (i, j)));
            let points = points.map(|(i, j)| at(i, j)).collect();
            let weights = (0..5).flat_map(|_| [0, 1, 2].map(weight)).collect();
            let weights = Net::new(5, 3, weights).unwrap();
            NurbsSurface::new(long, short, Net::new(5, 3, points).unwrap(), Some(weights)).unwrap()
        }
    }

    /// Never farther from the plane than a quarter of the coincidence between the corner and the place where
    /// it crosses the plane again, at x = 5 and y = 0.84, and clear of it up to x = 4.3; and a side that
    /// lies on the plane for its first 5.
    #[test]
    fn a_second_contact_near_the_plane_and_a_part_of_a_side_are_not_a_corner() {
        let ways = [1.0, std::f64::consts::FRAC_1_SQRT_2];
        for (swapped, middle) in [false, true].into_iter().flat_map(|k| ways.map(|m| (k, m))) {
            for s in [1.0, -1.0] {
                let of = |h: [f64; 5], across: f64| {
                    let net = leaf(h.map(|h| s * h), s * across, middle, swapped);
                    corner(&net, WHOLE, 0.0)
                };
                let again = [0.0, 1.1e-6, -3.5e-7, -1.8e-6, 5.0];
                assert_eq!(of(again, 5e-5), None, "{swapped} {middle} {s}");
                assert_eq!(
                    of([0.0, 0.0, 0.0, 0.0, 5.0], 5.0),
                    None,
                    "{swapped} {middle} {s}"
                );
                // past the plane beside the corner, then off it for good, as a fitted round is
                let once = [0.0, -2.8e-6, 7.9e-6, 1.86e-5, 5.0];
                assert_eq!(
                    of(once, 2.0),
                    Some(Point3::ORIGIN),
                    "{swapped} {middle} {s}"
                );
            }
        }
    }

    /// The net is at the plane beside its side v = 0 up to about x = 0.8. Rims on the net's sides, off the place or
    /// away from the corner leave the corner; one that runs into the place, through it, or around a part of
    /// it does not, on the net or on the plane.
    #[test]
    fn a_rim_through_the_contact_is_not_a_corner() {
        let net = sheet([0.0, 0.0, 0.0, -5.0], -1.0);
        let sides = [
            [[0.0, 0.0], [1.0, 0.0]],
            [[1.0, 0.0], [1.0, 1.0]],
            [[1.0, 1.0], [0.0, 1.0]],
            [[0.0, 1.0], [0.0, 0.0]],
        ];
        let at = Some(Point3::ORIGIN);
        assert_eq!(corner_cut(&net, WHOLE, 0.0, [&sides, &[]]), at);
        for off in [
            [[0.0, 0.0], [-30.0, 1.0]],
            [[0.0, 0.0], [20.0, -20.0]],
            [[0.0, 0.0], [0.0, 30.0]],
            [[-5.0, 1.0], [30.0, 1.0]],
        ] {
            assert_eq!(
                corner_cut(&net, WHOLE, 0.0, [&sides, &[off]]),
                at,
                "{off:?}"
            );
        }
        for through in [
            [[0.0, 0.0], [30.0, 0.0]],
            [[0.0, 0.0], [30.0, 1e-7]],
            [[0.01, -1.0], [0.01, 1.0]],
            [[0.01, 0.0], [0.02, 0.0]],
        ] {
            let flat = corner_cut(&net, WHOLE, 0.0, [&sides, &[through]]);
            assert_eq!(flat, None, "{through:?}");
            let own = through.map(|p| p.map(|x| x / 10.0));
            if own[1][1] != 0.0 {
                let own = corner_cut(&net, WHOLE, 0.0, [&[own], &[]]);
                assert_eq!(own, None, "{through:?}");
            }
        }
    }

    /// A first span `l` across that is a small part of the domain, [0, 2]. The net is over the plane beside its
    /// side v = 0 where `v / l < (42 u^2 - 72 u^3) / 5000`, and they meet on that line: one place from the corner to
    /// u = 7 / 12. A rim a thousandth of the span inside the side leaves the corner alone and the line from
    /// u = 1 / 6 to 5 / 12; a hole takes a part of the line out of its middle.
    #[test]
    fn a_rim_inside_a_short_first_span_is_not_on_the_side() {
        for l in [1.0, 1e-8, 1e-12, 1e-13] {
            let along = KnotVector::new(3, [vec![0.0; 4], vec![1.0; 4]].concat()).unwrap();
            let across = KnotVector::new(1, vec![0.0, 0.0, l, 2.0, 2.0]).unwrap();
            let points = [0.0, 0.0, 1.4e-5, -3e-5]
                .iter()
                .enumerate()
                .flat_map(|(i, h)| {
                    [0.0, 1.0, 2.0].map(|j| [10.0 * i as f64 / 3.0, 10.0 * j, h - 0.005 * j])
                })
                .collect();
            let net = Net::new(4, 3, points).unwrap();
            let net = NurbsSurface::new(along, across, net, None).unwrap();
            let round = |p: [[f64; 2]; 4]| {
                let [a, b, c, d] = p;
                [[a, b], [b, c], [c, d], [d, a]]
            };
            let flat = [
                [0.0, 0.0],
                [-30.0, -10.0],
                [30.0, -10.0],
                [30.0, 20.0],
                [-30.0, 10.0],
            ];
            let flat: Vec<_> = (0..5).map(|i| [flat[i], flat[(i + 1) % 5]]).collect();
            let ask =
                |own: &[[[f64; 2]; 2]]| corner_cut(&net, [0.0, 0.0, 1.0, 2.0], 0.0, [own, &flat]);
            let sides = round([[0.0, 0.0], [1.0, 0.0], [1.0, 2.0], [0.0, 2.0]]);
            assert_eq!(ask(&sides), Some(Point3::ORIGIN), "{l}");
            let inside = round([[0.0, 0.0], [1.0, 0.001 * l], [1.0, 2.0], [0.0, 2.0]]);
            assert_eq!(ask(&inside), None, "a rim, {l}");
            let hole = round([
                [0.18, 0.00004 * l],
                [0.20, 0.0008 * l],
                [0.39, 0.0008 * l],
                [0.37, 0.00004 * l],
            ]);
            assert_eq!(ask(&[sides, hole].concat()), None, "a hole, {l}");
        }
    }

    /// The middle of 1 and 1 + 41 ulps is no double: both halves' boxes hold it.
    #[test]
    fn the_boxes_of_two_halves_hold_their_middle() {
        let at = |ulps: u32| 1.0 + f64::from(ulps) * f64::EPSILON;
        for across_u in [false, true] {
            let plane = Plane::new(Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap());
            // the side along u or the one along v changes the most
            let net = if across_u {
                sheet([0.0, 0.0, 0.0, 50.0], 1.0)
            } else {
                sheet([0.0; 4], 1.0)
            };
            let (_, _, all) = patches_over(&net, &net.domain()).unwrap();
            let len = length(*plane.frame().z());
            let mut piece = Piece::of(&all[0], (&plane, len), REACH).unwrap();
            piece.ends = [[Ivl::from(1.0), Ivl::from(at(41))]; 2];
            let k = usize::from(!across_u);
            let [low, high] = piece.halved().unwrap().map(|p| p.over());
            assert!(low[k].lo == 1.0 && low[k].hi >= at(21), "{low:?}");
            assert!(high[k].lo <= at(20) && high[k].hi == at(41), "{high:?}");
            assert_eq!([low[1 - k], high[1 - k]], [Ivl::new(1.0, at(41)); 2]);
        }
    }

    #[test]
    fn a_contact_along_the_whole_side_is_not_a_corner() {
        assert_eq!(corner(&sheet([0.0; 4], -1.0), WHOLE, 0.0), None);
    }

    #[test]
    fn a_face_that_stops_short_of_the_corner() {
        let net = sheet([0.0, 0.0, 0.0, -5.0], -1.0);
        assert_eq!(corner(&net, [0.1, 0.0, 1.0, 1.0], 0.0), None);
        assert_eq!(corner(&net, [0.0, 0.1, 1.0, 1.0], 0.0), None);
    }

    /// A gap past the bar: nothing is near.
    #[test]
    fn a_net_read_too_roughly() {
        let net = sheet([0.0, 0.0, 0.0, -5.0], -1.0);
        assert_eq!(corner(&net, WHOLE, 3e-6), None);
    }
}
