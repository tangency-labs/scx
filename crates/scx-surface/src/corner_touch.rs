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
//! Every common point is then of a near piece. The near pieces are shown to be the corner's: each is
//! reached from the corner over near pieces that share a point, and stops short of the other ends of the
//! two sides that end there; and each where `h > g` is not proved lies along one of those sides. So
//! wherever the two faces meet, they are one place, up to the coincidence, all the way from the corner.
//! The caller asks that the corner is a point both faces have.
//!
//! No answer is given, and the pair is left to the search, for: a net that rises over the plane by more
//! than that quarter beside the corner (a piece neither clear nor near is halved until one is near off
//! the sides, or the pieces run out), or by a good part of it, for then a piece where the two may meet
//! can lie off the sides; one that comes back to the plane further on (its near pieces
//! are not reached from the corner); a contact along a whole side, which has its own proofs; and
//! one along a line inside the net.
//!
//! The patches and the pieces are charged to the caller's budget, [`units`] each. Where that runs out,
//! or the caller stops, no answer is given either, and the search that comes next says which it was.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::bezier::{Patch, patches_over};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::Plane;

/// The most pieces read before the proof is given up.
const PIECES: usize = 1024;

/// A piece of a patch: its box, and the coefficients of `w h` and `w` over it, `u` outer.
#[derive(Clone)]
struct Piece {
    lo: Point2,
    hi: Point2,
    h: Vec<Vec<Ivl>>,
    w: Vec<Vec<Ivl>>,
}

impl Piece {
    /// `patch` over the plane through `o` with normal `z`, of length `len`. `None` where a weight is not
    /// proved positive.
    fn of(patch: &Patch, (o, z, len): (Point3, Vec3, Ivl)) -> Option<Self> {
        let q = patch.degrees.1;
        let (mut h, mut w) = (Vec::new(), Vec::new());
        for row in patch.net.chunks(q + 1) {
            let (mut hs, mut ws) = (Vec::new(), Vec::new());
            for (c, e) in row {
                let [c0, c1, c2, c3] = *c;
                let [e0, e1, e2, e3] = *e;
                let [x, y, zz, weight] = [(c0, e0), (c1, e1), (c2, e2), (c3, e3)]
                    .map(|(c, e)| Ivl::from(c) + Ivl::new(-e, e));
                if !weight.is_positive() {
                    return None;
                }
                let height = (x - weight * Ivl::from(o.x)) * Ivl::from(z.x)
                    + (y - weight * Ivl::from(o.y)) * Ivl::from(z.y)
                    + (zz - weight * Ivl::from(o.z)) * Ivl::from(z.z);
                hs.push(height / len);
                ws.push(weight);
            }
            h.push(hs);
            w.push(ws);
        }
        Some(Self {
            lo: patch.lo,
            hi: patch.hi,
            h,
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
        let (a, b) = if across_u {
            (self.lo.x, self.hi.x)
        } else {
            (self.lo.y, self.hi.y)
        };
        let mid = 0.5 * (a + b);
        if !(a < mid && mid < b) {
            return None;
        }
        let ([hl, hh], [wl, wh]) = if across_u {
            (halved_rows(&self.h), halved_rows(&self.w))
        } else {
            (halved_columns(&self.h), halved_columns(&self.w))
        };
        let (mut low_end, mut high_start) = (self.hi, self.lo);
        if across_u {
            (low_end.x, high_start.x) = (mid, mid);
        } else {
            (low_end.y, high_start.y) = (mid, mid);
        }
        Some([
            Self {
                lo: self.lo,
                hi: low_end,
                h: hl,
                w: wl,
            },
            Self {
                lo: high_start,
                hi: self.hi,
                h: hh,
                w: wh,
            },
        ])
    }

    /// Whether the two boxes, ends included, share a point.
    fn meets(&self, o: &Self) -> bool {
        self.lo.x <= o.hi.x && o.lo.x <= self.hi.x && self.lo.y <= o.hi.y && o.lo.y <= self.hi.y
    }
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
/// and `plane_uv` the plane face's box. `None` too where `budget` ran out or `stop` is set.
#[must_use]
pub fn touches_at(
    (net, uv, gap): (&NurbsSurface<3>, &Extent2d, f64),
    (plane, plane_uv): (&Plane, &Extent2d),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Point3> {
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
    let mut patches = None;
    corners
        .filter_map(|c| {
            // each from inside the domain
            let from = |low: bool| {
                if low {
                    Approach::Above
                } else {
                    Approach::Below
                }
            };
            let sides = [from(c.x <= d.x_min()), from(c.y <= d.y_min())];
            net.point([c.x, c.y], sides)
                .ok()
                .map(|p| (c, Point3::from_array(p)))
        })
        .filter(|(_, p)| (*p - o).dot(z).abs() <= bar)
        .find(|(c, _)| {
            let made = patches.get_or_insert_with(|| {
                let spans = |axis| {
                    net.knots(axis)
                        .windows(2)
                        .filter(|w| w.first() < w.last())
                        .count() as u64
                };
                let count = spans(ParamAxis::U).saturating_mul(spans(ParamAxis::V));
                budget.charge(count.saturating_mul(each)).ok()?;
                stop.check().ok()?;
                let len = length(z);
                let (_, _, all) = patches_over(net, &d)?;
                all.iter()
                    .map(|p| Piece::of(p, (o, z, len)))
                    .collect::<Option<Vec<_>>>()
            });
            made.as_ref().is_some_and(|pieces| {
                let leaning = (gap, lean(plane, plane_uv));
                leaves_from(pieces, (*c, &d), leaning, bar, |n| {
                    budget.charge(each.saturating_mul(n)).is_ok() && !stop.is_set()
                })
            })
        })
        .map(|(_, p)| p)
}

/// The proof for the corner at `c` of the net's domain `d`. `may` charges that many pieces, and says
/// whether to go on.
fn leaves_from(
    pieces: &[Piece],
    (c, d): (Point2, &Extent2d),
    (gap, lean): (f64, Ivl),
    bar: f64,
    mut may: impl FnMut(u64) -> bool,
) -> bool {
    if !may(pieces.len() as u64) {
        return false;
    }
    // the side the net leaves the plane to, read where it is farthest from it
    let far = pieces
        .iter()
        .flat_map(|p| p.h.iter().flatten())
        .max_by(|a, b| a.mag().total_cmp(&b.mag()));
    let s = match far {
        Some(h) if h.lo > 0.0 => 1.0,
        Some(h) if h.hi < 0.0 => -1.0,
        _ => return false,
    };
    // the most of `s h` over the plane face, at least zero, and the most of `|h|`
    let past = (Ivl::from(s) * lean).hi.max(0.0);
    let apart = Ivl::from(past) + Ivl::from(gap);
    let clear = Ivl::from(apart.hi.max(0.5 * bar));
    let near = Ivl::from(bar) - Ivl::from(gap) - Ivl::from(lean.mag());
    if !(gap >= 0.0 && near.lo > 0.0 && clear.hi.is_finite()) {
        return false;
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
        |p: &Piece, q: Point2| p.lo.x <= q.x && q.x <= p.hi.x,
        |p: &Piece, q: Point2| p.lo.y <= q.y && q.y <= p.hi.y,
    ];
    let mut open: Vec<Piece> = pieces.iter().filter(|p| !is_clear(p)).cloned().collect();
    let mut beside: Vec<Piece> = Vec::new();
    let mut read = 0;
    while let Some(p) = open.pop() {
        read += 1;
        if read > PIECES || !may(1) {
            return false;
        }
        if is_near(&p) {
            let beside_c = at_u(&p, c) || at_v(&p, c) || over(&p, apart);
            if !beside_c || at_u(&p, far) || at_v(&p, far) {
                return false;
            }
            beside.push(p);
            continue;
        }
        let Some(halves) = p.halved() else {
            return false;
        };
        open.extend(halves.into_iter().filter(|p| !is_clear(p)));
    }
    // from the corner, over near pieces that share a point
    let (mut reached, mut rest): (Vec<Piece>, Vec<Piece>) =
        beside.into_iter().partition(|p| at_u(p, c) && at_v(p, c));
    while let Some(p) = reached.pop() {
        let (more, left) = rest.into_iter().partition(|q| q.meets(&p));
        rest = left;
        reached.extend::<Vec<Piece>>(more);
    }
    rest.is_empty()
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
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
    /// on the plane z = 0.
    fn corner(net: &NurbsSurface<3>, uv: [f64; 4], gap: f64) -> Option<Point3> {
        let plane = Plane::new(Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap());
        let of = |[a, b, c, d]: [f64; 4]| Extent2d::from_bounds(a, b, c, d).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        touches_at(
            (net, &of(uv), gap),
            (&plane, &of([-50.0, -50.0, 50.0, 50.0])),
            REACH,
            &mut budget,
            &stop,
        )
    }

    /// The patches and the pieces are charged; one unit short, or stopped, no corner is found.
    #[test]
    fn the_work_is_charged_and_stops() {
        let net = sheet([0.0, 1e-4, 1e-4, -5.0], -1.0);
        let plane = Plane::new(Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap());
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let wide = Extent2d::from_bounds(-50.0, -50.0, 50.0, 50.0).unwrap();
        let ask = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let at = touches_at((&net, &uv, 0.0), (&plane, &wide), REACH, &mut budget, stop);
            (at, budget.used())
        };
        let (at, used) = ask(u64::MAX, &Stop::new());
        assert_eq!(at, Some(Point3::ORIGIN));
        assert!((3..200).contains(&used), "{used}");
        assert_eq!(ask(used, &Stop::new()), (at, used));
        assert_eq!(ask(used - 1, &Stop::new()).0, None);
        assert_eq!(ask(0, &Stop::new()).0, None);
        let stopped = Stop::new();
        stopped.set();
        assert_eq!(ask(u64::MAX, &stopped).0, None);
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
