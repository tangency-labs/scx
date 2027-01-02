// Written for solidcorex. Apache-2.0.
//! A strip that goes on to the side of the plane's face (PF13385).
//!
//! A strip is whole spans ([`super::lying`]). Past its last knot the generator may stay within the
//! tolerance of the plane for a part of the next span, and where the plane's face ends in that part, the
//! two faces are within the tolerance of each other all the way there. A strip that ends at the knot
//! leaves a gap between them from the knot to the face's side, nowhere as wide as the
//! tolerance. So the strip goes on to that side, and only to it: a wall that is not proved within the
//! tolerance over the whole of the way leaves the strip at its knot.
//!
//! **Proof.** The span is cut where the generator passes the side, and the part's own Bézier points are
//! all within the tolerance less their rounding: the part lies in their hull. A height of exactly the
//! tolerance is not. The place it is cut is past the side, by the last bit of its parameter.
//! A knot nearer the side than the tolerance is at it: the strip ends there.

use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier_net::split_at;
use scx_nurbs_surface::bezier::{Hb, spans};
use scx_surface::Plane;

use super::{REL_SLACK, Sweep};

/// Halvings to the side: past the 52 bits of a parameter.
const HALVINGS: usize = 64;

/// The generator's spans and the reach of the plane's face across the rulings.
pub(super) struct Onward {
    degree: usize,
    /// Each span over the generator's range, cut at the range's ends.
    parts: Vec<([f64; 2], Vec<Hb>)>,
    closed: bool,
    across: Vec3,
    reach: [f64; 2],
    n: Vec3,
    p0: Point3,
    room: f64,
}

impl Onward {
    /// For the wall `sweep`, `closed` where its two ends are one ruling, and the face over `pe` of
    /// `plane`. `None` where the spans or the reach cannot be read.
    pub(super) fn new(
        sweep: &Sweep<'_>,
        closed: bool,
        (plane, pe): (&Plane, &Extent2d),
        room: f64,
    ) -> Option<Self> {
        let c = sweep.generator;
        let f = plane.frame();
        let (n, p0) = (f.z().as_vec(), f.origin());
        let across = n.cross(sweep.along).normalized()?;
        let (x, y) = (f.x().dot(*across), f.y().dot(*across));
        let corners = [
            Point2::new(pe.x_min(), pe.y_min()),
            Point2::new(pe.x_min(), pe.y_max()),
            Point2::new(pe.x_max(), pe.y_min()),
            Point2::new(pe.x_max(), pe.y_max()),
        ];
        let reach = (corners.iter().map(|q| q.x * x + q.y * y))
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], s| {
                [a.min(s), b.max(s)]
            });
        if !(reach[0].is_finite() && reach[1].is_finite()) {
            return None;
        }
        let stored = c.weighted_points().unwrap_or_else(|| c.points());
        let net: Vec<Hb> = (stored.iter().enumerate())
            .map(|(i, &[x, y, z])| {
                let w = c.weights().map_or(Some(1.0), |w| w.get(i).copied())?;
                Some(([x, y, z, w], [0.0; 4]))
            })
            .collect::<Option<_>>()?;
        let (degree, [u0, u1]) = (c.degree(), sweep.u);
        let parts = (spans(c.knots(), degree, &net).into_iter())
            .filter(|&(a, b, _)| a < u1 && u0 < b)
            .map(|(a, b, net)| {
                let net = if a < u0 {
                    split_at(&net, (degree, 0), true, u0, (a, b)).1
                } else {
                    net
                };
                let a = a.max(u0);
                let net = if b > u1 {
                    split_at(&net, (degree, 0), true, u1, (a, b)).0
                } else {
                    net
                };
                ([a, b.min(u1)], net)
            })
            .collect();
        Some(Self {
            degree,
            parts,
            closed,
            across: *across,
            reach,
            n,
            p0,
            room,
        })
    }

    /// `runs` ([`super::lying`]'s, in order), each carried on past either end to the side of the plane's
    /// face where the generator is proved within the tolerance all the way there. Past a closed
    /// wall's cut the rest is a run from the cut on. Runs that meet are one. `None` where none goes on.
    pub(super) fn carried(&self, runs: &[[f64; 2]]) -> Option<Vec<[f64; 2]>> {
        let mut more: Vec<[f64; 2]> = Vec::new();
        for &[a, b] in runs {
            more.extend(self.past(b, true).into_iter().flatten());
            more.extend(self.past(a, false).into_iter().flatten());
        }
        if more.is_empty() {
            return None;
        }
        more.extend_from_slice(runs);
        more.sort_by(|x, y| x[0].total_cmp(&y[0]));
        let mut out: Vec<[f64; 2]> = Vec::new();
        for [a, b] in more {
            match out.last_mut() {
                Some(last) if a <= last[1] => last[1] = last[1].max(b),
                _ => out.push([a, b]),
            }
        }
        Some(out)
    }

    /// The parts of the generator from `end`, upwards or down, to the side of the plane's face, each proved
    /// within the tolerance. `None` where one is not, or the face ends before `end` already.
    fn past(&self, end: f64, up: bool) -> Option<Vec<[f64; 2]>> {
        let count = self.parts.len();
        let mut k = if up {
            let k = self.parts.partition_point(|([a, _], _)| *a < end);
            if k == count && self.closed { 0 } else { k }
        } else {
            let k = self.parts.partition_point(|([_, b], _)| *b <= end);
            match k.checked_sub(1) {
                Some(k) => k,
                None if self.closed => count.checked_sub(1)?,
                None => return None,
            }
        };
        let mut out = Vec::new();
        for _ in 0..count {
            let ([a, b], net) = self.parts.get(k)?;
            let start = self.place(if up { net.first() } else { net.last() }?)?;
            if !self.inside(start) || self.at_side(start) {
                return None;
            }
            let far = self.place(if up { net.last() } else { net.first() }?)?;
            if self.at_side(far) {
                if !self.within(net) {
                    return None;
                }
                out.push([*a, *b]);
                return Some(out);
            }
            if !self.inside(far) {
                // the side is in this part: cut there, the piece kept reaching past it
                let (mut near, mut past) = if up { (*a, *b) } else { (*b, *a) };
                let cut = |t: f64| split_at(net, (self.degree, 0), true, t, (*a, *b));
                for _ in 0..HALVINGS {
                    let mid = 0.5 * (near + past);
                    if mid <= near.min(past) || near.max(past) <= mid {
                        break;
                    }
                    let (low, _) = cut(mid);
                    if self.inside(self.place(low.last()?)?) {
                        near = mid;
                    } else {
                        past = mid;
                    }
                }
                let (low, high) = cut(past);
                let kept = if up { low } else { high };
                if !self.within(&kept) {
                    return None;
                }
                out.push(if up { [*a, past] } else { [past, *b] });
                return Some(out);
            }
            if !self.within(net) {
                return None;
            }
            out.push([*a, *b]);
            k = match (up, self.closed) {
                (true, _) if k + 1 < count => k + 1,
                (true, true) => 0,
                (false, _) if k > 0 => k - 1,
                (false, true) => count - 1,
                _ => return None,
            };
        }
        None
    }

    /// Whether a place across the rulings is a side of the face, to the tolerance: no way is left from
    /// there on. A knot at the side is so to the rounding of its place, and one bit of the next span would
    /// go to the strip or not.
    fn at_side(&self, s: f64) -> bool {
        self.reach.iter().any(|side| (s - side).abs() < self.room)
    }

    fn inside(&self, s: f64) -> bool {
        let [low, high] = self.reach;
        low < s && s < high
    }

    /// Where across the rulings a point lies.
    fn place(&self, ([x, y, z, w], _): &Hb) -> Option<f64> {
        let q = Point3::new(x / w, y / w, z / w);
        let s = (q - self.p0).dot(self.across);
        s.is_finite().then_some(s)
    }

    /// Whether every one of the points is within the tolerance of the plane, its rounding and that of its
    /// height added, and has a positive weight.
    fn within(&self, net: &[Hb]) -> bool {
        !net.is_empty()
            && net.iter().all(|([x, y, z, w], [ex, ey, ez, ew])| {
                let least = w - ew;
                if least.is_nan() || least <= 0.0 {
                    return false;
                }
                let (q, n, o) = (Point3::new(x / w, y / w, z / w), self.n, self.p0);
                let slack: f64 = [
                    (n.x, q.x, o.x, ex),
                    (n.y, q.y, o.y, ey),
                    (n.z, q.z, o.z, ez),
                ]
                .iter()
                .map(|(n, q, o, e)| {
                    let stored = REL_SLACK * ((q - o).abs() + q.abs() + o.abs());
                    n.abs() * (stored + (*e + q.abs() * ew) / least)
                })
                .sum();
                n.dot(q - o).abs() + slack <= self.room
            })
    }
}
