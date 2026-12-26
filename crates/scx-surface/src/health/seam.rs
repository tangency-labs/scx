// Written for solidcorex. Apache-2.0.
//! How deep an offset surface runs into itself beside a seam whose two sides it laps
//! (row `PF7493`).
//!
//! A surface that closes with a corner across its seam (a cubic through stations round a rim
//! turns by about 1e-3 there) has an offset, away from the corner's hollow, whose two sides
//! pass each other: the points past the crossing are its flaps, about the distance times the
//! turn long together. A body holds the two sides as one edge with that gap as its accuracy,
//! so whether the crossing is a flaw of the body is whether it lies within what the edge
//! states. This module bounds how far it lies from either side, over every crossing there is.
//!
//! **The proof.** Let the seam's sides be `k = k0` and `k = k1` of the domain in one
//! coordinate `k`, `c` the other. For `p` a depth `w` in from the first side and `q` a depth
//! `t` in from the second, `S(p) = S(q)` reads, by the mean value theorem coordinate by
//! coordinate,
//!
//! `w Sk + t Sk' + D Sc + G(c_q) = 0`,
//!
//! `D = c_p - c_q`, `Sk` and `Sc` in the partials' enclosures over the first block (the side's
//! strip holding `p`), `Sk'` in that over the second, `G(c) = S(k0, c) - S(k1, c)` the gap
//! between the sides. The enclosures are the definition's, not its fitted net's.
//!
//! - Along the surface, by the left inverse of the partials at the blocks' middle, `w + t` is
//!   at most the sides' lap (and no pair crosses where the sides part). The blocks are cut to
//!   that bound and read again.
//! - The three equations then bound `w`, `t` and `D` one by one, preconditioned by the inverse
//!   at the middle, over stretches of the seam short enough to tell the sides' angle: with the
//!   two sides meeting at an angle, the crossing is about half way.
//!
//! The crossing then lies within `w |Sk|` of the first side's image at the same `c`, and within
//! `t |Sk'|` of the second's.

use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;

use crate::procedural::Offset;

/// How often the blocks are cut to the lap found, and the solution's box to itself.
const ROUNDS: usize = 3;

/// How often a stretch of the seam is halved to tell the two sides' angle apart.
const HALVINGS: u32 = 6;

/// The share of the lap a side's depth must come under for its stretch to be read no finer: past
/// the half, where sides that part evenly cross.
const HALVED: f64 = 0.55;

/// The crossings beside one seam of an offset, as pairs of boxes are asked ([`Seam::holds`]).
pub(super) struct Seam<'o> {
    offset: &'o Offset,
    axis: ParamAxis,
    /// The sides, `k0` and `k1`.
    sides: [f64; 2],
    /// The farthest a crossing in any pair held lies from each side's image.
    pub(super) depth: [f64; 2],
}

/// What the lap leaves of a pair: the most `w + t` and `|D|` can be, or no crossing at all.
enum Lap {
    None,
    Within { depth: f64, along: f64 },
}

/// The crossings of a pair of boxes beside the seam.
enum Crossings {
    None,
    /// The farthest one lies from each side's image.
    Within([f64; 2]),
}

impl<'o> Seam<'o> {
    /// The sides of `axis` of the offset's domain; `None` where the offset is not shown smooth
    /// inside the domain ([`Offset::shown_smooth`]), which the gap's enclosure and the mean value
    /// over a box both need.
    pub(super) fn new(offset: &'o Offset, axis: ParamAxis) -> Option<Self> {
        let over = offset.over();
        let sides = match axis {
            ParamAxis::U => [over.x_min(), over.x_max()],
            ParamAxis::V => [over.y_min(), over.y_max()],
        };
        offset.shown_smooth().then_some(Self {
            offset,
            axis,
            sides,
            depth: [0.0; 2],
        })
    }

    /// Whether every crossing of a point of the box `a` with one of `b` (each `[u, v]`) is
    /// bounded beside the seam, the two boxes near its two sides; [`Self::depth`] then holds
    /// the bound.
    pub(super) fn holds(&mut self, a: [Ivl; 2], b: [Ivl; 2]) -> bool {
        let split = |[u, v]: [Ivl; 2]| match self.axis {
            ParamAxis::U => (u, v),
            ParamAxis::V => (v, u),
        };
        let ((ka, ca), (kb, cb)) = (split(a), split(b));
        let ((first, cf), (second, cs)) = if ka.lo <= kb.lo {
            ((ka, ca), (kb, cb))
        } else {
            ((kb, cb), (ka, ca))
        };
        let [k0, k1] = self.sides;
        let (w, t) = (first - Ivl::from(k0), Ivl::from(k1) - second);
        // the short way round
        if w.hi + t.hi >= 0.5 * (k1 - k0) {
            return false;
        }
        match self.bound([w, t], cf.hull(cs)) {
            None => false,
            Some(Crossings::None) => true,
            Some(Crossings::Within(found)) => {
                for (d, x) in self.depth.iter_mut().zip(found) {
                    *d = d.max(x);
                }
                true
            }
        }
    }

    /// The farthest a crossing with depths in `at` over `c` lies from each side's image:
    /// `None` where it is not bounded.
    fn bound(&self, at: [Ivl; 2], c: Ivl) -> Option<Crossings> {
        let gap = self.gap(c)?;
        let least = (Ivl::from(at[0].lo.max(0.0)) + Ivl::from(at[1].lo.max(0.0))).lo;
        let mut most = [at[0].hi, at[1].hi];
        let mut along = f64::INFINITY;
        for _ in 0..ROUNDS {
            match self.lap(most, c, gap)? {
                Lap::None => return Some(Crossings::None),
                Lap::Within { depth, along: d } => {
                    if depth < least {
                        return Some(Crossings::None);
                    }
                    most = most.map(|m| m.min(depth));
                    along = along.min(d);
                }
            }
        }
        Some(
            self.parted(most, along, c, c, 0)
                .map_or(Crossings::None, Crossings::Within),
        )
    }

    /// The farthest a crossing lies from each side's image, for depths up to `most` and `|D|`
    /// up to `along`, `q`'s place `at` along the seam within `whole`: `None` where there is no
    /// crossing. Where the three equations do not halve the lap over `at`, its halves are read,
    /// down to [`HALVINGS`]: the angle between the sides is far smaller than what the partials
    /// turn over a long stretch.
    fn parted(
        &self,
        most: [f64; 2],
        along: f64,
        at: Ivl,
        whole: Ivl,
        level: u32,
    ) -> Option<[f64; 2]> {
        let wide = at + Ivl::new(-along, along);
        let over = Ivl::new(wide.lo.max(whole.lo), wide.hi.min(whole.hi));
        let read = || {
            let (ka, ca) = self.partials(0, most[0], over)?;
            let (kb, _) = self.partials(1, most[1], over)?;
            let z = solve([ka, kb, ca], self.gap(at)?, [most[0], most[1], along]);
            Some(z.map(|z| (z, [ka, kb])))
        };
        // depths only, where this stretch is not enclosed: its halves may be
        let found = match read() {
            Some(None) => return None,
            Some(Some((z, [ka, kb]))) => {
                let halved = z.iter().zip(most).all(|(&z, m)| z <= HALVED * m);
                let [w, t] = z;
                let far = [(ka.norm() * Ivl::from(w)).hi, (kb.norm() * Ivl::from(t)).hi];
                if halved {
                    return Some(far);
                }
                far
            }
            None => [f64::INFINITY; 2],
        };
        let m = at.mid();
        if level >= HALVINGS || !(at.lo < m && m < at.hi) {
            return Some(found);
        }
        let [x, y] = [Ivl::new(at.lo, m), Ivl::new(m, at.hi)]
            .map(|half| self.parted(most, along, half, whole, level + 1));
        match (x, y) {
            (Some([a, b]), Some([c, d])) => Some([a.max(c), b.max(d)]),
            (one, other) => one.or(other),
        }
    }

    /// The box a depth `most` in from side `i`, over `c`.
    fn block(&self, i: usize, most: f64, c: Ivl) -> Option<Extent2d> {
        let [k0, k1] = self.sides;
        let k = if i == 0 {
            Ivl::new(k0, (Ivl::from(k0) + Ivl::from(most)).hi.min(k1))
        } else {
            Ivl::new((Ivl::from(k1) - Ivl::from(most)).lo.max(k0), k1)
        };
        match self.axis {
            ParamAxis::U => Extent2d::from_bounds(k.lo, c.lo, k.hi, c.hi),
            ParamAxis::V => Extent2d::from_bounds(c.lo, k.lo, c.hi, k.hi),
        }
    }

    /// The partials across and along the seam over the block of depth `most` at side `i`.
    fn partials(&self, i: usize, most: f64, c: Ivl) -> Option<(Vec3<Ivl>, Vec3<Ivl>)> {
        let (u, v) = self.offset.slopes_over(self.block(i, most, c)?)?;
        Some(match self.axis {
            ParamAxis::U => (u, v),
            ParamAxis::V => (v, u),
        })
    }

    /// `G` over `c`: its value and slope at the middle and its second derivative over `c`.
    fn gap(&self, c: Ivl) -> Option<Vec3<Ivl>> {
        let m = Ivl::from(c.mid());
        let read = |i| {
            let at = self.offset.defining_jet(self.block(i, 0.0, m)?)?;
            let over = self.offset.defining_jet(self.block(i, 0.0, c)?)?;
            Some(match self.axis {
                ParamAxis::U => [at.p, at.sv, over.svv],
                ParamAxis::V => [at.p, at.su, over.suu],
            })
        };
        let ([p, d, dd], [q, e, ee]) = (read(0)?, read(1)?);
        let h = c - m;
        let half = h.square() * Ivl::from(0.5);
        let sum = (p - q) + (d - e).map(|x| x * h) + (dd - ee).map(|x| x * half);
        sum.to_array().iter().all(|x| x.is_finite()).then_some(sum)
    }

    /// The lap along the surface (module docs), for depths up to `most`.
    fn lap(&self, most: [f64; 2], c: Ivl, gap: Vec3<Ivl>) -> Option<Lap> {
        let (ka, ca) = self.partials(0, most[0], c)?;
        let (kb, _) = self.partials(1, most[1], c)?;
        let mid = |v: Vec3<Ivl>| v.map(Ivl::mid);
        let (mk, mc) = (mid(ka.hull(kb)), mid(ca));
        // the left inverse of `[mk mc]`, by rows
        let (g11, g12, g22) = (mk.dot(mk), mk.dot(mc), mc.dot(mc));
        let det = g11 * g22 - g12 * g12;
        if !(det.is_finite() && det > 0.0) {
            return None;
        }
        let r0 = ((mk * g22 - mc * g12) * det.recip()).map(Ivl::from);
        let r1 = ((mc * g11 - mk * g12) * det.recip()).map(Ivl::from);
        let one = Ivl::from(1.0);
        let up = |x: f64, y: f64| Ivl::from(x.max(y));
        // (w + t)(1 - e) <= g + x |D| and |D| (1 - f) <= h + y (w + t)
        let e = up((one - r0.dot(ka)).mag(), (one - r0.dot(kb)).mag());
        let x = Ivl::from(r0.dot(ca).mag());
        let f = Ivl::from((one - r1.dot(ca)).mag());
        let y = up(r1.dot(ka).mag(), r1.dot(kb).mag());
        let (g, h) = (r0.dot(gap), Ivl::from(r1.dot(gap).mag()));
        let less = one - f;
        let whole = (one - e) * less - x * y;
        if !(less.lo > 0.0 && whole.lo > 0.0) {
            return None;
        }
        let lapped = (Ivl::from(0.0) - Ivl::from(g.lo)) * less + x * h;
        if lapped.hi < 0.0 {
            return Some(Lap::None);
        }
        let depth = (Ivl::from(lapped.hi) / whole).hi;
        let along = ((h + y * Ivl::from(depth)) / less).hi;
        (depth.is_finite() && along.is_finite()).then_some(Lap::Within { depth, along })
    }
}

/// The largest `w` and `t` of a solution of `w a + t b + D c + gap = 0` with `w` and `t` from 0
/// to `most[0]` and `most[1]` and `|D|` to `most[2]`; `None` where there is none. With `C` any
/// matrix, a solution `z` has `z = (I - C J) z - C gap`.
fn solve([a, b, c]: [Vec3<Ivl>; 3], gap: Vec3<Ivl>, most: [f64; 3]) -> Option<[f64; 2]> {
    let mut z = [
        Ivl::new(0.0, most[0]),
        Ivl::new(0.0, most[1]),
        Ivl::new(-most[2], most[2]),
    ];
    let mid = |v: Vec3<Ivl>| v.map(Ivl::mid);
    let (ma, mb, mc) = (mid(a), mid(b), mid(c));
    let scale = ma.dot(mb.cross(mc)).recip();
    if !scale.is_finite() {
        return Some([most[0], most[1]]);
    }
    let rows = [mb.cross(mc), mc.cross(ma), ma.cross(mb)].map(|r| (r * scale).map(Ivl::from));
    for _ in 0..ROUNDS {
        for (i, r) in rows.iter().enumerate() {
            let mut next = Ivl::from(0.0) - r.dot(gap);
            for (j, (col, &zj)) in [a, b, c].iter().zip(&z).enumerate() {
                let unit = Ivl::from(if i == j { 1.0 } else { 0.0 });
                next = next + (unit - r.dot(*col)) * zj;
            }
            let zi = z.get_mut(i)?;
            let (lo, hi) = (next.lo.max(zi.lo), next.hi.min(zi.hi));
            if lo > hi {
                return None;
            }
            if lo <= hi {
                *zi = Ivl::new(lo, hi);
            }
        }
    }
    let [w, t, _] = z;
    Some([w.hi, t.hi])
}
