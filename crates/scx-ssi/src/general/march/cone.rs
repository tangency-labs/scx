// Written for solidcorex. Apache-2.0.
//! The arm of a crossing node from the node to its first regular section (row PF6453).
//!
//! At the node the surfaces are tangent, so no section of the arm near it is regular and no
//! solved point says how the arm runs there. Over the plane of the arm's direction `d` and `e`
//! square to it, the surfaces are two graphs, `F(x, y)` the difference of their heights. `F` has
//! one critical point near the node, shown by a contraction, and from there
//! `F = F* + x^2 G(x, w)` at `(x, x w)`, where by Taylor's formula with its integral remainder
//! `G` is `D_xx / 2 + w D_xy + w^2 D_yy / 2` and `dG/dw` is `D_xy + w D_yy`, `D` the second
//! partials of `F` over the box. With `dG/dw` of one sign over `|w| <= W` and `G` of two signs at
//! `w = -W` and `W`, `F` is 0 at one `w` for each `x`: the arm is a graph over `x`, connected, and
//! nothing else meets the cone. This needs no bound of the arm's length or turn beforehand.
//!
//! Where a net is only continuous across a knot line (a full circle's at its quarters), each piece
//! is a graph by itself, continued over the whole box and read at the node: over a piece `F` is
//! that piece's, and everything below holds the hull of them. `F` has then a point where 0 is a
//! mean of the pieces' gradients (the contraction, set-valued), and from there one more term,
//! `x s(w)`, `s` no more than the gradients part by: rounding, where the surface is smooth.
//! A seam the box passes is such a line, of the net repeated across it ([`super::Side::net_over`]):
//! what is on its other side is the piece there, not the end piece continued.
//!
//! `F*` is 0 where the surfaces touch, and in floating point their rounding: the graph is shown
//! from the `x` on where it no longer matters. The part before stands for the node.

use super::{Ivl, March, Point2, Point3, State, Vec3, certify, coord, iv, up};

/// The widest cone about an arm.
const WIDE: f64 = 0.125;

/// The room past the arm's ends, for the critical point's distance from the node, as a share
/// of the length shown.
const ROOM: f64 = 1.0 / 16.0;

/// The uv boxes of the two surfaces.
pub(super) type Boxes = [[Ivl; 2]; 2];

/// The arm of a node shown to a distance along its direction.
#[derive(Debug)]
pub(super) struct Cone {
    np: Point3,
    e: Vec3,
    /// The critical point of the heights' difference, along `d` and `e` from the node.
    c: [Ivl; 2],
    /// From here on, along `d` from the critical point, the arm is one graph.
    from: f64,
    /// To here.
    to: f64,
    /// How far from the node the part that is not shown to be a graph goes.
    node: f64,
    /// How far apart the surfaces are at most over it, along the direction.
    apart: f64,
    /// Where it is, as a share of the distance along `d`.
    w: f64,
    /// The boxes the heights are read over.
    over: Boxes,
    /// Where the cone's part the arm is in lies on each surface.
    pub(super) on: Boxes,
    /// The same without the part that stands for the node ([`Self::stands_from`]).
    pub(super) after: Boxes,
}

impl Cone {
    /// How far from the node the part that is not shown to be a graph goes.
    pub(super) const fn stands_from(&self) -> f64 {
        self.node
    }

    /// How far apart the surfaces are at most along the direction over that part.
    pub(super) const fn apart(&self) -> f64 {
        self.apart
    }

    /// Whether the crossing in the uv boxes `at`, on the section `x` along `d` from the node, is
    /// the arm's: in the cone, where nothing else crosses. `y` is where it is along `e`.
    fn owns(&self, at: &Boxes, x: f64, y: Ivl) -> bool {
        let [cx, cy] = self.c;
        let x = iv(x) - cx;
        let within = at.iter().zip(&self.over).all(|(a, b)| {
            let mut pairs = a.iter().zip(b);
            pairs.all(|(a, b)| a.lo >= b.lo && a.hi <= b.hi)
        });
        within && x.lo >= self.from && x.hi <= self.to && (y - cy).mag() <= self.w * x.lo
    }
}

/// One surface as a graph over the plane of an arm's direction.
struct Chart {
    /// The box the partials are read over; the plane's rectangle is one to one with its part of
    /// this box.
    over: [Ivl; 2],
    /// The node on this surface, in the plane.
    a: [Ivl; 2],
    /// The inverse of the map to the plane at the node, and one less it times that map's
    /// partials over the box.
    inv: [[f64; 2]; 2],
    slack: [[Ivl; 2]; 2],
    /// The height at the node and its partials there.
    h: Ivl,
    dh: [Ivl; 2],
    /// The height's second partials over the box, `xx`, `xy`, `yy`.
    ddh: [Ivl; 3],
    /// More than one piece is in these.
    split: bool,
}

/// One piece's part of a [`Chart`].
struct Part {
    a: [Ivl; 2],
    slack: [[Ivl; 2]; 2],
    h: Ivl,
    dh: [Ivl; 2],
    ddh: [Ivl; 3],
}

impl Part {
    fn hull(self, o: &Self) -> Self {
        let two = |a: [Ivl; 2], b: [Ivl; 2]| [a[0].hull(b[0]), a[1].hull(b[1])];
        let ([a, b, c], [d, e, f]) = (self.ddh, o.ddh);
        Self {
            a: two(self.a, o.a),
            slack: [
                two(self.slack[0], o.slack[0]),
                two(self.slack[1], o.slack[1]),
            ],
            h: self.h.hull(o.h),
            dh: two(self.dh, o.dh),
            ddh: [a.hull(d), b.hull(e), c.hull(f)],
        }
    }
}

impl Chart {
    /// Where the points of the plane's rectangle `r` are in uv, from the box `b` they are in.
    fn back(&self, at: Point2, r: [Ivl; 2], b: [Ivl; 2]) -> [Ivl; 2] {
        let [rx, ry] = [r[0] - self.a[0], r[1] - self.a[1]];
        let [du, dv] = [b[0] - iv(at.x), b[1] - iv(at.y)];
        let of = |[mx, my]: [f64; 2], [sx, sy]: [Ivl; 2], at: f64| {
            iv(at) + rx * iv(mx) + ry * iv(my) + sx * du + sy * dv
        };
        [
            of(self.inv[0], self.slack[0], at.x),
            of(self.inv[1], self.slack[1], at.y),
        ]
    }
}

impl March<'_, '_> {
    /// The arm of the node at `at` (its point `np`) along `d`, shown as one graph to `x` along `d`.
    pub(super) fn cone(&self, np: Point3, d: Vec3, at: &[Point2; 2], x: f64) -> Option<Cone> {
        let st = self.state(*at)?;
        let nrm = st.j.first()?.normal()?;
        let nrm = Vec3::from((nrm - d * nrm.dot(d)).normalized()?);
        let axes = [d, nrm.cross(d), nrm];
        let (room, wide) = (ROOM * x, (WIDE + ROOM) * x);
        let r = [Ivl::new(-room, x + room), Ivl::new(-wide, wide)];
        let chart = |k: usize| self.chart(k, np, axes, &st, r);
        let (a, b) = (chart(0)?, chart(1)?);
        let less = |a: [Ivl; 3], b: [Ivl; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let [xx, xy, yy] = less(a.ddh, b.ddh);
        // The critical point: `c = -M g + (1 - M D) c` over a square twice as wide as `M g`.
        let g = [a.dh[0] - b.dh[0], a.dh[1] - b.dh[1]];
        let (p, q, s) = (xx.mid(), xy.mid(), yy.mid());
        let det = p * s - q * q;
        let m = [[s / det, -q / det], [-q / det, p / det]];
        let first = m.map(|[m0, m1]| iv(0.0) - g[0] * iv(m0) - g[1] * iv(m1));
        let rho = up(2.0 * first[0].mag().max(first[1].mag()) + f64::MIN_POSITIVE);
        let sq = Ivl::new(-rho, rho);
        let col = |[m0, m1]: [f64; 2], one: [f64; 2]| {
            (iv(one[0]) - xx * iv(m0) - xy * iv(m1)) * sq
                + (iv(one[1]) - xy * iv(m0) - yy * iv(m1)) * sq
        };
        let c = [
            first[0] + col(m[0], [1.0, 0.0]),
            first[1] + col(m[1], [0.0, 1.0]),
        ];
        if !(2.0 * rho <= room && c.iter().all(|c| c.mag() < rho)) {
            return None;
        }
        // What the pieces' gradients there are from 0, at most: each is in this range, and 0 is
        // a mean of them.
        let kink = if a.split || b.split {
            let at = [g[0] + xx * c[0] + xy * c[1], g[1] + xy * c[0] + yy * c[1]];
            at.map(|s| up(s.hi - s.lo))
        } else {
            [0.0; 2]
        };
        // The heights' difference there, by Taylor's formula from the node.
        let half = iv(0.5);
        let gap = a.h - b.h
            + g[0] * c[0]
            + g[1] * c[1]
            + half * (xx * c[0].square() + yy * c[1].square())
            + xy * c[0] * c[1];
        // The widest cone the second partials allow, with room to the node's other arm.
        let w = if yy.mag() > 0.0 {
            WIDE.min(0.25 * xy.mig() / yy.mag())
        } else {
            WIDE
        };
        let turn = Ivl::new(-w, w);
        let slope = (xy + turn * yy).mig();
        let flat = up(0.5 * xx.mag());
        let spare = (iv(w) * iv(xy.mig()) - iv(flat) - half * iv(w).square() * iv(yy.mag())).lo;
        if !(slope > 0.0 && spare > 0.0) {
            return None;
        }
        // `x^2 spare > |F*| + x s` from the sum of the two terms' own lengths on, and `dF/dw` keeps
        // its sign, by half.
        let s = up(kink[0] + w * kink[1]);
        let from = up((iv(gap.mag()) / iv(spare)).sqrt().hi + (iv(s) / iv(spare)).hi)
            .max(up(2.0 * kink[1] / slope))
            .max(f64::MIN_POSITIVE);
        let slope = if kink[1] > 0.0 { 0.5 * slope } else { slope };
        let to = x + 0.5 * room;
        let short = 2.0 * from <= x;
        if !short {
            return None;
        }
        // `|w| <= (|D_xx| / 2 + |F*| / x^2 + s / x) / slope`, so `y` is at most this at the two ends.
        let aside =
            |x: f64| ((iv(flat) * iv(x) + iv(gap.mag()) / iv(x) + iv(kink[0])) / iv(slope)).hi;
        let y = up(aside(from).max(aside(x)) + rho);
        let r = [Ivl::new(-rho, up(x + rho)), Ivl::new(-y, y)];
        let [ua, ub] = *at;
        let on = [a.back(ua, r, a.over), b.back(ub, r, b.over)];
        let node = up(from + c.iter().fold(0.0, |m: f64, c| m.max(c.mag())));
        // On the line along `d` through the critical point: `|F*| + s x + x^2 |D_xx| / 2`.
        let apart = up((iv(gap.mag()) + iv(kink[0]) * iv(node) + iv(flat) * iv(node).square()).hi);
        let r = [Ivl::new(node.min(x), x), r[1]];
        let after = [a.back(ua, r, a.over), b.back(ub, r, b.over)];
        Some(Cone {
            np,
            e: axes[1],
            c,
            from,
            to,
            w,
            over: [a.over, b.over],
            on,
            after,
            node,
            apart,
        })
    }

    /// Surface `k` as a graph over the rectangle `r` of the plane through `np` along the first two
    /// of `axes`, its height along the third, about the node's state `st`: `None` where it is not
    /// shown to be one. A net only continuous there is read piece by piece.
    fn chart(
        &self,
        k: usize,
        np: Point3,
        axes: [Vec3; 3],
        st: &State,
        r: [Ivl; 2],
    ) -> Option<Chart> {
        let (j, at) = (st.j.get(k)?, *st.uv.get(k)?);
        let [d, e, _] = axes;
        let (dx, dy) = ([j.su.dot(d), j.sv.dot(d)], [j.su.dot(e), j.sv.dot(e)]);
        let det = dx[0] * dy[1] - dx[1] * dy[0];
        let inv = [[dy[1] / det, -dx[1] / det], [-dy[0] / det, dx[0] / det]];
        // The rectangle's box by the partials at the node, and a quarter of its width about it.
        let of = |[mx, my]: [f64; 2], at: f64| {
            let b = iv(at) + r[0] * iv(mx) + r[1] * iv(my);
            let room = 0.25 * (b.hi - b.lo);
            Ivl::new(b.lo - room, b.hi + room)
        };
        let over = [of(inv[0], at.x), of(inv[1], at.y)];
        let own = |v: Vec3<Ivl>| axes.map(|a| v.dot(a.map(iv)));
        let np = Vec3::new(np.x, np.y, np.z);
        // The height's partials in the plane, by the partials `u` and `v` there.
        let slopes = |u: [Ivl; 3], v: [Ivl; 3]| {
            let det = u[0] * v[1] - v[0] * u[1];
            let inv = [
                [v[1] / det, (iv(0.0) - v[0]) / det],
                [(iv(0.0) - u[1]) / det, u[0] / det],
            ];
            let [[ux, uy], [vx, vy]] = inv;
            let dh = [u[2] * ux + v[2] * vx, u[2] * uy + v[2] * vy];
            (inv, dh)
        };
        let part = |([p, u0, v0], over): certify::Piece1| {
            let [ax, ay, az] = own(p - np.map(iv));
            let [su, sv, suu, suv, svv] = over.map(own);
            let (back, slope) = slopes(su, sv);
            let bend = |q: [Ivl; 3]| q[2] - slope[0] * q[0] - slope[1] * q[1];
            let (quu, quv, qvv) = (bend(suu), bend(suv), bend(svv));
            let form = |a: [Ivl; 2], b: [Ivl; 2]| {
                quu * a[0] * b[0] + quv * (a[0] * b[1] + a[1] * b[0]) + qvv * a[1] * b[1]
            };
            let [[ux, uy], [vx, vy]] = back;
            let (x, y) = ([ux, vx], [uy, vy]);
            let ddh = [form(x, x), form(x, y), form(y, y)];
            if !ddh.iter().all(|x| x.is_finite()) {
                return None;
            }
            let slack = inv.map(|[mx, my]| [su, sv].map(|s| s[0] * iv(mx) + s[1] * iv(my)));
            let slack = [
                [iv(1.0) - slack[0][0], iv(0.0) - slack[0][1]],
                [iv(0.0) - slack[1][0], iv(1.0) - slack[1][1]],
            ];
            let (_, dh) = slopes(own(u0), own(v0));
            // Carried from the surface's own point to the node's place in the plane.
            let dh = [
                dh[0] - ddh[0] * ax - ddh[1] * ay,
                dh[1] - ddh[1] * ax - ddh[2] * ay,
            ];
            Some(Part {
                a: [ax, ay],
                slack,
                h: az - slope[0] * ax - slope[1] * ay,
                dh,
                ddh,
            })
        };
        let n = self.side(k).net_over(over)?;
        let pieces = certify::pieces_about(n, at, over)?;
        let split = pieces.len() > 1;
        let mut all: Option<Part> = None;
        for p in pieces {
            let p = part(p)?;
            all = Some(match all {
                Some(q) => p.hull(&q),
                None => p,
            });
        }
        let Part {
            a,
            slack,
            h,
            dh,
            ddh,
        } = all?;
        let chart = Chart {
            over,
            a,
            inv,
            slack,
            h,
            dh,
            ddh,
            split,
        };
        // Each point of the rectangle has one uv in the box: the contraction takes it inside.
        let back = chart.back(at, r, over);
        let inside = back
            .iter()
            .zip(&over)
            .all(|(b, o)| b.lo > o.lo && b.hi < o.hi);
        inside.then_some(chart)
    }

    /// Whether the crossing in the boxes `at` about `st`, on the section `x` along the arm's
    /// direction, is the point of the arm there.
    pub(super) fn in_cone(&self, cone: &Cone, st: &State, at: &Boxes, x: f64) -> bool {
        let [a, _] = at;
        let mid = [0, 1].map(|axis| iv(coord(&st.uv, 0, axis)));
        let on = [a[0].hull(mid[0]), a[1].hull(mid[1])];
        let Some(n) = self.side(0).net_over(on) else {
            return false;
        };
        let (Some([p, ..]), Some([su, sv])) = (certify::tangents(n, mid), certify::firsts(n, *a))
        else {
            return false;
        };
        let np = Vec3::new(cone.np.x, cone.np.y, cone.np.z);
        let off = p - np.map(iv) + su * (a[0] - mid[0]) + sv * (a[1] - mid[1]);
        cone.owns(at, x, off.dot(cone.e.map(iv)))
    }
}
