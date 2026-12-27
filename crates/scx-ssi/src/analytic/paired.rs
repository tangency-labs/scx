// Written for solidcorex. Apache-2.0.
//! How far apart the points a coincident piece pairs lie, on two bilinear nets as they are stored,
//! and the piece kept where they are one place (row PF9811).
//!
//! A piece pairs its vertices one by one, and between them any mixture `sum l_i a_i` of the first's
//! with the same mixture `sum l_i b_i` of the second's. A net of degree one each way is a bilinear map,
//! whose value at a mixture is `sum l_i l_j` times its polar form at the vertices `i` and `j`, the
//! mean of the net at `(u_i, v_j)` and at `(u_j, v_i)`. So the gap between the two nets all over the
//! piece is a mixture of the gaps of the polar forms at pairs of vertices, and none is wider than the
//! widest of those: a bound over the whole piece, the way back to each net's parameters included.
//!
//! A piece of no width, two walls that touch along a side, may lie within the coincidence over a
//! part of itself: it is cut to that part, by halving the stretch until each part is proved within, or
//! proved apart from all of the other side. What is proved neither way at a cut is measured on both nets,
//! the rounding of their parameters in it, and where it is longer than [`UNTOLD`] of the coincidence no
//! piece is given: coarse knots cannot name where the touch ends.
//!
//! Two nets are told apart by a plane between them, every corner of both enclosed on its own side of it
//! ([`apart`]); no rounded gap says it.

use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::Overlap;

/// A net of two by two points, of degree one each way: the bilinear map of its stored points, measured
/// from a point near both nets of a pair, where the differences keep the last bits a place far out loses.
pub(super) struct Bilinear {
    /// The net at its domain's lower corner, and what it gains along `u`, along `v` and by their product
    /// over the whole domain.
    by: [[Ivl; 3]; 4],
    /// The domain: `[u0, u1]`, `[v0, v1]`.
    over: [[f64; 2]; 2],
    /// How far the surface may lie from this map, wherever the pair is asked.
    loose: f64,
}

impl Bilinear {
    /// `n` as a bilinear map measured from `from`; `None` where it is none. `loose` bounds how far the
    /// surface lies from the map of its points (its weights' products rounded).
    pub(super) fn of(n: &NurbsSurface<3>, from: [f64; 3], loose: f64) -> Option<Self> {
        let net = n.points();
        let flat = [ParamAxis::U, ParamAxis::V].map(|x| n.degree(x) == 1);
        if flat != [true; 2] || net.nrows() != 2 || net.ncols() != 2 {
            return None;
        }
        let [fx, fy, fz] = from;
        let p = |i, j| {
            let &[x, y, z] = net.get(i, j)?;
            Some([
                Ivl::difference(x, fx),
                Ivl::difference(y, fy),
                Ivl::difference(z, fz),
            ])
        };
        let (p00, p10, p01, p11) = (p(0, 0)?, p(1, 0)?, p(0, 1)?, p(1, 1)?);
        let less = |a: [Ivl; 3], b: [Ivl; 3]| {
            let ([ax, ay, az], [bx, by, bz]) = (a, b);
            [ax - bx, ay - by, az - bz]
        };
        let along = less(p10, p00);
        Some(Self {
            by: [p00, along, less(p01, p00), less(less(p11, p01), along)],
            over: [ParamAxis::U, ParamAxis::V].map(|axis| {
                let (lo, hi) = n.knot_vector(axis).ends();
                [lo, hi]
            }),
            loose,
        })
    }

    /// The map at `(u, v)`, enclosed.
    fn at(&self, u: f64, v: f64) -> [Ivl; 3] {
        let [[u0, u1], [v0, v1]] = self.over;
        let share = |x: f64, lo: f64, hi: f64| {
            (Ivl::from(x) - Ivl::from(lo)) / (Ivl::from(hi) - Ivl::from(lo))
        };
        let (s, t) = (share(u, u0, u1), share(v, v0, v1));
        let [[ox, oy, oz], [ax, ay, az], [bx, by, bz], [cx, cy, cz]] = self.by;
        let sum = |o, a, b, c| o + s * a + t * (b + s * c);
        [
            sum(ox, ax, bx, cx),
            sum(oy, ay, by, cy),
            sum(oz, az, bz, cz),
        ]
    }

    /// The corners of the map over `e`, whose hull holds all of it there.
    fn corners(&self, e: &Extent2d) -> [[Ivl; 3]; 4] {
        let (lo, hi) = (e.min(), e.max());
        [(lo.x, lo.y), (hi.x, lo.y), (hi.x, hi.y), (lo.x, hi.y)].map(|(u, v)| self.at(u, v))
    }

    /// The polar form at `p` and `q`: the map itself where they are one.
    fn polar(&self, p: Point2, q: Point2) -> [Ivl; 3] {
        let ([ax, ay, az], [bx, by, bz]) = (self.at(p.x, q.y), self.at(q.x, p.y));
        let half = Ivl::from(0.5);
        [half * (ax + bx), half * (ay + by), half * (az + bz)]
    }
}

/// A place of a piece: the first net's uv and the second's.
type Place = (Point2, Point2);

/// The gap of the polar forms of `nets` at two places.
fn gap(nets: &[Bilinear; 2], p: Place, q: Place) -> [Ivl; 3] {
    let [a, b] = nets;
    let ([ax, ay, az], [bx, by, bz]) = (a.polar(p.0, q.0), b.polar(p.1, q.1));
    [ax - bx, ay - by, az - bz]
}

/// An enclosed place in numbers near it.
fn mid([x, y, z]: [Ivl; 3]) -> Point3 {
    Point3::new(x.mid(), y.mid(), z.mid())
}

/// An enclosed place along `n`.
fn along([x, y, z]: [Ivl; 3], n: Vec3) -> Ivl {
    x * Ivl::from(n.x) + y * Ivl::from(n.y) + z * Ivl::from(n.z)
}

/// Whether all of the hull of `a` is proved farther than `reach` from all of the hull of `b`, by the
/// planes square to `n`, whichever of the two lies on its side. `n` is any vector: it is held to nothing.
fn beyond(a: &[[Ivl; 3]], b: &[[Ivl; 3]], n: Vec3, reach: Ivl) -> bool {
    let least = Ivl::from(norm3_upper([n.x, n.y, n.z])) * reach;
    // (a NaN is not beyond)
    let past = |n: Vec3| {
        a.iter().all(|&p| {
            b.iter()
                .all(|&q| (along(p, n) - along(q, n) - least).lo > 0.0)
        })
    };
    n.length_squared() > 0.0 && (past(n) || past(-n))
}

/// Whether the two nets over `ae` and `be` are proved farther apart than `tol`: along a side of either, or
/// along the line between the two corners nearest each other.
pub(super) fn apart(nets: &[Bilinear; 2], [ae, be]: [&Extent2d; 2], tol: f64) -> bool {
    let [a, b] = nets;
    let reach = Ivl::from(tol) + Ivl::from(a.loose) + Ivl::from(b.loose);
    let (ca, cb) = (a.corners(ae), b.corners(be));
    let sides = |c: &[[Ivl; 3]; 4]| {
        let [p, q, _, r] = c.map(mid);
        [q - p, r - p]
    };
    let near = (ca.iter())
        .flat_map(|&p| cb.iter().map(move |&q| mid(p) - mid(q)))
        .min_by(|p, q| p.length_squared().total_cmp(&q.length_squared()));
    (sides(&ca).into_iter().chain(sides(&cb)).chain(near)).any(|n| beyond(&ca, &cb, n, reach))
}

/// The most times a stretch is halved. A part no longer than [`SHORT`] is not.
const HALVINGS: u32 = 40;

/// The length of the last parts, as a share of the coincidence.
const SHORT: f64 = 0.125;

/// The most a cut may leave untold, as a share of the coincidence, on either net.
const UNTOLD: f64 = 0.5;

/// The most parts looked at for one stretch: each end of a part kept takes two a halving, so six
/// ends' worth. A stretch that lies at the coincidence all along runs out and is left undecided.
const MOST_PARTS: usize = 512;

/// The width, as a share of the coincidence, under which a piece is a stretch: a touch's vertices are
/// rounded apart.
const NO_WIDTH: f64 = 1e-3;

/// The parts of `piece` whose paired points lie within `tol` of each other all along, on the surfaces
/// `nets` bound: the piece itself where it does, else the parts of a stretch that do. `None` where that is
/// proved of no part: undecided, which says nothing of the two being apart.
pub(super) fn within(nets: &[Bilinear; 2], piece: &Overlap, tol: f64) -> Option<Vec<Overlap>> {
    let places: Vec<Place> = (piece.on_a.iter().copied())
        .zip(piece.on_b.iter().copied())
        .collect();
    if places.is_empty() || piece.on_a.len() != piece.on_b.len() {
        return None;
    }
    let near = Near { nets, tol };
    let all = (places.iter().enumerate())
        .all(|(i, &p)| places.iter().skip(i).all(|&q| near.proved(gap(nets, p, q))));
    if all {
        return Some(vec![piece.clone()]);
    }
    let ends = near.stretch(&places)?;
    let mut out = Vec::new();
    for (from, to) in near.runs(ends)? {
        // the ends are rounded, so the part between them is a stretch to prove again
        let cut = [place(ends, from), place(ends, to)];
        if near.runs(cut)? != [(0, WHOLE)] {
            return None;
        }
        let [p, q] = cut;
        out.push(Overlap {
            on_a: vec![p.0, q.0],
            on_b: vec![p.1, q.1],
        });
    }
    (!out.is_empty()).then_some(out)
}

/// Whether `piece` has width on the first of `nets`: more than [`NO_WIDTH`] of the coincidence.
pub(super) fn has_width(nets: &[Bilinear; 2], piece: &Overlap, tol: f64) -> bool {
    let at = |p: &Point2| mid(nets[0].at(p.x, p.y));
    let places: Vec<Point3> = piece.on_a.iter().map(at).collect();
    let far = |p: Point3| {
        (places.iter().copied()).max_by(|a, b| p.distance(*a).total_cmp(&p.distance(*b)))
    };
    // from any vertex to the farthest from it, and on to the farthest from that: the length to a half
    let Some((p, q)) = (places.first()).and_then(|&p| far(p).and_then(|p| Some((p, far(p)?))))
    else {
        return false;
    };
    let (line, long) = (q - p, p.distance(q));
    let past = |&r: &Point3| (r - p).cross(line).length() > NO_WIDTH * tol * long;
    long > NO_WIDTH * tol && places.iter().any(past)
}

/// A stretch in its smallest parts.
const WHOLE: u64 = 1 << HALVINGS;

/// The place `k` parts along a stretch, between its ends in every coordinate.
fn place([p, q]: [Place; 2], k: u64) -> Place {
    // at most 2^40: exact
    let t = k as f64 / WHOLE as f64;
    let along = |a: f64, b: f64| (a + (b - a) * t).clamp(a.min(b), a.max(b));
    let on = |a: Point2, b: Point2| {
        if k == WHOLE {
            b
        } else {
            Point2::new(along(a.x, b.x), along(a.y, b.y))
        }
    };
    (on(p.0, q.0), on(p.1, q.1))
}

/// Two nets and the coincidence their pairs are held to.
struct Near<'a> {
    nets: &'a [Bilinear; 2],
    tol: f64,
}

impl Near<'_> {
    /// Whether the gap `d` is proved within the coincidence.
    fn proved(&self, [x, y, z]: [Ivl; 3]) -> bool {
        let [a, b] = self.nets;
        let d = Ivl::from(norm3_upper([x.mag(), y.mag(), z.mag()]));
        // (a NaN is not within)
        (d + Ivl::from(a.loose) + Ivl::from(b.loose)).hi <= self.tol
    }

    /// The two ends of a piece of no width: its vertices farthest apart, the others lying along the
    /// stretch between them. `None` for a piece with width.
    fn stretch(&self, places: &[Place]) -> Option<[Place; 2]> {
        let at = |p: Place| mid(self.nets[0].at(p.0.x, p.0.y));
        let mut ends: Option<([Place; 2], f64)> = None;
        for (i, &p) in places.iter().enumerate() {
            for &q in places.iter().skip(i + 1) {
                let d = at(p).distance(at(q));
                if ends.is_none_or(|(_, most)| d > most) {
                    ends = Some(([p, q], d));
                }
            }
        }
        let ([p, q], long) = ends.filter(|&(_, d)| d > 0.0)?;
        let (from, along) = (at(p), (at(q) - at(p)) / long);
        let on = |&r: &Place| (at(r) - from).cross(along).length() <= NO_WIDTH * self.tol;
        places.iter().all(on).then_some([p, q])
    }

    /// The stretch between two places on each net: the control points of the quadratic it is there.
    fn sides(&self, p: Place, q: Place) -> [[[Ivl; 3]; 3]; 2] {
        let [a, b] = self.nets;
        [
            [a.polar(p.0, p.0), a.polar(p.0, q.0), a.polar(q.0, q.0)],
            [b.polar(p.1, p.1), b.polar(p.1, q.1), b.polar(q.1, q.1)],
        ]
    }

    /// The runs of parts of the stretch between `ends` proved within, in [`WHOLE`]ths of it; `None` where
    /// it takes more than [`MOST_PARTS`] to tell, or where more than [`UNTOLD`] is proved neither way
    /// between two parts that are.
    fn runs(&self, ends: [Place; 2]) -> Option<Vec<(u64, u64)>> {
        let [first, last] = ends;
        let whole = self.sides(first, last);
        let (short, untold) = (SHORT * self.tol, UNTOLD * self.tol);
        let mut out: Vec<(u64, u64)> = Vec::new();
        let mut parts = vec![(0, WHOLE)];
        let (mut looked, mut open) = (0, Ivl::from(0.0));
        while let Some((from, to)) = parts.pop() {
            looked += 1;
            if looked > MOST_PARTS {
                return None;
            }
            let (p, q) = (place(ends, from), place(ends, to));
            // the gap along the part is the quadratic of these three
            let gaps = [
                gap(self.nets, p, p),
                gap(self.nets, p, q),
                gap(self.nets, q, q),
            ];
            if gaps.iter().all(|&d| self.proved(d)) {
                open = Ivl::from(0.0);
                match out.last_mut() {
                    Some(last) if last.1 == from => last.1 = to,
                    _ => out.push((from, to)),
                }
                continue;
            }
            let part = self.sides(p, q);
            if self.outside(&part, &whole) {
                open = Ivl::from(0.0);
                continue;
            }
            let long = self.length(&part);
            if to - from > 1 && (long.hi > short || long.hi.is_nan()) {
                let mid = from + (to - from) / 2;
                parts.push((mid, to));
                parts.push((from, mid));
                continue;
            }
            open = open + long;
            // (a NaN is not told)
            if open.hi > untold || open.hi.is_nan() {
                return None;
            }
        }
        Some(out)
    }

    /// The longer of a part's two sides, at most: a quadratic is no longer than its control points' path.
    fn length(&self, part: &[[[Ivl; 3]; 3]; 2]) -> Ivl {
        let step = |[ax, ay, az]: [Ivl; 3], [bx, by, bz]: [Ivl; 3]| {
            Ivl::from(norm3_upper([
                (bx - ax).mag(),
                (by - ay).mag(),
                (bz - az).mag(),
            ]))
        };
        let [a, b] = part.map(|[p, m, q]| step(p, m) + step(m, q));
        let loose = self.nets.each_ref().map(|n| n.loose);
        Ivl::from(a.hi.max(b.hi)) + Ivl::from(2.0 * loose[0].max(loose[1]))
    }

    /// Whether each side of a part is proved farther than the coincidence from all of the other net's
    /// stretch, so that no point of either touches the other. Each is held to the line of the other's
    /// stretch: how the parameters pair the two does not come into it.
    fn outside(&self, part: &[[[Ivl; 3]; 3]; 2], whole: &[[[Ivl; 3]; 3]; 2]) -> bool {
        let [a, b] = self.nets;
        let reach = Ivl::from(self.tol) + Ivl::from(a.loose) + Ivl::from(b.loose);
        let one = |part: &[[Ivl; 3]; 3], other: &[[Ivl; 3]; 3]| {
            let ([_, m, _], [p, _, q]) = (part.map(mid), other.map(mid));
            let (off, line) = (m - p, q - p);
            // twice: the first leaves a share of `off` along the line, which a small gap is not large against
            let square = |v: Vec3| v - line * (v.dot(line) / line.length_squared());
            let n = square(square(off));
            n.is_finite() && beyond(part, other, n, reach)
        };
        one(&part[0], &whole[1]) && one(&part[1], &whole[0])
    }
}
