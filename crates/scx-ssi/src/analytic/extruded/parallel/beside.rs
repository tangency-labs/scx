// Written for solidcorex. Apache-2.0.
//! Whether a net of degree one may meet a plane beside the curves it was found to touch it along
//! (row PF7402), read from its own rows.
//!
//! A tangent curve is near both surfaces; it does not say that they cross nowhere beside it. Over a
//! piece `[a, b]` of the generators' parameter, between two rows `C` and `D` next to each other,
//! each point of the wall is `(1 - l) C(t) + l D(t)`, `l` in `[0, 1]` (the weights are positive), so
//! its height over the plane lies between the two rows' own, and those are read to twice the
//! precision from the stored numbers ([`Fine`]). No net has to be an extrusion for that: a cone's
//! rows, or a wall's that is off one by a tolerance or two, are read as they are, and no limit parts
//! one kind of wall from another.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Plane;

use super::fine::Fine;
use super::{clip_line, level};
use crate::analytic::extruded::REL_SLACK;

/// How often [`beside`] halves the generators, and the most pieces it keeps open.
const HALVINGS: usize = 40;
const PIECES: usize = 64;

/// A tangent curve found: itself, and its image on the net.
pub(crate) type Found<'a> = (&'a NurbsCurve<3>, &'a [[f64; 2]]);

/// A row of the net: its curve, and its heights over the plane.
struct Row<'a> {
    curve: Curve,
    fine: Fine<'a>,
}

impl Row<'_> {
    /// The farthest the row over `[a, b]` may be from its point at the middle.
    fn reach(&self, [a, b]: [f64; 2]) -> f64 {
        let (q, m) = (
            self.curve.point_over(Ivl::new(a, b)),
            self.curve.point_over(Ivl::from(0.5 * (a + b))),
        );
        let d = (q.x - m.x).square() + (q.y - m.y).square() + (q.z - m.z).square();
        d.sqrt().hi
    }
}

/// The distance of `q` from the line through `o` along the unit vector `e`.
fn off(q: Point3, o: Point3, e: Vec3) -> f64 {
    (q - o).cross(e).length()
}

const fn at([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

/// The point the share `l` of the way from `p` to `q`.
fn between(p: Point3, q: Point3, l: f64) -> Point3 {
    p + (q - p) * l
}

/// A place where the net `n` over `se`, of degree one along one parameter, may be on `plane` over
/// `pe` farther than `tol` from each of the `curves` it was found to touch it along; `None` where
/// there is none, or a weight is not positive.
///
/// Asked of a wall whose first ruling runs along the plane, and of any whose curves each run along
/// one of its rulings within `tol`. Of any other it is not asked, and `None` is then no proof:
/// a curve crosses the rulings there, each of them is on the plane somewhere, and their heights tell
/// nothing.
///
/// A piece whose rows are proved on one side of the plane, or on no place the extents keep, holds no
/// meeting; and what of it lies within `tol` of a curve is that curve's. A curve answers for its own
/// length alone, and nothing past its ends ([`Line`]). A curve that is the end of a stretch of the
/// wall in the plane as stored answers for the rounding past that end too ([`Strip::parted`]).
// perf: asked only of tangent curves the general method found; two hundred heights or so for two rows.
pub(crate) fn beside(
    n: &NurbsSurface<3>,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    curves: &[Found<'_>],
) -> Option<Point3> {
    let (across, sweep) = if n.degree(ParamAxis::V) == 1 {
        (ParamAxis::U, ParamAxis::V)
    } else if n.degree(ParamAxis::U) == 1 {
        (ParamAxis::V, ParamAxis::U)
    } else {
        return None;
    };
    let swapped = sweep == ParamAxis::U;
    let (us, vs) = ([se.min().x, se.max().x], [se.min().y, se.max().y]);
    let (u, v) = if swapped { (vs, us) } else { (us, vs) };
    let sk = n.knots(sweep);
    let places = sk.get(1..sk.len().checked_sub(1)?)?;
    let rows = rows(n, swapped, places.len(), across)?;
    let f = plane.frame();
    let read: Vec<Row<'_>> = rows
        .iter()
        .map(|c| {
            Some(Row {
                curve: Curve::Nurbs(Arc::new(c.clone())),
                fine: Fine::new(c, f.origin(), *f.z())?,
            })
        })
        .collect::<Option<_>>()?;
    let (first, last) = (read.first()?, read.last()?);
    let ruling = last.curve.point(u[0]) - first.curve.point(u[0]);
    let along = f.z().dot(ruling).abs() <= EFF_ZERO_SQRT * ruling.length();
    let ruled = |&(_, image): &Found<'_>| {
        let t = image.iter().map(|&[x, y]| if swapped { y } else { x });
        let over = [
            t.clone().fold(f64::INFINITY, f64::min).max(u[0]),
            t.fold(f64::NEG_INFINITY, f64::max).min(u[1]),
        ];
        over[0] <= over[1] && read.iter().all(|r| r.reach(over) <= tol)
    };
    if !(along || curves.iter().all(ruled)) {
        return None;
    }
    let lines: Vec<Line> = curves.iter().filter_map(|(c, _)| Line::of(c)).collect();
    read.windows(2)
        .zip(rows.windows(2))
        .zip(places.windows(2))
        .find_map(|((r, c), g)| {
            let ([a, b], [ca, cb], &[g0, g1]) = (r, c, g) else {
                return None;
            };
            let kept = kept([ca, cb], [g0, g1], v)?;
            Strip {
                rows: [a, b],
                nets: [ca, cb],
                kept,
                plane,
                pe,
                tol,
                lines: &lines,
            }
            .open(u)
        })
}

/// The net's rows, each from the numerators it is evaluated from.
fn rows(
    n: &NurbsSurface<3>,
    swapped: bool,
    count: usize,
    across: ParamAxis,
) -> Option<Vec<NurbsCurve<3>>> {
    let (nr, nc) = (n.points().nrows(), n.points().ncols());
    let (long, wide) = if swapped { (nc, nr) } else { (nr, nc) };
    if wide != count {
        return None;
    }
    let cell = |i: usize, j: usize| if swapped { (j, i) } else { (i, j) };
    (0..wide)
        .map(|j| {
            let knots = n.knot_vector(across).clone();
            let points = |net: &scx_nurbs_surface::Net<[f64; 3]>| {
                (0..long)
                    .map(|i| {
                        let (r, c) = cell(i, j);
                        net.get(r, c).copied()
                    })
                    .collect::<Option<Vec<_>>>()
            };
            match (n.weights(), n.weighted_points()) {
                (Some(w), Some(net)) => {
                    let ws = (0..long)
                        .map(|i| {
                            let (r, c) = cell(i, j);
                            w.get(r, c).copied()
                        })
                        .collect::<Option<Vec<_>>>()?;
                    NurbsCurve::from_homogeneous(knots, points(net)?, ws).ok()
                }
                _ => NurbsCurve::new(knots, points(n.points())?, None).ok(),
            }
        })
        .collect()
}

/// How far from the first row to the second, 0 to 1, the extent `[v0, v1]` keeps of the strip between
/// the places `[g0, g1]`, at least; `None` where it keeps nothing. The share at `v` is
/// `s q / (1 - s + s q)`, `s` the parameter's own share and `q` the weights' ratio there, which is
/// between the control points' least and greatest.
fn kept([a, b]: [&NurbsCurve<3>; 2], [g0, g1]: [f64; 2], [v0, v1]: [f64; 2]) -> Option<[f64; 2]> {
    if g0.max(v0) > g1.min(v1) || g0 >= g1 {
        return None;
    }
    let (mut least, mut most) = (1.0_f64, 1.0_f64);
    if let (Some(x), Some(y)) = (a.weights(), b.weights()) {
        (least, most) = (f64::INFINITY, 0.0);
        for (x, y) in x.iter().zip(y) {
            (least, most) = (least.min(y / x), most.max(y / x));
        }
    }
    let share = |v: f64, q: f64| {
        let s = (Ivl::from(v) - Ivl::from(g0)) / (Ivl::from(g1) - Ivl::from(g0));
        let up = s * Ivl::from(q) * Ivl::new(1.0 - REL_SLACK, 1.0 + REL_SLACK);
        up / (Ivl::from(1.0) - s + up)
    };
    let from = if v0 <= g0 {
        0.0
    } else {
        share(v0, least).lo.max(0.0)
    };
    let to = if v1 >= g1 {
        1.0
    } else {
        share(v1, most).hi.min(1.0)
    };
    (from <= to).then_some([from, to])
}

/// A curve found, as the segment between its ends, and how far it strays from the segment's line.
///
/// The curve is continuous, so it passes every station of the segment, there within `stray` of it: a
/// point within `d` of the segment is within `d + stray` of the curve. The line past the ends says
/// nothing of the curve.
struct Line {
    from: Point3,
    along: Vec3,
    length: f64,
    stray: f64,
}

impl Line {
    /// `None` for a curve whose ends are one point: it covers nothing here.
    fn of(c: &NurbsCurve<3>) -> Option<Self> {
        let over = c.domain();
        let from = at(c.point(over.min(), Approach::Above).ok()?);
        let to = at(c.point(over.max(), Approach::Below).ok()?);
        let along = *(to - from).normalized()?;
        let stray = c.points().iter().map(|&p| off(at(p), from, along));
        Some(Self {
            from,
            along,
            length: (to - from).length(),
            stray: stray.fold(0.0, f64::max),
        })
    }

    /// How far along the segment's line `q` is.
    fn station(&self, q: Point3) -> f64 {
        (q - self.from).dot(self.along)
    }

    /// The distance of `q` from the segment.
    fn away(&self, q: Point3) -> f64 {
        let s = self.station(q).clamp(0.0, self.length);
        (q - (self.from + self.along * s)).length()
    }

    /// The shares of the way from `p` to `q`, within `over`, proved within `room` of the segment. The
    /// distance from a segment is convex: between two places it is at most their own two, mixed. The
    /// places are the ends of `over` and those beside the segment's own ends, where the distance turns.
    fn covers(&self, [p, q]: [Point3; 2], over: [f64; 2], room: f64) -> Option<[f64; 2]> {
        let (sp, sq) = (self.station(p), self.station(q));
        let mut turns = [0.0, self.length].map(|s| {
            let l = (s - sp) / (sq - sp);
            if l.is_finite() {
                l.clamp(over[0], over[1])
            } else {
                over[0]
            }
        });
        turns.sort_by(f64::total_cmp);
        let places =
            [over[0], turns[0], turns[1], over[1]].map(|l| (l, self.away(between(p, q, l))));
        let mut held: Option<[f64; 2]> = None;
        for w in places.windows(2) {
            let &[(a, da), (b, db)] = w else { continue };
            // the share of the way from the near place to the far one
            let part = |near: f64, far: f64| (room - near) / (far - near) * (1.0 - REL_SLACK);
            let [lo, hi] = match (da <= room, db <= room) {
                (true, true) => [a, b],
                (true, false) => [a, a + (b - a) * part(da, db)],
                (false, true) => [b - (b - a) * part(db, da), b],
                (false, false) => continue,
            };
            held = Some(held.map_or([lo, hi], |[l, h]| [l.min(lo), h.max(hi)]));
        }
        held
    }
}

/// The wall between two rows next to each other, and what is asked of it.
struct Strip<'a> {
    rows: [&'a Row<'a>; 2],
    /// The rows as stored.
    nets: [&'a NurbsCurve<3>; 2],
    /// How much of it the extent keeps ([`kept`]).
    kept: [f64; 2],
    plane: &'a Plane,
    pe: &'a Extent2d,
    tol: f64,
    lines: &'a [Line],
}

impl Strip<'_> {
    /// A place of a piece that stays open, the generators halved.
    fn open(&self, u: [f64; 2]) -> Option<Point3> {
        let place = |([a, b], l): ([f64; 2], f64)| {
            let [p, q] = self.rows.map(|r| r.curve.point(0.5 * (a + b)));
            between(p, q, l)
        };
        let mut left = self.parted(u);
        for _ in 0..HALVINGS {
            let open: Vec<([f64; 2], f64)> = left
                .iter()
                .filter_map(|&x| Some((x, self.may_meet(x)?)))
                .collect();
            let first = *open.first()?;
            if open.len() > PIECES {
                return Some(place(first));
            }
            left = open
                .into_iter()
                .flat_map(|([a, b], _)| {
                    let m = 0.5 * (a + b);
                    [[a, m], [m, b]]
                })
                .collect();
        }
        left.iter()
            .find_map(|&x| Some(place((x, self.may_meet(x)?))))
    }

    /// What of `u` is left to ask about once the rounding beside each strip's end is taken out: the
    /// stretch from a knot over which both rows are within the rounding of the coordinates ([`level`]),
    /// where the span on the knot's other side is in the plane as stored on both and the ruling at the
    /// knot is a curve's all along. The wall between the rows is within that rounding there too, so
    /// the contact is the strip's end (PF7486). A wall turned in space needs it: its heights beside the
    /// knot, cubic in the way from it, are under the rounding for ten tolerances.
    ///
    /// Past that stretch nothing is taken for granted: one row may leave and come back while the other
    /// is still within the rounding, so where each ends up says nothing of the wall between them, and
    /// the rest is asked as any other piece ([`Self::may_meet`]). A row within the rounding over the
    /// whole next span is a strip of its own, and nothing is taken out; nor is anything where `u` runs
    /// past the net's domain, whose spans alone are read. The stretch's end is rounded toward the knot:
    /// where no number stands between the knot and it, as in a span one step of a double wide,
    /// nothing is taken out. The knot and the span in the plane are
    /// the net's, whether the extents keep them or not: extents drawn in by a tolerance stop
    /// short of the knot, and the curve on them is still within the tolerance of its ruling.
    // perf: a few heights a knot of the wall; a wall with no span in the plane reads two spans at each.
    fn parted(&self, [u0, u1]: [f64; 2]) -> Vec<[f64; 2]> {
        let dom = self.nets[0].domain();
        let mut left = vec![[u0, u1]];
        if !(dom.min() <= u0 && u1 <= dom.max()) {
            return left;
        }
        let mut knots = self.nets[0].knots().to_vec();
        knots.dedup();
        let held = |k: f64| {
            let [p, q] = self.rows.map(|r| r.curve.point(k));
            let reach = REL_SLACK * p.to_vec().length().max(q.to_vec().length());
            self.cut(p, q, reach)
                .is_some_and(|over| self.beside([p, q], over, reach).is_empty())
        };
        let at = (*self.plane.frame().z(), self.plane.frame().origin());
        let both = |flat: [f64; 2], next: [f64; 2]| {
            let [a, b] = self.nets.map(|c| level(c, at, self.tol, [flat, next]));
            Some(a?.min(b?))
        };
        for w in knots.windows(3) {
            let &[a, k, b] = w else { continue };
            // `l` of the way from the knot to `end`, enclosed.
            let part =
                |end: f64, l: f64| Ivl::from(k) + (Ivl::from(end) - Ivl::from(k)) * Ivl::from(l);
            let up = both([a, k], [k, b]).map(|l| [k, part(b, l).lo]);
            let down = both([k, b], [a, k]).map(|l| [part(a, l).hi, k]);
            for [lo, hi] in [up, down].into_iter().flatten() {
                if lo >= hi || hi <= u0 || lo >= u1 || !held(k) {
                    continue;
                }
                left = left
                    .into_iter()
                    .flat_map(|[a, b]| [[a, b.min(lo)], [a.max(hi), b]])
                    .filter(|[a, b]| a < b)
                    .collect();
            }
        }
        left
    }

    /// The middle, 0 to 1 between the rows, of a stretch of the strip over `x` that may be on the plane
    /// where the extents keep it, beside the curves; `None` where there is none.
    fn may_meet(&self, x: [f64; 2]) -> Option<f64> {
        let m = 0.5 * (x[0] + x[1]);
        let [p, q] = self.rows.map(|r| r.curve.point(m));
        let [rp, rq] = self.rows.map(|r| r.reach(x));
        let size = p.to_vec().length().max(q.to_vec().length());
        let reach = rp.max(rq) + REL_SLACK * size;
        let beside = self.beside([p, q], self.cut(p, q, reach)?, reach);
        let &[from, to] = beside.first()?;
        let [Some(h), Some(k)] = self.rows.map(|r| r.fine.over(x)) else {
            return Some(0.5 * (from + to));
        };
        let height = |l: f64| {
            if l == 0.0 {
                h
            } else if l == 1.0 {
                k
            } else {
                let l = Ivl::from(l);
                h * (Ivl::from(1.0) - l) + k * l
            }
        };
        beside.into_iter().find_map(|[from, to]| {
            let all = height(from).hull(height(to));
            (!(all.lo > 0.0 || all.hi < 0.0)).then_some(0.5 * (from + to))
        })
    }

    /// How much of the strip within `reach` of the ruling from `p` to `q` the extents may keep; `None`
    /// where nothing.
    fn cut(&self, p: Point3, q: Point3, reach: f64) -> Option<[f64; 2]> {
        let f = self.plane.frame();
        let uv = |p: Point3| {
            let d = p - f.origin();
            Point2::new(d.dot(*f.x()), d.dot(*f.y()))
        };
        let (lo, hi) = (self.pe.min(), self.pe.max());
        let grown = Extent2d::from_corners(
            Point2::new(lo.x - reach, lo.y - reach),
            Point2::new(hi.x + reach, hi.y + reach),
        );
        let (a, b) = (uv(p), uv(q));
        match grown {
            Some(e) => clip_line(a, b - a, self.kept, &e, self.tol),
            None => Some(self.kept),
        }
    }

    /// What of `over` of the strip within `reach` of the ruling from `p` to `q` is not proved within
    /// the tolerance of a curve, in order.
    fn beside(&self, ruling: [Point3; 2], over: [f64; 2], reach: f64) -> Vec<[f64; 2]> {
        let mut left = vec![over];
        for l in self.lines {
            let room = (self.tol - l.stray - reach) * (1.0 - REL_SLACK);
            let Some([lo, hi]) = l.covers(ruling, over, room) else {
                continue;
            };
            left = left
                .into_iter()
                .flat_map(|[a, b]| {
                    let before = (a < lo).then_some([a, b.min(lo)]);
                    let after = (hi < b).then_some([a.max(hi), b]);
                    before.into_iter().chain(after)
                })
                .collect();
        }
        left
    }
}
