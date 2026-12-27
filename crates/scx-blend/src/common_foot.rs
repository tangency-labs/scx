// Written for solidcorex. Apache-2.0.
//! The common point of a round and its two end faces where one of the three has no implicit
//! form (row `PF9673`: the crease two rounds of a waisted bore meet along, a sampled mitre a
//! recorded distance from both).
//!
//! The solve is Newton's on the three tangent planes ([`common_foot`]). It starts at the
//! crossing of the round with the edge, and nothing holds it to the root beside that start: at a
//! graze a step can pass the nearer root and settle on one farther along the crease. So what it
//! settles on is taken only where three things are proved, each in intervals:
//!
//! - it lies within a thousandth of the tolerance of each surface ([`gap`]), read from local
//!   differences, for two world points far out are rounded too coarsely to be subtracted;
//! - no surface comes into the ball round the start through the answer but by the part that runs
//!   on from its foot ([`Part::only`]);
//! - on those parts the three have at most one common point in that ball ([`alone`]).
//!
//! That is at most one: that an exact common point exists, and how near the answer is to it, is
//! not said. Where the round meets the crease at a sine `s` it could be the gaps over `s` away.

use scx_num::budget::{Budget, Stop};

use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::closure::{closed_exactly, ends_within};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_ssi::general::Implicit;
use scx_surface::Surface;

use crate::foot::{Footless, on_surface};

/// The most steps [`common_foot`] takes: each squares what is left of a crossing no more than a
/// zone off.
const STEPS: usize = 12;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The common point of the round and its two end faces `[round, f0, f1]` near `p`: from `p`, the
/// crossing of the three tangent planes at its feet, again until it stands. `None` where
///
/// - a foot or a normal is not read, or the steps do not settle;
/// - the point is not proved within a thousandth of `tol` of all three (a foot on a net's side
///   can be far off with nothing of it along the normal);
/// - it is farther along the crease than an edge `off` the faces can have put the crossing:
///   twice `off` over the sine the crease meets the round at (so also where the faces are
///   tangent and have no crease there);
/// - another common point is not excluded as near to `p`: on the parts round the feet
///   ([`alone`]), or where a surface comes back ([`Part::only`]).
pub(crate) fn common_foot(
    surfaces: [&Surface; 3],
    p: Point3,
    (off, tol): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, Footless> {
    let mut x = p;
    let mut last = f64::INFINITY;
    let mut first = None;
    for _ in 0..STEPS {
        // (a spent budget is the caller's to answer)
        budget.charge(1).map_err(Footless::Exhausted)?;
        let mut feet = [Foot::default(); 3];
        for (s, foot) in surfaces.iter().zip(&mut feet) {
            let within = match s {
                Surface::Nurbs(net) => Some(net.domain()),
                _ => None,
            };
            let found = s.invert(x, None, within.as_ref(), budget, stop);
            let Some(found) = on_surface(found)? else {
                return Ok(None);
            };
            let at = found.into_foot().at;
            let Some(normal) = s.normal(at, ABOVE) else {
                return Ok(None);
            };
            *foot = Foot {
                at,
                normal: normal.as_vec(),
                gap: match gap(s, at, normal.as_vec(), x, 1e-3 * tol) {
                    Some(g) => g,
                    None => return Ok(None),
                },
            };
        }
        let start = *first.get_or_insert(feet);
        let [round, f0, f1] = feet.map(|f| f.normal);
        let [g, g0, g1] = feet.map(|f| f.gap.along);
        let crease = f0.cross(f1);
        let step = (crease * g + f1.cross(round) * g0 + round.cross(f0) * g1) / round.dot(crease);
        let size = step.length();
        if !size.is_finite() {
            return Ok(None);
        }
        let on_all = feet.iter().all(|f| f.gap.off <= 1e-3 * tol);
        // settled on all three (far off, a step under the zero there can leave it well off them),
        // or no nearer than the feet are read to
        if (on_all && size <= crate::geom::zero_at(x)) || size >= 0.5 * last {
            let sine = round.dot(crease).abs() / crease.length();
            let near = (x - p).length() * sine <= 2.0 * off;
            if !(on_all && near) {
                return Ok(None);
            }
            let taken = x == p || alone(surfaces, (p, start), (x, feet), budget, stop)?;
            return Ok(taken.then_some(x));
        }
        last = size;
        x += step;
    }
    Ok(None)
}

/// How a surface lies from a point, enclosed from local differences ([`gap`]).
#[derive(Clone, Copy, Default)]
struct Gap {
    /// About how far from the point the surface is along the foot's normal: what a step goes by.
    along: f64,
    /// The most the surface is off the point: a point of it is no farther.
    off: f64,
}

/// How `s` lies from `x`, whose foot on it is at `at` with the normal `normal`; `near` is how far
/// off the answer is asked about. `None` where that is not enclosed.
///
/// - A kind with an equation `f` ([`Implicit`]), in coordinates about its own origin: with
///   `|grad f| >= g` in the box `near` round `x`, the way up or down the gradient from `x` meets
///   `f = 0` within `|f| / g` while that is under `near`, and the kind's own surface lies within
///   [`Implicit::shift`] of it. Past `near` the bound is infinite and only the step is read.
/// - A net (a blend's face is one) by its points less `x`, each difference enclosed.
/// - Any other by its own box at `at`, less `x`: too wide to be on anything far out.
fn gap(s: &Surface, at: Point2, normal: Vec3, x: Point3, near: f64) -> Option<Gap> {
    let here = x.map(Ivl::from);
    if let Some(form) = Implicit::of(s) {
        let value = form.value(Vec3::new(here.x, here.y, here.z));
        let wide = Ivl::new(-near, near);
        let grad = form.grad(Vec3::new(here.x + wide, here.y + wide, here.z + wide));
        let least = grad.norm().lo;
        let up = Vec3::new(grad.x.mid(), grad.y.mid(), grad.z.mid());
        let along = -value.mid() / up.dot(normal);
        if !along.is_finite() {
            return None;
        }
        let at_most = Extent3d::from_point(x)
            .map(|b| form.shift(form.reach(&b) + near))
            .map(|shift| ((Ivl::from(value.mag()) / Ivl::from(least)) + Ivl::from(shift)).hi);
        let off = at_most
            .filter(|o| least > 0.0 && *o <= near)
            .unwrap_or(f64::INFINITY);
        return Some(Gap { along, off });
    }
    let exact = s.exact();
    let away = if let Surface::Nurbs(net) = &*exact {
        let spot = [Ivl::from(at.x), Ivl::from(at.y)];
        let [x, y, z] = net
            .partials_over_copies::<0>(spot, About::Point([x.x, x.y, x.z]))
            .ok()?
            .point();
        Vec3::new(x, y, z)
    } else {
        let b = s.box_over(Extent2d::from_point(at)?)?;
        Vec3::new(
            Ivl::new(b.x_min(), b.x_max()) - here.x,
            Ivl::new(b.y_min(), b.y_max()) - here.y,
            Ivl::new(b.z_min(), b.z_max()) - here.z,
        )
    };
    let off = norm3_upper([away.x.mag(), away.y.mag(), away.z.mag()]);
    let along = Vec3::new(away.x.mid(), away.y.mid(), away.z.mid()).dot(normal);
    along.is_finite().then_some(Gap { along, off })
}

/// A surface's foot of a point: its parameters, the normal there, and how the surface lies from
/// the point.
#[derive(Clone, Copy)]
struct Foot {
    at: Point2,
    normal: Vec3,
    gap: Gap,
}

impl Default for Foot {
    fn default() -> Self {
        Self {
            at: Point2::new(0.0, 0.0),
            normal: Vec3::new(0.0, 0.0, 0.0),
            gap: Gap::default(),
        }
    }
}

/// Whether the three surfaces have at most one common point as near to `p` (its feet `start`) as
/// `x` is (its feet `feet`).
///
/// In that ball each surface is the one part that runs on from the feet ([`Part::only`]). On
/// that part ([`Part::round`]) a chord `w`
/// between two of its points leaves the plane square to the normal `n_i` at `x`'s foot by no more
/// than `s_i |w|`. Two common points would be such a chord of all three at once, and
/// `w = sum (n_i . w) (n_j x n_k) / det` then gives `|w| <= sum s_i |n_j x n_k| / |det| |w|`: none
/// where that factor is under 1. In intervals throughout, so it is proved, not sampled.
fn alone(
    surfaces: [&Surface; 3],
    (p, start): (Point3, [Foot; 3]),
    (x, feet): (Point3, [Foot; 3]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Footless> {
    let lift = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let way = |a: Point3, b: Point3| {
        norm3_upper([
            Ivl::difference(a.x, b.x).mag(),
            Ivl::difference(a.y, b.y).mag(),
            Ivl::difference(a.z, b.z).mag(),
        ])
    };
    let travel = way(x, p);
    let n = feet.map(|f| lift(f.normal));
    let [round, f0, f1] = n;
    let det = round.dot(f0.cross(f1));
    let faces = [f0.cross(f1), f1.cross(round), round.cross(f0)];
    let mut all = Ivl::from(0.0);
    for (((s, from), foot), across) in surfaces.iter().zip(start).zip(feet).zip(faces) {
        // from `x`'s foot to anything in the ball round `p` through `x`, and to `p`'s own foot
        let reach = [foot.gap.off, travel, travel, way(s.point(from.at), p)]
            .into_iter()
            .fold(Ivl::from(0.0), |a, b| a + Ivl::from(b))
            .hi;
        let Some(part) = Part::round(s, foot, from.at, reach) else {
            return Ok(false);
        };
        if !part.only(s, foot, (p, travel), budget, stop)? {
            return Ok(false);
        }
        all = all
            + Ivl::from(part.lean)
                * Ivl::from(norm3_upper([
                    across.x.mag(),
                    across.y.mag(),
                    across.z.mag(),
                ]));
    }
    Ok(all.hi < det.mig())
}

/// A surface's part round a foot.
struct Part {
    /// How far a chord between two points of the part can lean out of the plane square to the
    /// foot's normal, as a share of its length.
    lean: f64,
    /// The parameter box that holds the part.
    over: Extent2d,
}

/// The most boxes [`Part::only`] looks at on one surface: the ones left narrow by halves towards
/// the part, some thirty deep on a net a part is a thousand-millionth of.
const BOXES: usize = 4096;

impl Part {
    /// The part of `s` that runs on from `foot` inside the ball of radius `reach` round it.
    /// `None` where that part is not enclosed: the partials are not (an
    /// offset's, a sweep's), they turn too much over the box, the box runs over a side a net
    /// closes at, or the foot or `other_foot`, of another point in the ball, is not in it.
    ///
    /// In the box `|d_k| <= h_k` round the foot, a chord is `w = J d` with `J` in the partials'
    /// enclosure (the mean value, over a box, so convex). With `t_k` the vectors dual to the
    /// partials at the foot and `D = max |d_k| / h_k`, `t_k . w` is `d_k` up to `q h_k D`, so
    /// `D (1 - q) <= max |t_k| / h_k |w|`. The box is made so that a chord from the foot to its
    /// border is longer than `reach`: what lies in the ball beyond the border, on this part,
    /// would have to cross it. A net's own sides end the part, so the box is cut there; so does
    /// the cut of a net that repeats, where it is not proved to run over it ([`runs_over`]): the
    /// strip past the cut is then looked at as the rest of the net is ([`Part::only`]).
    fn round(s: &Surface, foot: Foot, other_foot: Point2, reach: f64) -> Option<Self> {
        // (a blend's face is its net)
        let s = &*s.exact();
        let jet = s.jet::<1>(foot.at, ABOVE);
        let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
        let (uu, uv, vv) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = uu * vv - uv * uv;
        let dual = [(su * vv - sv * uv) / det, (sv * uu - su * uv) / det];
        let lift = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
        let long = dual.map(|t| norm3_upper([t.x, t.y, t.z]));
        let mid = [foot.at.x, foot.at.y];
        // (never under what a parameter there resolves)
        let mut h = [0.0; 2];
        for ((h, t), m) in h.iter_mut().zip(long).zip(mid) {
            *h = (4.0 * t * reach).max(1e-12 * (1.0 + m.abs()));
        }
        if !h.iter().all(|h| h.is_finite()) {
            return None;
        }
        let mut lo = [mid[0] - h[0], mid[1] - h[1]];
        let mut hi = [mid[0] + h[0], mid[1] + h[1]];
        // the foot's own turn of a direction that repeats
        let domain = s.domain();
        let near = |d: ParamDomain, t: f64, m: f64| {
            d.period().map_or(t, |p| t + p * ((m - t) / p).round())
        };
        let other = [
            near(domain.u, other_foot.x, mid[0]),
            near(domain.v, other_foot.y, mid[1]),
        ];
        if let Surface::Nurbs(net) = s {
            let whole = net.domain();
            let ends = [
                (domain.u, ParamAxis::U, whole.x_interval()),
                (domain.v, ParamAxis::V, whole.y_interval()),
            ];
            for ((lo, hi), (d, axis, end)) in lo.iter_mut().zip(&mut hi).zip(ends) {
                if runs_over(net, axis) || (*lo >= end.min() && *hi <= end.max()) {
                    continue;
                }
                // a foot at the far end of a net that repeats is read at the near one
                let read_there = [foot.at, other_foot].map(|at| match axis {
                    ParamAxis::U => at.x < end.max(),
                    ParamAxis::V => at.y < end.max(),
                });
                if match d.period() {
                    Some(_) => read_there != [true; 2],
                    None => ends_within(net, axis, reach),
                } {
                    return None;
                }
                (*lo, *hi) = (lo.max(end.min()), hi.min(end.max()));
            }
        }
        let inside = [mid, other]
            .iter()
            .all(|at| (lo.iter().zip(&hi).zip(at)).all(|((lo, hi), t)| lo <= t && t <= hi));
        if !inside {
            return None;
        }
        let over = Extent2d::from_bounds(lo[0], lo[1], hi[0], hi[1])?;
        let j = s.swept_jet_over(over)?;
        let partials = [j.su, j.sv];
        // the most a row of `t_k . J - 1` in the box's own units adds up to
        let mut q = 0.0_f64;
        for ((k, t), hk) in dual.into_iter().enumerate().zip(h) {
            let mut row = Ivl::from(0.0);
            for ((i, d), hi) in partials.into_iter().enumerate().zip(h) {
                let kept = lift(t).dot(d) - Ivl::from(if i == k { 1.0 } else { 0.0 });
                row = row + Ivl::from(kept.mag()) * Ivl::from(hi);
            }
            q = q.max((row / Ivl::from(hk)).hi);
        }
        // `D <= 1/4 / (1 - q)` in the ball: under 1, so short of the border
        if q > 0.5 {
            return None;
        }
        let most = (Ivl::from(long[0]) / Ivl::from(h[0]))
            .hi
            .max((Ivl::from(long[1]) / Ivl::from(h[1])).hi);
        let n = lift(foot.normal);
        let lean = (partials.into_iter().zip(h)).fold(Ivl::from(0.0), |a, (d, h)| {
            a + Ivl::from(n.dot(d).mag()) * Ivl::from(h)
        });
        Some(Self {
            lean: (lean * Ivl::from(most) / (Ivl::from(1.0) - Ivl::from(q))).hi,
            over,
        })
    }

    /// Whether all `s` has within `travel` of `p` is this part, the one round `foot`: false where
    /// it comes back into that ball by other parameters, and in doubt.
    ///
    /// A plane never does. A cylinder, a cone, a sphere and a torus do only once the ball is as
    /// wide as the surface is round there, which a quarter of its least radius stays well under.
    /// Any other surface's parameters beside the part's box are cut into boxes, each proved
    /// farther than `travel` or halved.
    fn only(
        &self,
        s: &Surface,
        foot: Foot,
        (p, travel): (Point3, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Footless> {
        let round = match s {
            Surface::Plane(_) => return Ok(true),
            Surface::Cylinder(c) => c.radius().mm(),
            Surface::Sphere(c) => c.radius().mm(),
            Surface::Torus(t) => t.minor().mm().min(t.major().mm() - t.minor().mm()),
            // the way to the axis along the normal is longer than the way straight there
            Surface::Cone(c) => {
                let slope = c.slope_along_z();
                let from = s.point(foot.at) - c.frame().origin();
                let up = from.dot(c.frame().z().into());
                (c.radius().mm() + slope * up).abs() / (1.0 + slope * slope).sqrt()
            }
            _ => {
                return self.nothing_beside(s, foot, (p, travel), budget, stop);
            }
        };
        Ok(4.0 * (travel + foot.gap.off) < round)
    }

    /// [`Part::only`] by the parameters: every one of `s` outside the part's box is proved
    /// farther than `travel` from `p`.
    fn nothing_beside(
        &self,
        s: &Surface,
        foot: Foot,
        (p, travel): (Point3, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Footless> {
        let s = &*s.exact();
        // all of a direction, a repeating one as the turn about the foot, or from cut to cut
        // where the part ends at the cut
        let all = |d: ParamDomain, axis: ParamAxis, at: f64| match (d, s) {
            (ParamDomain::Bounded(e), _) => Some([e.min(), e.max()]),
            (_, Surface::Nurbs(net)) if !runs_over(net, axis) => {
                let (from, to) = net.knot_vector(axis).ends();
                Some([from, to])
            }
            _ => d.period().map(|t| [at - 0.5 * t, at + 0.5 * t]),
        };
        let domain = s.domain();
        let (Some([u0, u1]), Some([v0, v1])) = (
            all(domain.u, ParamAxis::U, foot.at.x),
            all(domain.v, ParamAxis::V, foot.at.y),
        ) else {
            return Ok(false);
        };
        let (lo, hi) = (self.over.min(), self.over.max());
        // the four boxes beside the part's
        let mut left: Vec<[f64; 4]> = [
            [u0, lo.x, v0, v1],
            [hi.x, u1, v0, v1],
            [lo.x, hi.x, v0, lo.y],
            [lo.x, hi.x, hi.y, v1],
        ]
        .into_iter()
        .filter(|[a, b, c, d]| a < b && c < d)
        .collect();
        let [part_u, part_v] = [hi.x - lo.x, hi.y - lo.y];
        for _ in 0..BOXES {
            let Some([a, b, c, d]) = left.pop() else {
                return Ok(true);
            };
            budget.charge(1).map_err(Footless::Exhausted)?;
            stop.check().map_err(|_| Footless::Stopped)?;
            let Some(held) = Extent2d::from_bounds(a, c, b, d).and_then(|uv| s.box_over(uv)) else {
                return Ok(false);
            };
            if farther(&held, p, travel) {
                continue;
            }
            // halved across the direction that is longer, each by the part's own size
            let along_u = (b - a) / part_u >= (d - c) / part_v;
            let (at, ends) = if along_u {
                (0.5 * (a + b), [a, b])
            } else {
                (0.5 * (c + d), [c, d])
            };
            let [first, last] = ends;
            if !(first < at && at < last) {
                return Ok(false);
            }
            left.extend(if along_u {
                [[a, at, c, d], [at, b, c, d]]
            } else {
                [[a, b, c, at], [a, b, at, d]]
            });
        }
        Ok(false)
    }
}

/// Whether `net` is proved to run on over the ends of `axis` without a step: it repeats there
/// and its end rows are one, to the bit. A period alone allows ends a rounding or more apart
/// ([`NurbsSurface::cut_gap`]), and no partial counts that step.
fn runs_over(net: &NurbsSurface<3>, axis: ParamAxis) -> bool {
    net.period(axis).is_some() && closed_exactly(net, axis).is_some()
}

/// Whether all of `held` is proved farther than `d` from `p`.
fn farther(held: &Extent3d, p: Point3, d: f64) -> bool {
    let apart = |lo: f64, hi: f64, x: f64| {
        let below = Ivl::difference(lo, x).lo;
        let above = Ivl::difference(x, hi).lo;
        Ivl::from(below.max(above).max(0.0)).square()
    };
    let squared = apart(held.x_min(), held.x_max(), p.x)
        + apart(held.y_min(), held.y_max(), p.y)
        + apart(held.z_min(), held.z_max(), p.z);
    squared.lo > Ivl::from(d).square().hi
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::Frame;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::Plane;

    const TOL: f64 = 5e-6;
    const OFF: f64 = 4e-6;

    fn plane(at: [f64; 3], normal: Vec3) -> Surface {
        let [x, y, z] = at;
        let other = Vec3::new(normal.y, normal.z, normal.x);
        Surface::Plane(Plane::new(
            Frame::new(Point3::new(x, y, z), normal, other).unwrap(),
        ))
    }

    /// The clamped net, linear in `v`, of `rows`: each a point at `v = 0` and one at `v = 1`.
    fn net(rows: &[[[f64; 3]; 2]], [from, to]: [f64; 2]) -> Surface {
        let n = rows.len() - 1;
        let u = KnotVector::new(n, [vec![from; n + 1], vec![to; n + 1]].concat()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = Net::new(rows.len(), 2, rows.concat()).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(u, v, points, None).unwrap(),
        ))
    }

    fn solve(surfaces: [&Surface; 3], p: Point3) -> Option<Point3> {
        common_foot(
            surfaces,
            p,
            (OFF, TOL),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// `(a t, y, d (1 - 2t/3) (1 - t^2))` over `-2 <= t <= 2`, `-1 <= y <= 1`: the graph of
    /// review 1320E, its cubic's control heights by blossoming. It meets the line `y = z = 0` at
    /// `t = -1`, `1` and `1.5`.
    fn graph(a: f64, d: f64) -> Surface {
        // the blossom of 1 - 2t/3 - t^2 + 2t^3/3
        let height = |r: f64, s: f64, t: f64| {
            1.0 - 2.0 * (r + s + t) / 9.0 - (r * s + s * t + t * r) / 3.0 + 2.0 * r * s * t / 3.0
        };
        let rows = [
            [-2.0, -2.0, -2.0],
            [-2.0, -2.0, 2.0],
            [-2.0, 2.0, 2.0],
            [2.0; 3],
        ]
        .map(|[r, s, t]| {
            let (x, z) = (a * (r + s + t) / 3.0, d * height(r, s, t));
            [[x, -1.0, z], [x, 1.0, z]]
        });
        net(&rows, [-2.0, 2.0])
    }

    /// Review 1320E: from `t = 0` the first tangent plane lands on `t = 1.5`, past the nearer
    /// roots at `-1` and `1`, on all three surfaces and within what the edge's record admits. It
    /// is not taken. From beside the root at `1`, that root is.
    #[test]
    fn a_root_past_a_nearer_one_is_not_taken() {
        let d = 3e-6;
        let faces = [
            plane([0.0; 3], Vec3::new(0.0, 1.0, 0.0)),
            plane([0.0; 3], Vec3::new(0.0, 0.0, 1.0)),
        ];
        for a in [0.001, 0.01, 0.1] {
            let round = graph(a, d);
            let at = round.point(Point2::new(1.0, 0.5));
            assert!((at - Point3::new(a, 0.0, 0.0)).length() < 1e-15, "{at:?}");
            let on = [&round, &faces[0], &faces[1]];
            assert_eq!(solve(on, Point3::new(0.0, 0.0, d)), None, "{a}");
            let near = solve(on, Point3::new(1.002 * a, 0.0, 0.0)).unwrap();
            assert!((near.x - a).abs() < 1e-3 * a, "{a}: {near:?}");
        }
    }

    /// The net's side stands 0.01 short of the crossing: what is left lies across its normal, so
    /// the steps end there, a hundredth off it. Not taken, at home or 2^35 along `x`, where a step
    /// of 0.034 already counts as none. A net that reaches the crossing gives it at both.
    #[test]
    fn a_crossing_past_a_nets_side_is_not_taken() {
        for x in [0.0, 34_359_738_368.0] {
            let faces = [
                plane([x, 0.0, 0.0], Vec3::new(0.0, 1.0, 0.0)),
                plane([x, 0.0, 0.0], Vec3::new(0.0, 0.0, 1.0)),
            ];
            let wall = |from: f64| {
                net(
                    &[
                        [[x, from, -1.0], [x, from, 1.0]],
                        [[x, 1.0, -1.0], [x, 1.0, 1.0]],
                    ],
                    [0.0, 1.0],
                )
            };
            let p = Point3::new(x, 1e-6, 1e-6);
            let (short, whole) = (wall(0.01), wall(-1.0));
            assert_eq!(solve([&short, &faces[0], &faces[1]], p), None, "{x}");
            let got = solve([&whole, &faces[0], &faces[1]], p).unwrap();
            assert!((got - Point3::new(x, 0.0, 0.0)).length() < 5e-9, "{got:?}");
        }
    }

    /// A round of radius 1 as its net across a crease that leans 0.17 to it, `off` from the
    /// start: the case of `PF9673`, its one crossing taken.
    #[test]
    fn a_crossing_with_nothing_near_it_is_taken() {
        let (s, c) = (0.17_f64, (1.0 - 0.17_f64 * 0.17).sqrt());
        let round = net(
            &[
                [[-1.0, -1.0, 0.5], [-1.0, 1.0, 0.5]],
                [[0.0, -1.0, -0.5], [0.0, 1.0, -0.5]],
                [[1.0, -1.0, 0.5], [1.0, 1.0, 0.5]],
            ],
            [0.0, 1.0],
        );
        let faces = [
            plane([0.0; 3], Vec3::new(0.0, 1.0, 0.0)),
            plane([0.0; 3], Vec3::new(-s, 0.0, c)),
        ];
        let p = Point3::new(1e-5 * c, 0.0, 1e-5 * s + 1e-6);
        let got = solve([&round, &faces[0], &faces[1]], p).unwrap();
        assert!(
            (got - Point3::new(0.0, 0.0, 0.0)).length() < 1e-12,
            "{got:?}"
        );
    }

    /// Review 1324V: a net along `y` whose section folds back, so that its last strip meets the
    /// crease at 0.01 where its first, the one the steps run on, meets it at 0.1. Neither is
    /// taken. With the fold left out the first strip's is.
    #[test]
    fn a_crossing_is_not_taken_where_a_net_comes_back_nearer() {
        let section = [
            [-1.0, 33e-6],
            [1.0, -27e-6],
            [1.0, -0.01],
            [0.01, -0.01],
            [0.01, 1e-6],
        ];
        let net = |rows: &[[f64; 2]]| {
            let n = rows.len() - 1;
            let mut knots = vec![0.0];
            knots.extend((0..=n).map(|k| f64::from(u8::try_from(k).unwrap())));
            knots.push(*knots.last().unwrap());
            let points = rows
                .iter()
                .flat_map(|[x, z]| [[*x, -1.0, *z], [*x, 1.0, *z]])
                .collect();
            Surface::Nurbs(std::sync::Arc::new(
                NurbsSurface::new(
                    KnotVector::new(1, knots).unwrap(),
                    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                    Net::new(rows.len(), 2, points).unwrap(),
                    None,
                )
                .unwrap(),
            ))
        };
        let faces = [
            plane([0.0; 3], Vec3::new(0.0, 1.0, 0.0)),
            plane([0.0; 3], Vec3::new(0.0, 0.0, 1.0)),
        ];
        let p = Point3::new(0.0, 0.0, 3e-6);
        let folded = net(&section);
        assert_eq!(solve([&folded, &faces[0], &faces[1]], p), None);
        let flat = net(&section[..2]);
        let got = solve([&flat, &faces[0], &faces[1]], p).unwrap();
        assert!((got.x - 0.1).abs() < 1e-9, "{got:?}");
    }

    /// Review 1327F: a net along `y` that repeats, whose two ends may stand a step apart at the
    /// cut. With a step of 3.3e-6 the strip before the cut meets the crease at -0.01, nearer than
    /// 0.1, so neither is taken, along either axis; with none, 0.1 is. So it is where the step is
    /// farther from the start than 0.1: the cut ends the part, and nothing past it is as near.
    #[test]
    fn a_crossing_is_not_taken_over_a_step_at_a_nets_cut() {
        let net = |rows: [[f64; 2]; 6], axis: ParamAxis| {
            let round = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]).unwrap();
            let straight = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = |[x, z]: [f64; 2], y: f64| [x, y, z];
            let made = match axis {
                ParamAxis::U => {
                    let points = (rows.iter())
                        .flat_map(|r| [at(*r, -1000.0), at(*r, 1000.0)])
                        .collect();
                    NurbsSurface::new(round, straight, Net::new(6, 2, points).unwrap(), None)
                }
                ParamAxis::V => {
                    let points = [-1000.0, 1000.0]
                        .iter()
                        .flat_map(|y| rows.map(|r| at(r, *y)))
                        .collect();
                    NurbsSurface::new(straight, round, Net::new(2, 6, points).unwrap(), None)
                }
            };
            Surface::Nurbs(std::sync::Arc::new(
                made.unwrap().with_stated_period(axis).unwrap(),
            ))
        };
        let faces = [
            plane([0.0; 3], Vec3::new(0.0, 1.0, 0.0)),
            plane([0.0; 3], Vec3::new(0.0, 0.0, 1.0)),
        ];
        // the first strip meets the crease at 0.1, starts at `cut` and is `long`; the last ends
        // there, `step` lower
        let rows = |long: f64, cut: f64, first: f64, step: f64| {
            [
                [cut, first],
                [cut + long, first - 3e-5 * long],
                [cut + long, -1.0],
                [cut - long, -1.0],
                [cut - long, first + 3e-5 * long - step],
                [cut, first - step],
            ]
        };
        for axis in [ParamAxis::U, ParamAxis::V] {
            let ask = |long: f64, cut: f64, first: f64, step: f64| {
                let round = net(rows(long, cut, first, step), axis);
                solve([&round, &faces[0], &faces[1]], Point3::new(0.0, 0.0, 3e-6))
            };
            assert_eq!(ask(1.0, -0.005, 3.15e-6, 3.3e-6), None);
            for (long, cut, first, step) in [(1.0, -0.005, 3.15e-6, 0.0), (3.0, -0.2, 9e-6, 3.3e-6)]
            {
                let got = ask(long, cut, first, step)
                    .unwrap_or_else(|| panic!("{axis:?} cut at {cut}: declined"));
                assert!((got.x - 0.1).abs() < 1e-9, "{axis:?} {cut}: {got:?}");
            }
        }
    }

    /// Review 1324V: a plane that leans 1e-5 crosses the others at `x = 0.1`, at `z = 0`, 2^32 and
    /// 2^35. Its distance is read about its own origin, so the steps are not ended short of it by
    /// what world points far up are rounded to, 1e-6 off it.
    #[test]
    fn a_crossing_far_off_is_on_all_three() {
        for h in [0.0, 4_294_967_296.0, 34_359_738_368.0] {
            let flat = plane([0.0, 0.0, h], Vec3::new(0.0, 0.0, 1.0));
            let wall = net(
                &[
                    [[-1.0, 0.0, h - 1.0], [-1.0, 0.0, h + 1.0]],
                    [[1.0, 0.0, h - 1.0], [1.0, 0.0, h + 1.0]],
                ],
                [0.0, 1.0],
            );
            let lean = plane([0.1, 0.0, h], Vec3::new(1e-5, 0.0, 1.0));
            let got = solve([&flat, &wall, &lean], Point3::new(0.0, 1e-6, h)).unwrap();
            assert!((got.x - 0.1).abs() < 1e-9, "{h}: {got:?}");
            assert!(got.y.abs() < 1e-9 && got.z == h, "{h}: {got:?}");
        }
    }

    /// A cone comes back into a ball near its apex and not where it is wide, whichever way its
    /// sense runs along its frame's z: 0.01 and 2 round at 0.99 below and 1 above its own origin.
    #[test]
    fn a_cone_near_its_apex_is_not_the_one_part() {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let half = core::f64::consts::FRAC_PI_4;
        let one = scx_num::units::Length::from_mm(1.0);
        let part = Part {
            lean: 0.0,
            over: Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
        };
        for sense in [
            scx_num::frame::Sense::Forward,
            scx_num::frame::Sense::Reversed,
        ] {
            let s = Surface::Cone(scx_surface::Cone::new(frame, one, half, sense).unwrap());
            let alone = |v: f64| {
                let foot = Foot {
                    at: Point2::new(0.0, v),
                    ..Foot::default()
                };
                let p = s.point(foot.at);
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                part.only(&s, foot, (p, 0.1), &mut budget, &stop).unwrap()
            };
            assert!(!alone(-0.99), "{sense:?}");
            assert!(alone(1.0), "{sense:?}");
        }
    }
}
