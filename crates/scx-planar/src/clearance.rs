// Written for solidcorex. Apache-2.0.
//! How far apart profiles are: the inradius of a loop or region (how far its sides can move
//! inwards before they meet), and whether regions are apart by a gap (PF5068, research 107
//! slice S1; SolidCraft's `cad_geom::profile` at 22d4cd3e4c).
//!
//! | SolidCraft at 22d4cd3e4c (`cad_geom::profile`) | here |
//! |---|---|
//! | `max_clearance` (grid search on polylines) | private `max_clearance`, whole; the answer owes [`Owed::InradiusGrid`] |
//! | `Loop2Geom::inradius`, `Region2Geom::inradius` (`f64`, 0 when degenerate) | [`Loop::inradius`], [`Region::inradius`] ([`Inradius`] with its basis; `None` where a polyline is not made) |
//! | `regions_apart(&[Region2], gap)` | [`regions_apart`] over checked regions: the holding test is [`Region::classify`] (exact) in place of even-odd on a 1e-3 polyline, and two polylines count as meeting within the gap plus an outward bound on how far each may stray from its curves (chords, rounded points and ends off their carriers), at least the pin's quarter gap each; every separation rounded outward |
//! | `APART_BUDGET`, the 10 000 region limit | [`APART_BUDGET`], [`MAX_APART_REGIONS`] (the pin's constants) |
//! | `segment_distance`, `Outline` | private `may_meet` (exact crossings, distances bounded below in intervals; unresolved counts as meeting), `Outline` |

use scx_num::cert::{Basis, Owed};
use scx_num::vector2d::{Point2, Vec2};

use core::cmp::Ordering;

use scx_num::certified::Verdict;
use scx_num::predicates::orient2d;

use crate::Segment;
use crate::cert::{IP, Iv, greater};
use crate::region::{Loop, Place, Region};

/// The inradius of a loop or region, with how it is known.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Inradius {
    /// The radius: the clearance of the best point the search reached, 0 when no grid
    /// point lies inside.
    pub radius: f64,
    /// `Basis::Sampled { owed: Owed::InradiusGrid }`: a grid search, not a bound.
    pub basis: Basis,
}

/// The largest distance from a point inside `loops` (even-odd) to their sides, by a grid
/// search over their box refined around the best point. Zero for an outline with no area.
/// The pin's `max_clearance`, whole: a 33 by 33 grid, then up to 60 rounds over the eight
/// neighbours, halving the step whenever none is better, down to 1e-9 of the box.
fn max_clearance(loops: &[Vec<Point2>]) -> f64 {
    const N: usize = 32;
    let sides: Vec<(Point2, Point2)> = loops
        .iter()
        .flat_map(|pl| {
            pl.iter()
                .copied()
                .zip(pl.iter().skip(1).chain(pl.first()).copied())
        })
        .filter(|(a, b)| a.distance(*b) > 0.0)
        .collect();
    let Some(&(first, _)) = sides.first() else {
        return 0.0;
    };
    let (lo, hi) = sides.iter().fold((first, first), |(lo, hi), (a, _)| {
        (
            Point2::new(lo.x.min(a.x), lo.y.min(a.y)),
            Point2::new(hi.x.max(a.x), hi.y.max(a.y)),
        )
    });
    let inside = |p: Point2| {
        let mut odd = false;
        for (a, b) in &sides {
            if (a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x) {
                odd = !odd;
            }
        }
        odd
    };
    let clearance = |p: Point2| -> f64 {
        if !inside(p) {
            return 0.0;
        }
        sides
            .iter()
            .map(|&(a, b)| scx_num::line::distance_to_segment_2d(p, a, b))
            .fold(f64::INFINITY, f64::min)
    };
    let size = hi - lo;
    let mut best = (0.0, lo.midpoint(hi));
    #[allow(clippy::cast_precision_loss, reason = "the grid is 33 by 33")]
    let nf = N as f64;
    for i in 0..=N {
        for j in 0..=N {
            #[allow(clippy::cast_precision_loss, reason = "the grid is 33 by 33")]
            let p = Point2::new(lo.x + size.x * i as f64 / nf, lo.y + size.y * j as f64 / nf);
            let c = clearance(p);
            if c > best.0 {
                best = (c, p);
            }
        }
    }
    let around = [
        (1.0, 0.0),
        (-1.0, 0.0),
        (0.0, 1.0),
        (0.0, -1.0),
        (1.0, 1.0),
        (1.0, -1.0),
        (-1.0, 1.0),
        (-1.0, -1.0),
    ];
    let mut step = size.x.max(size.y) / nf;
    for _ in 0..60 {
        if step < size.x.max(size.y) * 1e-9 {
            break;
        }
        match around
            .iter()
            .map(|(dx, dy)| best.1 + Vec2::new(dx * step, dy * step))
            .map(|p| (clearance(p), p))
            .max_by(|a, b| a.0.total_cmp(&b.0))
        {
            Some(n) if n.0 > best.0 => best = n,
            _ => step *= 0.5,
        }
    }
    best.0
}

fn sampled(radius: f64) -> Inradius {
    Inradius {
        radius,
        basis: Basis::Sampled {
            owed: Owed::InradiusGrid,
        },
    }
}

impl Loop {
    /// The radius of the largest circle inside it, to about `tol` (SolidCraft's
    /// `Loop2Geom::inradius`): [`Region::inradius`] of this loop alone. `None` where its
    /// polyline at `tol` is not made ([`Loop::polyline`]).
    #[must_use]
    pub fn inradius(&self, tol: f64) -> Option<Inradius> {
        Some(sampled(max_clearance(&[self.polyline(tol)?])))
    }
}

impl Region {
    /// The radius of the largest circle inside it, holes taken out: how far its sides can
    /// move inwards before they meet (a taper going in closes it there). Found on the loops'
    /// polylines at `tol` by a grid search refined round the best point (SolidCraft's
    /// `Region2Geom::inradius`); the answer is sampled ([`Owed::InradiusGrid`]). `None` where
    /// a loop's polyline is not made.
    #[must_use]
    pub fn inradius(&self, tol: f64) -> Option<Inradius> {
        let loops: Vec<Vec<Point2>> = core::iter::once(self.outer())
            .chain(self.holes())
            .map(|l| l.polyline(tol))
            .collect::<Option<_>>()?;
        Some(sampled(max_clearance(&loops)))
    }
}

/// Most boundary segment pairs [`regions_apart`] compares before it gives up and says no
/// (the pin's `APART_BUDGET`).
pub const APART_BUDGET: usize = 50_000_000;

/// Most regions [`regions_apart`] takes (the pin's limit); more are not proved apart.
pub const MAX_APART_REGIONS: usize = 10_000;

/// One region's outline for [`regions_apart`]: its loops as polylines, their box and a point
/// on its outer loop.
struct Outline {
    loops: Vec<Vec<Point2>>,
    /// How far its polylines may stray from its curves, an upper bound (`Segment::traced`).
    stray: f64,
    min: Point2,
    max: Point2,
    on: Point2,
}

/// Whether no two of `regions` meet or come within `gap` of each other: their boundaries are
/// farther apart than `gap` and none lies inside another (one inside another's hole is
/// apart). Tools made from them alike (extruded over one interval) are then apart too, and
/// can be cut as one. SolidCraft's `regions_apart`: the loops' polylines at a quarter of the
/// gap, compared pair by pair past a box sweep, two polylines closer than the gap plus how far
/// each may stray from its curves counting as meeting. The pin takes that stray as the quarter
/// gap; here it is at least that, and more where a polyline is proved to stray more: an outward
/// bound on its chords' bulge (an arc's floor of a millionth of its radius, a curve past the
/// 4096-step cap), on its points' rounding, and on its ends off their carriers (an ellipse
/// arc's end within the resolution of its ellipse, an arc's ends at unequal radii). Every
/// separation is decided for the exact values, rounding outward, and a pair of polyline
/// segments not proved farther apart than the reach counts as meeting. `false` when not
/// proved: a gap that is not finite and above 0, more than [`MAX_APART_REGIONS`] regions, more
/// than [`APART_BUDGET`] segment pairs, a segment with no stray bound, a distance not
/// resolved, or a holding test not decided.
#[must_use]
pub fn regions_apart(regions: &[Region], gap: f64) -> bool {
    if !(gap.is_finite() && gap > 0.0) || regions.len() > MAX_APART_REGIONS {
        return false;
    }
    let tol = gap / 4.0;
    let mut outlines = Vec::with_capacity(regions.len());
    for r in regions {
        // at least the pin's quarter gap
        let mut stray = tol;
        let mut loops = Vec::new();
        for l in core::iter::once(r.outer()).chain(r.holes()) {
            let segs = l.segments();
            let mut points = Vec::new();
            for (k, s) in segs.iter().enumerate() {
                let next = segs
                    .get(k + 1)
                    .or_else(|| segs.first())
                    .map_or_else(|| s.end(), Segment::start);
                let Some((p, d)) = s.traced(tol, next) else {
                    return false;
                };
                stray = stray.max(d);
                points.extend(p);
            }
            loops.push(points);
        }
        let Some(outer) = loops.first().filter(|l| l.len() >= 2) else {
            return false;
        };
        let Some(&on) = outer.first() else {
            return false;
        };
        if outer.iter().any(|p| !(p.x.is_finite() && p.y.is_finite())) {
            return false;
        }
        let (min, max) = outer.iter().fold((on, on), |(lo, hi), p| {
            (
                Point2::new(lo.x.min(p.x), lo.y.min(p.y)),
                Point2::new(hi.x.max(p.x), hi.y.max(p.y)),
            )
        });
        outlines.push(Outline {
            loops,
            stray,
            min,
            max,
            on,
        });
    }
    let mut order: Vec<usize> = (0..outlines.len()).collect();
    order.sort_by(|&i, &j| {
        let x = |k: usize| outlines.get(k).map_or(0.0, |o| o.min.x);
        x(i).total_cmp(&x(j))
    });
    let holds = |r: &Region, p: Point2| !matches!(r.classify(p), Ok(Place::Outside));
    let most = outlines.iter().map(|o| o.stray).fold(0.0, f64::max);
    // `x` beyond `y` by more than `reach`, for every rounding: separations round outward
    let beyond =
        |x: f64, y: f64, reach: Iv| greater(Iv::exact(x), Iv::exact(y) + reach) == Verdict::Yes;
    let mut work = 0usize;
    for (k, &i) in order.iter().enumerate() {
        let (Some(a), Some(ra)) = (outlines.get(i), regions.get(i)) else {
            return false;
        };
        let farthest = Iv::exact(gap) + Iv::exact(a.stray) + Iv::exact(most);
        for &j in order.iter().skip(k + 1) {
            let (Some(b), Some(rb)) = (outlines.get(j), regions.get(j)) else {
                return false;
            };
            // Sorted by their boxes' left sides: none further on comes within any reach.
            if beyond(b.min.x, a.max.x, farthest) {
                break;
            }
            // The polylines lie within `stray` of the curves: polylines this much farther than
            // the gap apart are curves more than the gap apart.
            let reach = Iv::exact(gap) + Iv::exact(a.stray) + Iv::exact(b.stray);
            if beyond(b.min.x, a.max.x, reach)
                || beyond(b.min.y, a.max.y, reach)
                || beyond(a.min.y, b.max.y, reach)
            {
                continue;
            }
            // A boundary point of one inside (or on) the other: one holds the other
            // (boundaries that do not come near each other do not cross).
            if holds(ra, b.on) || holds(rb, a.on) {
                return false;
            }
            for la in &a.loops {
                for lb in &b.loops {
                    work = work.saturating_add(la.len().saturating_mul(lb.len()));
                    if work > APART_BUDGET {
                        return false;
                    }
                    // (Each loop closed: its last point back to its first.)
                    for (p, q) in la.iter().zip(la.iter().skip(1).chain(la.first())) {
                        for (r, s) in lb.iter().zip(lb.iter().skip(1).chain(lb.first())) {
                            if may_meet([*p, *q], [*r, *s], reach) {
                                return false;
                            }
                        }
                    }
                }
            }
        }
    }
    true
}

/// Whether segments `ab` and `cd` may come within `reach` of each other: `false` only when
/// they are proved farther apart for the exact inputs. They cross by the exact orientations
/// ([`orient2d`]); otherwise their distance is the least of their ends' distances to the
/// other, each bounded below in intervals rounded outward and compared squared with `reach`
/// squared rounded up. An end whose projection is not proved beyond the segment's ends is
/// bounded by its distance to the segment's line, never more than to the segment.
fn may_meet([a, b]: [Point2; 2], [c, d]: [Point2; 2], reach: Iv) -> bool {
    // perf: boxes farther apart than `reach` along an axis (rounded outward) are apart, the
    // same answer at a few comparisons for most pairs.
    let (lo1, hi1) = (
        Point2::new(a.x.min(b.x), a.y.min(b.y)),
        Point2::new(a.x.max(b.x), a.y.max(b.y)),
    );
    let (lo2, hi2) = (
        Point2::new(c.x.min(d.x), c.y.min(d.y)),
        Point2::new(c.x.max(d.x), c.y.max(d.y)),
    );
    let apart = |x: f64, y: f64| greater(Iv::exact(x), Iv::exact(y) + reach) == Verdict::Yes;
    if apart(lo2.x, hi1.x) || apart(lo1.x, hi2.x) || apart(lo2.y, hi1.y) || apart(lo1.y, hi2.y) {
        return false;
    }
    let opposite = |x: Ordering, y: Ordering| x != Ordering::Equal && y == x.reverse();
    if opposite(orient2d(c, d, a), orient2d(c, d, b))
        && opposite(orient2d(a, b, c), orient2d(a, b, d))
    {
        return true;
    }
    let r2 = reach.sq().hi();
    [(a, c, d), (b, c, d), (c, a, b), (d, a, b)]
        .into_iter()
        .any(|(p, s, e)| least_square(p, s, e).partial_cmp(&r2) != Some(Ordering::Greater))
}

/// A lower bound on the squared distance from `p` to the segment from `s` to `e`.
fn least_square(p: Point2, s: Point2, e: Point2) -> f64 {
    let (ip, is, ie) = (IP::exact(p), IP::exact(s), IP::exact(e));
    let (ps, pe, v) = (ip.sub(is), ip.sub(ie), ie.sub(is));
    if s == e || ps.dot(v).hi() <= 0.0 {
        // behind its start
        ps.norm2().0.lo
    } else if pe.dot(v).0.lo >= 0.0 {
        // past its end
        pe.norm2().0.lo
    } else {
        // the distance to its line (the whole line below when the length is not bounded
        // away from 0)
        v.cross(ps).sq().div(v.norm2()).0.lo
    }
}
