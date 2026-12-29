// Written for solidcorex. Apache-2.0.
//! How far a blend reaches on the flat floor of an outline that is no circle (row `PF10768`): a
//! square, a triangle or an oval standing on it, a circle stored as a spline.
//!
//! **The outline** is a foot (concave: a boss on the floor, or the floor of a pocket) asked whole: the
//! picks on the floor's plane that join end to end and come back, two ends at each vertex
//! ([`super::floor`]), each blended at one constant size. An outline asked in part has free ends, which
//! are cut by what the floor's lines leave there: it is not read here.
//!
//! **The reach.** A ball of radius `r` touches the floor `d = r / tan(w / 2)` from an edge whose faces
//! open by `w`, so the narrowest `w` along the edge, proved ([`narrowest_wedge`]), gives the widest
//! `d`; a chamfer's sizes are read at both ends of the wedge's range. The trace runs each edge's
//! round on past its ends, `2 d + r` or, at a sharp corner, to where the two rails would meet and
//! `2 d + r` beyond that (`crate::trace`, WR-609 and `search_reach`), and reads what the rail crosses
//! there. A line within that run is met, though the corner's trim takes the run away again: a
//! square foot of 12 rounded 1 ends at 6.92 and was refused for a line at 8. So the zone is all that
//! lies within `hypot(d, run)` of the outline. On a wall that bends in its section `d` is its tangent
//! plane's, which is what the trace's own run is reckoned from.
//!
//! **Told by boxes** ([`Zone::holds`]): the two curves' pieces are enclosed and halved. A split shown
//! farther than the zone is out of it; any other is taken as in it. That one is put back where it was
//! ([`super::blend_put_back`]), so taking one too many changes no solid.

use scx_brep::{Brep, Edge, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use super::floor::{Meter, Step};
use crate::plan::BlendAsk;
use crate::wedge::{narrowest_wedge, widest_wedge};
use crate::{InsertError, TraceError};

/// How far a wedge may stand from its bound, in radians.
const WEDGE_GAP: f64 = 1e-3;

/// How often a pair of pieces is halved before it is taken as within the zone.
const HALVINGS: u32 = 12;

/// All of a floor within `far` of an outline's edges.
pub(super) struct Zone {
    /// Each edge with its box.
    outline: Vec<(Curve, Extent1d, Point3<Ivl>)>,
    far: f64,
}

impl Zone {
    /// The zone of the blend of the outline `steps`, one edge after another round it, on the plane of the
    /// faces beside it (module docs); `None` where it is no foot or its reach is not read.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    pub(super) fn beside(
        body: &Brep,
        asks: &[BlendAsk],
        steps: &[Step],
        m: &mut Meter<'_>,
    ) -> Result<Option<Self>, InsertError> {
        // every edge's convexity before any wedge is searched
        for s in steps {
            m.pay(1)?;
            let concave = body.edge(s.edge).is_some_and(|e| {
                let [start, end] = e.ends();
                // an edge that closes on itself has no end to be read at
                let read = if start == end {
                    scx_bodyq::convex_mid(body, e.id(), crate::corner::FLUSH)
                } else {
                    scx_bodyq::convex_at(body, e.id(), start, crate::corner::FLUSH)
                };
                matches!(read, Ok(scx_bodyq::Convexity::Concave))
            });
            if !concave {
                return Ok(None);
            }
        }
        let mut outline = Vec::with_capacity(steps.len());
        let mut reads = Vec::with_capacity(steps.len());
        for s in steps {
            m.stop.check()?;
            let (Some(e), Some(ask)) = (body.edge(s.edge), asks.get(s.ask)) else {
                return Ok(None);
            };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Ok(None);
            };
            let Some([d, r]) = size_at(body, e, ask, m.budget, m.stop)? else {
                return Ok(None);
            };
            let whole = boxed(curve, [interval.min(), interval.max()], m)?;
            outline.push((curve.clone(), *interval, whole));
            reads.push((d, r, leaving(e, s.forward), leaving(e, !s.forward)));
        }
        // the furthest each edge's round is run on, past the corner to the next and to the one before
        let mut runs: Vec<f64> = reads.iter().map(|(d, r, ..)| 2.0 * d + r).collect();
        for (i, &(d, r, _, out)) in reads.iter().enumerate() {
            let j = (i + 1) % reads.len();
            let Some(&(next, s, into, _)) = reads.get(j) else {
                return Ok(None);
            };
            let Some(meets) = rails_meet(out, into, d.max(next)) else {
                return Ok(None);
            };
            for (k, own) in [(i, 2.0 * d + r), (j, 2.0 * next + s)] {
                if meets > own
                    && let Some(run) = runs.get_mut(k)
                {
                    *run = run.max(own + meets);
                }
            }
        }
        let far = reads
            .iter()
            .zip(&runs)
            .map(|((d, ..), &run)| fmath::hypot(*d, run))
            .fold(0.0, f64::max)
            + body.resolution().zone().mm();
        Ok(far.is_finite().then_some(Self { outline, far }))
    }

    /// Whether the edge `s` is not shown to stay out of the zone.
    ///
    /// # Errors
    ///
    /// A spent budget, a unit for each pair of boxes and what each box reads ([`boxed`]), and a stop.
    pub(super) fn holds(&self, s: Edge<'_>, m: &mut Meter<'_>) -> Result<bool, InsertError> {
        let EdgeShape::Curve { curve, interval } = s.shape() else {
            return Ok(false);
        };
        let whole = |i: &Extent1d| [i.min(), i.max()];
        let halves = |[lo, hi]: [f64; 2]| {
            let m = 0.5 * (lo + hi);
            [[lo, m], [m, hi]]
        };
        let first = boxed(curve, whole(interval), m)?;
        for (of, over, there) in &self.outline {
            let mut pairs = vec![((whole(interval), first), (whole(over), *there), 0)];
            while let Some((a, b, depth)) = pairs.pop() {
                m.pay(1)?;
                if gap(&a.1, &b.1) > self.far {
                    continue;
                }
                if depth == HALVINGS {
                    return Ok(true);
                }
                if depth % 2 == 0 {
                    for half in halves(a.0) {
                        pairs.push(((half, boxed(curve, half, m)?), b, depth + 1));
                    }
                } else {
                    for half in halves(b.0) {
                        pairs.push((a, (half, boxed(of, half, m)?), depth + 1));
                    }
                }
            }
        }
        Ok(false)
    }
}

/// How many knots of a spline are read between two looks at the stop.
const BLOCK: usize = 64;

/// An enclosure of `curve` over `[a, b]`: a long spline's block by block, each paid before it is read.
///
/// # Errors
///
/// A spent budget, a unit for a box and one for each knot inside it, and a stop.
pub(super) fn boxed(
    curve: &Curve,
    [a, b]: [f64; 2],
    m: &mut Meter<'_>,
) -> Result<Point3<Ivl>, InsertError> {
    let knots = match curve {
        Curve::Nurbs(n) => n.knots(),
        _ => &[],
    };
    let inside = knots.partition_point(|&k| k <= a)..knots.partition_point(|&k| k < b);
    let mut all: Option<Point3<Ivl>> = None;
    let mut from = a;
    let mut read = |to: f64, knots: usize, m: &mut Meter<'_>| {
        m.pay(1 + knots as u64)?;
        let next = curve.enclose_over(from, to);
        from = to;
        all = Some(all.map_or(next, |x| {
            Point3::new(x.x.hull(next.x), x.y.hull(next.y), x.z.hull(next.z))
        }));
        Ok::<_, InsertError>(())
    };
    // a block ends at a knot and takes in all its repeats, no more than the degree and one; the last runs
    // on to `b`
    let mut left = knots.get(inside).unwrap_or(&[]);
    while let Some(&to) = left.get(BLOCK - 1) {
        let (block, rest) = left.split_at(left.partition_point(|&k| k <= to));
        left = rest;
        read(to, block.len(), m)?;
    }
    read(b, left.len(), m)?;
    Ok(all.unwrap_or_else(|| curve.enclose_over(a, b)))
}

/// How far back from the edge `e` the blend `ask` stands on its faces at most, and the most it is
/// offset by; `None` for a size with no one such bound.
fn size_at(
    body: &Brep,
    e: Edge<'_>,
    ask: &BlendAsk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, InsertError> {
    let faces: Vec<FaceId> = e.fins().map(|x| x.face).collect();
    let &[f, g] = faces.as_slice() else {
        return Ok(None);
    };
    if matches!(ask.size, crate::Size::Law(_)) {
        return Ok(None);
    }
    // a stop ends each search early; it is the answer below
    let narrow =
        narrowest_wedge(body, e.id(), WEDGE_GAP, &|_| stop.is_set(), budget).map(|w| w.bound);
    let wedges = narrow.and_then(|n| {
        widest_wedge(body, e.id(), WEDGE_GAP, &|_| stop.is_set(), budget).map(|w| [n, w])
    });
    stop.check()?;
    let wedges = match wedges {
        Ok(w) => w,
        Err(TraceError::Exhausted(e)) => return Err(e.into()),
        Err(_) => return Ok(None),
    };
    let mut most = [0.0_f64; 2];
    for w in wedges {
        let Ok(at) = ask.size.at_wedge(e.id(), [f, g], w, ask.section) else {
            return Ok(None);
        };
        most = [
            at.setbacks.into_iter().fold(most[0], f64::max),
            at.offsets.into_iter().fold(most[1], f64::max),
        ];
    }
    Ok(most.iter().all(|x| x.is_finite()).then_some(most))
}

/// The unit direction in which `e` leaves its start, or its end.
fn leaving(e: Edge<'_>, start: bool) -> Option<Vec3> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let (t, sign, side) = if start {
        (interval.min(), 1.0, scx_nurbs::Approach::Above)
    } else {
        (interval.max(), -1.0, scx_nurbs::Approach::Below)
    };
    let d = curve.jet::<1>(t, side).d[0] * sign;
    let len = d.length();
    (len > 0.0).then(|| d * (1.0 / len))
}

/// How far along, past the corner that two edges leave along the units `a` and `b`, two rails `d`
/// off them meet: `d / tan(half the angle)`. `None` where a direction is not read or the two fold.
fn rails_meet(a: Option<Vec3>, b: Option<Vec3>, d: f64) -> Option<f64> {
    let (a, b) = (a?, b?);
    // `1 / tan(angle / 2) = sin / (1 - cos)`, nought where the edges run straight on
    let meets = d * a.cross(b).length() / (1.0 - a.dot(b));
    meets.is_finite().then_some(meets)
}

/// The least distance between two boxes, to a rounding the zone's allowance of a resolution holds.
fn gap(a: &Point3<Ivl>, b: &Point3<Ivl>) -> f64 {
    let along = |a: Ivl, b: Ivl| (a.lo - b.hi).max(b.lo - a.hi).max(0.0);
    Vec3::new(along(a.x, b.x), along(a.y, b.y), along(a.z, b.z)).length()
}
