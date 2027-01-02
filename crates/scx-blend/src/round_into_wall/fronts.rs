// Written for solidcorex. Apache-2.0.
//! The ends of a blend that stop on the front wall's own plane while the walls at its other end are blended
//! into (#4657): each end goes by its own shape, whatever stands at the other (Brett D132, D193).
//!
//! The route into the walls holds the blend at every wall it plans. Where an edge ends on a wall that stands back
//! again behind its front, and the blend fits on the front there, that end alone is cut on the front's plane, across
//! a piece that steps in and short of a recess; only a rib that hangs on the front holds it. [`stopping`] finds those
//! ends, and [`held`] what the column gives back beside them: nothing that stands ahead of the front but such a rib.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionOp, Segment};

use super::{GivenBack, Pick, REACH, WallColumn, faces_of, on_face, seen, way_seen};
use crate::insert::{InsertError, ends_on_front};
use crate::opening::pay;
use crate::{BlendAsk, BlendOptions, EndStyle};

/// What stands ahead of a front's line within the blend.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Ahead {
    /// Nothing, or a rib that holds the blend.
    Kept,
    /// Feet, all in a strip this wide, which ends a part of the way to what stands at the edge's other end.
    Strip(f64),
    /// Feet that are not apart from those at the edge's other end, or not read.
    Unread,
}

/// An end of a picked edge that stops on the plane of the wall it ends on, where the feet behind that wall leave
/// its line within the blend.
#[derive(Debug, Clone, Copy)]
pub(super) struct Front {
    pick: EdgeId,
    /// The edge's end, and the direction of the front's foot from there.
    from: Point3,
    along: Vec3,
    /// Square to the foot on the face, to the side the edge is on.
    ahead: Vec3,
    pub(super) stands: Ahead,
}

/// The [`Front`]s, each by its face, the front's foot and the pick.
pub(super) type Fronts = BTreeMap<(FaceId, EdgeId, EdgeId), Front>;

/// One end of a pick on one of its faces, as [`strip`] walks the feet from there.
struct Walk {
    edge: EdgeId,
    foot: EdgeId,
    end: VertexId,
    face: FaceId,
    /// Whether the foot follows the edge in the face's loop.
    on: bool,
    /// Whether a rib on the front holds the blend: what stands ahead is given back.
    rib: bool,
    from: Point3,
    ahead: Vec3,
    into: Vec3,
    /// How deep the blend is, and the zone.
    back: f64,
    tol: f64,
}

/// Where the edge `g` lies: its ends, or for a curve the corners of its box.
fn places(body: &Brep, g: EdgeId) -> Option<Vec<Point3>> {
    let e = body.edge(g)?;
    let line = matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    );
    Some(if line {
        vec![e.start().point(), e.end().point()]
    } else {
        e.bounding_box()?.corners().to_vec()
    })
}

/// The ends of the picks `each` that stop on their front's plane ([`Front`]), none of those asked to run on.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
// perf: #4657: on the route into the walls only: at each end whose front is less deep than the blend can be, the
// bend and the band, two points on the face, and the feet of the loop
pub(super) fn stopping(
    body: &Brep,
    (asks, opts): (&[BlendAsk], &BlendOptions),
    each: &[Pick],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Fronts, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let mut flats = crate::flat::Flats::default();
    let mut out = Fronts::new();
    for p in each {
        pay(budget, cx.stop)?;
        let (Some(ask), Some(edge)) = (asks.get(p.ask), body.edge(p.edge)) else {
            continue;
        };
        let (start, end) = (edge.start(), edge.end());
        if start.id() == end.id() {
            continue;
        }
        for face in faces_of(body, p.edge) {
            let beside = flats.loops.of(body, face, budget, cx.stop)?.beside(p.edge);
            let Some([before, after]) = beside else {
                continue;
            };
            for (foot, on) in [(before, false), (after, true)] {
                pay(budget, cx.stop)?;
                let Some(v) = crate::behind_front::end_of(body, [foot, p.edge]) else {
                    continue;
                };
                if opts.style_at(p.edge, v) == EndStyle::RunOn {
                    continue;
                }
                let Some((g, _, _)) = crate::carry_on::straight(body, foot, tol) else {
                    continue;
                };
                let (near, other) = if start.id() == v {
                    (start, end)
                } else {
                    (end, start)
                };
                let far = if g.start().id() == v {
                    g.end()
                } else {
                    g.start()
                };
                let from = near.point();
                let run = far.point() - from;
                // (a front as deep as any blend of this size: what is behind it does not meet the cut)
                if run.length() > REACH * p.reach {
                    continue;
                }
                let at = ((p.edge, v), (face, foot));
                let Some((into, back, rib)) = ends_on_front(body, at, ask, &mut flats, budget, cx)?
                else {
                    continue;
                };
                let way = other.point() - from;
                let Some(along) = run.normalized().map(Vec3::from) else {
                    continue;
                };
                let ahead = way - along * way.dot(along);
                let Some(ahead) = ahead.normalized().map(Vec3::from) else {
                    continue;
                };
                let walk = Walk {
                    edge: p.edge,
                    foot,
                    end: v,
                    face,
                    on,
                    rib,
                    from,
                    ahead,
                    into,
                    back,
                    tol,
                };
                let stands = strip(body, &walk, &mut flats, budget, cx)?;
                out.extend(stands.map(|stands| {
                    let front = Front {
                        pick: p.edge,
                        from,
                        along,
                        ahead,
                        stands,
                    };
                    ((face, foot, p.edge), front)
                }));
            }
        }
    }
    Ok(out)
}

/// [`Front::stands`] by the feet from the front round the face's loop; `None` where they keep to the front's line as
/// deep as the blend is.
///
/// # Errors
///
/// A spent budget or a stop.
fn strip(
    body: &Brep,
    walk: &Walk,
    flats: &mut crate::flat::Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Ahead>, InsertError> {
    let &Walk { back, tol, .. } = walk;
    let ring = flats.loops.of(body, walk.face, budget, cx.stop)?;
    let seen = |p: Point3| {
        let p = p - walk.from;
        (p.dot(walk.ahead), p.dot(walk.into))
    };
    let (mut at, mut vertex) = (walk.foot, walk.end);
    let (mut forward, mut clear) = (0.0_f64, f64::INFINITY);
    // (as far as the first foot past the contact line; what comes back from there is the other end's)
    let (mut here, mut leaves) = (true, false);
    while at != walk.edge {
        #[cfg(test)]
        crate::trace::sets_the_stop(cx.stop, budget.used());
        pay(budget, cx.stop)?;
        let (Some(g), Some(places)) = (body.edge(at), places(body, at)) else {
            return Ok(Some(Ahead::Unread));
        };
        let places: Vec<(f64, f64)> = places.into_iter().map(seen).collect();
        if places.iter().any(|&(_, deep)| deep < back - tol) {
            for &(by, _) in &places {
                if here {
                    forward = forward.max(by);
                    leaves |= by < -tol || (by > tol && !walk.rib);
                } else {
                    clear = clear.min(by);
                }
            }
        }
        let to = if g.start().id() == vertex {
            g.end()
        } else {
            g.start()
        };
        vertex = to.id();
        here &= seen(to.point()).1 < back - tol;
        let Some([before, after]) = ring.beside(at) else {
            return Ok(Some(Ahead::Unread));
        };
        at = if walk.on { after } else { before };
    }
    if !leaves {
        return Ok(None);
    }
    if walk.rib || forward <= tol {
        return Ok(Some(Ahead::Kept));
    }
    let room = clear - forward;
    Ok(Some(if room > 2.0 * tol {
        Ahead::Strip(forward + (0.5 * room).min(back))
    } else {
        Ahead::Unread
    }))
}

/// What the column gives back above the face beside the ends `fronts` with feet ahead of them: all its run holds but
/// the strip ahead of each front's line, and that strip for each other pick of `protected`. `None` where a region is
/// not made.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn held(
    column: &WallColumn,
    fronts: &[Front],
    protected: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<GivenBack>>, InsertError> {
    let mut budget = cx.budget();
    let back = held_within(column, fronts, protected, &mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    back
}

/// [`held`] on `budget`, whose work the caller tells, with an answer or without.
fn held_within(
    column: &WallColumn,
    fronts: &[Front],
    protected: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<GivenBack>>, InsertError> {
    let res = cx.doc.resolution();
    let made = |outer: Vec<Segment>, holes: Vec<Vec<Segment>>| Region::new(outer, holes, res).ok();
    let Some(run) = made(column.outer.clone(), column.holes.clone()) else {
        return Ok(None);
    };
    let run = [run];
    let mut strips: Vec<(EdgeId, Region)> = Vec::with_capacity(fronts.len());
    let mut of: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
    for f in fronts {
        let from = seen(&column.frame, f.from);
        let unit = |way: Vec3| way_seen(&column.frame, way).normalized().map(Vec2::from);
        let (Some(along), Some(ahead), Ahead::Strip(wide)) =
            (unit(f.along), unit(f.ahead), f.stands)
        else {
            return Ok(None);
        };
        let mut reach = column.above;
        for part in column.outer.chunks(64) {
            pay(budget, cx.stop)?;
            let starts = part.iter().map(|s| (s.start() - from).length());
            reach = starts.fold(reach, f64::max);
        }
        let far = 2.0 * reach;
        let (a, b) = (from - along * far, from + along * far);
        let (c, d) = (b + ahead * wide, a + ahead * wide);
        let round = [(a, b), (b, c), (c, d), (d, a)].map(|(p, q)| Segment::line(p, q));
        let Some(region) = made(round.to_vec(), Vec::new()) else {
            return Ok(None);
        };
        of.entry(f.pick).or_default().push(strips.len());
        strips.push((f.pick, region));
    }
    let mut op = |a: &[Region], b: &Region, how| on_face(a, b, how, res, budget, cx.stop);
    let mut rest = run.to_vec();
    for (_, strip) in &strips {
        let Some(less) = op(&rest, strip, RegionOp::Subtract)? else {
            return Ok(None);
        };
        rest = less;
    }
    let mut out: Vec<GivenBack> = rest.into_iter().map(|r| (r, None)).collect();
    for (pick, strip) in &strips {
        for &q in protected.iter().filter(|q| *q != pick) {
            let Some(mut own) = op(&run, strip, RegionOp::Intersect)? else {
                return Ok(None);
            };
            let its = of.get(&q).into_iter().flatten();
            for (_, its) in its.filter_map(|&i| strips.get(i)) {
                let Some(less) = op(&own, its, RegionOp::Subtract)? else {
                    return Ok(None);
                };
                own = less;
            }
            out.extend(own.into_iter().map(|r| (r, Some(q))));
        }
    }
    Ok(Some(out))
}
