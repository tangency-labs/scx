// Written for solidcorex. Apache-2.0.
//! What bounds the face of a blend past the end of its picked edge (rows `PF6593`, `PF6587`).
//!
//! The edge ends on a wall. The feet of that wall and of those joined to it are a run of the
//! face's own loop, from the edge's end to where the loop leaves them. Seen from the end wall's
//! plane, at each depth in from the edge the face goes on past the plane to a wall of the run, or
//! to the open boundary where none stands:
//!
//! - walls stand at every depth of the blend, or the boundary after the run comes back to the
//!   plane behind them, no farther out than they stand and by less depth than they take: the
//!   blend ends on the walls ([`Bound::Across`]);
//! - no wall of the run stands past the plane at a depth of its own (a step, whose foot goes off
//!   level with the edge), or the run comes back to the picked edge's side (a post): the blend
//!   ends on the plane ([`Bound::Around`]; accepted, row `PF6353`);
//! - else neither is known, and the blend is not built this way.
//!
//! Where the run gets as deep as the blend, only its part up to there bounds the opening: that part
//! alone parts the blend's band into the picked edge's side and the rest, wherever the run goes on
//! to. So it is looked for on the feet's whole curves, their deepest points between vertices
//! included, before anything is read from where the run comes back to.
//!
//! It is read from the loop's curves by enclosures, so the pieces the walls or the boundary are
//! kept in, and the faces beside them, change nothing.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion as X;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Plane;

use crate::edge_reach::PIECES;
use crate::flat::Halt;

/// The unit vector `v` read along an enclosed displacement.
fn along(d: Vec3<Ivl>, v: Vec3) -> Ivl {
    d.dot(v.map(Ivl::from))
}

/// An enclosure of how far the curve lies from the plane through `from` of unit normal `v`, over
/// its piece `[a, b]`: the whole piece's points, met with its middle and its derivative.
fn over(curve: &Curve, [a, b]: [f64; 2], from: Point3, v: Vec3) -> Ivl {
    let m = 0.5 * (a + b);
    if a >= b && b >= a {
        return along(curve.point_about(Ivl::from(a), from), v);
    }
    let jet = curve.enclose_jet_over(a.min(b), a.max(b));
    let whole = along(jet.point - from.map(Ivl::from), v);
    let [d] = jet.d;
    let half = Ivl::new(a.min(b), a.max(b)) - Ivl::from(m);
    let centred = along(curve.point_about(Ivl::from(m), from), v) + along(d, v) * half;
    let (lo, hi) = (whole.lo.max(centred.lo), whole.hi.min(centred.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { whole }
}

/// What a run of wall feet does past the end of a picked edge.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Bound {
    /// It bounds the opening at every depth the blend reaches: these feet, from the edge's end
    /// on, all of the run (`whole`) or as far as the blend is deep. Where the last of them leads
    /// back from that depth, it bounds it only over the part `until` of its curve, that starts at
    /// the foot before. Over them, as far as the run is less deep than the blend, the face goes on
    /// past the end wall's plane by `past`, to within `tol`, 0 where it stays short of it; `None`
    /// where that is not established, and it may go on past.
    Across {
        feet: Vec<EdgeId>,
        whole: bool,
        until: Option<Extent1d>,
        past: Option<f64>,
    },
    /// It comes back round a post, or goes off over a step.
    Around,
}

/// How far a unit direction along the picked edge reads as leading back to it, by rounding.
const LEVEL: f64 = 1e-12;

/// How far from the picked edge's line a foot's unit direction reads as in it: far above a
/// tangent's rounding, far below any corner.
const IN_LINE: f64 = 1e-6;

/// Where points of the face are read from: the picked edge's end, the unit direction in from the
/// edge, and that past the end wall's plane, square to it.
#[derive(Debug, Clone, Copy)]
struct Seen {
    from: Point3,
    into: Vec3,
    away: Vec3,
}

/// A stretch of an edge's curve, from the first parameter to the last as the walk runs.
type Stretch<'a> = (&'a Curve, [f64; 2]);

/// The use of an edge in a loop: the edge, and the vertices it runs from and to.
pub(crate) type Use = (EdgeId, [VertexId; 2]);

/// The loop of `face` that holds the edge `pick`, its uses in order, and where `pick` is in it.
pub(crate) fn ring_of(body: &Brep, face: FaceId, pick: EdgeId) -> Option<(Vec<Use>, usize)> {
    body.face(face)?.loops().find_map(|l| {
        let uses: Vec<Use> = l
            .uses()
            .map(|u| {
                let (e, [a, b]) = (u.edge(), u.edge().ends());
                let run = if u.sense() == Sense::Reversed {
                    [b, a]
                } else {
                    [a, b]
                };
                (e.id(), run)
            })
            .collect();
        let at = uses.iter().position(|&(e, _)| e == pick)?;
        Some((uses, at))
    })
}

/// One use of a loop, or one step as small, asked for the stop and paid for before it is read.
pub(crate) fn pay(budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    #[cfg(test)]
    crate::trace::sets_the_stop(stop, budget.used());
    stop.check().map_err(|_| Halt::Stopped)?;
    budget.charge(1).map_err(Halt::Exhausted)
}

/// The piece `[a, b]` of `curve`, asked for the stop and paid for before it is enclosed: a unit for each span the
/// enclosure goes over ([`Curve::spans_over`]), so that a long spline read whole is no one step.
pub(crate) fn pay_over(
    curve: &Curve,
    [a, b]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Stopped)?;
    let spans = curve.spans_over(a.min(b), a.max(b)) as u64;
    budget.charge(spans).map_err(Halt::Exhausted)
}

/// The loops of one face, and where each of its edges is first used in them.
#[derive(Debug, Default)]
pub(crate) struct Ring {
    loops: Vec<Vec<Use>>,
    at: BTreeMap<EdgeId, (usize, usize)>,
}

impl Ring {
    /// The uses of the loop that holds the edge `pick`, in order, and where `pick` is in it.
    fn of(&self, pick: EdgeId) -> Option<(&[Use], usize)> {
        let &(k, at) = self.at.get(&pick)?;
        Some((self.loops.get(k)?, at))
    }

    /// The edges before and after the edge `pick` in the loop that holds it.
    pub(crate) fn beside(&self, pick: EdgeId) -> Option<[EdgeId; 2]> {
        let (uses, at) = self.of(pick)?;
        let n = uses.len();
        let edge = |i: usize| uses.get(i % n).map(|&(e, _)| e);
        Some([edge(at + n - 1)?, edge(at + 1)?])
    }
}

/// The loops of the faces of one body asked for so far, each face walked once: a polygon with a picked
/// edge at every corner is read as often as it has uses, not as often squared.
#[derive(Debug, Default)]
pub(crate) struct Loops(BTreeMap<FaceId, Ring>);

impl Loops {
    /// The loops of `face`: a unit to ask, and one for each use the first time.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop; the face is then asked anew.
    pub(crate) fn of(
        &mut self,
        body: &Brep,
        face: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<&Ring, Halt> {
        pay(budget, stop)?;
        let place = match self.0.entry(face) {
            std::collections::btree_map::Entry::Occupied(x) => return Ok(x.into_mut()),
            std::collections::btree_map::Entry::Vacant(x) => x,
        };
        let mut ring = Ring::default();
        for l in body.face(face).into_iter().flat_map(scx_brep::Face::loops) {
            let mut uses = Vec::new();
            for u in l.uses() {
                pay(budget, stop)?;
                let (e, [a, b]) = (u.edge(), u.edge().ends());
                let run = if u.sense() == Sense::Reversed {
                    [b, a]
                } else {
                    [a, b]
                };
                let at = (ring.loops.len(), uses.len());
                ring.at.entry(e.id()).or_insert(at);
                uses.push((e.id(), run));
            }
            ring.loops.push(uses);
        }
        Ok(place.insert(ring))
    }
}

/// The edge of `pick`'s other face at the end of `pick` that the foot `foot` of `face` leaves.
///
/// Where that is a wall's foot too, the edge stands on that wall's top there: no face of its own
/// goes on past its end on that side, so a blend has nothing to lie on farther along, and ends
/// with the edge, a shelf, whatever `face` does past there (a column beside a step, rows `PF6353`
/// and `PF7133`). Beside a recess that other face, the front of the wall the opening is in, goes
/// on past the end.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn other_foot(
    body: &Brep,
    face: FaceId,
    [foot, pick]: [EdgeId; 2],
    loops: &mut Loops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, Halt> {
    let ends = || {
        let (e, g) = (body.edge(pick)?, body.edge(foot)?);
        let end = g.ends().into_iter().find(|v| e.ends().contains(v))?;
        Some((end, e.fins().map(|f| f.face).find(|&f| f != face)?))
    };
    let Some((end, other)) = ends() else {
        return Ok(None);
    };
    let beside = loops.of(body, other, budget, stop)?.beside(pick);
    Ok(beside.and_then(|beside| {
        beside
            .into_iter()
            .find(|&x| x != foot && body.edge(x).is_some_and(|x| x.ends().contains(&end)))
    }))
}

/// What the run of wall feet that starts at the end of `pick` with the foot `foot` does past that
/// end, on the plane face `face`, for a blend `reach` deep on it; `is_foot` tells the run's feet.
/// Points within `tol` are taken as one. `None` where the face, the edge or the run is not read:
/// that is no answer, and never [`Bound::Around`].
///
/// # Errors
///
/// `is_foot`'s, a spent budget or a stop: each use walked and each piece of a curve read is paid for.
#[allow(clippy::too_many_arguments)]
pub(crate) fn bound<E: From<Halt>>(
    body: &Brep,
    (face, plane): (FaceId, &Plane),
    [foot, pick]: [EdgeId; 2],
    reach: f64,
    tol: f64,
    loops: &mut Loops,
    (budget, stop): (&mut Budget, &Stop),
    mut is_foot: impl FnMut(EdgeId, &mut Budget) -> Result<bool, E>,
) -> Result<Option<Bound>, E> {
    let Some((uses, at)) = loops.of(body, face, budget, stop)?.of(pick) else {
        return Ok(None);
    };
    let n = uses.len();
    // the way round the loop from the pick on which its foot comes next
    let step = |ahead: bool, i: usize| {
        let j = if ahead { at + i } else { at + n - i };
        uses.get(j % n)
            .map(|&(e, [a, b])| (e, if ahead { [a, b] } else { [b, a] }))
    };
    let Some(ahead) = [true, false]
        .into_iter()
        .find(|&way| n > 1 && step(way, 1).is_some_and(|(e, _)| e == foot))
    else {
        return Ok(None);
    };
    let Some(seen) = seen_from(body, plane, [step(ahead, 0), step(ahead, 1)], ahead) else {
        return Ok(None);
    };
    let far = |i: usize| {
        let (_, [_, b]) = step(ahead, i)?;
        Some(body.vertex(b)?.point() - seen.from)
    };
    let met_at = |i: usize| {
        let vertex = step(ahead, i).and_then(|(_, [_, b])| body.vertex(b));
        vertex.is_some_and(|v| seen.as_deep(v.point(), reach))
    };
    // along the run
    let mut feet = Vec::new();
    let mut run: Vec<Stretch<'_>> = Vec::new();
    let mut last = None;
    // whether each foot's far vertex is as deep as the blend
    let mut met = Vec::new();
    let mut i = 1;
    while i < n {
        let Some((e, _)) = step(ahead, i) else {
            return Ok(None);
        };
        pay(budget, stop)?;
        if !is_foot(e, budget)? {
            break;
        }
        let Some(p) = far(i) else {
            return Ok(None);
        };
        let Some((curve, [a, b])) = step(ahead, i).and_then(|u| stretch(body, u)) else {
            return Ok(None);
        };
        feet.push(e);
        run.push((curve, [a, b]));
        met.push(met_at(i));
        last = Some(p);
        i += 1;
        // the first point of the foot as deep as the blend is, wherever its vertices are
        let depth = |c: &Curve, p: [f64; 2]| over(c, p, seen.from, seen.into);
        let short = |c: &Curve, p: [f64; 2]| Ivl::from(reach + tol) - depth(c, p);
        let Some(reached) = first_below(curve, [a, b], short, tol, budget, stop)? else {
            return Ok(None);
        };
        let Some(t) = reached else {
            continue;
        };
        if i == n {
            break;
        }
        // (the foot may be told less deep after all when read finer, or no rounding tells where it
        // or the next gets just as deep: read on over the feet after it until one is so deep)
        let mut past = seen.farthest(&run, &met, reach, tol, budget, stop)?;
        let mut j = i;
        while past.open && j < n {
            let Some(next) = step(ahead, j) else {
                break;
            };
            pay(budget, stop)?;
            if !is_foot(next.0, budget)? {
                break;
            }
            // (a foot not read leaves the distance unknown, not where the blend ends)
            let Some(next) = stretch(body, next) else {
                past.by = None;
                break;
            };
            run.push(next);
            met.push(met_at(j));
            j += 1;
            past = seen.farthest(&run, &met, reach, tol, budget, stop)?;
        }
        let past = past.by;
        // carried on straight from its end, the foot stays no less deep
        let over_reach = |c: &Curve, p: [f64; 2]| depth(c, p) - Ivl::from(reach - 2.0 * tol);
        let Some(back) = first_below(curve, [t, b], over_reach, tol, budget, stop)? else {
            return Ok(None);
        };
        let Some(out) = heading(body, e, step(ahead, i - 1)) else {
            return Ok(None);
        };
        if back.is_none() && out.dot(seen.into) >= -LEVEL {
            let whole = match step(ahead, i) {
                Some((next, _)) => !is_foot(next, budget)?,
                None => return Ok(None),
            };
            return Ok(Some(Bound::Across {
                feet,
                whole,
                until: None,
                past,
            }));
        }
        // it leads back from there: up to that point it bounds the opening, and carried on
        // straight from it, where it does not lead back yet, stays as deep
        let ahead = b > a;
        let side = if ahead {
            Approach::Below
        } else {
            Approach::Above
        };
        let way = curve.tangent_dir(t, side).map(Vec3::from);
        let deeper = way.is_some_and(|w| w.dot(seen.into) * (b - a).signum() >= -LEVEL);
        let until = Extent1d::new(a.min(t), a.max(t)).filter(|_| deeper);
        return Ok(until.map(|until| Bound::Across {
            feet,
            whole: false,
            until: Some(until),
            past,
        }));
    }
    let Some(last) = last else {
        return Ok(None);
    };
    let across = Bound::Across {
        feet,
        whole: true,
        until: None,
        past: seen.farthest(&run, &met, reach, tol, budget, stop)?.by,
    };
    // back at the picked edge (a pocket), or on the end wall's plane or short of it
    if i == n || last.dot(seen.away) <= tol {
        return Ok(Some(across));
    }
    // back on the picked edge's side: round a post
    if last.dot(seen.into) <= tol {
        return Ok(Some(Bound::Around));
    }
    let mut rest: Vec<Stretch<'_>> = Vec::new();
    for i in i..n {
        pay(budget, stop)?;
        let Some(next) = step(ahead, i).and_then(|u| stretch(body, u)) else {
            return Ok(None);
        };
        rest.push(next);
    }
    let settled = seen.settled(&run, rest, reach, tol, budget, stop)?;
    Ok(settled.map(|b| match b {
        Settled::Walls => across,
        Settled::Plane => Bound::Around,
    }))
}

/// How far past the end wall's plane a run comes before it is as deep as the blend
/// ([`Seen::farthest`]).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Farthest {
    /// That distance, to within the tolerance; `None` where it is not established.
    by: Option<f64>,
    /// The run is not known to have got so deep by its end, whether it may have or is proved less
    /// deep throughout: `by` holds only if no foot comes after it.
    open: bool,
}

/// On which the blend ends: the run's walls, or the end wall's plane.
enum Settled {
    Walls,
    Plane,
}

impl Seen {
    /// Whether the point `p` is `reach` deep or deeper, exactly.
    fn as_deep(&self, p: Point3, reach: f64) -> bool {
        let term = |a: f64, b: f64, v: f64| X::difference(a, b).mul(&X::of(v));
        let (f, v) = (self.from, self.into);
        let depth = term(p.x, f.x, v.x)
            .add(&term(p.y, f.y, v.y))
            .add(&term(p.z, f.z, v.z));
        depth.sub(&X::of(reach)).sign() >= 0
    }

    /// How far past the end wall's plane the stretches `run` come, up to where they first get
    /// `reach` deep, that depth and no less: to within `tol`, 0 where they stay short of the
    /// plane. `met` tells of each whether the vertex at its far end is as deep, exactly.
    ///
    /// Every point before the first that may be so deep is proved less deep. From there to the
    /// first that is proved so deep (or the end of the run) the place may lie anywhere, so the
    /// distance is given only where it changes by `tol` at most over all of that, and where it is
    /// read within [`PIECES`] pieces.
    fn farthest(
        &self,
        run: &[Stretch<'_>],
        met: &[bool],
        reach: f64,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Farthest, Halt> {
        const UNREAD: Farthest = Farthest {
            by: None,
            open: false,
        };
        let past = |c: &Curve, p: [f64; 2]| over(c, p, self.from, self.away);
        let short = |c: &Curve, p: [f64; 2]| Ivl::from(reach) - over(c, p, self.from, self.into);
        // the run as far as it is less deep, and the distances from there to where it is so deep
        let mut clear: Vec<Stretch<'_>> = Vec::new();
        let mut may: Option<Ivl> = None;
        let mut reached = false;
        let mut made = 0;
        for (i, &(c, [a, b])) in run.iter().enumerate() {
            let mut left = vec![[a, b]];
            while let Some([s, e]) = left.pop() {
                pay_over(c, [s, e], budget, stop)?;
                let v = short(c, [s, e]);
                if v.lo > 0.0 && may.is_none() {
                    continue;
                }
                // so deep all over: the place is its first point at the latest
                let all = v.hi <= 0.0;
                let here = past(c, if all { [s, s] } else { [s, e] });
                if !all && here.hi - here.lo > 0.25 * tol {
                    let m = 0.5 * (s + e);
                    made += 1;
                    if made > PIECES || !here.hi.is_finite() || m == s || m == e {
                        return Ok(UNREAD);
                    }
                    left.push([m, e]);
                    left.push([s, m]);
                    continue;
                }
                if may.is_none() {
                    clear.push((c, [a, s]));
                }
                let held = may.map_or(here, |x| x.hull(here));
                if held.hi - held.lo > tol {
                    return Ok(UNREAD);
                }
                may = Some(held);
                reached = all || short(c, [e, e]).hi <= 0.0;
                if reached {
                    break;
                }
            }
            if !reached {
                if may.is_none() {
                    clear.push((c, [a, b]));
                }
                if met.get(i).is_some_and(|&met| met) {
                    may = may.or_else(|| Some(past(c, [b, b])));
                    reached = true;
                }
            }
            if reached {
                break;
            }
        }
        let all = |_: &Curve, _: [f64; 2]| Ivl::new(1.0, 1.0);
        let Some(read) = most(&clear, past, all, tol, budget, stop)? else {
            return Ok(UNREAD);
        };
        let at = may.unwrap_or(read);
        let (lo, hi) = (read.lo.max(at.lo).max(0.0), read.hi.max(at.hi).max(0.0));
        Ok(Farthest {
            by: (hi - lo <= tol).then_some(lo),
            open: !reached,
        })
    }

    /// Where the blend `reach` deep ends beside the run `run`, that leaves the end wall's plane and
    /// is followed by the open boundary `rest`; `None` where neither is established.
    fn settled(
        &self,
        run: &[Stretch<'_>],
        rest: Vec<Stretch<'_>>,
        reach: f64,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Settled>, Halt> {
        let all = |_: &Curve, _: [f64; 2]| Ivl::new(1.0, 1.0);
        let depth = |c: &Curve, p: [f64; 2]| over(c, p, self.from, self.into);
        let past = |c: &Curve, p: [f64; 2]| over(c, p, self.from, self.away);
        let less = |a: Ivl, b: f64| Ivl::from(b) - a;
        // the depths at which walls stand, and that at which the run last leaves the plane
        let Some(deep) = most(run, depth, all, tol, budget, stop)? else {
            return Ok(None);
        };
        let Some(left) = most(run, depth, |c, p| less(past(c, p), tol), tol, budget, stop)? else {
            return Ok(None);
        };
        // the boundary after the run, as far as it stays past the plane
        let mut open = Vec::new();
        for (c, [a, b]) in rest {
            let Some(back) = first_below(c, [a, b], past, tol, budget, stop)? else {
                return Ok(None);
            };
            open.push((c, [a, back.unwrap_or(b)]));
            if back.is_some() {
                break;
            }
        }
        let bare = {
            let Some(d) = most(&open, depth, all, tol, budget, stop)? else {
                return Ok(None);
            };
            Ivl::new(d.lo.min(reach), d.hi.min(reach)) - deep
        };
        let walled = deep - left;
        // (what `most` reads is known to a quarter of `tol` either side)
        if bare.hi <= 2.0 * tol {
            return Ok(Some(Settled::Walls));
        }
        if walled.hi <= 2.0 * tol {
            return Ok(Some(Settled::Plane));
        }
        // (both where the run and what is behind it take 2 `tol` of the depth or less: the two
        // ends then differ over that sliver alone)
        // behind the walls the face goes on: with them, where it lies within what they open and
        // takes no more of the blend's depth than they do. A limit chosen, not a boundary found:
        // the greatest depths alone do not tell what stands at each depth between
        // (how far out they stand is read as far as they first are at their deepest: a foot that
        // goes off level from there, along the wall's own back, stands before nothing deeper)
        let short = |c: &Curve, p: [f64; 2]| Ivl::from(deep.lo + tol) - depth(c, p);
        let mut walls = Vec::new();
        for &(c, [a, b]) in run {
            let Some(there) = first_below(c, [a, b], short, tol, budget, stop)? else {
                return Ok(None);
            };
            walls.push((c, [a, there.unwrap_or(b)]));
            if there.is_some() {
                break;
            }
        }
        let Some(stand) = most(&walls, past, all, tol, budget, stop)? else {
            return Ok(None);
        };
        let behind = |c: &Curve, p: [f64; 2]| depth(c, p) - (deep + Ivl::from(tol));
        let Some(out) = most(&open, past, behind, tol, budget, stop)? else {
            return Ok(None);
        };
        Ok((out.hi <= stand.lo + 2.0 * tol && bare.hi <= walled.lo).then_some(Settled::Walls))
    }
}

/// The greatest value of `value` over the stretches where `held` is not negative, enclosed to a
/// quarter of `tol`; the least number there is where it is negative throughout, `None` where it is
/// not read within [`PIECES`] pieces.
fn most(
    of: &[Stretch<'_>],
    value: impl Fn(&Curve, [f64; 2]) -> Ivl,
    held: impl Fn(&Curve, [f64; 2]) -> Ivl,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Ivl>, Halt> {
    let none = f64::NEG_INFINITY;
    let (mut found, mut upper) = (none, none);
    let mut left: Vec<Stretch<'_>> = Vec::new();
    for &(c, p) in of {
        pay(budget, stop)?;
        left.push((c, p));
        // the ends themselves, where a greatest value often lies
        for t in p {
            if held(c, [t, t]).lo >= 0.0 {
                found = found.max(value(c, [t, t]).lo);
            }
        }
    }
    let mut made = 0;
    while let Some((c, [a, b])) = left.pop() {
        pay_over(c, [a, b], budget, stop)?;
        let v = value(c, [a, b]);
        let h = held(c, [a, b]);
        if h.hi < 0.0 || v.hi <= found {
            continue;
        }
        let m = 0.5 * (a + b);
        if held(c, [m, m]).lo >= 0.0 {
            found = found.max(value(c, [m, m]).lo);
        }
        // a piece this short of what is found, or whose own values differ by no more
        if v.hi <= found + 0.25 * tol || v.hi - v.lo <= 0.25 * tol {
            upper = upper.max(v.hi);
            continue;
        }
        made += 1;
        if made > PIECES || !v.hi.is_finite() || m == a || m == b {
            return Ok(None);
        }
        left.push((c, [a, m]));
        left.push((c, [m, b]));
    }
    Ok(Some(Ivl::new(found, upper.max(found))))
}

/// The first parameter of the stretch `[a, b]` of `curve` at which `value` may be `tol` or less,
/// within the piece on which it changes by a quarter of `tol`; `Some(None)` where it is more
/// throughout, `None` where that is not read within [`PIECES`] pieces.
#[allow(clippy::option_option)]
fn first_below(
    curve: &Curve,
    [a, b]: [f64; 2],
    value: impl Fn(&Curve, [f64; 2]) -> Ivl,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Option<f64>>, Halt> {
    let mut left = vec![[a, b]];
    let mut made = 0;
    while let Some([a, b]) = left.pop() {
        pay_over(curve, [a, b], budget, stop)?;
        let v = value(curve, [a, b]);
        if v.lo > tol {
            continue;
        }
        if v.hi <= tol || v.hi - v.lo <= 0.25 * tol {
            return Ok(Some(Some(a)));
        }
        let m = 0.5 * (a + b);
        made += 1;
        if made > PIECES || !v.hi.is_finite() || m == a || m == b {
            return Ok(None);
        }
        left.push([m, b]);
        left.push([a, m]);
    }
    Ok(Some(None))
}

/// The curve of the edge's use `u`, from its first vertex to its last; `None` for a closed edge or
/// a degenerate one.
fn stretch(body: &Brep, (e, [from, to]): Use) -> Option<Stretch<'_>> {
    let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    if from == to {
        return None;
    }
    let at = body.vertex(from)?.point();
    let (a, b) = (interval.evaluate(0.0), interval.evaluate(1.0));
    let near = |t: f64| (curve.point(t) - at).length();
    Some((curve, if near(a) <= near(b) { [a, b] } else { [b, a] }))
}

/// Where the face is read from, by the picked edge's use `pick` that the walk starts from (its last
/// vertex as the walk runs, `ahead` where that is the loop's own way) and the foot after it.
fn seen_from(
    body: &Brep,
    plane: &Plane,
    [pick, foot]: [Option<Use>; 2],
    ahead: bool,
) -> Option<Seen> {
    let ((e, [_, end]), (foot, _)) = (pick?, foot?);
    let past = crate::round_into_wall::leaving(body, e, end)? * -1.0;
    let wall = crate::round_into_wall::leaving(body, foot, end)?;
    // a foot that runs on in the edge's own line (a rim that touches a wall) has no plane across
    // the edge: past its end is then along it
    let away = match (past - wall * past.dot(wall)).length_and_unit() {
        Some((across, away)) if across > IN_LINE => Vec3::from(away),
        _ => past,
    };
    // the face lies left of its loop, seen from where the plane's own normal points to
    let left = plane.frame().z().as_vec().cross(past);
    Some(Seen {
        from: body.vertex(end)?.point(),
        into: if ahead { left } else { left * -1.0 },
        away,
    })
}

/// Where the end of `pick` at `foot` on the plane face `face` is, with the unit directions in from the
/// edge and past the end wall's plane ([`Seen`]).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn seen_at(
    body: &Brep,
    (face, plane): (FaceId, &Plane),
    [foot, pick]: [EdgeId; 2],
    loops: &mut Loops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Vec3, Vec3)>, Halt> {
    let Some((uses, at)) = loops.of(body, face, budget, stop)?.of(pick) else {
        return Ok(None);
    };
    let n = uses.len();
    Ok([true, false].into_iter().find_map(|ahead| {
        let step = |i: usize| {
            let j = if ahead { at + i } else { at + n - i };
            let &(e, [a, b]) = uses.get(j % n)?;
            Some((e, if ahead { [a, b] } else { [b, a] }))
        };
        step(1).filter(|&(e, _)| n > 1 && e == foot)?;
        let seen = seen_from(body, plane, [step(0), step(1)], ahead)?;
        Some((seen.from, seen.into, seen.away))
    }))
}

/// The unit direction the edge `e` runs out of its far end in, as the walk runs it (`run`).
fn heading(body: &Brep, e: EdgeId, run: Option<Use>) -> Option<Vec3> {
    let (_, [_, end]) = run?;
    Some(crate::round_into_wall::leaving(body, e, end)? * -1.0)
}

/// Whether a point of the edge's curve `curve` over `interval` lies more than `tol` past the plane
/// through `from` of unit normal `away`, between the depths `tol` and `back` less `tol` along the
/// unit direction `into` from `start`. Read over the whole curve by enclosures, its extremes
/// included, so an edge split or kept as another kind of curve answers alike: `Some(false)` is proved,
/// every rounding taken in, and `Some(true)` is read at a point of it. `None` where neither is found within
/// [`PIECES`] pieces, or in a piece no number divides: each caller says what it takes that for.
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::too_many_arguments)]
pub(crate) fn comes_past(
    curve: &Curve,
    interval: Extent1d,
    (from, away): (Point3, Vec3),
    (start, into): (Point3, Vec3),
    back: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, Halt> {
    let mut left = vec![[interval.min(), interval.max()]];
    let mut made = 1;
    while let Some([a, b]) = left.pop() {
        pay_over(curve, [a, b], budget, stop)?;
        let past = over(curve, [a, b], from, away);
        let depth = over(curve, [a, b], start, into);
        if past.hi <= tol || depth.hi <= tol || depth.lo >= back - tol {
            continue;
        }
        let m = 0.5 * (a + b);
        let at = curve.point(m);
        let (p, d) = ((at - from).dot(away), (at - start).dot(into));
        let found = p > tol && d > tol && d < back - tol;
        if found {
            return Ok(Some(true));
        }
        if made >= PIECES || !(a < m && m < b) {
            return Ok(None);
        }
        left.push([a, m]);
        left.push([m, b]);
        made += 2;
    }
    Ok(Some(false))
}

#[cfg(test)]
#[path = "opening/tests.rs"]
mod tests;
