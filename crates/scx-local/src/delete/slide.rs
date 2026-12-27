// Written for solidcorex. Apache-2.0.
//! A junction that slides along a ridge ([`super::ridge`], PF9491), held to what the closure
//! moves: the stretch of the ridge one of its two edges gives up and the other takes over.

use super::{
    Candidate, Curve, EdgeId, EdgeShape, Edges, Extent1d, Extent3d, LocalDefect, LocalError,
    Point3, Run, VertexId, Work, absent, closure, enclose, extend, nth, pair_places,
};
use crate::replace::restarted;
use std::collections::BTreeMap;
use std::slice::from_ref;

#[cfg(test)]
pub(super) mod tests;

/// A junction that slides along a ridge: its run, its spoke and its rider, by their places in
/// the lists. As it moves from `v` to `T`, the stretch between them changes hands from one edge
/// to the other.
pub(super) struct Slid {
    pub(super) run: usize,
    pub(super) spoke: usize,
    pub(super) rider: usize,
}

/// What an edge of the junction gains or gives up: the stretch `over` of `curve`, in one piece
/// (a closed net curve is started again where the stretch runs through its ends).
#[derive(Debug)]
pub(super) struct Handed {
    pub(super) curve: Curve,
    pub(super) over: Extent1d,
    /// Where on `curve` the junction goes, one end of `over`.
    pub(super) to: f64,
    pub(super) grows: bool,
    pub(super) edge: EdgeId,
}

/// What the geometry of the two edges says of a slide.
#[derive(Debug)]
pub(super) enum Slide {
    /// They are one curve as far as the junction goes; the stretch as the one gives it up and as
    /// the other takes it, `None` where the junction stays within the tolerance.
    One(Option<Box<[Handed; 2]>>),
    /// They are not proved one curve there: a corner, which is kept.
    Parts,
    /// No stretch to ask about: no place to go to, or none that can be read on an edge.
    Unread,
}

/// Where the junctions go, and where earlier closures put theirs.
pub(super) type Moves<'a> = (
    &'a BTreeMap<VertexId, Point3>,
    &'a BTreeMap<VertexId, Point3>,
);

impl Slid {
    /// Whether the two edges are one curve from the junction to its place in `moved`: the
    /// stretches the closure moves ([`handed`]) are proved each to lie on the other, and one
    /// grows by what the other gives up. Two edges that part by less than shows beside the
    /// junction are a corner all the same.
    // perf: two extensions and two certified curve gaps a slid junction, and the closure once
    // more where the edges part.
    pub(super) fn holds(
        &self,
        work: &mut Work<'_, '_>,
        runs: &[Run],
        (spokes, riders): (Edges<'_>, Edges<'_>),
        moves: Moves<'_>,
    ) -> Result<Slide, LocalError> {
        let j = nth(runs, self.run)?.junction;
        let v = work.body.vertex(j).ok_or_else(|| absent(j.into()))?.point();
        let to = *moves.0.get(&j).ok_or(LocalDefect::Boundary)?;
        let Some(a) = handed(work, nth(spokes, self.spoke)?, j, to, moves)? else {
            return Ok(Slide::Unread);
        };
        let Some(b) = handed(work, nth(riders, self.rider)?, j, to, moves)? else {
            return Ok(Slide::Unread);
        };
        one_curve(work, [a, b], (v, to))
    }

    /// [`Slid::holds`] where the closure failed and gives the junction no place: asked for the
    /// first place each way along the ridge where an edge's curve meets a run beyond the
    /// junction's own two. The edges part where they do at every such place that can be read.
    pub(super) fn holds_nearby(
        &self,
        work: &mut Work<'_, '_>,
        runs: &[Run],
        (spokes, riders): (Edges<'_>, Edges<'_>),
        prior: &BTreeMap<VertexId, Point3>,
        corners: &[Point3; 8],
    ) -> Result<Slide, LocalError> {
        let j = nth(runs, self.run)?.junction;
        let v = work.body.vertex(j).ok_or_else(|| absent(j.into()))?.point();
        let spoke = nth(spokes, self.spoke)?;
        let own = [self.run, (self.run + 1) % runs.len()];
        // the first place with the spoke giving way, and with it growing
        let mut first: BTreeMap<bool, (f64, Point3)> = BTreeMap::new();
        for (_, r) in runs.iter().enumerate().filter(|(i, _)| !own.contains(i)) {
            let far = work.surface_of(r.face)?.clone();
            for c in [&spoke.1, &nth(riders, self.rider)?.1] {
                let on = match met(work, c, &far, v, corners) {
                    Ok(on) => on,
                    // no crossing decided there: none to hold the edges to
                    Err(e) if e.refused() => continue,
                    Err(e) => return Err(e),
                };
                for p in on {
                    let moved = BTreeMap::from([(j, p)]);
                    let Some(h) = handed(work, spoke, j, p, (&moved, prior))? else {
                        continue;
                    };
                    let far = h.over.length();
                    if first.get(&h.grows).is_none_or(|(t, _)| far < *t) {
                        first.insert(h.grows, (far, p));
                    }
                }
            }
        }
        let mut said = Slide::Unread;
        for (_, p) in first.into_values() {
            let moved = BTreeMap::from([(j, p)]);
            match self.holds(work, runs, (spokes, riders), (&moved, prior))? {
                one @ Slide::One(_) => return Ok(one),
                Slide::Parts => said = Slide::Parts,
                Slide::Unread => {}
            }
        }
        Ok(said)
    }

    /// Whether the ridge meets the fourth run, the one closure `cand` of four runs does not close
    /// it on, on the stretch `given` up. Run on from its junction the ridge lies on its two runs'
    /// faces only until then ([`super::met_first`]).
    ///
    /// Yes too where the order is not decided: the run is met within the tolerance of the place
    /// itself, the ridge runs along it, the crossing is not certified, or the stretch leaves the
    /// box it is sought in.
    // perf: one line or curve against a surface a slid junction of four runs.
    pub(super) fn passes_a_nearer(
        &self,
        work: &mut Work<'_, '_>,
        runs: &[Run],
        given: &Handed,
        cand: &Candidate,
        corners: &[Point3; 8],
    ) -> Result<bool, LocalError> {
        let Some(new) = cand.edges.first().filter(|_| runs.len() == 4) else {
            return Ok(false);
        };
        for i in [self.run + 2, self.run + 3].map(|i| i % 4) {
            if new.runs.contains(&i) {
                continue;
            }
            let s = work.surface_of(nth(runs, i)?.face)?.clone();
            match work.clear_of(&given.curve, (given.over, given.to), &s, corners) {
                Ok(true) => {}
                Ok(false) => return Ok(true),
                Err(e) if e.refused() => return Ok(true),
                Err(e) => return Err(e),
            }
        }
        Ok(false)
    }

    /// Whether the other two runs of four could close the gap with the junction gone the other
    /// way, back along the edge that `cand` has grow (`taken`), on it as it stands or at its far
    /// end. Two pairs of runs close the gap then and move the junction opposite ways, which
    /// decides for neither ([`super::met_first`]), though this one alone leaves every edge.
    ///
    /// A bevel across a round's end leaves a small triangle on each side. The bevel deleted
    /// alone, the end and the round meet at the triangles' far corners, which takes the triangles
    /// away; the triangles run on along the round and meet too, a hundred times as far. That body
    /// is sound and not the one meant. A fourth run whose surface crosses the ridge behind the
    /// junction is no such pair unless its own opposite run closes there with it.
    // perf: two lines or curves against a surface a slid junction of four runs.
    pub(super) fn could_go_back(
        &self,
        work: &mut Work<'_, '_>,
        runs: &[Run],
        spokes: Edges<'_>,
        taken: &Handed,
        cand: &Candidate,
        corners: &[Point3; 8],
    ) -> Result<bool, LocalError> {
        let Some(new) = cand.edges.first().filter(|_| runs.len() == 4) else {
            return Ok(false);
        };
        let other = usize::from(new.runs.contains(&0));
        let Some(places) = pair_places(work, runs, spokes, corners, other)? else {
            return Ok(false);
        };
        let side = usize::from(self.run != other && self.run != other + 1);
        let body = work.body;
        let g = body
            .edge(taken.edge)
            .ok_or_else(|| absent(taken.edge.into()))?
            .geometry();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            return Ok(false);
        };
        for &p in &nth(&places, side)?.1 {
            let on = *work.foot_within(curve, p, Some(interval))?.foot();
            if on.distance <= work.tol && work.on_run(curve, interval, on.at) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The places where `c` meets `far`, nearest `v` first.
fn met(
    work: &mut Work<'_, '_>,
    c: &Curve,
    far: &super::Surface,
    v: Point3,
    corners: &[Point3; 8],
) -> Result<Vec<Point3>, LocalError> {
    #[cfg(test)]
    if let Some(e) = tests::enter(work.stop, tests::Step::Place) {
        return Err(e);
    }
    work.hits(c, far, v, corners)
}

/// Whether the two edges' stretches `pair`, each from the junction's old place to its new one
/// (`ends`), are one curve.
pub(super) fn one_curve(
    work: &mut Work<'_, '_>,
    pair: [Handed; 2],
    ends: (Point3, Point3),
) -> Result<Slide, LocalError> {
    let tol = work.tol;
    // Both stretches whole in a box no wider than the tolerance: nothing to tell apart.
    let mut all = Extent3d::hull([ends.0, ends.1]).ok_or(LocalDefect::NoBox)?;
    for h in &pair {
        all = all.union(enclose(&h.curve, h.over.min(), h.over.max())?);
    }
    if all.max_distance(&all) <= tol {
        return Ok(Slide::One(None));
    }
    let [a, b] = pair;
    if a.grows == b.grows
        || a.curve.point(a.to).distance(ends.1) > tol
        || b.curve.point(b.to).distance(ends.1) > tol
        || !work.lies_along(&a.curve, a.over, &b.curve, b.over)?
        || !work.lies_along(&b.curve, b.over, &a.curve, a.over)?
    {
        return Ok(Slide::Parts);
    }
    Ok(Slide::One(Some(Box::new(if a.grows {
        [b, a]
    } else {
        [a, b]
    }))))
}

/// The stretch edge `e` gains or gives up as its end `j` goes to `to`: from that end of its old
/// run to that end of the run the closure gives it ([`extend`]), the two read on the closure's
/// curve on one turn. An edge the closure can give no run, as nothing is left of it, gives up
/// all as far as `to`. `None` where the old run can't be read on that curve, or the stretch is a
/// whole turn.
fn handed(
    work: &mut Work<'_, '_>,
    on: &(EdgeId, Curve),
    j: VertexId,
    to: Point3,
    (moved, prior): Moves<'_>,
) -> Result<Option<Handed>, LocalError> {
    let e = on.0;
    let new = match extend(work, from_ref(on), moved, prior) {
        Ok(all) => all.and_then(|mut all| all.remove(&e)),
        Err(e) if e.refused() => None,
        Err(e) => return Err(e),
    };
    let g = work
        .body
        .edge(e)
        .ok_or_else(|| absent(e.into()))?
        .geometry();
    let EdgeShape::Curve {
        curve: own,
        interval,
    } = &g.shape
    else {
        return Ok(None);
    };
    let at_end = g.ends[1] == j;
    let end = |x: Extent1d| if at_end { x.max() } else { x.min() };
    let (curve, new) = match new {
        Some((c, x)) => (c, Some(x)),
        None => (on.1.clone(), None),
    };
    let turn = turn(&curve, work.tol);
    let old = if *own == curve {
        *interval
    } else {
        let mut at = [0.0; 3];
        for (x, t) in at
            .iter_mut()
            .zip([interval.min(), interval.mid(), interval.max()])
        {
            *x = work.foot_on(&curve, own.point(t))?.foot().at;
        }
        let [a, m, b] = at;
        let [m, b] = turn.map_or([m, b], |per| [m, b].map(|t| a + (t - a).rem_euclid(per)));
        match Extent1d::new(a, b) {
            Some(x) if a <= m && m <= b => x,
            _ => return Ok(None),
        }
    };
    let was = end(old);
    let goes = match (new, turn) {
        (Some(x), Some(per)) => end(x) + ((old.mid() - x.mid()) / per).round() * per,
        (Some(x), None) => end(x),
        (None, turn) => {
            let t = work.foot_on(&curve, to)?.foot().at;
            match turn {
                Some(per) if at_end => was - (was - t).rem_euclid(per),
                Some(per) => was + (t - was).rem_euclid(per),
                None => t,
            }
        }
    };
    let grows = if at_end { goes > was } else { goes < was };
    Ok(
        in_one(&curve, (was, goes), work.tol).map(|(curve, over, to)| Handed {
            curve,
            over,
            to,
            grows,
            edge: e,
        }),
    )
}

/// Once round `c` in its parameter, where it closes: its period, or its domain where its ends
/// are one place.
fn turn(c: &Curve, tol: f64) -> Option<f64> {
    c.domain()
        .period()
        .or_else(|| closure(c, tol).map(|d| d.length()))
}

/// `c` from `was` to `goes` in one piece: the curve, the stretch and where `goes` is on it. A
/// curve that closes on a point with no period is started again half a turn from the stretch where
/// that runs through its ends.
///
/// A stretch within such a curve's own domain is taken as it is, the whole domain too: a short open
/// bow whose ends lie within the tolerance reads as closed and may be handed over whole. A whole
/// turn that starts elsewhere, or a whole period, is `None`.
pub(super) fn in_one(
    c: &Curve,
    (was, goes): (f64, f64),
    tol: f64,
) -> Option<(Curve, Extent1d, f64)> {
    let over = Extent1d::new(was.min(goes), was.max(goes))?;
    let shut = closure(c, tol);
    if shut.is_some_and(|d| d.min() <= over.min() && over.max() <= d.max()) {
        return Some((c.clone(), over, goes));
    }
    if turn(c, tol).is_some_and(|per| over.length() >= per) {
        return None;
    }
    let Some(d) = shut else {
        return Some((c.clone(), over, goes));
    };
    let per = d.length();
    let start = over.mid() - 0.5 * per;
    let back = ((start - d.min()) / per).floor() * per;
    let again = restarted(c, start - back, tol)?;
    let over = Extent1d::new(over.min() - back, over.max() - back)?;
    Some((again, over, goes - back))
}
