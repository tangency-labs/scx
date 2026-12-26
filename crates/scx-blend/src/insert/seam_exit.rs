// Written for solidcorex. Apache-2.0.
//! Where a support's seam that ends on a blended chain leaves the strip the blend takes (row
//! `PF7074`). The seam's foot is a vertex of the chain where two links run on smoothly
//! ([`JoinKind::Plain`]), so it lies inside the removed strip. The strip's border on the
//! support is the chain's rails, and the seam may leave it across any of them: a rail of its
//! own two links, or one further along (a sphere's seam meeting the junction loop of a box
//! just short of the box's rounded upright edge leaves across that corner's rail).
//!
//! Every rail of the chain on the seam's face is read, on the one reading of a seam
//! ([`scx_brep::seam::SeamPiece::meets`]), before anything is written. The seam is not moved: its one
//! transversal crossing from the strip into the kept face is where it ends from then on.
//!
//! It ends at a rail's own end only where that end stands on the seam, within the zone of it, and
//! the rail between the crossing and the end is proved to stay so. A crossing farther from an
//! end than that is a vertex of its own, however short the edge between them. None, several, or
//! a touch of what is kept of the seam refuses by name.

use super::seam_foot::FootCut;
use super::{
    CornerKind, EdgeId, FaceId, FaceRail, Insert, InsertError, JoinKind, Point3, VertexId, spend,
};
use crate::geom::BlendFace;
use core::cell::OnceCell;
use scx_brep::seam::{
    Bound, Contacts, Found, Met, OnWall, SeamEdge, Stand, Turn, Unread, seam_edges,
};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_surface::{Aim, GapError, Short, curve_curve_gap};
use std::collections::{BTreeMap, BTreeSet};

/// Where on a rail a seam leaves the strip.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum At {
    /// Inside its run, at this parameter: the rail is cut there.
    Inside(f64),
    /// At its start (0) or end (1), whose vertex the seam takes.
    End(usize),
}

/// A seam's one exit from the strip of its chain.
#[derive(Debug, Clone)]
pub(super) struct SeamExit {
    /// The seam's edge at the chain, and the chain's vertex it ends at.
    pub(super) foot: (EdgeId, VertexId),
    /// The rail it leaves across: its chain, face and side.
    pub(super) rail: [usize; 3],
    pub(super) at: At,
    /// The piece of the seam that leaves (`foot`'s own unless the seam is split inside the
    /// strip), and that piece's vertex on the strip's side.
    pub(super) leaves: (EdgeId, VertexId),
    /// The pieces wholly inside the strip, each with its far vertex: they go.
    pub(super) gone: Vec<(EdgeId, VertexId)>,
    /// What it owes where a rail read to find it was not decided by proof ([`owes`]).
    pub(super) owed: Option<Owed>,
}

/// What [`Insert::seam_exits`] read before anything is written.
#[derive(Debug, Default)]
pub(super) struct SeamExits {
    /// Each seam read, by its edge and vertex on the chain: no other search looks for it.
    read: Vec<(EdgeId, VertexId)>,
    exits: Vec<SeamExit>,
}

impl SeamExits {
    /// Whether the seam `x` ending at `v` was read here.
    pub(super) fn holds(&self, x: EdgeId, v: VertexId) -> bool {
        self.read.contains(&(x, v))
    }

    /// The exits across one rail.
    pub(super) fn across(&self, rail: [usize; 3]) -> impl Iterator<Item = &SeamExit> {
        self.exits.iter().filter(move |e| e.rail == rail)
    }

    /// The exit of a seam ending at `v` that `on` holds of.
    pub(super) fn at(&self, v: Option<VertexId>, on: impl Fn(EdgeId) -> bool) -> Option<&SeamExit> {
        self.exits
            .iter()
            .find(|e| Some(e.foot.1) == v && on(e.foot.0))
    }

    /// The exit of seam `x` ending at `v`.
    pub(super) fn of(&self, x: EdgeId, v: VertexId) -> Option<&SeamExit> {
        self.exits.iter().find(|e| e.foot == (x, v))
    }
}

/// What two readings owe together: the first's, unless only the second owes, or the first owes no
/// more than a rail's own gap ([`Owed::RailEnd`]) and the second something else.
fn owes(a: Option<Owed>, b: Option<Owed>) -> Option<Owed> {
    match (a, b) {
        (None | Some(Owed::RailEnd), Some(b)) => Some(b),
        (a, _) => a,
    }
}

/// One rail read against one piece of a seam: what it owes, `None` where it is proved.
struct Reading {
    owed: Option<Owed>,
}

/// A place on the seam, going from its foot: the piece of its run, and how far along that piece in
/// its parameter. The vertex two pieces share is the later one's start.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
struct Along(usize, f64);

/// A place on the seam, and the vertex between two of its pieces where it is that.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Place {
    along: Along,
    joint: Option<VertexId>,
}

/// One end of a rail that stands on the seam.
#[derive(Debug, Clone, Copy)]
struct Standing {
    point: Point3,
    place: Place,
    rail: [usize; 3],
    end: usize,
    /// The chain's vertex the end is made at: the next rail's end there has the same.
    key: VertexId,
    /// Whether the face's loop arrives at the seam by this end, or leaves it.
    arrives: bool,
    /// The side the rail runs on beside the end: positive where the kept face lies ahead.
    side: f64,
}

/// One passage of the strip's border over the seam.
#[derive(Debug, Clone, Copy)]
struct Passage {
    point: Point3,
    place: Place,
    rail: [usize; 3],
    at: At,
    /// The chain's vertex of the rail's end it is at, where it is at one.
    key: Option<VertexId>,
    /// From the strip into the kept face, going along the seam from its foot.
    out: bool,
}

/// One place where the strip's border comes to the seam and goes back to the side it came from.
#[derive(Debug, Clone, Copy)]
struct Touched {
    point: Point3,
    along: Along,
    /// The chain's vertex, where two rails' ends make it.
    key: Option<VertexId>,
}

/// What the rails of a strip do with one seam.
#[derive(Debug, Default)]
struct Border {
    standing: Vec<Standing>,
    passed: Vec<Passage>,
    touched: Vec<Touched>,
}

impl Border {
    /// The one passage out of the strip, points within `reach` being one. `None` where there is
    /// none, or several, or the border touches what is kept of the seam past it, a point neither
    /// would have a vertex at. (What it touches nearer the foot goes.)
    fn one_exit(mut self, reach: f64) -> Option<Passage> {
        self.at_ends(reach)?;
        let mut places: Vec<Passage> = Vec::new();
        for p in self.passed {
            // one passage read on both pieces at the vertex they share
            if !places.iter().any(|q| {
                q.place.joint.is_some()
                    && q.place.joint == p.place.joint
                    && (q.rail, q.key, q.out) == (p.rail, p.key, p.out)
                    && q.point.distance(p.point) <= reach
            }) {
                places.push(p);
            }
        }
        let [p] = places[..] else {
            return None;
        };
        let touches_kept = self.touched.iter().any(|t| {
            !(t.key.is_some() && t.key == p.key)
                && (t.along >= p.place.along || t.point.distance(p.point) <= reach)
        });
        (p.out && !touches_kept).then_some(p)
    }

    /// The two rails' ends at one vertex of the chain are one place: a passage where the border
    /// changes sides there, else a touch, which is no exit. `None` where that is not decided:
    /// one of the two is off the seam, they stand apart or on two pieces, or one runs along it.
    fn at_ends(&mut self, reach: f64) -> Option<()> {
        let standing = core::mem::take(&mut self.standing);
        let mut ends: Vec<Standing> = Vec::new();
        for s in standing {
            match ends.iter().find(|e| (e.rail, e.end) == (s.rail, s.end)) {
                None => ends.push(s),
                // read on both pieces at the vertex they share, the side the same
                Some(e)
                    if e.place.joint.is_some()
                        && e.place.joint == s.place.joint
                        && (e.side > 0.0, e.side < 0.0) == (s.side > 0.0, s.side < 0.0) => {}
                Some(_) => return None,
            }
        }
        while let Some(one) = ends.pop() {
            let (here, rest): (Vec<_>, Vec<_>) = ends.into_iter().partition(|e| e.key == one.key);
            ends = rest;
            let (a, b) = match here.as_slice() {
                [other] if one.arrives && !other.arrives => (one, *other),
                [other] if other.arrives && !one.arrives => (*other, one),
                _ => return None,
            };
            if a.side == 0.0
                || b.side == 0.0
                || a.place.along.0 != b.place.along.0
                || a.point.distance(b.point) > reach
            {
                return None;
            }
            if (a.side > 0.0) == (b.side > 0.0) {
                self.touched.extend([a, b].map(|s| Touched {
                    point: s.point,
                    along: s.place.along,
                    key: Some(s.key),
                }));
            } else {
                self.passed.push(Passage {
                    point: a.point,
                    place: a.place,
                    rail: a.rail,
                    at: At::End(a.end),
                    key: Some(a.key),
                    out: b.side > 0.0,
                });
            }
        }
        Some(())
    }
}

/// The pieces of a seam from its foot, each with the vertex it starts from.
struct Run<'a>(&'a [SeamEdge], Vec<VertexId>);

impl Run<'_> {
    /// Where `stand` on piece `i` is, going from the foot. `None` where the run has no such piece.
    fn place(&self, i: usize, stand: Stand) -> Option<Place> {
        let (s, &start) = (self.0.get(i)?, self.1.get(i)?);
        let its = s.piece.interval();
        let turned = s.ends[0] != start;
        let along = |t: f64| Along(i, if turned { its.max() - t } else { t - its.min() });
        Some(match stand {
            Stand::Inside(t) => Place {
                along: along(t),
                joint: None,
            },
            Stand::End(k) if (k == 1) == turned => Place {
                along: Along(i, 0.0),
                joint: (i > 0).then_some(start),
            },
            // its far end: the next piece's start, where there is one
            Stand::End(_) => match self.1.get(i + 1) {
                Some(&next) => Place {
                    along: Along(i + 1, 0.0),
                    joint: Some(next),
                },
                None => Place {
                    along: Along(i, its.length()),
                    joint: None,
                },
            },
        })
    }
}

impl Insert<'_> {
    /// Each seam's exit from its chain's strip, over every chain of `all`.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where a rail's crossings with a seam are not decided, the
    /// seam does not leave the strip exactly once, or the kept seam touches the strip's border.
    pub(super) fn seam_exits(
        &self,
        all: &[Vec<BlendFace>],
        budget: &mut Budget,
    ) -> Result<SeamExits, InsertError> {
        let mut out = SeamExits::default();
        // perf: both are made for the first seam that asks, and most blends have none
        let turns = OnceCell::new();
        for (chain, got) in all.iter().enumerate() {
            let strip = OnceCell::new();
            let mut joins: Vec<VertexId> = Vec::new();
            let mut closed = Vec::new();
            for f in got {
                let Some(ends) = self.old_ends(f) else {
                    continue;
                };
                if ends[0] == ends[1] {
                    closed.push(ends[0]);
                }
                joins.extend(self.all_ends(f));
            }
            joins.sort_unstable();
            joins.dedup();
            // a closed edge's rail is split at its own vertex (row BL33)
            joins.retain(|v| !closed.contains(v));
            for v in joins {
                let join =
                    (self.plan.corner(v)).filter(|c| c.kind() == CornerKind::Join(JoinKind::Plain));
                let others = match join {
                    Some(corner) => corner.others().to_vec(),
                    // no corner of the plan, but the vertex a seam parts a pair at (row PF7118)
                    None => self.beside_pair(got, v),
                };
                for x in others {
                    if self.rolls.removes(x)
                        || self.rolls.sliver_reend(x, v).is_some()
                        || self.back_over(x, v).is_some()
                        || self.rolled_past(v, x).is_some()
                    {
                        continue;
                    }
                    let Some((face, run)) = self.seam_run(x, v) else {
                        continue;
                    };
                    spend(budget, self.stop)?;
                    let strip = strip.get_or_init(|| {
                        self.strip(all, chain, turns.get_or_init(|| self.turns(all)))
                    });
                    if let Some(exit) = self.seam_exit(strip, (x, v), face, &run, budget)? {
                        out.read.push((x, v));
                        out.exits.push(exit);
                    }
                }
            }
        }
        Ok(out)
    }

    /// The cuts `feet` for seams whose feet go (row `PF7121`), without those that are the place
    /// a seam's exit was read at already: the same rail, within the zone.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where the two readings end one seam at two places.
    pub(super) fn feet_beside_exits(
        &self,
        feet: Vec<FootCut>,
        all: &[Vec<BlendFace>],
    ) -> Result<Vec<FootCut>, InsertError> {
        let zone = self.body.resolution().zone().mm();
        let mut out = Vec::with_capacity(feet.len());
        for c in feet {
            let exit = self.exits.exits.iter().find(|e| {
                e.foot.0 == c.seam || e.leaves.0 == c.seam || e.gone.iter().any(|g| g.0 == c.seam)
            });
            let Some(e) = exit else {
                out.push(c);
                continue;
            };
            let [chain, i, j] = c.rail;
            let link = all.get(chain).and_then(|got| got.get(i));
            let same = e.rail == c.rail
                && link.and_then(|f| f.rails().get(j)).is_some_and(|r| {
                    let t = match e.at {
                        At::Inside(t) => t,
                        At::End(0) => r.over().min(),
                        At::End(_) => r.over().max(),
                    };
                    r.curve().point(t).distance(r.curve().point(c.t)) <= zone
                });
            if !same {
                let face = (self.draft.edge(c.seam)).and_then(|e| e.fins().next().map(|f| f.face));
                let (Some(face), Some(link)) = (face, link) else {
                    return Err(InsertError::Trim {
                        edge: c.seam,
                        vertex: c.foot,
                    });
                };
                return Err(InsertError::SeamUndecided {
                    face,
                    seam: c.seam,
                    edge: link.lead(),
                });
            }
        }
        Ok(out)
    }

    /// The chains whose rails border one strip with those of `chain`: itself, and each chain that
    /// goes on from one of them at a Turn, where the two rounds' rails end at one mitre. A seam
    /// whose foot is within a round of the corner leaves across the next chain's rail.
    fn strip<'b>(
        &self,
        all: &'b [Vec<BlendFace>],
        chain: usize,
        turns: &BTreeMap<VertexId, Vec<usize>>,
    ) -> Vec<(usize, &'b [BlendFace])> {
        let mut on = vec![chain];
        let mut held = BTreeSet::from([chain]);
        let mut next = 0;
        while let Some(got) = on.get(next).and_then(|&k| all.get(k)) {
            next += 1;
            for v in self.ends_of(got) {
                for &k in turns.get(&v).into_iter().flatten() {
                    if held.insert(k) {
                        on.push(k);
                    }
                }
            }
        }
        on.into_iter()
            .filter_map(|k| Some((k, all.get(k)?.as_slice())))
            .collect()
    }

    /// The edges that end at `v` beside a pair of `got`'s that a seam parts there: none where `v`
    /// is no such vertex.
    pub(super) fn beside_pair<'b>(
        &self,
        got: impl IntoIterator<Item = &'b BlendFace>,
        v: VertexId,
    ) -> Vec<EdgeId> {
        // the body's own ends: the draft's edges may be in the blend's hands by now
        let parted = got.into_iter().find(|f| {
            f.edges().single().is_none()
                && (f.edges().ends(self.body)).is_some_and(|ends| !ends.contains(&v))
                && (f.edges().iter().filter_map(|e| self.body.edge(e)))
                    .any(|e| e.ends().contains(&v))
        });
        let Some((f, at)) = parted.zip(self.body.vertex(v)) else {
            return Vec::new();
        };
        (at.edges().map(scx_brep::Edge::id))
            .filter(|&e| !f.covers(e))
            .collect()
    }

    /// The ends of a chain's edges.
    fn ends_of<'b>(&'b self, got: &'b [BlendFace]) -> impl Iterator<Item = VertexId> + 'b {
        got.iter().flat_map(move |f| self.all_ends(f))
    }

    /// The chains that end at each Turn.
    fn turns(&self, all: &[Vec<BlendFace>]) -> BTreeMap<VertexId, Vec<usize>> {
        let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (k, got) in all.iter().enumerate() {
            for v in self.ends_of(got) {
                if (self.plan.corner(v)).is_some_and(|c| c.kind() == CornerKind::Turn) {
                    at.entry(v).or_default().push(k);
                }
            }
        }
        at
    }

    /// The seam from edge `x` at its end `v`, on into the pieces a vertex of the seam alone
    /// splits it in, and its face. `None` where `x` is no seam.
    fn seam_run(&self, x: EdgeId, v: VertexId) -> Option<(FaceId, Vec<SeamEdge>)> {
        let e = self.draft.edge(x)?;
        let mut fins = e.fins().map(|f| f.face);
        let (face, twin) = (fins.next()?, fins.next()?);
        if face != twin || fins.next().is_some() || e.ends()[0] == e.ends()[1] {
            return None;
        }
        let pieces = seam_edges(self.draft, face, self.body.resolution().zone().mm()).ok()?;
        let mut run: Vec<SeamEdge> = Vec::new();
        let (mut at, mut next) = (v, x);
        loop {
            let s = pieces.iter().find(|s| s.edge == next)?;
            if s.slit {
                return None;
            }
            let far = if s.ends[0] == at {
                s.ends[1]
            } else {
                s.ends[0]
            };
            run.push(s.clone());
            let on: Vec<EdgeId> = self
                .draft
                .vertex(far)?
                .edges()
                .map(scx_brep::Edge::id)
                .collect();
            // on through a vertex only the seam's two pieces end at
            let more = match on.as_slice() {
                [a, b] if a != b => pieces
                    .iter()
                    .map(|s| s.edge)
                    .find(|e| on.contains(e) && !run.iter().any(|r| r.edge == *e)),
                _ => None,
            };
            let Some(more) = more else {
                return Some((face, run));
            };
            (at, next) = (far, more);
        }
    }

    /// The one exit of the seam `run` of `face` from the `strip` of its chains. `None` where no
    /// rail of the strip lies on `face`: the seam is not this reading's.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where it has none or several: a seam that starts inside the
    /// strip and is found to cross nothing has no place to end.
    fn seam_exit(
        &self,
        strip: &[(usize, &[BlendFace])],
        (x, v): (EdgeId, VertexId),
        face: FaceId,
        run: &[SeamEdge],
        budget: &mut Budget,
    ) -> Result<Option<SeamExit>, InsertError> {
        let undecided = |edge: EdgeId| InsertError::SeamUndecided {
            face,
            seam: x,
            edge,
        };
        // the vertex each piece starts from, going from the foot
        let mut from = Vec::with_capacity(run.len());
        let mut at = v;
        for s in run {
            from.push(at);
            at = if s.ends[0] == at {
                s.ends[1]
            } else {
                s.ends[0]
            };
        }
        let run = Run(run, from);
        let mut border = Border::default();
        let (mut owed, mut any) = (None, false);
        let links = strip
            .iter()
            .flat_map(|&(chain, got)| got.iter().enumerate().map(move |(i, f)| (chain, i, f)));
        for (chain, i, f) in links {
            for (j, r) in f.rails().iter().enumerate() {
                if r.is_pole() || r.face() != face {
                    continue;
                }
                any = true;
                for piece in 0..run.0.len() {
                    let read = self
                        .read_rail(([chain, i, j], f, r), (piece, &run), &mut border, budget)?
                        .ok_or_else(|| undecided(f.lead()))?;
                    owed = owes(owed, read.owed);
                }
            }
        }
        if !any {
            return Ok(None);
        }
        let p = border.one_exit(self.reach).ok_or_else(|| undecided(x))?;
        let piece = p.place.along.0;
        let (Some(last), Some(&start)) = (run.0.get(piece), run.1.get(piece)) else {
            return Err(undecided(x));
        };
        let gone = run
            .0
            .iter()
            .zip(run.1.iter().skip(1))
            .take(piece)
            .map(|(s, &far)| (s.edge, far))
            .collect();
        Ok(Some(SeamExit {
            foot: (x, v),
            rail: p.rail,
            at: p.at,
            leaves: (last.edge, start),
            gone,
            owed,
        }))
    }

    /// Whether rail `r` between its parameters `a` and `b` stays within the zone of the piece `s`
    /// of the seam, proved either way; `None` where neither is.
    // perf: one gap search, only for a crossing beside an end that stands on the seam
    fn stays_within(
        &self,
        r: &FaceRail,
        (a, b): (f64, f64),
        s: &SeamEdge,
        budget: &mut Budget,
    ) -> Result<Option<bool>, InsertError> {
        let Some(over) = Extent1d::new(a.min(b), a.max(b)) else {
            return Ok(None);
        };
        let zone = self.body.resolution().zone().mm();
        let (seam, its) = (s.piece.curve(), s.piece.interval());
        let near = Aim::near(zone);
        match curve_curve_gap(r.curve(), &over, seam, &its, near, budget, self.stop) {
            Ok(gap) => Ok(gap.exceeds(zone).map(|past| !past)),
            Err(GapError::Undecided { why, reached }) => match why {
                Short::Stopped => Err(InsertError::Stopped),
                Short::Exhausted(e) => Err(e.into()),
                _ => Ok(reached.exceeds(zone).map(|past| !past)),
            },
            Err(_) => Ok(None),
        }
    }

    /// Reads one rail against one piece of the seam `run`: its passages and touches, and its ends
    /// that stand on the piece. What the reading owes where it is not proved (a rail's own gap
    /// unproved: [`Owed::RailEnd`]); `None` where undecided.
    fn read_rail(
        &self,
        (rail, f, r): ([usize; 3], &BlendFace, &FaceRail),
        (piece, run): (usize, &Run<'_>),
        border: &mut Border,
        budget: &mut Budget,
    ) -> Result<Option<Reading>, InsertError> {
        spend(budget, self.stop)?;
        let (Some(s), Some(&start)) = (run.0.get(piece), run.1.get(piece)) else {
            return Ok(None);
        };
        let Some(keys) = self
            .old_ends(f)
            .map(|[a, b]| super::seam_keys(f, if f.against { [b, a] } else { [a, b] }))
        else {
            return Ok(None);
        };
        let over = r.over();
        let on_wall = OnWall {
            curve: r.curve(),
            pcurve: r.on_support(),
            over,
            gap: match (r.bound(), f.sampled()) {
                (None, _) => Bound::Unknown,
                // a closed form's 0 on a net states no measure ([`FaceRail::bound`])
                (Some(b), None) if b == 0.0 && r.closed_form() && f.exact().is_none() => {
                    Bound::Unknown
                }
                (Some(b), None) => Bound::Proved(b),
                (Some(b), Some(_)) => Bound::Sampled(b),
            },
            // no end of a rail is a vertex of the seam yet
            held: [None; 2],
        };
        let first = s.piece.meets(&on_wall, budget, self.stop);
        // perf: where the rail's gap alone is in doubt (too loose, not known, or measured at
        // samples: main's closed forms on a net state none, a rail traced sampled no proved one)
        // it is measured against its curve, by proof, and the rail read once more
        let near = match &first {
            Ok(Met::Undecided(u))
                if (u.unproved.as_ref()).is_none_or(|u| u.as_pcurve || u.owed.is_none()) =>
            {
                s.piece.gap_of(&on_wall, budget, self.stop)
            }
            _ => Ok(None),
        };
        let read = match near {
            Ok(None) => first,
            Ok(Some(gap)) => {
                let gap = Bound::Proved(gap);
                (s.piece).meets(&OnWall { gap, ..on_wall }, budget, self.stop)
            }
            Err(e) => Err(e),
        };
        let (found, owed) = match read {
            Ok(Met::Miss) => return Ok(Some(Reading { owed: None })),
            Ok(Met::Contacts(c)) => (c, None),
            // taken in either mode, and owed: no proof stands beside it yet
            Ok(Met::Undecided(u)) => {
                let Some(u) = u.unproved else {
                    return Ok(None);
                };
                let owed = Some(u.owed.unwrap_or(Owed::RailEnd));
                match u.found {
                    Found::Miss => return Ok(Some(Reading { owed })),
                    Found::Contacts(c) => (c, owed),
                }
            }
            Err(Unread::Stopped) => return Err(InsertError::Stopped),
            Err(Unread::Exhausted) => {
                // the budget's own refusal
                budget.charge(budget.remaining().saturating_add(1))?;
                return Ok(None);
            }
        };
        let Contacts {
            events,
            ends: on,
            along,
        } = found;
        if !along.is_empty() {
            return Ok(None);
        }
        let Some(back) = self.loop_runs_back(f, r.face()) else {
            return Ok(None);
        };
        let ends = [over.min(), over.max()].map(|t| r.curve().point(t));
        // the piece's sides are told along it, from its start
        let turned = s.ends[0] != start;
        let foot = usize::from(turned);
        for e in &events {
            let point = r.curve().point(e.t);
            let Some(place) = run.place(piece, e.stand) else {
                return Ok(None);
            };
            let Turn::Cross { ahead } = e.turn else {
                border.touched.push(Touched {
                    point,
                    along: place.along,
                    key: None,
                });
                continue;
            };
            // through the foot itself, a vertex the rails go round
            if e.stand == Stand::End(foot) && piece == 0 {
                return Ok(None);
            }
            // where the rail runs on from here to an end that itself stands on the seam, and
            // never leaves the zone of it on the way, what lies between is no face: the seam ends
            // at the rail's end. However near an end is, it is not that end's without both
            let next = [events.first(), events.last()];
            let mut at = At::Inside(e.t);
            for (k, end) in [over.min(), over.max()].into_iter().enumerate() {
                if on.get(k).is_none_or(Option::is_none)
                    || next.get(k).copied().flatten().is_none_or(|n| n.t != e.t)
                {
                    continue;
                }
                match (self.stays_within(r, (end, e.t), s, budget)?, at) {
                    (Some(true), At::Inside(_)) => at = At::End(k),
                    (Some(false), _) => {}
                    // the whole rail is within the zone, or the stretch is not told
                    (Some(true), At::End(_)) | (None, _) => return Ok(None),
                }
            }
            border.passed.push(Passage {
                point,
                place,
                rail,
                at,
                key: match at {
                    At::Inside(_) => None,
                    At::End(k) => keys.get(k).copied(),
                },
                out: (ahead != back) != turned,
            });
        }
        for (end, ((on, point), key)) in on.iter().zip(ends).zip(keys).enumerate() {
            if let Some(on) = on {
                let Some(place) = run.place(piece, on.stand) else {
                    return Ok(None);
                };
                border.standing.push(Standing {
                    point,
                    place,
                    rail,
                    end,
                    key,
                    arrives: (end == 1) != back,
                    side: if turned { -on.side } else { on.side },
                });
            }
        }
        Ok(Some(Reading { owed }))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::{Along, At, Border, Passage, Place, Point3, Standing, Touched, VertexId};
    use scx_brep::Draft;
    use scx_brep::record::VertexRecord;

    const REACH: f64 = 4e-5;

    fn vertices<const N: usize>() -> [VertexId; N] {
        let mut d = Draft::new();
        [(); N].map(|()| {
            d.add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
                .unwrap()
        })
    }

    fn at(x: f64) -> Point3 {
        Point3::new(x, 0.0, 0.0)
    }

    /// A passage inside rail `rail`, `along` piece `piece` of the seam (which runs along x).
    fn passage(
        rail: usize,
        (piece, along): (usize, f64),
        joint: Option<VertexId>,
        out: bool,
    ) -> Passage {
        Passage {
            point: at(10.0 * piece as f64 + along),
            place: Place {
                along: Along(piece, along),
                joint,
            },
            rail: [0, rail, 0],
            at: At::Inside(0.5),
            key: None,
            out,
        }
    }

    /// The end of rail `rail` that arrives at (else leaves) chain vertex `key`, `x` along the seam.
    fn end(rail: usize, key: VertexId, x: f64, arrives: bool, side: f64) -> Standing {
        Standing {
            point: at(x),
            place: Place {
                along: Along(0, x),
                joint: None,
            },
            rail: [0, rail, 0],
            end: usize::from(arrives),
            key,
            arrives,
            side,
        }
    }

    fn border(passed: &[Passage], standing: &[Standing]) -> Border {
        Border {
            standing: standing.to_vec(),
            passed: passed.to_vec(),
            touched: Vec::new(),
        }
    }

    #[test]
    fn two_rails_ends_at_one_vertex_are_an_exit_only_where_the_side_changes() {
        let [v, w] = vertices();
        let pair = |a: f64, b: f64| [end(0, v, 1.0, true, a), end(1, v, 1.0, false, b)];
        let p = border(&[], &pair(-1.0, 1.0)).one_exit(REACH).unwrap();
        assert_eq!((p.rail, p.at, p.key), ([0, 0, 0], At::End(1), Some(v)));
        // the same read in the other order
        let [a, b] = pair(-1.0, 1.0);
        assert!(border(&[], &[b, a]).one_exit(REACH).is_some());
        // into the strip; a touch; one end along the seam; one rail's end alone
        assert!(border(&[], &pair(1.0, -1.0)).one_exit(REACH).is_none());
        assert!(border(&[], &pair(1.0, 1.0)).one_exit(REACH).is_none());
        assert!(border(&[], &pair(0.0, 1.0)).one_exit(REACH).is_none());
        assert!(border(&[], &[a]).one_exit(REACH).is_none());
        // two ends that are near but made at two vertices of the chain are not one place
        let other = end(1, w, 1.0, false, 1.0);
        assert!(border(&[], &[a, other]).one_exit(REACH).is_none());
        // nor two at one vertex that stand apart
        let far = end(1, v, 1.0 + 2.0 * REACH, false, 1.0);
        assert!(border(&[], &[a, far]).one_exit(REACH).is_none());
    }

    #[test]
    fn no_passage_is_no_exit() {
        assert!(Border::default().one_exit(REACH).is_none());
    }

    #[test]
    fn a_passage_at_the_vertex_between_two_pieces_is_one_only_in_one_direction() {
        let [j, k] = vertices();
        let here = passage(0, (1, 0.0), Some(j), true);
        assert!(border(&[here, here], &[]).one_exit(REACH).is_some());
        // out and back in, however near, are two; so are two rails', and two with no shared vertex
        let back = Passage { out: false, ..here };
        assert!(border(&[here, back], &[]).one_exit(REACH).is_none());
        let next = Passage {
            rail: [0, 1, 0],
            ..here
        };
        assert!(border(&[here, next], &[]).one_exit(REACH).is_none());
        let elsewhere = Passage {
            place: Place {
                joint: Some(k),
                ..here.place
            },
            ..here
        };
        assert!(border(&[here, elsewhere], &[]).one_exit(REACH).is_none());
        let inside = passage(0, (0, 10.0), None, true);
        assert!(border(&[inside, inside], &[]).one_exit(REACH).is_none());
    }

    #[test]
    fn a_touch_past_the_exit_is_undecided_and_one_before_it_goes() {
        let exit = passage(0, (0, 5.0), None, true);
        let with = |x: f64| {
            let mut b = border(&[exit], &[]);
            b.touched.push(Touched {
                point: at(x),
                along: Along(0, x),
                key: None,
            });
            b.one_exit(REACH)
        };
        assert!(with(3.0).is_some());
        assert!(with(7.0).is_none());
        assert!(with(5.0 - 0.5 * REACH).is_none());
        assert!(with(5.0 - 2.0 * REACH).is_some());
    }

    #[test]
    fn the_rails_end_an_exit_is_taken_to_is_no_touch_of_its_own() {
        let [v] = vertices();
        // the rail crosses just short of its end, and both rails' ends stand on the seam beyond
        let near = Passage {
            at: At::End(1),
            key: Some(v),
            ..passage(0, (0, 1.0), None, true)
        };
        let ends = [end(0, v, 1.0, true, 1.0), end(1, v, 1.0, false, 1.0)];
        assert_eq!(
            border(&[near], &ends).one_exit(REACH).unwrap().at,
            At::End(1)
        );
        // the same ends beside an exit that is not taken to them
        let inside = passage(0, (0, 1.0), None, true);
        assert!(border(&[inside], &ends).one_exit(REACH).is_none());
    }
}
