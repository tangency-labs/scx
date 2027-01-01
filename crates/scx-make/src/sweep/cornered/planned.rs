// Written for solidcorex. Apache-2.0.
//! The runs of a cornered sweep planned, before any is built: where a closed path with one corner is
//! opened, each run's pieces and its two ends, the corners it is cut at there and how far its leads
//! go on past them.

use std::collections::BTreeMap;

use scx_num::budget::Stop as Halt;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::{
    Cornered, Cuts, Located, Mitre, Run, Section, arc_of, carried, crossings, in_plane, locus,
    meets, one_piece, runs,
};
use crate::error::{Defect, MakeError};
use crate::frames::{Path, Piece, Rotation};
use crate::sweep::walls::Profile;
use crate::sweep::walls::crossing::{self, Asks};
use crate::sweep::within::{led, part as part_of};
use crate::sweep::{bent, gap};

/// One run as it is swept: its given pieces and its two ends.
pub(super) struct Planned {
    /// The run's pieces by their place on the path, and as given.
    pub(super) pieces: Vec<usize>,
    pub(super) given: Vec<Piece>,
    /// The given pieces as a path.
    pub(super) core: Path,
    pub(super) start: RunEnd,
    pub(super) end: RunEnd,
    /// Whether the runs part at the corner it arrives at, the gap to be filled.
    pub(super) parted: bool,
}

/// Where a run starts or ends: at a corner of the path, at an open path's own start or end, or where
/// a closed path is opened ([`Cuts::opened`]).
pub(super) struct RunEnd {
    /// Whether the run arrives here, and does not start here.
    pub(super) exit: bool,
    /// The corner it is cut at here: none at the path's own end, nor where a closed path is
    /// opened, nor where a chain's section lies in the mitre plane.
    pub(super) cut: Option<Mitre>,
    /// The section here, its origin and its axes, and the path's tangent.
    pub(super) at: (Point3, Vec3, Vec3),
    pub(super) tangent: UnitVec3,
    /// How far the run goes on past the corner it is cut at, else 0.
    pub(super) lead: f64,
    /// The given piece here, and its place in the run.
    pub(super) piece: Piece,
    pub(super) own: usize,
    /// The run's free rim, at the path's own end ([`gap::Rim`]).
    pub(super) rim: Option<gap::Rim>,
}

impl RunEnd {
    /// Whether it is the path's own start or end, at no corner.
    pub(super) const fn is_free(&self) -> bool {
        self.rim.is_some()
    }

    /// `along`, a direction the path's way here, turned to point out of the run.
    pub(super) fn outward(&self, along: Vec3) -> Vec3 {
        if self.exit { along } else { -along }
    }

    /// The way out of the run, which its lead goes.
    pub(super) fn out(&self) -> Vec3 {
        self.outward(self.tangent.as_vec())
    }

    /// The lead past this end: a line the path's way.
    pub(super) fn past(&self) -> Piece {
        let (at, ..) = self.at;
        let t = self.tangent.as_vec();
        if self.exit {
            Piece::Line {
                from: at,
                to: at + t * self.lead,
            }
        } else {
            Piece::Line {
                from: at - t * self.lead,
                to: at,
            }
        }
    }

    /// The mitre plane it is cut at: a point of it, and its unit normal to the side cut away.
    pub(super) fn mitre(&self) -> Result<Option<(Point3, Vec3)>, MakeError> {
        let Some(m) = self.cut else { return Ok(None) };
        let (normal, ..) = m.frame()?;
        Ok(Some((m.at, self.outward(normal))))
    }

    /// Its side of the corner whose runs part here; `rim`: the free rim at the run's other end.
    pub(super) fn side(&self, rim: Option<gap::Rim>) -> gap::Side {
        let (_, x, y) = self.at;
        gap::Side {
            x,
            y,
            tangent: self.tangent.as_vec(),
            arc: arc_of(&self.piece),
            rim,
        }
    }
}

impl Planned {
    pub(super) const fn ends(&self) -> [&RunEnd; 2] {
        [&self.start, &self.end]
    }

    /// The ends it is cut at, each with its corner.
    pub(super) fn cuts(&self) -> impl Iterator<Item = (Mitre, &RunEnd)> {
        self.ends().into_iter().filter_map(|e| Some((e.cut?, e)))
    }

    /// The place on the path of the run's piece `k`; its first piece's where it has no such.
    pub(super) fn piece(&self, k: usize) -> usize {
        let pieces = &self.pieces;
        pieces
            .get(k)
            .or_else(|| pieces.first())
            .copied()
            .unwrap_or(0)
    }

    /// The run's given pieces as a path, read as `path` is, with the leads past its start and its
    /// end where `leads` asks for them.
    pub(super) fn route(
        &self,
        path: &Path,
        leads: [bool; 2],
        res: Resolution,
    ) -> Result<Path, MakeError> {
        let mut pieces = Vec::with_capacity(self.given.len() + 2);
        pieces.extend(leads[0].then(|| self.start.past()));
        pieces.extend_from_slice(&self.given);
        pieces.extend(leads[1].then(|| self.end.past()));
        let of = led(self.pieces.clone(), leads);
        let of = |q: usize| of.get(q).copied().unwrap_or(q);
        Ok(part_of(path, &pieces, of, res)?)
    }
}

/// Whether `a` comes before `b`, by the first coordinate they differ in by more than `zone`. That is an
/// order of the points only where no coordinate of two of them is tied within `zone` without being the
/// same: with such ties, even on points farther apart than `zone`, `a` can come before `b`, `b` before
/// `c` and `c` before `a`, and which of them is first hangs on the order they are asked in.
fn comes_first(a: Point3, b: Point3, zone: f64) -> bool {
    let by = [b.x - a.x, b.y - a.y, b.z - a.z];
    by.into_iter()
        .find(|d| d.abs() > zone)
        .is_some_and(|d| d > 0.0)
}

/// Where a point carried along `piece` to `p` at its end was at the piece's start.
fn carried_back(piece: &Piece, p: Point3) -> Point3 {
    match *piece {
        Piece::Line { from, to } => p + (from - to),
        Piece::Arc {
            centre,
            axis,
            angle,
            ..
        } => centre + Rotation::about(axis, -angle).apply(p - centre),
        // (a path with one is not cut at its corners)
        Piece::Helix { .. } => p,
    }
}

impl Cornered<'_> {
    /// The joint, by the piece after it, where the closed path is opened besides at the one corner
    /// `cuts` cuts it at, that corner next to an arc ([`Cuts::opened`]). Swept in one run the path
    /// would have both its leads at that corner, one through the other: no operand of the cut.
    ///
    /// It is a smooth joint, not one inside a line or an arc drawn in two, that neither side's cut at
    /// the corner reaches, so the two runs are cut as the one would be: of those the one farthest from
    /// where the two cuts end, along the path. That is read from the corner, not from the path's start
    /// or its way, and of two as far the first by its place is taken ([`comes_first`], with its limit).
    ///
    /// Where the two runs meet on their locus ([`Located`]) there is always one while the section keeps
    /// short of the arcs' axes: what the cuts leave of the path, moved in as far as the section
    /// reaches, closes on itself, and one line or one arc does not.
    ///
    /// `None` for any other path, for one that brings the section back turned, whose two runs would
    /// not end on one section, and where every joint is within a cut: the sweep then goes on as one
    /// run.
    pub(super) fn opened(
        &self,
        cuts: &Cuts,
        located: &BTreeMap<usize, Located>,
        way_round: Option<Rotation>,
        asks: &mut Asks<'_>,
        stop: &Halt,
    ) -> Result<Option<usize>, MakeError> {
        if !self.closed {
            return Ok(None);
        }
        let n = self.pieces.len();
        let mut corners = Vec::new();
        for i in 0..n {
            crossing::charge(asks, 1, stop)?;
            corners.extend(cuts.corner_at(i).map(|m| (i, m)));
            if corners.len() > 1 {
                return Ok(None);
            }
        }
        let Some((first, m)) = corners.pop() else {
            return Ok(None);
        };
        let piece = |i: usize| self.pieces.get(i).map(|p| &p.0);
        let is_arc = |i: usize| matches!(piece(i), Some(Piece::Arc { .. }));
        let beside_arc = is_arc(first) || self.before(first).is_some_and(is_arc);
        if !beside_arc {
            return Ok(None);
        }
        // (the section's reach four ways)
        crossing::charge(asks, 4 * self.outer.len() as u64, stop)?;
        if self.turned_round(way_round)? {
            return Ok(None);
        }
        let taken = match located.get(&m.corner) {
            Some(l) => {
                [locus::Side::After, locus::Side::Before].map(|side| l.mitre.taken(side, l.inner))
            }
            None => [
                self.taken_on_plane(first, &m, false, asks, stop)?,
                self.taken_on_plane(first, &m, true, asks, stop)?,
            ],
        };
        let [Some(after), Some(before)] = taken else {
            return Ok(None);
        };
        // each piece is paid for before it is read, for the path's length and again at its joint
        let mut whole = 0.0;
        for (p, _) in &self.pieces {
            crossing::charge(asks, 1, stop)?;
            whole += p.length();
        }
        let mut joints: Vec<(f64, Point3, usize)> = Vec::new();
        let mut most = 0.0_f64;
        let (mut far, mut at) = (0.0, first);
        while let (Some(a), Some(next)) = (piece(at), self.after(at).filter(|&k| k != first)) {
            crossing::charge(asks, 2, stop)?;
            far += a.length();
            at = next;
            let Some(b) = piece(next) else { break };
            let room = (far - after).min(whole - far - before);
            if room > self.zone && bent::goes_on(a, b) && !one_piece(a, b, self.zone) {
                most = most.max(room);
                joints.push((room, b.start(), next));
            }
        }
        // the most room first, then the place among all that have as much, so the way the joints are
        // walked says nothing where no coordinate of two places is tied within the zone
        let mut best: Option<(Point3, usize)> = None;
        for (room, place, k) in joints {
            crossing::charge(asks, 1, stop)?;
            if room >= most - self.zone
                && best.is_none_or(|(first, _)| comes_first(place, first, self.zone))
            {
                best = Some((place, k));
            }
        }
        Ok(best.map(|(_, k)| k))
    }

    /// How far along the path from the corner `m`, at the start of its piece `first`, the plane
    /// halving that corner takes the run into it (`exit`) or out of it: where the section's farthest
    /// point to the inside, at its top and at its foot, first crosses the plane, and as much more as
    /// the section leans along the path. `None` where one does not by the next corner that way.
    pub(super) fn taken_on_plane(
        &self,
        first: usize,
        m: &Mitre,
        exit: bool,
        asks: &mut Asks<'_>,
        stop: &Halt,
    ) -> Result<Option<f64>, MakeError> {
        // (the section's reach five ways)
        crossing::charge(asks, 5 * self.outer.len() as u64, stop)?;
        let (normal, axis, ..) = m.frame()?;
        let sec = self.placed(first)?;
        let inner = sec.reach(m.at, axis.cross(m.to.as_vec()));
        let lean = self.pieces.get(first).map_or(0.0, |(p, _)| sec.lean(p));
        let ups = [sec.reach(m.at, axis), -sec.reach(m.at, -axis)];
        // (a stop met while the section was read is no reach)
        sec.halted()?;
        if inner <= self.zone {
            return Ok(Some(lean));
        }
        let way = if exit { m.from } else { m.to };
        let inside = m.at + axis.cross(way.as_vec()) * inner;
        let on = |i: usize| if exit { self.before(i) } else { self.after(i) };
        let smooth = |a: usize, b: usize| {
            let (a, b) = if exit { (b, a) } else { (a, b) };
            let ends = self.pieces.get(a).zip(self.pieces.get(b));
            ends.is_some_and(|(a, b)| bent::goes_on(&a.0, &b.0))
        };
        let mut most = 0.0_f64;
        for up in ups {
            let (mut p, mut far) = (inside + axis * up, 0.0);
            let mut at = if exit { on(first) } else { Some(first) };
            let mut found = None;
            while let Some((i, (piece, _))) = at.and_then(|i| Some((i, self.pieces.get(i)?))) {
                crossing::charge(asks, 1, stop)?;
                // (into the corner the path is walked back, each piece from its end)
                let start = if exit { carried_back(piece, p) } else { p };
                let met = crossings(piece, start, (m.at, normal), (0.0, 1.0));
                let gone = met.into_iter().map(|s| if exit { 1.0 - s } else { s });
                if let Some(s) = gone.min_by(f64::total_cmp) {
                    found = Some(far + s.max(0.0) * piece.length());
                    break;
                }
                far += piece.length();
                p = if exit { start } else { carried(piece, p, 1.0) };
                at = on(i).filter(|&k| k != first && smooth(i, k));
            }
            let Some(found) = found else { return Ok(None) };
            most = most.max(found);
        }
        Ok(Some(most + lean))
    }

    /// Every run planned before any is built, so a corner whose runs do not meet is refused
    /// at the cost of the plan alone.
    pub(super) fn planned(&self, c: &Cuts) -> Result<Vec<Planned>, MakeError> {
        runs(c).into_iter().map(|run| self.plan(run)).collect()
    }

    fn plan(&self, run: Run) -> Result<Planned, MakeError> {
        let absent = MakeError::Defect(Defect::Interval);
        let given: Vec<Piece> = run
            .pieces
            .iter()
            .filter_map(|&i| self.pieces.get(i).map(|p| p.0))
            .collect();
        let (Some(&s), Some(&head), Some(&tail)) =
            (run.pieces.first(), given.first(), given.last())
        else {
            return Err(absent);
        };
        let first = self.placed(s)?;
        let (px, py) = (first.x, first.y);
        let (Some((t0, _)), Some((_, t1))) = (head.tangents(), tail.tangents()) else {
            return Err(absent);
        };
        let of = |q: usize| run.pieces.get(q).copied().unwrap_or(q);
        let core = part_of(self.path, &given, of, self.res)?;
        let turn = bent::station(&core, 1.0)?.turn;
        let start = (head.start(), px, py);
        let end = (tail.end(), turn.apply(px), turn.apply(py));
        let parted = self.parts_at_exit(&run, &self.section(end))?;
        Ok(Planned {
            start: self.run_end(false, run.entry, (start, t0), (head, 0))?,
            end: self.run_end(true, run.exit, (end, t1), (tail, given.len() - 1))?,
            pieces: run.pieces,
            given,
            core,
            parted,
        })
    }

    /// The end of a run at `corner`, or at the path's own end where that is none: its section
    /// and tangent there `(at, tangent)`, its piece there and that one's place in the run.
    ///
    /// A chain's section lying in a mitre plane (along the corner's axis) ends its run
    /// there as it is: no lead and no cut, its edge the neighbour's (the turn through the
    /// corner keeps the axis). A cut there would only touch the run along that edge.
    fn run_end(
        &self,
        exit: bool,
        corner: Option<Mitre>,
        (at, tangent): ((Point3, Vec3, Vec3), UnitVec3),
        (piece, own): (Piece, usize),
    ) -> Result<RunEnd, MakeError> {
        let sec = self.section(at);
        let cut = match (self.profile, corner) {
            (Profile::Chain(_), Some(m)) if in_plane(&m, &sec, tangent.as_vec())? => None,
            _ => corner,
        };
        let mut end = RunEnd {
            exit,
            cut,
            at,
            tangent,
            lead: match cut {
                Some(m) => self.farther(sec.lead(&m, exit)?, &m, exit),
                None => 0.0,
            },
            piece,
            own,
            rim: None,
        };
        if !self.closed && corner.is_none() {
            // the section's plane there, facing the run
            let (at, x, y) = at;
            let n = x.cross(y);
            let inward = if n.dot(end.out()) > 0.0 { -n } else { n };
            end.rim = Some(gap::Rim { at, x, y, inward });
        }
        Ok(end)
    }

    /// The `lead` past the corner `m`: a run that ends past its corner's plane is swept on as much
    /// farther, with the lead's margin.
    fn farther(&self, lead: f64, m: &Mitre, exit: bool) -> f64 {
        self.outruns
            .end(m.corner, exit)
            .map_or(lead, |e| lead.max(e.lead() * 1.1 + self.zone))
    }

    /// Whether a chain's `run`, its section `end` at its end, parts from the next at the corner
    /// it arrives at, the gap to be filled (module `gap`).
    fn parts_at_exit(&self, run: &Run, end: &Section<'_>) -> Result<bool, MakeError> {
        let (Profile::Chain(_), Some(m), Some(&last)) = (self.profile, run.exit, run.pieces.last())
        else {
            return Ok(false);
        };
        let next = (last + 1) % self.pieces.len();
        let start = self.placed(next)?;
        let is_arc = |i: usize| matches!(self.pieces.get(i), Some((Piece::Arc { .. }, _)));
        Ok(!meets(&m, end, &start, is_arc(last), is_arc(next))?)
    }
}
