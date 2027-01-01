// Written for solidcorex. Apache-2.0.
//! The runs of a cornered sweep planned, before any is built: each run's pieces and its two ends,
//! the corners it is cut at there and how far its leads go on past them.

use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::{Cornered, Cuts, Mitre, Run, Section, arc_of, in_plane, meets, runs};
use crate::error::{Defect, MakeError};
use crate::frames::{Path, Piece};
use crate::sweep::walls::Profile;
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

/// Where a run starts or ends: at a corner of the path, or at an open path's own start or end.
pub(super) struct RunEnd {
    /// Whether the run arrives here, and does not start here.
    pub(super) exit: bool,
    /// The corner it is cut at here: none at the path's own end, nor where a chain's section
    /// lies in the mitre plane.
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

impl Cornered<'_> {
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
