// Written for solidcorex. Apache-2.0.
//! The runs of a cornered sweep planned, before any is built: where a closed path with one corner is
//! opened, each run's pieces and its two ends, the corners it is cut at there and how far its leads
//! go on past them.

use core::f64::consts::TAU;
use std::collections::BTreeMap;

use scx_num::budget::Stop as Halt;
use scx_num::eft::two_sum;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::{
    Cornered, Cuts, Located, Mitre, Run, Section, arc_of, carried, crossings, in_plane, locus,
    meets, one_piece, runs,
};
use crate::error::{Defect, MakeError};
use crate::frames::{Path, Piece, Rotation};
use crate::sweep::started::{ROUNDING, joined};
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
    /// The piece here, an arc whole where the path gives it in parts ([`WholeArc`]), the place in
    /// the run of the given piece here, and those of the first and the last part.
    pub(super) piece: Piece,
    pub(super) own: usize,
    pub(super) parts: (usize, usize),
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

/// The piece of a run that one of its given pieces is a part of, as the corners beside it see it: an
/// arc given in parts, one after the other on one circle, is the arc they make, so that a corner beside
/// it is cut the same however the arc is divided.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct WholeArc {
    /// The places in the run of the first and the last part: of every piece looked at, whether or
    /// not they make one arc.
    span: (usize, usize),
    /// The arc they make.
    arc: Option<Piece>,
}

/// How near one circle the parts of an arc lie.
#[derive(Debug, Clone, Copy)]
pub(super) struct Near {
    pub(super) zone: f64,
    /// The farthest a point of the section lies from the path.
    pub(super) section: f64,
}

/// The circles of some arcs, one after the other, and how far their ends and tangents miss each other.
#[derive(Debug, Clone, Copy)]
struct Circles {
    /// The least and the greatest of each coordinate, of the centres and of the axes.
    centres: [Vec3; 2],
    axes: [Vec3; 2],
    /// The largest radius.
    radius: f64,
    /// The gaps at the joints, and the differences of the unit tangents there, each added up. A gap of
    /// no more than the coordinates' rounding is none: [`Joined::on`] measures what those come to.
    gaps: f64,
    kinks: f64,
}

impl Circles {
    /// The circle of `piece`, going on from `before`. `None` where either is no arc.
    fn of(piece: &Piece, before: Option<&Piece>) -> Option<Self> {
        let Piece::Arc {
            centre,
            axis,
            start,
            ..
        } = *piece
        else {
            return None;
        };
        let (gaps, kinks) = match before {
            None => (0.0, 0.0),
            Some(b @ Piece::Arc { .. }) => (
                Some((start - b.end()).length())
                    .filter(|gap| *gap > rounding(centre, start))
                    .unwrap_or(0.0),
                (piece.tangents()?.0.as_vec() - b.tangents()?.1.as_vec()).length(),
            ),
            Some(_) => return None,
        };
        Some(Self {
            centres: [centre - Point3::ORIGIN; 2],
            axes: [axis.as_vec(); 2],
            radius: (start - centre).length(),
            gaps,
            kinks,
        })
    }

    fn with(self, o: &Self) -> Self {
        let both = |[a, b]: [Vec3; 2], [c, d]: [Vec3; 2]| {
            [
                Vec3::new(a.x.min(c.x), a.y.min(c.y), a.z.min(c.z)),
                Vec3::new(b.x.max(d.x), b.y.max(d.y), b.z.max(d.z)),
            ]
        };
        Self {
            centres: both(self.centres, o.centres),
            axes: both(self.axes, o.axes),
            radius: self.radius.max(o.radius),
            gaps: self.gaps + o.gaps,
            kinks: self.kinks + o.kinks,
        }
    }

    /// The most a point of a section, no farther than `section` from the path, moves anywhere on the
    /// arcs where any one of their circles is taken for all of them, for less than a whole turn.
    ///
    /// Turned by `t` about the axis `x` through `c` and about `y` through `d`, a point at most `r` from
    /// `c` comes to places at most `t (|c - d| + r |x - y|)` apart, and the turn about the second
    /// leaves what was between them before as it was. So the parts' differences add up, and their angles
    /// to less than a whole turn. A gap at a joint moves every point as far, a kink one at most
    /// `section` from the joint by that much times the difference of the tangents.
    ///
    /// The circles' differences are those of their bounds, so it is the same from either end. It is
    /// of the parts as stated: the rounding of their places and of their angles' sum is not in it, and
    /// [`Joined::on`] measures that.
    fn moved(&self, section: f64) -> f64 {
        let [centres, axes] = [self.centres, self.axes].map(|[a, b]| (b - a).length());
        TAU * (centres + axes * (self.radius + section)) + self.gaps + self.kinks * section
    }
}

/// The most the rounding of its coordinates moves a point turned from `start` about `centre`.
fn rounding(centre: Point3, start: Point3) -> f64 {
    ROUNDING * ((centre - Point3::ORIGIN).length() + (start - centre).length())
}

/// The first parts of an arc taken for one arc.
#[derive(Debug, Clone, Copy)]
struct Joined {
    arc: Piece,
    circles: Circles,
    /// What the sum of the parts' angles is more than the arc's, which is that sum rounded.
    rest: f64,
}

impl Joined {
    /// This arc going on over `part`, whose circle is `circles`; `None` where the two are not one piece,
    /// where they turn a whole turn, or where the arc leaves the part by the zone.
    ///
    /// The angles are added with what each sum loses: added plainly, 4096 angles of 0.0002 came out
    /// 1.7e-12 too large, 1.6e-5 at a radius of 9e6. A whole turn is one to the rounding of the parts'
    /// angles, so that `n` parts of an `n`th of a turn make one for every `n`.
    ///
    /// The parts' own places are rounded too, each from the one before, and the errors add up. So the
    /// arc is held against each part where that is stated: a point of the section is off by the miss at
    /// the part's start, with the section's reach times the tangents' difference and its turn about the
    /// path, and along the part by its angle times the circles' difference more ([`Circles::moved`]);
    /// and the arc's end is held against the part's.
    fn on(&self, part: &Piece, circles: &Circles, near: Near) -> Option<Self> {
        let Piece::Arc { angle: had, .. } = self.arc else {
            return None;
        };
        let Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } = *part
        else {
            return None;
        };
        let (turn, lost) = two_sum(had, angle);
        let (turn, rest) = two_sum(turn, lost + self.rest);
        if turn * (1.0 + 4.0 * f64::EPSILON) >= TAU {
            return None;
        }
        let mut arc = joined(&self.arc, part, near.zone)?;
        let Piece::Arc {
            centre: c,
            axis: x,
            angle: whole,
            ..
        } = &mut arc
        else {
            return None;
        };
        *whole = turn;
        let apart = (centre - *c).length()
            + (axis.as_vec() - x.as_vec()).length() * (circles.radius + near.section);
        let circles = self.circles.with(circles);
        // (the section's turn about the path itself, which the tangents do not show)
        let roll = TAU * (circles.axes[1] - circles.axes[0]).length() * near.section;
        let slack = rounding(centre, start) + roll;
        let off = |by: Vec3, a: UnitVec3, b: UnitVec3| {
            by.length() + (a.as_vec() - b.as_vec()).length() * near.section + slack
        };
        let ((_, leaves), (_, ends)) = (self.arc.tangents()?, arc.tangents()?);
        let (from, to) = part.tangents()?;
        let along = off(self.arc.end() - start, leaves, from) + angle * apart;
        let at_end = off(arc.end() - part.end(), ends, to);
        (along.max(at_end) < near.zone).then_some(Self { arc, circles, rest })
    }
}

impl WholeArc {
    /// The arc that the piece `own` of the run `given` is a part of. Its neighbours are parts of it
    /// as long as each two are one piece ([`one_piece`]) and taking one's circle for the other's moves no
    /// point of the sweep by the zone; they make one arc where that is so of all of them together, they
    /// turn by less than a whole turn, and the arc holds the place of each ([`Joined::on`]). Every one of
    /// them has the same answer. `near` is asked before each two are compared and before each part is
    /// joined, and pays for it ([`Cornered::near`]): never for an arc with no arc beside it.
    ///
    /// # Errors
    ///
    /// What `near` answers; a [`Defect`] where there is no such piece.
    pub(super) fn of(
        given: &[Piece],
        own: usize,
        near: &mut impl FnMut() -> Result<Near, MakeError>,
    ) -> Result<Self, MakeError> {
        let absent = MakeError::Defect(Defect::Interval);
        let alone = Self {
            span: (own, own),
            arc: None,
        };
        if !matches!(given.get(own).ok_or(absent)?, Piece::Arc { .. }) {
            return Ok(alone);
        }
        let mut on = |j: usize| -> Result<bool, MakeError> {
            let (Some(a @ Piece::Arc { .. }), Some(b @ Piece::Arc { .. })) =
                (given.get(j), given.get(j + 1))
            else {
                return Ok(false);
            };
            let near = near()?;
            let two = Circles::of(a, None).zip(Circles::of(b, Some(a)));
            Ok(one_piece(a, b, near.zone)
                && two.is_some_and(|(a, b)| a.with(&b).moved(near.section) < near.zone))
        };
        let (mut first, mut last) = (own, own);
        while first > 0 && on(first - 1)? {
            first -= 1;
        }
        while on(last)? {
            last += 1;
        }
        if first == last {
            return Ok(alone);
        }
        let parts = given.get(first..=last).unwrap_or_default();
        let mut whole: Option<Joined> = None;
        let mut is_one = false;
        for (k, part) in parts.iter().enumerate() {
            let near = near()?;
            let before = k.checked_sub(1).and_then(|k| parts.get(k));
            whole = Circles::of(part, before).and_then(|circles| match &whole {
                None => Some(Joined {
                    arc: *part,
                    circles,
                    rest: 0.0,
                }),
                Some(had) => had.on(part, &circles, near),
            });
            is_one = false;
            let Some(Joined { circles, .. }) = &whole else {
                break;
            };
            is_one = circles.moved(near.section) < near.zone;
            if !is_one {
                break;
            }
        }
        Ok(Self {
            span: (first, last),
            arc: whole.filter(|_| is_one).map(|w| w.arc),
        })
    }

    /// The arc of the piece `own` of `given`, found already in `had` where that is of the same parts.
    pub(super) fn again(
        had: &mut Option<Self>,
        given: &[Piece],
        own: usize,
        near: &mut impl FnMut() -> Result<Near, MakeError>,
    ) -> Result<Self, MakeError> {
        let found = match *had {
            Some(w) if (w.span.0..=w.span.1).contains(&own) => w,
            _ => Self::of(given, own, near)?,
        };
        *had = Some(found);
        Ok(found)
    }

    /// The arc, for the piece `k` as given one of its parts, and the places of its first and its last
    /// part: the given piece alone where the parts make no one arc.
    pub(super) fn beside(&self, k: usize, piece: &Piece) -> (Piece, (usize, usize)) {
        self.arc.map_or((*piece, (k, k)), |arc| (arc, self.span))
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
    pub(super) fn planned(&self, c: &Cuts, asks: &mut Asks<'_>) -> Result<Vec<Planned>, MakeError> {
        let mut reach = None;
        runs(c)
            .into_iter()
            .map(|run| self.plan(run, &mut reach, asks))
            .collect()
    }

    /// How near one circle the parts of an arc lie for this section ([`WholeArc::of`]), paying for one
    /// piece to be read. The section is read four ways, and paid for, the first time alone: `reach` keeps
    /// how far it lies from the path.
    pub(super) fn near(
        &self,
        reach: &mut Option<f64>,
        asks: &mut Asks<'_>,
    ) -> Result<Near, MakeError> {
        crossing::charge(asks, 1, self.stop)?;
        let section = if let Some(had) = *reach {
            had
        } else {
            crossing::charge(asks, 4 * self.outer.len() as u64, self.stop)?;
            let at = Point3::ORIGIN;
            let sec = self.section((at, self.x, self.y));
            let [x, y] = [self.x, self.y].map(|d| sec.reach(at, d).max(sec.reach(at, -d)));
            sec.halted()?;
            *reach.insert(fmath::hypot(x, y) + self.offset.abs())
        };
        Ok(Near {
            zone: self.zone,
            section,
        })
    }

    fn plan(
        &self,
        run: Run,
        reach: &mut Option<f64>,
        asks: &mut Asks<'_>,
    ) -> Result<Planned, MakeError> {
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
        let mut arc = None;
        let mut whole = |own: usize, piece: &Piece| {
            let near = &mut || self.near(reach, asks);
            WholeArc::again(&mut arc, &given, own, near).map(|w| (own, w.beside(own, piece)))
        };
        let (first, last) = (whole(0, &head)?, whole(given.len() - 1, &tail)?);
        Ok(Planned {
            start: self.run_end(false, run.entry, (start, t0), first)?,
            end: self.run_end(true, run.exit, (end, t1), last)?,
            pieces: run.pieces,
            given,
            core,
            parted,
        })
    }

    /// The end of a run at `corner`, or at the path's own end where that is none: its section
    /// and tangent there `(at, tangent)`, the place in the run of the given piece there and the arc it
    /// is a part of ([`WholeArc::beside`]).
    ///
    /// A chain's section lying in a mitre plane (along the corner's axis) ends its run
    /// there as it is: no lead and no cut, its edge the neighbour's (the turn through the
    /// corner keeps the axis). A cut there would only touch the run along that edge.
    fn run_end(
        &self,
        exit: bool,
        corner: Option<Mitre>,
        (at, tangent): ((Point3, Vec3, Vec3), UnitVec3),
        (own, (piece, parts)): (usize, (Piece, (usize, usize))),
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
            parts,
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

#[cfg(test)]
mod tests {
    use core::f64::consts::PI;

    use scx_num::budget::Budget;

    use super::*;
    use crate::error::Unsupported;

    /// An arc of the circle of radius 2 about the `z` axis, from the angle `from` on.
    fn arc(from: f64, angle: f64) -> Piece {
        let out = Vec3::new(fmath::cos(from), fmath::sin(from), 0.0);
        Piece::Arc {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start: Point3::ORIGIN + out * 2.0,
            angle,
        }
    }

    const NEAR: Near = Near {
        zone: 1e-5,
        section: 3.0,
    };

    /// The arc of the piece `own` and its parts' places.
    fn whole_arc(given: &[Piece], own: usize, near: Near) -> (Piece, (usize, usize)) {
        let whole = WholeArc::of(given, own, &mut || Ok(near)).unwrap();
        whole.beside(own, &given[own])
    }

    /// The pieces from the last to the first, each the other way.
    fn back(given: &[Piece]) -> Vec<Piece> {
        let turned = given.iter().rev().map(|p| match *p {
            Piece::Arc {
                centre,
                axis,
                angle,
                ..
            } => Piece::Arc {
                centre,
                axis: -axis,
                start: p.end(),
                angle,
            },
            _ => panic!("no arc"),
        });
        turned.collect()
    }

    /// The arc of `angle` going on from `before` without a kink, its centre moved by `by` towards their
    /// joint.
    fn on_from(before: &Piece, by: f64, angle: f64) -> Piece {
        let Piece::Arc { centre, axis, .. } = *before else {
            panic!("no arc")
        };
        let start = before.end();
        let out = (start - centre).normalized().unwrap().as_vec();
        Piece::Arc {
            centre: centre + out * by,
            axis,
            start,
            angle,
        }
    }

    /// An arc in three parts is one arc from any of them; a line, an arc of another circle and
    /// arcs that go round more than once stay as they are.
    #[test]
    fn an_arc_in_parts_is_one_arc() {
        let parts = [arc(0.0, 1.0), arc(1.0, 2.0), arc(3.0, 1.5)];
        let start = parts[0].start();
        let line = Piece::Line {
            from: start - Vec3::new(0.0, 5.0, 0.0),
            to: start,
        };
        let given = [&[line], &parts[..]].concat();
        for own in 1..4 {
            let (whole, places) = whole_arc(&given, own, NEAR);
            assert_eq!(places, (1, 3), "{own}");
            assert_eq!(whole, arc(0.0, 4.5), "{own}");
        }
        assert_eq!(whole_arc(&given, 0, NEAR), (line, (0, 0)));
        assert!(WholeArc::of(&given, 4, &mut || Ok(NEAR)).is_err());
        // on along a circle of twice the radius, touching the first where they meet
        let wider = on_from(&parts[0], -2.0, 1.0);
        assert_eq!(whole_arc(&[parts[0], wider], 1, NEAR), (wider, (1, 1)));
        let round = [arc(0.0, 1.5 * PI), arc(1.5 * PI, PI)];
        assert_eq!(whole_arc(&round, 1, NEAR), (round[1], (1, 1)));
    }

    /// Two arcs that touch, their centres 9e-6 apart: taken for one, the end of the second would be
    /// 1.8e-5 off. They stay two, whichever is first. A tenth of that apart they are one, the end 1.8e-6
    /// off; and so is the exact division, far from the origin too.
    #[test]
    fn two_circles_that_part_by_the_zone_are_two() {
        let first = Piece::Arc {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start: Point3::new(10.0, 0.0, 0.0),
            angle: 1.0,
        };
        for (by, one) in [(9e-6, false), (9e-7, true), (0.0, true)] {
            let given = vec![first, on_from(&first, by, PI)];
            for given in [back(&given), given] {
                for own in 0..2 {
                    let (piece, places) = whole_arc(&given, own, NEAR);
                    assert_eq!(places, if one { (0, 1) } else { (own, own) }, "{by} {own}");
                    let off = (piece.end() - given[places.1].end()).length();
                    assert!(off < 1e-5, "{by} {own}: {off}");
                }
            }
        }
        let off = Vec3::new(5e4, -7e4, 3e4);
        let far = [0.0, 1.0].map(|from| match arc(from, 1.0 + from) {
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => Piece::Arc {
                centre: centre + off,
                axis,
                start: start + off,
                angle,
            },
            other => other,
        });
        assert_eq!(whole_arc(&far, 0, NEAR).1, (0, 1));
    }

    /// Axes 5e-9 apart move a point 3 from the path by less than the zone, and one 1000 from it by more.
    #[test]
    fn a_tilted_axis_counts_by_the_section() {
        let first = arc(0.0, 1.0);
        let mut next = arc(1.0, 1.0);
        let (sin, cos) = fmath::sin_cos(1.0);
        if let Piece::Arc { axis, .. } = &mut next {
            // (about the radius at the joint, so the path has a kink of 5e-9 there and no gap)
            *axis = Vec3::new(-sin * 5e-9, cos * 5e-9, 1.0)
                .normalized()
                .unwrap();
        }
        for (section, places) in [(3.0, (0, 1)), (1000.0, (0, 0))] {
            let near = Near {
                zone: 1e-5,
                section,
            };
            assert_eq!(whole_arc(&[first, next], 0, near).1, places, "{section}");
        }
    }

    /// An arc of `first` and then `n` of `each`, every one from where the last one ends, on the circle of
    /// radius 9e6 about the `z` axis.
    fn far_round(first: f64, n: usize, each: f64) -> Vec<Piece> {
        let mut start = Point3::new(9e6, 0.0, 0.0);
        let angles = core::iter::once(first).chain(core::iter::repeat_n(each, n));
        let parts = angles.map(|angle| {
            let part = Piece::Arc {
                centre: Point3::ORIGIN,
                axis: UnitVec3::Z,
                start,
                angle,
            };
            start = part.end();
            part
        });
        parts.collect()
    }

    /// Thousands of short parts on a large circle are one arc that ends where they end, whichever is
    /// first. With their angles added plainly the second row's arc ended 1.57e-5 off. Parts so many that
    /// their own ends leave the circle's arc by 2.4e-5 are not one.
    #[test]
    fn an_arc_of_many_parts_ends_where_they_end() {
        let rows = [
            (4.0, 512, 0.0002, true),
            (4.0, 4096, 0.0002, true),
            (4.0, 4096, 1.0 / 4096.0, true),
            (1.0, 60000, 0.00008, false),
        ];
        for (first, n, each, one) in rows {
            let given = far_round(first, n, each);
            for (given, sense) in [(back(&given), "back"), (given, "on")] {
                let whole = WholeArc::of(&given, 0, &mut || Ok(NEAR)).unwrap();
                assert_eq!(whole.span, (0, n), "{n} {each} {sense}");
                assert_eq!(whole.arc.is_some(), one, "{n} {each} {sense}");
                let Some(arc) = whole.arc else { continue };
                let off = (arc.end() - given[n].end()).length();
                assert!(off < 3e-6, "{n} {each} {sense}: {off}");
            }
        }
    }

    /// A whole turn in equal parts is no arc of less than a turn, however the sum of its angles rounds:
    /// added plainly, six sixths come out less than a turn.
    #[test]
    fn equal_parts_of_a_whole_turn_are_no_arc() {
        for n in (2..=64).chain([365, 1000]) {
            let given = far_round(TAU / f64::from(n), n as usize - 1, TAU / f64::from(n));
            for given in [back(&given), given] {
                let arc = |given: &[Piece]| WholeArc::of(given, 0, &mut || Ok(NEAR)).unwrap().arc;
                assert_eq!(arc(&given), None, "{n}");
                assert_eq!(arc(&given[1..]).is_some(), n > 2, "{n}, all but one");
            }
        }
    }

    /// What asking each of `given` for its arc reads, one after the other, and how many parts the first
    /// one's arc has.
    fn reads(given: &[Piece]) -> (usize, usize) {
        let (mut read, mut had) = (0, None);
        let mut parts = 0;
        for (k, piece) in given.iter().enumerate() {
            let near = &mut || {
                read += 1;
                Ok(NEAR)
            };
            let whole = WholeArc::again(&mut had, given, k, near).unwrap();
            let (_, (first, last)) = whole.beside(k, piece);
            if k == 0 {
                parts = last - first + 1;
            }
        }
        (read, parts)
    }

    /// However many parts an arc has, each is read twice at most, for all of them together: where they make
    /// one arc, where they turn more than once round, and where each two are near enough and the first
    /// and the last are not.
    #[test]
    fn the_parts_of_an_arc_are_read_once_for_all_of_them() {
        let equal = |n: u32, all: f64, by: f64| {
            let angle = all / f64::from(n);
            let mut given = vec![arc(0.0, angle)];
            for _ in 1..n {
                given.push(on_from(&given[given.len() - 1], by, angle));
            }
            given
        };
        for n in [128, 512] {
            let all = n as usize;
            for (turn, by, parts) in [(3.5, 0.0, all), (6.5, 0.0, 1), (3.5, 1e-6, 1)] {
                let given = equal(n, turn, by);
                let (read, got) = reads(&given);
                assert_eq!(got, parts, "{n} {turn} {by}");
                assert!(read < 2 * all, "{n} {turn} {by}: {read}");
                let (read, got) = reads(&back(&given));
                assert_eq!(got, parts, "{n} {turn} {by}, back");
                assert!(read < 2 * all, "{n} {turn} {by}, back: {read}");
            }
            // (each two apart: none is read again)
            let (read, got) = reads(&equal(n, 3.5, 6e-6));
            assert_eq!(got, 1);
            assert!(read < 2 * all, "{n}: {read}");
        }
    }

    /// An arc with no arc beside it is what it is for nothing, and so is a line.
    #[test]
    fn an_arc_alone_is_not_looked_for() {
        let only = arc(0.0, 1.0);
        let (start, end) = (only.start(), only.end());
        let line = |from: Point3, to: Point3| Piece::Line { from, to };
        let off = Vec3::new(0.0, 0.0, 5.0);
        let (read, parts) = reads(&[line(start + off, start), only, line(end, end + off)]);
        assert_eq!((read, parts), (0, 1));
    }

    /// A budget that ends or a stop on the way ends the look, and comes out as itself.
    #[test]
    fn a_look_for_an_arc_hears_its_budget_and_its_stop() {
        let given: Vec<Piece> = (0..32).map(|k| arc(0.1 * f64::from(k), 0.1)).collect();
        let stop = Halt::new();
        let look = |grant: u64, halt_at: Option<u64>| {
            let (mut budget, mut asked) = (Budget::new(grant), 0);
            let stop = if halt_at.is_some() {
                &stop
            } else {
                &Halt::new()
            };
            let mut asks = Asks::new(&mut budget);
            let found = WholeArc::of(&given, 7, &mut || {
                asked += 1;
                if Some(asked) == halt_at {
                    stop.set();
                }
                crossing::charge(&mut asks, 1, stop).map(|()| NEAR)
            });
            (found.map(|w| w.span), budget.charged(), asked)
        };
        let (found, work, _) = look(1000, None);
        assert_eq!(found.unwrap(), (0, 31));
        assert_eq!(look(work, None).0.unwrap(), (0, 31));
        for grant in [0, 20, work - 1] {
            let (e, _, asked) = look(grant, None);
            let spent = matches!(e, Err(MakeError::Unsupported(Unsupported::CrossingWork(_))));
            assert!(spent, "{grant}: {e:?}");
            assert_eq!(asked, grant + 1);
        }
        let (e, _, asked) = look(1000, Some(40));
        assert!(matches!(e, Err(MakeError::Stopped(_))), "{e:?}");
        assert_eq!(asked, 40);
    }
}
