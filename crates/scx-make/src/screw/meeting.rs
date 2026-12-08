// Written for solidcorex. Apache-2.0.
//! A coil whose turns touch or overlap, built as the union of its turns (research 88
//! `PF656`; the pin's `sweep_meeting_turns`, solidcore #24205).
//!
//! Every half-plane of the axis cuts the coil in the same stack of copies of the profile, a
//! pitch apart, that only rises as the half-plane turns. So the union is not a Boolean of
//! bodies: the profile is arranged once against its copies in its plane
//! ([`scx_planar::Stack`]), and each stretch of it that no other copy covers sweeps a wall.
//!
//! - **One turn at a time.** The turn is cut at planes: the profile's own, the last turn's
//!   end where it is not whole. Between two
//!   planes the copies are the same all the way; before the last turn's end there is one more.
//!   Going round past the last plane is the first again, every copy one higher.
//! - **Caps** are what the copies on one side of a plane cover and those on the other do not:
//!   the profile at the coil's start less the turns over it, and at its end.
//! - **Where the union is not a solid** it is refused: turns that only touch along a line
//!   ([`MeetingFault::Touch`]).

use core::f64::consts::TAU;
use core::fmt;
use core::ops::RangeInclusive;
use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Document, EdgeId, FinishCause, StructureCause, VertexId};
use scx_curve::Curve;
use scx_num::budget::Stopped;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{
    Directed, LoopId, Region, RegionBooleanError, Segment, SegmentRef, Stack, StackCorner,
    StackSource,
};
use scx_surface::{Plane, Surface};
use std::sync::Arc;

use super::{
    AxisRun, Carry, PathUse, ScrewFaces, ScrewFault, WallPlan, WallSides, axial_line, on_axis,
    procedural, refused, snapped, swept, turned_loops, wall,
};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};

/// Why a coil whose turns meet is not built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeetingFault {
    /// Turns, or the coil's two ends, touch along a line or at a point without overlapping:
    /// their union is not a solid.
    Touch,
    /// The last turn ends so near a whole turn that a corner off the axis moves no further
    /// than the resolution between the two, and the corner furthest out moves further: the
    /// corner's path there would be an edge too short for a body.
    LastTurn,
    /// The turns close over a hollow.
    Hollow,
    /// The profile against its copies is not settled, or the budget for it ran out.
    Planar(RegionBooleanError),
}

impl MeetingFault {
    /// The kind.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        match self {
            Self::Touch | Self::LastTurn => ErrorKind::Refused,
            Self::Planar(RegionBooleanError::Exhausted(_)) => ErrorKind::Exhausted,
            Self::Planar(RegionBooleanError::Stopped) => ErrorKind::Cancelled,
            Self::Planar(RegionBooleanError::Defect) => ErrorKind::Defect,
            Self::Hollow | Self::Planar(_) => ErrorKind::Unsupported,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Touch => "turns_touch",
            Self::LastTurn => "last_turn",
            Self::Hollow => "turns_hollow",
            Self::Planar(_) => "turns_planar",
        }
    }
}

impl fmt::Display for MeetingFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Touch => f.write_str(
                "they touch along a line or at a point without overlapping, and the result would not be a solid",
            ),
            Self::LastTurn => f.write_str(
                "the last turn ends too near a whole turn: give a whole number of turns or a clearly different one",
            ),
            Self::Hollow => f.write_str("they close over a hollow, which is not built"),
            Self::Planar(e) => write!(f, "the profile against its neighbouring turns: {e}"),
        }
    }
}

const fn faulted(e: MeetingFault) -> MakeError {
    refused(ScrewFault::Meeting(e))
}

const fn planar(e: RegionBooleanError) -> MakeError {
    match e {
        RegionBooleanError::Stopped => MakeError::Stopped(Stopped),
        e => faulted(MeetingFault::Planar(e)),
    }
}

const fn defect() -> MakeError {
    MakeError::Defect(Defect::Interval)
}

type Copies = RangeInclusive<i64>;

/// The coil between two planes: the copies there, and the motion from the one to the other.
struct Slab {
    copies: Copies,
    motion: scx_surface::Screw,
}

/// A stretch of the stack's boundary over a slab, the solid on its left.
struct Wall {
    slab: usize,
    at: Directed,
    source: StackSource,
}

/// A piece of a plane solid on one side only: its outline and holes, the piece on their left.
struct Cap {
    plane: usize,
    end: bool,
    loops: Vec<Vec<Directed>>,
}

/// A coil whose turns meet, decided before anything is built.
pub(super) struct Meeting {
    carry: Carry,
    frame: Frame,
    /// The side of the axis the profile is on, `1` or `-1` along the frame's x.
    side: f64,
    zone: f64,
    stack: Stack,
    /// The planes' angles in one turn, from 0, each with the slab after it.
    slabs: Vec<(f64, Slab)>,
    walls: Vec<Wall>,
    caps: Vec<Cap>,
    /// Each loop's segment count, and whether it was turned.
    loops: Vec<(usize, bool)>,
}

/// `d` turned so the left of `sides` is covered, where just one of them is.
fn covered_left(d: Directed, sides: [bool; 2]) -> Option<Directed> {
    match sides {
        [true, false] => Some(d),
        [false, true] => Some(Directed {
            forward: !d.forward,
            ..d
        }),
        _ => None,
    }
}

/// How fast, per radian of turn, a cap edge through a point `r` from the axis moves away from
/// its copy on the next plane, the edge running along `t` in the meridian plane (`x` radial,
/// `y` along the axis) and the turns rising `lambda` per radian: the point moves `r` across
/// the plane and `lambda` along the axis, and of that rise only the part square to the edge,
/// `lambda |t.x| / |t|`, parts the two. `r` alone where `t` has no direction.
fn apart(r: f64, lambda: f64, t: scx_num::vector2d::Vec2) -> f64 {
    let along = fmath::hypot(t.x, t.y);
    if along > 0.0 && along.is_finite() {
        fmath::hypot(r, lambda * t.x.abs() / along)
    } else {
        r
    }
}

impl Meeting {
    /// Arranges the turns of `region` in the meridian `frame` over `turns` (one or more) with
    /// no law, its farthest point `far` from the axis; `None` where they are apart.
    pub(super) fn new(
        region: &Region,
        frame: &Frame,
        carry: Carry,
        side: f64,
        (turns, far): (f64, f64),
        cx: &mut Cx<'_>,
    ) -> Result<Option<Self>, MakeError> {
        let res = region.resolution();
        let zone = res.zone().mm();
        // The spans of every turn together, at most so many per whole turn begun.
        let most = scx_surface::Screw::most_spans(TAU * turns);
        let lambda = carry.lambda;
        let speed = |r: f64| fmath::hypot(r, lambda);
        // The whole turns and what is left; a last turn whose every point ends within the
        // resolution of a whole one is whole.
        let mut whole = turns.floor();
        let mut rest = TAU * (turns - whole);
        if rest * speed(far) <= zone {
            rest = 0.0;
        } else if (TAU - rest) * speed(far) <= zone {
            whole += 1.0;
            rest = 0.0;
        }
        let pitch = TAU * lambda;
        let mut budget = cx.budget();
        let found = Stack::new(region, pitch, whole as u32, &mut budget, cx.stop);
        cx.scratch.note_charged(budget.used());
        let Some(stack) = found.map_err(planar)? else {
            return Ok(None);
        };
        let whole = whole as i64;
        // The copies in a half-plane within the last turn's reach, and past it.
        let (before, after) = (0..=whole, 0..=whole - 1);
        let mut planes = vec![(0.0, if rest > 0.0 { &before } else { &after })];
        if rest > 0.0 {
            planes.push((rest, &after));
        }
        let mut made = Self {
            carry,
            frame: *frame,
            side,
            zone,
            stack,
            slabs: Vec::new(),
            walls: Vec::new(),
            caps: Vec::new(),
            loops: core::iter::once(region.outer())
                .chain(region.holes())
                .map(|l| l.segments().len())
                .zip(turned_loops(region))
                .collect(),
        };
        // The exposed strands of every plane's copies. A cylinder's face runs on round the
        // turn as any wall's does (`PF1713`: no half-turn plane).
        let mut exposed = Vec::new();
        for copies in planes.iter().map(|p| p.1) {
            exposed.extend(made.exposed(copies)?);
        }
        // Each corner's path from plane to plane is an edge, so longer than the resolution; on
        // the axis a shorter one closes to a point (`AxisRun::path`). And each cap edge lies
        // apart from its copy on the next plane, by the part of the corner's path square to
        // the edge (PF948): all of the turn about the axis, `r` per radian, but of the rise,
        // `lambda` per radian, only the part across the edge. An edge along the axis keeps
        // none of the rise, so its copy lies `r` per radian from it however far it climbs.
        let mut slowest = f64::INFINITY;
        for &d in &exposed {
            let Some(seg) = made.stack.segment(d) else {
                continue;
            };
            for s in [0.0, 1.0] {
                let r = on_axis(seg.point_at(s), zone).x.abs();
                if r > 0.0 {
                    slowest = slowest.min(apart(r, lambda, seg.derivative_at(s)));
                }
            }
        }
        let mut spans = 0;
        let ends = planes.iter().skip(1).map(|p| p.0).chain([TAU]);
        for (&(a, copies), b) in planes.iter().zip(ends) {
            if (b - a) * slowest <= zone {
                return Err(faulted(MeetingFault::LastTurn));
            }
            let c = &made.carry;
            let turn = Extent1d::new(a, b).ok_or_else(defect)?;
            let motion = scx_surface::Screw::new(c.origin, c.axis, pitch, turn, None, res)
                .map_err(procedural)?;
            spans += motion.stations().len().saturating_sub(1) * copies.clone().count();
            if spans > most {
                return Err(refused(ScrewFault::TooFine { spans }));
            }
            let slab = Slab {
                copies: copies.clone(),
                motion,
            };
            made.slabs.push((a, slab));
        }
        made.decide_walls()?;
        made.decide_caps()?;
        Ok(Some(made))
    }

    /// The boundary of the stack of `copies`, its area on the left.
    fn exposed(&self, copies: &Copies) -> Result<Vec<Directed>, MakeError> {
        let mut out = Vec::new();
        for d in self.stack.strands(copies.clone()) {
            let sides = self.stack.sides(d, copies.clone()).map_err(planar)?;
            out.extend(covered_left(d, sides));
        }
        Ok(out)
    }

    /// Where `corner` is in the profile's plane, on the axis where it is within the
    /// resolution of it.
    fn at(&self, corner: StackCorner) -> Point2 {
        on_axis(self.stack.at(corner), self.zone)
    }

    /// The ends of `d` where it is a line.
    fn line(&self, d: Directed) -> Option<[Point2; 2]> {
        match self.stack.segment(d)? {
            Segment::Line { .. } => self.stack.ends(d).map(|e| e.map(|c| self.at(c))),
            _ => None,
        }
    }

    /// Whether `d` is a line on the axis, which sweeps no face.
    fn along_axis(&self, d: Directed) -> bool {
        self.line(d).is_some_and(|e| e.iter().all(|p| p.x == 0.0))
    }

    /// The walls of every slab. Where the stack's outline has more than one stretch in and
    /// one out at a point, the turns touch along that point's path.
    fn decide_walls(&mut self) -> Result<(), MakeError> {
        let mut walls = Vec::new();
        for (j, (_, slab)) in self.slabs.iter().enumerate() {
            let mut met: BTreeMap<StackCorner, u32> = BTreeMap::new();
            for at in self.exposed(&slab.copies)? {
                for c in self.stack.ends(at).ok_or_else(defect)? {
                    *met.entry(c).or_default() += 1;
                }
                let source = self
                    .stack
                    .source(at, slab.copies.clone())
                    .ok_or_else(defect)?;
                walls.push(Wall {
                    slab: j,
                    at,
                    source,
                });
            }
            if met.values().any(|&n| n > 2) {
                return Err(faulted(MeetingFault::Touch));
            }
        }
        walls.sort_by_key(|w| (w.source.copy, w.slab, w.at));
        self.walls = walls;
        Ok(())
    }

    /// The caps in every plane whose two sides differ, checked for a touch there.
    fn decide_caps(&mut self) -> Result<(), MakeError> {
        let mut caps = Vec::new();
        for (j, (_, slab)) in self.slabs.iter().enumerate() {
            let front = &slab.copies;
            let back = if let Some(b) = j.checked_sub(1).and_then(|i| self.slabs.get(i)) {
                b.1.copies.clone()
            } else {
                let last = self.slabs.last().ok_or_else(defect)?;
                last.1.copies.start() + 1..=last.1.copies.end() + 1
            };
            if *front == back {
                continue;
            }
            let both = *front.start().min(back.start())..=*front.end().max(back.end());
            let (mut starts, mut ends) = (Vec::new(), Vec::new());
            let mut round: BTreeMap<StackCorner, Round> = BTreeMap::new();
            for d in self.stack.strands(both) {
                let f = self.stack.sides(d, front.clone()).map_err(planar)?;
                let b = self.stack.sides(d, back.clone()).map_err(planar)?;
                // Going round the strand, solid and void change places twice or not at all.
                if f[0] != f[1] && b[0] != b[1] && f != b {
                    return Err(faulted(MeetingFault::Touch));
                }
                if f[0] == f[1] && b[0] == b[1] && f == b {
                    continue;
                }
                starts.extend(covered_left(d, [f[0] && !b[0], f[1] && !b[1]]));
                ends.extend(covered_left(d, [b[0] && !f[0], b[1] && !f[1]]));
                for c in self.stack.ends(d).ok_or_else(defect)? {
                    round.entry(c).or_default().add(f, b);
                }
            }
            if round
                .iter()
                .any(|(&c, r)| r.touches() && self.at(c).x != 0.0)
            {
                return Err(faulted(MeetingFault::Touch));
            }
            for (edges, end) in [(starts, false), (ends, true)] {
                for loops in self.stack.outlines(&edges).map_err(planar)? {
                    caps.push(Cap {
                        plane: j,
                        end,
                        loops,
                    });
                }
            }
        }
        self.caps = caps;
        Ok(())
    }

    /// The solid, with its faces by role.
    pub(super) fn build(&self, doc: Document) -> Result<Made<ScrewFaces>, MakeError> {
        let mut asm = Assembly::new(&doc)?;
        let axis = AxisRun::new(self.axis_heights()?, &self.carry, self.zone, &mut asm)?;
        let mut w = Write {
            turns: self,
            asm,
            axis,
            vertices: BTreeMap::new(),
            profiles: BTreeMap::new(),
            paths: BTreeMap::new(),
        };
        let mut walls: Vec<_> = self
            .loops
            .iter()
            .map(|&(n, _)| vec![Vec::new(); n])
            .collect();
        for at in &self.walls {
            if let Some(face) = w.wall(at)? {
                let s = self.segment(at.source);
                walls
                    .get_mut(at.source.in_loop)
                    .and_then(|l: &mut Vec<Vec<_>>| l.get_mut(s.segment))
                    .ok_or_else(defect)?
                    .push(face);
            }
        }
        let (mut start, mut end) = (Vec::new(), Vec::new());
        for cap in &self.caps {
            let face = w.cap(cap)?;
            if cap.end { &mut end } else { &mut start }.push(face);
        }
        let body = w.asm.finish().map_err(|e| match e {
            MakeError::Defect(Defect::Finish(FinishCause::Structure(
                StructureCause::ShellNotConnected { .. },
            ))) => faulted(MeetingFault::Hollow),
            e => e,
        })?;
        Ok(Made {
            body,
            faces: ScrewFaces {
                start,
                end,
                walls,
                basis: None,
            },
        })
    }

    /// The segment of `s`, as it was given.
    fn segment(&self, s: StackSource) -> SegmentRef {
        let segment = match self.loops.get(s.in_loop) {
            Some(&(n, true)) => n - 1 - s.segment,
            _ => s.segment,
        };
        SegmentRef {
            in_loop: s.in_loop.checked_sub(1).map_or(LoopId::Outer, LoopId::Hole),
            segment,
        }
    }

    /// The angle of plane `j`: past the last, a whole turn.
    fn angle(&self, j: usize) -> f64 {
        self.slabs.get(j).map_or(TAU, |s| s.0)
    }

    /// The height along the axis of `c` carried to plane `j`, where it is on the axis.
    fn axis_height(&self, j: usize, c: StackCorner) -> Option<f64> {
        let p = self.at(c);
        (p.x == 0.0).then(|| p.y + self.carry.lambda * self.angle(j))
    }

    /// Every height a path along the axis or a cap's edge on it ends at.
    fn axis_heights(&self) -> Result<Vec<f64>, MakeError> {
        let mut out = Vec::new();
        for w in &self.walls {
            if self.along_axis(w.at) {
                continue;
            }
            for c in self.stack.ends(w.at).ok_or_else(defect)? {
                out.extend(
                    [w.slab, w.slab + 1]
                        .into_iter()
                        .filter_map(|j| self.axis_height(j, c)),
                );
            }
        }
        for cap in &self.caps {
            for &d in cap.loops.iter().flatten() {
                let ends = self.stack.ends(d).ok_or_else(defect)?;
                out.extend(
                    ends.into_iter()
                        .filter_map(|c| self.axis_height(cap.plane, c)),
                );
            }
        }
        Ok(out)
    }

    fn lift(&self, p: Point2) -> Point3 {
        self.frame.origin() + *self.frame.x() * p.x + *self.frame.y() * p.y
    }

    /// The wall `d` sweeps, its generator run with it.
    fn plan(&self, d: Directed) -> Result<WallPlan, MakeError> {
        let zone = self.zone;
        wall(
            &snapped(&self.stack.segment(d).ok_or_else(defect)?, |p| {
                on_axis(p, zone)
            }),
            // Every kind a stack holds is swept, so this names no refusal.
            SegmentRef {
                in_loop: LoopId::Outer,
                segment: 0,
            },
            true,
            &self.frame,
            &|p| self.lift(p),
            &|p, q| axial_line(p, q, self.side, zone),
            &|_, _, _| None,
            &|p| p.x == 0.0,
        )
    }
}

/// What the sectors of a plane round a point of it are, front and back.
#[derive(Default)]
struct Round {
    /// Whether the front, and the back, has both solid and void.
    mixed: [bool; 2],
    /// Whether some solid, and some void, reaches through the plane.
    through: [bool; 2],
}

impl Round {
    fn add(&mut self, f: [bool; 2], b: [bool; 2]) {
        self.mixed[0] |= f[0] != f[1];
        self.mixed[1] |= b[0] != b[1];
        self.through[0] |= (f[0] && b[0]) || (f[1] && b[1]);
        self.through[1] |= (!f[0] && !b[0]) || (!f[1] && !b[1]);
    }

    /// Whether the solid or the void round the point is in two parts: front and back each
    /// have some of both, and one of them does not reach through the plane.
    const fn touches(&self) -> bool {
        matches!(
            (self.mixed, self.through),
            ([true, true], [false, _] | [_, false])
        )
    }
}

/// The body being written.
struct Write<'m, 'd> {
    turns: &'m Meeting,
    asm: Assembly<'d>,
    axis: AxisRun,
    /// By plane and corner.
    vertices: BTreeMap<(usize, StackCorner), VertexId>,
    /// By plane, strand and step: the strand there, running from its start to its end.
    profiles: BTreeMap<(usize, usize, i64), EdgeId>,
    /// By slab and corner: the corner's path over the slab.
    paths: BTreeMap<(usize, StackCorner), EdgeId>,
}

impl Write<'_, '_> {
    fn vertex(&mut self, j: usize, c: StackCorner) -> Result<VertexId, MakeError> {
        // A whole turn on is the first plane, a step higher.
        if j == self.turns.slabs.len() {
            let step = c.step + 1;
            return self.vertex(0, StackCorner { step, ..c });
        }
        if let Some(h) = self.turns.axis_height(j, c) {
            return self.axis.vertex(h, self.turns.zone);
        }
        if let Some(&v) = self.vertices.get(&(j, c)) {
            return Ok(v);
        }
        let p = self.turns.lift(self.turns.at(c));
        let p = self.turns.carry.place(p, self.turns.angle(j));
        let v = self.asm.vertex(p)?;
        self.vertices.insert((j, c), v);
        Ok(v)
    }

    /// The edge of `d` in plane `j`, with its sense along `d`.
    fn profile(&mut self, j: usize, d: Directed) -> Result<(EdgeId, Sense), MakeError> {
        if j == self.turns.slabs.len() {
            let step = d.step + 1;
            return self.profile(0, Directed { step, ..d });
        }
        let sense = super::rising(d.forward);
        let key = (j, d.strand, d.step);
        if let Some(&e) = self.profiles.get(&key) {
            return Ok((e, sense));
        }
        let turns = self.turns;
        let ahead = Directed { forward: true, ..d };
        let [a, b] = turns.stack.ends(ahead).ok_or_else(defect)?;
        let ends = [self.vertex(j, a)?, self.vertex(j, b)?];
        let form = turns.plan(ahead)?.form;
        let curve = turns.carry.profile(&form, turns.angle(j))?;
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(defect)?;
        let e = self.asm.edge(curve, unit, ends)?;
        self.profiles.insert(key, e);
        Ok((e, sense))
    }

    /// The path of `c` over slab `j`.
    fn path(&mut self, j: usize, c: StackCorner) -> Result<Vec<PathUse>, MakeError> {
        let turns = self.turns;
        let p = turns.at(c);
        if let (Some(from), Some(to)) = (turns.axis_height(j, c), turns.axis_height(j + 1, c)) {
            let (carry, zone) = (&turns.carry, turns.zone);
            return self.axis.path(p.y, from, to, carry, zone, &mut self.asm);
        }
        let interval = Extent1d::new(turns.angle(j), turns.angle(j + 1)).ok_or_else(defect)?;
        let edge = if let Some(&e) = self.paths.get(&(j, c)) {
            e
        } else {
            let (_, slab) = turns.slabs.get(j).ok_or_else(defect)?;
            let row = slab.motion.path(turns.lift(p)).map_err(procedural)?;
            let ends = [self.vertex(j, c)?, self.vertex(j + 1, c)?];
            let e = self.asm.edge(Curve::Nurbs(Arc::new(row)), interval, ends)?;
            self.paths.insert((j, c), e);
            e
        };
        Ok(vec![PathUse {
            edge,
            sense: Sense::Forward,
            interval,
            u0: 0.0,
            du: 1.0,
            row: true,
        }])
    }

    /// The face `at` sweeps; none on the axis.
    fn wall(&mut self, at: &Wall) -> Result<Option<scx_brep::FaceId>, MakeError> {
        let turns = self.turns;
        if turns.along_axis(at.at) {
            return Ok(None);
        }
        // The generator runs with the strand, the solid on its left, on the `+x` side, and
        // against it on the other: the front of its sweep faces away from the solid.
        let mut along = at.at;
        along.forward = along.forward == (turns.side > 0.0);
        let plan = turns.plan(along)?;
        let [first, last] = turns.stack.ends(along).ok_or_else(defect)?;
        let j = at.slab;
        let (_, slab) = turns.slabs.get(j).ok_or_else(defect)?;
        let [a, b] = [turns.angle(j), turns.angle(j + 1)];
        let sides = WallSides {
            turn: [a, b],
            bottom: self.path(j, first)?,
            top: self.path(j, last)?,
            left: self.profile(j, along)?,
            right: self.profile(j + 1, along)?,
        };
        let face = if let Some(cyl) = turns.carry.cylinder(&plan, a, b)? {
            sides.on_cylinder(cyl, &mut self.asm)?
        } else {
            sides.on_sweep(swept(&plan, &slab.motion)?, &mut self.asm)?
        };
        Ok(Some(face))
    }

    fn cap(&mut self, cap: &Cap) -> Result<scx_brep::FaceId, MakeError> {
        let turns = self.turns;
        let t = turns.angle(cap.plane);
        let frame = turns
            .carry
            .cap_frame(t, cap.end)
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        // From the start cap's front the half-plane's `(rho, h)` turn counter-clockwise, and
        // the profile's `(x, y)` on the `+x` side with them.
        let against = cap.end == (turns.side > 0.0);
        let mut loops = Vec::with_capacity(cap.loops.len());
        for run in &cap.loops {
            let mut uses = Vec::with_capacity(run.len());
            for &d in run {
                let ends = turns.stack.ends(d).ok_or_else(defect)?;
                let heights = ends.map(|c| turns.axis_height(cap.plane, c));
                if let ([Some(from), Some(to)], true) = (heights, turns.along_axis(d)) {
                    let (carry, zone) = (&turns.carry, turns.zone);
                    let run = self.axis.run(from, to, carry, zone, &mut self.asm)?;
                    uses.extend(run.into_iter().map(|(e, s, _)| (e, s)));
                } else {
                    uses.push(self.profile(cap.plane, d)?);
                }
            }
            if against {
                uses.reverse();
                for u in &mut uses {
                    u.1 = u.1.reversed();
                }
            }
            loops.push(uses);
        }
        self.asm.face(Surface::Plane(Plane::new(frame)), &loops)
    }
}
