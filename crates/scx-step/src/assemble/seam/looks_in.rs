// Written for solidcorex. Apache-2.0.
//! A face that its one loop makes the rest of a surface closed all round, or the patch with its
//! sense written the wrong way round (row PF10023).
//!
//! A patch of a spindle torus whose `same_sense` is turned says, entity for entity, that the face is
//! all the rest of its surface and looks the other way. That may be a face of a sound body, the wall
//! of a hollow, so its flag alone settles nothing. Lines settle it ([`Assembler::rest_looks_wrong`]).
//!
//! **From the rest.** A line leaves the surface outwards from a point proved to lie on the rest, and
//! does not come back to it. The other faces of the shell it crosses are counted: an even count and it
//! starts outside what the shell bounds, an odd one and it starts inside. The rest is connected and no
//! other face of a sound shell crosses it, so all its lines say the same: where they agree the face
//! has one way to look, and where two do not it is not the rest. That needs the other faces to keep off
//! the rest. Where one does cut it the shell crosses itself with the face as the rest, so there is no
//! sound body to lose: the patch is taken there too, and never silently, its face is named as turned.
//!
//! **Past the body.** Beyond the last face a line crosses there is nothing, so that face looks along
//! the line, or the shell is written inside out. The way a face looks is its loops' (the reader keeps
//! them where its flag says otherwise). A line that says so for the shell need not start on the surface;
//! it only must not meet it further on. Where no line says, the file is the same whichever way the shell
//! is written only if none of its other faces reaches out of the surface: then there is nothing to see
//! past it, and the shell is taken as written.
//!
//! A line counts only where every face is settled: proved clear of the box of points that hold it, or
//! a plane, a cylinder, a cone or a ball crossed at a place proved inside its loops or outside them,
//! clear of them, of a tangent and of the line's start. One loop on a ball bounds the parts on both its
//! sides, and only the face's flag says which it is: such a face is not settled. Round two loops or more
//! the face reaches them all, so the loops say it ([`Assembler::ball`]). Where no line counts, or a face may reach out and none
//! sees past it, nothing was found out: the face is read as written, and
//! [`Note::RestUnsettled`](crate::Note::RestUnsettled) says so. Refused by name
//! ([`Waits::Contradicted`](crate::import::Waits::Contradicted)) are lines that say different things of
//! the shell, and what a line says of the shell where two of the other faces run an edge the same way.
//! Not where that takes a line that met a ball: then the lines that met none are asked alone, and where
//! they do not turn the face it is read as written, and told. The same where lines agree with the file but
//! others met a face that none is ever settled at: those may be all that start on the other side.
//! That is no check for a backward face: where no line says anything of the shell, and before a face
//! gets here, one goes unseen.
//!
//! A patch whose sense alone is wrong and the rest of its surface in a shell written inside out can be
//! the same file, entity for entity: planes that bound a corner of an apple and look out of it bound the
//! apple less that corner and look into it. The patch is taken, one face turned and not all of them, and
//! the note names it.

use core::f64::consts::{PI, TAU};
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, VertexId};
use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::UnitVec3;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::wrap_angle;
use scx_nurbs::Approach;
use scx_surface::{Surface, TorusPart};

use super::about::{Blocked, Perpendicular, Piece, sweep};
use super::apple::Spindle;
use super::folded::rounding;
use super::outside::{about_axis, crossed_out};
use super::{TURN, Work, poles};
use crate::ShellRole;
use crate::assemble::{Assembler, FaceIn, Result};
use crate::import::{BuildError, Waits};

/// The parts an edge's hull is read in.
const PARTS: u32 = 16;

/// The places tried for lines, along `u` and along `v`: each is then proved on its own.
const ACROSS: [u32; 2] = [24, 9];

/// The most angles a line past the body is tried at on a wall's face.
const MOST_ROUND: usize = 8;

/// The most faces a line past the body is tried from once one has said something.
const MOST_PAST: usize = 256;

/// The least share of a line's length it must gain on a plane or a wall to cross it.
const SLOPE: f64 = 1e-3;

/// A face of the shell that is not on the surface asked about.
struct Other {
    face: usize,
    /// A box, in the surface's frame, that holds it.
    lo: Vec3,
    hi: Vec3,
    /// How far it may reach out of the surface at most, negative inside ([`beyond`]).
    out: f64,
    /// What a look at its edges costs ([`Assembler::walk`]).
    size: usize,
    /// What it is on a ball, where that is known.
    ball: Option<Ball>,
    /// Whether no line that meets the box is ever settled: a ball's face that is not known, a ring's, a
    /// spline's.
    blind: bool,
}

/// A face on a ball between two loops or more.
struct Ball {
    centre: Point3,
    radius: f64,
    /// The closed loops it is between, any seam left out.
    rims: Vec<Vec<(EdgeId, Sense)>>,
    /// Whether it looks away from the centre, by those loops.
    away: bool,
}

/// The faces of the shell that are not on the surface asked about, and what lines are read in.
struct Around<'a> {
    others: Vec<Other>,
    /// The surface's frame.
    frame: &'a Frame,
    /// How far a face may be off its surface or its edges, and rounding: a point here is some fifteen
    /// roundings of numbers under twice the farthest of the shell from its frame's origin (into the
    /// frame, or along a line), so off by less than 32 [`f64::EPSILON`] of that, and this is twice it.
    room: f64,
}

/// A line from a point on.
#[derive(Clone, Copy)]
struct Line {
    from: Point3,
    along: Vec3,
}

/// A place a line crosses a face, by all it may be off.
#[derive(Clone, Copy)]
struct Hit {
    /// How far along the line.
    t: Ivl,
    /// Whether the face, by its loops, looks along the line there.
    along: bool,
}

/// What a line crosses, every face settled.
struct Crossed {
    count: usize,
    /// Whether that took a face on a ball: the line met its box.
    ball: bool,
    /// The last place. `None` where nothing is crossed, or the last two are not told apart.
    last: Option<Hit>,
}

/// What lines said to one question.
#[derive(Default)]
struct Said {
    yes: bool,
    no: bool,
}

impl Said {
    fn say(&mut self, yes: bool) {
        self.yes |= yes;
        self.no |= !yes;
    }

    fn any(&self) -> bool {
        self.yes || self.no
    }

    fn both(&self) -> bool {
        self.yes && self.no
    }
}

/// What lines told of the shell.
#[derive(Default)]
struct Told {
    /// Whether the last faces crossed look out of it.
    said: Said,
    /// Whether lines from the rest start outside it.
    placed: Said,
}

impl Told {
    /// Whether what the lines say of the shell is contradicted, by each other or by two of its faces that
    /// run an edge `alike`.
    fn against(&self, alike: bool) -> bool {
        self.said.both() || self.said.any() && alike
    }
}

impl Other {
    /// Whether the line from `p` on along `d`, in the surface's frame, may meet the box.
    fn met(&self, p: Vec3, d: Vec3) -> bool {
        let (mut near, mut far) = (0.0_f64, f64::INFINITY);
        for (p, d, lo, hi) in [
            (p.x, d.x, self.lo.x, self.hi.x),
            (p.y, d.y, self.lo.y, self.hi.y),
            (p.z, d.z, self.lo.z, self.hi.z),
        ] {
            if d.abs() < f64::EPSILON {
                if p < lo || p > hi {
                    return false;
                }
                continue;
            }
            let (a, b) = ((lo - p) / d, (hi - p) / d);
            near = near.max(a.min(b));
            far = far.min(a.max(b));
        }
        near <= far
    }
}

impl Around<'_> {
    /// Whether `line` meets the box of a face it is never settled at.
    fn blind(&self, line: Line) -> bool {
        let (p, d) = (local(self.frame, line.from), turned(self.frame, line.along));
        self.others.iter().any(|o| o.blind && o.met(p, d))
    }
}

impl Assembler<'_> {
    /// Whether face `fi` on `surface`, the part `on` of a spindle torus, is what its one loop encloses
    /// and not the rest of the surface (module docs); `None` where no line settles it.
    ///
    /// # Errors
    ///
    /// [`Waits::Contradicted`] where lines contradict each other about the shell, or the shared edges of
    /// its other faces contradict what one says.
    pub(super) fn rest_looks_wrong(
        &self,
        fi: usize,
        surface: &Surface,
        on: &Spindle,
        work: &mut Work<'_>,
    ) -> Result<Option<bool>> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(Some(false));
        };
        // Round two loops or more there is no patch it could be.
        let ([one], Some(shell)) = (f.loops.as_slice(), self.shells.get(f.shell)) else {
            return Ok(Some(false));
        };
        if shell.role == ShellRole::Sheet {
            return Ok(Some(false));
        }
        // A face of the surface that lies across the loop and looks the same way is on what the
        // loop encloses: this one is not there too.
        if !self.kin_on_surface(fi, one).is_empty() {
            return Ok(Some(false));
        }
        let outer = (shell.role != ShellRole::Void) != shell.reversed;
        let mut others = Vec::new();
        // The farthest from the origin anything read here is.
        let mut far = on.frame.origin().to_vec().length() + on.major.mm().abs() + on.minor.mm();
        for (gi, g) in self.faces.iter().enumerate() {
            if gi == fi || g.shell != f.shell || self.is_on(g, on) {
                continue;
            }
            let net = match &g.surface {
                Surface::Nurbs(n) => n.points().points().len(),
                _ => 1,
            };
            // On a ball each loop is swept about up to four axes more ([`Self::has_on_left`]).
            let walks = match &g.surface {
                Surface::Sphere(_) => 6,
                _ => 1,
            };
            work.charge(net + walks * self.walk(&g.loops))?;
            let Some((other, reach)) = self.box_of(gi, g, on, one) else {
                return Ok(None);
            };
            far = far.max(reach);
            others.push(other);
        }
        let room = 4.0 * self.allowance() + 64.0 * f64::EPSILON * far;
        if !room.is_finite() {
            return Ok(None);
        }
        for o in &mut others {
            let wide = Vec3::new(room, room, room);
            (o.lo, o.hi) = (o.lo - wide, o.hi + wide);
        }
        let frame = &on.frame;
        let around = Around {
            others,
            frame,
            room,
        };
        work.charge(self.walk(&f.loops))?;
        let (starts, high) = self.starts(surface, on, one, room);
        let mut starts = starts.into_iter().peekable();
        let Some(&(at, first)) = starts.peek() else {
            return Ok(None);
        };
        let Some(normal) = surface.normal(at, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let looks_out = (normal.as_vec().dot(first.along) > 0.0) == f.natural;
        // By all lines, and by those that met no ball.
        let (mut all, mut plain) = (Told::default(), Told::default());
        let mut blind = false;
        for (_, line) in starts {
            let Some(crossed) = self.crossed(line, &around, work)? else {
                blind |= around.blind(line);
                continue;
            };
            let told = [Some(&mut all), (!crossed.ball).then_some(&mut plain)];
            for told in told.into_iter().flatten() {
                told.placed.say(crossed.count % 2 == 0);
                if let Some(hit) = crossed.last {
                    told.said.say(hit.along == outer);
                }
            }
        }
        // None of the others reaches out where all are within the surface, or an apple's between its
        // dents, whose edges are the loop's, there too, or theirs.
        let level = on.part == TorusPart::Lemon || high <= dent(on) + room;
        let mut reaches: Vec<&Other> = around.others.iter().collect();
        if level {
            reaches.retain(|o| o.out.is_nan() || o.out > room);
        }
        // The farthest out first, so that where many do the first few say.
        reaches.sort_by(|a, b| b.out.total_cmp(&a.out));
        for (k, other) in reaches.iter().enumerate() {
            if k >= MOST_PAST && all.said.any() {
                break;
            }
            work.charge(other.size)?;
            for line in self.lines_past(other.face, on.minor.mm()) {
                if let Some(Crossed {
                    last: Some(hit),
                    ball,
                    ..
                }) = self.crossed(line, &around, work)?
                    && past(on, line, hit.t.lo, room)
                {
                    all.said.say(hit.along == outer);
                    if !ball {
                        plain.said.say(hit.along == outer);
                    }
                }
            }
        }
        let alike = all.said.any() && self.run_alike(&around, work)?;
        if plain.against(alike) {
            return Err(BuildError::Pending {
                entity: f.entity,
                waits: Waits::Contradicted { beside: None },
            });
        }
        // However the shell's faces look.
        if all.placed.both() {
            return Ok(Some(true));
        }
        // Where only lines that met a ball are contradicted, the others are asked alone. They may turn the
        // face; they do not settle that it is right.
        let doubt = all.against(alike);
        let told = if doubt { plain } else { all };
        let unseen = !reaches.is_empty() && !told.said.any();
        if unseen || !told.placed.any() {
            return Ok(None);
        }
        let should = (told.placed.yes == outer) != told.said.no;
        let wrong = looks_out != should;
        // Nor do lines that agree settle it where others could not be asked.
        Ok((wrong || !doubt && !blind).then_some(wrong))
    }

    /// Whether two of the faces run an edge between them the same way: one of them is backwards. Only
    /// asked before what a line says of the shell is used.
    fn run_alike(&self, around: &Around<'_>, work: &mut Work<'_>) -> Result<bool> {
        let mut seen = BTreeSet::new();
        for g in around.others.iter().filter_map(|o| self.faces.get(o.face)) {
            work.charge(g.loops.iter().map(Vec::len).sum())?;
            for l in &g.loops {
                for (e, sense) in crossed_out(l) {
                    if !seen.insert((e, sense == Sense::Forward)) {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }

    /// Whether `g` is on the surface `on` too.
    fn is_on(&self, g: &FaceIn, on: &Spindle) -> bool {
        self.spindles
            .get(&g.entity)
            .is_some_and(|s| s.is(on, rounding(on.minor.mm())))
    }

    /// Lines outwards from points of `surface`, the part `on`, that lie on the rest of it round the
    /// loop `one`, each with its place. Only from where the line does not come back to the surface: a
    /// lemon anywhere, an apple on the half that looks away from its axis.
    ///
    /// The angles about the axis the loop reaches are enclosed ([`Perpendicular::pieces`]). It winds
    /// round nothing, so what it encloses reaches no others, and a point at another angle is on the
    /// rest. So is a point higher than all of the loop, or lower: the part of the surface past that
    /// height is a ring round the axis the loop does not enter, with points at those other angles. All
    /// of that by more than `room`. With the most the loop is above or below the surface's middle.
    fn starts(
        &self,
        surface: &Surface,
        on: &Spindle,
        one: &[(EdgeId, Sense)],
        room: f64,
    ) -> (Vec<(Point2, Line)>, f64) {
        let about = Perpendicular::from_frame(&on.frame, TURN);
        let Some(pieces) = self.fine_pieces(&about, one) else {
            return (Vec::new(), f64::INFINITY);
        };
        let blocked = Blocked {
            arcs: pieces.iter().map(Piece::blocked).collect(),
        };
        if blocked.arcs.is_empty() || blocked.widest_clear().is_none() {
            return (Vec::new(), f64::INFINITY);
        }
        let [low, high] = pieces
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], p| {
                [lo.min(p.heights[0] - room), hi.max(p.heights[1] + room)]
            });
        let (major, minor) = (on.major.mm().abs(), on.minor.mm());
        let domain = surface.domain();
        // Where each parameter starts, and its length.
        let run = |d: ParamDomain| match d {
            ParamDomain::Bounded(e) => Some((e.min(), e.length())),
            ParamDomain::Periodic { period, base, .. } => Some((base, period)),
            _ => None,
        };
        let (Some((u0, over_u)), Some((v0, over_v))) = (run(domain.u), run(domain.v)) else {
            return (Vec::new(), f64::INFINITY);
        };
        let share = |i: u32, n: u32| (f64::from(i) + 0.5) / f64::from(n);
        let mut out = Vec::new();
        for (i, j) in (0..ACROSS[0]).flat_map(|i| (0..ACROSS[1]).map(move |j| (i, j))) {
            let at = Point2 {
                x: u0 + over_u * share(i, ACROSS[0]),
                y: v0 + over_v * share(j, ACROSS[1]),
            };
            let from = surface.point(at);
            let p = local(&on.frame, from);
            let across = Vec3::new(p.x, p.y, 0.0);
            // The angle `room` is there.
            let turn = 2.0 * room / across.length();
            let arcs = blocked.arcs.iter().map(|[a, b]| [a - turn, b + turn]);
            let arcs = arcs.collect();
            if !(Blocked { arcs }).clear(about.angle(from)) && low <= p.z && p.z <= high {
                continue;
            }
            let e = across * (1.0 / across.length());
            let (centre, clear) = match on.part {
                TorusPart::Apple => (e * major, across.length() >= major + room),
                TorusPart::Lemon => (e * -major, across.length() > 4.0 * room),
            };
            if e.is_finite() && clear {
                let n = (p - centre) * (1.0 / minor);
                let [x, y, z] = [on.frame.x(), on.frame.y(), on.frame.z()].map(UnitVec3::as_vec);
                let along = x * n.x + y * n.y + z * n.z;
                out.push((at, Line { from, along }));
            }
        }
        (out, high.max(-low))
    }

    /// Lines through face `gi`: on a plane, both ways square to it through the middle of its edges, from
    /// `back` before it, or on
    /// a cylinder or a cone, out from its axis at half its height, each at the middle of one of the widest gaps
    /// between the angles where the pieces its loops are read in ([`Self::fine_pieces`]) join: near a
    /// join [`passes`] settles nothing. A choice of lines to try only.
    fn lines_past(&self, gi: usize, back: f64) -> Vec<Line> {
        let Some(g) = self.faces.get(gi) else {
            return Vec::new();
        };
        // The edges' middles, and their starts: the middles alone are on a disc's one edge, both
        // together at the middle of a round flat's hole.
        let (mut mids, mut both, mut n) = (Vec3::default(), Vec3::default(), 0.0);
        let edges = g.loops.iter().flatten();
        for x in edges.filter_map(|&(e, _)| self.edge_in(e)) {
            let at = |t: f64| x.curve.point(t).to_vec();
            mids += at(x.interval.mid());
            both += (at(x.interval.mid()) + at(x.interval.min())) * 0.5;
            n += 1.0;
        }
        let [mid, both] = [mids, both].map(|v| Point3::ORIGIN + v * (1.0 / n));
        let mut lines = Vec::new();
        match &g.surface {
            Surface::Plane(k) => {
                let n = k.normal(Point2 { x: 0.0, y: 0.0 }).as_vec();
                for (at, along) in [(mid, n), (mid, n * -1.0), (both, n), (both, n * -1.0)] {
                    let from = at - along * back;
                    lines.push(Line { from, along });
                }
            }
            Surface::Cylinder(_) | Surface::Cone(_) => {
                let Some(Wall { frame, .. }) = Wall::of(&g.surface) else {
                    return lines;
                };
                let about = Perpendicular::from_frame(frame, TURN);
                let z = frame.z().as_vec();
                let from = frame.origin() + z * z.dot(mid - frame.origin());
                let pieces = g.loops.iter().filter_map(|l| self.fine_pieces(&about, l));
                let joints = pieces.flatten().flat_map(|p| p.ends).collect();
                for angle in between(joints) {
                    let (sin, cos) = fmath::sin_cos(angle);
                    let along = frame.x().as_vec() * cos + frame.y().as_vec() * sin;
                    lines.push(Line { from, along });
                }
            }
            _ => {}
        }
        lines.retain(|l| l.from.is_finite() && l.along.is_finite());
        lines
    }

    /// What a walk round `loops` in the parts of their edges costs.
    fn walk(&self, loops: &[Vec<(EdgeId, Sense)>]) -> usize {
        let points = |curve: &Curve| match curve {
            Curve::Nurbs(n) => n.points().len(),
            _ => 1,
        };
        let each = |&(e, _): &(EdgeId, Sense)| self.edge_in(e).map_or(1, |x| points(&x.curve));
        let edges = loops.iter().flatten();
        edges.map(|e| PARTS as usize + each(e)).sum()
    }

    /// The other faces that `line` crosses; `None` where one is not settled.
    fn crossed(
        &self,
        line: Line,
        around: &Around<'_>,
        work: &mut Work<'_>,
    ) -> Result<Option<Crossed>> {
        work.charge(around.others.len().div_ceil(16))?;
        let (p, d) = (
            local(around.frame, line.from),
            turned(around.frame, line.along),
        );
        let (mut hits, mut ball) = (Vec::new(), false);
        for o in around.others.iter().filter(|o| o.met(p, d)) {
            ball |= o.ball.is_some();
            let Some(g) = self.faces.get(o.face) else {
                return Ok(None);
            };
            work.charge(o.size)?;
            let Some(own) = self.hits(g, o.ball.as_ref(), line, around.room) else {
                return Ok(None);
            };
            hits.extend(own);
        }
        // The last, where it is past all the others whatever each is off.
        let last = hits
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| a.t.lo.total_cmp(&b.t.lo))
            .filter(|&(i, a)| {
                let mut rest = hits.iter().enumerate();
                rest.all(|(j, b)| i == j || b.t.hi < a.t.lo)
            })
            .map(|(_, a)| *a);
        Ok(Some(Crossed {
            count: hits.len(),
            ball,
            last,
        }))
    }

    /// Where `line` crosses face `g`, a plane's, a cylinder's, a cone's or that of a `ball`, which may be
    /// `room` off its surface. `None` where that is not proved.
    fn hits(&self, g: &FaceIn, ball: Option<&Ball>, line: Line, room: f64) -> Option<Vec<Hit>> {
        let mut out = Vec::new();
        if let Surface::Plane(k) = &g.surface {
            let at = Point2 { x: 0.0, y: 0.0 };
            let n = k.normal(at).as_vec();
            let t = plane_hit(line, k.point(at), n, room)?;
            let turns = if t.lo > 0.0 {
                self.on_flat(g, line, t, n, room)?
            } else {
                0
            };
            if turns != 0 {
                let along = (n.dot(line.along) > 0.0) == (turns > 0);
                out.push(Hit { t, along });
            }
            return Some(out);
        }
        let wall = Wall::of(&g.surface);
        let crossings = match (&wall, ball) {
            (Some(wall), _) => wall_hits(line, wall, room)?,
            (None, Some(ball)) => ball_hits(line, ball.centre, ball.radius, room)?,
            (None, None) => return None,
        };
        for (t, leaves) in crossings {
            if t.lo <= 0.0 && t.hi >= 0.0 {
                return None;
            }
            if t.hi < 0.0 {
                continue;
            }
            let side = match (&wall, ball) {
                (Some(wall), _) => self.on_wall(g, line, t, wall, room),
                (None, ball) => self.on_ball(ball?, line, t, room),
            };
            let along = match side? {
                Side::Off => continue,
                Side::Away => leaves,
                Side::Towards => !leaves,
            };
            out.push(Hit { t, along });
        }
        Some(out)
    }

    /// How often face `g`'s loops go round the place `t` of `line` on its plane, anticlockwise about
    /// its normal `n`: 0 outside them, 1 where they look along it, -1 where they look against it.
    /// `None` where one comes as near to it as it may be off, or they are no face's.
    fn on_flat(&self, g: &FaceIn, line: Line, t: Ivl, n: Vec3, room: f64) -> Option<i64> {
        let (at, off) = place(line, t, room);
        let about = about_axis(at, n)?;
        let tol = self.allowance();
        let mut turns = 0;
        for l in &g.loops {
            let pieces = self.fine_pieces(&about, l)?;
            // Clear by `off`, so that all the places it may be lie the same side.
            if pieces
                .iter()
                .any(|p| p.blocked_up_to(off / tol + 1.0).is_none())
            {
                return None;
            }
            turns += sweep(&pieces, tol)?.turns;
        }
        (-1..=1).contains(&turns).then_some(turns)
    }

    /// Which side of face `g` the place `t` of `line` on its `wall` is. The face's loops cross the ruling
    /// through a place on it, on its wider side where no tip ends it, once more one way than the other.
    /// `None` where that is not proved.
    fn on_wall(&self, g: &FaceIn, line: Line, t: Ivl, wall: &Wall<'_>, room: f64) -> Option<Side> {
        let about = Perpendicular::of(&g.surface)?;
        let (at, off) = place(line, t, room);
        let (angle, height, r) = (about.angle(at), about.height(at), about.off_axis(at));
        // The angle `off` is at the radius: at most twice its share, under a half.
        if off > 0.25 * r {
            return None;
        }
        let turn = 2.0 * off / (r - off);
        let wider = wall.slope >= 0.0;
        let mut net = 0;
        for l in &g.loops {
            for p in self.fine_pieces(&about, l)? {
                let way = passes(&p, angle, turn)?;
                if way == 0 {
                    continue;
                }
                let [above, below] = [p.heights[0] > height + off, p.heights[1] < height - off];
                if !above && !below {
                    return None;
                }
                if above == wider {
                    net += i64::from(way);
                }
            }
        }
        // Seen from outside, a face that looks away runs back along its upper edge and on along its
        // lower one.
        let away = if wider { -net } else { net };
        match away {
            0 => Some(Side::Off),
            1 => Some(Side::Away),
            -1 => Some(Side::Towards),
            _ => None,
        }
    }

    /// Face `g` as one on a ball, between two loops or more. It reaches each of the others without
    /// crossing a loop, so it is on the side of that where they are, and a face is on the left of its
    /// loops about the way it looks: away from the centre where that is the left about the outward normal,
    /// towards it where it is the right. `None` where that is not proved of every loop, or they do not say
    /// the same, and for one loop, which has the ball's two parts on its two sides.
    fn ball(&self, g: &FaceIn) -> Option<Ball> {
        let Surface::Sphere(s) = &g.surface else {
            return None;
        };
        let centre = s.frame().origin();
        let rims = self.rims(&g.loops)?;
        if rims.len() < 2 {
            return None;
        }
        let others = rims.iter().cycle().skip(1);
        let mut sides = rims
            .iter()
            .zip(others)
            .map(|(l, other)| self.has_on_left(l, other, centre));
        let away = sides.next()??;
        sides.all(|side| side == Some(away)).then_some(Ball {
            centre,
            radius: s.radius().mm(),
            rims,
            away,
        })
    }

    /// The closed loops that the edges `loops` do not run both ways make up, whichever of them a seam
    /// joins. `None` where two leave one vertex or one does not close.
    fn rims(&self, loops: &[Vec<(EdgeId, Sense)>]) -> Option<Vec<Vec<(EdgeId, Sense)>>> {
        let mut from = BTreeMap::new();
        for u in crossed_out(&loops.concat()) {
            if from.insert(self.start_of(u)?, u).is_some() {
                return None;
            }
        }
        let mut rims = Vec::new();
        while let Some((start, first)) = from.pop_first() {
            let mut rim = vec![first];
            let mut at = self.end_of(first)?;
            while at != start {
                let u = from.remove(&at)?;
                rim.push(u);
                at = self.end_of(u)?;
            }
            rims.push(rim);
        }
        Some(rims)
    }

    /// The vertex a use of an edge ends at.
    fn end_of(&self, (e, sense): (EdgeId, Sense)) -> Option<VertexId> {
        self.start_of((e, sense.reversed()))
    }

    /// Which side of the face on `ball` the place `t` of `line` on it is. The face is what lies on its
    /// side of every loop, so a place proved on the other side of one is off it. `None` where a loop comes
    /// as near to the place as it may be off, or does not say.
    fn on_ball(&self, ball: &Ball, line: Line, t: Ivl, room: f64) -> Option<Side> {
        let (at, off) = place(line, t, room);
        let about = about_axis(ball.centre, at - ball.centre)?;
        let tol = self.allowance();
        let mut on = true;
        for l in &ball.rims {
            let pieces = self.fine_pieces(&about, l);
            // Clear by `off`, so that all the places it may be lie the same side.
            let left = pieces
                .filter(|p| p.iter().all(|p| p.blocked_up_to(off / tol + 1.0).is_some()))
                .and_then(|p| sweep(&p, tol)?.ends_held());
            match left {
                Some([left, _]) if left != ball.away => return Some(Side::Off),
                Some(_) => {}
                None => on = false,
            }
        }
        on.then_some(if ball.away { Side::Away } else { Side::Towards })
    }

    /// A box in `frame` that holds face `g`: its edges' on a plane, a cylinder or a cone, where each
    /// ruling ends at an edge or the tip, its surface's control points on a spline, and all of a ball or
    /// a ring. One of everywhere where none is known. With how far from the origin it reaches, or its
    /// surface's own frame. An edge of the loop `one` is on the surface `on`, however its hull lies.
    fn box_of(
        &self,
        face: usize,
        g: &FaceIn,
        on: &Spindle,
        one: &[(EdgeId, Sense)],
    ) -> Option<(Other, f64)> {
        let frame = &on.frame;
        let mut points = Vec::new();
        let mut out = f64::NEG_INFINITY;
        let reach = |p: Point3| beyond(on, local(frame, p));
        let mut off = 0.0_f64;
        let mut known = true;
        match &g.surface {
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => {
                for &(e, _) in g.loops.iter().flatten() {
                    let x = self.edge_in(e)?;
                    let (lo, length) = (x.interval.min(), x.interval.length());
                    let at = |k: u32| {
                        if k == PARTS {
                            x.interval.max()
                        } else {
                            lo + length * (f64::from(k) / f64::from(PARTS))
                        }
                    };
                    for k in 0..PARTS {
                        if let Some((hull, error)) = x.curve.hull_points(at(k), at(k + 1)) {
                            if one.iter().all(|&(own, _)| own != e) {
                                out = hull.iter().map(|&p| reach(p)).fold(out, f64::max);
                            }
                            points.extend(hull);
                            off = off.max(error);
                        } else {
                            known = false;
                        }
                    }
                }
                for p in poles(&g.surface) {
                    out = out.max(reach(p.point));
                    points.push(p.point);
                }
            }
            Surface::Sphere(s) => {
                let r = s.radius().mm();
                out = reach(s.frame().origin()) + r;
                points.extend(corners(s.frame().origin(), r));
            }
            Surface::Torus(t) => {
                let r = t.major().mm() + t.minor().mm();
                out = reach(t.frame().origin()) + r;
                points.extend(corners(t.frame().origin(), r));
            }
            Surface::Nurbs(n) => {
                known = n
                    .weights()
                    .is_none_or(|w| w.points().iter().all(|&w| w > 0.0));
                points.extend(n.points().points().iter().map(|&p| Point3::from_array(p)));
                out = points.iter().map(|&p| reach(p)).fold(out, f64::max);
            }
            _ => known = false,
        }
        let own = match &g.surface {
            Surface::Plane(k) => Some(k.point(Point2 { x: 0.0, y: 0.0 })),
            Surface::Cylinder(c) => Some(c.frame().origin()),
            Surface::Cone(c) => Some(c.frame().origin()),
            _ => None,
        };
        let far = points
            .iter()
            .chain(&own)
            .map(|p| p.to_vec().length())
            .fold(0.0, f64::max);
        let size = 1 + self.walk(&g.loops);
        let ball = self.ball(g);
        let plain = matches!(
            g.surface,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
        );
        let blind = !plain && ball.is_none();
        if !known || points.is_empty() {
            let all = Vec3::new(1.0, 1.0, 1.0) * f64::INFINITY;
            let (lo, hi) = (all * -1.0, all);
            let out = f64::INFINITY;
            return Some((
                Other {
                    face,
                    lo,
                    hi,
                    out,
                    size,
                    ball,
                    blind,
                },
                far,
            ));
        }
        let (mut lo, mut hi) = (
            Vec3::new(1.0, 1.0, 1.0) * f64::INFINITY,
            Vec3::new(1.0, 1.0, 1.0) * f64::NEG_INFINITY,
        );
        for p in points.into_iter().map(|p| local(frame, p)) {
            lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        // The hull's own error, in any direction.
        let off = off * 3.0_f64.sqrt();
        out += off;
        let off = Vec3::new(off, off, off);
        let (lo, hi) = (lo - off, hi + off);
        let other = Other {
            face,
            lo,
            hi,
            out,
            size,
            ball,
            blind,
        };
        Some((other, far))
    }
}

/// The widest the surface `on` is from its axis.
fn widest(on: &Spindle) -> f64 {
    let (major, minor) = (on.major.mm().abs(), on.minor.mm());
    match on.part {
        TorusPart::Apple => major + minor,
        TorusPart::Lemon => minor - major,
    }
}

/// How far from its middle the surface `on` meets its axis: an apple's two dents end there.
fn dent(on: &Spindle) -> f64 {
    let (major, minor) = (on.major.mm().abs(), on.minor.mm());
    ((minor - major) * (minor + major)).sqrt()
}

/// How far `p`, in its frame, is out of the surface `on`, of an apple out of the part between its dents:
/// not under 0 outside it, and it changes by no more than `p` moves. What it is under is convex, so a
/// face each of whose points is between two others of its edges is within where they are.
fn beyond(on: &Spindle, p: Vec3) -> f64 {
    let (major, minor) = (on.major.mm().abs(), on.minor.mm());
    let across = fmath::hypot(p.x, p.y);
    match on.part {
        TorusPart::Lemon => fmath::hypot(across + major, p.z) - minor,
        TorusPart::Apple => {
            let round = fmath::hypot((across - major).max(0.0), p.z) - minor;
            round.max(p.z.abs() - dent(on))
        }
    }
}

/// Whether `line` is proved to keep off the surface `on` from `t` on: it has left its box, or it is
/// farther from the axis than all of the surface and comes no nearer to it.
fn past(on: &Spindle, line: Line, t: f64, room: f64) -> bool {
    let (wide, high) = (widest(on) + room, on.minor.mm() + room);
    let hi = Vec3::new(wide, wide, high);
    let whole = Other {
        face: usize::MAX,
        lo: hi * -1.0,
        hi,
        out: 0.0,
        size: 0,
        ball: None,
        blind: false,
    };
    let along = turned(&on.frame, line.along);
    if !whole.met(local(&on.frame, line.from + line.along * t), along) {
        return true;
    }
    let (from, along) = (apart(on.frame.origin(), line.from), exact(line.along));
    let [x, y] = [on.frame.x(), on.frame.y()].map(|a| exact(a.as_vec()));
    let [dx, dy] = [dot(along, x), dot(along, y)];
    let t = Ivl::from(t);
    let [px, py] = [dot(from, x) + dx * t, dot(from, y) + dy * t];
    let (off, gain) = (px.square() + py.square(), px * dx + py * dy);
    off.lo > Ivl::from(wide).square().hi && gain.lo >= 0.0
}

/// `p` in `frame`.
fn local(frame: &Frame, p: Point3) -> Vec3 {
    turned(frame, p - frame.origin())
}

/// `v` by its parts along the axes of `frame`.
fn turned(frame: &Frame, v: Vec3) -> Vec3 {
    let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(|a| v.dot(a.as_vec()));
    Vec3::new(x, y, z)
}

/// The corners of a cube that holds the ball of radius `r` about `o`.
fn corners(o: Point3, r: f64) -> [Point3; 8] {
    core::array::from_fn(|k| {
        let side = |bit: usize| if k & bit == 0 { -r } else { r };
        o + Vec3::new(side(1), side(2), side(4))
    })
}

/// The dot product of two vectors' components.
fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    let [x, y, z] = a;
    let [u, v, w] = b;
    x * u + y * v + z * w
}

/// `v` as it is stored.
fn exact(v: Vec3) -> [Ivl; 3] {
    [v.x, v.y, v.z].map(Ivl::from)
}

/// From `a` to `b`.
fn apart(a: Point3, b: Point3) -> [Ivl; 3] {
    [(a.x, b.x), (a.y, b.y), (a.z, b.z)].map(|(a, b)| Ivl::difference(b, a))
}

/// Where `line` crosses the plane through `on` of normal `n`, or anything within `room` of it; `None`
/// where it runs too nearly along it, or may start there.
fn plane_hit(line: Line, on: Point3, n: Vec3, room: f64) -> Option<Ivl> {
    let gain = dot(exact(n), exact(line.along));
    let t = (dot(exact(n), apart(line.from, on)) + Ivl::new(-room, room)) / gain;
    (gain.mig() >= SLOPE && t.is_finite() && (t.lo > 0.0 || t.hi < 0.0)).then_some(t)
}

/// Where a place on a wall or a ball is to a face's loops, and how those say the face looks.
enum Side {
    /// Outside them.
    Off,
    /// Inside, the face looking away from the axis or the centre.
    Away,
    /// Inside, the face looking to it.
    Towards,
}

/// A cylinder or a cone.
struct Wall<'a> {
    frame: &'a Frame,
    /// Its radius at the frame's origin, and how much that grows along the frame's `z`.
    radius: f64,
    slope: f64,
}

impl<'a> Wall<'a> {
    fn of(surface: &'a Surface) -> Option<Self> {
        let (frame, radius, slope) = match surface {
            Surface::Cylinder(c) => (c.frame(), c.radius(), 0.0),
            Surface::Cone(c) => (c.frame(), c.radius(), c.slope() * c.sense().sign()),
            _ => return None,
        };
        let radius = radius.mm();
        Some(Self {
            frame,
            radius,
            slope,
        })
    }
}

/// Where `line` crosses `wall`, or anything within `room` of it, and whether it goes away from the axis
/// there; none where it is proved to miss it, and `None` where neither is proved.
fn wall_hits(line: Line, wall: &Wall<'_>, room: f64) -> Option<Vec<(Ivl, bool)>> {
    let (z, k) = (exact(wall.frame.z().as_vec()), Ivl::from(wall.slope));
    let square = |v: [Ivl; 3], along: Ivl| {
        let [a, b, c] = v;
        let [x, y, w] = z;
        [a - x * along, b - y * along, c - w * along]
    };
    let (from, along) = (apart(wall.frame.origin(), line.from), exact(line.along));
    let (rise, climb) = (dot(from, z), dot(along, z));
    let (p, d) = (square(from, rise), square(along, climb));
    // Its radius, by all it may be off, beside the line's start, and how much that grows along the line.
    let lean = 1.0 + wall.slope.abs();
    let start = Ivl::from(wall.radius) + k * rise + Ivl::new(-room * lean, room * lean);
    round_hits([p, d], [start, k * climb], lean)
}

/// Where `line` crosses the ball about `centre` of radius `radius`, or anything within `room` of it, and
/// whether it goes away from the centre there; none and `None` as in [`wall_hits`].
fn ball_hits(line: Line, centre: Point3, radius: f64, room: f64) -> Option<Vec<(Ivl, bool)>> {
    let from = apart(centre, line.from);
    let start = Ivl::from(radius) + Ivl::new(-room, room);
    round_hits([from, exact(line.along)], [start, Ivl::from(0.0)], 1.0)
}

/// Where `p + d t` is `start + grow t` long, that not under 0, and whether it grows past it there. `lean`
/// is the length of the slant of what it crosses over its height. `None` where it comes near without that
/// being proved, or goes through at under [`SLOPE`].
fn round_hits(
    [p, d]: [[Ivl; 3]; 2],
    [start, grow]: [Ivl; 2],
    lean: f64,
) -> Option<Vec<(Ivl, bool)>> {
    // A square in `t`.
    let speed = dot(d, d) - grow.square();
    let half = dot(p, d) - start * grow;
    let beyond = half.square() - speed * (dot(p, p) - start.square());
    if beyond.hi < 0.0 {
        return Some(Vec::new());
    }
    let root = beyond.sqrt();
    if !(beyond.lo > 0.0 && speed.mig() >= SLOPE * SLOPE) {
        return None;
    }
    let none = Ivl::from(0.0);
    let mut out = Vec::new();
    for (t, leaves) in [
        ((none - half - root) / speed, false),
        ((root - half) / speed, true),
    ] {
        // On a cone's other half there is nothing.
        let r = start + grow * t;
        if r.hi < 0.0 {
            continue;
        }
        // How fast it goes through the wall, as a share of its length.
        if !(t.is_finite() && r.lo > 0.0 && root.lo >= SLOPE * lean * r.hi) {
            return None;
        }
        out.push((t, leaves));
    }
    Some(out)
}

/// The middle of the place `t` on `line`, and how far from it that may be.
fn place(line: Line, t: Ivl, room: f64) -> (Point3, f64) {
    let mid = t.mid();
    let off = (t.hi - mid).max(mid - t.lo) * line.along.length();
    (line.from + line.along * mid, off * (1.0 + SLOPE) + room)
}

/// The middles of the widest gaps between `angles`, round the turn.
fn between(mut angles: Vec<f64>) -> Vec<f64> {
    for a in &mut angles {
        *a = a.rem_euclid(TAU);
    }
    angles.sort_by(f64::total_cmp);
    let next = angles.iter().skip(1).copied();
    let next = next.chain(angles.first().map(|a| a + TAU));
    let mut gaps: Vec<[f64; 2]> = angles.iter().zip(next).map(|(&a, b)| [a, b]).collect();
    gaps.sort_by(|[a, b], [c, d]| (d - c).total_cmp(&(b - a)));
    gaps.truncate(MOST_ROUND);
    gaps.into_iter().map(|[a, b]| 0.5 * (a + b)).collect()
}

/// Which way piece `p` crosses the ruling at `angle`, known to within `turn`: 1 where the angle grows
/// along it, -1 where it falls, as its ends lie on both sides, and 0 where its hull keeps clear. `None`
/// where none of that is proved.
fn passes(p: &Piece, angle: f64, turn: f64) -> Option<i8> {
    let [a, b] = p.blocked();
    let arcs = vec![[a - turn, b + turn]];
    if b - a + 2.0 * turn < TAU && (Blocked { arcs }).clear(angle) {
        return Some(0);
    }
    let ([a, b], clear) = (p.arc, p.pad + turn);
    let middle = 0.5 * (a + b);
    // Each angle from the middle of the arc, which is under half a turn.
    let from = |angle: f64| wrap_angle(angle - middle);
    let (at, [s, e]) = (from(angle), p.ends.map(from));
    let between = b - a < PI && s.min(e) + clear < at && at < s.max(e) - clear;
    between.then_some(if s < e { 1 } else { -1 })
}

#[cfg(test)]
mod tests;
