// Written for solidcorex. Apache-2.0.
//! Row `PF6877`: that a strip a round takes has no width inside, not only along its edges.
//!
//! A strip is thrown away because every edge of its loop is within the zone of one straight edge.
//! On a plane that says it of the whole face. On a net it does not: the face may bulge between
//! edges that lie where a flat one's would. [`flat_inside`] bounds the trimmed face itself.
//!
//! **The proof.** Let `X` be the unit direction of the straight edge, `N` the direction across it
//! in the face, both fixed. In uv take the two linear functions `g`, how far a step goes along
//! `X`, and `f`, how far it goes along `N`, by the surface's partials at one place. A linear
//! function on the part of a region between two lines is largest and least on the region's
//! boundary, or on the lines at a point of the boundary. So the part of the face with `g` in a slab lies
//! in the parallelogram of that slab and the range of `f` over the boundary in the slab, both
//! read off the pcurves of its loop. Over the parallelogram the surface stands off its middle by the
//! mean value theorem, the partials enclosed over a box round it. A slab that is not
//! told is halved, `f` taken again from the partials there, or cut across where the partials across it leave more open. Every reading is an enclosure,
//! none a sample.
//!
//! The loop is the face's own, with the sides that are to leave it: without them the region would be
//! closed by a straight line in uv, and what a side bows out past it would go unread.

use scx_brep::{EdgeUse, UseGeom};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::Resolution;
use scx_num::budget::Budget;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{NEAR, Surface};

use crate::edge_reach::PIECES;
use crate::insert::InsertError;

/// A piece of a loop's boundary in uv, over its interval, in the loop's order.
#[derive(Debug, Clone)]
pub(crate) struct Side {
    pub(crate) curve: Curve2,
    pub(crate) over: Extent1d,
    /// Whether the loop runs against the curve.
    pub(crate) reversed: bool,
    /// Whole periods the piece is moved by, so that it goes on from the one before ([`unrolled`]).
    pub(crate) by: [f64; 2],
}

/// The straight edge every other edge of the strip is within the zone of.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Straight {
    at: Point3,
    along: Vec3,
    long: f64,
    /// How far the edge itself may stand off the line.
    off: f64,
}

impl Straight {
    /// The line `curve` lies on over `over`, to half the width a gap at the zone is read to, or to a
    /// 32nd of that where it does; `None` where it lies on none.
    pub(crate) fn of(curve: &Curve, over: Extent1d, res: Resolution) -> Option<Self> {
        let most = 0.5 * NEAR * res.zone().mm();
        let on = |off: f64| Some((curve.line_within(over, off)?, off));
        let ((at, along), off) = on(most / 32.0).or_else(|| on(most))?;
        let long = (curve.point(over.max()) - at).dot(along).abs();
        Some(Self {
            at,
            along,
            long,
            off,
        })
    }

    pub(crate) const fn along(self) -> Vec3 {
        self.along
    }

    pub(crate) const fn long(self) -> f64 {
        self.long
    }
}

/// An edge the ask put within the zone of the straight one, and where along that. As built it may
/// stand off by its fit too: what of the face lies past the zone there is the edge's doing only
/// where it lies that near the edge.
#[derive(Debug, Clone)]
pub(crate) struct AskedEdge {
    pub(crate) line: Straight,
    pub(crate) on: Stretches,
}

/// What a face is held to ([`flat_inside`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Room<'a> {
    /// How far from the straight edge it may stand.
    pub(crate) within: f64,
    /// The edges beside it that may stand off it by [`Room::fit`] more.
    pub(crate) asked: &'a [AskedEdge],
    pub(crate) fit: f64,
    /// How far past the straight edge's ends it may run.
    pub(crate) past: f64,
}

/// The stretches along `unit`, as `unit . p`, where the ask put a rail within the zone of the
/// edge beside it: each of `runs`, on the rail's parameter, and past an end of the rail that its
/// run reaches all that lies beyond, where the strip's short sides slant and its far edge runs on.
/// Each is `slack` longer than the run, by which two cuts are one.
#[derive(Debug, Clone, Default)]
pub(crate) struct Stretches(Vec<[f64; 2]>);

impl Stretches {
    pub(crate) fn of(
        (rail, over): (&Curve, Extent1d),
        runs: impl IntoIterator<Item = Extent1d>,
        unit: Vec3,
        slack: f64,
    ) -> Self {
        let at = |t: f64| rail.point(t).to_vec().dot(unit);
        let up = at(over.max()) > at(over.min());
        let ends = runs.into_iter().map(|r| {
            let (from, to) = (r.min().max(over.min()), r.max().min(over.max()));
            let (a, b) = if up {
                (at(from), at(to))
            } else {
                (at(to), at(from))
            };
            let (first, last) = (from <= over.min(), to >= over.max());
            let (open_lo, open_hi) = if up { (first, last) } else { (last, first) };
            [
                if open_lo {
                    f64::NEG_INFINITY
                } else {
                    a - slack
                },
                if open_hi { f64::INFINITY } else { b + slack },
            ]
        });
        Self(ends.collect())
    }

    /// Whether any of `[lo, hi]` lies in one of them.
    fn touch(&self, lo: f64, hi: f64) -> bool {
        self.0.iter().any(|[a, b]| *a <= hi && lo <= *b)
    }

    /// Whether all of `[lo, hi]` lies in one of them.
    fn hold(&self, lo: f64, hi: f64) -> bool {
        self.0.iter().any(|[a, b]| *a <= lo && hi <= *b)
    }

    /// Whether all of `curve` over `over` lies in one of them.
    pub(crate) fn hold_all(&self, curve: &Curve, over: Extent1d, unit: Vec3) -> bool {
        let dot = |p: Vec3<Ivl>| p.dot(ivl3(unit));
        let [d] = curve.enclose_jet_over(over.min(), over.max()).d;
        let d = dot(d);
        // one way along it, between its ends; else within its box
        let r = if d.lo >= 0.0 || d.hi <= 0.0 {
            let at = |t: f64| dot(curve.point_over(Ivl::from(t)).to_vec());
            at(over.min()).hull(at(over.max()))
        } else {
            dot(curve.enclose_over(over.min(), over.max()).to_vec())
        };
        self.hold(r.lo, r.hi)
    }
}

fn ivl3(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// A linear function of uv.
type Linear = [f64; 2];

fn linear([a, b]: Linear, p: [Ivl; 2]) -> Ivl {
    let [u, v] = p;
    Ivl::from(a) * u + Ivl::from(b) * v
}

fn width(i: Ivl) -> f64 {
    i.hi - i.lo
}

impl Side {
    /// The image of `u`; `None` for a collapsed edge's, a point.
    pub(crate) fn of(u: &EdgeUse) -> Option<Self> {
        match &u.geom {
            UseGeom::Pcurve { curve, interval } => Some(Self {
                curve: curve.clone(),
                over: *interval,
                reversed: u.sense == Sense::Reversed,
                by: [0.0; 2],
            }),
            UseGeom::Point(_) => None,
        }
    }

    /// The range of `w` over `[a, b]` of the piece.
    fn range(&self, [a, b]: [f64; 2], w: Linear) -> Ivl {
        let t = 0.5 * (a + b);
        let p = self.curve.point_over(Ivl::from(t));
        let [d] = self.curve.enclose_jet_over(a, b).d;
        let [u, v] = self.by.map(Ivl::from);
        linear(w, [p.x + u, p.y + v]) + linear(w, [d.x, d.y]) * (Ivl::new(a, b) - Ivl::from(t))
    }

    /// The range of `f` over the part of the piece where `g` may lie in `slab`, `None` for no part. A
    /// part that halving tells no better, or that `cuts` leaves no halving for, counts whole: the
    /// range is then wide, and never short of a piece of the boundary.
    fn across(
        &self,
        [g, f]: [Linear; 2],
        slab: Ivl,
        cuts: &mut Cuts<'_>,
    ) -> Result<Option<Ivl>, InsertError> {
        let whole = [self.over.min(), self.over.max()];
        let mut left = vec![(whole, self.range(whole, g))];
        let mut all: Option<Ivl> = None;
        while let Some(([a, b], r)) = left.pop() {
            if r.hi < slab.lo || r.lo > slab.hi {
                continue;
            }
            let m = 0.5 * (a + b);
            let inside = slab.lo <= r.lo && r.hi <= slab.hi;
            let told = inside || width(r) <= width(slab) || m <= a || m >= b;
            if !told && cuts.take()? {
                let halves = [[a, m], [m, b]].map(|h| (h, self.range(h, g)));
                // half as wide, but for the rounding of its middle: where that is the most of it
                // the halves of these are as wide again
                if halves.iter().all(|(_, h)| width(*h) <= 0.75 * width(r)) {
                    left.extend(halves);
                    continue;
                }
            }
            let part = self.range([a, b], f);
            all = Some(all.map_or(part, |x| x.hull(part)));
        }
        Ok(all)
    }

    fn point(&self, t: f64) -> Point2 {
        let (p, [u, v]) = (self.curve.point(t), self.by);
        Point2::new(p.x + u, p.y + v)
    }

    fn ends(&self) -> [Point2; 2] {
        let [a, b] = [self.over.min(), self.over.max()].map(|t| self.point(t));
        if self.reversed { [b, a] } else { [a, b] }
    }
}

/// The halvings one proof may spend on where the boundary passes its slabs, all of them together:
/// a boundary that enters a slab and leaves it takes some twenty each way, so sixteen a cell with cells
/// to spare. Each is charged.
struct Cuts<'a> {
    left: u32,
    budget: &'a mut Budget,
}

impl Cuts<'_> {
    /// Whether one is left, and takes it.
    fn take(&mut self) -> Result<bool, InsertError> {
        if self.left == 0 {
            return Ok(false);
        }
        self.budget.charge(1).map_err(InsertError::Exhausted)?;
        self.left -= 1;
        Ok(true)
    }
}

/// `sides` each moved by whole periods of the surface to within half of one of where the last ends: on a
/// cylinder the images of two edges on one ruling may stand a turn apart, and the face between them is no
/// turn wide.
fn unrolled(sides: &[Side], surface: &Surface) -> Vec<Side> {
    let domain = surface.domain();
    let near = |d: ParamDomain, from: f64, to: f64| {
        let turns = |p: f64| p * ((to - from) / p).round();
        d.period().map_or(0.0, turns)
    };
    let mut last: Option<Point2> = None;
    let moved = sides.iter().map(|s| {
        let mut s = s.clone();
        if let Some(to) = last {
            let [from, _] = s.ends();
            let by = [near(domain.u, from.x, to.x), near(domain.v, from.y, to.y)];
            s.by = by;
        }
        let [_, end] = s.ends();
        last = Some(end);
        s
    });
    moved.collect()
}

/// `sides` with what lies between one's end and the next one's start, so the boundary closes.
fn closed(sides: &[Side]) -> Vec<Side> {
    let next = sides.iter().cycle().skip(1);
    let mut all = sides.to_vec();
    all.extend(sides.iter().zip(next).filter_map(|(a, b)| {
        let ([_, p], [q, _]) = (a.ends(), b.ends());
        Some(Side {
            curve: Curve2::Line(Line2::new(p, q - p).ok()?),
            over: Extent1d::new(0.0, 1.0)?,
            reversed: false,
            by: [0.0; 2],
        })
    }));
    all
}

/// The part of `r` in `domain`: the face lies on its surface, so what of a parallelogram's box is
/// off it holds none of the face.
fn within(r: Ivl, domain: ParamDomain) -> Option<[f64; 2]> {
    let [lo, hi] = match domain {
        ParamDomain::Bounded(e) => [r.lo.max(e.min()), r.hi.min(e.max())],
        _ => [r.lo, r.hi],
    };
    (lo <= hi && lo.is_finite() && hi.is_finite()).then_some([lo, hi])
}

/// The directions the strip is read in: along it, across it in the face, and off the face.
struct Axes([Vec3; 3]);

impl Axes {
    fn of(&self, v: Vec3<Ivl>) -> [Ivl; 3] {
        self.0.map(|a| v.dot(ivl3(a)))
    }
}

/// The surface's point and partials at `uv`, in 3-space.
fn at(surface: &Surface, uv: Point2) -> Option<[Vec3<Ivl>; 3]> {
    let j = surface.jet1_over(Extent2d::from_bounds(uv.x, uv.y, uv.x, uv.y)?)?;
    Some([j.p, j.su, j.sv])
}

fn mid3(v: Vec3<Ivl>) -> Vec3 {
    Vec3::new(v.x.mid(), v.y.mid(), v.z.mid())
}

/// How far a step in uv goes along `dir`, by the partials `[su, sv]`.
fn step_along([su, sv]: [Vec3; 2], dir: Vec3) -> Linear {
    [su.dot(dir), sv.dot(dir)]
}

/// A parallelogram of uv: the uv where `g` is in `slab` and `f` in `across`, and its middle.
#[derive(Debug, Clone, Copy)]
struct Cell {
    slab: Ivl,
    f: Linear,
    across: Ivl,
    mid: Point2,
}

/// What is left to read: a slab with a uv close to it, or a part of one already found.
enum Left {
    Slab(Ivl, Point2),
    Cell(Cell),
}

/// How a cell stands to what it is allowed ([`Strip::read`]).
enum Read {
    Within,
    /// All of it is past.
    Past,
    /// Not told; whether its partials along the strip leave more open than those across it.
    Open {
        along: bool,
    },
}

struct Strip<'a> {
    surface: &'a Surface,
    sides: Vec<Side>,
    line: Straight,
    axes: Axes,
    g: Linear,
    room: Room<'a>,
}

impl Strip<'_> {
    /// The range of `f` in `slab`, and the uv of the middle.
    fn middle(
        &self,
        slab: Ivl,
        f: Linear,
        cuts: &mut Cuts<'_>,
    ) -> Result<Option<(Ivl, Point2)>, InsertError> {
        let mut all: Option<Ivl> = None;
        for side in &self.sides {
            if let Some(part) = side.across([self.g, f], slab, cuts)? {
                all = Some(all.map_or(part, |x| x.hull(part)));
            }
        }
        Ok(all.and_then(|across| {
            let to = [Ivl::from(slab.mid()), Ivl::from(across.mid())];
            let [u, v] = Self::uv([self.g, f], to)?;
            Some((across, Point2::new(u.mid(), v.mid())))
        }))
    }

    /// The uv where `[g, f]` take the values `to`.
    fn uv([[a, b], [c, d]]: [Linear; 2], [g, f]: [Ivl; 2]) -> Option<[Ivl; 2]> {
        let i = Ivl::from;
        let det = i(a) * i(d) - i(b) * i(c);
        (det.lo > 0.0 || det.hi < 0.0)
            .then(|| [(i(d) * g - i(b) * f) / det, (i(a) * f - i(c) * g) / det])
    }

    /// `uv` moved onto the surface's domain.
    fn on_domain(&self, uv: Point2) -> Point2 {
        let domain = self.surface.domain();
        let clamped = |d: ParamDomain, x: f64| match d {
            ParamDomain::Bounded(e) => x.clamp(e.min(), e.max()),
            _ => x,
        };
        Point2::new(clamped(domain.u, uv.x), clamped(domain.v, uv.y))
    }

    /// The cell the part of the face with `g` in `slab` lies in, `f` by the partials at its middle,
    /// found from a uv `near` it.
    fn cell(
        &self,
        slab: Ivl,
        near: Point2,
        cuts: &mut Cuts<'_>,
    ) -> Result<Option<Cell>, InsertError> {
        let [_, across, _] = self.axes.0;
        let f_at = |uv: Point2| {
            let [_, su, sv] = at(self.surface, uv)?;
            Some(step_along([mid3(su), mid3(sv)], across))
        };
        let Some(f) = f_at(near) else {
            return Ok(None);
        };
        let Some((_, m)) = self.middle(slab, f, cuts)? else {
            return Ok(None);
        };
        let Some(f) = f_at(self.on_domain(m)) else {
            return Ok(None);
        };
        let at = self.middle(slab, f, cuts)?;
        Ok(at.map(|(across, m)| Cell {
            slab,
            f,
            across,
            mid: self.on_domain(m),
        }))
    }

    /// How far a point that stands `[x, y, z]` from the line's start, along [`Strip::axes`], stands
    /// from the line of `edge`, and how much of that is told by where along it the point is.
    fn off_edge(&self, edge: Straight, [x, y, z]: [Ivl; 3]) -> (Ivl, f64) {
        let [px, py, pz] = self
            .axes
            .of(ivl3(edge.at.to_vec()) - ivl3(self.line.at.to_vec()));
        let [dx, dy, dz] = self.axes.of(ivl3(edge.along));
        if dx.lo <= 0.5 && dx.hi >= -0.5 {
            return (Ivl::new(0.0, f64::INFINITY), 0.0);
        }
        let (by_y, by_z) = ((x - px) * dy / dx, (x - px) * dz / dx);
        let off = (y - py - by_y).square() + (z - pz - by_z).square();
        (off.sqrt(), width(by_y).max(width(by_z)))
    }

    /// The two halves of `c`, cut along the strip or across it.
    fn halves(&self, c: Cell, along: bool) -> Option<[Cell; 2]> {
        let cut = |i: Ivl| [Ivl::new(i.lo, i.mid()), Ivl::new(i.mid(), i.hi)];
        let two = if along {
            cut(c.slab).map(|slab| Cell { slab, ..c })
        } else {
            cut(c.across).map(|across| Cell { across, ..c })
        };
        let [a, b] = two.map(|c| {
            let at = [c.slab, c.across].map(|i| Ivl::from(i.mid()));
            let [u, v] = Self::uv([self.g, c.f], at)?;
            let mid = self.on_domain(Point2::new(u.mid(), v.mid()));
            Some(Cell { mid, ..c })
        });
        Some([a?, b?])
    }

    /// How the surface over `c` stands to the line, and past [`Room::within`] of it to the edges asked. `None`
    /// where it is not read.
    fn read(&self, c: Cell) -> Option<Read> {
        let Cell {
            slab,
            f,
            across,
            mid: m,
        } = c;
        let domain = self.surface.domain();
        let [u, v] = Self::uv([self.g, f], [slab, across])?;
        let (u, v) = (
            within(u.hull(Ivl::from(m.x)), domain.u)?,
            within(v.hull(Ivl::from(m.y)), domain.v)?,
        );
        let jet = self
            .surface
            .jet1_over(Extent2d::from_bounds(u[0], v[0], u[1], v[1])?)?;
        let from_line = |p: Vec3<Ivl>| self.axes.of(p - ivl3(self.line.at.to_vec()));
        // from the middle, a step of `[g, f]` at a time
        let at_m = [Ivl::from(m.x), Ivl::from(m.y)];
        let steps = [slab - linear(self.g, at_m), across - linear(f, at_m)];
        let [p, _, _] = at(self.surface, m)?;
        let (su, sv) = (self.axes.of(jet.su), self.axes.of(jet.sv));
        let [[a, b], [c, d]] = [self.g, f];
        let i = Ivl::from;
        let det = i(a) * i(d) - i(b) * i(c);
        let mut leaves = [0.0_f64; 2];
        let mut stands = [Ivl::from(0.0); 3];
        let from = from_line(p).into_iter().zip(from_line(jet.p));
        for (k, (((p, all), su), sv)) in from.zip(su).zip(sv).enumerate() {
            let by_g = (su * i(d) - sv * i(c)) / det * steps[0];
            let by_f = (sv * i(a) - su * i(b)) / det * steps[1];
            // the way along the strip is no distance from the line
            if k > 0 {
                leaves[0] = leaves[0].max(width(by_g));
                leaves[1] = leaves[1].max(width(by_f));
            }
            // both hold it
            let r = p + by_g + by_f;
            *stands.get_mut(k)? = Ivl::new(r.lo.max(all.lo), r.hi.min(all.hi));
        }
        let [x, y, z] = stands;
        let apart = (y.square() + z.square()).sqrt();
        let base = self.line.at.to_vec().dot(self.line.along);
        let (lo, hi) = (base + x.lo, base + x.hi);
        let room = self.room;
        let mut asked = room.asked.iter().filter(|a| a.on.touch(lo, hi));
        // past the line's ends: within the same of that end, or a tail
        let over = (-x.lo).max(x.hi - self.line.long).max(0.0);
        let to_end = (Ivl::from(apart.hi).square() + Ivl::from(over).square()).sqrt();
        let within = room.within - self.line.off;
        if to_end.hi <= within || (over <= room.past && apart.hi <= within) {
            return Some(Read::Within);
        }
        let mut near_one = false;
        for a in asked.by_ref() {
            let (off, along) = self.off_edge(a.line, stands);
            let held = a.on.hold(lo, hi);
            if held
                && over <= room.past
                && apart.hi <= within + room.fit
                && off.hi <= room.fit - a.line.off
            {
                return Some(Read::Within);
            }
            near_one |= off.lo <= room.fit;
            leaves[0] = leaves[0].max(along);
        }
        // past the line, and nothing asked is by it
        if apart.lo > room.within && !near_one {
            return Some(Read::Past);
        }
        Some(Read::Open {
            along: leaves[0] >= leaves[1],
        })
    }
}

/// Whether the face of `surface` within the loop `sides` is proved within `room` of the straight
/// edge `line` all over: what the strip's edges are held to, asked of its inside. `sides` is the
/// whole loop, the sides that are to leave it as well. A plane's
/// inside lies between its edges and is not read.
///
/// # Errors
///
/// A spent budget.
// perf: one box of partials and the loop's pcurves for a net written flat; a net that bends is
// halved, up to [`PIECES`] boxes
pub(crate) fn flat_inside(
    surface: &Surface,
    sides: &[Side],
    line: Straight,
    room: Room<'_>,
    budget: &mut Budget,
) -> Result<bool, InsertError> {
    if matches!(surface, Surface::Plane(_)) {
        return Ok(true);
    }
    let Some((strip, slab, start)) = strip(surface, sides, line, room) else {
        return Ok(false);
    };
    let mut cuts = Cuts {
        left: 16 * PIECES,
        budget,
    };
    let mut left = vec![Left::Slab(slab, start)];
    let mut read = 0;
    while let Some(next) = left.pop() {
        cuts.budget.charge(1).map_err(InsertError::Exhausted)?;
        read += 1;
        let whole = matches!(next, Left::Slab(..));
        let cell = match next {
            Left::Slab(slab, near) => strip.cell(slab, near, &mut cuts)?,
            Left::Cell(c) => Some(c),
        };
        let Some(cell) = cell else {
            return Ok(false);
        };
        let along = match strip.read(cell) {
            Some(Read::Within) => continue,
            Some(Read::Open { along }) if read < PIECES => along,
            _ => return Ok(false),
        };
        // `g` and `f` are lengths: a slab shorter than the room tells no more, nor does a cell
        // narrower than what the room and an asked edge's fit share, half the width a gap is read to
        // where the edge stands past by one and a half of the two
        let fine = if along {
            width(cell.slab) <= room.within
        } else {
            width(cell.across) <= 0.25 * NEAR * room.within
        };
        if fine {
            return Ok(false);
        }
        if along && whole {
            let c = cell.slab.mid();
            let halves = [Ivl::new(cell.slab.lo, c), Ivl::new(c, cell.slab.hi)];
            left.extend(halves.map(|h| Left::Slab(h, cell.mid)));
        } else if let Some(two) = strip.halves(cell, along) {
            left.extend(two.map(Left::Cell));
        } else {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The strip, all of it as one slab, and a uv on it.
fn strip<'a>(
    surface: &'a Surface,
    sides: &[Side],
    line: Straight,
    room: Room<'a>,
) -> Option<(Strip<'a>, Ivl, Point2)> {
    let sides = unrolled(sides, surface);
    // the middle of the longest side
    let first = sides.iter().max_by(|a, b| {
        let long = |s: &Side| {
            let [p, q] = s.ends();
            (surface.point(p) - surface.point(q)).length()
        };
        long(a).total_cmp(&long(b))
    })?;
    let start = first.point(first.over.mid());
    let [_, su, sv] = at(surface, start)?;
    let (su, sv) = (mid3(su), mid3(sv));
    let unit = |v: Vec3| {
        let l = v.length();
        (l > 0.0 && l.is_finite()).then(|| v / l)
    };
    let across = unit(su.cross(sv).cross(line.along))?;
    let g = step_along([su, sv], line.along);
    let strip = Strip {
        surface,
        sides: closed(&sides),
        line,
        axes: Axes([line.along, across, line.along.cross(across)]),
        g,
        room,
    };
    let slab = strip
        .sides
        .iter()
        .map(|s| s.range([s.over.min(), s.over.max()], g))
        .reduce(Ivl::hull)?;
    Some((strip, slab, start))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use scx_curve::Line;
    use scx_num::fmath;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// The control values of a parameter in quartic pieces that meet at `at`, and its knots.
    fn cuts(at: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let piece = |a: f64, b: f64| (1..=4).map(move |k| a + (b - a) * f64::from(k) / 4.0);
        let mut c = vec![at[0]];
        c.extend(at.windows(2).flat_map(|x| piece(x[0], x[1])));
        let mut k = vec![at[0]; 5];
        k.extend(at[1..].iter().flat_map(|x| [*x; 4]));
        k.push(at[at.len() - 1]);
        (c, k)
    }

    /// The strip `y` 0..`w`, `z` 2y..60 - 2y of a face near `x` = 100, on a net over `y` 0..10 with a
    /// knot line at `y` = `w`. Its own patch is quartic each way, its middle control point off the
    /// plane so that the middle of the patch over `z` shares `part` stands `h` off: the bulge
    /// `16 t^2 (1 - t)^2` in both. Its uv is `(way y, z share)`.
    fn strip(w: f64, h: f64, part: [f64; 2], way: f64) -> (Surface, Vec<Side>, Curve, Extent1d) {
        let ((ys, ku), (ss, kv)) = (cuts(&[0.0, w, 10.0]), cuts(&[0.0, part[0], part[1], 1.0]));
        let place = |y: f64, s: f64| 2.0 * y + s * (60.0 - 4.0 * y);
        let mut points: Vec<[f64; 3]> = ys
            .iter()
            .flat_map(|&y| ss.iter().map(move |&s| [100.0, y, place(y, s)]))
            .collect();
        points[2 * ss.len() + 6][0] += h * fmath::powi(16.0 / 6.0, 2);
        let (mut ku, mut points_of) = (ku, points);
        if way < 0.0 {
            // the same surface with its first parameter counted down
            ku = ku.iter().rev().map(|x| -x).collect();
            points_of = points_of
                .chunks(ss.len())
                .rev()
                .flatten()
                .copied()
                .collect();
        }
        let net = Net::new(ys.len(), ss.len(), points_of).unwrap();
        let knots = |k| KnotVector::new(4, k).unwrap();
        let net = NurbsSurface::new(knots(ku), knots(kv), net, None).unwrap();
        let side = |p: [f64; 2], q: [f64; 2]| {
            let [p, q] = [p, q].map(|[u, v]| Point2::new(way * u, v));
            Side {
                curve: Curve2::Line(Line2::new(p, q - p).unwrap()),
                over: Extent1d::new(0.0, 1.0).unwrap(),
                reversed: false,
                by: [0.0; 2],
            }
        };
        let sides = vec![
            side([0.0, 0.0], [0.0, 1.0]),
            side([0.0, 1.0], [w, 1.0]),
            side([w, 1.0], [w, 0.0]),
            side([w, 0.0], [0.0, 0.0]),
        ];
        let far = Line::new(Point3::new(100.0, 0.0, 0.0), Vec3::Z).unwrap();
        let over = Extent1d::new(0.0, 60.0).unwrap();
        (
            Surface::Nurbs(std::sync::Arc::new(net)),
            sides,
            Curve::Line(far),
            over,
        )
    }

    /// [`flat_inside`] at the zone, `asked` the edges the ask put there.
    fn read(net: &Surface, sides: &[Side], line: Straight, asked: &[AskedEdge], zone: f64) -> bool {
        let room = Room {
            within: zone,
            asked,
            fit: crate::strip::zone_as_built(zone) - zone,
            past: 0.5 * zone,
        };
        flat_inside(net, sides, line, room, &mut Budget::unlimited()).unwrap()
    }

    /// A rail the ask puts the zone from the far edge is built with its fit on top. A flat strip a
    /// thousandth and a half of the zone past it is no wider than that rail makes it, where the
    /// rail was asked and nowhere else. A bulge that stands less than a thousandth past the zone, clear of
    /// a rail that lies inside it, is the face's own and is not allowed for it.
    #[test]
    fn only_an_asked_rail_may_stand_past_the_zone() {
        let res = Resolution::default();
        let zone = res.zone().mm();
        let rail_at = |w: f64, run: [f64; 2]| {
            let rail = Line::new(Point3::new(100.0, w, 2.0 * w), Vec3::Z).unwrap();
            let (rail, over) = (
                Curve::Line(rail),
                Extent1d::new(0.0, 60.0 - 4.0 * w).unwrap(),
            );
            let run = Extent1d::new(run[0], run[1].min(over.max())).unwrap();
            [AskedEdge {
                line: Straight::of(&rail, over, res).unwrap(),
                on: Stretches::of((&rail, over), [run], Vec3::Z, zone),
            }]
        };
        let w = 1.0015 * zone;
        let (net, sides, far, over) = strip(w, 0.0, [0.25, 0.75], 1.0);
        let line = Straight::of(&far, over, res).unwrap();
        assert!(read(&net, &sides, line, &rail_at(w, [0.0, 60.0]), zone));
        assert!(!read(&net, &sides, line, &rail_at(w, [0.0, 30.0]), zone));
        assert!(!read(&net, &sides, line, &[], zone));

        let w = 0.9 * zone;
        let farthest = |h: f64| {
            (0..=1000).fold(0.0_f64, |m, k| {
                let t = f64::from(k) / 1000.0;
                let up = h * 16.0 * fmath::powi(t * (1.0 - t), 2);
                m.max(fmath::hypot(up, w * t))
            })
        };
        let (mut lo, mut hi) = (0.8 * zone, zone);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if farthest(m) < 1.0007 * zone {
                lo = m;
            } else {
                hi = m;
            }
        }
        for h in [lo, -lo] {
            let (net, sides, far, over) = strip(w, h, [0.25, 0.75], 1.0);
            let line = Straight::of(&far, over, res).unwrap();
            let told = read(&net, &sides, line, &rail_at(w, [0.0, 60.0]), zone);
            assert!(!told, "h {h:e}");
        }
    }

    /// A strip 8e-6 wide, one end slanted, the other bowed down by `4e-6 t (1 - t)` as a collapse is about to
    /// take it, with a bulge of 1e-3 wholly between that end and the straight line between its corners, a
    /// patch 3.2e-6 by 6e-7. The face's own loop holds the bulge. Closed by the straight line, as the loop
    /// is once the end has left it, it does not, and the strip reads flat. With no bulge the own loop does too.
    #[test]
    fn a_side_that_is_to_leave_still_bounds_the_strip() {
        let res = Resolution::default();
        let (zone, w) = (res.zone().mm(), 8e-6);
        let (ys, ku) = cuts(&[0.0, 0.3 * w, 0.7 * w, 10.0]);
        let (zs, kv) = cuts(&[-1e-5, -8e-7, -2e-7, 61.0]);
        let p = |y: f64, z: f64| Point2::new(y, z);
        let side = |a: Point2, b: Point2| Side {
            curve: Curve2::Line(Line2::new(a, b - a).unwrap()),
            over: Extent1d::new(0.0, 1.0).unwrap(),
            reversed: false,
            by: [0.0; 2],
        };
        let knots = |d, k| KnotVector::new(d, k).unwrap();
        let bow = NurbsCurve::new(
            knots(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
            vec![[0.0, 0.0], [0.5 * w, -2e-6], [w, 0.0]],
            None,
        );
        let top = 60.0 - 2.0 * w;
        let left = vec![
            side(p(w, 0.0), p(w, top)),
            side(p(w, top), p(0.0, 60.0)),
            side(p(0.0, 60.0), p(0.0, 0.0)),
        ];
        let mut own = left.clone();
        own.push(Side {
            curve: Curve2::Nurbs(std::sync::Arc::new(bow.unwrap())),
            ..left[0].clone()
        });
        let far = Curve::Line(Line::new(Point3::new(100.0, 0.0, 0.0), Vec3::Z).unwrap());
        let line = Straight::of(&far, Extent1d::new(0.0, 60.0).unwrap(), res).unwrap();
        for h in [0.0, 1e-3, -1e-3] {
            let mut points: Vec<[f64; 3]> = ys
                .iter()
                .flat_map(|&y| zs.iter().map(move |&z| [100.0, y, z]))
                .collect();
            points[6 * zs.len() + 6][0] += h * fmath::powi(16.0 / 6.0, 2);
            let net = Net::new(ys.len(), zs.len(), points).unwrap();
            let net = NurbsSurface::new(knots(4, ku.clone()), knots(4, kv.clone()), net, None);
            let net = Surface::Nurbs(std::sync::Arc::new(net.unwrap()));
            assert_eq!(read(&net, &own, line, &[], zone), h == 0.0, "h {h:e}");
            assert!(read(&net, &left, line, &[], zone), "h {h:e}, the end gone");
        }
    }

    /// Two rulings of a cylinder of radius 1 at one angle, the image of one a turn from the other's: the face between
    /// them has no width, as where the images stand together. A quarter turn apart it has.
    #[test]
    fn two_rulings_a_turn_apart_in_uv_are_one() {
        let turn = 2.0 * core::f64::consts::PI;
        let frame = scx_num::frame::Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X);
        let radius = scx_num::units::Length::from_mm(1.0);
        let wall = scx_surface::Cylinder::new(frame.unwrap(), radius, Sense::Forward).unwrap();
        let wall = Surface::Cylinder(wall);
        let res = Resolution::default();
        let edge = Curve::Line(Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z).unwrap());
        let line = Straight::of(&edge, Extent1d::new(0.0, 36.0).unwrap(), res).unwrap();
        let ruling = |u: f64, [from, to]: [f64; 2]| {
            let (p, q) = (Point2::new(u, from), Point2::new(u, to));
            Side {
                curve: Curve2::Line(Line2::new(p, q - p).unwrap()),
                over: Extent1d::new(0.0, 1.0).unwrap(),
                reversed: false,
                by: [0.0; 2],
            }
        };
        for (a, b, flat) in [
            (0.0, 0.0, true),
            (turn, 0.0, true),
            (0.0, turn, true),
            (0.0, 0.25 * turn, false),
            (turn, 0.25 * turn, false),
        ] {
            let sides = [ruling(a, [0.0, 36.0]), ruling(b, [36.0, 0.0])];
            assert_eq!(
                read(&wall, &sides, line, &[], res.zone().mm()),
                flat,
                "{a} {b}"
            );
        }
    }

    /// A side that holds `g` at 2^40, where a rounding is as wide as the slab beside it: halving it
    /// never tells it from the slab. It counts whole, all of `f`, after a halving or two.
    #[test]
    fn a_side_no_halving_tells_from_the_slab_counts_whole() {
        let c = fmath::powi(2.0, 40);
        let up = Point2::new(c, 1.0) - Point2::new(c, 0.0);
        let side = Side {
            curve: Curve2::Line(Line2::new(Point2::new(c, 0.0), up).unwrap()),
            over: Extent1d::new(0.0, 1.0).unwrap(),
            reversed: false,
            by: [0.0; 2],
        };
        let slab = Ivl::new(c, c + fmath::powi(2.0, -12));
        let ways = [[1.0, 0.0], [0.0, 1.0]];
        for left in [0, 16 * PIECES] {
            let mut budget = Budget::unlimited();
            let mut cuts = Cuts {
                left,
                budget: &mut budget,
            };
            let f = side.across(ways, slab, &mut cuts).unwrap().unwrap();
            assert!(f.lo <= 0.0 && f.hi >= 1.0, "{f:?}");
            assert!(left - cuts.left <= 4, "{} halvings", left - cuts.left);
        }
        // out of halvings, a side that does pass the slab counts whole too
        let across = Side {
            curve: Curve2::Line(
                Line2::new(
                    Point2::new(0.0, 0.0),
                    Point2::new(1.0, 1.0) - Point2::new(0.0, 0.0),
                )
                .unwrap(),
            ),
            ..side
        };
        let slab = Ivl::new(0.5, 0.501);
        let mut budget = Budget::unlimited();
        for (left, most) in [(0, 2.0), (100, 0.01)] {
            let mut cuts = Cuts {
                left,
                budget: &mut budget,
            };
            let f = across.across(ways, slab, &mut cuts).unwrap().unwrap();
            assert!(f.lo <= 0.5 && f.hi >= 0.501 && width(f) <= most, "{f:?}");
        }
    }

    /// A strip 9e-6 wide whose edges all lie in the plane `x` = 100 and whose inside bulges off it.
    /// It has no width while the bulge's top, `h` off the plane,
    /// is within the zone of that edge, 0.985 of it at the farthest for `h` 8.7e-6 and 1.013 for 9.0e-6, nor is it for 1e-3, on either side of the plane,
    /// over all the strip's height or a hundredth of it, whichever way the parameter across counts.
    #[test]
    fn a_strip_that_bulges_between_its_edges_has_a_width() {
        let res = Resolution::default();
        let (zone, w) = (res.zone().mm(), 9e-6);
        // the farthest point of the bulge's middle section from the far edge
        let farthest = |h: f64| {
            (0..=1000).fold(0.0_f64, |m, k| {
                let t = f64::from(k) / 1000.0;
                m.max(fmath::hypot(
                    h * 16.0 * fmath::powi(t * (1.0 - t), 2),
                    w * t,
                ))
            })
        };
        assert!(farthest(8.7e-6) < 0.99 * zone && farthest(9.0e-6) > 1.01 * zone);
        for part in [[0.25, 0.75], [0.7, 0.71]] {
            for way in [1.0, -1.0] {
                for (h, flat) in [
                    (0.0, true),
                    (1e-8, true),
                    (8.7e-6, true),
                    (9.0e-6, false),
                    (1e-3, false),
                ] {
                    for h in [h, -h] {
                        let (net, sides, far, over) = strip(w, h, part, way);
                        let line = Straight::of(&far, over, res).unwrap();
                        let told = read(&net, &sides, line, &[], zone);
                        assert_eq!(told, flat, "h {h:e} over {part:?}, {way}");
                    }
                }
            }
        }
    }

    /// The allowance past the zone is the asked run's alone. A rail along `z` 0..20 is asked within
    /// the zone over 0..8: an edge beside that part has it, with the short side slanting off the
    /// rail's end there; one beside the rest, one across the run's end and one slanting off
    /// the other end have not. An edge given its run backwards along the rail is read the same.
    #[test]
    fn an_edge_beside_another_part_of_the_rail_keeps_the_bare_zone() {
        let zone = Resolution::default().zone().mm();
        let span = |a, b| Extent1d::new(a, b).unwrap();
        let line = |p: [f64; 3], q: [f64; 3]| {
            let [p, q] = [p, q].map(|[x, y, z]| Point3::new(x, y, z));
            Curve::Line(Line::new(p, q - p).unwrap())
        };
        let up = (
            line([0.0; 3], [0.0, 0.0, 1.0]),
            span(0.0, 20.0),
            span(0.0, 8.0),
        );
        let down = (
            line([0.0, 0.0, 20.0], [0.0, 0.0, 19.0]),
            span(0.0, 20.0),
            span(12.0, 20.0),
        );
        for (rail, over, run) in [up, down] {
            let s = Stretches::of((&rail, over), [run], Vec3::Z, zone);
            for (from, to, held) in [
                (0.0, 8.0, true),
                (8.0, 0.0, true),
                (0.0, -2e-5, true),
                (8.0, 20.0, false),
                (7.0, 9.0, false),
                (20.0, 20.0 + 2e-5, false),
            ] {
                let edge = line([0.0, zone, from], [0.0, 0.0, to]);
                let told = s.hold_all(&edge, span(0.0, 1.0), Vec3::Z);
                assert_eq!(told, held, "{from}..{to}");
            }
            let none = Stretches::of((&rail, over), [], Vec3::Z, zone);
            assert!(!none.hold_all(&rail, over, Vec3::Z));
        }
    }
}
