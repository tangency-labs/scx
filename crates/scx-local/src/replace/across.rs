// Written for solidcorex. Apache-2.0.
//! Walls that pass each other on a shell's open cylinder round (row `PF7356`).
//!
//! Two planes tangent to a round along two of its rulings, moved in, each meet the round's
//! cylinder again a way round it. Where the ways add up to the round between the rulings, neither
//! plane has a crossing of its own left there: the walls meet each other first, and the cavity
//! they close leaves the round shut. Each then ends square where the round begins
//! (`super::step`), one wall thick, and the round is open all the way across (the pin builds this
//! for a round split in two and refuses the whole one, solidcraft#33991).
//!
//! Closed form. With `r` the round's radius and `d` the moved plane's distance from the axis
//! towards its ruling (negative past the axis), the plane's line on the cylinder has gone round
//! by the angle `acos(d / r)` from the line it touched, at `d = r`. The ruling is that line, or
//! stands beside it where the plane touches the round only by the tolerance
//! ([`super::beside::touches`], row `PF8594`): the angle between the two is added. A plane along the
//! axis only by the tolerance has another `d` at each height, and near `d = r` that moves its line by
//! many tolerances: the least way over the stretch in question counts. Angles are the true ones
//! about the axis,
//! not the cylinder's `u`, which runs by rational quarters, and the round between two rulings is
//! taken from the one into the face, so neither the seam's place nor the turn `u` is read on
//! matters.
//!
//! Taken only where the arrangement is proved ([`Round::passing`]); else the edge is planned as
//! any other:
//! - each wall's edge has rulings across from it over its whole length, with nothing of the face's
//!   boundary between, and the two ways add up to the round there. What an edge covers is the
//!   stretch between the heights its line ends at, each checked against its use's end and its
//!   vertex and the gap taken off, never an enclosure of its pcurve, which can reach well past them;
//!   enclosures only say where the boundary may stand between, and what they leave open stands in
//!   the way;
//! - each of those, where its wall moves, is such an edge itself, so both walls end square or
//!   neither does;
//! - a wall across that moves otherwise than a tangent plane moved in (a curved one, a plane that
//!   turns or moves off) has an unknown way, and proves nothing. A side that stays goes no way,
//!   nor does another piece of the round's cylinder, offset about its axis;
//! - each square end stands clear of the other wall's inset.
//!
//! **A round held as a net** (row `PF7518`; a round stretched along its axis is written as one) is
//! read as its cylinder where [`scx_surface::recognize_kinds`] proves every point of the face's box within the
//! zone of one, a certified bound; one proved an elliptic cylinder is read as the cylinder a stretch
//! makes it ([`super::oval`], row `PF7671`); no other net is read as a round. Its rulings are read from their
//! edges' lines, as its uv is not the cylinder's. Where its boundary runs is read from each use's
//! image on the net ([`Image`]), never from the edge's stored curve: a trim may stand off that by
//! all the accuracy the use states. The open pieces of one cylinder
//! are one round, whatever each is held as.

use core::f64::consts::TAU;

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Edge, EdgeId, EdgeShape, FaceId, Use, UseGeom};
use scx_curve::Curve2;
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{acos, asin, atan2, cos, sin};
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Cylinder, Surface};

use super::beside::touches;
use super::flip::plane;
use super::oval::{self, Oval};
use super::step::Step;
use super::{GapCause, SIDES, Work, absent, gap};
use crate::error::LocalError;

/// How the side of a round moves along one of its rulings.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Way {
    /// It stays, or is a piece of the round's own cylinder moved about the axis: the wall
    /// between the two runs along the ruling, straight in to the axis.
    Stays,
    /// A plane tangent to the round there, moved in.
    In(Inset),
    /// Any other move.
    Unknown,
}

/// A plane tangent to a round along a ruling, moved in. It is along the axis only by the tolerance:
/// what it is changes evenly with the height, and is kept at the ruling's two ends.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Inset {
    /// The way out from the axis square to the plane.
    out: Vec3,
    /// The angle from the ruling, into the face, to `out`: nothing where the ruling is the line the
    /// plane touched.
    lead: f64,
    /// The heights of the ruling's ends.
    heights: [f64; 2],
    /// How far from the axis the plane now stands there, towards `out`.
    at: [f64; 2],
    /// Where the wall's square end stands on it there, from the axis.
    foot: [Vec3; 2],
}

impl Inset {
    /// Its distance from the axis and its square end's foot at the height `v`.
    fn over(&self, v: f64) -> (f64, Vec3) {
        let ([a, b], [near, far], [low, high]) = (self.heights, self.at, self.foot);
        let t = if a == b { 0.0 } else { (v - a) / (b - a) };
        (near + (far - near) * t, low + (high - low) * t)
    }
}

/// The plane `before`, moved to `after` beside the ruling of the cylinder `c` with the ends `ends`, at
/// the angle `angle`, the face on the side the angle grows to or not (`grows`), its square end coming
/// down at `down`: `None` where it is not tangent there or not moved in along itself, by `tol`.
/// Which way the ends run makes no difference.
fn inset(
    c: &Cylinder,
    [before, after]: [(Point3, Vec3); 2],
    (ends, down): ([Point3; 2], [Point3; 2]),
    (angle, grows): (f64, bool),
    tol: f64,
) -> Option<Inset> {
    let r = c.radius().mm();
    let f = c.frame();
    let (o, z) = (f.origin(), *f.z());
    let (was, now) = (*before.1.normalized()?, *after.1.normalized()?);
    let reach = (ends[1] - ends[0]).length().max(r);
    // Along the axis, and parallel to where it was.
    if was.dot(z).abs() * reach > tol
        || now.dot(z).abs() * reach > tol
        || was.cross(now).length() * reach > tol
    {
        return None;
    }
    let ruling = *f.x() * cos(angle) + *f.y() * sin(angle);
    let across = now - z * now.dot(z);
    let size = across.length() * across.dot(ruling).signum();
    let out = across / size;
    let turn = ruling.cross(out).dot(z);
    if !touches(r, turn, tol) {
        return None;
    }
    let axis = ends.map(|p| o + z * (p - o).dot(z));
    let at = axis.map(|q| (after.0 - q).dot(now) / size);
    if at.iter().any(|&d| d.is_nan() || d >= r - tol) {
        return None;
    }
    let mut foot = [Vec3::ZERO; 2];
    for ((foot, p), q) in foot.iter_mut().zip(down).zip(axis) {
        let off = p - q;
        *foot = off - z * off.dot(z);
    }
    Some(Inset {
        out,
        lead: asin(turn) * if grows { 1.0 } else { -1.0 },
        heights: ends.map(|p| about(c, p).1),
        at,
        foot,
    })
}

/// One ruling that bounds a round's face.
#[derive(Debug, Clone)]
struct Ruling {
    /// The face across it, and its ends as the edge runs.
    wall: FaceId,
    ends: [Point3; 2],
    /// Its angle about the axis, and whether the face lies on the side the angle grows to.
    angle: f64,
    grows: bool,
    stretch: Stretch,
    /// Where its use runs.
    trace: Trace,
    way: Way,
}

/// Where a ruling runs along the axis: between the heights its line ends at, its use's ends and its
/// edge's vertices each within `slop` of them, the largest gap measured.
#[derive(Debug, Clone, Copy)]
struct Stretch {
    ends: [f64; 2],
    slop: f64,
}

impl Stretch {
    /// The stretch it holds for certain, to be credited with.
    const fn sure(self) -> [f64; 2] {
        [self.ends[0] + self.slop, self.ends[1] - self.slop]
    }

    /// The stretch it may hold, all of it to be covered.
    const fn most(self) -> [f64; 2] {
        [self.ends[0] - self.slop, self.ends[1] + self.slop]
    }
}

/// The part of a [`Ruling`] its edge and use give.
struct Run {
    angle: f64,
    grows: bool,
    stretch: Stretch,
}

/// The ends of `e` on its line, as it runs; `None` where it is not straight.
fn line_ends(e: &Edge<'_>) -> Option<[Point3; 2]> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let line = curve.as_line()?;
    Some([line.point(interval.min()), line.point(interval.max())])
}

/// The straight edge with the ends `ends`, used by a face of the cylinder `c` along `curve` over
/// `interval`, as a ruling of `c`: `None` unless the line follows the axis and the use runs along
/// that same ruling, between the same ends. `stated` is the edge's and its vertices' accuracy, and
/// `at` where its vertices are: where the ruling ends is measured, as in [`ruling_by_line`].
fn ruling(
    c: &Cylinder,
    ends: [Point3; 2],
    at: [Point3; 2],
    (curve, interval, sense): (&Curve2, Extent1d, Sense),
    stated: f64,
    tol: f64,
) -> Option<Run> {
    let arcs = c.arcs();
    let held = tol + stated;
    if (ends[1] - ends[0]).cross(*c.frame().z()).length() > held {
        return None;
    }
    let near = curve.enclose_boxed_over(interval.min(), interval.max());
    if (arcs.angle(near.x.hi) - arcs.angle(near.x.lo)) * c.radius().mm() > held {
        return None;
    }
    let uv = [interval.min(), interval.max()].map(|t| curve.point(t));
    let off = |by: [Point3; 2]| {
        c.point(uv[0])
            .distance(by[0])
            .max(c.point(uv[1]).distance(by[1]))
    };
    let slop = off(ends)
        .min(off([ends[1], ends[0]]))
        .max(ends[0].distance(at[0]).max(ends[1].distance(at[1])));
    if slop.is_nan() || slop > held {
        return None;
    }
    // The gaps are measured from the line, so the stretch is the line's.
    let [a, b] = ends.map(|p| about(c, p).1);
    Some(Run {
        angle: arcs.angle(curve.point(interval.mid()).x),
        // The face is on the left of a forward use, seen from the surface's front.
        grows: (uv[1].y > uv[0].y) != (sense == Sense::Forward),
        stretch: Stretch {
            ends: [a.min(b), a.max(b)],
            slop,
        },
    })
}

/// The accuracy `e` and its vertices state, in mm.
fn stated(e: &Edge<'_>) -> f64 {
    let of = |r: Option<&Recorded>| {
        r.and_then(Recorded::stated)
            .map_or(0.0, |a| a.length().mm())
    };
    of(e.accuracy())
        .max(of(e.start().accuracy()))
        .max(of(e.end().accuracy()))
}

/// `p` about the axis of `c`: its angle, its height `v` on `c` and its distance from the axis.
fn about(c: &Cylinder, p: Point3) -> (f64, f64, f64) {
    let f = c.frame();
    let q = p - f.origin();
    let (x, y) = (q.dot(*f.x()), q.dot(*f.y()));
    (
        atan2(y, x),
        q.dot(*f.z()) * c.sense().sign(),
        sqrt(x * x + y * y),
    )
}

/// A box `[turn, over]` of angles and heights on the cylinder `d`, as a box on `c`, which `d` is but
/// for rounding and where its angles and heights start: wider by how far the two stand apart there.
/// Over a long box a small tilt takes the axis of `d` far from that of `c`: past half a radius the
/// angles are all of them.
fn held_on(c: &Cylinder, d: &Cylinder, [turn, over]: Seen) -> Seen {
    let (f, g) = (c.frame(), d.frame());
    let (x, z) = (g.x().as_vec(), g.z().as_vec());
    let start = atan2(x.dot(*f.y()), x.dot(*f.x()));
    let turn = if z.dot(*f.z()) > 0.0 {
        [start + turn[0], start + turn[1]]
    } else {
        [start - turn[1], start - turn[0]]
    };
    // The box's ends on the axis of `d`, and how much further along that of `c` its circles reach.
    let [(_, a, near), (_, b, far)] =
        over.map(|v| about(c, g.origin() + z * (v * d.sense().sign())));
    let tilt = z.cross(*f.z()).length() * d.radius().mm();
    // Seen across the axis of `c`, a point of `d` stands within `off` radii of the same one round it,
    // at an angle of `asin(off)` at most, which is under `2 off` up to a half. Between the box's
    // ends the axes stand no further apart than at one of them.
    let off = (near.max(far) + tilt) / c.radius().mm().min(d.radius().mm());
    let turn = if off <= 0.5 {
        [turn[0] - 2.0 * off, turn[1] + 2.0 * off]
    } else {
        [0.0, TAU]
    };
    [turn, [a.min(b) - tilt, a.max(b) + tilt]]
}

/// [`ruling`] for a use `u` of a face not held as the cylinder `c` itself but proved on it: read
/// from the edge's line, on which the use lies within the edge's stated accuracy. Of an elliptic
/// round, the surface and the ends given are the ones `oval` stretched.
fn ruling_by_line(
    c: &Cylinder,
    (surface, oval): (&Surface, Option<&Oval>),
    u: &Use<'_>,
    ends: [Point3; 2],
    tol: f64,
) -> Option<Run> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let edge = u.edge();
    let held = tol + oval.map_or(0.0, |o| o.off) + stated(&edge) * oval.map_or(1.0, |o| o.widest);
    let [(turn, a, near), (_, b, far)] = ends.map(|p| about(c, p));
    let r = c.radius().mm();
    if (ends[1] - ends[0]).cross(*c.frame().z()).length() > held
        || (near - r).abs() > held
        || (far - r).abs() > held
    {
        return None;
    }
    // Which way the use runs along the axis on the surface, and which way round the axis its left
    // side lies: `S_u x S_v` out from the axis is the cylinder's own chart.
    let at = |t: f64| surface.point(curve.point(t));
    let own = [at(interval.min()), at(interval.max())];
    let along = (own[1] - own[0]).dot(*c.frame().z());
    if along.abs() <= held {
        return None;
    }
    // Where the ruling ends is measured: its line's ends against the use's and the vertices, not
    // taken as wide as the accuracy the edge states of its whole run.
    let gap = |by: [Point3; 2]| ends[0].distance(by[0]).max(ends[1].distance(by[1]));
    let slop =
        gap(own).min(gap([own[1], own[0]])).max(gap(
            [edge.start().point(), edge.end().point()].map(|p| oval.map_or(p, |o| o.point(p)))
        ));
    if slop.is_nan() || slop > held {
        return None;
    }
    let mid = curve.point(interval.mid());
    let out = surface.point(mid) - c.frame().origin();
    let out = out - *c.frame().z() * out.dot(*c.frame().z());
    let front = surface.normal(mid, SIDES)?.dot(out) > 0.0;
    Some(Run {
        angle: turn,
        grows: ((along > 0.0) != (u.sense() == Sense::Forward)) == front,
        stretch: Stretch {
            ends: [a.min(b), a.max(b)],
            slop,
        },
    })
}

/// Where a piece of the boundary runs: angles about the axis, and heights along it.
type Seen = [[f64; 2]; 2];

/// A use's image, for proving where it does not run.
#[derive(Debug, Clone)]
enum Trace {
    /// A box that holds it: the pcurve's own, on the cylinder itself or another piece's.
    Held(Seen),
    /// A use of a face proved on the cylinder but not held as it.
    Image(Box<Image>),
}

impl Trace {
    /// Whether boxes that hold it, pieces of it where it takes them, all pass `clear`. What cannot
    /// be enclosed does not.
    fn all(&self, clear: impl Fn(Seen) -> bool) -> bool {
        match self {
            Self::Held(seen) => clear(*seen),
            Self::Image(image) => image.all(clear),
        }
    }
}

/// How often a use is halved to show that it keeps clear: pieces of a 256th of it.
const HALVINGS: u32 = 8;

/// The image of a use's pcurve on its face's surface, seen from the axis of `c`: the boundary the
/// face has, whatever its edge's stored curve and the accuracies stated are.
#[derive(Debug, Clone)]
struct Image {
    c: Cylinder,
    surface: Surface,
    curve: Curve2,
    run: [f64; 2],
    /// [`Image::boxes`] over the whole run.
    whole: Option<Vec<Seen>>,
}

impl Image {
    fn new(c: &Cylinder, surface: &Surface, curve: &Curve2, run: Extent1d) -> Self {
        let mut image = Self {
            c: *c,
            surface: surface.clone(),
            curve: curve.clone(),
            run: [run.min(), run.max()],
            whole: None,
        };
        image.whole = image.boxes(image.run);
        image
    }

    // perf: a use that does run between two walls is halved down to one such piece, 17 boxes at
    // most; one that only skirts them, 511 at most.
    fn all(&self, clear: impl Fn(Seen) -> bool) -> bool {
        let clear = |boxes: &[Seen]| boxes.iter().all(|&seen| clear(seen));
        if self.whole.as_deref().is_some_and(clear) {
            return true;
        }
        let halves = |[a, b]: [f64; 2]| {
            let mid = 0.5 * (a + b);
            [[mid, b], [a, mid]]
        };
        let mut left: Vec<_> = halves(self.run).map(|run| (run, 1)).to_vec();
        while let Some((run, depth)) = left.pop() {
            if self.boxes(run).as_deref().is_some_and(clear) {
                continue;
            }
            if depth == HALVINGS {
                return false;
            }
            left.extend(halves(run).map(|run| (run, depth + 1)));
        }
        true
    }

    /// Boxes that together hold the image of the pcurve over `run`: the surface enclosed over a
    /// box of the pcurve, a net by the control points of its patches there, which on a round's rim
    /// and rulings are no wider than the image. `None` where it cannot be enclosed.
    fn boxes(&self, [a, b]: [f64; 2]) -> Option<Vec<Seen>> {
        let near = self.curve.enclose_held_over(a, b);
        let Surface::Nurbs(net) = &self.surface else {
            let uv = Extent2d::from_bounds(near.x.lo, near.y.lo, near.x.hi, near.y.hi)?;
            let seen = self.seen(uv.mid(), |along| self.surface.range_along(along, uv))?;
            return Some(vec![seen]);
        };
        // A direction with a period is read at the parameters' own places in it, as evaluation does.
        let home = |axis: ParamAxis, x: Ivl| self.surface.parts_read(axis, x.lo, x.hi);
        let us = home(ParamAxis::U, near.x)?;
        let vs = home(ParamAxis::V, near.y)?;
        let mut boxes = Vec::new();
        for &(u0, u1) in &us {
            for &(v0, v1) in &vs {
                boxes.extend(self.part(net.domain(), Ivl::new(u0, u1), Ivl::new(v0, v1))?);
            }
        }
        (!boxes.is_empty()).then_some(boxes)
    }

    /// [`Image::boxes`] of the net over `u x v`: its patches cut to what lies in `domain`, and what
    /// runs past an end, where the net goes on as its end piece, within its slopes there times
    /// how far it runs. `None` where it runs past an end by more than rounding.
    fn part(&self, domain: Extent2d, u: Ivl, v: Ivl) -> Option<Vec<Seen>> {
        let ends = [
            [domain.x_min(), domain.x_max()],
            [domain.y_min(), domain.y_max()],
        ];
        let within = |x: Ivl, [lo, hi]: [f64; 2]| {
            let off = lo.abs().max(hi.abs()).max(hi - lo) * ROUNDING;
            (x.lo >= lo - off && x.hi <= hi + off).then(|| {
                // Wider than the rounding of a patch's cut at a parameter, which goes with the
                // patch's length and not with where it lies, so that the cut patches hold the box,
                // and one that only touches the wider box holds nothing of it. What is all past an end keeps
                // the end.
                let pad = (hi - lo) * ROUNDING;
                [
                    (x.lo.min(hi) - pad).next_down().max(lo),
                    (x.hi.max(lo) + pad).next_up().min(hi),
                ]
            })
        };
        let (iu, iv) = (within(u, ends[0])?, within(v, ends[1])?);
        let uv = Extent2d::from_bounds(iu[0], iv[0], iu[1], iv[1])?;
        // The strips past the ends, each with the steps into it from the end: a way from the net's
        // nearest point to any point of the box, along `u` first, at that point's `v`, and then
        // along `v` at the box's own `u`. perf: rounding past an end makes one too, where `near` does not take it
        // off.
        let mut past = Vec::new();
        for (along_u, x, [lo, hi]) in [(true, u, ends[0]), (false, v, ends[1])] {
            for (from, to, step) in [
                (x.lo, lo, Ivl::from(x.lo) - Ivl::from(lo)),
                (hi, x.hi, Ivl::from(x.hi) - Ivl::from(hi)),
            ] {
                if from < to {
                    let strip = if along_u {
                        Extent2d::from_bounds(from, iv[0], to, iv[1])
                    } else {
                        Extent2d::from_bounds(u.lo, from, u.hi, to)
                    }?;
                    let step = step.hull(Ivl::from(0.0));
                    past.push((along_u, step, self.surface.along_form(strip)?));
                }
            }
        }
        self.surface
            .bezier_patches_over(&uv)?
            .iter()
            .filter_map(|patch| patch.clipped(&uv))
            .map(|patch| {
                let hull = patch.hull()?;
                self.seen(hull.uv().mid(), |along| {
                    past.iter()
                        .try_fold(hull.range_along(along), |r, (along_u, step, strip)| {
                            let slope = strip.along(along)?;
                            Some(r + *step * if *along_u { slope.du } else { slope.dv })
                        })
                })
            })
            .collect()
    }

    /// The box, seen from the axis, of a part of the surface about its point at `mid`, `range` an
    /// enclosure of the part along a direction. Its angles are those of the rectangle it lies in
    /// across the axis, the least distance out to the side it is seen from below; where that
    /// is none, all of them.
    fn seen(&self, mid: Point2, range: impl Fn(Vec3) -> Option<Ivl>) -> Option<Seen> {
        let f = self.c.frame();
        let (o, x, y) = (f.origin(), f.x().as_vec(), f.y().as_vec());
        let from = |along: Vec3| {
            let foot = [(along.x, o.x), (along.y, o.y), (along.z, o.z)]
                .map(|(a, o)| Ivl::from(a) * Ivl::from(o));
            let r = range(along)? - (foot[0] + foot[1] + foot[2]);
            r.is_finite().then_some(r)
        };
        let height = from(f.z().as_vec() * self.c.sense().sign())?;
        let turn = about(&self.c, self.surface.point(mid)).0;
        let (sin, cos) = (sin(turn), cos(turn));
        let (out, side) = (from(x * cos + y * sin)?, from(y * cos - x * sin)?);
        let turns = if out.lo > 0.0 {
            let lo = atan2(side.lo, if side.lo < 0.0 { out.lo } else { out.hi });
            let hi = atan2(side.hi, if side.hi > 0.0 { out.lo } else { out.hi });
            // The rounding of the two directions and of the angles themselves, each a few units.
            let wide = 32.0 * f64::EPSILON;
            [turn + lo - wide, turn + hi + wide]
        } else {
            [0.0, TAU]
        };
        Some([turns, [height.lo, height.hi]])
    }
}

/// The part of a parameter's size taken for rounding, well over any of an enclosure or a cut.
const ROUNDING: f64 = 4096.0 * f64::EPSILON;

/// An open round's boundary: its rulings, and where each other edge runs.
struct Round {
    radius: f64,
    tol: f64,
    /// How far apart two square ends stand at least.
    apart: f64,
    rulings: Vec<Ruling>,
    others: Vec<Trace>,
}

impl Round {
    /// The boundary of the round `open` is a piece of; `None` where it is not proved a cylinder.
    fn read(work: &Work<'_, '_>, open: FaceId) -> Option<Self> {
        let oval = work.rounds.get(&open).and_then(|r| r.oval.as_deref());
        let c = match oval {
            Some(_) => &work.rounds.get(&open)?.cylinder,
            None => work.open_round(open)?,
        };
        let pieces = work.round_pieces(open);
        let arcs = c.arcs();
        let (mut rulings, mut others) = (Vec::new(), Vec::new());
        for &piece in &pieces {
            let face = work.body.face(piece)?;
            let own = matches!(face.surface(), Surface::Cylinder(own) if own == c);
            for u in face.uses() {
                let e = u.edge();
                // A seam or a line between two pieces bounds nothing.
                let mut across = e.fins().map(|fin| fin.face).filter(|f| !pieces.contains(f));
                let Some(wall) = across.next() else {
                    continue;
                };
                // Another open piece an elliptic round goes on in is not read with it.
                if oval.is_some() && work.open.contains(&wall) {
                    return None;
                }
                let UseGeom::Pcurve { curve, interval } = u.geom() else {
                    return None;
                };
                let line = line_ends(&e);
                let ends = line.map(|ends| ends.map(|p| oval.map_or(p, |o| o.point(p))));
                let surface = oval.map_or_else(|| face.surface(), |o| &o.net);
                let (trace, run) = if own {
                    let near = curve.enclose_boxed_over(interval.min(), interval.max());
                    let turn = [arcs.angle(near.x.lo), arcs.angle(near.x.hi)];
                    let run = ends.and_then(|ends| {
                        let at = [e.start().point(), e.end().point()];
                        let used = (curve, *interval, u.sense());
                        ruling(c, ends, at, used, stated(&e), work.tol)
                    });
                    (Trace::Held([turn, [near.y.lo, near.y.hi]]), run)
                } else {
                    let run = ends
                        .and_then(|ends| ruling_by_line(c, (surface, oval), &u, ends, work.tol));
                    let trace = if let Surface::Cylinder(d) = surface {
                        // Another piece's own cylinder: a net split in two is read as two of them,
                        // each with its own rounding.
                        let (near, arcs) = (
                            curve.enclose_boxed_over(interval.min(), interval.max()),
                            d.arcs(),
                        );
                        let turn = [arcs.angle(near.x.lo), arcs.angle(near.x.hi)];
                        Trace::Held(held_on(c, d, [turn, [near.y.lo, near.y.hi]]))
                    } else {
                        Trace::Image(Box::new(Image::new(c, surface, curve, *interval)))
                    };
                    (trace, run)
                };
                let (Some(ends), Some(run), None) = (line, run, across.next()) else {
                    others.push(trace);
                    continue;
                };
                rulings.push(Ruling {
                    wall,
                    ends,
                    angle: run.angle,
                    grows: run.grows,
                    stretch: run.stretch,
                    trace,
                    way: way(work, (c, oval), wall, (ends, (run.angle, run.grows))),
                });
            }
        }
        Some(Self {
            radius: c.radius().mm(),
            // The stretched net the images are read on is its own rounding off the exact stretch.
            tol: work.tol + oval.map_or(0.0, |o| o.off),
            apart: work.tol * oval.map_or(1.0, |o| o.widest) + oval.map_or(0.0, |o| o.off),
            rulings,
            others,
        })
    }

    /// The angle from the ruling `p` into the face round to the angle `at`.
    fn into(p: &Ruling, at: f64) -> f64 {
        (if p.grows { at - p.angle } else { p.angle - at }).rem_euclid(TAU)
    }

    /// Whether the plane moved in at `p` and the side at `q` across the face pass each other,
    /// nothing of the boundary between them where they face each other, and the square ends
    /// stand clear of the walls (module docs).
    fn pass(&self, (i, p): (usize, &Ruling), (j, q): (usize, &Ruling)) -> bool {
        let slack = self.tol / self.radius;
        let (most, sure) = (p.stretch.most(), q.stretch.sure());
        let along = [most[0].max(sure[0]), most[1].min(sure[1])];
        let Way::In(d) = p.way else {
            return false;
        };
        if i == j || p.grows == q.grows || along[1] - along[0] <= self.tol {
            return false;
        }
        let mut between = Self::into(p, q.angle);
        if between <= slack {
            between += TAU;
        }
        // The plane's distance and its square end's foot at both ends of the stretch: between them
        // each is on the line from one to the other.
        let seen = |x: &Inset| along.map(|v| x.over(v));
        // The least way it goes over the stretch: where it stands farthest out.
        let gone = |x: &Inset| {
            let [(a, _), (b, _)] = seen(x);
            acos((a.max(b) / self.radius).clamp(-1.0, 1.0)) + x.lead
        };
        let passed = match q.way {
            Way::Unknown => false,
            Way::Stays => gone(&d) >= between - slack,
            // Each square end's foot is not in the other wall, nor on the other's foot.
            Way::In(e) => {
                let (own, theirs) = (seen(&d), seen(&e));
                let [(_, a0), (_, a1)] = own;
                let [(_, b0), (_, b1)] = theirs;
                gone(&d) + gone(&e) >= between - slack
                    && own.iter().zip(&theirs).all(|(&(at, foot), &(other, its))| {
                        foot.dot(e.out) <= other && its.dot(d.out) <= at
                    })
                    && least([a0 - b0, a1 - b1]) > self.apart
            }
        };
        let clear = |[turn, over]: Seen| {
            let start = Self::into(p, if p.grows { turn[0] } else { turn[1] });
            let end = start + (turn[1] - turn[0]);
            over[1] <= along[0] + self.tol
                || over[0] >= along[1] - self.tol
                || (start >= between - slack || end <= slack) && end - TAU <= slack
        };
        // The two rulings' own uses too: each keeps to its line, or bounds the face elsewhere.
        passed
            && self.others.iter().all(|x| x.all(clear))
            && self.rulings.iter().all(|x| x.trace.all(clear))
    }

    /// Which of the rulings' walls, moved in, end square because the walls across have passed
    /// them, all along (module docs).
    fn passing(&self) -> Vec<bool> {
        let moves = |r: &Ruling| matches!(r.way, Way::In(_));
        let mut on: Vec<bool> = self.rulings.iter().map(moves).collect();
        let all = || self.rulings.iter().enumerate();
        loop {
            let left: Vec<bool> = all()
                .map(|(i, p)| {
                    let across = all().filter(|&(j, q)| {
                        (q.way == Way::Stays || on.get(j) == Some(&true))
                            && self.pass((i, p), (j, q))
                    });
                    on.get(i) == Some(&true)
                        && covered(
                            p.stretch.most(),
                            across.map(|(_, q)| q.stretch.sure()),
                            self.tol,
                        )
                })
                .collect();
            if left == on {
                return on;
            }
            on = left;
        }
    }
}

/// The least length of a vector on its way straight from `a` to `b`.
fn least([a, b]: [Vec3; 2]) -> f64 {
    let step = b - a;
    let len2 = step.dot(step);
    let t = if len2 > 0.0 {
        (-a.dot(step) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (a + step * t).length()
}

/// Whether the stretches `by` cover `over`, no gap longer than `tol`: one of them at least, however
/// short `over` is.
fn covered(over: [f64; 2], by: impl Iterator<Item = [f64; 2]>, tol: f64) -> bool {
    let mut by: Vec<[f64; 2]> = by.collect();
    by.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let reached = by.iter().fold(
        over[0],
        |at, s| {
            if s[0] <= at + tol { at.max(s[1]) } else { at }
        },
    );
    !by.is_empty() && reached >= over[1] - tol
}

/// How `wall` moves beside the cylinder `c`, the one `oval` stretches its round to where that is
/// elliptic, along the ruling with the ends `ends`, not stretched, and its angle and the face's side
/// of it `turned`, as [`inset`] takes them.
fn way(
    work: &Work<'_, '_>,
    (c, oval): (&Cylinder, Option<&Oval>),
    wall: FaceId,
    (ends, turned): ([Point3; 2], (f64, bool)),
) -> Way {
    let Some(new) = work.new.get(&wall) else {
        return Way::Stays;
    };
    let old = work.body.face(wall).map(scx_brep::Face::surface);
    if let (Some(Surface::Cylinder(old)), Surface::Cylinder(new), None) = (old, new, oval)
        && work.one_cylinder(old, c)
        && work.coaxial(c, new)
    {
        return Way::Stays;
    }
    let (Some(old), Some(new)) = (old.and_then(plane), plane(new)) else {
        return Way::Unknown;
    };
    // Where the wall's end, square to it, comes down on it: before any stretch.
    let Some(up) = new.1.normalized() else {
        return Way::Unknown;
    };
    let down = ends.map(|p| p - *up * (p - new.0).dot(*up));
    let seen = |p: Point3| oval.map_or(p, |o| o.point(p));
    let planes = [old, new].map(|p| oval.map_or(p, |o| o.plane(p)));
    inset(
        c,
        planes,
        (ends.map(seen), down.map(seen)),
        turned,
        work.tol,
    )
    .map_or(Way::Unknown, Way::In)
}

impl Work<'_, '_> {
    /// Reads the shell's open net faces beside the straight edges of `changed` as the cylinders
    /// they are proved to be (module docs), into [`Work::rounds`].
    pub(super) fn read_open_rounds(
        &mut self,
        changed: &BTreeSet<EdgeId>,
    ) -> Result<(), LocalError> {
        let body = self.body;
        let mut nets: BTreeMap<FaceId, Vec3> = BTreeMap::new();
        for &e in changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            if let Some([a, b]) = line_ends(&edge) {
                for f in edge.fins().map(|fin| fin.face) {
                    let net = self.open.contains(&f)
                        && !self.new.contains_key(&f)
                        && body
                            .face(f)
                            .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)));
                    if net {
                        nets.entry(f).or_insert(b - a);
                    }
                }
            }
        }
        // perf: one recognition per open net face beside a straight edge that moves, on every
        // such shell, and one more of it stretched where it is no cylinder but its section
        // passes for an ellipse; [`Work::widen`] makes the first one to continue the face.
        for (f, along) in nets {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            let found = oval::read(
                face,
                along,
                self.res.zone_accuracy(),
                self.budget,
                self.stop,
            )?;
            if let Some(found) = found {
                self.rounds.insert(f, found);
            }
        }
        Ok(())
    }

    /// The cylinder the shell's open face `f` is, its own or the one its net is proved to be;
    /// `None` for an elliptic one.
    pub(super) fn open_round(&self, f: FaceId) -> Option<&Cylinder> {
        if !self.open.contains(&f) {
            return None;
        }
        match self.rounds.get(&f) {
            Some(round) => round.oval.is_none().then_some(&round.cylinder),
            None => match self.body.face(f)?.surface() {
                Surface::Cylinder(c) => Some(c),
                _ => None,
            },
        }
    }

    /// The open faces of the round `open` is a piece of: those on its cylinder that it reaches
    /// across edges between them, itself first.
    pub(super) fn round_pieces(&self, open: FaceId) -> Vec<FaceId> {
        let mut out = vec![open];
        let Some(c) = self.open_round(open) else {
            return out;
        };
        let mut next = 0;
        while let Some(face) = out.get(next).and_then(|&f| self.body.face(f)) {
            next += 1;
            for g in face
                .uses()
                .flat_map(|u| u.edge().fins().map(|fin| fin.face).collect::<Vec<_>>())
            {
                if !out.contains(&g) && self.open_round(g).is_some_and(|d| self.one_cylinder(c, d))
                {
                    out.push(g);
                }
            }
        }
        out
    }

    /// Refuses a wall that the walls across an open round pass, where no step ends it square: run on
    /// to the round it would stand through the wall that does end there (row `PF7356`; a cylinder
    /// a millionth off the round's own edges gave one wall of the two its step).
    // perf: the round read once more for each straight edge beside it without a step.
    pub(super) fn passed_have_steps(
        &self,
        changed: &BTreeSet<EdgeId>,
        steps: &[Step],
    ) -> Result<(), LocalError> {
        for &e in changed {
            if steps.iter().any(|s| s.edge == e) {
                continue;
            }
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            let Some(at) = line_ends(&edge) else {
                continue;
            };
            let fins: Vec<FaceId> = edge.fins().map(|fin| fin.face).collect();
            let [a, b] = fins[..] else {
                continue;
            };
            for (open, wall) in [(a, b), (b, a)] {
                if self.new.contains_key(&wall) && self.passes_over(wall, open, at) {
                    let cause = GapCause::EdgeVanishes { edge: e };
                    return Err(gap(vec![wall, open], cause).into());
                }
            }
        }
        Ok(())
    }

    /// Whether the plane `wall`, moved in beside a shell's open cylinder round `open` it was
    /// tangent to along `at`, is passed there by the walls across the round, so that it ends
    /// square where the round begins (module docs).
    pub(super) fn passes_over(&self, wall: FaceId, open: FaceId, at: [Point3; 2]) -> bool {
        // perf: the round's edges read once for each straight edge between a shell's open round
        // and a plane that moves, pairs of its rulings against them.
        self.open.contains(&open)
            && Round::read(self, open).is_some_and(|round| {
                round
                    .passing()
                    .iter()
                    .zip(&round.rulings)
                    .any(|(&on, r)| on && r.wall == wall && r.ends == at)
            })
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::PI;
    use std::sync::Arc;

    use scx_curve::Line2;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The pcurve along the ruling at `u` from `a` to `b` over `[0, 1]`: a line, or the same
    /// straight ruling as a rational cubic, its height `a + (b - a) t` exactly, whose control
    /// points stand as far again past both ends.
    fn along(u: f64, [a, b]: [f64; 2], cubic: bool) -> Curve2 {
        let at = |v: f64| Point2::new(u, v);
        if !cubic {
            return Curve2::Line(Line2::through(at(a), at(b)).unwrap());
        }
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let d = b - a;
        let heights = [a, a + 2.0 * d, a - d, b];
        Curve2::Nurbs(Arc::new(
            NurbsCurve::<2>::new(
                knots,
                heights.map(|v| [u, v]).to_vec(),
                Some(vec![6.0, 1.0, 1.0, 6.0]),
            )
            .unwrap(),
        ))
    }

    /// A quarter round of 5, 30 long. One side moves in by 2 all along; across it the stretch
    /// `middle` moves in by 2 and the rest stays. Two ways of `acos(3 / 5)` pass over the
    /// quarter, one does not. `cubic` for the long edge's pcurve and the
    /// middle one's. Whether each of the two is passed.
    fn passed(middle: [f64; 2], cubic: [bool; 2], reversed: bool) -> [bool; 2] {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let quarter = 2.5 * PI;
        // The face runs from the ruling at 0 to the one a quarter on, on the left of its uses.
        let side = |face: u32, u: f64, [lo, hi]: [f64; 2], way: Way, cubic: bool| {
            let (over, sense) = (
                if (u > 0.0) == reversed {
                    [hi, lo]
                } else {
                    [lo, hi]
                },
                if reversed {
                    Sense::Reversed
                } else {
                    Sense::Forward
                },
            );
            let curve = along(u, over, cubic);
            let ends = over.map(|v| c.point(Point2::new(u, v)));
            let unit = Extent1d::new(0.0, 1.0).unwrap();
            let run = ruling(&c, ends, ends, (&curve, unit, sense), 0.0, 1e-6).unwrap();
            let hull = curve.enclose_boxed_over(0.0, 1.0).y;
            Ruling {
                wall: FaceId::from_raw(face),
                ends,
                angle: run.angle,
                grows: run.grows,
                stretch: run.stretch,
                trace: Trace::Held([[run.angle; 2], [hull.lo, hull.hi]]),
                way,
            }
        };
        let moved = |out: Vec3| {
            Way::In(Inset {
                out,
                lead: 0.0,
                heights: [0.0, 30.0],
                at: [3.0; 2],
                foot: [out * 3.0; 2],
            })
        };
        let mut rulings = vec![
            side(0, 0.0, [0.0, 30.0], moved(Vec3::X), cubic[0]),
            side(1, quarter, middle, moved(Vec3::Y), cubic[1]),
        ];
        for (face, rest) in [(2, [0.0, middle[0]]), (3, [middle[1], 30.0])] {
            if rest[1] > rest[0] {
                rulings.push(side(face, quarter, rest, Way::Stays, false));
            }
        }
        let turn = [0.0, 0.5 * PI];
        let round = Round {
            radius: 5.0,
            tol: 1e-6,
            apart: 1e-6,
            rulings,
            others: [0.0, 30.0].map(|at| Trace::Held([turn, [at; 2]])).to_vec(),
        };
        let on = round.passing();
        [on[0], on[1]]
    }

    /// A cylinder of 5, 10 long, its face from the ruling at 0 to the one at `far`. The wall at the
    /// first, its normal turned by `turn` from the ruling and leaning along the axis by `lean`, is
    /// moved in to the distance `at` from the axis at the height 0. The side at the other stays, or
    /// does the same in its mirror (`both`). `down`: the first's ruling, then the second's, runs down.
    /// Whether the first is passed.
    fn passes(
        (far, turn): (f64, f64),
        (lean, at): (f64, f64),
        both: bool,
        down: [bool; 2],
    ) -> bool {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let side = |face: u32, u: f64, grows: bool, moves: bool, turned: bool| {
            let radial = Vec3::new(cos(u), sin(u), 0.0);
            let mut ends = [0.0, 10.0].map(|v| Point3::ORIGIN + radial * 5.0 + Vec3::Z * v);
            if turned {
                ends.swap(0, 1);
            }
            let way = if moves {
                let to = if grows { u + turn } else { u - turn };
                let (flat, n) = (
                    Vec3::new(cos(to), sin(to), 0.0),
                    Vec3::new(cos(to), sin(to), lean),
                );
                let before = (Point3::ORIGIN + radial * 5.0, n);
                let after = (Point3::ORIGIN + flat * at, n);
                let up = *n.normalized().unwrap();
                let feet = ends.map(|p| p - up * (p - after.0).dot(up));
                Way::In(inset(&c, [before, after], (ends, feet), (u, grows), 1e-6).unwrap())
            } else {
                Way::Stays
            };
            Ruling {
                wall: FaceId::from_raw(face),
                ends,
                angle: u,
                grows,
                stretch: Stretch {
                    ends: [0.0, 10.0],
                    slop: 0.0,
                },
                trace: Trace::Held([[u; 2], [0.0, 10.0]]),
                way,
            }
        };
        let round = Round {
            radius: 5.0,
            tol: 1e-6,
            apart: 1e-6,
            rulings: vec![
                side(0, 0.0, true, true, down[0]),
                side(1, far, false, both, down[1]),
            ],
            others: Vec::new(),
        };
        round.passing()[0]
    }

    /// A plane may lean along the axis by less than the tolerance: here it stands 4e-7 to one side of
    /// the meeting at one end of the ruling and 4e-7 to the other at the other end, where it is 2e-5
    /// short of it round the cylinder. It passes only where it does at both ends, whichever way
    /// either ruling is stored, beside a side that stays and beside one that moves in as it does.
    #[test]
    fn a_leaning_wall_passes_only_where_it_does_at_both_ends() {
        // Each wall is to go 0.02 round, and its plane is square to the radius 4e-4 before its ruling.
        let reach = 5.0 * cos(0.0204);
        for (far, both) in [(0.02, false), (0.04, true)] {
            for down in [[false, false], [false, true], [true, false], [true, true]] {
                for lean in [-8e-8, 8e-8] {
                    let edge = reach + 5.0 * lean;
                    let asked = |at: f64| passes((far, -0.0004), (lean, at), both, down);
                    assert!(!asked(edge), "on both sides: {far}, {lean}, {down:?}");
                    assert!(asked(edge - 1e-6), "past it: {far}, {lean}, {down:?}");
                    assert!(!asked(edge + 1e-6), "short of it: {far}, {lean}, {down:?}");
                }
                assert!(passes((far, -0.0004), (0.0, reach), both, down));
            }
        }
    }

    /// The least length of a vector is between the ends, at one of them, or everywhere.
    #[test]
    fn the_least_apart_is_read_between_the_ends() {
        let v = |x: f64, y: f64| Vec3::new(x, y, 0.0);
        for (ends, want) in [
            ([v(-1.0, 2.0), v(1.0, 2.0)], 2.0),
            ([v(3.0, 4.0), v(6.0, 8.0)], 5.0),
            ([v(3.0, 4.0), v(3.0, 4.0)], 5.0),
        ] {
            assert!((least(ends) - want).abs() < 1e-14);
        }
    }

    /// A wall is credited with what its straight edge covers, not with what its pcurve's control
    /// points reach: a middle third does not stand for the whole length, on a line or on a cubic
    /// whose hull is the whole length, whichever way the edges are used.
    #[test]
    fn a_wall_covers_what_its_edge_runs_not_what_its_pcurve_s_hull_holds() {
        let hull = along(0.0, [10.0, 20.0], true).enclose_boxed_over(0.0, 1.0);
        assert!(hull.y.lo <= 0.0 && hull.y.hi >= 30.0);
        for cubic in [[false, false], [false, true], [true, false], [true, true]] {
            for reversed in [false, true] {
                assert_eq!(passed([10.0, 20.0], cubic, reversed), [false; 2]);
                assert_eq!(passed([0.0, 30.0], cubic, reversed), [true; 2]);
            }
        }
    }

    /// No edge is covered by nothing, however short, and none by a stretch known too loosely.
    #[test]
    fn a_short_edge_is_covered_only_by_a_wall_across_from_it() {
        let covers = |by: &[[f64; 2]]| covered([1.0, 1.0 + 5e-7], by.iter().copied(), 1e-6);
        assert!(!covers(&[]));
        assert!(covers(&[[0.0, 2.0]]));
        let loose = Stretch {
            ends: [0.0, 30.0],
            slop: 1e-3,
        };
        assert!(!covered([0.0, 30.0], [loose.sure()].into_iter(), 1e-6));
        assert!(covered(loose.sure(), [[0.0, 30.0]].into_iter(), 1e-6));
    }

    /// A line that is no ruling, or a use along another ruling than its line's or over another
    /// stretch, is none.
    #[test]
    fn a_ruling_s_line_follows_the_axis_and_its_use_runs_along_it() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let at = |u: f64, v: f64| c.point(Point2::new(u, v));
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let read = |ends: [Point3; 2], curve: &Curve2| {
            ruling(&c, ends, ends, (curve, unit, Sense::Forward), 0.0, 1e-6).is_some()
        };
        for cubic in [false, true] {
            let curve = along(1.0, [10.0, 20.0], cubic);
            assert!(read([at(1.0, 10.0), at(1.0, 20.0)], &curve));
            assert!(!read([at(1.0, 10.0), at(1.1, 20.0)], &curve));
            assert!(!read([at(2.0, 10.0), at(2.0, 20.0)], &curve));
            assert!(!read([at(1.0, 0.0), at(1.0, 30.0)], &curve));
        }
        let slant = Line2::through(Point2::new(1.0, 10.0), Point2::new(1.1, 20.0)).unwrap();
        assert!(!read([at(1.0, 10.0), at(1.0, 20.0)], &Curve2::Line(slant)));
    }

    /// A box on a cylinder that is `c` but for rounding, turned, started elsewhere and run either
    /// way, holds the same points on `c`, and is no wider than the two stand apart.
    #[test]
    fn a_box_on_another_piece_s_cylinder_is_the_same_box() {
        let radius = Length::from_mm(5.0);
        let z = Vec3::new(0.79, 0.48, -0.38);
        let o = Point3::new(5.4, -3.6, 6.8);
        let c = Cylinder::new(Frame::new(o, z, Vec3::X).unwrap(), radius, Sense::Forward).unwrap();
        for (way, off) in [(1.0, 0.0), (-1.0, 0.0), (1.0, 1e-9), (-1.0, 1e-9)] {
            let start = o + z * 3.0 + Vec3::Y * off;
            let along = (z + Vec3::Y * off) * way;
            let frame = Frame::new(start, along, Vec3::new(0.3, -0.7, 0.4)).unwrap();
            let d = Cylinder::new(frame, radius, Sense::Forward).unwrap();
            let (turn, over) = ([0.2, 1.1], [-30.0, -29.0]);
            let [seen, high] = held_on(&c, &d, [turn, over]);
            assert!(seen[1] - seen[0] < 0.9 + 1e-7 && high[1] - high[0] < 1.0 + 1e-6);
            for i in 0..=8 {
                for v in over {
                    let turn = turn[0] + (turn[1] - turn[0]) * f64::from(i) / 8.0;
                    let g = d.frame();
                    let out = *g.x() * (5.0 * cos(turn)) + *g.y() * (5.0 * sin(turn));
                    let (angle, height, _) = about(&c, g.origin() + *g.z() * v + out);
                    let past = (angle - seen[0] + 1e-12).rem_euclid(TAU);
                    assert!(past <= seen[1] - seen[0] + 2e-12, "{way} {off} {turn}");
                    assert!(high[0] - 1e-12 <= height && height <= high[1] + 1e-12);
                }
            }
        }
    }

    /// Two cylinders with one origin whose axes part by a sine of 4e-6 pass for one, and stand more
    /// than a radius apart at a height of 275000: a box there holds its points on the other all the
    /// same, and lower down it is still a narrow one.
    #[test]
    fn a_box_far_along_a_tilted_axis_holds_its_points() {
        let radius = Length::from_mm(1.0);
        let sine = 4e-6;
        let c = Cylinder::new(Frame::WORLD, radius, Sense::Forward).unwrap();
        let (z, x) = (Vec3::new(sine, 0.0, 1.0), Vec3::new(1.0, 0.0, -sine));
        let frame = Frame::new(Point3::ORIGIN, z, x).unwrap();
        let d = Cylinder::new(frame, radius, Sense::Forward).unwrap();
        for v in [10.0, 1e4, 1.2e5, 1.3e5, 2.4e5, 2.75e5] {
            for middle in 0..16 {
                let middle = f64::from(middle) * PI / 8.0;
                let [seen, high] = held_on(&c, &d, [[middle - 0.05, middle + 0.05], [v, v + 1.0]]);
                let wide = seen[1] - seen[0];
                assert!(v > 1e4 || wide < 0.3, "{v}: {wide}");
                for turn in [middle - 0.05, middle, middle + 0.05] {
                    for v in [v, v + 1.0] {
                        let g = d.frame();
                        let p = g.origin() + *g.z() * v + *g.x() * cos(turn) + *g.y() * sin(turn);
                        let (angle, height, _) = about(&c, p);
                        let past = (angle - seen[0] + 1e-9).rem_euclid(TAU);
                        assert!(past <= wide + 2e-9, "{v} {turn}: {angle} in {seen:?}");
                        assert!(high[0] - 1e-9 <= height && height <= high[1] + 1e-9);
                    }
                }
            }
        }
    }

    /// A use that runs past its line's end and a vertex short of it: the stretch sure to be there
    /// ends at the vertex or before, the one that may be holds the use, read from the edge's line
    /// run either way.
    #[test]
    fn a_ruling_is_sure_only_up_to_the_nearest_of_its_ends() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let at = |v: f64| c.point(Point2::new(1.0, v));
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        for d in [8e-6, -8e-6] {
            let curve = along(1.0, [10.0, 20.0 + d], false);
            for back in [false, true] {
                let (mut ends, mut vertices) = ([at(10.0), at(20.0)], [at(10.0), at(20.0 - d)]);
                if back {
                    ends.reverse();
                    vertices.reverse();
                }
                let used = (&curve, unit, Sense::Forward);
                let run = ruling(&c, ends, vertices, used, 0.0, 1e-5).unwrap();
                let ([_, sure], [_, most]) = (run.stretch.sure(), run.stretch.most());
                let (low, high) = (20.0 - d.abs(), 20.0 + d.abs());
                assert!(sure <= low + 1e-12 && most >= high - 1e-12, "{sure} {most}");
                // 5e-6 more past the line's end is 13e-6 from the nearest of them: not covered.
                let over = [11.0, 20.0 + 5e-6];
                assert!(!covered(over, std::iter::once(run.stretch.sure()), 1e-5));
                let ends = [at(10.0), at(20.0)];
                let plain = ruling(&c, ends, ends, used, 0.0, 1e-5).unwrap();
                assert_eq!(run.grows, plain.grows);
            }
        }
    }

    /// Where a ruling ends is as sure as its vertices and its use stand to its line, however much
    /// accuracy its edge states of its whole run.
    #[test]
    fn a_ruling_ends_where_it_is_measured_to() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let at = |v: f64| c.point(Point2::new(1.0, v));
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let curve = along(1.0, [10.0, 20.0], false);
        for (off, slop) in [(0.0, Some(0.0)), (3e-6, Some(3e-6)), (3e-5, None)] {
            let used = (&curve, unit, Sense::Forward);
            let vertices = [at(10.0), at(20.0 + off)];
            let run = ruling(&c, [at(10.0), at(20.0)], vertices, used, 1e-5, 1e-6);
            let read = run.map(|r| r.stretch.slop);
            assert_eq!(read.is_some(), slop.is_some(), "{off}");
            if let (Some(read), Some(slop)) = (read, slop) {
                assert!((read - slop).abs() < 1e-12, "{off}: {read}");
            }
        }
    }

    /// Whether every point of `curve`'s image on `net` lies in one of the boxes of its piece, the
    /// use whole and in 2, 8 and 64 pieces.
    fn holds(image: &Image, c: &Cylinder, net: &Surface, curve: &Curve2) -> bool {
        [1, 2, 8, 64].into_iter().all(|pieces| {
            (0..pieces).all(|k| {
                let at = |s: f64| (f64::from(k) + s) / f64::from(pieces);
                let boxes = image.boxes([at(0.0), at(1.0)]).unwrap();
                (0..=10).all(|s| {
                    let p = net.point(curve.point(at(f64::from(s) / 10.0)));
                    let (turn, height, _) = about(c, p);
                    boxes.iter().any(|[a, h]| {
                        let past = (turn - a[0] + 1e-12).rem_euclid(TAU);
                        past <= a[1] - a[0] + 2e-12
                            && h[0] - 1e-11 <= height
                            && height <= h[1] + 1e-11
                    })
                })
            })
        })
    }

    /// The segment from `a` to `b` over `[0, 1]`.
    fn segment(a: [f64; 2], b: [f64; 2]) -> Curve2 {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Curve2::Nurbs(Arc::new(
            NurbsCurve::<2>::new(knots, vec![a, b], None).unwrap(),
        ))
    }

    /// A net goes on past its end: a rim off it, by less than the rounding of parameters as large as
    /// its own, runs off the walls too, and does not clear them. One on the end does.
    #[test]
    fn a_rim_past_the_net_s_end_is_seen_past_it() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let over = Extent2d::from_bounds(1.0, 0.0, 9.0, 60.0).unwrap();
        let base = 1_073_741_824.0; // 2^30
        let round = c.to_nurbs(&over).unwrap();
        let high = KnotVector::new(1, vec![base, base, base + 60.0, base + 60.0]).unwrap();
        assert_eq!(round.knot_vector(ParamAxis::V).knots().len(), 4);
        let net = NurbsSurface::<3>::new(
            round.knot_vector(ParamAxis::U).clone(),
            high,
            round.points().clone(),
            round.weights().cloned(),
        )
        .unwrap();
        let net = Surface::Nurbs(Arc::new(net));
        let off = 1.0 / 2048.0;
        for (v, height) in [(base - off, -off), (base + 60.0 + off, 60.0 + off)] {
            let curve = segment([2.0, v], [8.0, v]);
            let at = about(&c, net.point(curve.point(0.5))).1;
            assert!((at - height).abs() < 1e-9, "{at}");
            let image = Image::new(&c, &net, &curve, Extent1d::new(0.0, 1.0).unwrap());
            assert!(holds(&image, &c, &net, &curve), "{v}");
            assert!(!image.all(|[_, h]| h[0] >= -1e-6 && h[1] <= 60.0 + 1e-6));
        }
        for (v, height) in [(base, 0.0), (base + 60.0, 60.0)] {
            let unit = Extent1d::new(0.0, 1.0).unwrap();
            let line = Line2::through(Point2::new(2.0, v), Point2::new(8.0, v)).unwrap();
            for curve in [segment([2.0, v], [8.0, v]), Curve2::Line(line)] {
                let image = Image::new(&c, &net, &curve, unit);
                assert!(
                    image.all(|[_, h]| h[0] >= height - 1e-6 && h[1] <= height + 1e-6),
                    "{curve:?}: {:?}",
                    image.whole
                );
            }
        }
    }

    /// The bilinear net over `over` with the heights `z[i][j]` at its corners, `i` along the axis
    /// `first` names and `j` along the other, five from the axis and a hair to its side.
    fn sheet(over: [[f64; 2]; 2], z: [[f64; 2]; 2], first: ParamAxis) -> Surface {
        let knots = |[a, b]: [f64; 2]| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let side = [0.0, 1.0 / 1024.0];
        let at = |i: usize, j: usize| [5.0, side[i], z[i][j]];
        let (u, v, points) = match first {
            ParamAxis::U => (over[0], over[1], [at(0, 0), at(0, 1), at(1, 0), at(1, 1)]),
            ParamAxis::V => (over[1], over[0], [at(0, 0), at(1, 0), at(0, 1), at(1, 1)]),
        };
        let points = Net::new(2, 2, points.to_vec()).unwrap();
        let net = NurbsSurface::<3>::new(knots(u), knots(v), points, None).unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    /// `[a, b]` along the axis `first` names and the other, as a point of the net's parameters.
    fn laid([a, b]: [f64; 2], first: ParamAxis) -> [f64; 2] {
        match first {
            ParamAxis::U => [a, b],
            ParamAxis::V => [b, a],
        }
    }

    /// A rational pcurve whose control points all lie on the net's end runs past it by what its
    /// weighted points were rounded by where it was made, and is seen there.
    #[test]
    fn a_rational_pcurve_runs_past_the_end_its_control_points_lie_on() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let (big, ulp) = (274_877_906_944.0, 1.0 / 16384.0); // 2^38, 2^-14
        // 11/8 of each end rounds by -3/8 and by 1/4 of an ulp, over the weights' sum of 19/8.
        // Halfway the curve is off by -3/19 and by 2/19 of one.
        let (low, high) = (big + ulp, big + 2.0 * ulp);
        for first in [ParamAxis::U, ParamAxis::V] {
            for (end, axial, off, height) in [
                (low, [low, low + 60.0], -3.0 / 19.0 * ulp, 0.0),
                (high, [high - 60.0, high], 2.0 / 19.0 * ulp, 60.0),
            ] {
                let net = sheet([[0.0, 10.0], axial], [[0.0, 60.0]; 2], first);
                let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let poles = [2.0, 8.0].map(|a| laid([a, end], first)).to_vec();
                let curve = NurbsCurve::<2>::new(knots, poles, Some(vec![1.375, 1.0])).unwrap();
                let k = usize::from(first == ParamAxis::U);
                let q = curve.weighted_points().unwrap();
                let sum = (q[0][k] - 1.375 * big) + (q[1][k] - big);
                assert!((sum - 2.375 * (end - big + off)).abs() < 1e-12);
                let curve = Curve2::Nurbs(Arc::new(curve));
                let image = Image::new(&c, &net, &curve, Extent1d::new(0.0, 1.0).unwrap());
                for run in [[0.0, 1.0], [0.25, 0.75]] {
                    let boxes = image.boxes(run).unwrap();
                    assert!(
                        boxes
                            .iter()
                            .any(|[_, h]| h[0] <= height + off && height + off <= h[1]),
                        "{first:?} {height}: {boxes:?}"
                    );
                }
            }
        }
    }

    /// Past two ends at once a net that is not flat goes on by more than its slopes past either
    /// end alone.
    #[test]
    fn a_use_past_a_corner_of_the_net_is_seen_past_both_ends() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let (base, d) = (17_179_869_184.0, 1.0 / 128.0); // 2^34, 2^-7
        for first in [ParamAxis::U, ParamAxis::V] {
            for tops in [[false, false], [false, true], [true, false], [true, true]] {
                // Off each end by `x`, the height the product of the two `x + 9 d / 8`.
                let at = |top: bool, x: f64| base + if top { 1.0 - x } else { x };
                let far = |top: bool, i: usize| 1.125 * d + f64::from(u8::from((i == 1) != top));
                let z = [0, 1].map(|i| [0, 1].map(|j| far(tops[0], i) * far(tops[1], j)));
                let net = sheet([[base, base + 1.0]; 2], z, first);
                let ends = [-d, -0.75 * d].map(|p| laid([at(tops[0], p), at(tops[1], -d)], first));
                let curve = segment(ends[0], ends[1]);
                let image = Image::new(&c, &net, &curve, Extent1d::new(0.0, 1.0).unwrap());
                assert!(holds(&image, &c, &net, &curve), "{first:?} {tops:?}");
                let boxes = image.boxes([0.0, 1.0]).unwrap();
                for want in [d * d / 64.0, 3.0 * d * d / 64.0] {
                    assert!(
                        boxes.iter().any(|[_, h]| h[0] <= want && want <= h[1]),
                        "{first:?} {tops:?}: {want} in none of {boxes:?}"
                    );
                }
            }
        }
    }

    /// A net that closes is read across its cut at the parameters' own places, by a rounding or by
    /// half a turn.
    #[test]
    fn a_use_across_a_closed_net_s_cut_is_seen_on_both_sides() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let turn = c.domain().u.period().unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, turn, 60.0).unwrap();
        let net = c.to_nurbs(&over).unwrap().with_periods();
        let end = net.domain().x_max();
        assert!(net.period(ParamAxis::U).is_some());
        let net = Surface::Nurbs(Arc::new(net));
        for past in [1e-13, 1.0, 0.5 * turn] {
            for (a, b) in [(-past, 3.0), (end - 3.0, end + past)] {
                let curve = segment([a, 10.0], [b, 20.0]);
                let image = Image::new(&c, &net, &curve, Extent1d::new(0.0, 1.0).unwrap());
                assert!(holds(&image, &c, &net, &curve), "{a} to {b}");
            }
        }
    }

    /// Far out, a net is read a rounding off the exact copy of a parameter: here on a spike of three
    /// close knots, 40 high, that the exact copy lies beside. The boxes hold the spike.
    #[test]
    fn a_use_many_periods_out_is_seen_where_the_net_is_read() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let (a, b, top) = (-1.0 / 3.0, 2.6, 0.5453354144273515);
        let (t, near) = (2933333.878668748, 5e-11);
        let u = KnotVector::new(1, vec![a, a, top - near, top, top + near, b, b]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 1.0, 40.0, 1.0, 0.0]
            .into_iter()
            .flat_map(|z| [0.0, 1.0].map(|y| [5.0, y, z]))
            .collect();
        let net = NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        assert_eq!(net.home(ParamAxis::U, t, Approach::Above).0, top);
        let net = Surface::Nurbs(Arc::new(net));
        let curve = along(t, [0.0, 1.0], false);
        let image = Image::new(&c, &net, &curve, Extent1d::new(0.0, 1.0).unwrap());
        assert!(holds(&image, &c, &net, &curve));
    }

    /// The image of a pcurve on a net, seen from a leaning axis: every point of it lies in one of
    /// the boxes at every halving, on a rim and on a ruling the boxes are no wider than the image,
    /// and a bow of 2e-6 shows, along the axis or about it.
    #[test]
    fn a_use_is_seen_where_its_image_runs() {
        let frame = Frame::new(
            Point3::new(3.0, -7.0, 11.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(1.0, 0.2, 0.1),
        )
        .unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            let c = Cylinder::new(frame, Length::from_mm(5.0), sense).unwrap();
            let over = Extent2d::from_bounds(1.0, 0.0, 9.0, 60.0).unwrap();
            let net = Surface::Nurbs(Arc::new(c.to_nurbs(&over).unwrap()));
            // the poles of a quadratic, and the most its boxes may span: mm about and along the axis
            let cases = [
                ([[1.0, 0.0], [5.0, 0.0], [9.0, 0.0]], [9.0, 1e-9]),
                ([[1.0, 0.0], [5.0, 4e-6], [9.0, 0.0]], [9.0, 4.1e-6]),
                ([[2.0, 0.0], [2.0, 30.0], [2.0, 60.0]], [1e-9, 60.1]),
                (
                    [[2.0, 0.0], [2.0 + 4e-6, 30.0], [2.0, 60.0]],
                    [4.1e-6, 60.1],
                ),
                ([[2.0, 5.0], [3.0, 50.0], [8.0, 20.0]], [9.0, 60.1]),
            ];
            for (poles, most) in cases {
                let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
                let curve = NurbsCurve::<2>::new(knots, poles.to_vec(), None).unwrap();
                let curve = Curve2::Nurbs(Arc::new(curve));
                let image = Image::new(&c, &net, &curve, Extent1d::new(0.0, 1.0).unwrap());
                assert!(holds(&image, &c, &net, &curve), "{poles:?} {sense:?}");
                for pieces in [1, 2, 8, 64] {
                    for k in 0..pieces {
                        let at = |s: f64| (f64::from(k) + s) / f64::from(pieces);
                        let boxes = image.boxes([at(0.0), at(1.0)]).unwrap();
                        for [a, h] in boxes {
                            assert!((a[1] - a[0]) * 5.0 <= most[0], "{poles:?}: {a:?}");
                            assert!(h[1] - h[0] <= most[1], "{poles:?}: {h:?}");
                        }
                    }
                }
            }
            // Off the net nothing is known, and nothing is shown clear.
            let past = Curve2::Line(
                Line2::through(Point2::new(1.0, 50.0), Point2::new(1.0, 70.0)).unwrap(),
            );
            let image = Image::new(&c, &net, &past, Extent1d::new(0.0, 20.0).unwrap());
            assert!(!image.all(|_| true));
        }
    }
}
