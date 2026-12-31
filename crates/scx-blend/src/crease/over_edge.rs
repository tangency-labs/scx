// Written for solidcorex. Apache-2.0.

//! Row `PF11098`: a flat face's whole outline rounded or chamfered where a notch's arc comes
//! back to it so close beside a corner that the blends meet over what is left between them.
//!
//! A notch is cut into a block's edge close beside its corner: a half bore 1e-5 or 0.4 clear of
//! the side. The top's outline then has a side as short as that between the block's side and the
//! notch's arc. All of the outline is rounded, wider than the short side is long: the rounds of
//! its two neighbours cross each other over it, a good way in from it, and neither ends at a
//! corner with the short side's own. No corner is left there to build, on the insert's routes or
//! on the pin's (`FaceClosesToPoint`).
//!
//! **What is built.** The body less each picked edge's region, the solid between the blend and
//! its edge over the edge's own length, all taken away together (the law of the crease trim's
//! joint request, ruling `PF2689`, as [`super::rings`] has it). Two rounds that meet, meet in a
//! sharp crease.
//!
//! **Why that is the blend.** With every wall square to the face, going down into the solid from
//! it, every edge of the outline picked and every pick of one section, a level cut of the blended
//! body at depth `h` is the outline drawn in by one distance `e(h)`: what goes is each point
//! within `e` of the outline. At a corner where the material is less than a straight angle wide,
//! the outline's nearest point to a point of the material is never the corner itself, always the
//! foot on one of the edges. So the points within `e` of an edge that lie square to it, taken for
//! every edge, are all of them, whatever the edges' lengths and however many of them are used up;
//! a region that stops square at its edge's ends leaves nothing out. Two straight edges at a
//! corner wider than that meet at their mitre plane, as they do anywhere.
//!
//! **A cusp off its corner** is the same with no side left between the two: the notch 1e-5 clear,
//! whose short side the Boolean leaves out. Its arc comes back along the block's side, and the
//! corner they share stands that far off one of them, so no corner of their two rounds closes
//! there. Their bands cross over the cusp, and square ends at it leave nothing out either.
//!
//! **Every corner is asked.** Each corner of the outline stands on both its edges, or is a cusp whose
//! two curves keep clear of each other ([`Outline::clear`]). One corner off its edges where the curves
//! cross leaves the whole outline to the insert, whatever else is on it: cut this way, the edge there
//! came out with a flaw the check finds. So does a corner whose curves keep clear, under rounds larger
//! than its arc ([`Outline::hair`]): the arc's round and the side's then pass each other a second time
//! where they end on the walls, no further apart than the corner's strip is wide, and the edge they
//! cross in turned too tight there, or was refused, by where the part stood. Such a corner under
//! rounds far smaller than its arc ([`FLAT`]) leaves it to the insert too: that edge came out right, but
//! took minutes. Among those left, one short side or one cusp under rounds is enough, and every side is
//! then cut this way. A cusp under chamfers alone does not bring an outline here, the insert builds many
//! of them; beside a short side it comes along.
//!
//! **When** ([`Outline::uses_up`], [`Outline::cusp`]). Read from the outline alone, in closed
//! form, before any corner is judged or tool made. Every edge of the face's outer boundary is
//! picked, and either a straight side stands at two corners of less than a straight angle between
//! two that draw apart from it into the face, one of them an arc hollow to the material, and
//! their bands meet over it; or, for rounds, such an arc meets a neighbour it keeps clear of at less than a
//! right angle, and the corner they share stands off one of them.
//!
//! **Refused**: a short side whose own blend would go no deeper than the resolution before its
//! neighbours meet over it, a side of less than about twice the resolution ([`RollWhy::Short`]);
//! a region found to cut a face other than the flat and the outline's walls ([`RollWhy::Blocked`]).
//! The routes after this one built neither where that was measured.
//!
//! **Not taken here** (the plan goes on as before): an outline of straight sides alone at its
//! short side; picks that are not the whole outer boundary of one flat face, are of two sizes or
//! sections, or of a law; an inside edge, read from the side of the face the solid lies on (the
//! ceiling of a pocket or a cavity: a blend there adds); a wall not square to the face; a corner
//! wider than a straight angle beside an arc; a turn, corner or end style asked for (the insert's
//! call). A net is not read as what it may be proved to be.

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use super::{
    Brep, Budget, Changes, CreaseError, Creased, Curve, Cut, Cx, EdgeId, EdgeShape, FaceId, Flats,
    InsertError, Nets, Overflow, Plan, Point3, Ready, RollWhy, Round, Section, Sense, Size,
    Surface, Turned, Vec3, VertexId, mitre, region, section, section_cut, take, tools_of, touched,
    turned_region, unit, without_rewritten,
};
use crate::BlendAsk;
use crate::runout::outward;
use scx_num::budget::{Stop, Stopped};
use scx_num::fmath;

/// Two directions of a face's plane closer than this are one: the corner is smooth.
const SMOOTH: f64 = 1e-9;

/// How far a region runs on past an end in the air ([`Outline::runs_on`]), of its foot: any piece
/// will do, so that no end of a region lies on a wall.
const RUN: f64 = 0.4;

/// How deep a short side's own blend has to go, in resolutions: past one, with a hundredth over,
/// as at one alone the Boolean holds the wall's edges in one proof mode and not in the other.
/// Measured on the notch, not derived: it also refuses blends that would build, chamfers of a side
/// of two resolutions among them (row `PF12415`).
const DEEP: f64 = 1.01;

/// How far a strip's width and a radius, read from places of the part, may be off for rounding
/// ([`Outline::hair`]).
const ROUNDED: f64 = 1e-9;

/// How small a round may be beside an arc it clears by a hair ([`Outline::hair`]): the square of its
/// radius, over the arc's radius and the resolution. Measured, not derived: under it the section of the
/// two rounds took from seconds to minutes on a turned part (arcs of 0.3 to 8), over it up to four.
const FLAT: f64 = 1000.0;

/// The steps [`Outline::deepest`] halves its span in, each paid.
const HALVINGS: u32 = 60;

/// How many sides are read between two looks at the stop.
const POLL: usize = 256;

/// The picked edges, each with its chain and its ask.
type Picks = BTreeMap<EdgeId, (usize, usize)>;

/// One edge of the loop, in the loop's order.
#[derive(Clone, Copy)]
struct Side {
    edge: EdgeId,
    /// The face across it.
    wall: FaceId,
    /// Its chain and its ask.
    picked: (usize, usize),
    ends: [VertexId; 2],
    at: [Point3; 2],
    /// The unit tangents at both ends, along the loop.
    along: [Vec3; 2],
    /// How far each end stands off the edge's curve.
    off: [f64; 2],
    /// An arc's centre and radius.
    arc: Option<(Point3, f64)>,
}

impl Side {
    /// How much it bends to the left about `up` along the loop, one over its radius.
    fn bend(&self, up: Vec3) -> f64 {
        self.arc.map_or(0.0, |(c, r)| {
            let left = up.cross(self.along[0]).dot(c - self.at[0]) > 0.0;
            if left { 1.0 / r } else { -1.0 / r }
        })
    }

    /// Whether it is an arc the material lies outside of, about `up`.
    fn hollow(&self, up: Vec3) -> bool {
        self.bend(up) < 0.0
    }

    /// The turn from its start to the direction `w` from the centre `c` of its arc, the way it
    /// runs about `up`.
    fn turned_to(&self, c: Point3, w: Vec3, up: Vec3) -> f64 {
        turn_about(up * self.bend(up).signum(), self.at[0] - c, w)
    }

    /// Whether `p`, on its line or its circle, is on the side itself, its ends within `tol`
    /// included.
    fn holds(&self, p: Point3, up: Vec3, tol: f64) -> bool {
        let Some((c, r)) = self.arc else {
            let x = (p - self.at[0]).dot(self.along[0]);
            return x >= -tol && x <= (self.at[1] - self.at[0]).length() + tol;
        };
        let x = self.turned_to(c, p - c, up);
        let sweep = self.turned_to(c, self.at[1] - c, up);
        x * r <= sweep * r + tol || (TAU - x) * r <= tol
    }

    /// Whether the side meets `path` further than `tol` from its start; also where it is not
    /// told, within `tol` of it.
    fn meets(&self, path: &Path, up: Vec3, tol: f64) -> bool {
        let at = |p: Point3| path.holds(p, tol) && self.holds(p, up, tol);
        let on_line = |o: Point3, d: Vec3, c: Point3, r: f64| {
            let x = (c - o).dot(d);
            let y = (c - o - d * x).length();
            let half = r * r - y * y;
            // past the tangent by no more than `tol` is a touch
            (half >= -2.0 * r * tol).then(|| {
                let half = half.max(0.0).sqrt();
                [o + d * (x - half), o + d * (x + half)]
            })
        };
        match (path.arc, self.arc) {
            (None, None) => {
                let n = up.cross(path.out);
                let [a, b] = self
                    .at
                    .map(|p| ((p - path.from).dot(path.out), (p - path.from).dot(n)));
                if a.1.abs() <= tol && b.1.abs() <= tol {
                    // along the path's line: the two pieces of it, whatever ends lie in which
                    return a.0.max(b.0) > tol && a.0.min(b.0) <= path.far + tol;
                }
                let near = |q: (f64, f64)| q.1.abs() <= tol && path.reaches(q.0, tol);
                let over =
                    a.1 * b.1 <= 0.0 && path.reaches(a.0 + (b.0 - a.0) * a.1 / (a.1 - b.1), tol);
                near(a) || near(b) || over
            }
            (None, Some((c, r))) => {
                on_line(path.from, path.out, c, r).is_some_and(|p| p.into_iter().any(at))
            }
            (Some((c, r, _)), None) => {
                on_line(self.at[0], self.along[0], c, r).is_some_and(|p| p.into_iter().any(at))
            }
            (Some((c, r, _)), Some((o, q))) => {
                let far = (o - c).length();
                let Some(d) = unit(o - c).filter(|_| far > tol) else {
                    // about one centre: apart, or pieces of one circle, which share an end's point
                    return (r - q).abs() <= tol
                        && (self.at.into_iter().any(|p| path.holds(p, tol))
                            || self.holds(path.end(), up, tol));
                };
                let x = (far * far + r * r - q * q) / (2.0 * far);
                let half = r * r - x * x;
                let n = up.cross(d);
                let half_at = |s: f64| c + d * x + n * (s * half.max(0.0).sqrt());
                half >= -2.0 * r * tol && (at(half_at(1.0)) || at(half_at(-1.0)))
            }
        }
    }
}

/// The turn about the unit `axis` from the direction `from` to `to`, in `[0, TAU)`.
fn turn_about(axis: Vec3, from: Vec3, to: Vec3) -> f64 {
    fmath::atan2(axis.cross(from).dot(to), from.dot(to)).rem_euclid(TAU)
}

/// The piece a side is run on by past one of its ends, on its own line or circle.
struct Path {
    from: Point3,
    /// The unit direction it leaves `from` in.
    out: Vec3,
    /// Its circle's centre and radius, and the unit axis it turns about.
    arc: Option<(Point3, f64, Vec3)>,
    /// How long it is.
    far: f64,
}

impl Path {
    /// Whether `x` along it is on it, further than `tol` from its start.
    fn reaches(&self, x: f64, tol: f64) -> bool {
        x > tol && x <= self.far + tol
    }

    /// [`Self::reaches`] of a point on its line or circle.
    fn holds(&self, p: Point3, tol: f64) -> bool {
        self.reaches(
            self.arc.map_or_else(
                || (p - self.from).dot(self.out),
                |(c, r, axis)| r * turn_about(axis, self.from - c, p - c),
            ),
            tol,
        )
    }

    fn end(&self) -> Point3 {
        match self.arc {
            None => self.from + self.out * self.far,
            Some((c, r, _)) => {
                let (sin, cos) = fmath::sin_cos(self.far / r);
                c + (self.from - c) * cos + self.out * (r * sin)
            }
        }
    }
}

/// How the loop turns from one side to the next.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Turn {
    /// The material is less than a straight angle wide.
    Sharp,
    /// The sides come back along each other, the material between them no angle wide.
    Cusp,
    /// The sides run on into each other.
    Smooth,
    /// The material is wider than a straight angle.
    Wide,
}

/// The loop that holds every pick: its sides, and the unit normal the material lies on
/// the left of the loop about.
struct Outline {
    sides: Vec<Side>,
    up: Vec3,
}

impl Outline {
    fn turn(&self, i: usize) -> Option<Turn> {
        let (a, b) = (self.sides.get(i)?, self.next(i)?);
        let (u, v) = (a.along[1], b.along[0]);
        let s = u.cross(v).dot(self.up);
        Some(if s.abs() <= SMOOTH && u.dot(v) > 0.0 {
            Turn::Smooth
        } else if s.abs() <= SMOOTH {
            // back along itself: the material lies between the two, or all round them
            let bends = a.bend(self.up) + b.bend(self.up);
            if bends < 0.0 {
                Turn::Cusp
            } else if bends > 0.0 {
                Turn::Wide
            } else {
                return None;
            }
        } else if s > 0.0 {
            Turn::Sharp
        } else {
            Turn::Wide
        })
    }

    fn next(&self, i: usize) -> Option<&Side> {
        self.sides.get((i + 1) % self.sides.len())
    }

    fn before(&self, i: usize) -> usize {
        (i + self.sides.len() - 1) % self.sides.len()
    }

    /// The part of side `i`, from its start, that its neighbours' bands of width `e` leave of
    /// it, `[from, to]`, on the line `e` in from it. `None` where a neighbour's band does not come
    /// to that line square to the neighbour itself, or it is an arc round the material.
    ///
    /// Where both come to it, `from` rises with `e` and `to` falls: a line's end moves evenly, and
    /// for a hollow arc of radius `r` about `(x, y)`, `|y| <= r` as it ends on the side, the square
    /// under the root is `r^2 - y^2 + 2 e (r + y)`.
    fn left(&self, i: usize, e: f64) -> Option<[f64; 2]> {
        let side = self.sides.get(i)?;
        let (d, m) = (side.along[0], self.up.cross(side.along[0]));
        let on = |x: f64| side.at[0] + d * x + m * e;
        // the band of `n`, met at `p` with the tangent `t` there: where it ends on the line
        let end = |n: &Side, p: Point3, t: Vec3, from: bool| -> Option<f64> {
            let Some((c, r)) = n.arc else {
                let into = self.up.cross(t);
                let x = (p - side.at[0]).dot(d) + e * (1.0 - m.dot(into)) / d.dot(into);
                return n.holds(on(x), self.up, 0.0).then_some(x);
            };
            let (x, y) = ((c - side.at[0]).dot(d), (c - side.at[0]).dot(m));
            let half = (r + e) * (r + e) - (e - y) * (e - y);
            if !n.hollow(self.up) || y.abs() > r || half <= 0.0 {
                return None;
            }
            let x = if from {
                x + half.sqrt()
            } else {
                x - half.sqrt()
            };
            n.holds(on(x), self.up, 0.0).then_some(x)
        };
        let (a, b) = (self.sides.get(self.before(i))?, self.next(i)?);
        Some([
            end(a, side.at[0], a.along[1], true)?,
            end(b, side.at[1], b.along[0], false)?,
        ])
    }

    /// How far the region of side `i` may run on past its end `k`: `far`, or nothing.
    ///
    /// Every side is picked, so where the side carried on lies in the air, that takes nothing the
    /// blend does not: from a point of the material the way to it crosses the outline, which is
    /// nearer. The air is there where the corner is no wider than a right angle, its other side
    /// does not bulge past it, and nothing of the outline meets the piece run on.
    fn runs_on(
        &self,
        (i, k): (usize, usize),
        far: f64,
        tol: f64,
        stop: &Stop,
    ) -> Result<f64, Stopped> {
        let path = || {
            let side = self.sides.get(i)?;
            let j = if k == 0 {
                self.before(i)
            } else {
                (i + 1) % self.sides.len()
            };
            let other = self.sides.get(j)?;
            let turn = self.turn(if k == 0 { j } else { i })?;
            let (out, back) = if k == 0 {
                (-side.along[0], -other.along[1])
            } else {
                (side.along[1], other.along[0])
            };
            let narrow = matches!(turn, Turn::Sharp | Turn::Cusp) && out.dot(back) <= SMOOTH;
            let way = if k == 0 { -1.0 } else { 1.0 };
            (narrow && other.bend(self.up) <= 0.0).then_some(Path {
                from: *side.at.get(k)?,
                out,
                arc: side
                    .arc
                    .map(|(c, r)| (c, r, self.up * (way * side.bend(self.up).signum()))),
                far,
            })
        };
        let Some(path) = path() else {
            return Ok(0.0);
        };
        for part in self.sides.chunks(POLL) {
            stop.check()?;
            if part.iter().any(|s| s.meets(&path, self.up, tol)) {
                return Ok(0.0);
            }
        }
        Ok(far)
    }

    /// Whether the neighbours' bands of width `e` leave no more than `zone` of side `i`.
    fn covers(&self, i: usize, e: f64, zone: f64) -> bool {
        self.left(i, e).is_some_and(|[from, to]| to - from <= zone)
    }

    /// Whether the neighbours of side `i` draw apart from it into the face, one of them a hollow arc:
    /// their bands meet over it and part again. Two straight ones are the insert's own, and an arc
    /// round the material closes on the other.
    fn opens(&self, i: usize) -> bool {
        let (Some(a), Some(b)) = (self.sides.get(self.before(i)), self.next(i)) else {
            return false;
        };
        let (p, q) = (a.bend(self.up), b.bend(self.up));
        let turn = a.along[1].cross(b.along[0]).dot(self.up);
        p <= 0.0 && q <= 0.0 && p + q < 0.0 && turn >= -SMOOTH
    }

    /// Whether the neighbours' blends, `foot` wide, take the straight side `i` whole (module docs).
    fn uses_up(&self, i: usize, foot: f64, zone: f64) -> bool {
        self.sides.get(i).is_some_and(|s| s.arc.is_none())
            && self.turn(self.before(i)) == Some(Turn::Sharp)
            && self.turn(i) == Some(Turn::Sharp)
            && self.opens(i)
            && self.covers(i, foot, zone)
    }

    /// Whether the corner of side `i` and the next one stands more than `tol` off one of them.
    fn off(&self, i: usize, tol: f64) -> bool {
        self.sides.get(i).is_some_and(|a| a.off[1] > tol)
            || self.next(i).is_some_and(|b| b.off[0] > tol)
    }

    /// Whether side `i`, or the next one, is a hollow arc that leaves a cusp between the two, their
    /// curves clear of each other (module docs).
    fn cusp(&self, i: usize) -> bool {
        let (Some(a), Some(b)) = (self.sides.get(i), self.next(i)) else {
            return false;
        };
        (a.hollow(self.up) || b.hollow(self.up))
            && a.along[1].dot(b.along[0]) < 0.0
            && matches!(self.turn(i), Some(Turn::Sharp | Turn::Cusp))
            && self.clear(a, b)
    }

    /// The least width of the strip of material the lines or circles of `a` and `b`, one of them a hollow
    /// arc, hold between them; below zero where the two cross. `None` for two that hold none.
    fn strip(&self, a: &Side, b: &Side) -> Option<f64> {
        match (a.arc, b.arc) {
            (Some((c, r)), Some((o, q))) => {
                let far = (o - c).length();
                match (a.hollow(self.up), b.hollow(self.up)) {
                    (true, true) => Some(far - r - q),
                    (true, false) => Some(q - far - r),
                    (false, true) => Some(r - far - q),
                    (false, false) => None,
                }
            }
            (Some((c, r)), None) | (None, Some((c, r))) => {
                let s = if a.arc.is_none() { a } else { b };
                Some((c - s.at[0]).cross(s.along[0]).length() - r)
            }
            (None, None) => None,
        }
    }

    /// Whether the two curves do not meet: the strip between them nowhere closes.
    fn clear(&self, a: &Side, b: &Side) -> bool {
        self.strip(a, b).is_some_and(|w| w > 0.0)
    }

    /// Whether side `i` and the next one come back along each other over a strip that nowhere closes,
    /// one of them a hollow arc whose radius a round of `foot` is larger than, or far too small beside
    /// ([`FLAT`]; module docs). The corner they share says how thin the strip is: the resolution `zone`,
    /// or less.
    fn hair(&self, i: usize, foot: f64, zone: f64) -> bool {
        let (Some(a), Some(b)) = (self.sides.get(i), self.next(i)) else {
            return false;
        };
        let unfit = |s: &Side| {
            s.hollow(self.up)
                && s.arc
                    .is_some_and(|(_, r)| r + ROUNDED < foot || foot * foot < FLAT * zone * r)
        };
        (unfit(a) || unfit(b))
            && a.along[1].dot(b.along[0]) < 0.0
            && self.strip(a, b).is_some_and(|w| w > ROUNDED)
    }

    /// How far in from side `i`, used up at `foot`, its own blend is still cut: where its neighbours'
    /// bands leave nothing of it. [`Self::uses_up`] lets a zone stand at `foot`, so the bands may not
    /// have closed there; the answer is then `foot` itself. It only decides [`RollWhy::Short`], and no
    /// region is sized by it.
    fn deepest(&self, i: usize, foot: f64) -> f64 {
        let (mut keeps, mut gone) = (0.0, foot);
        for _ in 0..HALVINGS {
            let e = 0.5 * (keeps + gone);
            if self.covers(i, e, 0.0) {
                gone = e;
            } else {
                keeps = e;
            }
        }
        gone
    }
}

/// The flat face whose outer boundary is `picks` and nothing else, and its sides in the loop's
/// order. A loop is first told by its length: one of another is one unit, whatever its edges.
fn outline(
    body: &Brep,
    picks: &Picks,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, Vec<Side>)>, InsertError> {
    let Some(first) = picks.keys().next().and_then(|e| body.edge(*e)) else {
        return Ok(None);
    };
    for face in first.fins().map(|f| f.face) {
        let Some(f) = body.face(face) else {
            continue;
        };
        if !matches!(f.surface(), Surface::Plane(_)) {
            continue;
        }
        'loops: for l in f.loops() {
            budget.charge(1)?;
            stop.check()?;
            if l.len() != picks.len() {
                continue;
            }
            let mut sides = Vec::new();
            for (n, u) in l.uses().enumerate() {
                budget.charge(1)?;
                if n % POLL == 0 {
                    stop.check()?;
                }
                let Some(&picked) = picks.get(&u.record().edge) else {
                    continue 'loops;
                };
                let with = u.sense() == Sense::Forward;
                let Some(s) = side(body, face, u.record().edge, with, picked) else {
                    return Ok(None);
                };
                sides.push(s);
            }
            let outer = l.record().is_outer_paid(f.surface(), |n| {
                stop.check()?;
                budget.charge(n as u64).map_err(InsertError::Exhausted)
            })?;
            return Ok((outer == Some(true)).then_some((face, sides)));
        }
    }
    Ok(None)
}

/// The edge `e` of a loop of `face`, run along `with` its curve or against it: a line or an arc.
fn side(body: &Brep, face: FaceId, e: EdgeId, with: bool, picked: (usize, usize)) -> Option<Side> {
    let edge = body.edge(e)?;
    let mut across = edge.fins().map(|f| f.face).filter(|f| *f != face);
    let (Some(wall), None) = (across.next(), across.next()) else {
        return None;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (mut ends, mut at) = (
        [edge.start().id(), edge.end().id()],
        [edge.start().point(), edge.end().point()],
    );
    let mut off = [
        (curve.point(interval.min()) - at[0]).length(),
        (curve.point(interval.max()) - at[1]).length(),
    ];
    let (mut along, arc) = match curve {
        Curve::Line(_) => {
            let d = unit(at[1] - at[0])?;
            ([d, d], None)
        }
        Curve::Circle(c) if ends[0] != ends[1] => {
            let axis = Vec3::from(c.frame().z()) * c.sense().sign();
            let centre = c.frame().origin();
            let along = at.map(|p| unit(axis.cross(p - centre)));
            let [Some(a), Some(b)] = along else {
                return None;
            };
            ([a, b], Some((centre, c.radius().mm())))
        }
        _ => return None,
    };
    if !with {
        ends.reverse();
        at.reverse();
        off.reverse();
        along.reverse();
        along = along.map(|d| -d);
    }
    Some(Side {
        edge: e,
        wall,
        picked,
        ends,
        at,
        off,
        along,
        arc,
    })
}

/// The picks of `plan` with their chains and asks, where there are at least three and every ask is
/// one constant size of one circular or straight section.
fn picks(
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Picks>, InsertError> {
    let ask = |c: &crate::plan::Planned| asks.get(c.ask());
    let Some(first) = plan.chains().first().and_then(ask) else {
        return Ok(None);
    };
    if !matches!(
        (&first.size, first.section),
        (Size::Radius(_), Section::Circle) | (Size::Chamfer(_), Section::Chord)
    ) {
        return Ok(None);
    }
    // fewer than three: told from the first three, before anything is paid
    let edges = plan.chains().iter().flat_map(|c| c.chain().links());
    if edges.flat_map(|l| l.pieces().iter()).take(3).count() < 3 {
        return Ok(None);
    }
    let mut picks = BTreeMap::new();
    for (k, c) in plan.chains().iter().enumerate() {
        budget.charge(1)?;
        stop.check()?;
        if !ask(c).is_some_and(|a| a.size == first.size && a.section == first.section) {
            return Ok(None);
        }
        for l in c.chain().links() {
            for (n, e) in l.pieces().iter().enumerate() {
                budget.charge(1)?;
                if n % POLL == 0 {
                    stop.check()?;
                }
                picks.insert(e, (k, c.ask()));
            }
        }
    }
    Ok((picks.len() > 2).then_some(picks))
}

/// Whether `r`'s section stands as `first`'s on the flat `face`, its other foot straight down a wall
/// square to it. `out` is the face's normal out of the solid: a wall that goes the other way from
/// the edge meets the face at an inside edge, whose blend adds.
fn alike(r: &Round, face: FaceId, first: [f64; 2], out: Vec3, tol: f64) -> bool {
    feet_on(r, face).is_some_and(|[top, wall]| {
        r.taper.is_none()
            && !r.walled()
            && (top.length() - first[0]).abs() <= tol
            && (wall.length() - first[1]).abs() <= tol
            && wall.cross(out).length() <= tol
            && wall.dot(out) < 0.0
            && top.dot(out).abs() <= tol
    })
}

/// `r`'s feet on `face` and on its other face.
fn feet_on(r: &Round, face: FaceId) -> Option<[Vec3; 2]> {
    let k = r.faces.iter().position(|f| *f == face)?;
    Some([*r.feet.get(k)?, *r.feet.get(1 - k)?])
}

impl Outline {
    /// Where the region of side `i` ends at its end `k`: square to the side, or at the two's mitre
    /// where the corner is wide.
    fn cut(&self, i: usize, k: usize, rounds: &[Round], tol: f64) -> Option<Cut> {
        let (r, side) = (rounds.get(i)?, self.sides.get(i)?);
        let (j, turn) = if k == 0 {
            let b = self.before(i);
            (b, self.turn(b)?)
        } else {
            ((i + 1) % self.sides.len(), self.turn(i)?)
        };
        let (v, at) = (*side.ends.get(k)?, *side.at.get(k)?);
        match turn {
            Turn::Sharp | Turn::Cusp | Turn::Smooth => Some(section_cut(r, v, at)),
            Turn::Wide => mitre(r, rounds.get(j)?, v, at, tol).ok(),
        }
    }
}

/// The body less the region of every pick, where the picks are the whole outline of a flat face and
/// a notch's arc leaves a side of it they use up, or a cusp off its corner (module docs); `None`
/// where they are not of this class.
///
/// # Errors
///
/// [`InsertError::Unrolled`] where a short side is too short for a blend of its own, nothing of the
/// flat would be left, or a region reaches a face beside the loop's own, and the crease trim's own
/// refusals ([`take`]); [`InsertError::Crease`] where a region or a Boolean does not finish; a
/// spent budget or a stop.
pub(crate) fn over_edge(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let zone = cx.doc.resolution().zone().mm();
    // perf: PF11098: on every plan of one size, a unit a pick and a loop of the flats beside the
    // first pick; one section and two passes over the sides where they are a face's whole outline
    let Some(picks) = picks(plan, asks, budget, cx.stop)? else {
        return Ok(None);
    };
    let Some((face, sides)) = outline(body, &picks, budget, cx.stop)? else {
        return Ok(None);
    };
    let (Some(side), Some(out)) = (sides.first(), outward(body, face)) else {
        return Ok(None);
    };
    let nets = Nets::default();
    let mut flats = Flats::default();
    let mut read = |s: &Side, budget: &mut Budget| -> Result<Option<Round>, InsertError> {
        let (chain, k) = s.picked;
        let Some(ask) = asks.get(k) else {
            return Ok(None);
        };
        Ok(section(
            body, chain, k, ask, s.edge, true, &nets, &mut flats, budget, cx,
        )?
        .ok())
    };
    let Some(r) = read(side, budget)? else {
        return Ok(None);
    };
    let Some([top, wall]) = feet_on(&r, face) else {
        return Ok(None);
    };
    // the material lies on the left of the loop about `up`; the first pick's own direction there
    // is its curve's, which the loop may run against
    let k = usize::from(side.arc.is_some() && r.ends[0] != side.ends[0]);
    let Some(up) = side.along.get(k).and_then(|d| unit(d.cross(top))) else {
        return Ok(None);
    };
    let first = [top.length(), wall.length()];
    let on = Outline { sides, up };
    let n = on.sides.len();
    // both reads look at a side and its two neighbours alone
    // the insert builds chamfers over a cusp
    let rolled = asks
        .get(on.sides.first().map_or(0, |s| s.picked.1))
        .is_some_and(|a| a.section == Section::Circle);
    let mut gone = Vec::with_capacity(n);
    let mut cusp = None;
    for i in 0..n {
        budget.charge(1)?;
        if i % POLL == 0 {
            cx.stop.check()?;
        }
        if rolled && on.hair(i, first[0], zone) {
            return Ok(None);
        }
        gone.push(on.uses_up(i, first[0], zone));
        if on.off(i, tol) {
            // how far the corner stands off is the same where the two curves cross; whether they
            // keep clear is not, and one such corner anywhere rules the outline out
            if !on.cusp(i) {
                return Ok(None);
            }
            if rolled && cusp.is_none() {
                cusp = Some(i);
            }
        }
    }
    let used = |i: usize| gone.get(i) == Some(&true);
    let overflow_at = |i: usize| {
        let s = on.sides.get(i)?;
        Some(Overflow::UsesUp {
            chain: on.sides.get(on.before(i))?.picked.0,
            edge: s.edge,
        })
    };
    let overflow = match (0..n).find(|i| used(*i)) {
        Some(i) => overflow_at(i),
        None => cusp.and_then(|i| on.sides.get(i)).map(|s| Overflow::Cusp {
            chain: s.picked.0,
            vertex: s.ends[1],
        }),
    };
    let Some(overflow) = overflow else {
        return Ok(None);
    };
    let mut rounds: Vec<Round> = Vec::with_capacity(n);
    for s in &on.sides {
        cx.stop.check()?;
        match read(s, budget)? {
            Some(r) if alike(&r, face, first, out, tol) => rounds.push(r),
            _ => return Ok(None),
        }
    }
    let mut cuts: Vec<[Cut; 2]> = Vec::with_capacity(n);
    for i in 0..n {
        cx.stop.check()?;
        budget.charge(1)?;
        let [Some(a), Some(b)] = [0, 1].map(|k| on.cut(i, k, &rounds, tol)) else {
            return Ok(None);
        };
        cuts.push([a, b]);
    }
    let refuse = |overflow, why| InsertError::Unrolled {
        overflow: Box::new(overflow),
        why,
    };
    // a short side whose own blend would go no deeper than the resolution: what is left of the wall
    // under it is as thin, and the Boolean does not hold the edges there
    for i in (0..n).filter(|i| used(*i)) {
        budget.charge(u64::from(HALVINGS))?;
        cx.stop.check()?;
        if on.deepest(i, first[0]) <= DEEP * zone
            && let (Some(overflow), Some(s)) = (overflow_at(i), on.sides.get(i))
        {
            return Err(refuse(overflow, RollWhy::Short { edge: s.edge }));
        }
    }
    let may: Vec<FaceId> = on.sides.iter().map(|s| s.wall).chain([face]).collect();
    // the arcs first, then the short sides, then the rest: a region taken later meets what the ones
    // before it left by the corners, and a straight one's flat sides meet that in the simplest curves
    let mut order: Vec<(u8, usize)> = on
        .sides
        .iter()
        .enumerate()
        .map(|(i, s)| {
            (
                if s.arc.is_some() {
                    0
                } else {
                    2 - u8::from(used(i))
                },
                i,
            )
        })
        .collect();
    order.sort_unstable();
    let mut kept = Vec::with_capacity(n);
    let mut regions = Vec::with_capacity(n);
    for (_, i) in order {
        let (Some(r), Some(&[a, b]), Some(s)) = (rounds.get(i), cuts.get(i), on.sides.get(i))
        else {
            continue;
        };
        // the outline read once for each end
        budget.charge(2 * n as u64)?;
        let mut r = r.clone();
        r.across.clone_from(&may);
        let mut past = [0.0; 2];
        for (k, x) in past.iter_mut().enumerate() {
            *x = on.runs_on((i, k), RUN * first[0], tol, cx.stop)?;
        }
        // along the edge, which the loop may run against
        let (a, b) = if r.ends[0] == s.ends[0] {
            (a, b)
        } else {
            past.reverse();
            (b, a)
        };
        let made = if let Some(t) = r.turned {
            let (r, t) = run_on_arc(&r, &t, past);
            turned_region(&r, &t, &[None, None], &[], None, budget, cx)
        } else {
            let a = Cut {
                at: a.at - r.dir * past[0],
                ..a
            };
            let b = Cut {
                at: b.at + r.dir * past[1],
                ..b
            };
            region(&r, &[a, b], &[], None, body, budget, cx)
        };
        match made {
            Ok(Ok(w)) => regions.push(w),
            Ok(Err(why)) => return Err(refuse(overflow, why)),
            Err(cause) => {
                return Err(cause.or(|cause: CreaseError| InsertError::Crease {
                    chain: r.chain,
                    cause,
                }));
            }
        }
        kept.push(r);
    }
    let tools = tools_of(&kept, (regions, Vec::new()), Vec::new(), tol, budget, cx)?;
    let ready = Ready::plain(overflow, kept, tools, tol);
    let (out, changes, made, fills) = take(body, plan, asks, ready, budget, cx)?;
    // the loop's own faces and no other: a boss on the flat, or a bore's mouth
    if let Some(face) = beside(body, &out, &changes, &may, budget, cx.stop)? {
        return Err(refuse(overflow, RollWhy::Blocked { face }));
    }
    if !changes
        .faces
        .kept(face)
        .iter()
        .any(|f| out.face(*f).is_some())
    {
        return Err(refuse(overflow, RollWhy::Blocked { face }));
    }
    Ok(Some((out, changes, made, fills)))
}

/// The arc round `r` over its turn `t` run on by `past`, in mm of the edge, at its start and its end.
fn run_on_arc(r: &Round, t: &Turned, past: [f64; 2]) -> (Round, Turned) {
    let [from, to] = past.map(|x| x / t.radius);
    let back = |w: Vec3| t.turn(w, -from);
    let run = Turned {
        sweep: t.sweep + from + to,
        ..*t
    };
    let r = Round {
        start: t.centre + back(r.start - t.centre),
        dir: back(r.dir),
        feet: r.feet.map(back),
        circle: r.circle.map(|(c, rad)| (back(c), rad)),
        turned: Some(run),
        ..r.clone()
    };
    (r, run)
}

/// A face of `body` that `changes` cut and `may` does not hold. It tells faces apart, not places on
/// them: a cut on a face of `may` away from its edge is not found here.
fn beside(
    body: &Brep,
    out: &Brep,
    changes: &Changes,
    may: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, InsertError> {
    let mut each = || {
        stop.check()?;
        budget.charge(1).map_err(InsertError::Exhausted)
    };
    let cut = without_rewritten(body, out, changes, &mut each)?;
    let may: BTreeSet<FaceId> = may.iter().copied().collect();
    for g in touched(&cut) {
        each()?;
        if !may.contains(&g) && body.face(g).is_some() {
            return Ok(Some(g));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests;
