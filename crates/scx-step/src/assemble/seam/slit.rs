// Written for solidcorex. Apache-2.0.
//! A face bounded by a slit alone, made the whole of its closed surface (the pin's
//! `complete_slits`, `slit_path`, `meridian_slit`, `torus_slit` and `seated`).
//!
//! A slit is a loop that runs out along a chain of edges and straight back: it encloses no
//! `(u, v)` area, yet on a closed surface it bounds all of it less a cut of none (a ball whose
//! one face is bounded by part of a meridian, out and back). The face is the surface's whole
//! domain, closed by its seams, so the slit is made one:
//! - on a sphere, the meridian the slit lies along is run on from its ends to the poles, out
//!   and back; a sphere whose meridians miss the slit (a great circle arc off them) is seated
//!   with its pole at the slit's start, as any frame about its centre is the same sphere;
//! - on a procedural revolution closed at both ends of its generator (two poles), the same
//!   along the meridian the slit lies on, its edges' exact pcurves a line along `v` at one `u`;
//! - on a NURBS surface closed round `u` alone with both ends of `v` one point (two poles), the
//!   same along the column at the first `u` knot, the seam line its seams run on;
//! - on a torus (a ring or a horn), the circle the slit lies along (round the tube or round
//!   the axis) is closed from the slit's end round to its start, and the other circle through
//!   the start is the second seam.
//!
//! The slit is read from its edges: a circle must be the seam line within the allowance, its
//! centre, plane and radius compared in closed form; any other curve must lie on it within the
//! allowance by the certified one-sided distance from the edge to the seam line's circle
//! ([`curve_curve_gap`]; on a sphere, to the half meridian from pole to pole, so no pole lies
//! inside it). The pin reads 16 samples of any curve. A slit off the seam lines, or one whose
//! distance does not decide, waits ([`Waits::Seamless`]), never a body of no volume.

use core::f64::consts::TAU;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{EdgeGeom, EdgeId, EdgeShape, FaceRecord, ShellId, VertexId, VertexRecord};
use scx_curve::{Circle, Curve, CurveError};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::invert::Inversion;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    Aim, GapError, Pole, Short, Sphere, Surface, SurfaceError, curve_curve_gap, pcurve_of,
};

use super::{
    Assembler, BLOCK, EdgeIn, Result, STEPS, Steps, Work, poles, reversed, revolution, seam_curve,
    with,
};
use crate::import::{BuildError, Waits};

/// The path a slit runs out along (the pin's `slit_path`): a loop that runs out along a chain
/// of edges and straight back along it, each edge used once each way, started at one of its
/// two turns; `None` for any other loop.
pub(super) fn slit_path<E: Copy + PartialEq>(es: &[(E, Sense)]) -> Option<Vec<(E, Sense)>> {
    slit_path_paid(es, &mut |_| Ok(())).ok().flatten()
}

/// [`slit_path`], `pay` asked for the uses of each block of at most [`BLOCK`] before they are
/// looked at.
pub(super) fn slit_path_paid<E: Copy + PartialEq>(
    es: &[(E, Sense)],
    pay: &mut impl FnMut(usize) -> Result<()>,
) -> Result<Option<Vec<(E, Sense)>>> {
    let n = es.len();
    if n < 2 || !n.is_multiple_of(2) {
        return Ok(None);
    }
    let ring = |k: usize| es.get(k % n).copied();
    // Whether use `k` is that of `j` the other way.
    let returns = |j: usize, k: usize| matches!((ring(j), ring(k)), (Some(a), Some(b)) if a.0 == b.0 && a.1 != b.1);
    // A turn: a use followed by its edge the other way.
    let mut turn = None;
    for from in (0..n).step_by(BLOCK) {
        let block = from..n.min(from + BLOCK);
        pay(block.len())?;
        turn = block.into_iter().find(|&k| returns(k + n - 1, k));
        if turn.is_some() {
            break;
        }
    }
    let Some(turn) = turn else { return Ok(None) };
    let mut out = Vec::new();
    for from in (0..n / 2).step_by(BLOCK) {
        let block = from..(n / 2).min(from + BLOCK);
        pay(block.len())?;
        for i in block {
            if !returns(turn + i, turn + n - 1 - i) {
                return Ok(None);
            }
            out.extend(ring(turn + i));
        }
    }
    Ok(Some(out))
}

/// Loops of uses: an edge, and the way it runs.
type Loops<E> = Vec<Vec<(E, Sense)>>;

/// A loop's place while slits are spliced: as given until it is joined, `None` once it went into
/// another.
type Slot<'l, E> = Option<Cow<'l, [(E, Sense)]>>;

/// Adds `part` to `to`, the stop looked at (`pay` asked for nothing) before each block.
fn copy<T: Copy>(
    to: &mut Vec<T>,
    part: &[T],
    pay: &mut impl FnMut(usize) -> Result<()>,
) -> Result<()> {
    for block in part.chunks(BLOCK) {
        pay(0)?;
        to.extend_from_slice(block);
    }
    Ok(())
}

/// Where in `l` the first use for which `is` holds stands, 0 where none does; the stop looked at as
/// [`copy`] does.
fn place_of<T: Copy>(
    l: &[T],
    is: impl Fn(T) -> bool,
    pay: &mut impl FnMut(usize) -> Result<()>,
) -> Result<usize> {
    for (k, block) in l.chunks(BLOCK).enumerate() {
        pay(0)?;
        if let Some(i) = block.iter().position(|&u| is(u)) {
            return Ok(k * BLOCK + i);
        }
    }
    Ok(0)
}

/// `loops` with each slit spliced in whose two turns are vertices of two other loops
/// ([`Assembler::seam_slits`]), the first in order first; `None` where there is none. `start_of`
/// gives the vertex a use starts at.
///
/// The loops at each vertex are listed once and kept as loops are joined, so a slit is asked again
/// only when the loops at one of its vertices change. `pay` is asked for the uses of each block of
/// at most [`BLOCK`] before they are looked at, and for nothing before each block of a walk that is
/// paid for already, which looks at the stop alone. A loop is copied only once it is joined, or where
/// some other is.
fn spliced<E: Copy + PartialEq, V: Copy + Ord>(
    loops: &[Vec<(E, Sense)>],
    start_of: &impl Fn((E, Sense)) -> Option<V>,
    pay: &mut impl FnMut(usize) -> Result<()>,
) -> Result<Option<Loops<E>>> {
    let turns = |path: &[(E, Sense)]| -> Option<[V; 2]> {
        let (&first, &last) = (path.first()?, path.last()?);
        Some([start_of(first)?, start_of((last.0, last.1.reversed()))?])
    };
    // The slits, by loop: the vertices of their two turns.
    let mut slits: BTreeMap<usize, [V; 2]> = BTreeMap::new();
    // Those to ask for the loops beside them.
    let mut ask: BTreeSet<usize> = BTreeSet::new();
    let mut steps = Steps::default();
    for (k, l) in loops.iter().enumerate() {
        steps.next(pay)?;
        if let Some(t) = slit_path_paid(l, pay)?.and_then(|p| turns(&p)) {
            slits.insert(k, t);
            ask.insert(k);
        }
    }
    if slits.is_empty() {
        return Ok(None);
    }
    let mut on: BTreeMap<V, BTreeSet<usize>> = BTreeMap::new();
    // A joined loop takes the earlier place (the outer bound first, as given).
    let mut slots: Vec<Slot<'_, E>> = Vec::with_capacity(loops.len());
    for (k, l) in loops.iter().enumerate() {
        steps.next(pay)?;
        slots.push(Some(Cow::Borrowed(l)));
        for block in l.chunks(BLOCK) {
            pay(block.len())?;
            for v in block.iter().filter_map(|&u| start_of(u)) {
                on.entry(v).or_default().insert(k);
            }
        }
    }
    let mut left = slots.len();
    while left > 2
        && let Some(s) = ask.pop_first()
    {
        steps.next(pay)?;
        let Some(&[va, vb]) = slits.get(&s) else {
            continue;
        };
        let beside = |v: V| on.get(&v)?.iter().copied().find(|&k| k != s);
        let (Some(a), Some(b)) = (beside(va), beside(vb)) else {
            continue;
        };
        if a == b {
            continue;
        }
        let mut take = |k: usize| slots.get_mut(k).and_then(Option::take).unwrap_or_default();
        let (l0, l1, slit) = (take(a), take(b), take(s));
        pay(l0.len() + l1.len() + slit.len())?;
        let path = slit_path_paid(&slit, &mut |_| pay(0))?.unwrap_or_default();
        let i0 = place_of(&l0, |u| start_of(u) == Some(va), pay)?;
        let i1 = place_of(&l1, |u| start_of(u) == Some(vb), pay)?;
        let mut merged = Vec::with_capacity(l0.len() + l1.len() + slit.len());
        copy(&mut merged, l0.get(..i0).unwrap_or_default(), pay)?;
        copy(&mut merged, &path, pay)?;
        copy(&mut merged, l1.get(i1..).unwrap_or_default(), pay)?;
        copy(&mut merged, l1.get(..i1).unwrap_or_default(), pay)?;
        for block in path.rchunks(BLOCK) {
            pay(0)?;
            merged.extend(block.iter().rev().map(|&(e, sense)| (e, sense.reversed())));
        }
        copy(&mut merged, l0.get(i0..).unwrap_or_default(), pay)?;
        let (kept, gone) = (a.min(b), a.max(b));
        let moved = if gone == a { &l0 } else { &l1 };
        for &u in moved.iter().chain(slit.iter()) {
            steps.next(pay)?;
            let Some(v) = start_of(u) else { continue };
            let here = on.entry(v).or_default();
            let (slit_here, gone_here) = (here.remove(&s), here.remove(&gone));
            if !slit_here && !gone_here {
                // Done at an earlier use that starts here.
                continue;
            }
            here.insert(kept);
            pay(here.len())?;
            for &k in here.iter() {
                steps.next(pay)?;
                if slits.contains_key(&k) {
                    ask.insert(k);
                }
            }
        }
        for k in [s, gone] {
            slits.remove(&k);
            ask.remove(&k);
        }
        slits.remove(&kept);
        ask.remove(&kept);
        if let Some(t) = slit_path_paid(&merged, pay)?.and_then(|p| turns(&p)) {
            slits.insert(kept, t);
            ask.insert(kept);
        }
        if let Some(slot) = slots.get_mut(kept) {
            *slot = Some(Cow::Owned(merged));
        }
        left -= 2;
    }
    if left == loops.len() {
        return Ok(None);
    }
    let mut joined = Vec::with_capacity(left);
    for slot in slots {
        // One that went into another is a step too.
        steps.next(pay)?;
        let Some(l) = slot else { continue };
        joined.push(match l {
            Cow::Owned(l) => l,
            Cow::Borrowed(l) => {
                let mut own = Vec::with_capacity(l.len());
                copy(&mut own, l, pay)?;
                own
            }
        });
    }
    Ok(Some(joined))
}

/// A circle as its centre, unit normal and radius.
#[derive(Clone, Copy)]
pub(super) struct Ring {
    centre: Point3,
    normal: Vec3,
    radius: f64,
}

impl Ring {
    pub(super) fn of(k: &Circle) -> Self {
        Self {
            centre: k.frame().origin(),
            normal: k.frame().z().as_vec(),
            radius: k.radius().mm(),
        }
    }

    /// Whether `curve` lies on this circle within `reach` (its centre, plane and radius, in
    /// closed form): every point of a circle of centre `c'`, normal `n'` and radius `r'` is
    /// within `|c' - c| + r' |n' x n|` of the plane and `|c' - c| + |r' - r|` of the radius.
    pub(super) fn holds(&self, curve: &Curve, reach: f64) -> bool {
        let Curve::Circle(k) = curve else {
            return false;
        };
        let (c, n, r) = (k.frame().origin(), k.frame().z().as_vec(), k.radius().mm());
        let off = (c - self.centre).length();
        off + r * n.cross(self.normal).length() <= reach && off + (r - self.radius).abs() <= reach
    }

    /// This circle started at `from` (a point off its centre), run about its normal.
    fn circle(&self, from: Point3) -> Option<Circle> {
        let x = (from - self.centre).normalized()?.as_vec();
        let frame = Frame::new(self.centre, self.normal, x)?;
        Circle::new(frame, Length::from_mm(self.radius), Sense::Forward).ok()
    }
}

impl Assembler<'_> {
    /// Splices into one loop, on a face of a closed surface, each slit loop whose two turns
    /// are vertices of two other loops (row PF3779: a cylinder's seam written as a loop of its
    /// own, out and back, beside its two rim circles): the loop through the first, out along
    /// the slit, round the second, and back. That is the face's seam as a seamed face writes
    /// it, and the writer lifts it as one. A slit that touches no other loop (PF3202's bore
    /// line, a pole-to-pole seam beside a cap hole) or one other loop only stays a loop of its
    /// own. Decided from the topology alone, before any seam is sought.
    ///
    /// The pin drops a slit that is not the outer bound and whose edges this face alone uses
    /// and then seams the face; scx keeps the file's seam edge (it is on the seam line, or the
    /// writer refuses the face) and drops no loop, so the slit beside a cap hole keeps its side
    /// (docs/12 `sphere-seam-loop-read-as-slit`).
    ///
    /// The uses looked at are charged to the work's budget, its stop asked block by block.
    pub(super) fn seam_slits(&mut self, fi: usize, work: &mut Work<'_>) -> Result<()> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(());
        };
        let d = f.surface.domain();
        if f.loops.len() < 3 || (d.u.period().is_none() && d.v.period().is_none()) {
            return Ok(());
        }
        let joined = spliced(&f.loops, &|u| self.start_of(u), &mut |n| work.charge(n))?;
        if let (Some(joined), Some(f)) = (joined, self.faces.get_mut(fi)) {
            f.loops = joined;
        }
        Ok(())
    }

    /// Completes face `fi` where its one loop is a slit alone on a sphere, a torus or a
    /// revolution with two poles:
    /// `Ok(true)` when done, `Ok(false)` when the face is not such a face, and
    /// [`Waits::Seamless`] when the slit is off its surface's seam lines.
    pub(super) fn complete_slit(&mut self, fi: usize, work: &mut Work<'_>) -> Result<bool> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(false);
        };
        let ([lp], true) = (f.loops.as_slice(), f.points.is_empty()) else {
            return Ok(false);
        };
        let Some(path) = slit_path(lp) else {
            return Ok(false);
        };
        let (entity, surface) = (f.entity, f.surface.clone());
        let (merged, seated) = match &surface {
            Surface::Torus(t) => {
                // A horn torus's slit from its pinch has no circle round the axis through its
                // start: the seam pass takes it, pole to pole.
                let from_pole = t.pole().is_some_and(|pole| {
                    path.first()
                        .and_then(|&f| self.start_of(f))
                        .and_then(|v| self.point_of(v))
                        .is_some_and(|p| (p - pole.point).length() <= self.allowance())
                });
                if from_pole {
                    return Ok(false);
                }
                (self.torus_slit(entity, &path, &surface, work)?, None)
            }
            Surface::Sphere(s) => match self.meridian_slit(entity, &path, s, work)? {
                Some(m) => (Some(m), None),
                None => match self.seated(&path, s, work)? {
                    Some(seat) => (
                        self.meridian_slit(entity, &path, &seat, work)?,
                        Some(Surface::Sphere(seat)),
                    ),
                    None => (None, None),
                },
            },
            Surface::Procedural(_) | Surface::Nurbs(_) => {
                // Closed at both poles (the pin's `closed_at_poles`: a revolution with both ends
                // of its generator on its axis, or a spline closed round `u` alone with both
                // ends of `v` one point); an open one's slit bounds nothing, and is refused for
                // that later.
                if matches!(surface, Surface::Procedural(_)) && revolution(&surface).is_none() {
                    return Ok(false);
                }
                let [south, north] = poles(&surface)[..] else {
                    return Ok(false);
                };
                // Both poles one point and the slit a loop at it: an open surface too.
                let closed = matches!(
                    (path.first(), path.last()),
                    (Some(&f), Some(&l)) if self.start_of(f) == self.start_of((l.0, l.1.reversed()))
                );
                if closed && (south.point - north.point).length() <= self.allowance() {
                    return Ok(false);
                }
                let merged = match &surface {
                    Surface::Nurbs(n) => {
                        self.column_slit(entity, &path, &surface, n, [south, north], work)?
                    }
                    _ => self.revolution_slit(entity, &path, &surface, [south, north])?,
                };
                (merged, None)
            }
            _ => return Ok(false),
        };
        let Some(merged) = merged else {
            return Err(BuildError::Pending {
                entity,
                waits: Waits::Seamless,
            });
        };
        if let Some(f) = self.faces.get_mut(fi) {
            if let Some(s) = seated {
                f.surface = s;
            }
            f.loops = vec![merged];
        }
        Ok(true)
    }

    /// Whether edge `x` (not a circle, or a circle off the centre) lies on `circle` over `[0, over]` within the
    /// allowance ([`Self::lies_along`]).
    fn lies_on(&self, x: &EdgeIn, circle: &Circle, over: f64, work: &mut Work<'_>) -> Result<bool> {
        Extent1d::new(0.0, over).map_or(Ok(false), |arc| {
            self.lies_along(x, &Curve::Circle(*circle), &arc, work)
        })
    }

    /// Whether edge `x` lies on `line` over `over` within the allowance: certified, by the
    /// one-sided distance from it to that run ([`curve_curve_gap`]). A distance that rounding leaves
    /// open about the allowance is not on it, as one just past it is not.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`] where the budget or the stop ended
    /// the search: nothing is known of the edge then.
    fn lies_along(
        &self,
        x: &EdgeIn,
        line: &Curve,
        over: &Extent1d,
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let reach = self.allowance();
        let gap = curve_curve_gap(
            &x.curve,
            &x.interval,
            line,
            over,
            Aim::Against(reach),
            work.budget,
            work.stop,
        );
        match gap {
            Ok(b) => Ok(b.exceeds(reach) == Some(false)),
            Err(GapError::Undecided {
                why: Short::Exhausted(e),
                ..
            }) => Err(BuildError::Exhausted(e)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => Err(BuildError::Cancelled),
            Err(_) => Ok(false),
        }
    }

    /// Whether the vertex `v` is at `p`, within the allowance.
    fn at(&self, v: VertexId, p: Point3) -> bool {
        self.point_of(v)
            .is_some_and(|q| (q - p).length() <= self.allowance())
    }

    /// The edge of `curve` over `interval` from `a` to `b`, added to the build as a seam.
    fn slit_edge(
        &mut self,
        entity: u64,
        curve: Curve,
        interval: Extent1d,
        ends: [VertexId; 2],
        owed: Option<Owed>,
    ) -> Result<EdgeId> {
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            },
            ends,
        ))?;
        self.edges.push(EdgeIn {
            entity,
            id,
            curve,
            interval,
            ends,
            file: false,
            owed,
        });
        Ok(id)
    }

    /// The arc of the circle about `centre` (unit `normal`) from `p` the way `toward` lies
    /// (a direction at `p` in the circle's plane) round to `q`, as a curve and interval;
    /// `None` where the arc is no longer than the allowance or a whole turn.
    fn arc(
        &self,
        centre: Point3,
        normal: Vec3,
        p: Point3,
        toward: Vec3,
        q: Point3,
    ) -> Option<(Curve, Extent1d)> {
        let x = (p - centre).normalized()?.as_vec();
        let y = normal.cross(x);
        let y = if toward.dot(y) >= 0.0 { y } else { -y };
        let d = q - centre;
        let theta = fmath::atan2(d.dot(y), d.dot(x)).rem_euclid(TAU);
        let radius = (p - centre).length();
        // A NaN is no arc either.
        if theta.is_nan() || theta * radius <= self.allowance() {
            return None;
        }
        let frame = Frame::new(centre, x.cross(y), x)?;
        let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward).ok()?;
        Some((Curve::Circle(circle), Extent1d::new(0.0, theta)?))
    }

    /// The direction the path arrives at its end in: from a point of its last edge a step
    /// ([`STEPS`]) before its end to the end.
    fn arriving(&self, last: (EdgeId, Sense), end: Point3) -> Option<Vec3> {
        let e = self.edge_in(last.0)?;
        let (lo, hi) = (e.interval.min(), e.interval.max());
        let step = (hi - lo) / STEPS as f64;
        let t = if last.1 == Sense::Forward {
            hi - step
        } else {
            lo + step
        };
        Some(end - e.curve.point(t))
    }

    /// A slit along a circle of a torus, ring or horn (the pin's `torus_slit`): that circle
    /// closed from the slit's end round to its start, the way the slit runs, and the other
    /// circle through the start; the loop runs round the first, the second, the first back and the
    /// second back, turned to run counter-clockwise about the natural normal (the certified
    /// sign of its exact pcurves). `None` when the slit is off both circles.
    fn torus_slit(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
        work: &mut Work<'_>,
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let Surface::Torus(t) = surface else {
            return Ok(None);
        };
        let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
            return Ok(None);
        };
        let (Some(a), Some(b)) = (
            self.start_of(first),
            self.start_of((last.0, last.1.reversed())),
        ) else {
            return Ok(None);
        };
        let (Some(pa), Some(pb)) = (self.point_of(a), self.point_of(b)) else {
            return Ok(None);
        };
        let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
        let off = pa - o;
        let h = off.dot(z);
        let Some(radial) = (off - z * h).normalized() else {
            return Ok(None);
        };
        let radial = radial.as_vec();
        let tube = Ring {
            centre: o + radial * t.major().mm(),
            normal: radial.cross(z),
            radius: (pa - (o + radial * t.major().mm())).length(),
        };
        let ring = Ring {
            centre: o + z * h,
            normal: z,
            radius: (pa - (o + z * h)).length(),
        };
        let reach = self.allowance();
        // Each edge on the circle: a circle in closed form, another curve certified.
        let along = |s: &Self, k: &Ring, work: &mut Work<'_>| -> Result<bool> {
            for &(e, _) in path {
                let on = match s.edge_in(e).map(|x| (x, &x.curve)) {
                    Some((_, c @ Curve::Circle(_))) => k.holds(c, reach),
                    Some((x, _)) => match k.circle(pa) {
                        Some(c) => s.lies_on(x, &c, TAU, work)?,
                        None => false,
                    },
                    None => false,
                };
                if !on {
                    return Ok(false);
                }
            }
            Ok(true)
        };
        let (circle, other) = if along(self, &tube, work)? {
            (tube, ring)
        } else if along(self, &ring, work)? {
            (ring, tube)
        } else {
            return Ok(None);
        };
        let mut round = path.to_vec();
        if a != b {
            let Some(toward) = self.arriving(last, pb) else {
                return Ok(None);
            };
            let Some((curve, interval)) = self.arc(circle.centre, circle.normal, pb, toward, pa)
            else {
                return Ok(None);
            };
            round.push((
                self.slit_edge(entity, curve, interval, [b, a], None)?,
                Sense::Forward,
            ));
        }
        let Some(x) = (pa - other.centre).normalized() else {
            return Ok(None);
        };
        let x = x.as_vec();
        let Some(frame) = Frame::new(other.centre, other.normal, x) else {
            return Ok(None);
        };
        let Ok(full) = Circle::new(frame, Length::from_mm(other.radius), Sense::Forward) else {
            return Ok(None);
        };
        let Some(whole) = Extent1d::new(0.0, TAU) else {
            return Ok(None);
        };
        let second = self.slit_edge(entity, Curve::Circle(full), whole, [a, a], None)?;
        let mut merged = round.clone();
        merged.push((second, Sense::Forward));
        merged.extend(reversed(&round));
        merged.push((second, Sense::Reversed));
        let records = self
            .draft
            .exact_loops(surface, core::slice::from_ref(&merged), self.doc)
            .ok();
        let sides = [ShellId::from_raw(0); 2];
        Ok(
            match records
                .and_then(|r| FaceRecord::new(surface.clone(), sides, r).is_bounded_region())
            {
                Some(true) => Some(merged),
                Some(false) => Some(reversed(&merged)),
                None => None,
            },
        )
    }

    /// A slit along a meridian of sphere `s`, run on to its poles (the pin's
    /// `meridian_slit`): the meridian from the south pole to the north (the slit's path, with
    /// a seam from each end of it that is not at its pole), then back. `None` when the slit
    /// is off every meridian, or passes a pole within it.
    fn meridian_slit(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        s: &Sphere,
        work: &mut Work<'_>,
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let [south, north] = s.poles().map(|p| p.point);
        let c = s.frame().origin();
        let z = s.frame().z().as_vec();
        if self.half_meridian(path, s, work)?.is_none() {
            return Ok(None);
        }
        let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
            return Ok(None);
        };
        let (Some(a), Some(b)) = (
            self.start_of(first),
            self.start_of((last.0, last.1.reversed())),
        ) else {
            return Ok(None);
        };
        // How far up the meridian a vertex is: a pole's from its end, else its height.
        let height = |me: &Self, v: VertexId| -> Option<f64> {
            if me.at(v, south) {
                Some(f64::NEG_INFINITY)
            } else if me.at(v, north) {
                Some(f64::INFINITY)
            } else {
                me.point_of(v).map(|p| (p - c).dot(z))
            }
        };
        let (Some(ha), Some(hb)) = (height(self, a), height(self, b)) else {
            return Ok(None);
        };
        if !(ha != hb) {
            return Ok(None);
        }
        let (up, lower, upper) = if ha < hb {
            (path.to_vec(), a, b)
        } else {
            (reversed(path), b, a)
        };
        let mut merged = Vec::with_capacity(2 * up.len() + 4);
        if !self.at(lower, south) {
            let Some(e) = self.pole_seam_edge(entity, lower, south, c)? else {
                return Ok(None);
            };
            merged.push((e, Sense::Reversed));
        }
        merged.extend(up);
        if !self.at(upper, north) {
            let Some(e) = self.pole_seam_edge(entity, upper, north, c)? else {
                return Ok(None);
            };
            merged.push((e, Sense::Forward));
        }
        let back = reversed(&merged);
        merged.extend(back);
        Ok(Some(merged))
    }

    /// The way from the axis of sphere `s` to the half meridian that holds the whole of `path`
    /// (the pin's `on_meridian`: every point on one longitude), or `None`: the half through the
    /// edge middle farthest from the axis, as the pin reads its longitude at the sample farthest
    /// from it. Each edge a circle on that half meridian's circle, its middle on that half and no
    /// pole inside its arc; or another curve on the half meridian from pole to pole (certified).
    /// A path through a pole runs on two halves and is no meridian's.
    ///
    /// # Errors
    ///
    /// As [`Self::lies_along`].
    pub(super) fn half_meridian(
        &self,
        path: &[(EdgeId, Sense)],
        s: &Sphere,
        work: &mut Work<'_>,
    ) -> Result<Option<Vec3>> {
        let (c, z, r) = (s.frame().origin(), s.frame().z().as_vec(), s.radius().mm());
        let [south, north] = s.poles().map(|p| p.point);
        let reach = self.allowance();
        let mut farthest: Option<(f64, Vec3)> = None;
        for &(e, _) in path {
            let Some(x) = self.edge_in(e) else {
                return Ok(None);
            };
            let mid = x.curve.point(0.5 * (x.interval.min() + x.interval.max())) - c;
            let off = mid - z * mid.dot(z);
            if farthest.is_none_or(|(d, _)| off.length() > d) {
                farthest = Some((off.length(), off));
            }
        }
        let Some(radial) = farthest.and_then(|(_, off)| off.normalized()) else {
            return Ok(None);
        };
        let radial = radial.as_vec();
        // Started at the south pole, its normal turning it toward the slit.
        let half = Ring {
            centre: c,
            normal: radial.cross(z),
            radius: r,
        };
        for &(e, _) in path {
            let Some(x) = self.edge_in(e) else {
                return Ok(None);
            };
            // A circle off the centre (a small circle's arc within the allowance of the
            // meridian) is read as any other curve.
            let Some(k) = (match &x.curve {
                Curve::Circle(k) if (k.frame().origin() - c).length() <= reach => Some(k),
                _ => None,
            }) else {
                let on = match half.circle(south) {
                    Some(k) => self.lies_on(x, &k, core::f64::consts::PI, work)?,
                    None => false,
                };
                if !on {
                    return Ok(None);
                }
                continue;
            };
            let mid = x.curve.point(0.5 * (x.interval.min() + x.interval.max())) - c;
            let on_half = mid.dot(radial) > 0.0;
            if !half.holds(&x.curve, reach) || !on_half {
                return Ok(None);
            }
            let (lo, hi) = (x.interval.min(), x.interval.max());
            let pad = reach / r;
            for p in [south, north] {
                let d = p - k.frame().origin();
                let at = fmath::atan2(d.dot(k.frame().y().as_vec()), d.dot(k.frame().x().as_vec()));
                let at = lo + (at - lo).rem_euclid(TAU);
                if at > lo + pad && at < hi - pad {
                    return Ok(None);
                }
            }
        }
        Ok(Some(radial))
    }

    /// A slit along a meridian of a revolution closed at both ends of its generator (the pin's
    /// `meridian_slit` on `Kind::Revolved`, its `on_meridian` read in closed form): every edge's
    /// pcurve a line along `v` (the generator turned, [`pcurve_of`]) on one meridian `u`, its
    /// middle within the allowance of that meridian's point there; the slit run on from its
    /// lower end to the south pole and from its upper end to the north along that meridian
    /// ([`seam_curve`]: the generator turned, exactly on a quarter line), out and back. `None`
    /// when an edge is off the meridian or its pcurve is not one, or both ends are at one height.
    fn revolution_slit(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
        [south, north]: [Pole; 2],
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let Some((u, [va, vb])) = self.revolution_meridian(path, surface) else {
            return Ok(None);
        };
        self.run_to_poles(entity, path, surface, [south, north], u, [va, vb])
    }

    /// The meridian `u` of revolution `surface` that holds the whole of `path` (the pin's
    /// `on_meridian` on `Kind::Revolved`, read in closed form), and the `v` the path leaves its
    /// start at and arrives at its end at: every edge's pcurve a line along `v` (the generator
    /// turned, [`pcurve_of`]) on one meridian `u`, its middle within the allowance of that
    /// meridian's point there. `None` when an edge is off the meridian or its pcurve is not one.
    pub(super) fn revolution_meridian(
        &self,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
    ) -> Option<(f64, [f64; 2])> {
        let (res, reach) = (self.doc.resolution(), self.allowance());
        let mut u0: Option<f64> = None;
        // The `v` the path leaves its start at and arrives at its end at.
        let (mut va, mut vb) = (None, None);
        for (i, &(e, sense)) in path.iter().enumerate() {
            let x = self.edge_in(e)?;
            let pc = pcurve_of(&x.curve, surface, x.interval, res).ok()?;
            let (lo, hi) = (x.interval.min(), x.interval.max());
            let (a, b, m) = (pc.point(lo), pc.point(hi), pc.point(0.5 * (lo + hi)));
            if a.x != b.x || a.x != m.x {
                return None;
            }
            let u = *u0.get_or_insert(a.x);
            if (surface.point(with(m, 0, u)) - surface.point(m)).length() > reach {
                return None;
            }
            let (from, to) = if sense == Sense::Forward {
                (a.y, b.y)
            } else {
                (b.y, a.y)
            };
            if i == 0 {
                va = Some(from);
            }
            vb = Some(to);
        }
        Some((u0?, [va?, vb?]))
    }

    /// A slit along a meridian of a NURBS surface closed round `u` alone with a pole at each
    /// end of `v` (the pin's `meridian_slit` on `Kind::Iso`, its `on_meridian_at`): the
    /// meridian is the iso line at the `u` of the first edge's middle (its foot on the
    /// surface), and every edge must lie within the allowance of it, by the certified one-sided
    /// distance ([`Self::lies_along`], where the pin takes 16 samples); the heights the
    /// meridian's `v` at the slit's two ends (each end's foot on it, within the allowance, as
    /// the pin projects them); then run on to the poles along it ([`Self::run_to_poles`]: the
    /// surface's own iso curve there, [`seam_curve`]). `None` when an edge is off that
    /// meridian or an end's foot is not on it.
    ///
    /// The pin takes only the column at the first `u` knot. Any meridian serves as the seam
    /// line once the iso curve is cut there ([`seam_curve`] inserts the knot), so a slit on
    /// another one builds rather than waiting. A degenerate torus that scx writes in closed form
    /// is read back as its NURBS form with its seam slit off that column (the pin writes the
    /// NURBS form itself, so it never meets this).
    fn column_slit(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
        n: &NurbsSurface<3>,
        poles: [Pole; 2],
        work: &mut Work<'_>,
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let reach = self.allowance();
        let Some((u, column, over)) = self.column_of(path, surface, n, work)? else {
            return Ok(None);
        };
        let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
            return Ok(None);
        };
        // The column's `v` at each end: its foot there (the certified search, charged to the
        // build's budget), within the allowance.
        let mut vs = [0.0; 2];
        for (v, end) in vs.iter_mut().zip([
            self.start_of(first),
            self.start_of((last.0, last.1.reversed())),
        ]) {
            let Some(p) = end.and_then(|x| self.point_of(x)) else {
                return Ok(None);
            };
            match column.invert_within(p, Some(&over), work.budget, work.stop) {
                Ok(Inversion::Inside(f)) if f.distance <= reach => *v = f.at,
                Err(CurveError::Exhausted(e)) => return Err(BuildError::Exhausted(e)),
                Err(CurveError::Stopped) => return Err(BuildError::Cancelled),
                _ => return Ok(None),
            }
        }
        let [va, vb] = vs;
        self.run_to_poles(entity, path, surface, poles, u, [va, vb])
    }

    /// The meridian of `surface`, the spline `n` closed round `u` alone, that holds the whole of
    /// `path`: its `u`, that of the first edge's middle's foot brought into the knots, and the
    /// spline's iso curve there over its range. `None` when an edge is not certified within the
    /// allowance of it ([`Self::lies_along`]).
    ///
    /// # Errors
    ///
    /// As [`Self::lies_along`].
    pub(super) fn column_of(
        &self,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
        n: &NurbsSurface<3>,
        work: &mut Work<'_>,
    ) -> Result<Option<(f64, Curve, Extent1d)>> {
        let (ulo, uhi) = n.knot_vector(ParamAxis::U).ends();
        let (lo, hi) = n.knot_vector(ParamAxis::V).ends();
        let Some(first) = path.first().and_then(|&(e, _)| self.edge_in(e)) else {
            return Ok(None);
        };
        let mid = first.curve.point(first.interval.mid());
        let foot = match surface.invert(mid, None, None, work.budget, work.stop) {
            Ok(foot) => foot,
            Err(SurfaceError::Exhausted(e)) => return Err(BuildError::Exhausted(e)),
            Err(SurfaceError::Stopped) => return Err(BuildError::Cancelled),
            Err(_) => return Ok(None),
        };
        let mut u = foot.into_foot().at.x;
        if let Some(period) = n.period(ParamAxis::U) {
            u = ulo + (u - ulo).rem_euclid(period);
            if u >= uhi {
                u = ulo;
            }
        }
        let (Ok(column), Some(over)) = (n.iso(ParamAxis::U, u), Extent1d::new(lo, hi)) else {
            return Ok(None);
        };
        let column = Curve::Nurbs(Arc::new(column));
        for &(e, _) in path {
            let on = match self.edge_in(e) {
                Some(x) => self.lies_along(x, &column, &over, work)?,
                None => false,
            };
            if !on {
                return Ok(None);
            }
        }
        Ok(Some((u, column, over)))
    }

    /// The slit `path` along the meridian `u` of `surface` (a revolution's, or a spline's
    /// column), leaving its start at `va` and arriving at its end at `vb` (its `v` there), run
    /// on from its lower end to the south pole and from its upper end to the north along that
    /// meridian ([`seam_curve`], through a new vertex at each pole), out and back. A pole's
    /// vertex counts as its end. `None` when both ends are at one height or a meridian edge
    /// cannot be made.
    fn run_to_poles(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
        [south, north]: [Pole; 2],
        u: f64,
        [va, vb]: [f64; 2],
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
            return Ok(None);
        };
        let (Some(a), Some(b)) = (
            self.start_of(first),
            self.start_of((last.0, last.1.reversed())),
        ) else {
            return Ok(None);
        };
        // How far up the meridian a vertex is: a pole's from its end, else its `v`.
        let height = |me: &Self, x: VertexId, v: f64| {
            if me.at(x, south.point) {
                f64::NEG_INFINITY
            } else if me.at(x, north.point) {
                f64::INFINITY
            } else {
                v
            }
        };
        let (ha, hb) = (height(self, a, va), height(self, b, vb));
        if !(ha != hb) {
            return Ok(None);
        }
        let (up, lower, upper, vl, vu) = if ha < hb {
            (path.to_vec(), a, b, va, vb)
        } else {
            (reversed(path), b, a, vb, va)
        };
        let mut merged = Vec::with_capacity(2 * up.len() + 4);
        if !self.at(lower, south.point) {
            let from = Point2 { x: u, y: vl };
            let Some(e) = self.meridian_edge(entity, lower, from, south, surface)? else {
                return Ok(None);
            };
            merged.push((e, Sense::Reversed));
        }
        merged.extend(up);
        if !self.at(upper, north.point) {
            let from = Point2 { x: u, y: vu };
            let Some(e) = self.meridian_edge(entity, upper, from, north, surface)? else {
                return Ok(None);
            };
            merged.push((e, Sense::Forward));
        }
        let back = reversed(&merged);
        merged.extend(back);
        Ok(Some(merged))
    }

    /// The meridian of revolution `surface` from vertex `v` at `from` to `pole`, through a new
    /// vertex at the pole ([`seam_curve`]).
    fn meridian_edge(
        &mut self,
        entity: u64,
        v: VertexId,
        from: Point2,
        pole: Pole,
        surface: &Surface,
    ) -> Result<Option<EdgeId>> {
        let Some((curve, interval)) = seam_curve(surface, from, with(from, 1, pole.v)) else {
            return Ok(None);
        };
        let w = self.draft.add_vertex(VertexRecord::new(pole.point))?;
        // A pole read from samples is owed on the edge run to it.
        let owed = super::pole_owed(surface);
        Ok(Some(self.slit_edge(
            entity,
            curve,
            interval,
            [v, w],
            owed,
        )?))
    }

    /// The meridian arc from vertex `v` to `pole` of the sphere about `centre`, through a new
    /// vertex at the pole.
    fn pole_seam_edge(
        &mut self,
        entity: u64,
        v: VertexId,
        pole: Point3,
        centre: Point3,
    ) -> Result<Option<EdgeId>> {
        let Some(p) = self.point_of(v) else {
            return Ok(None);
        };
        let x = p - centre;
        let toward = (pole - centre) - x * ((pole - centre).dot(x) / x.dot(x));
        let normal = x.cross(toward);
        let Some(normal) = normal.normalized() else {
            return Ok(None);
        };
        let Some((curve, interval)) = self.arc(centre, normal.as_vec(), p, toward, pole) else {
            return Ok(None);
        };
        let w = self.draft.add_vertex(VertexRecord::new(pole))?;
        Ok(Some(self.slit_edge(
            entity,
            curve,
            interval,
            [v, w],
            None,
        )?))
    }

    /// Sphere `s` seated on a slit along a great circle off its meridians (the pin's
    /// `seated`): the same sphere with its north pole at the slit's start, its x axis through
    /// the slit's middle, so the great circle is a meridian. `None` when an edge is no great circle of the sphere.
    ///
    /// # Errors
    ///
    /// As [`Self::lies_along`].
    fn seated(
        &self,
        path: &[(EdgeId, Sense)],
        s: &Sphere,
        work: &mut Work<'_>,
    ) -> Result<Option<Sphere>> {
        let c = s.frame().origin();
        let reach = self.allowance();
        let Some((great, start)) = self.great_circle(path, s) else {
            return Ok(None);
        };
        // A circle about the centre is compared in closed form; any other curve, a small
        // circle's arc too, by its certified distance from the great circle.
        for &(e, _) in path {
            let on = match self.edge_in(e).map(|x| (x, &x.curve)) {
                Some((_, curve @ Curve::Circle(k)))
                    if (k.frame().origin() - c).length() <= reach =>
                {
                    great.holds(curve, reach)
                }
                Some((x, _)) => match great.circle(start) {
                    Some(k) => self.lies_on(x, &k, TAU, work)?,
                    None => false,
                },
                None => false,
            };
            if !on {
                return Ok(None);
            }
        }
        Ok(self.turned_onto(path, s))
    }

    /// The great circle of `s` that the first edge of `path` lies on, if any, and that edge's start.
    fn great_circle(&self, path: &[(EdgeId, Sense)], s: &Sphere) -> Option<(Ring, Point3)> {
        let (c, r) = (s.frame().origin(), s.radius().mm());
        let reach = self.allowance();
        let &(e, _) = path.first()?;
        let first = self.edge_in(e)?;
        let (lo, hi) = (first.interval.min(), first.interval.max());
        let start = first.curve.point(lo);
        // A circle about the sphere's centre is a great circle, its plane its own; a small
        // circle's arc (one a writer leaves within the allowance of a great circle's) and
        // another curve take the plane through the centre, its start and its middle.
        let n = match &first.curve {
            Curve::Circle(k) if (k.frame().origin() - c).length() <= reach => {
                k.frame().z().as_vec()
            }
            other => (start - c)
                .cross(other.point(0.5 * (lo + hi)) - c)
                .normalized()?
                .as_vec(),
        };
        let great = Ring {
            centre: c,
            normal: n,
            radius: r,
        };
        Some((great, start))
    }

    /// `s` with its north pole at the start of `path` and its x axis through the path's middle.
    fn turned_onto(&self, path: &[(EdgeId, Sense)], s: &Sphere) -> Option<Sphere> {
        let c = s.frame().origin();
        let a = self.start_of(*path.first()?)?;
        let z = (self.point_of(a)? - c).normalized()?.as_vec();
        // Its x axis through the slit's middle: the middle of its middle edge.
        let &(m, _) = path.get(path.len() / 2)?;
        let m = self.edge_in(m)?;
        let off = m.curve.point(0.5 * (m.interval.min() + m.interval.max())) - c;
        let frame = Frame::new(c, z, off - z * off.dot(z))?;
        Sphere::new(frame, s.radius(), s.sense()).ok()
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::sync::atomic::{AtomicUsize, Ordering};

    use std::sync::Arc;

    use scx_base::hash::Rng;
    use scx_brep::Document;
    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Sphere, Surface};

    use super::super::super::{Assembler, BoundSpec, EdgeSpec, FaceSpec, ShellSpec};
    use super::super::{BuildError, Work};
    use super::{BLOCK, Loops, slit_path, spliced};
    use crate::import::Waits;
    use crate::{ShellRole, SolidOrSheet, Uncertainty};

    type Use = (usize, Sense);

    /// A whole ball of radius 5 whose one bound is a slit, out and back, along a spline beside the meridian
    /// at 30 degrees, from 40 degrees south to 50 north and `off` outside the ball.
    fn with_a_slit_beside<R>(off: f64, run: impl FnOnce(&mut Assembler<'_>) -> R) -> R {
        let doc = Document::default();
        let mut asm = Assembler::new(
            &doc,
            SolidOrSheet::Sheet,
            Uncertainty::Absent,
            crate::ProvedTo::Document,
            vec![ShellSpec {
                entity: 1,
                role: ShellRole::Outer,
                reversed: false,
            }],
            None,
        );
        let (o, r) = (Point3::ORIGIN, 5.0);
        let ball = Sphere::new(
            Frame::new(o, Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        let (s, c) = fmath::sin_cos(core::f64::consts::PI / 6.0);
        let out = Vec3::new(c, s, 0.0);
        let at = |deg: f64, r: f64| {
            let (up, along) = fmath::sin_cos(deg.to_radians());
            out * (r * along) + Vec3::Z * (r * up)
        };
        // the arc as a rational parabola, its middle weight the cosine of half its turn
        let (weight, far) = (fmath::cos(45.0_f64.to_radians()), r + off);
        let poles = [at(-40.0, far), at(5.0, far / weight), at(50.0, far)];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = poles.map(|p| [p.x, p.y, p.z]).to_vec();
        let arc = NurbsCurve::new(knots, net, Some(vec![1.0, weight, 1.0])).unwrap();
        let [start, end] =
            [(2, poles[0]), (3, poles[2])].map(|(key, p)| asm.add_vertex(key, o + p).unwrap());
        let spec = EdgeSpec {
            entity: 4,
            curve_entity: 5,
            curve: Curve::Nurbs(Arc::new(arc)),
            start,
            end,
            same_sense: true,
        };
        let (e, s) = asm
            .add_edge(spec, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        asm.add_face(FaceSpec {
            entity: 7,
            shell: 0,
            surface: Surface::Sphere(ball),
            natural: true,
            bounds: vec![BoundSpec {
                uses: vec![(e, s), (e, s.reversed())],
                outer: false,
                pcurves: Vec::new(),
            }],
            points: Vec::new(),
        });
        run(&mut asm)
    }

    /// A slit a hundredth nearer its meridian than the allowance is run on to both poles; one a hundredth
    /// farther waits for a seam, by that name. On any fewer units than that takes the budget has run out,
    /// and on a set stop the search was stopped: neither says that the slit is off its meridian.
    #[test]
    fn a_slit_is_off_its_meridian_by_its_distance_and_not_by_the_budget() {
        for (share, on) in [(0.99, true), (1.01, false)] {
            let off = share * Document::default().resolution().zone().mm();
            let ask = |limit: u64, stop: &Stop| {
                with_a_slit_beside(off, |asm| {
                    let mut budget = Budget::new(limit);
                    let got = asm.complete_slit(0, &mut Work::new(&mut budget, stop));
                    (got, asm.faces[0].loops[0].len(), budget.used())
                })
            };
            let right = |(got, uses, _): &(super::Result<bool>, usize, u64)| match got {
                Ok(done) => on && *done && *uses == 6,
                Err(BuildError::Pending { waits, .. }) => !on && *waits == Waits::Seamless,
                Err(_) => false,
            };
            let whole = ask(u64::MAX, &Stop::new());
            assert!(right(&whole), "{share}: {whole:?}");
            let took = whole.2;
            assert!(took > 1, "{share}: {took}");
            let exact = ask(took, &Stop::new());
            assert!(right(&exact), "{share}: {exact:?}");
            let few = took.min(64);
            for short in (0..few).chain([took / 4, took / 2]).chain(took - few..took) {
                let (got, ..) = ask(short, &Stop::new());
                let spent = matches!(got, Err(BuildError::Exhausted(_)));
                assert!(spent, "{share}, {short} of {took}: {got:?}");
            }
            let stop = Stop::new();
            stop.set();
            let (got, ..) = ask(u64::MAX, &stop);
            assert!(matches!(got, Err(BuildError::Cancelled)), "{got:?}");
        }
    }

    /// Each time something was paid: how much, and how many starts of uses were asked for by then.
    type Looks = Vec<(usize, usize)>;

    /// Loops over edges given by their two vertices.
    #[derive(Default)]
    struct Drawn {
        edges: Vec<[usize; 2]>,
        loops: Vec<Vec<Use>>,
    }

    impl Drawn {
        fn start_of(&self, (e, s): Use) -> usize {
            let [a, b] = self.edges[e];
            if s == Sense::Forward { a } else { b }
        }

        /// Edges from each of `at` to the next.
        fn run(&mut self, at: &[usize]) -> Vec<Use> {
            let ends = at.windows(2).map(|w| {
                self.edges.push([w[0], w[1]]);
                (self.edges.len() - 1, Sense::Forward)
            });
            ends.collect()
        }

        /// The loop out along `at` and back, started at its use `from`.
        fn slit(&mut self, at: &[usize], from: usize) {
            let mut l = self.run(at);
            let back: Vec<Use> = l.iter().rev().map(|&(e, s)| (e, s.reversed())).collect();
            l.extend(back);
            let from = from % l.len();
            l.rotate_left(from);
            self.loops.push(l);
        }

        /// The splices one at a time, each looked for from the first loop on.
        fn one_at_a_time(&self) -> Vec<Vec<Use>> {
            let mut loops = self.loops.clone();
            while loops.len() > 2 {
                let at = |skip: usize, v: usize| {
                    let mut others = loops.iter().enumerate().filter(|&(k, _)| k != skip);
                    others.find_map(|(k, l)| {
                        let i = l.iter().position(|&u| self.start_of(u) == v)?;
                        Some((k, i))
                    })
                };
                let found = loops.iter().enumerate().find_map(|(s, l)| {
                    let path = slit_path(l)?;
                    let (first, last) = (path[0], path[path.len() - 1]);
                    let a = at(s, self.start_of(first))?;
                    let b = at(s, self.start_of((last.0, last.1.reversed())))?;
                    (a.0 != b.0).then_some((s, path, a, b))
                });
                let Some((s, path, (k0, i0), (k1, i1))) = found else {
                    break;
                };
                let (l0, l1) = (&loops[k0], &loops[k1]);
                let mut merged = l0[..i0].to_vec();
                merged.extend(&path);
                merged.extend(&l1[i1..]);
                merged.extend(&l1[..i1]);
                merged.extend(path.iter().rev().map(|&(e, s)| (e, s.reversed())));
                merged.extend(&l0[i0..]);
                loops[k0.min(k1)] = merged;
                let gone = [s, k0.max(k1)];
                loops.remove(gone[0].max(gone[1]));
                loops.remove(gone[0].min(gone[1]));
            }
            loops
        }
    }

    /// Slits are spliced in as one at a time would do it, each looked for from the first loop on:
    /// 20,000 faces of up to nine loops, slits and rings, over a few vertices they share.
    #[test]
    fn slits_are_spliced_in_the_order_of_the_loops() {
        let mut draw = Rng::new(1906);
        let mut met = [0; 4];
        for k in 0..20_000 {
            let mut below = |n: u64| usize::try_from(draw.next_u64() % n).unwrap();
            let mut drawn = Drawn::default();
            let among = 4 + below(12) as u64;
            for _ in 0..3 + below(7) {
                let n = 1 + below(3);
                // No vertex twice in one loop.
                let mut at: Vec<usize> = Vec::new();
                while at.len() <= n {
                    let v = below(among);
                    if !at.contains(&v) {
                        at.push(v);
                    }
                }
                if below(3) > 0 {
                    drawn.slit(&at, below(6));
                } else {
                    at.push(at[0]);
                    let ring = drawn.run(&at);
                    drawn.loops.push(ring);
                }
            }
            let want = drawn.one_at_a_time();
            let got = spliced(&drawn.loops, &|u| Some(drawn.start_of(u)), &mut |_| Ok(())).unwrap();
            let joins = (drawn.loops.len() - want.len()) / 2;
            met[joins.min(3)] += 1;
            assert_eq!(got.is_some(), joins > 0, "{k}");
            assert_eq!(got.unwrap_or_else(|| drawn.loops.clone()), want, "{k}");
        }
        assert!(met.iter().all(|&n| n > 100), "{met:?}");
    }

    /// Slits that touch nothing are looked at once each, however many there are: twice as many cost
    /// twice as much, where one end alone asked every other loop before.
    #[test]
    fn slits_apart_cost_what_they_are() {
        let of = |n: usize| {
            let mut drawn = Drawn::default();
            for k in 0..n {
                drawn.slit(&[2 * k, 2 * k + 1], 0);
            }
            let (mut paid, asked) = (0, AtomicUsize::new(0));
            let start_of = |u| {
                asked.fetch_add(1, Ordering::Relaxed);
                Some(drawn.start_of(u))
            };
            let out = spliced(&drawn.loops, &start_of, &mut |n| {
                paid += n;
                Ok(())
            });
            assert!(out.unwrap().is_none());
            [paid, asked.into_inner()]
        };
        let [one, two] = [of(1_000), of(2_000)];
        assert_eq!(two, one.map(|n| 2 * n));
        assert!(one.iter().all(|&n| n <= 6 * 1_000), "{one:?}");
    }

    /// What [`spliced`] does of `drawn`: each time it pays, how much, and how many starts of uses it
    /// had asked for by then.
    fn looks(drawn: &Drawn) -> (Option<Loops<usize>>, Looks, usize) {
        let (mut looks, asked) = (Vec::new(), AtomicUsize::new(0));
        let start_of = |u| {
            asked.fetch_add(1, Ordering::Relaxed);
            Some(drawn.start_of(u))
        };
        let out = spliced(&drawn.loops, &start_of, &mut |n| {
            looks.push((n, asked.load(Ordering::Relaxed)));
            Ok(())
        });
        (out.unwrap(), looks, asked.into_inner())
    }

    /// The stop is looked at every block of a walk that is paid for already: through slits that
    /// touch nothing, through the slits at one vertex, and through a splice of long loops.
    #[test]
    fn a_splice_looks_at_the_stop_all_along() {
        const LONG: usize = 5 * BLOCK;
        // Slits apart: once all is indexed nothing is paid, and each is asked in vain.
        let mut apart = Drawn::default();
        for k in 0..LONG {
            apart.slit(&[2 * k, 2 * k + 1], 0);
        }
        let (out, seen, _) = looks(&apart);
        assert!(out.is_none());
        let last = seen.iter().rposition(|&(n, _)| n > 0).unwrap();
        assert!(seen.len() - last > LONG / BLOCK, "{}", seen.len() - last);

        // A slit between two long rings, its ends far along each.
        let ring = |drawn: &mut Drawn, from: usize| {
            let mut at: Vec<usize> = (from..from + LONG).collect();
            at.push(from);
            let l = drawn.run(&at);
            drawn.loops.push(l);
        };
        let mut long = Drawn::default();
        ring(&mut long, 0);
        ring(&mut long, LONG);
        long.slit(&[LONG - 1, 2 * LONG - 1], 0);
        let (out, seen, asked) = looks(&long);
        assert_eq!(out.unwrap()[0].len(), 2 * LONG + 2);
        let paid = seen.iter().position(|&(n, _)| n == 2 * LONG + 2).unwrap();
        let mut last = seen[paid].1;
        for &(_, at) in &seen[paid + 1..] {
            assert!(at - last <= BLOCK, "{last} {at}");
            last = at;
        }
        assert!(asked - last <= BLOCK, "{last} {asked}");
        // Both ends are found after nearly all of both rings; no start is asked for while they are
        // copied, a block a look.
        let found = seen[paid].1 + 2 * LONG;
        let copied = seen.iter().filter(|&&(n, at)| n == 0 && at == found);
        assert!(copied.count() >= 2 * LONG / BLOCK);
        // A stop in the midst of that ends it there: nothing more is asked for.
        let (mut looked, asked) = (0, AtomicUsize::new(0));
        let start_of = |u| {
            asked.fetch_add(1, Ordering::Relaxed);
            Some(long.start_of(u))
        };
        let ended = spliced(&long.loops, &start_of, &mut |_| {
            looked += usize::from(asked.load(Ordering::Relaxed) == found);
            if looked > LONG / BLOCK {
                return Err(BuildError::Cancelled);
            }
            Ok(())
        });
        assert_eq!(ended, Err(BuildError::Cancelled));
        assert_eq!(asked.into_inner(), found);

        // One loop is left of many: the places of those that went into it are gone through too.
        let mut chain = Drawn::default();
        let first = chain.run(&[0, 0]);
        chain.loops.push(first);
        for k in 1..=3 * BLOCK / 2 {
            let next = chain.run(&[k, k]);
            chain.loops.push(next);
            chain.slit(&[k - 1, k], 0);
        }
        let (out, seen, asked) = looks(&chain);
        assert_eq!(out.unwrap().len(), 1);
        let end = seen.iter().rev();
        let end = end.take_while(|&&(n, at)| n == 0 && at == asked).count();
        assert!(end >= 3, "{end}");

        // Many slits at one vertex of a ring, and one from there to another ring: the slits there are
        // asked again once it is spliced in, all of them on that vertex's account.
        let mut hub = Drawn::default();
        let one = hub.run(&[0, 1, 0]);
        hub.loops.push(one);
        let two = hub.run(&[2, 3, 2]);
        hub.loops.push(two);
        hub.slit(&[0, 2], 0);
        for k in 0..LONG {
            hub.slit(&[0, 4 + k], 0);
        }
        let (out, seen, _) = looks(&hub);
        assert_eq!(out.unwrap().len(), LONG + 1);
        let many = seen.iter().position(|&(n, _)| n > LONG).unwrap();
        let after = seen[many + 1..].iter().take_while(|&&(n, _)| n == 0);
        assert!(after.count() >= LONG / BLOCK);
    }
}
