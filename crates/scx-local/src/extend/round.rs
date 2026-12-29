// Written for solidcorex. Apache-2.0.
//! The room a sheet of several faces leaves round the axis of the surface they lie on (row
//! PF11396): a ruling or a meridian turned about that axis meets the sheet's own other side
//! after less than a turn, and past it the sheet would lie on itself.
//!
//! The arcs beside the turned edge say so for a sheet of one face, for one arc then grows past
//! its own whole turn ([`ExtendRefusal::Wraps`]). Where the sheet is cut into faces round the
//! axis each arc grows by its own face's share only, so the sheet's boundary is read instead, as
//! the pin's `trim_extend::turn::room_to_a_turn` does (solidcore#38414): the faces joined to the edge's across
//! shared edges that lie on its surface, and of their edges the first met on the way out that
//! shares a length of the ruling or meridian with the turned edge. An edge turned towards it takes
//! its own turn off the way. A rest no wider than one section tolerance where the two are nearest
//! the axis is none, as for one arc ([`whole_turn`](crate::turns)).
//!
//! A ring grown round its own tube is the same with the two ways exchanged (row PF11469): a
//! parallel rolls about the tube, meets the sheet's other side after less than the tube's turn,
//! and what two parallels share is an angle about the axis.
//!
//! What two edges share is measured along the ruling or meridian itself: along the axis a band by
//! a sphere's pole, or on a flat cone, has next to no height. A length no longer than one section
//! tolerance is no contact, but a side cut into short edges is still one side: lengths along one
//! ruling that run on from each other, gone the same way by as much, are joined first, whichever
//! edges they are of, and the length and its narrowest rest are asked of the whole. Different
//! rulings stay apart, whatever stands elsewhere on the sheet. Two that end in one vertex on the
//! axis meet there at any angle, so that end is not asked; the other is, for a ball's meridian
//! narrows to both. Two that come as near the axis with no such vertex are not settled, unless they
//! leave no room somewhere else.
//!
//! The pin asks it of cylinders, and tells nothing where an edge that is no ruling stands in the
//! way (it builds). Here cones, spheres and tori are read too, and any other edge in the way is
//! enclosed piece by piece: a point of it the turned edge sweeps over is a refusal, every piece
//! past the sweep or off its length is room; what neither settles is
//! [`ExtendUnsupported::RunBackUndecided`] under [`Proofs::Prove`], and owed otherwise.

use core::cmp::Ordering;
use core::f64::consts::{PI, TAU};
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_brep::op::Owing;
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, Finished, UseGeom};
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, same_surface};

use super::{ExtendRefusal, ExtendUnsupported, Grow, Moved, Roll, SQUARE, Turn};
use crate::error::LocalError;
use crate::replace::absent;

/// The most pieces one edge is cut into: a limit on the work, past which it is not settled.
const MAX_PIECES: usize = 4096;

/// What a ruling or a meridian of the surface is.
#[derive(Clone, Copy, Debug)]
enum Along {
    /// A cylinder's ruling, this far from the axis.
    Straight(f64),
    /// A cone's: its radius at the base, and the sine and cosine of its half angle, the sine below
    /// nought where it narrows along the axis.
    Slant { rho: f64, sin: f64, cos: f64 },
    /// A sphere's meridian, of its radius.
    Meridian(f64),
    /// A torus's, round the tube: its spine and tube radii.
    Tube { spine: f64, tube: f64 },
    /// No ruling but a torus's parallel, that rolls about the tube: from `at`, round the tube, the
    /// way `out` (1 or -1) says. Its lengths are those on the outermost parallel.
    Parallel {
        spine: f64,
        tube: f64,
        at: f64,
        out: f64,
    },
}

/// How a picked edge goes over its surface.
#[derive(Clone, Copy)]
enum Motion {
    /// A ruling or a meridian about the axis.
    Turn(Turn),
    /// A torus's parallel about the tube.
    Roll(Roll),
}

impl Motion {
    fn of(m: &Moved) -> Option<Self> {
        m.turn.map(Self::Turn).or_else(|| m.roll.map(Self::Roll))
    }

    /// The angle gone.
    fn by(self) -> f64 {
        match self {
            Self::Turn(t) => t.by.abs(),
            Self::Roll(r) => r.by.abs(),
        }
    }

    /// Whether the two go to meet each other; `None` where they go about different axes. Each
    /// angle is counted about its own face's axis, and two faces of one surface may have theirs
    /// opposed.
    fn meets(self, other: Self) -> Option<bool> {
        let (a, b, by) = match (self, other) {
            (Self::Turn(a), Self::Turn(b)) => (a.axis, b.axis, a.by * b.by),
            (Self::Roll(a), Self::Roll(b)) => (a.axis, b.axis, a.by * b.by),
            _ => return None,
        };
        (a.cross(b).length() <= SQUARE).then(|| by * a.dot(b) < 0.0)
    }
}

/// The turned edge's surface, read about its axis from where the edge stood.
#[derive(Clone, Copy, Debug)]
struct Round {
    base: Point3,
    axis: Vec3,
    /// The unit directions from the axis to the edge as it stood, and square to it the way it
    /// is turned.
    from: Vec3,
    out: Vec3,
    along: Along,
    /// Where the turned edge lies: lengths along the ruling or meridian it is.
    low: f64,
    high: f64,
}

/// What stands in the way of a turned edge.
enum Way {
    /// A ruling or a meridian this far round, in `[0, 2 pi)`.
    Ruling(f64),
    /// Nothing beside the edge.
    Clear,
    /// Any other curve.
    Other,
}

impl Round {
    fn turned(s: &Surface, t: &Turn, curve: &Curve, over: Extent1d) -> Option<Self> {
        let from = t.from.normalized()?.as_vec();
        let round = t.axis.cross(from);
        let mut at = Self {
            base: t.base,
            axis: t.axis,
            from,
            out: if t.by < 0.0 { round * -1.0 } else { round },
            along: match s {
                Surface::Cylinder(k) => Along::Straight(k.radius().mm()),
                Surface::Cone(k) => {
                    // by the frame's axis, whichever way the cone's sense runs
                    let slope = k.slope_along_z();
                    let cos = 1.0 / (1.0 + slope * slope).sqrt();
                    Along::Slant {
                        rho: k.radius().mm(),
                        sin: slope * cos,
                        cos,
                    }
                }
                Surface::Sphere(k) => Along::Meridian(k.radius().mm()),
                Surface::Torus(k) => Along::Tube {
                    spine: k.major().mm(),
                    tube: k.minor().mm(),
                },
                _ => return None,
            },
            low: 0.0,
            high: 0.0,
        };
        [at.low, at.high] = at.lies(curve, over);
        Some(at)
    }

    /// `s`, a torus, read from its parallel `curve` over `over` that rolls by `by`.
    fn rolled(s: &Surface, by: f64, curve: &Curve, over: Extent1d) -> Option<Self> {
        let Surface::Torus(k) = s else { return None };
        let (f, spine, tube) = (k.frame(), k.major().mm(), k.minor().mm());
        let mut at = Self {
            base: f.origin(),
            axis: f.z().as_vec(),
            from: f.x().as_vec(),
            out: f.y().as_vec(),
            along: Along::Tube { spine, tube },
            low: 0.0,
            high: 0.0,
        };
        let stood = at.place(curve.point(over.mid())) / tube;
        at.along = Along::Parallel {
            spine,
            tube,
            at: stood,
            out: by.signum(),
        };
        [at.low, at.high] = at.lies(curve, over);
        Some(at)
    }

    /// How far `p` is from what the edge goes about: the axis, or the middle of the tube.
    fn arm(&self, p: Point3) -> f64 {
        let rho = self.radial(p).length();
        match self.along {
            Along::Parallel { spine, .. } => {
                let (h, x) = ((p - self.base).dot(self.axis), rho - spine);
                (h * h + x * x).sqrt()
            }
            _ => rho,
        }
    }

    /// Whether the edge rolls about the tube.
    fn rolls(&self) -> bool {
        matches!(self.along, Along::Parallel { .. })
    }

    fn radial(&self, p: Point3) -> Vec3 {
        let rel = p - self.base;
        rel - self.axis * rel.dot(self.axis)
    }

    /// Where `p` lies along its ruling or meridian, a length.
    fn place(&self, p: Point3) -> f64 {
        let (h, rho) = ((p - self.base).dot(self.axis), self.radial(p).length());
        match self.along {
            Along::Straight(_) => h,
            Along::Slant { sin, cos, .. } => h * cos + rho * sin,
            Along::Meridian(r) => r * fmath::atan2(h, rho),
            Along::Tube { spine, tube } => tube * fmath::atan2(h, rho - spine),
            Along::Parallel { spine, tube, .. } => {
                let r = self.radial(p);
                (spine + tube) * fmath::atan2(r.dot(self.out), r.dot(self.from))
            }
        }
    }

    /// At most how far the places of points within `ball` of `c` are from `c`'s; `None` where
    /// they may be anywhere.
    fn spread(&self, c: Point3, ball: f64) -> Option<f64> {
        let (h, rho) = ((c - self.base).dot(self.axis), self.radial(c).length());
        // the angle a ball takes up seen from the centre of the meridian's circle
        let (r, off) = match self.along {
            Along::Straight(_) | Along::Slant { .. } => return Some(ball),
            Along::Meridian(r) => (r, (h * h + rho * rho).sqrt()),
            Along::Tube { spine, tube } => {
                let x = rho - spine;
                (tube, (h * h + x * x).sqrt())
            }
            Along::Parallel { spine, tube, .. } => (spine + tube, rho),
        };
        (ball < off).then(|| r * fmath::asin(ball / off) * (1.0 + 1e-12))
    }

    /// The least and the greatest radius of the surface over the places `[lo, hi]`.
    fn radii(&self, lo: f64, hi: f64) -> [f64; 2] {
        let of = |s: f64| match self.along {
            Along::Straight(r) => r,
            Along::Slant { rho, sin, cos } => rho * cos * cos + s * sin,
            Along::Meridian(r) => r * fmath::cos(s / r),
            Along::Tube { spine, tube } => spine + tube * fmath::cos(s / tube),
            Along::Parallel { tube, .. } => tube,
        };
        let (a, b) = (of(lo), of(hi));
        let [mut least, mut most] = [a.min(b), a.max(b)];
        // the circles' own extremes inside: the equator, the tube's outside and inside
        let holds = |at: f64, turn: f64| {
            let k = ((lo - at) / turn).ceil();
            at + k * turn <= hi
        };
        match self.along {
            Along::Straight(_) | Along::Slant { .. } | Along::Parallel { .. } => {}
            Along::Meridian(r) => {
                if lo <= 0.0 && hi >= 0.0 {
                    most = r;
                }
            }
            Along::Tube { spine, tube } => {
                if holds(0.0, TAU * tube) {
                    most = spine + tube;
                }
                if holds(PI * tube, TAU * tube) {
                    least = spine - tube;
                }
            }
        }
        [least, most]
    }

    /// How far round `p` lies on the way out, in `[0, 2 pi)`.
    fn way(&self, p: Point3) -> f64 {
        let r = self.radial(p);
        let turned = if let Along::Parallel { spine, at, out, .. } = self.along {
            let w = fmath::atan2((p - self.base).dot(self.axis), r.length() - spine);
            out * (w - at) % TAU
        } else {
            fmath::atan2(r.dot(self.out), r.dot(self.from))
        };
        if turned < 0.0 { turned + TAU } else { turned }
    }

    /// Where a ruling or a meridian lies.
    fn lies(&self, curve: &Curve, over: Extent1d) -> [f64; 2] {
        let scale = match self.along {
            Along::Tube { tube, .. } => Some(tube),
            Along::Parallel { spine, tube, .. } => Some(spine + tube),
            _ => None,
        };
        if let (Some(scale), Curve::Circle(_)) = (scale, curve) {
            // its parameter's step is the angle round the tube, or about the axis
            let (mid, half) = (
                self.place(curve.point(over.mid())),
                0.5 * scale * over.length(),
            );
            return [mid - half, mid + half];
        }
        let [a, b] = [over.min(), over.max()].map(|t| self.place(curve.point(t)));
        [a.min(b), a.max(b)]
    }

    /// The length of a whole turn, after which a place comes again: of the tube or, for a
    /// parallel, about the axis; `None` elsewhere.
    fn whole(&self) -> Option<f64> {
        match self.along {
            Along::Tube { tube, .. } => Some(TAU * tube),
            Along::Parallel { spine, tube, .. } => Some(TAU * (spine + tube)),
            _ => None,
        }
    }

    /// The whole turns of the tube that bring one place beside another; none elsewhere.
    fn turns(&self) -> impl Iterator<Item = f64> + use<> {
        let whole = self.whole();
        core::iter::once(0.0).chain(whole.into_iter().flat_map(|w| [-w, w]))
    }

    /// The lengths `[lo, hi]` and `[low, high]` have in common.
    fn common(
        &self,
        [lo, hi]: [f64; 2],
        [low, high]: [f64; 2],
    ) -> impl Iterator<Item = [f64; 2]> + use<> {
        self.turns()
            .map(move |by| [(lo + by).max(low), (hi + by).min(high)])
            .filter(|[a, b]| b > a)
    }

    /// Which ends of `span`, shared by two edges that end in a vertex at `p` on the axis, that
    /// vertex stands at, to `gap`: both of a whole turn of the tube, and neither where what they
    /// share ends short of it, for a tube's edges may come to the vertex from its two sides.
    fn ends_at(&self, p: Point3, span: [f64; 2], gap: f64) -> [bool; 2] {
        let at = self.place(p);
        span.map(|x| self.turns().any(|t| (at + t - x).abs() <= gap))
    }

    /// Whether every place within `by` of `at` is off the turned edge, or within `near` of its
    /// ends.
    fn off(&self, at: f64, by: f64, near: f64) -> bool {
        self.turns()
            .all(|t| at + t + by <= self.low + near || at + t - by >= self.high - near)
    }

    /// `curve` over `over`, an edge on the same surface, in the way of the turned edge.
    fn meets(&self, curve: &Curve, over: Extent1d, tol: f64) -> Way {
        if let Along::Parallel { tube, .. } = self.along {
            return self.rolls_to(curve, over, tube, tol);
        }
        let straight = match curve {
            Curve::Line(_) => true,
            Curve::Circle(c) => {
                let z = c.frame().z().as_vec();
                if z.cross(self.axis).length() <= SQUARE {
                    // A parallel: the edges at its ends are in the way before it is.
                    return Way::Clear;
                }
                z.dot(self.axis).abs() <= SQUARE
                    && (c.frame().origin() - self.base).dot(z).abs() <= tol
            }
            _ => false,
        };
        let at = [over.min(), over.mid(), over.max()].map(|t| curve.point(t));
        let radii = at.map(|p| self.radial(p).length());
        let far = at
            .into_iter()
            .zip(radii)
            .fold((at[1], radii[1]), |m, x| if x.1 > m.1 { x } else { m });
        // One across the axis stands on two sides of it.
        let side = self.radial(far.0);
        if !straight || at.iter().any(|p| self.radial(*p).dot(side) < -tol * far.1) {
            return Way::Other;
        }
        Way::Ruling(self.way(far.0))
    }

    /// [`Round::meets`] for a parallel that rolls about the tube, of radius `tube`.
    fn rolls_to(&self, curve: &Curve, over: Extent1d, tube: f64, tol: f64) -> Way {
        let Curve::Circle(c) = curve else {
            return Way::Other;
        };
        let (z, off) = (c.frame().z().as_vec(), c.frame().origin() - self.base);
        if z.dot(self.axis).abs() <= SQUARE && (c.radius().mm() - tube).abs() <= tol {
            // A meridian: the edges at its ends are in the way before it is.
            return Way::Clear;
        }
        let aside = (off - self.axis * off.dot(self.axis)).length();
        if z.cross(self.axis).length() > SQUARE || aside > tol {
            return Way::Other;
        }
        Way::Ruling(self.way(curve.point(over.mid())))
    }

    /// Whether the edge turned by `by` sweeps over a point of `curve`; `None` where it is not
    /// settled.
    fn sweeps(
        &self,
        curve: &Curve,
        over: Extent1d,
        by: f64,
        tol: f64,
        mut charge: impl FnMut() -> Result<(), LocalError>,
    ) -> Result<Option<bool>, LocalError> {
        // so far from the edge's ends is beside it, less on an edge as short as that
        let near = tol.min(0.25 * (self.high - self.low));
        let mut parts = vec![(over.min(), over.max())];
        for _ in 0..MAX_PIECES {
            let Some((a, b)) = parts.pop() else {
                return Ok(Some(false));
            };
            charge()?;
            let box_ = curve.enclose_over(a, b);
            let c = Point3::new(box_.x.mid(), box_.y.mid(), box_.z.mid());
            // a ball about the box, a little over it for the rounding
            let ball = Vec3::from([box_.x, box_.y, box_.z].map(|i| i.hi - i.lo)).length()
                * (0.5 + 1e-12)
                + 1e-12 * (1.0 + (c - self.base).length());
            let arm = self.arm(c);
            if let Some(by) = self.spread(c, ball)
                && self.off(self.place(c), by, near)
            {
                continue;
            }
            if arm > ball {
                let (way, wide) = (self.way(c), fmath::asin(ball / arm));
                if way - wide > by + tol / (arm - ball) && way + wide < TAU {
                    continue;
                }
            }
            let m = 0.5 * (a + b);
            let p = curve.point(m);
            if self.arm(p) > tol && self.way(p) <= by && !self.off(self.place(p), 0.0, near) {
                return Ok(Some(true));
            }
            if ball <= near || !(a < m && m < b) {
                return Ok(None);
            }
            parts.push((m, b));
            parts.push((a, m));
        }
        Ok(parts.is_empty().then_some(false))
    }
}

/// One step of a walk: the stop asked, `work` paid.
fn step(work: u64, budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(budget.charge(work).map_err(CurveError::Exhausted)?)
}

/// What enclosing a part of `curve` costs: a net's points, each its degree and one times.
fn enclosing(curve: &Curve) -> u64 {
    match curve {
        Curve::Nurbs(n) => u64::try_from(n.points().len() * (n.degree() + 1)).unwrap_or(u64::MAX),
        _ => 1,
    }
}

fn units(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

/// Pays for a read of the box of `face`, before it is asked: a unit a use, for the records on its
/// outline are read each time, and one a point of a net behind it. A guard on reading outlines
/// over and over; no price for a boundary never read before, nor for a procedural definition.
fn pay_box(face: Face<'_, Finished>, budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    step(
        match face.surface() {
            Surface::Nurbs(n) => units(n.points().points().len()),
            _ => 1,
        },
        budget,
        stop,
    )?;
    for l in &face.record().loops {
        step(units(l.uses.len()).saturating_add(1), budget, stop)?;
        for u in &l.uses {
            if let UseGeom::Pcurve {
                curve: Curve2::Nurbs(n),
                ..
            } = &u.geom
            {
                step(units(n.points().len()), budget, stop)?;
            }
        }
    }
    Ok(())
}

/// What a turned edge has in common with a ruling or a meridian of its sheet.
#[derive(Clone, Copy, Debug)]
struct Contact {
    /// The turned edge.
    edge: EdgeId,
    /// The length they share.
    span: [f64; 2],
    /// Where the two stand, angles about the axis, or round the tube, from one place for the whole sheet.
    at: [f64; 2],
    /// How far round the second is from the first, in `[0, 2 pi)`, the way the first is turned.
    way: f64,
    /// How far the two go to meet each other.
    gone: f64,
    /// Whether both end in one vertex on the axis at the length's low end, and at its high end.
    apex: [bool; 2],
}

impl Contact {
    /// Its angles, each with whether it is one round the axis, where a whole turn is none.
    fn angles(&self) -> [(f64, bool); 4] {
        let [one, two] = self.at;
        [
            (one, true),
            (two, true),
            (self.way, true),
            (self.gone, false),
        ]
    }
}

/// What the contacts of a sheet say of the room round it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Room {
    /// Every edge has room.
    Left,
    /// This edge, or this and others, has none.
    Blocked(EdgeId),
    /// For this edge it is not settled.
    Open(EdgeId),
}

/// All contacts of the edges turned over one sheet.
struct Contacts {
    /// The first of the sheets read that has their faces.
    sheet: usize,
    /// Reads every length and angle of the sheet the same, whichever face an edge is of.
    home: Round,
    all: Vec<Contact>,
}

/// Which of `angles`, each with the radius it is seen at, may be the same: a number for each, and
/// two no more than `gap` apart at the larger radius have one number. Others may share it too.
/// `round`: angles in `[0, 2 pi)`, the last beside the first.
fn alike(angles: impl Iterator<Item = (f64, f64)>, gap: f64, round: bool) -> Vec<usize> {
    // each as wide as what may be the same as it: two that are the same overlap
    let mut sorted: Vec<([f64; 2], usize)> = angles
        .enumerate()
        .map(|(k, (a, r))| {
            let wide = if r * TAU > gap {
                (1.0 + 1e-9) * gap / r
            } else {
                TAU
            };
            ([a - wide, a + wide], k)
        })
        .collect();
    sorted.sort_by(|x, y| x.0[0].total_cmp(&y.0[0]));
    let mut out = vec![0; sorted.len()];
    let (mut label, mut reach) = (0, 0.0_f64);
    let mut starts: Vec<f64> = Vec::new();
    for &([a, b], k) in &sorted {
        if starts.is_empty() || a > reach {
            label = starts.len();
            starts.push(a);
            reach = b;
        }
        reach = reach.max(b);
        if let Some(x) = out.get_mut(k) {
            *x = label;
        }
    }
    if round {
        let over = starts.iter().filter(|&&a| a + TAU <= reach).count();
        for x in &mut out {
            if *x < over || (over > 0 && *x == label) {
                *x = 0;
            }
        }
    }
    out
}

impl Contacts {
    /// Whether a turned edge is left no more than `tol` of room by a ruling it shares more than
    /// `tol` with. Lengths no more than `gap` apart, of rulings no further apart than that and gone
    /// as much, are one.
    fn room(
        &self,
        tol: f64,
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Room, LocalError> {
        let n = units(self.all.len());
        step(n.saturating_mul(4), budget, stop)?;
        // Only candidates: a chain of angles somewhere else on the sheet may link two rulings.
        let labels = |of: fn(&Contact) -> f64, round: bool| {
            let seen = |c: &Contact| (of(c), self.home.radii(c.span[0], c.span[1])[1]);
            alike(self.all.iter().map(seen), gap, round)
        };
        let [one, two] = [labels(|c| c.at[0], true), labels(|c| c.at[1], true)];
        let [way, gone] = [labels(|c| c.way, true), labels(|c| c.gone, false)];
        let mut sides: BTreeMap<[usize; 4], Vec<Contact>> = BTreeMap::new();
        for ((((c, a), b), w), g) in self.all.iter().zip(one).zip(two).zip(way).zip(gone) {
            sides.entry([a, b, w, g]).or_default().push(*c);
        }
        let (mut none, mut open): (Option<EdgeId>, Option<EdgeId>) = (None, None);
        let least = |was: Option<EdgeId>, e: EdgeId| Some(was.map_or(e, |w| w.min(e)));
        for mut side in sides.into_values() {
            step(units(side.len()), budget, stop)?;
            // Over the place where a whole turn comes round again too: three turns, and of the runs
            // those of the middle one, for one of the outer two may be cut where the copies end.
            let mut middle = [f64::NEG_INFINITY, f64::INFINITY];
            if let Some(whole) = self.home.whole() {
                middle = [whole, 2.0 * whole];
                for c in &mut side {
                    let by = (c.span[0] / whole).floor() * whole;
                    c.span = c.span.map(|x| x - by);
                }
                let turn = side.clone();
                for k in [whole, 2.0 * whole] {
                    side.extend(turn.iter().map(|c| Contact {
                        span: c.span.map(|x| x + k),
                        ..*c
                    }));
                }
            }
            side.sort_by(|x, y| x.span[0].total_cmp(&y.span[0]).then(x.edge.cmp(&y.edge)));
            for run in self.runs(&side, gap, budget, stop)? {
                if !run
                    .iter()
                    .any(|c| c.span[0] >= middle[0] && c.span[0] < middle[1])
                {
                    continue;
                }
                match self.asked(&run, [tol, gap], budget, stop)? {
                    Room::Left => {}
                    Room::Blocked(e) => none = least(none, e),
                    Room::Open(e) => open = least(open, e),
                }
            }
        }
        Ok(none.map_or_else(|| open.map_or(Room::Left, Room::Open), Room::Blocked))
    }

    /// `side`, ascending by where each begins, parted into lengths that run on from each other:
    /// each linked to one it touches that is of the same rulings, gone as much.
    fn runs(
        &self,
        side: &[Contact],
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Vec<Contact>>, LocalError> {
        let mut sets: Vec<usize> = (0..side.len()).collect();
        let mut near: Vec<(usize, &Contact)> = Vec::new();
        for (k, c) in side.iter().enumerate() {
            step(units(near.len()).saturating_add(1), budget, stop)?;
            near.retain(|(_, x)| c.span[0] <= x.span[1] + gap);
            for (j, x) in &near {
                if Run::of(&self.home, x).takes(&self.home, c, gap) {
                    union_find::join(&mut sets, *j, k);
                }
            }
            near.push((k, c));
        }
        let mut out: BTreeMap<usize, Vec<Contact>> = BTreeMap::new();
        for (k, c) in side.iter().enumerate() {
            let set = union_find::root(&mut sets, k);
            out.entry(set).or_default().push(*c);
        }
        Ok(out.into_values().collect())
    }

    /// What room `all`, one of [`Contacts::runs`], leaves. Where each is the same as the next but
    /// the ends are not, nothing says which ruling it is: it has room if all of it together does,
    /// and none if some of it that is one ruling has none.
    fn asked(
        &self,
        all: &[Contact],
        [tol, gap]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Room, LocalError> {
        let home = &self.home;
        let Some((first, rest)) = all.split_first() else {
            return Ok(Room::Left);
        };
        let (mut run, mut one) = (Run::of(home, first), true);
        for c in rest {
            one &= run.takes(home, c, gap);
            run.add(home, c);
        }
        if one {
            return Ok(run.room(home, tol, gap));
        }
        (run.apex, run.pole) = ([false; 2], false);
        if run.room(home, tol, gap) == Room::Left {
            return Ok(Room::Left);
        }
        for (k, c) in all.iter().enumerate() {
            step(units(all.len()), budget, stop)?;
            // as far as it goes on from this one, on either side
            let mut some = Run::of(home, c);
            let (before, after) = (all.iter().take(k).rev(), all.iter().skip(k + 1));
            for x in after.chain(before) {
                let touches = x.span[0] <= some.span[1] + gap && some.span[0] <= x.span[1] + gap;
                if touches && some.takes(home, x, gap) {
                    some.add(home, x);
                }
            }
            let room = some.room(home, tol, gap);
            if matches!(room, Room::Blocked(_)) {
                return Ok(room);
            }
        }
        Ok(Room::Open(run.edge))
    }
}

/// Contacts that run on from each other.
struct Run {
    /// The least of their turned edges.
    edge: EdgeId,
    span: [f64; 2],
    /// The length shared, without the gaps.
    covered: f64,
    first: Contact,
    /// How far each angle goes below and above the first one's, and the greatest radius they are
    /// seen at.
    off: [[f64; 2]; 4],
    far: f64,
    /// The least and the greatest way round, and the furthest gone.
    way: [f64; 2],
    gone: f64,
    /// [`Contact::apex`] of those that reach furthest at each end.
    apex: [bool; 2],
    /// Whether any has one: a tube has one place on the axis at most, and a run may go on over it.
    pole: bool,
}

impl Run {
    fn of(home: &Round, c: &Contact) -> Self {
        Self {
            edge: c.edge,
            span: c.span,
            covered: c.span[1] - c.span[0],
            first: *c,
            off: [[0.0; 2]; 4],
            far: home.radii(c.span[0], c.span[1])[1],
            way: [c.way; 2],
            gone: c.gone,
            apex: c.apex,
            pole: c.apex.contains(&true),
        }
    }

    /// [`Run::off`] and [`Run::far`] with `c`.
    fn with(&self, home: &Round, c: &Contact) -> ([[f64; 2]; 4], f64) {
        let mut off = self.off;
        let angles = self.first.angles().into_iter().zip(c.angles());
        for (off, ((a, round), (b, _))) in off.iter_mut().zip(angles) {
            let mut d = b - a;
            if round && d.abs() > PI {
                d -= TAU.copysign(d);
            }
            *off = [off[0].min(d), off[1].max(d)];
        }
        (off, self.far.max(home.radii(c.span[0], c.span[1])[1]))
    }

    /// Whether `c` is of the same rulings and gone as much as every one of the run, to `gap`.
    fn takes(&self, home: &Round, c: &Contact, gap: f64) -> bool {
        let (off, far) = self.with(home, c);
        off.into_iter().all(|[a, b]| (b - a) * far <= gap)
    }

    /// Adds `c`, which touches the run.
    fn add(&mut self, home: &Round, c: &Contact) {
        (self.off, self.far) = self.with(home, c);
        let ([a, b], [lo, hi]) = (c.span, self.span);
        let further = [a.total_cmp(&lo), hi.total_cmp(&b)];
        for ((mine, theirs), further) in self.apex.iter_mut().zip(c.apex).zip(further) {
            *mine = match further {
                Ordering::Less => theirs,
                Ordering::Equal => *mine && theirs,
                Ordering::Greater => *mine,
            };
        }
        self.pole |= c.apex.contains(&true);
        self.covered += (lo.min(b) - a).max(0.0) + (b - hi.max(a)).max(0.0);
        self.span = [lo.min(a), hi.max(b)];
        self.edge = self.edge.min(c.edge);
        self.way = [self.way[0].min(c.way), self.way[1].max(c.way)];
        self.gone = self.gone.max(c.gone);
    }

    /// Whether it is a contact and leaves no room where it is nearest the axis: at either end, and
    /// between them on a tube's inside. An end in a vertex the edges share there is not asked.
    fn room(&self, home: &Round, tol: f64, gap: f64) -> Room {
        let [least, most] = home.radii(self.span[0], self.span[1]).map(|r| r.max(0.0));
        let blocks = |rho: f64| {
            // one a hair short of a whole turn stands where the edge does
            let way = if (TAU - self.way[1]) * rho <= tol {
                0.0
            } else {
                self.way[0]
            };
            (way - self.gone) * rho <= tol
        };
        if self.covered <= tol {
            return Room::Left;
        }
        if blocks(most) {
            return Room::Blocked(self.edge);
        }
        let [low, high] = self.span.map(|x| home.radii(x, x)[0].max(0.0));
        let [first, last] = self.apex;
        // one that runs on into itself after a whole turn has no ends
        let closed = home
            .whole()
            .is_some_and(|w| self.span[1] - self.span[0] > w + gap);
        let mut room = Room::Left;
        for (rho, shared) in [
            (low, first || closed),
            (high, last || closed),
            (least, self.pole),
        ] {
            if shared || !blocks(rho) {
                continue;
            }
            if rho > gap {
                return Room::Blocked(self.edge);
            }
            // on the axis, or as good as: whether they meet there no vertex says
            room = Room::Open(self.edge);
        }
        room
    }
}

/// The faces on one surface joined across the edges they share.
struct Joined {
    faces: BTreeSet<FaceId>,
    /// Their edges, ascending.
    edges: Vec<EdgeId>,
}

/// The faces of `body` on the surface of `f` joined to it across the edges they share.
fn joined(body: &Brep, f: FaceId, budget: &mut Budget, stop: &Stop) -> Result<Joined, LocalError> {
    let first = body.face(f).ok_or_else(|| absent(f.into()))?;
    // the first face's box, once for the sheet, where a surface isn't the very same
    let mut around: Option<Option<Extent3d>> = None;
    // every face asked, with whether it is on the surface
    let mut asked: BTreeMap<FaceId, bool> = BTreeMap::from([(f, true)]);
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    let mut queue = vec![f];
    while let Some(g) = queue.pop() {
        let g = body.face(g).ok_or_else(|| absent(g.into()))?;
        for u in g.uses() {
            step(1, budget, stop)?;
            let e = u.record().edge;
            if !edges.insert(e) {
                continue;
            }
            let e = body.edge(e).ok_or_else(|| absent(e.into()))?;
            for h in e.fins().map(|x| x.face) {
                step(1, budget, stop)?;
                if asked.contains_key(&h) {
                    continue;
                }
                let other = body.face(h).ok_or_else(|| absent(h.into()))?;
                let same = if first.surface() == other.surface() {
                    true
                } else {
                    let around = if let Some(bx) = around {
                        bx
                    } else {
                        pay_box(first, budget, stop)?;
                        *around.insert(first.bounding_box())
                    };
                    pay_box(other, budget, stop)?;
                    matches!(
                        (around, other.bounding_box()),
                        (Some(a), Some(b)) if same_surface(
                            first.surface(),
                            other.surface(),
                            &a.union(b),
                            body.resolution(),
                        )
                    )
                };
                asked.insert(h, same);
                if same {
                    queue.push(h);
                }
            }
        }
    }
    Ok(Joined {
        faces: asked
            .into_iter()
            .filter_map(|(f, on)| on.then_some(f))
            .collect(),
        edges: edges.into_iter().collect(),
    })
}

impl Grow<'_, '_> {
    /// Refuses a turned or rolled edge of `moved` that would sweep over its own sheet (see the
    /// [module](self)). A sheet of one face on the surface is left to the arcs beside the edge
    /// and to its loops' own check.
    pub(super) fn room_round(
        &mut self,
        moved: &BTreeMap<EdgeId, Moved>,
        proofs: Proofs,
    ) -> Result<(), LocalError> {
        let (body, tol) = (self.work.body, self.work.tol);
        // Read once for all the edges turned on it: the same face, or one of its own on the
        // very same surface, for "the same" within a tolerance is not passed on.
        let mut read: Vec<(FaceId, Joined)> = Vec::new();
        let mut contacts: Vec<Contacts> = Vec::new();
        let gap = body.resolution().zone().mm();
        // The faces something not settled stands in the way of, said if nothing refuses.
        let mut open: Vec<FaceId> = Vec::new();
        for (&e, m) in moved {
            let (budget, stop) = (&mut *self.work.budget, self.work.stop);
            step(1, budget, stop)?;
            let Some(goes) = Motion::of(m) else { continue };
            let surface = |f: FaceId| body.face(f).map(Face::surface);
            let (mut known, mut home) = (None, None);
            for (k, (f, sheet)) in read.iter().enumerate() {
                step(1, budget, stop)?;
                if sheet.faces.contains(&m.face) {
                    home.get_or_insert(k);
                    if surface(*f) == surface(m.face) {
                        known = Some(k);
                        break;
                    }
                }
            }
            let known = if let Some(k) = known {
                k
            } else {
                read.push((m.face, joined(body, m.face, budget, stop)?));
                read.len() - 1
            };
            let Some((_, sheet)) = read.get(known) else {
                continue;
            };
            if sheet.faces.len() < 2 {
                continue;
            }
            let own = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, interval } = own.shape() else {
                continue;
            };
            let s = self.work.surface_of(m.face)?;
            let round = match goes {
                Motion::Turn(turn) => Round::turned(s, &turn, curve, *interval),
                Motion::Roll(roll) => Round::rolled(s, roll.by, curve, *interval),
            }
            .ok_or(ExtendUnsupported::Curve(e))?;
            let home = home.unwrap_or(known);
            let mut held = None;
            for (k, c) in contacts.iter().enumerate() {
                step(1, &mut *self.work.budget, self.work.stop)?;
                // on a ball two faces may be read about different axes, and lengths along edges
                // that turn and along those that roll are not of one kind
                if c.sheet == home
                    && c.home.rolls() == round.rolls()
                    && c.home.axis.cross(round.axis).length() <= SQUARE
                {
                    held = Some(k);
                    break;
                }
            }
            let held = held.unwrap_or(contacts.len());
            if held == contacts.len() {
                contacts.push(Contacts {
                    sheet: home,
                    home: round,
                    all: Vec::new(),
                });
            }
            let Some(contacts) = contacts.get_mut(held) else {
                continue;
            };
            let home = contacts.home;
            let mine = home.lies(curve, *interval);
            let stood = home.way(curve.point(interval.mid()));
            for &n in &sheet.edges {
                step(1, &mut *self.work.budget, self.work.stop)?;
                if n == e {
                    continue;
                }
                let edge = body.edge(n).ok_or_else(|| absent(n.into()))?;
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let beside = own.ends().iter().any(|v| edge.ends().contains(v));
                match round.meets(curve, *interval, tol) {
                    Way::Clear => {}
                    Way::Ruling(way) => {
                        // One turned the other way comes to meet this one.
                        let theirs = match moved
                            .get(&n)
                            .map(|m| Motion::of(m).map(|t| (t, goes.meets(t))))
                        {
                            None | Some(Some((_, Some(false)))) => 0.0,
                            Some(Some((t, Some(true)))) => t.by(),
                            // on a ball read about another axis: how near it comes isn't known
                            Some(_) => {
                                open.push(m.face);
                                0.0
                            }
                        };
                        let gone = theirs + goes.by();
                        let at = [stood, home.way(curve.point(interval.mid()))];
                        let poles = own.ends().map(|v| {
                            let p = body.vertex(v)?.point();
                            (edge.ends().contains(&v) && home.radial(p).length() <= gap)
                                .then_some(p)
                        });
                        for span in home.common(home.lies(curve, *interval), mine) {
                            // the next edge of the same side only touches this one
                            let rho = home.radii(span[0], span[1])[1];
                            if beside && span[1] - span[0] <= tol && way.min(TAU - way) * rho <= tol
                            {
                                continue;
                            }
                            let mut apex = [false; 2];
                            for p in poles.iter().flatten() {
                                let [a, b] = home.ends_at(*p, span, gap);
                                apex = [apex[0] || a, apex[1] || b];
                            }
                            contacts.all.push(Contact {
                                edge: e,
                                span,
                                at,
                                way,
                                gone,
                                apex,
                            });
                        }
                    }
                    // the turned edge's own neighbour runs on to it
                    Way::Other if beside => {}
                    Way::Other => {
                        let (budget, stop) = (&mut *self.work.budget, self.work.stop);
                        let work = enclosing(curve);
                        let swept = round.sweeps(curve, *interval, goes.by(), tol, || {
                            step(work, budget, stop)
                        })?;
                        match swept {
                            Some(true) => return Err(ExtendRefusal::Wraps(e).into()),
                            Some(false) => {}
                            None => open.push(m.face),
                        }
                    }
                }
            }
        }
        for c in &contacts {
            match c.room(tol, gap, &mut *self.work.budget, self.work.stop)? {
                Room::Left => {}
                Room::Blocked(e) => return Err(ExtendRefusal::Wraps(e).into()),
                Room::Open(e) => open.extend(moved.get(&e).map(|m| m.face)),
            }
        }
        for f in open {
            self.unsettled(f, proofs)?;
        }
        Ok(())
    }

    /// What stands in the way of an edge of `face` is not settled: refused where it is to be
    /// proved, owed otherwise.
    fn unsettled(&mut self, face: FaceId, proofs: Proofs) -> Result<(), LocalError> {
        if proofs == Proofs::Prove {
            return Err(ExtendUnsupported::RunBackUndecided(face).into());
        }
        self.owed.push(Owing {
            owed: Owed::RunsBack,
            at: Some(face.into()),
            basis: Basis::Sampled {
                owed: Owed::RunsBack,
            },
        });
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_curve::Line;
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::Affine;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_surface::Cone;

    fn round(along: Along) -> Round {
        Round {
            base: Point3::ORIGIN,
            axis: Vec3::new(0.0, 0.0, 1.0),
            from: Vec3::new(1.0, 0.0, 0.0),
            out: Vec3::new(0.0, 1.0, 0.0),
            along,
            low: 0.0,
            high: 0.0,
        }
    }

    /// The least and the greatest radius over a length of a ring's tube of 10 and 2 and of a ball
    /// of 10: at the ends, or at the inside, the outside or the equator where one is between.
    #[test]
    fn the_radii_are_over_all_that_is_shared() {
        let ring = round(Along::Tube {
            spine: 10.0,
            tube: 2.0,
        });
        let near = |got: [f64; 2], want: [f64; 2]| {
            let off = (got[0] - want[0]).abs().max((got[1] - want[1]).abs());
            assert!(off < 1e-12, "{got:?} {want:?}");
        };
        let at = |a: f64| 2.0 * a * PI;
        near(ring.radii(at(0.0), at(4.0 / 3.0)), [8.0, 12.0]);
        near(
            ring.radii(at(0.5), at(0.75)),
            [10.0 + 2.0 * fmath::cos(0.75 * PI), 10.0],
        );
        near(
            ring.radii(at(-1.25), at(-0.75)),
            [8.0, 10.0 + 2.0 * fmath::cos(0.75 * PI)],
        );
        near(ring.radii(at(1.5), at(2.5)), [10.0, 12.0]);
        let ball = round(Along::Meridian(10.0));
        near(ball.radii(-5.0, 2.0), [10.0 * fmath::cos(0.5), 10.0]);
    }

    /// Over the tube's cut both parts shared count, the inside in the far one too.
    #[test]
    fn a_length_over_the_tubes_cut_is_shared_twice() {
        let mut ring = round(Along::Tube {
            spine: 10.0,
            tube: 2.0,
        });
        let at = |a: f64| 2.0 * a * PI;
        [ring.low, ring.high] = [at(0.1), at(1.9)];
        // from 1.8 on over the cut to 2.2: 1.8 to 1.9 and 0.1 to 0.2
        let mine = [ring.low, ring.high];
        let mut got: Vec<[f64; 2]> = ring.common([at(1.8), at(2.2)], mine).collect();
        got.sort_by(|a, b| a[0].total_cmp(&b[0]));
        assert_eq!(got.len(), 2);
        for (got, want) in got.iter().zip([[0.1, 0.2], [1.8, 1.9]]) {
            let off = (got[0] - at(want[0]))
                .abs()
                .max((got[1] - at(want[1])).abs());
            assert!(off < 1e-12, "{got:?}");
        }
        let [rho, _] = ring.radii(got[0][0], got[0][1]);
        assert!((rho - (10.0 + 2.0 * fmath::cos(0.2 * PI))).abs() < 1e-12);
        assert_eq!(ring.common([at(1.95), at(2.05)], mine).count(), 0);
    }

    /// Angles a rounding apart are one, over the place where a turn ends as well; those further
    /// apart than the gap at their radius are not.
    #[test]
    fn angles_are_alike_over_the_end_of_a_turn() {
        let of = |angles: &[f64], r: f64, round: bool| {
            alike(angles.iter().map(|&a| (a, r)), 1e-5, round)
        };
        let angles = [TAU - 1e-9, 1.0, 1e-9, 1.0 + 1e-9, 1.0 + 1e-4];
        assert_eq!(of(&angles, 1.0, true), [0, 1, 0, 1, 2]);
        assert_eq!(of(&angles, 1.0, false), [3, 1, 0, 1, 2]);
        assert_eq!(of(&angles, 0.01, true), [0, 1, 0, 1, 1]);
        assert!(of(&[], 1.0, true).is_empty());
    }

    fn room(home: Round, all: &[Contact]) -> Room {
        let c = Contacts {
            sheet: 0,
            home,
            all: all.to_vec(),
        };
        c.room(2e-5, 1e-5, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    }

    fn blocked(home: Round, all: &[Contact]) -> bool {
        let room = room(home, all);
        assert!(!matches!(room, Room::Open(_)));
        room != Room::Left
    }

    /// The far ruling opposite the turned edge, `left` to go, over `spans`, ascending: `apex`,
    /// whether the two share a vertex on the axis at the low end of them all and at the high one.
    fn opposite(left: f64, apex: [bool; 2], spans: &[[f64; 2]]) -> Vec<Contact> {
        let contact = |(i, &span): (u32, &[f64; 2])| Contact {
            edge: EdgeId::from_raw(i),
            span,
            at: [0.0, PI],
            way: PI,
            gone: PI - left,
            apex: [
                apex[0] && i == 0,
                apex[1] && units(spans.len()) == u64::from(i) + 1,
            ],
        };
        (0..).zip(spans).map(contact).collect()
    }

    /// More of a side never makes room: a cone 1.9e-5 wide at its narrow end, which is no apex, with
    /// 0.8 rad to go leaves 1.52e-5 there, the first 3e-5 of the ruling alone, with the rest and
    /// whole; so does a ball's meridian as near the pole. With 1.2 rad all three have room. Two that
    /// end in one vertex on the axis are asked where they are widest; 5e-6 off it with no such
    /// vertex they are open, but for a rest that is none at the wide end either.
    #[test]
    fn a_small_radius_is_no_apex() {
        let sin = 0.1;
        let cos = (1.0_f64 - sin * sin).sqrt();
        let cone = |least: f64| {
            // place 0 at the least radius
            round(Along::Slant {
                rho: least / (cos * cos),
                sin,
                cos,
            })
        };
        let ball = |least: f64| {
            let low = -10.0 * fmath::acos(least / 10.0);
            (round(Along::Meridian(10.0)), low)
        };
        for least in [1.9e-5, 5e-6, 0.0] {
            let (ball, low) = ball(least);
            for (home, low, long, cut) in [(cone(least), 0.0, 1e-3, 3e-5), (ball, low, 1e-4, 3e-6)]
            {
                assert!((home.radii(low, low + long)[0] - least).abs() < 1e-9);
                let ends = [low, low + cut, low + long];
                let whole = [[ends[0], ends[2]]];
                let split = [[ends[0], ends[1]], [ends[1], ends[2]]];
                for spans in [&whole[..], &split] {
                    let of =
                        |left: f64, apex: bool| room(home, &opposite(left, [apex, false], spans));
                    let none = Room::Blocked(EdgeId::from_raw(0));
                    let open = Room::Open(EdgeId::from_raw(0));
                    let small = least > 1e-5;
                    assert_eq!(of(0.8, false), if small { none } else { open }, "{least}");
                    assert_eq!(of(1.2, false), if small { Room::Left } else { open });
                    assert_eq!(of(0.8, true), Room::Left);
                    assert_eq!(of(0.1, true), none);
                    assert_eq!(of(0.1, false), none);
                }
            }
        }
        assert!(blocked(
            cone(1.9e-5),
            &opposite(0.8, [false; 2], &[[0.0, 3e-5]])
        ));
    }

    /// A vertex shared at one pole says nothing of the other end: a ball's meridian from it over the
    /// equator to 0.01 off the axis leaves 1.5e-5 there with 0.0015 rad to go, whole, cut at the
    /// equator or beside either end, from the south pole or the north. With 0.0025 rad there is
    /// room, and with both poles shared the equator alone is asked. So on a
    /// horn torus, whose one pole is both ends of its tube's turn.
    #[test]
    fn a_shared_pole_excuses_its_own_end_only() {
        let none = Room::Blocked(EdgeId::from_raw(0));
        let open = Room::Open(EdgeId::from_raw(0));
        let ball = round(Along::Meridian(10.0));
        let horn = round(Along::Tube {
            spine: 10.0,
            tube: 10.0,
        });
        // each with its pole's place and how far from the other end of the meridian its rim is
        let homes = [
            (ball, 5.0 * PI, 10.0 * (0.5 * PI - fmath::acos(0.001))),
            (horn, 10.0 * PI, 10.0 * fmath::acos(0.999)),
        ];
        for (home, pole, short) in homes {
            let rim = pole - short;
            assert!((home.radii(rim, rim)[0] - 0.01).abs() < 1e-9);
            for (lo, hi, apex) in [(-pole, rim, [true, false]), (-rim, pole, [false, true])] {
                for cut in [None, Some(0.0), Some(lo + 0.1), Some(hi - 0.1)] {
                    let spans = cut.map_or_else(|| vec![[lo, hi]], |c| vec![[lo, c], [c, hi]]);
                    let of = |left: f64, apex: [bool; 2]| room(home, &opposite(left, apex, &spans));
                    assert_eq!(of(0.0015, apex), none, "{home:?} {spans:?}");
                    assert_eq!(of(0.0025, apex), Room::Left, "{home:?} {spans:?}");
                    // the pole with no vertex: open, but for the rim that has none
                    assert_eq!(of(0.0015, [false; 2]), none);
                    assert_eq!(of(0.0025, [false; 2]), open);
                }
            }
            for spans in [
                &[[-pole, pole]][..],
                &[[-pole, 0.0], [0.0, pole]],
                &[[-pole, 0.1 - pole], [0.1 - pole, pole]],
                &[[-pole, pole - 0.1], [pole - 0.1, pole]],
            ] {
                let of = |left: f64| room(home, &opposite(left, [true; 2], spans));
                assert_eq!(of(0.0015), Room::Left);
                assert_eq!(of(0.5e-6), none);
            }
        }
    }

    /// The end a vertex on the axis is: of a ball's meridian the pole's own, of a horn torus's tube
    /// the pole's at whichever end it stands, both of a whole turn or neither.
    #[test]
    fn a_pole_is_the_end_it_stands_at() {
        let ball = round(Along::Meridian(10.0));
        let (lo, hi) = (-5.0 * PI, 5.0 * PI);
        for (z, low) in [(-10.0, true), (10.0, false)] {
            let p = Point3::new(0.0, 0.0, z);
            let rim = 10.0 * fmath::acos(0.001);
            for span in [[lo, hi], if low { [lo, rim] } else { [-rim, hi] }] {
                assert_eq!(ball.ends_at(p, span, 1e-5), [low, !low]);
            }
        }
        let horn = round(Along::Tube {
            spine: 10.0,
            tube: 10.0,
        });
        let turn = 10.0 * PI;
        for (span, want) in [
            ([-turn, 0.9 * turn], [true, false]),
            ([-0.9 * turn, turn], [false, true]),
            ([turn, 2.9 * turn], [true, false]),
            ([-turn, turn], [true, true]),
            ([0.0, 0.9 * turn], [false, false]),
            ([-0.9 * turn, 0.0], [false, false]),
        ] {
            assert_eq!(horn.ends_at(Point3::ORIGIN, span, 1e-5), want, "{span:?}");
        }
    }

    /// Opposite meridians of a horn torus that share its pole but come to it from its two sides: one
    /// from it round to 0.01 off the axis again, the other from the outside on to it. What they have
    /// in common ends at that rim, 0.45 short of the pole, so 0.0015 rad leaves none there and
    /// 0.0025 does, the first whole or cut at the outside, either one turned, in both senses. Two
    /// that come to the pole from one side share it, at one end or both.
    #[test]
    fn a_pole_beyond_the_shared_length_excuses_nothing() {
        let home = round(Along::Tube {
            spine: 10.0,
            tube: 10.0,
        });
        let pole = 10.0 * PI;
        let rim = pole - 10.0 * fmath::acos(0.999);
        let ends_there = |span: &[f64; 2]| span.iter().any(|x| (x.abs() - pole).abs() < 1e-9);
        let asked = |mine: &[[f64; 2]], theirs: &[[f64; 2]], left: f64| {
            let mut all = Vec::new();
            for m in mine {
                for t in theirs {
                    let shared = ends_there(m) && ends_there(t);
                    all.extend(home.common(*t, *m).map(|span| {
                        let apex = if shared {
                            home.ends_at(Point3::ORIGIN, span, 1e-5)
                        } else {
                            [false; 2]
                        };
                        Contact {
                            apex,
                            ..opposite(left, [false; 2], &[span])[0]
                        }
                    }));
                }
            }
            room(home, &all)
        };
        let none = Room::Blocked(EdgeId::from_raw(0));
        let (long, half) = ([[-pole, rim]], [[0.0, pole]]);
        let cut = [[-pole, 0.0], [0.0, rim]];
        let whole = [[-pole, pole]];
        // each with what 0.0015 rad leaves
        let cases = [
            (&long[..], &half[..], none),
            (&cut, &half, none),
            (&long, &long, none),
            (&cut, &long, none),
            (&half, &half, Room::Left),
            (&whole, &half, Room::Left),
            (&whole, &whole, Room::Left),
        ];
        for (one, two, want) in cases {
            for sense in [1.0, -1.0] {
                let [one, two] = [one, two].map(|spans| -> Vec<[f64; 2]> {
                    spans
                        .iter()
                        .map(|&[a, b]| [(a * sense).min(b * sense), (a * sense).max(b * sense)])
                        .collect()
                });
                for (mine, theirs) in [(&one, &two), (&two, &one)] {
                    assert_eq!(asked(mine, theirs, 0.0015), want, "{mine:?} {theirs:?}");
                    assert_eq!(asked(mine, theirs, 0.0025), Room::Left);
                }
            }
        }
    }

    /// Two short lengths of rulings three resolutions apart are no side, whatever stands elsewhere:
    /// three more between them in angle, far along, each with room, have no say. Beside each other
    /// such a chain is one that can't be told; the part of it that is one ruling can.
    #[test]
    fn rulings_apart_are_not_joined_by_others() {
        let ring = Along::Tube {
            spine: 10.0,
            tube: 2.0,
        };
        let parallel = Along::Parallel {
            spine: 10.0,
            tube: 2.0,
            at: 0.0,
            out: 1.0,
        };
        // each with the radius at its place 0
        let homes = [
            (round(Along::Straight(10.0)), 10.0),
            (round(ring), 12.0),
            (round(parallel), 2.0),
        ];
        for (home, r) in homes {
            let on = |k: u32, a: f64, b: f64| Contact {
                edge: EdgeId::from_raw(0),
                span: [a, b],
                at: [0.0, PI + f64::from(k) * 7.5e-6 / r],
                way: PI + f64::from(k) * 7.5e-6 / r,
                gone: PI - 1.5e-5 / r,
                apex: [false; 2],
            };
            let step = 1.5e-5;
            let two = [on(0, 0.0, step), on(4, step, 2.0 * step)];
            assert_eq!(room(home, &two), Room::Left);
            let far = [1, 2, 3].map(|k| on(k, f64::from(k), f64::from(k) + 0.1));
            assert_eq!(room(home, &far), Room::Left);
            assert_eq!(room(home, &[&two[..], &far].concat()), Room::Left);
            // one ruling, with the far ones beside or not
            let same = [on(0, 0.0, step), on(0, step, 2.0 * step)];
            let none = Room::Blocked(EdgeId::from_raw(0));
            assert_eq!(room(home, &same), none);
            assert_eq!(room(home, &[&same[..], &far].concat()), none);
            // the same where a whole turn begins again between the two
            if let Some(whole) = home.whole() {
                let before = [whole - step, whole];
                let over = |k: u32| {
                    let first = Contact {
                        span: before,
                        ..on(0, 0.0, step)
                    };
                    [first, on(k, 0.0, step)]
                };
                for far in [&[][..], &far] {
                    assert_eq!(room(home, &[&over(4)[..], far].concat()), Room::Left);
                    assert_eq!(room(home, &[&over(0)[..], far].concat()), none);
                }
            }
            // each a resolution from the next, none with enough by itself
            let short = 0.6e-5;
            let chain: Vec<Contact> = (0..5_u32)
                .map(|k| on(k, f64::from(k) * short, f64::from(k + 1) * short))
                .collect();
            assert_eq!(room(home, &chain), Room::Open(EdgeId::from_raw(0)));
            // and with a length that has
            let long = on(0, 0.0, 3.0 * step);
            assert_eq!(room(home, &[&chain[..], &[long]].concat()), none);
        }
    }

    /// A cone narrow at one end, a ruling of it 6e-5 long opposite the turned edge, whole and as
    /// four: the rest is asked where the whole of it is nearest the axis, so both leave none with
    /// 0.0199 rad to go and both leave room with 0.021. Pieces of rulings apart, gone by different
    /// angles or with a gap between them are no one length.
    #[test]
    fn a_ruling_cut_in_pieces_is_asked_as_one() {
        let e = EdgeId::from_raw;
        let half = core::f64::consts::FRAC_1_SQRT_2;
        // place 0 at the radius 0.001
        let home = round(Along::Slant {
            rho: 0.002,
            sin: half,
            cos: half,
        });
        let low = 0.0;
        assert!((home.radii(low, low)[0] - 0.001).abs() < 1e-15);
        let piece = |i: u32, a: f64, b: f64, left: f64| Contact {
            edge: e(i),
            span: [low + a, low + b],
            at: [0.0, PI],
            way: PI,
            gone: PI - left,
            apex: [false; 2],
        };
        let step = 1.5e-5;
        let four = |left: f64| -> Vec<Contact> {
            (0..4_u32)
                .map(|i| piece(i, f64::from(i) * step, f64::from(i + 1) * step, left))
                .collect()
        };
        for (left, blocks) in [(0.0199, true), (0.021, false)] {
            assert_eq!(blocked(home, &[piece(0, 0.0, 6e-5, left)]), blocks);
            let mut all = four(left);
            assert_eq!(blocked(home, &all), blocks);
            all.reverse();
            assert_eq!(blocked(home, &all), blocks);
            // counted twice they are no longer
            assert_eq!(blocked(home, &[four(left), four(left)].concat()), blocks);
        }
        let one = four(0.0199)[0];
        assert!(!blocked(home, &[one, one]));
        // the second piece on another ruling, turned further, or past a gap
        let next = four(0.0199)[1];
        assert!(blocked(home, &[one, next]));
        let past = Contact {
            span: [2.6e-5, 4.1e-5],
            ..next
        };
        assert!(!blocked(home, &[one, past]));
        for other in [
            Contact {
                at: [0.0, PI + 0.1],
                way: PI + 0.1,
                gone: next.gone + 0.1,
                ..next
            },
            Contact {
                at: [0.1, PI],
                ..next
            },
            Contact {
                gone: next.gone + 0.1,
                ..next
            },
        ] {
            assert!(!blocked(home, &[one, other]), "{other:?}");
        }
        // over the tube's cut a run goes on, and over the axis' for a parallel
        let ring = Along::Tube {
            spine: 10.0,
            tube: 2.0,
        };
        let parallel = Along::Parallel {
            spine: 10.0,
            tube: 2.0,
            at: 0.0,
            out: 1.0,
        };
        for (home, whole) in [(round(ring), 2.0 * TAU), (round(parallel), 12.0 * TAU)] {
            let over = [
                piece(0, whole - step, whole, 1e-7),
                piece(1, 0.0, step, 1e-7),
            ];
            assert!(blocked(home, &over));
            assert!(!blocked(home, &over[..1]));
            assert!(!blocked(home, &over[1..]));
        }
    }

    /// A cone's sense and slope: the place along its ruling is the length there, and its radius
    /// is given back, whichever way it runs along the axis.
    #[test]
    fn a_cones_places_are_lengths_whatever_its_sense() {
        for sense in [Sense::Forward, Sense::Reversed] {
            for half in [0.25 * PI, -0.25 * PI, 0.1, -0.1] {
                let k = Cone::new(Frame::WORLD, Length::from_mm(10.0), half, sense).unwrap();
                let s = Surface::Cone(k);
                let turn = Turn {
                    rot: Affine::IDENTITY,
                    base: Point3::ORIGIN,
                    side: Vec3::X,
                    axis: Vec3::Z,
                    from: Vec3::X,
                    by: 1.0,
                };
                let at = |v: f64| s.point(Point2::new(0.0, v));
                let line = Curve::Line(Line::through(at(0.0), at(2.0)).unwrap());
                let over = Extent1d::new(0.0, 1.0).unwrap();
                let round = Round::turned(&s, &turn, &line, over).unwrap();
                let long = at(0.0).distance(at(2.0));
                assert!(
                    (round.high - round.low - long).abs() < 1e-12,
                    "{half} {round:?}"
                );
                let [a, b] = round.radii(round.low, round.high);
                let end = Vec3::new(at(2.0).x, at(2.0).y, 0.0).length();
                assert!((a - end.min(10.0)).abs() < 1e-12 && (b - end.max(10.0)).abs() < 1e-12);
            }
        }
    }
    /// Two rolls the same way about opposed axes meet, as two turns do; about one axis they
    /// follow each other.
    #[test]
    fn motions_meet_in_one_frame() {
        let roll = |z: f64, by: f64| {
            Motion::Roll(Roll {
                axis: Vec3::new(0.0, 0.0, z),
                by,
            })
        };
        let turn = |axis: Vec3, by: f64| {
            Motion::Turn(Turn {
                rot: Affine::IDENTITY,
                base: Point3::ORIGIN,
                side: Vec3::X,
                axis,
                from: Vec3::X,
                by,
            })
        };
        let of: [&dyn Fn(f64, f64) -> Motion; 2] =
            [&roll, &|z, by| turn(Vec3::new(0.0, 0.0, z), by)];
        for of in of {
            for (z, by, meet) in [
                (1.0, -1.6, false),
                (1.0, 1.6, true),
                (-1.0, -1.6, true),
                (-1.0, 1.6, false),
            ] {
                assert_eq!(of(1.0, -1.6).meets(of(z, by)), Some(meet), "{z} {by}");
                assert_eq!(of(z, by).meets(of(1.0, -1.6)), Some(meet), "{z} {by}");
            }
        }
        assert_eq!(turn(Vec3::Z, 1.0).meets(turn(Vec3::X, 1.0)), None);
        assert_eq!(turn(Vec3::Z, 1.0).meets(roll(1.0, 1.0)), None);
    }
}
