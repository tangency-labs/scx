// Written for solidcorex. Apache-2.0.
//! Steps the Boolean with a swept space would take away (D190, row PF12159).
//!
//! A step of exactly the resolution stays; only what is lower goes. The Boolean reads two planes up to its reach, the
//! zone and the rounding of the coordinates, as one place, so a face moved to exactly the resolution off one that
//! borders on its new place comes out as one face with it, and nothing says so. Where three planes are so near, two
//! of them each in reach of the third, it may make no body at all. The move is then refused by name
//! ([`MoveRefusal::StepLost`]).
//!
//! What is a step is read as everywhere ([`least_apart_along`]): drawn in doubles one exactly the resolution high is a
//! rounding over or under it, and counts as at it. That holds however far out the body lies ([`least_step`]): from
//! where half the resolution may be rounding, a height nearer to the resolution than to nothing is a step.
//!
//! The faces are told by their heights over the moved plane alone, a net's as a plane's, and by the Boolean's own
//! history: what it joined with the moved face.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanDefect, BooleanError};
use scx_brep::op::Done;
use scx_brep::{Brep, Face, FaceId, Operand};
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::tol::{coincidence_reach_3d, least_apart_along, rounding_along};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::{dot, largest_coordinate, paid_box};
use crate::error::LocalError;
use crate::motion::MoveRefusal;
use crate::paid::Ranged;
use crate::runs_on::Meter;

/// The sine under which a plane counts as level with the moved one: more tilt than that is no joined face.
const LEVEL: f64 = 1e-3;

/// The least height at which two places parted along `n` are a step: [`least_apart_along`], and where the coordinates
/// `at` are too large for that one, the resolution less the same rounding, but no less than half of it. Two places
/// that the Boolean has made one are asked here, so a doubt is no reason to say nothing: the difference of two near
/// heights is itself exact, and what each was rounded to when it was stored is far less than the rounding allowed for.
#[must_use]
pub fn least_step(res: Resolution, n: Vec3, at: [f64; 3]) -> Length {
    least_apart_along(res, n, at).unwrap_or_else(|| {
        let half = res.zone().mm() / 2.0;
        Length::from_mm(2.0 * half - (2.0 * rounding_along(n, at).mm()).min(half))
    })
}

/// A moved face at its new plane, as heights over it are read.
struct Target {
    face: FaceId,
    at: Point3,
    up: Vec3,
    /// The least height of a step over it.
    least: f64,
}

impl Target {
    /// The heights of `g` over the plane, every number of it paid for before it is read; `None` where it has no
    /// range, is a plane across this one, or states an accuracy wider than the resolution, to which it is held.
    fn heights(
        &self,
        g: Face<'_>,
        res: Resolution,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Ivl>, LocalError> {
        meter.spend(1)?;
        if let Surface::Plane(p) = g.surface()
            && p.frame().z().as_vec().cross(self.up).length() > LEVEL
        {
            return Ok(None);
        }
        let pay = &mut |n: usize| meter.spend(n);
        let Some(along) = Ranged::new(g, pay)?.along(self.up, pay)? else {
            return Ok(None);
        };
        let wide = g.accuracy().is_some_and(|a| a.length() > res.zone());
        let from = dot(Vec3::new(self.at.x, self.at.y, self.at.z), self.up);
        Ok((!wide).then_some(along - from))
    }
}

/// The moved faces beside whose new places a face lies that is not level with them and that the Boolean with the space
/// they sweep may join. Read before that Boolean ([`Steps::near`]) and asked of what it made ([`Steps::kept`]) or of its
/// failure ([`Steps::named`]), here and by the moves of `scx-offset` that sweep a face themselves.
#[derive(Default)]
pub struct Steps {
    of: Vec<Target>,
    /// The first moved face, the one farthest off it, and all in reach of it, where these stand a step apart.
    apart: Option<(FaceId, FaceId, BTreeSet<FaceId>)>,
}

/// What the faces at some heights come to: the least and the greatest, and the face farthest off the moved plane.
struct Spread {
    over: Ivl,
    far: Option<(f64, FaceId)>,
}

impl Spread {
    /// The moved plane alone.
    const fn new() -> Self {
        Self {
            over: Ivl::new(0.0, 0.0),
            far: None,
        }
    }

    /// With `g` at the heights `h`. Of two as far off the one of the lower id is kept.
    fn with(&mut self, g: FaceId, h: Ivl) {
        self.over = Ivl::new(self.over.lo.min(h.lo), self.over.hi.max(h.hi));
        let (off, id) = (h.mag(), g);
        if self
            .far
            .is_none_or(|(most, f)| off > most || off.total_cmp(&most).is_eq() && id < f)
        {
            self.far = Some((off, id));
        }
    }

    /// The face farthest off, where the heights differ by `least` or more.
    fn step(&self, least: f64) -> Option<FaceId> {
        let high = (Ivl::from(self.over.hi) - Ivl::from(self.over.lo)).hi;
        self.far.filter(|_| high >= least).map(|f| f.1)
    }
}

impl Steps {
    /// The faces of `body` near the new planes `with` of the moved ones, whose ways the boxes `ways` hold.
    ///
    /// # Errors
    ///
    /// The stop, or the budget spent: every face is paid for before it is read.
    pub fn near<'w>(
        body: &Brep,
        with: impl Iterator<Item = (FaceId, &'w Plane, Extent3d)>,
        meter: &mut Meter<'_>,
    ) -> Result<Self, LocalError> {
        let res = body.resolution();
        let mut steps = Self::default();
        for (face, to, way) in with {
            let Some(all) = body.bounding_box().map(|b| b.union(way)) else {
                continue;
            };
            let (low, high) = (all.min(), all.max());
            let most = |a: f64, b: f64| a.abs().max(b.abs());
            let size = [
                most(low.x, high.x),
                most(low.y, high.y),
                most(low.z, high.z),
            ];
            let up = to.frame().z().as_vec();
            let least = least_step(res, up, size);
            // As far as the Boolean may read two planes as one, and no less: as `super::least_gap`.
            let most = 2.0 * largest_coordinate([all]);
            let reach = coincidence_reach_3d(res, Accuracy::ZERO, Accuracy::ZERO, most).mm();
            let target = Target {
                face,
                at: to.frame().origin(),
                up,
                least: least.mm(),
            };
            // Nearer than the rounding allowed for, a face is level. Where that is much, each is kept and asked after.
            let level = (res.zone().mm() - target.least).min(res.zone().mm() / 16.0);
            let (mut found, mut spread) = (false, Spread::new());
            let mut close = BTreeSet::new();
            for g in body.faces().filter(|g| g.id() != face) {
                if paid_box(body, g.id(), meter)?.is_some_and(|b| {
                    let [lo, hi] = b.span_along(target.at, up);
                    b.are_disjoint(&way, reach) || lo > reach || hi < -reach
                }) {
                    continue;
                }
                let Some(h) = target.heights(g, res, meter)? else {
                    continue;
                };
                if h.mag() > reach {
                    continue;
                }
                found |= h.mag() > level;
                spread.with(g.id(), h);
                close.insert(g.id());
            }
            if found {
                let apart = spread.step(target.least);
                steps.apart = steps.apart.or_else(|| apart.map(|g| (face, g, close)));
                steps.of.push(target);
            }
        }
        Ok(steps)
    }

    /// `e`, a failure of that Boolean of the body, its first operand, with the space. Where it could not draw one of the
    /// faces that stand a step apart beside the moved one, the refusal names that step. Any other failure is handed on.
    #[must_use]
    pub fn named(&self, e: LocalError) -> LocalError {
        match (&self.apart, &e) {
            (
                Some((face, beside, close)),
                LocalError::Boolean(BooleanError::Defect(BooleanDefect::Loops {
                    operand,
                    face: at,
                    ..
                })),
            ) if *operand == Operand::from_raw(0) && close.contains(at) => MoveRefusal::StepLost {
                face: *face,
                beside: *beside,
            }
            .into(),
            _ => e,
        }
    }

    /// That `made` of `body` joined no faces into one with a moved one that stand a step apart, the other moved ones
    /// at their new planes.
    ///
    /// # Errors
    ///
    /// [`MoveRefusal::StepLost`]; the stop, or the budget spent.
    pub fn kept<K>(
        &self,
        body: &Brep,
        made: &Done<K>,
        with: &[(FaceId, Surface)],
        meter: &mut Meter<'_>,
    ) -> Result<(), LocalError> {
        if self.of.is_empty() {
            return Ok(());
        }
        let went = made.changes.faces.kept_index(|n| meter.spend(n))?;
        let mut from: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
        for g in body.faces().map(Face::id) {
            meter.spend(1)?;
            for to in went.of(g) {
                meter.spend(1)?;
                from.entry(to).or_default().push(g);
            }
        }
        let moved: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, to)| (*f, to)).collect();
        for target in &self.of {
            for joined in went.of(target.face) {
                let mut spread = Spread::new();
                for &g in from.get(&joined).into_iter().flatten() {
                    meter.spend(1)?;
                    if g == target.face {
                        continue;
                    }
                    let heights = match (moved.get(&g), body.face(g)) {
                        (Some(Surface::Plane(p)), _) => {
                            let off = p.frame().origin() - target.at;
                            Some(dot(off, target.up))
                        }
                        (None, Some(face)) => target.heights(face, body.resolution(), meter)?,
                        _ => None,
                    };
                    if let Some(h) = heights {
                        spread.with(g, h);
                    }
                }
                if let Some(beside) = spread.step(target.least) {
                    let face = target.face;
                    return Err(MoveRefusal::StepLost { face, beside }.into());
                }
            }
        }
        Ok(())
    }
}
