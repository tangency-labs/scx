// Written for solidcorex. Apache-2.0.
//! The inward sharp shell of a body read as a union of terms of its faces' sides
//! (research 80 `OF15`): where the face-by-face offset changes topology on a body with a
//! concave edge, so it is not the intersection of its sides (`regions`), not revolved and not
//! a prism.
//!
//! Each face's surface bounds a side `L_f` on its material side: a plane's half-space, the
//! inside or outside of a cylinder, cone or sphere. At a convex edge the body is locally
//! `L_f ∩ L_g`; at a concave one `L_f ∪ L_g`. So the body is read as the union of the terms
//! `T_D = ∩ L_f (f ∉ D)`, one per way `D` of dropping one side of every concave edge
//! (Shapiro and Vossler's construction of a body as a Boolean of its faces' half-spaces,
//! restricted to the faces' own sides: no separating half-space is added).
//!
//! **Certificate.** A term is kept only when the Boolean proves it inside the body
//! (`T − body` empty), and the reading only when the kept terms cover it (`body − ∪ T`
//! empty). Then `body = ∪ T` exactly, each side read once per term. Both are topological
//! (the result has no face), not comparisons of volume. Points of the body's own boundary
//! are tried first ([`Samples`]): they only drop a term or give up the reading, where the
//! Boolean would leave a remainder.
//!
//! **Cavity.** The sharp inward offset by the wall is the same union with every closed
//! face's side moved by the wall into the material: a moved side meets its neighbours by
//! extension (∩ at a convex edge, ∪ at a concave one), and a face whose moved side no
//! longer reaches the body's moved boundary drops out (a step face that vanishes). An open
//! face's side that holds the whole body (in no concave edge, so in every term) is dropped
//! from the cavity (a plane, with a sphere or ring torus in the body, is moved out instead),
//! so the cavity runs out through it; an open plane that meets another side in a concave
//! edge is kept un-moved in the terms that hold it so its term's cavity opens cleanly through
//! it without crossing into another term's wall. The shell is the body less the cavity.
//!
//! A body that needs a side no face lies on (a cylinder face that is half a turn, its ends
//! tangent to planes) fails the certificate, and the caller keeps its refusal: never a
//! wrong body. Every side is a plane, cylinder, cone, sphere or ring torus; at most
//! [`MAX_CONCAVE`] concave edge pairs (so at most 16 terms). A Boolean failure in the reading or
//! the shell's cavity gives `None` (the stop and the budget are passed on); after a proved
//! reading, [`inset`]'s failures are errors.
//!
//! **Terms with both sides of a concave edge.** Terms that cover the body need not, moved, cover its
//! cavity. Under a post that hangs over a box's front, the hollow edge there chamfered, the post behind
//! the front's plane is a term too: the body needs it not, as the box and the chamfer's term hold it, but moved
//! by more than the chamfer it reaches where neither of them does (row PF13144). It holds the front's side and the
//! post's, which meet in a concave edge, so no choice of one from each pair gives it. The terms that keep
//! both sides of some pair are therefore tried on the cavity ([`Reading::cavity`]): one that would add to
//! it is taken where it is proved inside the body, and the reading is given up where that is not decided. What
//! such a term adds is as deep as the wall inside the body, as it is inside each of the term's sides.
//! That the cavity then lacks nothing is not proved. All that these terms cost, the choice of them too, is on
//! what the certificate and the cavity of the other terms leave of the budget.
//!
//! **Sides that part.** Where the moved sides of a concave edge no longer meet, the union of the moved
//! terms lacks the way between them: [`neck`] adds it, or the reading is given up.
//!
//! **More terms.** A shell every other route refused by name is read once more ([`by_more_terms`],
//! [`Reach::More`]): with more concave pairs, whose terms are then those of the at most
//! [`MAX_TERMS`] minimal vertex covers, and with open planes in concave pairs. No other caller
//! reads so far, so what they build does not depend on it.
//!
//! Terms that cover a body need not, moved, cover its cavity: where two of them overlap by less than
//! the wall, a stretch is left out, and no edge or corner of the rest tells it. So this reading makes
//! a cavity only of two terms `A` and `B` that are the body, and only where [`whole`] shows that
//! nothing is left out. Let `x` be a point of the body in neither moved term, so that it fails (lies
//! outside, where it now stands) a side of each.
//!
//! 1. It fails a closed side of both. The way from `x` to the nearest such side leaves the body
//!    within the wall, by a closed face: `x` is in that face's wall.
//! 2. It fails a side `p` of `A` alone and a side `q` of `B` alone that meet in a concave edge. No
//!    body is past both, as `A` is inside `p` and `B` inside `q`: `x` is in the sharp corner that
//!    their moved faces make with each other, as they do in every shell of such an edge. Where one
//!    of the two is round, the cavity has to have that edge still.
//! 3. Else it fails a `p` and a `q` that do not meet, and holds every side that meets either. The
//!    nearest closed side of a term that holds `x` is within the wall. Past it is the outside, and
//!    `x` is in its wall, or the other term. So `x` is within the wall of the body past `p` and of
//!    the body past `q`. That there is no such point is shown for every such pair ([`missed`]), but
//!    for what is thinner than the resolution.
//!
//! In 1 and 3 the way must not leave by an open face: none stands before a closed side of its term,
//! nearer than the wall ([`Side::may_end_before`]), unless it holds the whole term without being
//! asked to, as a long bar's end does a short one beside it ([`past_opening`]). Nor may the cavity
//! come nearer than the wall to a closed face from its own opening: past an open side of the one
//! term there is no closed face of the other, but for one that meets it.

mod neck;

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_boolean::{BooleanError, BooleanOp, NoItems};
use scx_brep::op::{Cx, Done, Event, Report};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Face, FaceId, Fin, Origin, UseGeom};
use scx_curve::Curve2;
use scx_make::{MakeError, block, cone, cylinder, sphere, torus};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{OffsetDefect, OffsetError};
use crate::join::Offset;
use crate::regions::{outward, transplant};
use crate::shell::{Outer, Shelled, solid_boolean as boolean};

/// The angle below which two faces are tangent (no convexity).
const SMOOTH: f64 = 1e-4;

/// The most concave side pairs of which every choice is a term (`2^4` terms at most).
const MAX_CONCAVE: usize = 4;

/// The most minimal vertex covers (terms) enumerated for more concave side pairs than that.
const MAX_TERMS: usize = 16;

/// The phases of the terms with both sides of a concave pair: a set of sides is held against the points,
/// a term is tried on the cavity, and one was tried. Each is told once what it starts with is paid.
const SCREEN: &str = "terms with both: screen";
const TRIAL: &str = "terms with both: trial";
const TRIED: &str = "terms with both: tried";

/// How far [`read`] goes (module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reach {
    /// At most [`MAX_CONCAVE`] concave pairs, no open side in one.
    Few,
    /// Only a body past that: more pairs, or open planes in them.
    More,
}

/// The sides each term drops: one of every concave pair, chosen in every way.
///
/// Not only the least such sets: a set that drops more leaves a larger term, and a body may need
/// it. In a U section the floor's side alone leaves the overlap of the two arms' sides, which is
/// empty; the floor's and one arm's leave the other arm.
fn choices(pairs: &[(usize, usize)]) -> BTreeSet<BTreeSet<usize>> {
    (0..1_u32 << pairs.len())
        .map(|mask| {
            pairs
                .iter()
                .enumerate()
                .map(|(i, &(a, b))| if mask >> i & 1 == 1 { b } else { a })
                .collect()
        })
        .collect()
}

/// The sides each term drops that keeps both sides of one concave pair or more.
fn choices_with_both(pairs: &[(usize, usize)]) -> BTreeSet<BTreeSet<usize>> {
    let mut all = BTreeSet::from([(BTreeSet::new(), false)]);
    for &(a, b) in pairs {
        all = (all.into_iter())
            .flat_map(|(d, both): (BTreeSet<usize>, bool)| {
                let with = |x| {
                    let mut d = d.clone();
                    d.insert(x);
                    d
                };
                [(with(a), both), (with(b), both), (d, true)]
            })
            .collect();
    }
    (all.into_iter())
        .filter(|(d, both)| *both && pairs.iter().any(|(a, b)| !d.contains(a) && !d.contains(b)))
        .map(|(d, _)| d)
        .collect()
}

/// Whether the numbers `few`, in order, are all among `ids`, in order too: a walk along both.
fn within(few: &[usize], ids: &[usize]) -> bool {
    let mut ids = ids.iter();
    few.iter()
        .all(|i| ids.by_ref().find(|&x| x >= i) == Some(i))
}

/// Whether one of the terms `held` has no side that `ids` lacks, so that the term of `ids` lies in it. Each is
/// paid by the sides of both.
fn holds_one<T: AsRef<[usize]>>(
    held: &[T],
    ids: &[usize],
    purse: &mut Purse<'_>,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    for few in held {
        let few = few.as_ref();
        purse.pay(stop, few.len() + ids.len())?;
        if within(few, ids) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A look at the stop, and `units` of the budget.
pub(crate) fn pay(budget: &mut Budget, stop: &Stop, units: usize) -> Result<(), OffsetError> {
    #[cfg(test)]
    payments::made(stop);
    stop.check().map_err(|_| OffsetError::Stopped)?;
    let units = u64::try_from(units).unwrap_or(u64::MAX);
    budget.charge(units).map_err(|_| OffsetError::Exhausted)
}

/// A stop set at one of the payments of [`pay`], for tests.
#[cfg(test)]
pub(crate) mod payments {
    use std::collections::BTreeMap;
    use std::sync::{Mutex, PoisonError};

    use scx_num::budget::Stop;

    /// How many more payments each stop, by its place, lets by.
    static LEFT: Mutex<BTreeMap<usize, u64>> = Mutex::new(BTreeMap::new());

    fn key(stop: &Stop) -> usize {
        core::ptr::from_ref(stop).addr()
    }

    /// `f` with a stop that is set at the payment after `left` more.
    pub(crate) fn stopped_after<T>(left: u64, f: impl FnOnce(&Stop) -> T) -> T {
        let stop = Stop::new();
        let all = || LEFT.lock().unwrap_or_else(PoisonError::into_inner);
        all().insert(key(&stop), left);
        let got = f(&stop);
        all().remove(&key(&stop));
        got
    }

    pub(super) fn made(stop: &Stop) {
        let mut all = LEFT.lock().unwrap_or_else(PoisonError::into_inner);
        match all.get_mut(&key(stop)) {
            Some(0) => stop.set(),
            Some(n) => *n -= 1,
            None => {}
        }
    }
}

/// What a reading spends on, and what its Booleans report.
struct Purse<'b> {
    budget: &'b mut Budget,
    /// What was on the budget before.
    before: u64,
    /// Whether everything is on the one budget, a Boolean having what is left of it. Else the
    /// convexity reads alone are, and each Boolean has the settings' limit.
    one: bool,
    /// Where it is not on the one budget: what the steps did, each its report's work and the work it
    /// noted as unreported, or what it charged the scratch where that is more, as
    /// [`crate::join::counted`] tells it.
    steps: u64,
    report: Report<NoItems>,
}

impl<'b> Purse<'b> {
    const fn new(budget: &'b mut Budget, one: bool) -> Self {
        Self {
            before: budget.used(),
            budget,
            one,
            steps: 0,
            report: Report::empty(0),
        }
    }

    /// The work done with it.
    fn work(&self) -> u64 {
        let own = self.budget.used().saturating_sub(self.before);
        if self.one {
            own
        } else {
            let Report { work, .. } = self.report;
            own.saturating_add(work)
        }
    }

    /// All that was done with it, whether a report carries it or not.
    fn spent(&self) -> u64 {
        let own = self.budget.used().saturating_sub(self.before);
        own.saturating_add(self.steps)
    }

    /// Notes the work done with it, where that is not on the one budget and no report will carry it.
    /// What a failed step did is noted by the step.
    fn lost(&self, cx: &mut Cx<'_>) {
        if !self.one {
            cx.scratch.note_unreported(self.work());
        }
    }

    /// `f`, a step that is not on the one budget, counted in `steps`.
    fn step<T, E>(
        &mut self,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&mut Cx<'_>) -> Result<T, E>,
        said: impl FnOnce(&T) -> u64,
    ) -> Result<T, E> {
        let since = (cx.scratch.charged(), cx.scratch.unreported());
        let made = f(cx);
        let charged = cx.scratch.charged().saturating_sub(since.0);
        let lost = cx.scratch.unreported().saturating_sub(since.1);
        let said = made.as_ref().map_or(0, said).saturating_add(lost);
        self.steps = self.steps.saturating_add(charged.max(said));
        made
    }

    /// What it has to report, with all of its work.
    fn reported<K>(&mut self) -> Report<K> {
        let work = self.work();
        let mut report = core::mem::replace(&mut self.report, Report::empty(0));
        report.work = work;
        report.kind()
    }

    /// `f` with a purse that has everything on one budget, on what is left of the limit after all that was
    /// done with this one, and counted here. Its refusals are `f`'s, for the caller to read as any other.
    ///
    /// # Errors
    ///
    /// `f`'s; [`OffsetError::Exhausted`] once the limit is reached.
    fn on_the_rest<T>(
        &mut self,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&mut Purse<'_>, &mut Cx<'_>) -> Result<T, OffsetError>,
    ) -> Result<T, OffsetError> {
        if self.one {
            return f(self, cx);
        }
        let mut budget = cx.budget();
        budget.record(self.spent());
        let mut rest = Purse::new(&mut budget, true);
        let made = f(&mut rest, cx);
        self.steps = self.steps.saturating_add(rest.spent());
        self.report.extend(rest.reported());
        made
    }

    /// `units` of the budget and a look at the stop, where everything is on it.
    fn pay(&mut self, stop: &Stop, units: usize) -> Result<(), OffsetError> {
        if self.one {
            pay(self.budget, stop, units)
        } else {
            Ok(())
        }
    }

    /// `f`, a builder of a side's solid.
    fn make<T>(
        &mut self,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&mut Cx<'_>) -> Result<T, MakeError>,
    ) -> Result<T, OffsetError> {
        self.pay(cx.stop, 1)?;
        let made = if self.one {
            cx.metered(self.budget, f)
        } else {
            self.step(cx, f, |_| 0)
        };
        made.map_err(|e| made_err(&e))
    }

    /// A Boolean's body and changes.
    fn boolean(
        &mut self,
        a: &Brep,
        b: &Brep,
        o: BooleanOp,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, scx_brep::Changes), OffsetError> {
        self.pay(cx.stop, 1)?;
        let made = if self.one {
            crate::join::counted(
                self.budget,
                cx,
                |cx| boolean(a, b, o, cx),
                |d| Some(&d.report),
            )?
        } else {
            self.step(
                cx,
                |cx| boolean(a, b, o, cx),
                |d| {
                    let Report { work, .. } = &d.report;
                    *work
                },
            )
        };
        let made = made.map_err(boolean_err)?;
        self.report.extend(made.report);
        Ok((made.body, made.changes))
    }

    /// [`Purse::unproved`] of the step `f`.
    fn try_to<T>(
        &mut self,
        f: impl FnOnce(&mut Self) -> Result<T, OffsetError>,
    ) -> Result<Option<T>, OffsetError> {
        let made = f(self);
        self.unproved(made)
    }

    /// `r`, with a step's refusal as `None`. The stop and a spent budget are passed on, and where
    /// everything is on the one budget a defect too.
    fn unproved<T>(&self, r: Result<T, OffsetError>) -> Result<Option<T>, OffsetError> {
        match r {
            Err(e) if self.one && !e.declines() => Err(e),
            r => unproved(r),
        }
    }
}

/// All minimal vertex covers of `pairs` (each a set of sides whose removal leaves no concave
/// pair), or `None` where there are more than `limit`.
///
/// What a cover leaves is a largest set of sides no two of which are a pair. From any such set `S`
/// every other, `T`, is reached: with a side of `T` that `S` lacks put in, its partners taken out
/// and the rest filled up, more of `T` is held than before. So the answer, `None` too, is the
/// pairs' own, whatever the order of the faces, and at most `limit` sets are tried for each side.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`].
fn covers(
    pairs: &[(usize, usize)],
    limit: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<BTreeSet<usize>>>, OffsetError> {
    pay(budget, stop, pairs.len())?;
    let mut partners: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for &(a, b) in pairs {
        partners.entry(a).or_default().insert(b);
        partners.entry(b).or_default().insert(a);
    }
    let filled = |mut held: BTreeSet<usize>, budget: &mut Budget| {
        for (&v, with) in &partners {
            pay(budget, stop, 1 + with.len())?;
            if with.is_disjoint(&held) {
                held.insert(v);
            }
        }
        Ok(held)
    };
    let first = filled(BTreeSet::new(), budget)?;
    let mut found = BTreeSet::from([first.clone()]);
    let mut next = vec![first];
    while let Some(held) = next.pop() {
        for (v, with) in &partners {
            pay(budget, stop, 1 + held.len() + with.len())?;
            if held.contains(v) {
                continue;
            }
            let mut other: BTreeSet<usize> = held.difference(with).copied().collect();
            other.insert(*v);
            let other = filled(other, budget)?;
            if found.insert(other.clone()) {
                if found.len() > limit {
                    return Ok(None);
                }
                next.push(other);
            }
        }
    }
    let mut left = BTreeSet::new();
    for held in &found {
        pay(budget, stop, partners.len())?;
        let all = partners.keys().copied();
        left.insert(all.filter(|v| !held.contains(v)).collect());
    }
    Ok(Some(left))
}

/// How two sides meet in an edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Bend {
    Convex,
    Concave,
    Tangent,
}

/// The bend of `edge`, proved; `None` where it changes along it or is not decided.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`].
fn bend(
    body: &Brep,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Bend>, OffsetError> {
    match convex_along(body, edge, SMOOTH, budget, stop) {
        Ok(ConvexAlong::Convex) => Ok(Some(Bend::Convex)),
        Ok(ConvexAlong::Concave) => Ok(Some(Bend::Concave)),
        Ok(ConvexAlong::Tangent) => Ok(Some(Bend::Tangent)),
        Err(BodyqError::Exhausted { .. }) => Err(OffsetError::Exhausted),
        Err(BodyqError::Cancelled) => Err(OffsetError::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// Whether the unit directions `a` and `b` lie along one line (either way).
fn along(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= 1e-12
}

/// Whether the surfaces of the moved sides `a` and `b` of a concave join provably part
/// (PF1700): then no extension of the two faces meets, and the sharp wall's faces change
/// topology there. Decided in closed form for the cylinders of one direction (their
/// sections are circles: they cross when the axes are at least `|r1 - r2|` and at most
/// `r1 + r2` apart) and for a plane along a cylinder's axis (it crosses the cylinder when the
/// axis is at most `r` from it); every other pair, and a side the wall takes whole (radius
/// not above zero), is not decided here (`false`). `tol` is the body's coincidence: how far past a
/// touch they lie; below zero, a touch that near has parted.
fn parted(a: Side, b: Side, tol: f64) -> bool {
    let cylinder = |s: Side| match s {
        Side::Round { o, z, r0, k, .. } if k == 0.0 && r0 > 0.0 => Some((o, z, r0)),
        _ => None,
    };
    let plane_and_cylinder = |p: Side, c: Side| match (p, cylinder(c)) {
        (Side::Plane { p, n }, Some((o, z, r))) if n.dot(z).abs() <= 1e-12 => {
            (o - p).dot(n).abs() > r + tol
        }
        _ => false,
    };
    match (cylinder(a), cylinder(b)) {
        (Some((o1, z1, r1)), Some((o2, z2, r2))) if along(z1, z2) => {
            let d = o2 - o1;
            let apart = (d - z1 * d.dot(z1)).length();
            apart > r1 + r2 + tol || apart < (r1 - r2).abs() - tol
        }
        (Some(_), Some(_)) => false,
        _ => plane_and_cylinder(a, b) || plane_and_cylinder(b, a),
    }
}

/// A face's side, its material where the inequality holds. `own` is the face's frame, whose
/// seam a solid of the side then has: in a body with a sphere face, for the solids compared
/// with the body itself. The curve two round sides meet in is then parted where the body's
/// edge is, and no end of one lies inside the other, which the Boolean does not read on a
/// traced curve. A moved side has none.
#[derive(Debug, Clone, Copy)]
enum Side {
    /// `(q - p) . n <= 0`, `n` the unit normal away from the material.
    Plane { p: Point3, n: Vec3 },
    /// Inside (`inside`) or outside the round of radius `r0 + k v` about the axis through
    /// `o` along the unit `z`, `v = (q - o) . z`.
    Round {
        o: Point3,
        z: Vec3,
        r0: f64,
        k: f64,
        inside: bool,
        own: Option<Frame>,
    },
    /// Inside (`inside`) or outside the ball of radius `r` about `o`.
    Ball {
        o: Point3,
        r: f64,
        inside: bool,
        own: Option<Frame>,
    },
    /// Inside (`inside`) or outside the ring torus whose tube of radius `minor` circles the
    /// axis through `o` along the unit `z` at `major`.
    Ring {
        o: Point3,
        z: Vec3,
        major: f64,
        minor: f64,
        inside: bool,
        own: Option<Frame>,
    },
}

impl Side {
    /// The side moved by `w > 0` into its material.
    fn moved(self, w: f64) -> Self {
        match self {
            Self::Plane { p, n } => Self::Plane { p: p - n * w, n },
            Self::Round {
                o,
                z,
                r0,
                k,
                inside,
                ..
            } => {
                let dr = w * (1.0 + k * k).sqrt();
                Self::Round {
                    o,
                    z,
                    r0: if inside { r0 - dr } else { r0 + dr },
                    k,
                    inside,
                    own: None,
                }
            }
            Self::Ball { o, r, inside, .. } => Self::Ball {
                o,
                r: if inside { r - w } else { r + w },
                inside,
                own: None,
            },
            Self::Ring {
                o,
                z,
                major,
                minor,
                inside,
                ..
            } => Self::Ring {
                o,
                z,
                major,
                minor: if inside { minor - w } else { minor + w },
                inside,
                own: None,
            },
        }
    }

    /// What the side leaves out: the same surface with its material on the other side.
    fn flipped(self) -> Self {
        let mut other = self;
        match &mut other {
            Self::Plane { n, .. } => *n = -*n,
            Self::Round { inside, own, .. }
            | Self::Ball { inside, own, .. }
            | Self::Ring { inside, own, .. } => {
                *inside = !*inside;
                *own = None;
            }
        }
        other
    }

    /// Whether the straight way from a point within `t` of the closed side `self`, inside it and
    /// inside the open side `open`, to the nearest point of `self`'s surface may cross `open`:
    /// `false` only where it is shown not to.
    fn may_end_before(&self, open: &Self, t: f64, tol: f64) -> bool {
        let Self::Plane { p: o, n } = *open else {
            return true;
        };
        match *self {
            // it runs along `m`: away from the opening's plane, or, side by side with it, to a wall
            // that stands before the plane or the wall's thickness past it
            Self::Plane { p, n: m } => {
                let past = (p - o).dot(n);
                m.dot(n) > 1e-12 && !(along(m, n) && (past <= -tol || past >= t))
            }
            // it runs square to the axis, and along it by the cone's slope
            Self::Round { z, k, inside, .. } => {
                let up = if inside { -k } else { k };
                !along(z, n) || up * z.dot(n) > 1e-12
            }
            Self::Ball { .. } | Self::Ring { .. } => true,
        }
    }

    /// Forgets the face's frame.
    const fn unframe(&mut self) {
        if let Self::Round { own, .. } | Self::Ball { own, .. } | Self::Ring { own, .. } = self {
            *own = None;
        }
    }

    /// The way in which the depth grows at `q`, of unit length, and the radius about which that way
    /// turns (no limit for a plane); `None` for a side whose way is not read so.
    fn way(&self, q: Point3) -> Option<(Vec3, f64)> {
        match *self {
            Self::Plane { n, .. } => Some((-n, f64::INFINITY)),
            Self::Round {
                o,
                z,
                k: 0.0,
                inside,
                ..
            } => {
                let d = q - o;
                let out = d - z * d.dot(z);
                let rho = out.length();
                let sign = if inside { -1.0 } else { 1.0 };
                (rho > 0.0).then(|| (out * (sign / rho), rho))
            }
            _ => None,
        }
    }

    /// Whether this side's and `other`'s depths add up to less than `sum` all over the ball of radius
    /// `reach` about `c`. Two sides that face each other nearly along one line keep the sum nearly as
    /// it is at `c`, where each depth alone changes as fast as the place does.
    fn apart_all_over(&self, other: &Self, c: Point3, reach: f64, sum: f64) -> bool {
        let (Some((u, r)), Some((v, s))) = (self.way(c), other.way(c)) else {
            return false;
        };
        // a way across an axis turns by no more than `reach` over what is left of the radius
        if reach >= 0.5 * r || reach >= 0.5 * s {
            return false;
        }
        let turned = reach / (r - reach) + reach / (s - reach);
        self.depth(c) + other.depth(c) + reach * ((u + v).length() + turned) < sum
    }

    /// How far inside the side `q` lies (negative outside it).
    fn depth(&self, q: Point3) -> f64 {
        let signed = |d: f64, inside: bool| if inside { d } else { -d };
        match *self {
            Self::Plane { p, n } => -(q - p).dot(n),
            Self::Round {
                o,
                z,
                r0,
                k,
                inside,
                ..
            } => {
                let d = q - o;
                let v = d.dot(z);
                let rho = (d - z * v).length();
                signed((r0 + k * v - rho) / (1.0 + k * k).sqrt(), inside)
            }
            Self::Ball { o, r, inside, .. } => signed(r - (q - o).length(), inside),
            Self::Ring {
                o,
                z,
                major,
                minor,
                inside,
                ..
            } => {
                let d = q - o;
                let v = d.dot(z);
                let rho = (d - z * v).length();
                signed(minor - scx_num::fmath::hypot(rho - major, v), inside)
            }
        }
    }

    /// Whether `self` and `other` are one side, to `tol`.
    fn same(&self, other: &Self, tol: f64) -> bool {
        let par = |a: Vec3, b: Vec3| along(a, b) && a.dot(b) > 0.0;
        match (*self, *other) {
            (Self::Plane { p, n }, Self::Plane { p: q, n: m }) => {
                par(n, m) && (q - p).dot(n).abs() <= tol
            }
            (
                Self::Round {
                    o,
                    z,
                    r0,
                    k,
                    inside,
                    ..
                },
                Self::Round {
                    o: o2,
                    z: z2,
                    r0: r2,
                    k: k2,
                    inside: i2,
                    ..
                },
            ) => {
                let d = o2 - o;
                let along = d.dot(z);
                inside == i2
                    && par(z, z2)
                    && (d - z * along).length() <= tol
                    && (k - k2).abs() <= 1e-12
                    && (r0 + k * along - r2).abs() <= tol
            }
            (
                Self::Ball { o, r, inside, .. },
                Self::Ball {
                    o: o2,
                    r: r2,
                    inside: i2,
                    ..
                },
            ) => inside == i2 && (o2 - o).length() <= tol && (r - r2).abs() <= tol,
            (
                Self::Ring {
                    o,
                    z,
                    major,
                    minor,
                    inside,
                    ..
                },
                Self::Ring {
                    o: o2,
                    z: z2,
                    major: m2,
                    minor: n2,
                    inside: i2,
                    ..
                },
            ) => {
                inside == i2
                    && (par(z, z2) || par(z, -z2))
                    && (o2 - o).length() <= tol
                    && (major - m2).abs() <= tol
                    && (minor - n2).abs() <= tol
            }
            _ => false,
        }
    }
}

/// The side face `face` bounds; `None` for a surface other than a plane, cylinder, cone,
/// sphere or ring torus.
fn side_of(face: Face<'_>) -> Option<Side> {
    let (q, n) = outward(face)?;
    // A cone's `v` runs along its frame's z times its sense (a reversed cone's runs down
    // that z), and its radius is `r0 + k v`: the side's axis is that direction.
    let (frame, r0, k, sense) = match face.surface() {
        Surface::Plane(_) => return Some(Side::Plane { p: q, n }),
        Surface::Cylinder(c) => (*c.frame(), c.radius().mm(), 0.0, 1.0),
        Surface::Cone(c) => (*c.frame(), c.radius().mm(), c.slope(), c.sense().sign()),
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            return Some(Side::Ball {
                o,
                r: s.radius().mm(),
                inside: (q - o).dot(n) > 0.0,
                own: Some(*s.frame()),
            });
        }
        // A ring torus (no pole): inside its tube where the outward normal points away from
        // the tube's circle.
        Surface::Torus(k) if k.pole().is_none() => {
            let f = *k.frame();
            let (o, z, major) = (f.origin(), f.z().as_vec(), k.major().mm());
            let d = q - o;
            let radial = d - z * d.dot(z);
            let centre = o + radial.normalized()?.as_vec() * major;
            return Some(Side::Ring {
                o,
                z,
                major,
                minor: k.minor().mm(),
                inside: (q - centre).dot(n) > 0.0,
                own: Some(f),
            });
        }
        _ => return None,
    };
    let (o, z) = (frame.origin(), frame.z().as_vec() * sense);
    let radial = (q - o) - z * (q - o).dot(z);
    Some(Side::Round {
        o,
        z,
        r0,
        k,
        inside: radial.dot(n) > 0.0,
        own: Some(frame),
    })
}

/// Whether every fin is a sphere face's.
fn on_sphere(body: &Brep, mut fins: impl Iterator<Item = Fin>) -> bool {
    fins.all(|f| {
        body.face(f.face)
            .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)))
    })
}

/// A frame at `origin` with the unit `z`.
pub(crate) fn frame_along(origin: Point3, z: Vec3) -> Option<Frame> {
    let hint = if z.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(origin, z, hint)
}

/// A frame or solid of a side that does not build: the side's closed form is read from a
/// face of the body, so it always has a frame and positive size; not building is a defect.
const fn unmade() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

/// A maker's refusal of a side's solid: the stop and a spent budget are passed on, anything else is [`unmade`].
fn made_err(e: &MakeError) -> OffsetError {
    OffsetError::of_spent(e.kind()).unwrap_or_else(unmade)
}

/// A Boolean's refusal of the terms: the stop and the budget are passed on, any other is
/// the Boolean's own, as a context frame.
fn boolean_err(e: BooleanError) -> OffsetError {
    match e {
        BooleanError::Cancelled => OffsetError::Stopped,
        BooleanError::Exhausted { .. } => OffsetError::Exhausted,
        e => OffsetError::Boolean(e),
    }
}

/// A step of the reading: the stop and the budget are passed on; any other refusal leaves
/// the reading unproved (`Ok(None)`), as in [`by_terms`].
fn unproved<T>(r: Result<T, OffsetError>) -> Result<Option<T>, OffsetError> {
    match r {
        Ok(t) => Ok(Some(t)),
        Err(e @ (OffsetError::Stopped | OffsetError::Exhausted)) => Err(e),
        Err(_) => Ok(None),
    }
}

/// The box `bx` as a block.
fn box_solid(bx: &Extent3d, purse: &mut Purse<'_>, cx: &mut Cx<'_>) -> Result<Brep, OffsetError> {
    let (lo, hi) = (bx.min(), bx.max());
    let fr = frame_along(lo, Vec3::new(0.0, 0.0, 1.0)).ok_or_else(unmade)?;
    let size = [hi.x - lo.x, hi.y - lo.y, hi.z - lo.z].map(Length::from_mm);
    purse.make(cx, |cx| block(&fr, size, cx).map(|m| m.body))
}

/// What a side holds of the box.
enum Piece {
    /// Nothing of it (a round wholly past its apex).
    Empty,
    /// A solid covering the side's part of the box.
    Solid(Brep),
}

/// A solid holding exactly the side `s`'s part of the box `bx` (of half-diagonal `big`);
/// a solid that does not build is [`unmade`], a Boolean's refusal [`boolean_err`].
fn side_solid(
    s: Side,
    bx: &Extent3d,
    big: f64,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Piece, OffsetError> {
    match s {
        Side::Plane { p, n } => {
            let fr = frame_along(p, -n).ok_or_else(unmade)?;
            let (x, y) = (fr.x().as_vec(), fr.y().as_vec());
            let fr = Frame::new(p - x * big - y * big, -n, x).ok_or_else(unmade)?;
            let size = Length::from_mm(2.0 * big);
            purse.make(cx, |cx| {
                block(&fr, [size; 3], cx).map(|m| Piece::Solid(m.body))
            })
        }
        Side::Round {
            o,
            z,
            r0,
            k,
            inside,
            own,
        } => {
            let (lo, hi) = (bx.min(), bx.max());
            let mut v = [f64::INFINITY, f64::NEG_INFINITY];
            for i in 0..8 {
                let c = Point3::new(
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                );
                let a = (c - o).dot(z);
                v = [v[0].min(a), v[1].max(a)];
            }
            let (mut a, mut b) = (v[0] - 1.0, v[1] + 1.0);
            let r = |t: f64| r0 + k * t;
            let floor = cx.doc.resolution().zone().mm();
            // Keep the nappe where the radius is positive; an end at the apex is a point.
            let mut apex = [false; 2];
            if k != 0.0 {
                let va = -r0 / k;
                if va > a && va < b {
                    if k > 0.0 {
                        a = va;
                        apex[0] = true;
                    } else {
                        b = va;
                        apex[1] = true;
                    }
                }
            }
            let inner = if r(a).max(r(b)) <= floor || b - a <= floor {
                None
            } else {
                let fr = match own {
                    Some(f) => Frame::new(o + z * a, z, f.x().as_vec()).ok_or_else(unmade)?,
                    None => frame_along(o + z * a, z).ok_or_else(unmade)?,
                };
                let h = Length::from_mm(b - a);
                let made = if k == 0.0 {
                    purse.make(cx, |cx| {
                        cylinder(&fr, Length::from_mm(r0), h, cx).map(|m| m.body)
                    })?
                } else {
                    let end = |t: f64, at: bool| Length::from_mm(if at { 0.0 } else { r(t) });
                    let ends = [end(a, apex[0]), end(b, apex[1])];
                    purse.make(cx, |cx| cone(&fr, ends, h, cx).map(|m| m.body))?
                };
                Some(made)
            };
            held(inner, inside, bx, purse, cx)
        }
        Side::Ball { o, r, inside, own } => {
            let inner = if r <= cx.doc.resolution().zone().mm() {
                None
            } else {
                let fr = match own {
                    Some(f) => f,
                    None => frame_along(o, Vec3::new(0.0, 0.0, 1.0)).ok_or_else(unmade)?,
                };
                let r = Length::from_mm(r);
                Some(purse.make(cx, |cx| sphere(&fr, r, cx).map(|m| m.body))?)
            };
            held(inner, inside, bx, purse, cx)
        }
        Side::Ring {
            o,
            z,
            major,
            minor,
            inside,
            own,
        } => {
            let inner = if minor <= cx.doc.resolution().zone().mm() {
                None
            } else {
                let fr = match own {
                    Some(f) => f,
                    None => frame_along(o, z).ok_or_else(unmade)?,
                };
                let [major, minor] = [major, minor].map(Length::from_mm);
                Some(purse.make(cx, |cx| torus(&fr, major, minor, cx).map(|m| m.body))?)
            };
            held(inner, inside, bx, purse, cx)
        }
    }
}

/// The part of the box `bx` inside the solid `inner` (`None` when it is empty), or outside it.
fn held(
    inner: Option<Brep>,
    inside: bool,
    bx: &Extent3d,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Piece, OffsetError> {
    match (inside, inner) {
        (true, None) => Ok(Piece::Empty),
        (true, Some(s)) => Ok(Piece::Solid(s)),
        (false, None) => box_solid(bx, purse, cx).map(Piece::Solid),
        (false, Some(s)) => {
            let all = box_solid(bx, purse, cx)?;
            let (body, _) = purse.boolean(&all, &s, BooleanOp::Subtract, cx)?;
            Ok(Piece::Solid(body))
        }
    }
}

/// Points of a body's boundary, each with its accuracy: the vertices and the edges' middles.
///
/// They only ever refuse. One strictly inside every side of a term has a neighbourhood in
/// the term, and the body's complement enters it: the term is not inside the body. One
/// outside every term is body the terms do not cover. Each is past its accuracy and twice
/// the resolution, so the Booleans of the certificate would leave a remainder there too.
struct Samples(Vec<(Point3, f64)>);

impl Samples {
    fn of(body: &Brep) -> Self {
        let tol = 2.0 * body.resolution().zone().mm();
        let mut at: Vec<(Point3, f64)> = body
            .vertices()
            .map(|v| {
                (
                    v.point(),
                    tol + v.accuracy().map_or(0.0, |r| r.acc.length().mm()),
                )
            })
            .collect();
        at.extend(body.edges().filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let acc = tol + e.accuracy().map_or(0.0, |r| r.acc.length().mm());
            Some((curve.point(interval.mid()), acc))
        }));
        Self(at)
    }

    /// Whether a point lies strictly inside every side of the term.
    fn leave(
        &self,
        term: &[Side],
        purse: &mut Purse<'_>,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        for &(q, m) in &self.0 {
            purse.pay(stop, term.len())?;
            if term.iter().all(|s| s.depth(q) > m) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether every point lies in one of `terms`, to its margin.
    fn covered(
        &self,
        terms: &[(Vec<usize>, Vec<Side>)],
        purse: &mut Purse<'_>,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        for &(q, m) in &self.0 {
            let mut held = false;
            for (_, t) in terms {
                purse.pay(stop, t.len())?;
                held = t.iter().all(|s| s.depth(q) >= -m);
                if held {
                    break;
                }
            }
            if !held {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// The intersection of `sides` with the box, with its Boolean work; `Ok(None)` when it is
/// empty.
///
/// # Errors
///
/// A side's solid that does not build ([`unmade`], [`made_err`]) or a Boolean's refusal
/// ([`boolean_err`]).
fn term(
    sides: &[Side],
    bx: &Extent3d,
    big: f64,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let mut acc = box_solid(bx, purse, cx)?;
    for &s in sides {
        let solid = match side_solid(s, bx, big, purse, cx)? {
            Piece::Empty => return Ok(None),
            Piece::Solid(b) => b,
        };
        let (both, _) = purse.boolean(&acc, &solid, BooleanOp::Intersect, cx)?;
        if empty(&both) {
            return Ok(None);
        }
        acc = both;
    }
    Ok(Some(acc))
}

fn empty(b: &Brep) -> bool {
    b.faces().len() == 0
}

/// The union of `terms`, each a list of sides, in the box (`None` when every one is empty).
///
/// # Errors
///
/// As [`term`], or the Boolean's refusal ([`boolean_err`]).
fn union_of(
    terms: &[Vec<Side>],
    bx: &Extent3d,
    big: f64,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let mut acc: Option<Brep> = None;
    for t in terms {
        let Some(solid) = term(t, bx, big, purse, cx)? else {
            continue;
        };
        acc = Some(match acc {
            None => solid,
            Some(prev) => purse.boolean(&prev, &solid, BooleanOp::Union, cx)?.0,
        });
    }
    Ok(acc)
}

/// The shell of `body` by the inward wall `t < 0` with `opened` faces open, read as a union
/// of terms of its faces' sides (module docs); `None` when the reading is not proved. `spent` grows by
/// all it did, whatever it answers: where it makes no shell its own work is noted in the scratch too,
/// as no report carries it.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads, the certificate and the cavity's Booleans.
pub(crate) fn by_terms(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    t: f64,
    spent: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let (made, did) = on_own_budget(cx, |purse, cx| {
        sampled(body, opened, outer, t, Samples::of, purse, cx)
    });
    *spent = spent.saturating_add(did);
    made
}

/// `f` with a purse of its own budget, and all it did. Where it makes nothing its own work is noted in
/// the scratch, as no report carries it.
fn on_own_budget<T>(
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Purse<'_>, &mut Cx<'_>) -> Result<Option<T>, OffsetError>,
) -> (Result<Option<T>, OffsetError>, u64) {
    let mut budget = cx.budget();
    let mut purse = Purse::new(&mut budget, false);
    let made = f(&mut purse, cx);
    if !matches!(made, Ok(Some(_))) {
        purse.lost(cx);
    }
    let did = purse.spent();
    (made, did)
}

/// [`by_terms`] of a body it does not read: with more concave pairs, or with open planes in them
/// (module docs). For a shell every other route refused. All of it is on `budget`, which holds what
/// was spent before. Where it makes none, its own work is noted in the scratch, as no report
/// carries it.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`], and any step's defect.
pub(crate) fn by_more_terms(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    t: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let before = budget.used();
    let made = by_two_terms(body, opened, outer, t, Purse::new(budget, true), cx);
    if !matches!(made, Ok(Some(_))) {
        cx.scratch
            .note_unreported(budget.used().saturating_sub(before));
    }
    made
}

/// [`by_more_terms`] with its `purse`.
fn by_two_terms(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    t: f64,
    mut purse: Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let read = read(body, opened, (t, Reach::More), Samples::of, &mut purse, cx)?;
    let Some(reading) = read else {
        return Ok(None);
    };
    purse.pay(cx.stop, reading.sides.len())?;
    let at = reading.standing(t);
    let Some(two) = two_terms(body, &reading, &at, t, &mut purse, cx)? else {
        return Ok(None);
    };
    purse.pay(cx.stop, two[0].len() + two[1].len())?;
    let moved = two.map(|ids| reading.drawn(ids, &at));
    let cavity = union_of(&moved, &reading.bx, reading.big, &mut purse, cx);
    let Some(Some(cavity)) = purse.unproved(cavity)? else {
        return Ok(None);
    };
    if !still_joined(&cavity, &reading, two, &at, &mut purse, cx.stop)? {
        return Ok(None);
    }
    less_cavity(outer, &cavity, &mut purse, cx)
}

/// Two of the reading's terms that are the body and whose cavity is [`whole`]: the first such, in
/// their order.
fn two_terms<'r>(
    body: &Brep,
    reading: &'r Reading,
    at: &[Option<Side>],
    t: f64,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<[&'r [usize]; 2]>, OffsetError> {
    let mut past = BTreeMap::new();
    for (i, a) in reading.kept.iter().enumerate() {
        for b in reading.kept.iter().skip(i + 1) {
            purse.pay(cx.stop, a.len() + b.len())?;
            let list = [a, b].map(|ids| {
                let own = ids.iter().filter_map(|&i| reading.sides.get(i).copied());
                (ids.clone(), own.collect::<Vec<_>>())
            });
            if !reading.samples.covered(&list, purse, cx.stop)? {
                continue;
            }
            // with others beside them, these two are not proved to be the body yet
            if reading.kept.len() > 2 {
                let rest = beyond(body, &list, reading, purse, cx);
                if purse.unproved(rest)? != Some(false) {
                    continue;
                }
            }
            let two = [a.as_slice(), b.as_slice()];
            if whole(body, reading, two, at, t, &mut past, purse, cx)? {
                return Ok(Some(two));
            }
        }
    }
    Ok(None)
}

/// Whether anything of the body lies outside every one of `terms`.
fn beyond(
    body: &Brep,
    terms: &[(Vec<usize>, Vec<Side>)],
    reading: &Reading,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let mut rest: Option<Brep> = None;
    for (_, list) in terms {
        let Some(solid) = term(list, &reading.bx, reading.big, purse, cx)? else {
            continue;
        };
        let left = rest.as_ref().unwrap_or(body);
        let (left, _) = purse.boolean(left, &solid, BooleanOp::Subtract, cx)?;
        if empty(&left) {
            return Ok(false);
        }
        rest = Some(left);
    }
    Ok(true)
}

/// Whether the cavity of the terms `two`, which are the body, is shown to leave nothing out and to
/// keep the wall from every closed face (module docs, **More terms**). `past` holds the boxes of the
/// body past a side, as they are read. `false` is no fault found, only no proof.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`] or a step's defect.
#[expect(
    clippy::too_many_arguments,
    reason = "a reading, where it stands, and what it spends"
)]
fn whole(
    body: &Brep,
    reading: &Reading,
    two: [&[usize]; 2],
    at: &[Option<Side>],
    t: f64,
    past: &mut BTreeMap<usize, Option<Extent3d>>,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let tol = body.resolution().zone().mm();
    let open = |i: usize| reading.open.contains(&i);
    // the terms' sides are in rising order
    let holds = two.map(|ids| move |i: usize| ids.binary_search(&i).is_ok());
    let all = || 0..reading.sides.len();
    for g in all().filter(|&g| open(g)) {
        purse.pay(cx.stop, 2 * reading.sides.len())?;
        for s in all().filter(|&s| !open(s)) {
            let beside = holds.iter().any(|h| h(g) && h(s));
            let (Some(opening), Some(wall)) = (reading.sides.get(g), reading.sides.get(s)) else {
                return Ok(false);
            };
            if !beside || !wall.may_end_before(opening, -t, tol) {
                continue;
            }
            // the way stays in its own term, which the opening may hold whole without its own side
            for ids in
                (two.iter()).filter(|ids| [g, s].iter().all(|i| ids.binary_search(i).is_ok()))
            {
                let rest = past_opening(reading, ids, g, purse, cx);
                if purse.unproved(rest)? != Some(false) {
                    return Ok(false);
                }
            }
        }
    }
    let [in_a, in_b] = holds;
    let stood = two.map(|ids| {
        let own = ids.iter().filter_map(|&i| reading.sides.get(i).copied());
        own.collect::<Vec<_>>()
    });
    let [only_a, only_b] = alone(two, |units| purse.pay(cx.stop, units))?;
    for &p in &only_a {
        for &q in &only_b {
            purse.pay(cx.stop, 1)?;
            if open(p) && open(q) || reading.joined(p, q) {
                continue;
            }
            for i in [p, q] {
                if let std::collections::btree_map::Entry::Vacant(place) = past.entry(i) {
                    let read = box_past(body, reading, i, purse, cx);
                    let Some(read) = purse.unproved(read)? else {
                        return Ok(false);
                    };
                    place.insert(read);
                }
            }
            let over = |i: usize| past.get(&i).copied().flatten();
            for (g, s) in [(p, q), (q, p)] {
                let (true, false, Some(over)) = (open(g), open(s), over(g)) else {
                    continue;
                };
                for (&f, &i) in &reading.of_face {
                    purse.pay(cx.stop, 1)?;
                    let clear = || {
                        let face = body.face(f).and_then(Face::bounding_box);
                        face.is_some_and(|b| b.are_disjoint(&over, 0.0))
                    };
                    if i == s && !clear() {
                        return Ok(false);
                    }
                }
            }
            let (Some(a), Some(b)) = (over(p), over(q)) else {
                continue;
            };
            // what meets either of them, and so holds the point
            let mut sides = Vec::new();
            for i in all() {
                purse.pay(cx.stop, 1)?;
                let stands = if open(i) {
                    reading.sides.get(i).copied()
                } else {
                    at.get(i).copied().flatten()
                };
                let Some(side) = stands else {
                    return Ok(false);
                };
                if i == p || i == q {
                    sides.push(side.flipped());
                } else if in_b(i) && !in_a(i) && reading.joined(p, i)
                    || in_a(i) && !in_b(i) && reading.joined(q, i)
                {
                    sides.push(side);
                }
            }
            let left = missed(body, &stood, &sides, [a, b], -t, reading.big, purse, cx);
            if purse.unproved(left)? != Some(false) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The sides of each term that the other has not, each term's in rising order: one walk of the two,
/// paid as it goes.
fn alone(
    [a, b]: [&[usize]; 2],
    mut pay: impl FnMut(usize) -> Result<(), OffsetError>,
) -> Result<[Vec<usize>; 2], OffsetError> {
    let mut out = [Vec::new(), Vec::new()];
    let (mut i, mut j) = (0, 0);
    loop {
        pay(1)?;
        let order = match (a.get(i), b.get(j)) {
            (None, None) => return Ok(out),
            (Some(_), None) => Ordering::Less,
            (None, Some(_)) => Ordering::Greater,
            (Some(p), Some(q)) => p.cmp(q),
        };
        if order == Ordering::Less {
            out[0].extend(a.get(i));
        } else if order == Ordering::Greater {
            out[1].extend(b.get(j));
        }
        i += usize::from(order != Ordering::Greater);
        j += usize::from(order != Ordering::Less);
    }
}

/// Whether two of `sides` answer `apart`, up to the first that do. The pairs are paid for before;
/// `poll` is asked at each side's row of them.
fn two_apart(
    sides: &[Side],
    apart: impl Fn(&Side, &Side) -> bool,
    mut poll: impl FnMut() -> Result<(), OffsetError>,
) -> Result<bool, OffsetError> {
    for (i, a) in sides.iter().enumerate() {
        poll()?;
        if sides.iter().skip(i + 1).any(|b| apart(a, b)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Pays for the first reading of `face`'s boxes, which takes its trims whole: each use, and the
/// numbers its pcurve holds.
pub(crate) fn pay_trims(
    face: Face<'_>,
    mut pay: impl FnMut(usize) -> Result<(), OffsetError>,
) -> Result<(), OffsetError> {
    for l in &face.record().loops {
        pay(1)?;
        for u in &l.uses {
            pay(match &u.geom {
                UseGeom::Pcurve { curve, interval } => match curve {
                    Curve2::Nurbs(net) => net.points().len(),
                    Curve2::OnChart(c) => 1 + c.spans_over(interval.min(), interval.max()),
                    _ => 1,
                },
                UseGeom::Point(_) => 1,
            })?;
        }
    }
    Ok(())
}

/// Whether the term `ids` without its open side `g` has anything past that side.
fn past_opening(
    reading: &Reading,
    ids: &[usize],
    g: usize,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let opening = *reading.sides.get(g).ok_or_else(unmade)?;
    let others = ids.iter().filter(|&&i| i != g);
    let rest: Vec<Side> = others
        .filter_map(|&i| reading.sides.get(i).copied())
        .collect();
    let Some(rest) = term(&rest, &reading.bx, reading.big, purse, cx)? else {
        return Ok(false);
    };
    Ok(
        match side_solid(opening, &reading.bx, reading.big, purse, cx)? {
            Piece::Empty => true,
            Piece::Solid(held) => !empty(&purse.boolean(&rest, &held, BooleanOp::Subtract, cx)?.0),
        },
    )
}

/// The box of what `body` has past the side `i`; `None` where it has nothing there.
fn box_past(
    body: &Brep,
    reading: &Reading,
    i: usize,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Extent3d>, OffsetError> {
    let side = *reading.sides.get(i).ok_or_else(unmade)?;
    let rest = match side_solid(side, &reading.bx, reading.big, purse, cx)? {
        Piece::Empty => return Ok(Some(reading.bx)),
        Piece::Solid(held) => purse.boolean(body, &held, BooleanOp::Subtract, cx)?.0,
    };
    if empty(&rest) {
        return Ok(None);
    }
    Ok(Some(rest.bounding_box().unwrap_or(reading.bx)))
}

/// The most boxes [`hollow_box`] looks at.
const MAX_BOXES: usize = 1 << 14;

/// Whether no point of the box `near` that lies in one of `terms` and within `t` of both is `deep`
/// or more inside every one of `sides`: `Some(false)` where one was found, `None` for no answer
/// within [`MAX_BOXES`]. The box is halved, the largest parts first, until each part is out by its
/// middle: no side's depth changes faster than the place does, and the sum of two that face each
/// other hardly at all ([`Side::apart_all_over`]). The Boolean has no answer where the sides only
/// touch, as those of two like bars do in the plane between them.
fn hollow_box(
    near: Extent3d,
    sides: &[Side],
    terms: &[Vec<Side>; 2],
    (t, deep): (f64, f64),
    purse: &mut Purse<'_>,
    stop: &Stop,
) -> Result<Option<bool>, OffsetError> {
    let mut left = VecDeque::from([(near.min().to_vec(), near.max().to_vec())]);
    let far = near.min().to_vec().length() + near.max().to_vec().length();
    let size = |s: &Side| match *s {
        Side::Plane { p, .. } => p.to_vec().length(),
        Side::Round { o, r0, .. } => o.to_vec().length() + r0.abs(),
        Side::Ball { o, r, .. } => o.to_vec().length() + r,
        Side::Ring { o, major, .. } => o.to_vec().length() + major,
    };
    let sizes = sides.iter().chain(terms.iter().flatten()).map(size);
    let slack = 64.0 * f64::EPSILON * sizes.fold(far, f64::max);
    if (8.0 * slack).partial_cmp(&deep) != Some(Ordering::Less) {
        return Ok(None);
    }
    for _ in 0..MAX_BOXES {
        let Some((lo, hi)) = left.pop_front() else {
            return Ok(Some(true));
        };
        purse.pay(
            stop,
            1 + sides.len() * sides.len() + terms.iter().map(Vec::len).sum::<usize>(),
        )?;
        let mid = (lo + hi) * 0.5;
        let c = Point3::new(mid.x, mid.y, mid.z);
        let reach = 0.5 * (hi - lo).length() + slack;
        if sides.iter().any(|s| s.depth(c) + reach < deep)
            || (terms.iter()).all(|one| one.iter().any(|s| s.depth(c) + reach < 0.0))
            || (terms.iter().flatten()).any(|s| s.depth(c) + reach < -t)
        {
            continue;
        }
        if sides.iter().all(|s| s.depth(c) >= deep)
            && (terms.iter()).any(|one| one.iter().all(|s| s.depth(c) >= 0.0))
            && (terms.iter().flatten()).all(|s| s.depth(c) >= -t)
        {
            return Ok(Some(false));
        }
        // the sum of two depths is off by less than the slack of each
        let apart = |a: &Side, b: &Side| a.apart_all_over(b, c, reach, 2.0 * (deep - slack));
        if two_apart(sides, apart, || {
            stop.check().map_err(|_| OffsetError::Stopped)
        })? {
            continue;
        }
        let d = hi - lo;
        let (mut below, mut above) = (hi, lo);
        if d.x >= d.y && d.x >= d.z {
            (below.x, above.x) = (mid.x, mid.x);
        } else if d.y >= d.z {
            (below.y, above.y) = (mid.y, mid.y);
        } else {
            (below.z, above.z) = (mid.z, mid.z);
        }
        left.extend([(lo, below), (above, hi)]);
    }
    Ok(None)
}

/// Whether the body, which is `terms`, may have a point inside every one of `sides` and within `t`
/// of both boxes, of the body past a side of the one term and past a side of the other: more than a
/// quarter of the resolution inside, as what is thinner than the resolution goes. What is past a
/// side of the one term is in the other, so such a point is within `t` of both.
#[expect(
    clippy::too_many_arguments,
    reason = "a body in both its readings, a region, and what it spends"
)]
fn missed(
    body: &Brep,
    terms: &[Vec<Side>; 2],
    sides: &[Side],
    over: [Extent3d; 2],
    t: f64,
    big: f64,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let zone = body.resolution().zone().mm();
    // the common part of the two boxes, each grown by `by`: `None` where there is none
    let common = |by: f64| {
        let [Some(a), Some(b)] = over.map(|b| b.expanded(by)) else {
            return Some(None);
        };
        if a.are_disjoint(&b, 0.0) {
            return None;
        }
        let lo = |a: f64, b: f64| a.max(b);
        let hi = |a: f64, b: f64| a.min(b);
        Some(Extent3d::from_corners(
            Point3::new(
                lo(a.min().x, b.min().x),
                lo(a.min().y, b.min().y),
                lo(a.min().z, b.min().z),
            ),
            Point3::new(
                hi(a.max().x, b.max().x),
                hi(a.max().y, b.max().y),
                hi(a.max().z, b.max().z),
            ),
        ))
    };
    // a little more than `t`, so that the box is never too thin to build
    let Some(wide) = common(t + 8.0 * zone) else {
        return Ok(false);
    };
    if let Some(Some(near)) = common(t)
        && let Some(none) = hollow_box(near, sides, terms, (t, 0.25 * zone), purse, cx.stop)?
    {
        return Ok(!none);
    }
    let Some(near) = wide else {
        return Ok(true);
    };
    let Some(solid) = term(sides, &near, big, purse, cx)? else {
        return Ok(false);
    };
    let (left, _) = purse.boolean(body, &solid, BooleanOp::Intersect, cx)?;
    Ok(!empty(&left))
}

/// Whether the closed sides of the two terms that meet in a concave edge of the body, one of them
/// round, meet in one of `cavity` too, where they stand: else their moved faces have parted, and
/// there is no corner between them.
fn still_joined(
    cavity: &Brep,
    reading: &Reading,
    [a, b]: [&[usize]; 2],
    at: &[Option<Side>],
    purse: &mut Purse<'_>,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let tol = cavity.resolution().zone().mm();
    let flat = |i: usize| matches!(reading.sides.get(i), Some(Side::Plane { .. }));
    let side = |i: usize| at.get(i).copied().flatten();
    // the cavity's faces' sides, read once, for the first pair that asks
    let mut stands: Option<BTreeMap<FaceId, Option<Side>>> = None;
    for &(p, q) in &reading.pairs {
        purse.pay(stop, 1 + a.len() + b.len())?;
        let apart = [(p, q), (q, p)]
            .iter()
            .any(|(p, q)| a.contains(p) && !b.contains(p) && b.contains(q) && !a.contains(q));
        if !apart || reading.open.contains(&p) || reading.open.contains(&q) || flat(p) && flat(q) {
            continue;
        }
        let (Some(p), Some(q)) = (side(p), side(q)) else {
            return Ok(false);
        };
        let stands = match &mut stands {
            Some(read) => read,
            none @ None => {
                let mut read = BTreeMap::new();
                for f in cavity.faces() {
                    pay_trims(f, |units| purse.pay(stop, units))?;
                    read.insert(f.id(), side_of(f));
                }
                none.insert(read)
            }
        };
        let mut found = false;
        for edge in cavity.edges() {
            purse.pay(stop, 1)?;
            let faces = cavity.edge_face_pair(edge.id());
            let on = faces.map(|f| f.map(|f| stands.get(&f).copied().flatten()));
            let Some([Some(f), Some(g)]) = on else {
                continue;
            };
            if (f.same(&p, tol) && g.same(&q, tol) || f.same(&q, tol) && g.same(&p, tol))
                && bend(cavity, edge.id(), purse.budget, stop)? == Some(Bend::Concave)
            {
                found = true;
                break;
            }
        }
        if !found {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `body` read as the union of the kept terms of its faces' sides (module docs) with `opened`
/// faces open, for the inward wall `t < 0`, where every side is a plane: its sides, each term
/// as a convex piece of them and the concave pairs ([`crate::reach::Pieces`]), for the reach
/// of its extended offset, measured whole (row PF6299: an L prism's legs, whose walls meet
/// together). `None` where the reading is not proved, the body is one term (convex:
/// `crate::reach::convex_reach` reads it) or a side is not a plane.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads and the
/// certificate's Booleans.
pub(crate) fn plane_pieces(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<crate::reach::Pieces>, OffsetError> {
    if !body
        .faces()
        .all(|f| matches!(f.surface(), Surface::Plane(_)))
    {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let mut purse = Purse::new(&mut budget, false);
    let read = read(body, opened, (t, Reach::Few), Samples::of, &mut purse, cx);
    // what it answers has no report either
    purse.lost(cx);
    let Some(Reading {
        sides,
        of_face,
        joins,
        pairs,
        kept,
        ..
    }) = read?
    else {
        return Ok(None);
    };
    if joins == 0 {
        return Ok(None);
    }
    let sides: Option<Vec<crate::reach::PlaneSide>> = sides
        .iter()
        .enumerate()
        .map(|(i, s)| match *s {
            Side::Plane { p, n } => Some((
                n,
                p.to_vec(),
                of_face
                    .iter()
                    .filter(|&(_, &j)| j == i)
                    .map(|(&f, _)| f)
                    .collect(),
            )),
            _ => None,
        })
        .collect();
    Ok(sides.map(|sides| crate::reach::Pieces {
        sides,
        terms: kept,
        pairs,
    }))
}

/// A body proved to be the union of the kept terms of its faces' sides (module docs).
struct Reading {
    /// The sides, each once.
    sides: Vec<Side>,
    /// Each face's side.
    of_face: BTreeMap<FaceId, usize>,
    /// The open faces' sides, and those among them that meet another open side in a concave edge
    /// (kept un-moved in each term that holds them, rather than dropped, so one term's cavity
    /// cannot reach past its opening into another term's wall).
    open: BTreeSet<usize>,
    concave_open: BTreeSet<usize>,
    /// The concave side pairs: none for a body that is the intersection of its sides.
    joins: usize,
    /// The concave side pairs, by side.
    pairs: Vec<(usize, usize)>,
    /// The terms proved inside the body that cover it, by side.
    kept: Vec<Vec<usize>>,
    /// The concave pairs whose moved sides part, each with its section ([`neck`]): the cavity needs the
    /// way between them.
    necks: Vec<(usize, usize, neck::Section)>,
    /// The wall.
    wall: f64,
    /// The points the terms were tried on.
    samples: Samples,
    /// The box every term is read in, past the wall.
    bx: Extent3d,
    /// Twice the box's diagonal: a plane side's block.
    big: f64,
}

/// `body` with its nets that are tori written as such, every id kept; `None` where there are none, or
/// geometry promotion is disabled. The other kinds are read before the shell starts.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`].
// perf: one reading of each net, for a body with nets that the offset refused.
fn on_tori(body: &Brep, budget: &mut Budget, cx: &Cx<'_>) -> Result<Option<Brep>, OffsetError> {
    pay(budget, cx.stop, body.faces().len())?;
    let nets: BTreeSet<FaceId> = (body.faces())
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .map(Face::id)
        .collect();
    if nets.is_empty() || !cx.promotes() {
        return Ok(None);
    }
    let proofs = cx.settings.proofs;
    let made = scx_boolean::with_rounds(body, &nets, cx.doc, proofs, budget, cx.stop);
    made.or_else(|e| OffsetError::of_spent(e.kind()).map_or(Ok(None), Err))
}

/// [`by_terms`] with the points tried before the certificate, which alone accepts.
fn sampled(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    t: f64,
    samples: fn(&Brep) -> Samples,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let rings = on_tori(body, purse.budget, cx)?;
    let body = rings.as_ref().unwrap_or(body);
    let Some(reading) = read(body, opened, (t, Reach::Few), samples, purse, cx)? else {
        return Ok(None);
    };
    let at = reading.standing(t);
    let moved: Vec<Vec<Side>> = (reading.kept.iter())
        .map(|ids| reading.drawn(ids, &at))
        .collect();
    // No cavity: the wall fills the body; left to the caller's refusal, as is a cavity or
    // difference whose Boolean refuses (the stop and the budget are passed on).
    let cavity = reading.cavity(body, &moved, &at, purse, cx);
    let Some(Some(cavity)) = purse.unproved(cavity)? else {
        return Ok(None);
    };
    less_cavity(outer, &cavity, purse, cx)
}

/// The shell: the outer body less `cavity`.
fn less_cavity(
    outer: Outer<'_>,
    cavity: &Brep,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let made = purse.boolean(outer.body, cavity, BooleanOp::Subtract, cx);
    let Some((body, changes)) = purse.unproved(made)? else {
        return Ok(None);
    };
    Ok(Some(Done::new(body, changes, purse.reported())))
}

impl Reading {
    /// Where each side stands in the cavity (`None`: it is not there): the closed sides moved by the
    /// wall, an open side that holds the whole body dropped, and an open side meeting another side
    /// in a concave edge kept un-moved, so its term's cavity opens cleanly through it without entering
    /// another term's wall. With a sphere the cavity then runs on over the ball's far side past the
    /// opening; it is the same in the body (every term, so the body, is inside the open plane). The
    /// open plane was moved out by the wall here while the Boolean refused that union (PF763).
    fn standing(&self, t: f64) -> Vec<Option<Side>> {
        (self.sides.iter().enumerate())
            .map(
                |(i, s)| match (self.concave_open.contains(&i), self.open.contains(&i)) {
                    (true, _) => Some(*s),
                    (false, true) => None,
                    (false, false) => Some(s.moved(-t)),
                },
            )
            .collect()
    }

    /// The union of the kept terms, `moved`, and of those with both sides of a concave pair that add to it,
    /// their sides standing as `at` has them; `None` where there is nothing in it, or where a way between
    /// two terms is not built ([`neck`]).
    ///
    /// # Errors
    ///
    /// As [`union_of`]; so too where the place in `body` of a term that would add to it is not decided.
    fn cavity(
        &self,
        body: &Brep,
        moved: &[Vec<Side>],
        at: &[Option<Side>],
        purse: &mut Purse<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, OffsetError> {
        let made = if self.necks.is_empty() {
            union_of(moved, &self.bx, self.big, purse, cx)?
        } else {
            // The ways come before the later terms: two terms that only touch meet inside one.
            let mut acc = None;
            for (i, sides) in moved.iter().enumerate() {
                if let Some(solid) = term(sides, &self.bx, self.big, purse, cx)? {
                    acc = Some(match acc {
                        None => solid,
                        Some(prev) => purse.boolean(&prev, &solid, BooleanOp::Union, cx)?.0,
                    });
                }
                if let (0, Some(first)) = (i, &acc) {
                    let Some(with) = self.with_necks(first.clone(), body, at, purse, cx)? else {
                        return Ok(None);
                    };
                    acc = Some(with);
                }
            }
            acc
        };
        if self.pairs.is_empty() {
            return Ok(made);
        }
        purse.on_the_rest(cx, |purse, cx| self.widened(made, body, at, purse, cx))
    }

    /// The cavity `acc` with the terms that keep both sides of a concave pair and add to it.
    ///
    /// # Errors
    ///
    /// As [`Self::cavity`].
    fn widened(
        &self,
        mut acc: Option<Brep>,
        body: &Brep,
        at: &[Option<Side>],
        purse: &mut Purse<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, OffsetError> {
        let wider = self.wider(purse, cx)?;
        let mut taken: Vec<&[usize]> = Vec::new();
        // perf: a term of both sides of a pair costs its own Booleans and one against the cavity, also
        // where it adds nothing.
        for ids in &wider {
            // Inside a taken term it is so moved as well.
            if holds_one(&taken, ids, purse, cx.stop)? {
                continue;
            }
            purse.pay(cx.stop, 1)?;
            cx.trace.event(Event::Phase(TRIAL));
            if self.adds(ids, &mut acc, body, at, purse, cx)? {
                taken.push(ids);
            }
            cx.trace.event(Event::Phase(TRIED));
        }
        Ok(acc)
    }

    /// The terms with both sides of a concave pair that no point tried shows outside the body and that lie in
    /// no kept one, the one of fewest sides first; not proved.
    fn wider(&self, purse: &mut Purse<'_>, cx: &Cx<'_>) -> Result<Vec<Vec<usize>>, OffsetError> {
        // At most 3^4 sets of sides.
        let sets = (self.pairs.iter()).fold(1_usize, |n, _| n.saturating_mul(3));
        purse.pay(cx.stop, sets)?;
        let mut wider: Vec<Vec<usize>> = Vec::new();
        for d in choices_with_both(&self.pairs) {
            purse.pay(cx.stop, self.sides.len())?;
            cx.trace.event(Event::Phase(SCREEN));
            let held = self.sides.iter().copied().enumerate();
            let (ids, list): (Vec<usize>, Vec<Side>) = held.filter(|(i, _)| !d.contains(i)).unzip();
            // Inside a kept term it is so moved as well.
            if !holds_one(&self.kept, &ids, purse, cx.stop)?
                && !self.samples.leave(&list, purse, cx.stop)?
            {
                wider.push(ids);
            }
        }
        wider.sort_by_key(Vec::len);
        Ok(wider)
    }

    /// Whether the term of the sides `ids` adds to the cavity `acc` and is proved inside `body`; it is then in
    /// `acc`.
    fn adds(
        &self,
        ids: &[usize],
        acc: &mut Option<Brep>,
        body: &Brep,
        at: &[Option<Side>],
        purse: &mut Purse<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<bool, OffsetError> {
        let Some(solid) = term(&self.drawn(ids, at), &self.bx, self.big, purse, cx)? else {
            return Ok(false);
        };
        if let Some(cavity) = &*acc {
            let (more, _) = purse.boolean(&solid, cavity, BooleanOp::Subtract, cx)?;
            if empty(&more) {
                return Ok(false);
            }
        }
        let stand: Vec<Side> = (ids.iter())
            .filter_map(|&i| self.sides.get(i).copied())
            .collect();
        let Some(whole) = term(&stand, &self.bx, self.big, purse, cx)? else {
            return Ok(false);
        };
        let (out, _) = purse.boolean(&whole, body, BooleanOp::Subtract, cx)?;
        if !empty(&out) {
            return Ok(false);
        }
        *acc = Some(match acc.take() {
            None => solid,
            Some(prev) => purse.boolean(&prev, &solid, BooleanOp::Union, cx)?.0,
        });
        Ok(true)
    }

    /// The sides `ids` where `at` has them.
    #[expect(clippy::unused_self, reason = "the numbers are this reading's")]
    fn drawn(&self, ids: &[usize], at: &[Option<Side>]) -> Vec<Side> {
        (ids.iter())
            .filter_map(|&i| at.get(i).copied().flatten())
            .collect()
    }

    /// Whether the sides `a` and `b` meet in a concave edge of the body.
    fn joined(&self, a: usize, b: usize) -> bool {
        self.pairs.binary_search(&(a.min(b), a.max(b))).is_ok()
    }
}

/// Every face of `body` offset inward by `d < 0` with [`crate::Join::Extend`], where `body`
/// is proved to be the intersection of its faces' sides (module docs: no concave join, a
/// sphere among the sides, as for [`by_terms`]): with every edge convex, the extended offset
/// is the intersection of the sides each moved by the wall into its material (PF1947). That
/// holds through any change of topology the moved faces make (the inset sides of a block in
/// a ball meeting again across the ball's band, #25013), where the face-by-face join
/// refuses; the pin's solid offset builds the same body by splitting the loop that crosses
/// itself (its `crossing_loops`, PF1948 for the general case). Decided up front from the
/// certificate, never after a refusal of the join.
///
/// `Ok(None)`, and the face-by-face join, only where the route is not taken: the reading is
/// not proved (a Boolean of the certificate that refuses leaves it unproved, as in
/// [`by_terms`]), the body has a concave join, or it is of one side (its own face moved).
/// Once the reading is proved the inset owns the answer: an empty intersection of the moved
/// sides is [`OffsetError::NoSolid`] (the pin's solid offset refuses there too, status
/// 1001), and any failure after the proof is an error, never a fall back to the join.
///
/// The faces' lineage is by the sides: an inset face is the [`Origin::Offset`] of every
/// face of `body` whose side, moved by the wall, it lies on.
///
/// # Errors
///
/// - [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads, the
///   certificate and the moved sides' Booleans;
/// - [`OffsetError::NoSolid`] when the moved sides hold nothing;
/// - [`OffsetError::Boolean`] when a Boolean of the moved sides refuses;
/// - [`OffsetError::Defect`]: a side's solid that does not build, an inset face on no
///   moved side or whose side does not read ([`OffsetDefect::Geometry`]: the box's own
///   face cannot stand in the inset, the box being wider than the body), or the inset not
///   written over the body's records (`crate::regions::transplant`).
pub(crate) fn inset(
    body: &Brep,
    d: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    on_own_budget(cx, |purse, cx| inset_with(body, d, purse, cx)).0
}

/// [`inset`] with its `purse`.
fn inset_with(
    body: &Brep,
    d: f64,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some(Reading {
        sides,
        of_face,
        joins,
        bx,
        big,
        ..
    }) = read(
        body,
        &BTreeSet::new(),
        (d, Reach::Few),
        Samples::of,
        purse,
        cx,
    )?
    else {
        return Ok(None);
    };
    if joins != 0 || sides.len() < 2 {
        return Ok(None);
    }
    let moved: Vec<Side> = sides.iter().map(|s| s.moved(-d)).collect();
    let Some(made) = term(&moved, &bx, big, purse, cx)? else {
        return Err(OffsetError::NoSolid);
    };
    let (brep, changes) = derived(body, &made, &moved, &of_face, &BTreeSet::new(), cx)?;
    Ok(Some(Done::new(brep, changes, purse.reported())))
}

/// `made`, bounded by the sides `moved`, written over `body`'s records: a face is the offset of
/// every face of `body` whose moved side it lies on (`of_face`), or that face itself where it
/// is one of `opened`, left where it is.
///
/// # Errors
///
/// [`OffsetError::Defect`]: a face on no moved side (it would be the box's) or whose side does
/// not read ([`OffsetDefect::Geometry`]), or the body not written (`crate::regions::transplant`).
fn derived(
    body: &Brep,
    made: &Brep,
    moved: &[Side],
    of_face: &BTreeMap<FaceId, usize>,
    opened: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<(Brep, scx_brep::Changes), OffsetError> {
    let tol = body.resolution().zone().mm();
    let mut origins: Vec<(FaceId, Vec<Origin>)> = Vec::new();
    for face in made.faces() {
        let on = side_of(face).ok_or_else(unmade)?;
        let from: Vec<Origin> = of_face
            .iter()
            .filter(|&(_, &i)| moved.get(i).is_some_and(|m| m.same(&on, tol)))
            .map(|(&f, _)| {
                if opened.contains(&f) {
                    Origin::Face(f)
                } else {
                    Origin::Offset(Entity::Face(f))
                }
            })
            .collect();
        if from.is_empty() {
            return Err(unmade());
        }
        origins.push((face.id(), from));
    }
    transplant(body, made, &origins, cx).map_err(OffsetError::Defect)
}

/// The cavity of the inward shell of `body` by the wall `d < 0`, open through the planes
/// `opened`, where `body` is proved to be the union of the kept terms of its faces' sides
/// (module docs): the same union with every closed side moved by the wall and the open ones
/// left where they are. For a caller that knows from the faces that the offset face by face
/// loses one (`crate::landing::rib_closes`), so no offset is tried first.
///
/// `Ok(None)` only where the reading is not proved, or an open face is not a plane. Once it is
/// proved the union owns the answer, as [`inset`]'s term does.
///
/// # Errors
///
/// As [`inset`], the Booleans' being those of the union.
pub(crate) fn cavity(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    d: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let plane = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    if !opened.iter().all(plane) {
        return Ok(None);
    }
    on_own_budget(cx, |purse, cx| cavity_with(body, opened, d, purse, cx)).0
}

/// [`cavity`] with its `purse`.
fn cavity_with(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    d: f64,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some(reading) = read(body, opened, (d, Reach::Few), Samples::of, purse, cx)? else {
        return Ok(None);
    };
    if !reading.necks.is_empty() {
        return Ok(None);
    }
    let moved: Vec<Side> = (reading.sides.iter().enumerate())
        .map(|(i, s)| {
            if reading.open.contains(&i) {
                *s
            } else {
                s.moved(-d)
            }
        })
        .collect();
    let at: Vec<Option<Side>> = moved.iter().copied().map(Some).collect();
    let terms: Vec<Vec<Side>> = (reading.kept.iter())
        .map(|ids| reading.drawn(ids, &at))
        .collect();
    let Some(made) = reading.cavity(body, &terms, &at, purse, cx)? else {
        return Err(OffsetError::NoSolid);
    };
    let (brep, changes) = derived(body, &made, &moved, &reading.of_face, opened, cx)?;
    Ok(Some(Done::new(brep, changes, purse.reported())))
}

/// How far apart two places near `body` may read by the rounding of their coordinates.
fn rounding(body: &Brep) -> f64 {
    body.bounding_box().map_or(0.0, |b| {
        let far = |p: Point3| p.to_vec().length();
        64.0 * f64::EPSILON * far(b.min()).max(far(b.max()))
    })
}

/// `body` read as a union of terms of its faces' sides and certified (module docs), for
/// the inward wall `t < 0` with `opened` faces open; `None` when the reading is not proved.
/// Of the certificate's Booleans `purse` keeps the work alone: they are read for emptiness and their
/// bodies dropped, so what they report is not of the result (a step's report follows its body, row
/// `PF3482`).
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads and the certificate's Booleans.
fn read(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    (t, reach): (f64, Reach),
    samples: fn(&Brep) -> Samples,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Reading>, OffsetError> {
    let more = reach == Reach::More;
    if t >= 0.0 {
        return Ok(None);
    }
    let tol = body.resolution().zone().mm();
    let mut sides: Vec<Side> = Vec::new();
    let mut of_face: BTreeMap<FaceId, usize> = BTreeMap::new();
    for face in body.faces() {
        purse.pay(cx.stop, 1 + sides.len())?;
        if more {
            pay_trims(face, |units| purse.pay(cx.stop, units))?;
        }
        let Some(s) = side_of(face) else {
            return Ok(None);
        };
        let i = sides
            .iter()
            .position(|q| q.same(&s, tol))
            .unwrap_or_else(|| {
                sides.push(s);
                sides.len() - 1
            });
        of_face.insert(face.id(), i);
    }
    let mut pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
    for edge in body.edges() {
        purse.pay(cx.stop, 1)?;
        let e = edge.id();
        // A sphere's pole is a point of that one face, no join.
        if matches!(edge.shape(), EdgeShape::Collapsed) && on_sphere(body, edge.fins()) {
            continue;
        }
        let Some([fa, fb]) = body.edge_face_pair(e) else {
            return Ok(None);
        };
        let (Some(&a), Some(&b)) = (of_face.get(&fa), of_face.get(&fb)) else {
            return Ok(None);
        };
        if a == b {
            continue;
        }
        let Some(bend) = bend(body, e, purse.budget, cx.stop)? else {
            return Ok(None);
        };
        if bend == Bend::Concave {
            pairs.insert((a.min(b), a.max(b)));
        }
    }
    // With no concave join the body is one term, the overlap of its sides. The sphere gets
    // that reading (a hole right through a cut ball); every other such body is the offset's.
    let balls = sides.iter().any(|s| matches!(s, Side::Ball { .. }));
    if (pairs.is_empty() && !balls) || (!more && pairs.len() > MAX_CONCAVE) {
        return Ok(None);
    }
    if !balls {
        sides.iter_mut().for_each(Side::unframe);
    }
    let pairs: Vec<(usize, usize)> = pairs.into_iter().collect();
    // A concave join whose moved faces part (two bosses' walls the wall pulls apart) has no
    // sharp wall: the cavities would stand apart with a fin between them that is thicker
    // than the wall, so the offset's change of topology stands (PF1700; the pin refuses it
    // too). Decided before any Boolean runs.
    // Read for more terms, faces that only touch have parted too: the cavities would meet in a line
    // or in less than the resolution. An overlap of just the resolution stays (D190), also where
    // the coordinates' rounding makes it read a hair less.
    //
    // Where both sides are closed and have a section in common, the way between them can be built, and
    // the pair is kept (`neck`). That is read for the few terms of a shell alone. Faces that overlap by
    // less than the resolution have parted there.
    let fine = rounding(body);
    let mut necks: Vec<(usize, usize, neck::Section)> = Vec::new();
    let mut sections: BTreeSet<(usize, usize)> = BTreeSet::new();
    if !more {
        let closed = |i: &usize| opened.iter().all(|f| of_face.get(f) != Some(i));
        purse.pay(cx.stop, pairs.len().saturating_mul(1 + opened.len()))?;
        for &(a, b) in pairs.iter().filter(|(a, b)| closed(a) && closed(b)) {
            let (Some(p), Some(q)) = (sides.get(a), sides.get(b)) else {
                continue;
            };
            if let Some(section) = neck::Section::of(p, q, fine) {
                sections.insert((a, b));
                if section.parts(-t, tol - fine) {
                    necks.push((a, b, section));
                }
            }
        }
    }
    let at = |i: usize| sides.get(i).map(|s| s.moved(-t));
    let touch = if more { rounding(body) - tol } else { tol };
    let unread = || pairs.iter().filter(|pair| !sections.contains(pair));
    if unread().any(|&(a, b)| match (at(a), at(b)) {
        (Some(a), Some(b)) => parted(a, b, touch),
        _ => false,
    }) {
        return Ok(None);
    }
    // An open face's side must not be a closed face's too. In no concave pair it holds the whole
    // body. In one, it is read only for more terms, and only a plane: it stays where it is in the
    // terms that hold it, so each one's cavity ends in it and does not enter another's wall.
    let open: BTreeSet<usize> = opened
        .iter()
        .filter_map(|f| of_face.get(f).copied())
        .collect();
    let shared = of_face
        .iter()
        .any(|(f, i)| !opened.contains(f) && open.contains(i));
    if shared {
        return Ok(None);
    }
    let concave_open: BTreeSet<usize> = pairs
        .iter()
        .flat_map(|&(a, b)| [a, b])
        .filter(|i| open.contains(i))
        .collect();
    let plane = |i: &usize| matches!(sides.get(*i), Some(Side::Plane { .. }));
    let past_few = pairs.len() > MAX_CONCAVE || !concave_open.is_empty();
    if past_few != more || !concave_open.iter().all(plane) {
        return Ok(None);
    }
    let drops = if pairs.len() <= MAX_CONCAVE {
        choices(&pairs)
    } else {
        match covers(&pairs, MAX_TERMS, purse.budget, cx.stop)? {
            Some(least) => least,
            None => return Ok(None),
        }
    };
    purse.pay(cx.stop, body.vertices().len() + body.edges().len())?;
    let samples = samples(body);
    let mut terms: Vec<(Vec<usize>, Vec<Side>)> = Vec::new();
    for d in &drops {
        purse.pay(cx.stop, sides.len())?;
        let held = sides.iter().copied().enumerate();
        let term: (Vec<usize>, Vec<Side>) = held.filter(|(i, _)| !d.contains(i)).unzip();
        if !samples.leave(&term.1, purse, cx.stop)? {
            terms.push(term);
        }
    }
    if !samples.covered(&terms, purse, cx.stop)? {
        return Ok(None);
    }
    let Some(bb) = body.bounding_box() else {
        return Ok(None);
    };
    let (lo, hi) = (bb.min(), bb.max());
    let diag = (hi - lo).length();
    let Some(bx) = bb.expanded(-t + 0.25 * diag) else {
        return Ok(None);
    };
    let big = 2.0 * (bx.max() - bx.min()).length();
    // The certificate: each kept term inside the body, and the kept terms cover it.
    let mut kept: Vec<Vec<usize>> = Vec::new();
    let mut cover: Option<Brep> = None;
    for (ids, list) in terms {
        let Some(solid) = purse.try_to(|p| term(&list, &bx, big, p, cx))? else {
            return Ok(None);
        };
        let Some(solid) = solid else {
            continue;
        };
        let Some((out, _)) = purse.try_to(|p| p.boolean(&solid, body, BooleanOp::Subtract, cx))?
        else {
            return Ok(None);
        };
        if !empty(&out) {
            continue;
        }
        kept.push(ids);
        cover = Some(match cover {
            None => solid,
            Some(prev) => {
                let Some((u, _)) =
                    purse.try_to(|p| p.boolean(&prev, &solid, BooleanOp::Union, cx))?
                else {
                    return Ok(None);
                };
                u
            }
        });
    }
    let Some(cover) = cover else {
        return Ok(None);
    };
    match purse.try_to(|p| p.boolean(body, &cover, BooleanOp::Subtract, cx))? {
        Some((rest, _)) if empty(&rest) => {}
        _ => return Ok(None),
    }
    // Any other pair of curved sides is asked whether an edge it meets in is lost by the move.
    if !more {
        let open = |i: &usize| open.contains(i);
        for &(a, b) in unread().filter(|(a, b)| !open(a) && !open(b)) {
            let (Some(&p), Some(&q)) = (sides.get(a), sides.get(b)) else {
                continue;
            };
            if matches!((p, q), (Side::Plane { .. }, Side::Plane { .. })) {
                continue;
            }
            let lost = purse.try_to(|purse| neck::lost(p, q, -t, &bx, big, purse, cx))?;
            if lost != Some(false) {
                return Ok(None);
            }
        }
    }
    // The Booleans so far were read for emptiness and their bodies dropped: of what they report the
    // reading of one pair keeps the work alone. The wider one rests on them for its proof, and keeps
    // all they say.
    if !more {
        let Report { work, .. } = purse.report;
        purse.report = Report::empty(work);
    }
    Ok(Some(Reading {
        sides,
        of_face,
        open,
        concave_open,
        joins: pairs.len(),
        pairs,
        necks,
        wall: -t,
        kept,
        samples,
        bx,
        big,
    }))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use core::f64::consts::PI;

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{PlainCx, Scratch};
    use scx_mass::{RelAccuracy, volume};
    use scx_num::error::ErrorKind;
    use scx_num::fmath;

    fn at(x: f64, y: f64, z: f64) -> Frame {
        frame_along(Point3::new(x, y, z), Vec3::new(0.0, 0.0, 1.0)).unwrap()
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn vol(b: &Brep) -> f64 {
        volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    }

    /// A 20 x 20 x 10 block with a half ball of radius `r` on its top.
    fn domed(r: f64, cx: &mut Cx<'_>) -> Brep {
        let base = block(&at(0.0, 0.0, 0.0), [20.0, 20.0, 10.0].map(mm), cx);
        let dome = sphere(&at(10.0, 10.0, 10.0), mm(r), cx);
        boolean(
            &base.unwrap().body,
            &dome.unwrap().body,
            BooleanOp::Union,
            cx,
        )
        .unwrap()
        .body
    }

    /// The wall at, past and short of the dome's radius: a ball the wall takes whole is an
    /// empty term, never a ball of the radius past zero. Short of it the dome keeps the ball
    /// that is left, above the box's cavity.
    #[test]
    fn a_ball_the_wall_takes_whole_is_empty() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let shut = BTreeSet::new();
        let w = 1.0;
        for (r, left) in [
            (1.1, 0.1),
            (1.0 + 1e-9, 0.0),
            (1.0, 0.0),
            (1.0 - 1e-9, 0.0),
            (0.9, 0.0),
            (0.4, 0.0),
        ] {
            let body = domed(r, &mut cx);
            let made = by_terms(&body, &shut, Outer::own(&body, &shut), -w, &mut 0, &mut cx)
                .unwrap()
                .unwrap_or_else(|| panic!("dome {r}: no reading"));
            let ball = 4.0 / 3.0 * PI * left * left * left;
            let want = 4000.0 + 2.0 / 3.0 * PI * r * r * r - 18.0 * 18.0 * 8.0 - ball;
            let got = vol(&made.body);
            assert!(
                (got - want).abs() < 1e-8 * want,
                "dome {r}: {got} vs {want}"
            );
        }
    }

    /// Every term empty: no cavity, left to the caller's refusal.
    #[test]
    fn a_wall_that_fills_the_body_gives_nothing() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let shut = BTreeSet::new();
        let body = domed(3.0, &mut cx);
        for w in [5.0, 10.0] {
            let made =
                by_terms(&body, &shut, Outer::own(&body, &shut), -w, &mut 0, &mut cx).unwrap();
            assert!(made.is_none(), "wall {w}");
        }
    }

    /// The cover is proved by the Boolean, not by volume. A narrow hole ends in a wider ball
    /// `gap` above the block's bottom, so no term holds the column of material under the
    /// ball inside the hole's cylinder: 3e-9 of the body and less, and the reading is refused,
    /// by the points and, with no points to try, by the Boolean.
    #[test]
    fn a_sliver_no_term_covers_is_refused() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let shut = BTreeSet::new();
        for gap in [1e-2, 1e-3] {
            let base = domed(3.0, &mut cx);
            let hole = cylinder(&at(3.0, 3.0, 1.5), mm(0.02), mm(20.0), &mut cx);
            let ball = sphere(&at(3.0, 3.0, 1.0 + gap), mm(1.0), &mut cx);
            let cut = |a: &Brep, b: &Brep, cx: &mut Cx<'_>| {
                boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
            };
            let through = cylinder(&at(3.0, 3.0, -1.0), mm(0.02), mm(20.0), &mut cx);
            let covered = cut(&base, &through.unwrap().body, &mut cx);
            let made = by_terms(
                &covered,
                &shut,
                Outer::own(&covered, &shut),
                -0.1,
                &mut 0,
                &mut cx,
            )
            .unwrap();
            assert!(made.is_some(), "the hole right through reads");
            let body = cut(&base, &hole.unwrap().body, &mut cx);
            let body = cut(&body, &ball.unwrap().body, &mut cx);
            assert!(Samples::of(&body).0.len() > 12);
            let made = by_terms(
                &body,
                &shut,
                Outer::own(&body, &shut),
                -0.1,
                &mut 0,
                &mut cx,
            )
            .unwrap();
            assert!(made.is_none(), "gap {gap}");
            let none = |_: &Brep| Samples(Vec::new());
            let bare = |body: &Brep, cx: &mut Cx<'_>| {
                let outer = Outer::own(body, &shut);
                let run = |purse: &mut Purse<'_>, cx: &mut Cx<'_>| {
                    sampled(body, &shut, outer, -0.1, none, purse, cx)
                };
                on_own_budget(cx, run).0.unwrap()
            };
            let made = bare(&covered, &mut cx);
            assert!(
                made.is_some(),
                "the hole right through reads without points"
            );
            let made = bare(&body, &mut cx);
            assert!(made.is_none(), "gap {gap} without points");
        }
    }

    /// A ball of radius 10 cut by the plane `z = 3` (the intersection of its two sides),
    /// every face moved in by `w`: the ball of radius `10 - w` cut by `z = 3 - w`, whose
    /// volume is the ball's less its cap of height `h = r - c`, `pi h^2 (3 r - h) / 3`. Each
    /// inset face comes from the face whose moved side it lies on. A ball alone (one side)
    /// and the domed block (a concave join) are left to the face-by-face join.
    #[test]
    fn a_cut_ball_insets_to_its_moved_sides() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let cut_ball = |cx: &mut Cx<'_>| {
            let ball = sphere(&at(0.0, 0.0, 0.0), mm(10.0), cx).unwrap().body;
            let slab = block(&at(-20.0, -20.0, -20.0), [40.0, 40.0, 23.0].map(mm), cx);
            boolean(&ball, &slab.unwrap().body, BooleanOp::Intersect, cx)
                .unwrap()
                .body
        };
        let capped = |r: f64, c: f64| {
            let h = r - c;
            4.0 * PI * r * r * r / 3.0 - PI * h * h * (3.0 * r - h) / 3.0
        };
        let body = cut_ball(&mut cx);
        assert!((vol(&body) - capped(10.0, 3.0)).abs() <= 1e-9 * capped(10.0, 3.0));
        for w in [0.5, 2.0] {
            let made = inset(&body, -w, &mut cx).unwrap().unwrap();
            let want = capped(10.0 - w, 3.0 - w);
            assert!(
                (vol(&made.body) - want).abs() <= 1e-9 * want,
                "wall {w}: {} {want}",
                vol(&made.body)
            );
            assert_eq!(made.body.faces().len(), 2, "wall {w}");
            for f in made.body.faces() {
                let from = made.changes.faces.origins(f.id()).unwrap();
                let [Origin::Offset(Entity::Face(g))] = from.as_slice() else {
                    panic!("wall {w}: {from:?}");
                };
                let same = |a: &Surface, b: &Surface| {
                    core::mem::discriminant(a) == core::mem::discriminant(b)
                };
                assert!(same(body.face(*g).unwrap().surface(), f.surface()));
            }
        }
        let ball = sphere(&at(0.0, 0.0, 0.0), mm(10.0), &mut cx).unwrap().body;
        assert!(inset(&ball, -1.0, &mut cx).unwrap().is_none());
        assert!(
            inset(&domed(3.0, &mut cx), -1.0, &mut cx)
                .unwrap()
                .is_none()
        );
    }

    /// A U section 10 wide and high, 2 thick, extruded by 5: one floor concave with both arms. Each
    /// arm is a term only where the floor's side and the other arm's are dropped together, which no
    /// least choice does; without those the reading, by terms or by pieces, is lost.
    #[test]
    fn a_u_section_is_read_by_its_arms() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let whole = block(&at(0.0, 0.0, 0.0), [10.0, 10.0, 5.0].map(mm), &mut cx).unwrap();
        let slot = block(&at(2.0, 2.0, -1.0), [6.0, 9.0, 7.0].map(mm), &mut cx).unwrap();
        let body = boolean(&whole.body, &slot.body, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let shut = BTreeSet::new();
        let read = reading(&body, &shut, (-0.5, Reach::Few), &mut cx)
            .unwrap()
            .unwrap();
        assert_eq!((read.pairs.len(), read.kept.len()), (2, 3));
        assert_eq!(
            (
                choices(&read.pairs).len(),
                least(&read.pairs).unwrap().len()
            ),
            (4, 2)
        );
        assert!(plane_pieces(&body, &shut, -0.5, &mut cx).unwrap().is_some());
        let made = by_terms(
            &body,
            &shut,
            Outer::own(&body, &shut),
            -0.5,
            &mut 0,
            &mut cx,
        )
        .unwrap()
        .unwrap();
        // the section less the U 1 thick inside it, 4 long
        let want = (100.0 - 48.0) * 5.0 - (9.0 * 9.0 - 7.0 * 8.0) * 4.0;
        assert!(
            (vol(&made.body) - want).abs() < 1e-9 * want,
            "{}",
            vol(&made.body)
        );
        // and only a body it does not read is read for more
        let more = more(&body, &shut, -0.5, &mut cx);
        assert!(more.unwrap().is_none());
    }

    /// `body` read for the wall `how.0`, on a budget of its own.
    fn reading(
        body: &Brep,
        opened: &BTreeSet<FaceId>,
        how: (f64, Reach),
        cx: &mut Cx<'_>,
    ) -> Result<Option<Reading>, OffsetError> {
        let mut budget = Budget::unlimited();
        let mut purse = Purse::new(&mut budget, how.1 == Reach::More);
        read(body, opened, how, Samples::of, &mut purse, cx)
    }

    /// [`by_more_terms`] with nothing spent before.
    fn more(
        body: &Brep,
        opened: &BTreeSet<FaceId>,
        t: f64,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Done<Shelled>>, OffsetError> {
        let mut budget = Budget::unlimited();
        by_more_terms(body, opened, Outer::own(body, opened), t, &mut budget, cx)
    }

    /// The volume of the cavity that the terms of `reading` make, moved by the wall `t`.
    fn drawn(reading: &Reading, t: f64, cx: &mut Cx<'_>) -> f64 {
        let at = reading.standing(t);
        let terms: Vec<_> = (reading.kept.iter())
            .map(|ids| reading.drawn(ids, &at))
            .collect();
        let mut budget = Budget::unlimited();
        let mut purse = Purse::new(&mut budget, true);
        let made = union_of(&terms, &reading.bx, reading.big, &mut purse, cx);
        vol(&made.unwrap().unwrap())
    }

    /// The union of blocks from `z = 0` to `high` over the rectangles `[x0, y0, x1, y1]`.
    fn stepped(over: &[[f64; 4]], high: f64, cx: &mut Cx<'_>) -> Brep {
        let mut all: Option<Brep> = None;
        for &[x0, y0, x1, y1] in over {
            let one = block(&at(x0, y0, 0.0), [x1 - x0, y1 - y0, high].map(mm), cx)
                .unwrap()
                .body;
            all = Some(match all {
                None => one,
                Some(b) => boolean(&b, &one, BooleanOp::Union, cx).unwrap().body,
            });
        }
        all.unwrap()
    }

    /// The plane face of `body` with the outward normal `n` at `n . p = d`.
    fn on_plane(body: &Brep, n: Vec3, d: f64) -> FaceId {
        let tol = 1e-9;
        body.faces()
            .find(|f| {
                matches!(side_of(*f), Some(Side::Plane { p, n: m })
                    if (m - n).length() < tol && (p.to_vec().dot(n) - d).abs() < tol)
            })
            .unwrap()
            .id()
    }

    /// Terms that cover a body need not, moved, make the whole cavity. A section 6 wide and high
    /// with a stub above and one below: its middle, from x = 2 to 5 and y = 1 to 5, takes a wall of
    /// 1.125 and leaves a cavity of 0.75 by 1.75, but no term holds both x <= 5 and y <= 5, which
    /// meet in a concave edge. The least terms cover the body and their cavity is 0.75 by 0.75: a
    /// shell a block too heavy, had the cavity no proof of its own.
    #[test]
    fn a_cavity_the_terms_leave_a_part_of_is_not_taken() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let body = stepped(
            &[
                [2.0, 2.0, 6.0, 5.0],
                [0.0, 1.0, 5.0, 2.0],
                [3.0, 0.0, 5.0, 6.0],
            ],
            5.0,
            &mut cx,
        );
        let shut = BTreeSet::new();
        // read as the terms' union it is, with more than four pairs
        let reading = reading(&body, &shut, (-1.125, Reach::More), &mut cx);
        let reading = reading.unwrap().unwrap();
        assert!(reading.pairs.len() > MAX_CONCAVE, "{:?}", reading.pairs);
        let before = cx.scratch.unreported();
        assert!(more(&body, &shut, -1.125, &mut cx).unwrap().is_none());
        assert!(cx.scratch.unreported() > before, "its work is noted");
    }

    /// The same where neither an edge nor a corner tells it: what is left out is a stretch 1 by 0.75 by
    /// 2.75, all round it the cavity has the body's own corners. The wall is given by hand: the body's
    /// 230 less the cavity, which is the section moved in, 2.75 high.
    #[test]
    fn a_cavity_with_every_corner_right_and_a_stretch_out_is_not_taken() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let body = stepped(
            &[
                [2.0, 4.0, 5.0, 10.0],
                [1.0, 6.0, 8.0, 8.0],
                [0.0, 8.0, 3.0, 9.0],
            ],
            5.0,
            &mut cx,
        );
        let (shut, t) = (BTreeSet::new(), -1.125);
        let read = reading(&body, &shut, (t, Reach::More), &mut cx);
        let read = read.unwrap().unwrap();
        // what its terms make is wrong, and it is not made
        let wrong = vol(&body) - drawn(&read, t, &mut cx);
        assert!((wrong - 130.203_125).abs() > 1.0, "{wrong}");
        assert!(more(&body, &shut, t, &mut cx).unwrap().is_none());
    }

    /// Two blocks that share 1 of their length, with a wall of 0.75: the cavities of the two stand
    /// apart, and the piece 0.5 by 0.5 by 0.5 between them is of neither.
    #[test]
    fn two_terms_whose_cavities_miss_the_piece_between_are_not_taken() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let a = block(&at(2.0, 0.0, 2.0), [3.0, 4.0, 2.0].map(mm), &mut cx);
        let b = block(&at(2.0, 3.0, 1.0), [2.0, 2.0, 4.0].map(mm), &mut cx);
        let (a, b) = (a.unwrap().body, b.unwrap().body);
        let body = boolean(&a, &b, BooleanOp::Union, &mut cx).unwrap().body;
        let shut = BTreeSet::new();
        for (t, right) in [(-0.75, false), (-0.4, true)] {
            let read = reading(&body, &shut, (t, Reach::More), &mut cx);
            let read = read.unwrap().unwrap();
            assert_eq!(read.kept.len(), 2, "{t}");
            // the two moved blocks, less what they share, and with what is between them
            let inside = |[x, y, z]: [f64; 3]| (x + 2.0 * t) * (y + 2.0 * t) * (z + 2.0 * t);
            let (two, shared) = (
                inside([3.0, 4.0, 2.0]) + inside([2.0, 2.0, 4.0]),
                (2.0 + 2.0 * t) * (1.0 + 2.0 * t) * (2.0 + 2.0 * t),
            );
            let want = two - shared;
            let made = drawn(&read, t, &mut cx);
            assert_eq!((made - want).abs() < 1e-9, right, "{t}: {made} {want}");
            let shell = more(&body, &shut, t, &mut cx).unwrap();
            assert_eq!(shell.is_some(), right, "{t}");
            if let Some(shell) = shell {
                let wall = vol(&body) - want;
                assert!((vol(&shell.body) - wall).abs() < 1e-9 * wall, "{t}");
            }
        }
    }

    /// Two bars of radius 13, one along z and one turned from it by 17 degrees, open at their far
    /// ends: no other way of the shell builds them.
    fn two_bars(cx: &mut Cx<'_>) -> (Brep, Vec<FaceId>) {
        let (sin, cos) = fmath::sin_cos(17.0_f64.to_radians());
        let tilted = frame_along(Point3::new(0.0, 0.0, 0.0), Vec3::new(sin, 0.0, cos)).unwrap();
        let bar = |f: &Frame, cx: &mut Cx<'_>| cylinder(f, mm(13.0), mm(80.0), cx).unwrap().body;
        let (a, b) = (bar(&at(0.0, 0.0, 0.0), cx), bar(&tilted, cx));
        let body = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
        let ends = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .filter(|f| f.bounding_box().unwrap().min().z > 40.0);
        let ends = ends.map(Face::id).collect();
        (body, ends)
    }

    /// All of it is on one budget with what was spent before: a grant that pays the attempts before
    /// and pays this reading does not pay their sum, no grant below the need gives a shell or a
    /// refusal by name, and a stop between two attempts is seen.
    #[test]
    fn the_wider_reading_is_on_one_budget_with_the_attempts_before_it() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let (body, ends) = two_bars(&mut cx);
        let opened: BTreeSet<FaceId> = ends.iter().copied().collect();
        let run = |budget: &mut Budget, cx: &mut Cx<'_>| {
            by_more_terms(&body, &opened, Outer::own(&body, &opened), -2.0, budget, cx)
        };
        let mut whole = Budget::unlimited();
        let made = run(&mut whole, &mut cx).unwrap().unwrap();
        let need = whole.used();
        let Report { work, .. } = made.report;
        assert_eq!(work, need);
        for (grant, before) in [(need - 1, 0), (need, 1), (need + 99, 100), (need / 2, 0)] {
            let mut short = Budget::new(grant);
            short.record(before);
            let noted = cx.scratch.unreported();
            let made = run(&mut short, &mut cx);
            assert!(
                matches!(made, Err(OffsetError::Exhausted)),
                "{grant} {before}"
            );
            let noted = cx.scratch.unreported() - noted;
            assert_eq!(noted, short.used() - before, "{grant} {before}");
        }
        let mut exact = Budget::new(need + 100);
        exact.record(100);
        assert!(run(&mut exact, &mut cx).unwrap().is_some());

        // the shell's own attempts before it are counted too
        let shell = |limit: u64| {
            let mut p = PlainCx::with_budget(limit);
            let made = crate::shell::hollow(
                &body,
                &ends,
                mm(-2.0),
                crate::join::Join::Extend,
                None,
                &mut p.cx(&doc),
            );
            made.map(|d| vol(&d.body))
        };
        let want = shell(u64::MAX).unwrap();
        assert!((want - vol(&made.body)).abs() < 1e-9 * want);
        let short = shell(need);
        assert!(
            matches!(&short, Err(e) if e.kind() == ErrorKind::Exhausted),
            "{need}: {short:?}"
        );

        // with what the first reading of the terms did before it left the body to this one: its bends,
        // which no report has and which are noted once
        let count = |f: &mut dyn FnMut(&mut Cx<'_>)| {
            let mut p = PlainCx::new();
            let mut cx = p.cx(&doc);
            f(&mut cx);
            (cx.scratch.charged(), cx.scratch.unreported())
        };
        let mut bends = 0;
        let (charged, noted) = count(&mut |cx| {
            let outer = Outer::own(&body, &opened);
            let made = by_terms(&body, &opened, outer, -2.0, &mut bends, cx);
            assert!(made.unwrap().is_none());
        });
        assert!(
            bends > 0 && charged == 0 && noted == bends,
            "{bends} {charged} {noted}"
        );
        // all of it is told with the shell, and none is left as in no report
        let mut told = 0;
        let (_, left) = count(&mut |cx| {
            let made =
                crate::shell::hollow(&body, &ends, mm(-2.0), crate::join::Join::Extend, None, cx);
            let Report { work, .. } = made.unwrap().report;
            told = work;
        });
        assert!(
            told >= need + bends && left == 0,
            "{told} {need} {bends} {left}"
        );
        let short = shell(told - 1);
        assert!(
            matches!(&short, Err(e) if e.kind() == ErrorKind::Exhausted),
            "{told} {need} {bends}: {short:?}"
        );
        assert!(shell(told).is_ok(), "{told} {need} {bends}");

        let stop = Stop::new();
        stop.set();
        let mut p = PlainCx::new();
        let mut cx = p.cx_stopping(&doc, &stop);
        let halted = run(&mut Budget::unlimited(), &mut cx);
        assert!(matches!(halted, Err(OffsetError::Stopped)));
    }

    /// The walks of the proof tell all they read, also where what they look for comes last or not at
    /// all; a grant of one unit less leaves them, and a stop in the middle is seen there.
    #[test]
    fn the_walks_of_the_proof_are_paid_and_stop_on_the_way() {
        /// `walk` with no limit and what it paid, then short of one unit and stopped half way.
        fn asked<T: core::fmt::Debug>(
            walk: impl Fn(&mut dyn FnMut(usize) -> Result<(), OffsetError>) -> Result<T, OffsetError>,
        ) -> (T, usize) {
            let mut need = 0;
            let mut calls = 0_u32;
            let made = walk(&mut |units| {
                need += units;
                calls += 1;
                Ok(())
            });
            let mut left = need - 1;
            let short = walk(&mut |units| {
                left = left.checked_sub(units).ok_or(OffsetError::Exhausted)?;
                Ok(())
            });
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{short:?}");
            let mut before = calls / 2;
            let halted = walk(&mut |_| {
                before = before.checked_sub(1).ok_or(OffsetError::Stopped)?;
                Ok(())
            });
            assert!(calls > 3 && matches!(halted, Err(OffsetError::Stopped)));
            (made.unwrap(), need)
        }
        // a hundred sides in both terms but the last of each, and in both to the last
        let a: Vec<usize> = (0..100).collect();
        let mut b = a.clone();
        b[99] = 200;
        let (own, paid) = asked(|pay| alone([&a, &b], pay));
        assert_eq!((own, paid), ([vec![99], vec![200]], 102));
        let (own, paid) = asked(|pay| alone([&a, &a], pay));
        assert_eq!((own, paid), ([vec![], vec![]], 101));
        // the last pair of a hundred sides, and none
        let sides: Vec<Side> = (0..100_u8)
            .map(|k| Side::Plane {
                p: Point3::new(0.0, 0.0, f64::from(k)),
                n: Vec3::Z,
            })
            .collect();
        let height = |s: &Side| match s {
            Side::Plane { p, .. } => p.z,
            _ => 0.0,
        };
        for (least, found, rows) in [(197.0, true, 99), (198.0, false, 100)] {
            let apart = |a: &Side, b: &Side| height(a) + height(b) >= least;
            let read = asked(|pay| two_apart(&sides, apart, || pay(1)));
            assert_eq!(read, (found, rows));
        }
        // a wall whose trim is a net's image: a bar with a thinner one leaning out of it
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let lean = frame_along(Point3::ORIGIN, Vec3::new(0.6, 0.0, 0.8)).unwrap();
        let bar = |f: &Frame, r: f64, cx: &mut Cx<'_>| cylinder(f, mm(r), mm(80.0), cx);
        let thick = bar(&at(0.0, 0.0, -20.0), 13.0, &mut cx).unwrap().body;
        let thin = bar(&lean, 9.0, &mut cx).unwrap().body;
        let body = boolean(&thick, &thin, BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let dense = |f: &Face<'_>| {
            f.record().loops.iter().flat_map(|l| &l.uses).any(|u| {
                matches!(
                    &u.geom,
                    UseGeom::Pcurve {
                        curve: Curve2::Nurbs(_) | Curve2::OnChart(_),
                        ..
                    }
                )
            })
        };
        let wall = body.faces().find(dense).unwrap();
        let uses = wall.uses().count();
        let ((), paid) = asked(|pay| pay_trims(wall, pay));
        assert!(paid > 4 * uses, "{paid} for {uses}");
    }

    /// After a refusal by name another construction may be tried, after a defect, a stop or a spent
    /// budget none: neither where the shell chooses it, nor inside it.
    #[test]
    fn a_defect_is_no_refusal() {
        let mut budget = Budget::unlimited();
        let one = Purse::new(&mut budget, true);
        for (e, declines) in [
            (OffsetError::NoSolid, true),
            (unmade(), false),
            (OffsetError::Stopped, false),
            (OffsetError::Exhausted, false),
        ] {
            assert_eq!(e.declines(), declines, "{e:?}");
            let read = one.unproved(Err::<(), _>(e));
            assert_eq!(matches!(read, Ok(None)), declines);
        }
        // main's reading takes a step's defect for no reading
        let mut budget = Budget::unlimited();
        let few = Purse::new(&mut budget, false);
        assert!(matches!(few.unproved(Err::<(), _>(unmade())), Ok(None)));
    }

    /// The walk along two lists in order finds the one in the other, wherever what is missing would stand.
    #[test]
    fn a_term_s_sides_are_found_among_another_s() {
        let ids = [1, 3, 4, 7];
        for few in [&[][..], &[1], &[7], &[3, 4], &[1, 7], &ids] {
            assert!(within(few, &ids), "{few:?}");
        }
        for few in [&[0][..], &[2], &[8], &[1, 2], &[4, 8], &[0, 1, 3, 4, 7]] {
            assert!(!within(few, &ids), "{few:?}");
        }
        assert!(!within(&[1], &[]));
    }

    /// The same where no edge tells it: two slabs crossed by a third block, where each edge of the
    /// cavity the terms make is of two sides that meet alike in the body, but at a corner three
    /// sides meet that do not meet in one of the body's.
    #[test]
    fn a_cavity_with_a_corner_the_body_has_not_is_not_taken() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let mut body: Option<Brep> = None;
        for (lo, size) in [
            ([1.0, 0.0, 1.0], [2.0, 4.0, 2.0]),
            ([1.0, 0.0, 1.0], [3.0, 3.0, 1.0]),
            ([3.0, 1.0, 0.0], [1.0, 2.0, 3.0]),
        ] {
            let one = block(&at(lo[0], lo[1], lo[2]), size.map(mm), &mut cx)
                .unwrap()
                .body;
            body = Some(match body {
                None => one,
                Some(b) => boolean(&b, &one, BooleanOp::Union, &mut cx).unwrap().body,
            });
        }
        let body = body.unwrap();
        let shut = BTreeSet::new();
        let how = (-0.75, Reach::More);
        let reading = reading(&body, &shut, how, &mut cx).unwrap();
        assert!(reading.is_some(), "its terms cover it");
        let made = more(&body, &shut, -0.75, &mut cx);
        assert!(made.unwrap().is_none());
    }

    /// A stair whose upper riser is open and whose lower one, half as far out as the wall is
    /// thick, is closed: a term that holds both ends, once the closed one is moved and the open one
    /// is not, before the opening, and would wall it up.
    #[test]
    fn an_opening_a_closed_riser_beside_it_would_wall_up_is_not_taken() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let body = stepped(
            &[
                [0.0, 0.0, 6.0, 2.0],
                [0.0, 0.0, 3.5, 5.0],
                [0.0, 0.0, 3.0, 8.0],
            ],
            5.0,
            &mut cx,
        );
        let x = Vec3::new(1.0, 0.0, 0.0);
        for (riser, built) in [(3.0, false), (6.0, true)] {
            let open = BTreeSet::from([on_plane(&body, x, riser)]);
            let shut = BTreeSet::new();
            // the riser at 6 holds the whole body: main's reading takes it, and not this one
            let few = by_terms(
                &body,
                &open,
                Outer::own(&body, &open),
                -1.0,
                &mut 0,
                &mut cx,
            );
            let more = more(&body, &open, -1.0, &mut cx);
            assert_eq!(few.unwrap().is_some(), built, "{riser}");
            assert!(more.unwrap().is_none(), "{riser}");
            assert!(
                reading(&body, &shut, (-1.0, Reach::Few), &mut cx)
                    .unwrap()
                    .is_some()
            );
        }
    }

    /// Four sides about one point: a wedge under `x + y <= 0` and over `x - y >= 0`, and two more that
    /// leave of it the point alone, a hair of it, or a piece. Only the piece is one, wherever it is.
    #[test]
    fn sides_that_only_touch_hold_nothing() {
        let stop = Stop::new();
        for far in [0.0, 1.0e3] {
            let at = Point3::new(far, -far, 0.5 * far);
            let near = Extent3d::from_corners(
                at + Vec3::new(-3.0, -4.0, -5.0),
                at + Vec3::new(5.0, 4.0, 3.0),
            )
            .unwrap();
            let side = |x: f64, y: f64, z: f64, off: f64| {
                let n = Vec3::new(x, y, z);
                let n = n * (1.0 / n.length());
                Side::Plane { p: at + n * off, n }
            };
            let all = vec![side(0.0, 0.0, 1.0, 50.0)];
            let nothing = vec![side(0.0, 0.0, 1.0, -50.0)];
            for (off, empty) in [(0.0, true), (1.0e-6, true), (1.0e-3, false), (1.0, false)] {
                let sides = [
                    side(1.0, 1.0, 0.0, 0.0),
                    side(-1.0, 1.0, 0.0, 0.0),
                    side(0.0, -1.0, 0.5, off),
                    side(0.0, -1.0, -0.5, off),
                ];
                let mut budget = Budget::unlimited();
                let mut ask = |terms: &[Vec<Side>; 2], t: f64| {
                    let mut purse = Purse::new(&mut budget, true);
                    hollow_box(near, &sides, terms, (t, 2.5e-6), &mut purse, &stop).unwrap()
                };
                let said = ask(&[all.clone(), nothing.clone()], 100.0);
                assert_eq!(said, Some(empty), "{off} at {far}");
                assert_eq!(ask(&[nothing.clone(), nothing.clone()], 100.0), Some(true));
                // the wedge ends above z -2.3, and a term that starts at -3 is further off than 0.5
                let low = vec![side(0.0, 0.0, 1.0, -3.0)];
                assert_eq!(ask(&[all.clone(), low], 0.5), Some(true));
                // further than the wall from the one term
                assert_eq!(ask(&[all.clone(), nothing.clone()], 10.0), Some(true));
            }
        }
    }

    /// What two sides' depths add up to is held under the bound all over a ball, not at its middle
    /// alone: two bars' walls that face each other, a wall and a plane, and two planes.
    #[test]
    fn two_depths_together_are_held_all_over_a_ball() {
        let round = |tilt: f64, inside: bool| Side::Round {
            o: Point3::new(0.0, 0.0, 0.0),
            z: Vec3::new(fmath::sin(tilt), 0.0, fmath::cos(tilt)),
            r0: 12.5,
            k: 0.0,
            inside,
            own: None,
        };
        let plane = |n: Vec3| Side::Plane {
            p: Point3::new(0.0, 0.0, 0.5),
            n,
        };
        let pairs = [
            (round(0.0, true), round(0.3, false)),
            (round(0.3, false), plane(Vec3::Z)),
            (plane(Vec3::Z), plane(-Vec3::Z)),
        ];
        let steps = || (-3..=3).map(f64::from);
        let mut told = [0; 3];
        for (k, (a, b)) in pairs.iter().enumerate() {
            for (x, y) in steps().flat_map(|x| steps().map(move |y| (x, y))) {
                let c = Point3::new(8.0 + x, 9.0 + y, 0.4 * x - 0.3 * y);
                for reach in [0.01, 0.3, 3.0] {
                    let most = (steps().flat_map(|x| steps().map(move |y| (x, y))))
                        .flat_map(|(x, y)| steps().map(move |z| Vec3::new(x, y, z)))
                        .filter(|v| v.length() > 0.0)
                        .map(|v| c + v * (reach / v.length()))
                        .map(|q| a.depth(q) + b.depth(q))
                        .fold(a.depth(c) + b.depth(c), f64::max);
                    for over in [1e-9, 0.1 * reach, reach] {
                        let said = a.apart_all_over(b, c, reach, most + over);
                        told[k] += usize::from(said);
                    }
                    assert!(!a.apart_all_over(b, c, reach, most));
                }
            }
        }
        assert!(told.iter().all(|&n| n > 0), "{told:?}");
    }

    /// Two cylinders whose overlap is thinner than the resolution have parted for the wider
    /// reading, one of just the resolution stays (D190), wherever they stand and are turned to.
    #[test]
    fn an_overlap_under_the_resolution_has_parted() {
        let tol = 1e-5;
        for far in [0.0, 1.0e3, -3.0e4] {
            for z in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.3, -0.5, 0.8)] {
                let f = frame_along(Point3::new(far, -0.7 * far, 0.3 * far), z).unwrap();
                let bar = |x: f64, r0: f64| Side::Round {
                    o: f.origin() + f.x().as_vec() * x + f.z().as_vec() * (3.0 * x),
                    z: f.z().as_vec(),
                    r0,
                    k: 0.0,
                    inside: true,
                    own: None,
                };
                let slack = 64.0 * f64::EPSILON * (far.abs() * 1.3 + 100.0);
                for (over, apart) in [(-0.1, true), (0.0, true), (0.5, true), (0.99, true)]
                    .into_iter()
                    .chain([(1.0, false), (1.01, false), (2.0, false)])
                {
                    let (a, b) = (bar(0.0, 11.0), bar(20.0 - over * tol, 9.0));
                    assert_eq!(parted(a, b, slack - tol), apart, "{over} at {far} {z:?}");
                    // main's reading takes a touch for no parting
                    assert!(!parted(a, b, tol), "{over} at {far} {z:?}");
                }
            }
        }
    }

    /// The covers are the pairs' own, however the sides are numbered, at the limit too; every
    /// grant below the need runs out, and a stop is seen.
    #[test]
    fn the_covers_do_not_depend_on_the_numbering() {
        // 2^4 covers of five pairs, and one side more: 24
        let at_limit = [(0, 1), (0, 2), (3, 4), (5, 6), (7, 8)];
        let past = [(0, 1), (1, 2), (2, 3), (4, 5), (6, 7), (8, 9)];
        assert_eq!(least(&at_limit).unwrap().len(), 16);
        assert!(least(&past).is_none());
        for turn in 1..10 {
            let to = |v: usize| (v * 7 + turn) % 10;
            let named = |p: &[(usize, usize)]| -> Vec<(usize, usize)> {
                let mut p: Vec<_> = p
                    .iter()
                    .map(|&(a, b)| (to(a).min(to(b)), to(a).max(to(b))))
                    .collect();
                p.sort_unstable();
                p
            };
            let want = least(&at_limit).unwrap();
            let want = want.iter().map(|c| c.iter().map(|&v| to(v)).collect());
            assert_eq!(least(&named(&at_limit)), Some(want.collect()));
            assert!(least(&named(&past)).is_none());
        }
        let stop = Stop::new();
        let mut whole = Budget::unlimited();
        covers(&at_limit, MAX_TERMS, &mut whole, &stop).unwrap();
        for grant in 0..whole.used() {
            let short = covers(&at_limit, MAX_TERMS, &mut Budget::new(grant), &stop);
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{grant}");
        }
        stop.set();
        let halted = covers(&at_limit, MAX_TERMS, &mut Budget::unlimited(), &stop);
        assert!(matches!(halted, Err(OffsetError::Stopped)));
    }

    /// [`covers`] up to [`MAX_TERMS`].
    fn least(pairs: &[(usize, usize)]) -> Option<BTreeSet<BTreeSet<usize>>> {
        covers(pairs, MAX_TERMS, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    #[test]
    fn minimal_vertex_covers_collapse_bipartite_and_respect_limit() {
        // Empty graph -> single empty cover.
        assert_eq!(least(&[]), Some(BTreeSet::from([BTreeSet::new()])));
        // Single edge -> two singleton covers.
        let one = least(&[(0, 1)]).unwrap();
        assert_eq!(one.len(), 2);
        assert!(one.contains(&BTreeSet::from([0])));
        assert!(one.contains(&BTreeSet::from([1])));
        // Two joined bars: 7 concave pairs across {0,2,4} and {1,3,5}.
        let two_bars = [(0, 1), (2, 3), (4, 5), (0, 5), (1, 4), (0, 3), (1, 2)];
        let got = least(&two_bars).unwrap();
        assert!(got.contains(&BTreeSet::from([0, 2, 4])));
        assert!(got.contains(&BTreeSet::from([1, 3, 5])));
        for c in &got {
            assert!(
                two_bars
                    .iter()
                    .all(|&(a, b)| c.contains(&a) || c.contains(&b))
            );
            for &x in c {
                let mut smaller = c.clone();
                smaller.remove(&x);
                assert!(
                    two_bars
                        .iter()
                        .any(|&(a, b)| !smaller.contains(&a) && !smaller.contains(&b)),
                    "non-minimal cover {c:?}"
                );
            }
        }
        // Exceeding limit returns None.
        let five_disjoint = [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)];
        assert!(least(&five_disjoint).is_none());
        // However many covers there are, no more than the limit are looked for.
        let many: Vec<(usize, usize)> = (0..20).map(|i| (2 * i, 2 * i + 1)).collect();
        assert!(least(&many).is_none());
    }
}
