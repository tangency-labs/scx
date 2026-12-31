// Written for solidcorex. Apache-2.0.
//! The closed shells of a surface model that are hollows (the pin's
//! `assembly::hollows`, #42564). A `SHELL_BASED_SURFACE_MODEL` lists shells and says of none what
//! it bounds. Each closed one is read as a solid of its own, but a file can write a solid's hollow
//! as one as well: a shell inside another that faces into its own space, as a void of a
//! `BREP_WITH_VOIDS` does. That space holds no material.
//!
//! **The rule.** A shell that faces inward and lies inside an odd number of the model's other
//! closed shells is the hollow of the innermost of them, where that one faces outward and keeps
//! clear of it. A solid inside a hollow is loose in it: its outside is the hollow's space. A shell
//! inside others that is neither stays the solid it is read as, and [`Note::ClosedShellWithin`]
//! names it: two solids do not lie in each other, so the body then holds more than the file can
//! mean.
//!
//! **What is proved.** The way a shell faces is its volume's sign
//! ([`Assembler::finish_draft`]). One point of a shell tells on which side of another all of it
//! lies ([`scx_check::shell_side_of`], certified rays), but only where the two do not cross. So a
//! point alone says no more than that a shell may lie in another, and that a shell that faces
//! inward may be a hollow. The faces of each such pair, and those of what may be a hollow and every
//! shell near it, are then asked whether they cross ([`scx_check::faces_touch_pairs`], the Full
//! check's own question), and one shell lies in another only where that is proved not to be. Where
//! two cross, neither lies in the other, and one that faces inward is no hollow; the same where a
//! question is left open. What is placed by a shell that is not placed is not placed either. The
//! pin takes points of the shell, a multiple of the tolerances off the other, for the whole of it.
//!
//! Of two shells neither of which has a point in the other, and neither of which may be a hollow,
//! nothing more is asked: whether they cross or not, neither is taken to lie in the other.
//!
//! **A solid's voids** are said to be hollows by the file, and one that lies outside the solid is
//! none: [`voids`] holds each against the outer shells by the same two questions. One that is beside
//! all of them, and clear of them, is left out. One that is in none and not left out is told, and so
//! is one whose place is not settled: by itself where the geometry leaves it open, and in one count
//! for the solid where the budget does.
//!
//! **Cost.** A body of one closed shell asks nothing. Shells whose boxes are apart, or where a
//! point of one is outside the other's box, are apart without a ray. All of it is charged before
//! it is done, a unit for each face, use, pair of boxes and step of a search, to at most half of
//! what is left of the build's budget, and never more than that half is taken from it. Shells not
//! placed by then stay as they are read, each with its note, so no body is lost to the asking.
//!
//! [`Assembler::finish_draft`]: super::Assembler

use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::BoxTree;
use scx_bodyq::{BodyqError, ShellSide};
use scx_brep::op::Cx;
use scx_brep::{Brep, Draft, FaceId, FaceSide, RegionId, ShellId};
use scx_check::{Finding, ShellOutline, Undecided, faces_touch_pairs, shell_side_of};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

use super::ShellPair;
use crate::import::{BuildError, HollowDoubt};

type Result<T> = core::result::Result<T, BuildError>;

/// A closed shell of a surface model, in the body whose shells face as the file wrote them.
#[derive(Clone, Copy)]
pub(super) struct Closed {
    /// Its place among the plan's shells.
    pub plan: usize,
    pub pair: ShellPair,
    /// Whether its faces point into the space it encloses.
    pub inward: bool,
}

/// What a closed shell of a surface model is to the others, each by its place in the list asked of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Place {
    /// A solid of its own, in no other shell.
    Apart,
    /// The hollow of this one.
    HollowOf(usize),
    /// A solid loose in this hollow.
    LooseIn(usize),
    /// Within another shell (the innermost, where that is known) and not told to be a hollow, nor
    /// loose in one: a solid as read.
    Untold(Option<usize>, HollowDoubt),
}

/// The place of each of `shells`, the closed shells of one surface model in `body`.
///
/// # Errors
///
/// [`BuildError::Cancelled`]. The budget ends the asking, never the build, and is counted then
/// ([`scx_brep::op::Scratch::overruns`]).
pub(super) fn places(
    body: &Brep,
    shells: &[Closed],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<Place>> {
    if shells.len() < 2 {
        return Ok(vec![Place::Apart; shells.len()]);
    }
    let mut half = Budget::new(budget.remaining() / 2);
    let asked = Asking {
        body,
        shells,
        budget: &mut half,
        stop: cx.stop,
        short: false,
    }
    .places();
    if half.used() > half.limit() {
        cx.scratch.note_overruns(1);
    }
    // A charge that fails is counted as used, and its work was not done.
    budget.record(half.used().min(half.limit()));
    asked
}

/// Where a solid's void lies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Void {
    /// In an outer shell and clear of it.
    Kept,
    /// Beside every outer shell and clear of it.
    Outside,
    /// Kept, though it is no hollow of this outer shell or is not told to be.
    Doubt(usize, HollowDoubt),
    /// Kept, the budget spent before its place was told.
    Unasked,
}

/// Where each of `voids`, the voids of a solid in `body`, lies to its outer shells `outer`.
///
/// # Errors
///
/// As [`places`].
pub(super) fn voids(
    body: &Brep,
    outer: &[Closed],
    voids: &[Closed],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<Void>> {
    if outer.is_empty() || voids.is_empty() {
        return Ok(vec![Void::Kept; voids.len()]);
    }
    let mut half = Budget::new(budget.remaining() / 2);
    let asked = Asking {
        body,
        shells: outer,
        budget: &mut half,
        stop: cx.stop,
        short: false,
    }
    .voids(voids);
    if half.used() > half.limit() {
        cx.scratch.note_overruns(1);
    }
    // As in [`places`].
    budget.record(half.used().min(half.limit()));
    asked
}

/// Why a search is given up.
enum Halt {
    Spent,
    Stopped,
}

/// Asked before each step of a search, a unit each.
fn go_on(budget: &mut Budget, stop: &Stop) -> core::result::Result<(), Halt> {
    if stop.is_set() {
        return Err(Halt::Stopped);
    }
    budget.charge(1).map_err(|Exhausted { .. }| Halt::Spent)
}

/// What a search found, `None` where the budget ended it.
fn settled<T>(found: core::result::Result<T, Halt>) -> Result<Option<T>> {
    match found {
        Ok(found) => Ok(Some(found)),
        Err(Halt::Spent) => Ok(None),
        Err(Halt::Stopped) => Err(BuildError::Cancelled),
    }
}

/// The pairs `i < j` of shells whose boxes meet, ascending. A shell with no box may be near any.
fn near(
    boxes: &[Option<Extent3d>],
    mut go_on: impl FnMut() -> core::result::Result<(), Halt>,
) -> core::result::Result<Vec<(usize, usize)>, Halt> {
    let (at, known): (Vec<usize>, Vec<Extent3d>) = boxes
        .iter()
        .enumerate()
        .filter_map(|(i, b)| b.map(|b| (i, b)))
        .unzip();
    let met = BoxTree::new(&known).self_pairs_until(0.0, &mut go_on)?;
    let met = met.into_iter();
    let mut out: Vec<(usize, usize)> = met
        .filter_map(|(a, b)| Some((*at.get(a)?, *at.get(b)?)))
        .collect();
    let boxless = |i: usize| matches!(boxes.get(i), Some(None));
    for i in (0..boxes.len()).filter(|&i| boxless(i)) {
        for j in (0..boxes.len()).filter(|&j| j > i || !boxless(j) && j != i) {
            go_on()?;
            out.push((i.min(j), i.max(j)));
        }
    }
    out.sort_unstable();
    Ok(out)
}

/// The faces of a shell with their boxes, for the questions asked of it.
struct Skin {
    faces: Vec<FaceId>,
    tree: BoxTree<Extent3d>,
    outline: ShellOutline,
    /// The box of all its faces.
    hull: Extent3d,
    /// One point of it, where it has a vertex.
    corner: Option<Point3>,
}

/// How the faces of two shells meet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Meets {
    Clear,
    Touch,
    /// They do not cross; whether they touch is not settled.
    MayTouch,
    Cross,
    /// Whether they cross is not settled.
    Open,
}

/// How two shells `i < j` lie, where that is settled.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Lie {
    /// Neither in the other.
    Beside,
    /// `i` in `j`; whether they touch.
    Within(bool),
    /// `j` in `i`; whether they touch.
    Around(bool),
    /// They cross. For each, whether a point of it is in the other, where that was asked.
    Cross([bool; 2]),
    Open,
}

/// What is known of `n` shells, each by its place in the list.
struct Known {
    /// The shells each is proved to lie in, ascending.
    inside: Vec<Vec<usize>>,
    /// Those that touch, the one inside first.
    touch: BTreeSet<(usize, usize)>,
    /// The first shell each crosses.
    cross: Vec<Option<usize>>,
    /// The first shell each crosses with a point in it, where neither may be a hollow.
    into: Vec<Option<usize>>,
    /// The first shell each may lie in or cross.
    open: Vec<Option<usize>>,
}

impl Known {
    /// What `pairs` say of `n` shells.
    fn of(n: usize, pairs: impl IntoIterator<Item = (usize, usize, Lie)>) -> Self {
        fn first(list: &mut [Option<usize>], i: usize, j: usize) {
            if let Some(at) = list.get_mut(i) {
                at.get_or_insert(j);
            }
        }
        let mut k = Self {
            inside: vec![Vec::new(); n],
            touch: BTreeSet::new(),
            cross: vec![None; n],
            into: vec![None; n],
            open: vec![None; n],
        };
        for (i, j, lie) in pairs {
            let (x, y, touch) = match lie {
                Lie::Beside => continue,
                Lie::Within(touch) => (i, j, touch),
                Lie::Around(touch) => (j, i, touch),
                Lie::Cross(into) => {
                    for ((a, b), into) in [(i, j), (j, i)].into_iter().zip(into) {
                        first(&mut k.cross, a, b);
                        if into {
                            first(&mut k.into, a, b);
                        }
                    }
                    continue;
                }
                Lie::Open => {
                    first(&mut k.open, i, j);
                    first(&mut k.open, j, i);
                    continue;
                }
            };
            k.inside.get_mut(x).into_iter().for_each(|l| l.push(y));
            if touch {
                k.touch.insert((x, y));
            }
        }
        k.inside.iter_mut().for_each(|l| l.sort_unstable());
        k
    }

    /// The place of each shell, `inward` the way each faces: from the outermost in, so that each
    /// rests on one that is placed.
    fn places(&self, inward: &[bool], budget: &mut Budget, stop: &Stop) -> Result<Vec<Place>> {
        let at = |list: &[Option<usize>], i: usize| list.get(i).copied().flatten();
        let mut order: Vec<usize> = (0..inward.len()).collect();
        order.sort_by_key(|&i| self.inside.get(i).map_or(0, Vec::len));
        let mut out = vec![Place::Untold(None, HollowDoubt::Open); inward.len()];
        for i in order {
            stop.check().map_err(|_| BuildError::Cancelled)?;
            let of_i = inward.get(i) == Some(&true);
            let place = if let Some(j) = at(&self.open, i) {
                Place::Untold(Some(j), HollowDoubt::Open)
            } else if let Some(j) = at(&self.cross, i).filter(|_| of_i) {
                Place::Untold(Some(j), HollowDoubt::Meets)
            } else {
                self.placed(i, inward, &out, budget)
            };
            if let Some(o) = out.get_mut(i) {
                *o = place;
            }
        }
        // Two solids that run into each other: what lies in either is placed all the same.
        for (i, place) in out.iter_mut().enumerate() {
            if let (Place::Apart | Place::LooseIn(_), Some(j)) = (*place, at(&self.into, i)) {
                *place = Place::Untold(Some(j), HollowDoubt::Meets);
            }
        }
        Ok(out)
    }

    /// The place of shell `i`, which no shell is known or feared to cross, by the shells it lies in;
    /// `out` has the places of those.
    fn placed(&self, i: usize, inward: &[bool], out: &[Place], budget: &mut Budget) -> Place {
        let unknown = Place::Untold(None, HollowDoubt::Open);
        let Some(inside) = self.inside.get(i) else {
            return unknown;
        };
        let deep = |j: usize| self.inside.get(j).map_or(0, Vec::len);
        let Some(outer) = inside.iter().copied().max_by_key(|&j| deep(j)) else {
            return Place::Apart;
        };
        // The innermost lies in all the others and in no more. Shells that cross do not.
        if budget.charge(1 + inside.len() as u64 / 16).is_err() {
            return unknown;
        }
        let others = inside.iter().filter(|&&j| j != outer);
        if !self
            .inside
            .get(outer)
            .is_some_and(|of| of.iter().eq(others))
        {
            return unknown;
        }
        let around = out.get(outer).copied().unwrap_or(unknown);
        let faces_in = |k: usize| inward.get(k) == Some(&true);
        let not = |why| Place::Untold(Some(outer), why);
        if inside.len().is_multiple_of(2) {
            // Whichever way round it is written.
            match around {
                Place::HollowOf(_) => Place::LooseIn(outer),
                _ => not(HollowDoubt::AroundUntold),
            }
        } else if !faces_in(i) {
            not(HollowDoubt::FacesOutward)
        } else if faces_in(outer) {
            not(HollowDoubt::AroundFacesInward)
        } else if self.touch.contains(&(i, outer)) {
            not(HollowDoubt::Meets)
        } else if let Place::Untold(..) = around {
            not(HollowDoubt::AroundUntold)
        } else {
            Place::HollowOf(outer)
        }
    }
}

struct Asking<'a> {
    body: &'a Brep,
    shells: &'a [Closed],
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// Whether a pair of faces was left open for want of its share of the budget.
    short: bool,
}

impl Asking<'_> {
    fn places(&mut self) -> Result<Vec<Place>> {
        // perf: a surface model of two closed shells or more pays its faces' boxes once here, and
        // the shells near another a tree of those and an outline.
        let mut boxes = Vec::with_capacity(self.shells.len());
        for s in self.shells {
            boxes.push(self.boxes(s.pair.inside)?);
        }
        let hulls: Vec<Option<Extent3d>> = boxes.iter().map(|b| b.as_ref().map(|b| b.1)).collect();
        let pairs = near(&hulls, || go_on(self.budget, self.stop));
        let Some(pairs) = settled(pairs)? else {
            return Ok(vec![
                Place::Untold(None, HollowDoubt::Open);
                self.shells.len()
            ]);
        };
        let asked: BTreeSet<usize> = pairs.iter().flat_map(|&(i, j)| [i, j]).collect();
        let mut skins = BTreeMap::new();
        for i in asked {
            let of = boxes.get_mut(i).and_then(Option::take);
            if let (Some((faces, hull)), Some(s)) = (of, self.shells.get(i))
                && let Some(skin) = self.skin(s.pair.inside, faces, hull)?
            {
                skins.insert(i, skin);
            }
        }
        let shells = self.shells;
        let of = |k: usize| Some((*shells.get(k)?, skins.get(&k)?));
        // Which may lie in which, by a point.
        let mut points = Vec::with_capacity(pairs.len());
        let mut may_be_hollow = BTreeSet::new();
        for (i, j) in pairs {
            let mut into = [None; 2];
            if let (Some(x), Some(y)) = (of(i), of(j)) {
                into = [self.inside(x.1, y)?, self.inside(y.1, x)?];
                for ((k, s), into) in [(i, x.0), (j, y.0)].into_iter().zip(into) {
                    if s.inward && into != Some(false) {
                        may_be_hollow.insert(k);
                    }
                }
            }
            points.push((i, j, into));
        }
        let mut lies = Vec::with_capacity(points.len());
        for (i, j, into) in points {
            let hollow = may_be_hollow.contains(&i) || may_be_hollow.contains(&j);
            let lie = match (of(i), of(j)) {
                (Some(x), Some(y)) => self.lie(x.1, y.1, into, hollow)?,
                _ => Lie::Open,
            };
            lies.push((i, j, lie));
        }
        let inward: Vec<bool> = self.shells.iter().map(|s| s.inward).collect();
        Known::of(inward.len(), lies).places(&inward, self.budget, self.stop)
    }

    /// [`voids`], the shells asked of the outer ones.
    fn voids(&mut self, voids: &[Closed]) -> Result<Vec<Void>> {
        let mut outer = Vec::with_capacity(self.shells.len());
        for &s in self.shells {
            outer.push((s, self.skin_of(s)?));
        }
        let mut out = Vec::with_capacity(voids.len());
        for &v in voids {
            self.short = false;
            let lies = match self.skin_of(v)? {
                Some(skin) => self.void((v, &skin), &outer)?,
                None => Void::Doubt(0, HollowDoubt::Open),
            };
            // A question the budget ended says nothing of the void.
            let open = matches!(lies, Void::Doubt(_, HollowDoubt::Open));
            let spent = self.budget.remaining() == 0;
            out.push(if open && (spent || self.short) {
                Void::Unasked
            } else {
                lies
            });
            if spent {
                break;
            }
        }
        out.resize(voids.len(), Void::Unasked);
        Ok(out)
    }

    /// Where the void `v` lies to the `outer` shells: in one of them, which settles it, or else what
    /// is known of the first it is not beside, what is proved before what is open.
    fn void(&mut self, v: (Closed, &Skin), outer: &[(Closed, Option<Skin>)]) -> Result<Void> {
        let mut told = Void::Outside;
        for (k, (of, skin)) in outer.iter().enumerate() {
            let here = match skin {
                Some(skin) => {
                    let into = [self.inside(v.1, (*of, skin))?, self.inside(skin, v)?];
                    match (self.meets(v.1, skin)?, into) {
                        (Meets::Cross | Meets::Touch, _) => Void::Doubt(k, HollowDoubt::Meets),
                        (Meets::Clear, [Some(true), _]) => return Ok(Void::Kept),
                        (Meets::Clear, [Some(false), Some(false)]) => Void::Outside,
                        (Meets::Clear, [Some(false), Some(true)]) => {
                            Void::Doubt(k, HollowDoubt::Around)
                        }
                        _ => Void::Doubt(k, HollowDoubt::Open),
                    }
                }
                None => Void::Doubt(k, HollowDoubt::Open),
            };
            let open = |lies| matches!(lies, Void::Doubt(_, HollowDoubt::Open));
            if told == Void::Outside || open(told) && here != Void::Outside && !open(here) {
                told = here;
            }
        }
        Ok(told)
    }

    /// The skin of `of`, its boxes with it.
    fn skin_of(&mut self, of: Closed) -> Result<Option<Skin>> {
        match self.boxes(of.pair.inside)? {
            Some((faces, hull)) => self.skin(of.pair.inside, faces, hull),
            None => Ok(None),
        }
    }

    /// The faces of `shell` with their boxes, and the box of all; `None` where one cannot be
    /// enclosed or the budget does not hold them.
    #[allow(clippy::type_complexity)]
    fn boxes(&mut self, shell: ShellId) -> Result<Option<(Vec<(FaceId, Extent3d)>, Extent3d)>> {
        let Some(s) = self.body.shell(shell) else {
            return Ok(None);
        };
        let mut faces = Vec::new();
        let mut hull: Option<Extent3d> = None;
        for (f, _) in s.faces() {
            if settled(go_on(self.budget, self.stop))?.is_none() {
                return Ok(None);
            }
            let Some(b) = f.bounding_box() else {
                return Ok(None);
            };
            hull = Some(hull.map_or(b, |h| h.union(b)));
            faces.push((f.id(), b));
        }
        Ok(hull.map(|h| (faces, h)))
    }

    /// The skin of `shell`; `None` where the budget does not hold its outline.
    fn skin(
        &mut self,
        shell: ShellId,
        faces: Vec<(FaceId, Extent3d)>,
        hull: Extent3d,
    ) -> Result<Option<Skin>> {
        let read = ShellOutline::read(self.body, shell, self.budget, self.stop);
        let Some(outline) = answered(read)? else {
            return Ok(None);
        };
        let corner = self.body.shell(shell).and_then(|s| {
            let (face, _) = s.faces().next()?;
            let edge = face.uses().next()?.edge();
            Some(self.body.vertex(*edge.ends().first()?)?.point())
        });
        let (faces, boxes): (Vec<FaceId>, Vec<Extent3d>) = faces.into_iter().unzip();
        Ok(Some(Skin {
            faces,
            tree: BoxTree::new(&boxes),
            outline,
            hull,
            corner,
        }))
    }

    /// How `x` and `y` lie, whether a point of each is in the other as `into` says; `hollow` where
    /// one of them may be a hollow.
    fn lie(&mut self, x: &Skin, y: &Skin, into: [Option<bool>; 2], hollow: bool) -> Result<Lie> {
        let in_other = into.map(|w| w == Some(true));
        let beside = into == [Some(false); 2];
        if !hollow && in_other == [false; 2] {
            return Ok(if beside { Lie::Beside } else { Lie::Open });
        }
        let touch = match self.meets(x, y)? {
            Meets::Cross if hollow => return Ok(Lie::Cross([false; 2])),
            Meets::Cross => return Ok(Lie::Cross(in_other)),
            Meets::Open => return Ok(Lie::Open),
            meets => matches!(meets, Meets::Touch | Meets::MayTouch),
        };
        // Of two that do not cross, one alone lies in the other.
        Ok(match in_other {
            [true, false] => Lie::Within(touch),
            [false, true] => Lie::Around(touch),
            [false, false] if beside => Lie::Beside,
            _ => Lie::Open,
        })
    }

    /// Whether a point of `x` lies in the space `y` encloses; `None` where that is open.
    fn inside(&mut self, x: &Skin, y: (Closed, &Skin)) -> Result<Option<bool>> {
        if settled(go_on(self.budget, self.stop))?.is_none() {
            return Ok(None);
        }
        let (of, y) = y;
        if x.corner.is_some_and(|p| !y.hull.contains_point(p, 0.0)) {
            return Ok(Some(false));
        }
        let side = shell_side_of(self.body, &x.outline, &y.outline, self.budget, self.stop);
        // The label of the side a point in the shell's space sees: an inward shell's faces have
        // their outside there.
        let space = if of.inward {
            of.pair.out
        } else {
            of.pair.inside
        };
        let space = self.body.shell(space).map(|s| s.region().id());
        Ok(answered(side)?.flatten().map(|s| match s {
            ShellSide::Of(r) => Some(r) == space,
            ShellSide::Unbounded => false,
        }))
    }

    /// How the faces of `x` and `y` meet: the pairs whose boxes come within the zone, asked as the
    /// Full check asks them.
    fn meets(&mut self, x: &Skin, y: &Skin) -> Result<Meets> {
        let zone = self.body.resolution().zone().mm();
        let step = || go_on(self.budget, self.stop);
        let Some(near) = settled(x.tree.pairs_until(&y.tree, zone, step))? else {
            return Ok(Meets::Open);
        };
        if near.is_empty() {
            return Ok(Meets::Clear);
        }
        if self.budget.charge(near.len() as u64).is_err() {
            return Ok(Meets::Open);
        }
        let pairs: Vec<(FaceId, FaceId)> = near
            .into_iter()
            .filter_map(|(a, b)| Some((*x.faces.get(a)?, *y.faces.get(b)?)))
            .collect();
        let (list, open) = match faces_touch_pairs(self.body, &pairs, self.budget, self.stop) {
            Ok(found) => found,
            Err(e) if e.kind() == ErrorKind::Cancelled => return Err(BuildError::Cancelled),
            Err(_) => return Ok(Meets::Open),
        };
        self.short |= open.iter().any(Undecided::ran_short);
        let touch = |f: &Finding| matches!(f, Finding::ShellsTouch { .. });
        let may_touch = |u: &Undecided| matches!(u, Undecided::ShellsTouch { .. });
        Ok(if !list.iter().all(touch) {
            Meets::Cross
        } else if !open.iter().all(may_touch) {
            Meets::Open
        } else if !list.is_empty() {
            Meets::Touch
        } else if open.is_empty() {
            Meets::Clear
        } else {
            Meets::MayTouch
        })
    }
}

/// What was read, `None` where the budget or the geometry left it open.
fn answered<T>(read: core::result::Result<T, BodyqError>) -> Result<Option<T>> {
    match read {
        Ok(t) => Ok(Some(t)),
        Err(e) if e.kind() == ErrorKind::Cancelled => Err(BuildError::Cancelled),
        Err(_) => Ok(None),
    }
}

/// Gives each of `shells` the regions its place asks for: a hollow's space is no material and its
/// faces line the solid around it, and a solid loose in a hollow has the hollow outside it. The
/// hollows' shells and regions come after the solids', each in the file's order, among those the
/// draft has for `shells`; `faces` has each face with its plan shell, and keeps its number.
/// Nothing is written where no shell is a hollow.
pub(super) fn write(
    draft: &mut Draft,
    shells: &[Closed],
    places: &[Place],
    faces: impl Iterator<Item = (usize, FaceId)>,
) {
    let hollow = |k: usize| matches!(places.get(k), Some(Place::HollowOf(_)));
    if !(0..shells.len()).any(hollow) {
        return;
    }
    // Each shell's own region, as the draft has them, and the place in that order each shell takes.
    let own: Vec<Option<RegionId>> = shells
        .iter()
        .map(|s| draft.shell_mut(s.pair.inside).map(|r| r.region))
        .collect();
    let mut order: Vec<usize> = (0..shells.len()).collect();
    order.sort_by_key(|&k| hollow(k));
    let mut slot = vec![0; shells.len()];
    for (at, &k) in order.iter().enumerate() {
        if let Some(s) = slot.get_mut(k) {
            *s = at;
        }
    }
    let region = |k: usize| own.get(*slot.get(k)?).copied().flatten();
    let mut side: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    let mut at_plan: BTreeSet<usize> = BTreeSet::new();
    for (k, s) in shells.iter().enumerate() {
        let Some(to) = slot.get(k).and_then(|&at| shells.get(at)).map(|t| t.pair) else {
            continue;
        };
        side.insert(s.pair.out, to.out);
        side.insert(s.pair.inside, to.inside);
        at_plan.insert(s.plan);
        let (Some(mine), place) = (region(k), places.get(k)) else {
            continue;
        };
        let (out, inside) = match place {
            Some(&Place::HollowOf(outer)) => (Some(mine), region(outer)),
            Some(&Place::LooseIn(outer)) => (region(outer), Some(mine)),
            _ => (Some(RegionId::OUTSIDE), Some(mine)),
        };
        for (shell, region) in [(to.out, out), (to.inside, inside)] {
            if let (Some(r), Some(region)) = (draft.shell_mut(shell), region) {
                r.region = region;
            }
        }
        if let Some(r) = draft.region_mut(mine) {
            r.solid = !hollow(k);
        }
    }
    if order.is_sorted() {
        return;
    }
    for (_, f) in faces.filter(|(plan, _)| at_plan.contains(plan)) {
        if let Some(r) = draft.face_mut(f) {
            r.sides = [FaceSide::Front, FaceSide::Back].map(|s| {
                let was = r.side(s);
                side.get(&was).copied().unwrap_or(was)
            });
        }
    }
}

#[cfg(test)]
mod tests;
