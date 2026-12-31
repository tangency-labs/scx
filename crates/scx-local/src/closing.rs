// Written for solidcorex. Apache-2.0.
//! [`closing_faces`]: which faces a picked set needs so that the gap it leaves closes, for an
//! operation that copies or removes a pocket, hole or boss a person picked by a face or two of it
//! (issue #2671).
//!
//! The reading, in order:
//!
//! 1. **A floor or a top alone.** Every pick is a flat face that looks the way the face round the
//!    pocket's mouth (or the boss's foot) looks. The whole pocket or boss is meant, everything in
//!    it included (an island, a hole in its floor): its faces reached from the pick, up to the
//!    whole hole loop they leave in the face round them. This is settled before anything is
//!    deleted: walls that lean would else run on under the floor and close in a point there, which
//!    is a deeper pocket and not the one picked.
//! 2. **Any other picks that close alone** are what is meant.
//! 3. **They do not, and lie on such a pocket or boss.** The whole of it is meant where what is
//!    left without the picks falls: rounds that run smoothly out of a face that goes go with it, as
//!    do faces left with at most one other to meet, and what then remains closes round no more
//!    ([`stands`](crate::stands)). Where it would still stand (one round of a pocket's corner), the
//!    picks do not say that the whole is meant: [`WhyOpen::RestStands`].
//! 4. **They lie on none.** Faces left standing with at most one other face to meet go along, else
//!    those the closing gap shrinks to nothing (the other wall of a notch). Else the picks run out
//!    into the rest of the body, as the floor of a pocket open at a side: [`WhyOpen::RunsOut`].
//!
//! No larger set is given but one whose gap has been closed.

use std::collections::BTreeSet;
use std::fmt;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::delete::{Deleted, delete_faces};
use crate::error::{LocalError, LocalRefusal};
use crate::grown::{
    BLOCK, Going, LUMP_SINE, Lump, LumpBound, Pay, bound, emptied_rounds_on, small, stands_paid,
    uses_of,
};
use crate::merge::pay;

/// What closes a picked set's gap ([`closing_faces`]).
#[derive(Debug, Clone)]
pub struct Closing {
    /// The faces needed beyond the picks, in id order. Empty where the picks close alone.
    pub added: Vec<FaceId>,
    /// The body with the picks and `added` deleted and the gap closed.
    pub healed: Done<Deleted>,
}

/// Why no set of faces that closes is named ([`ClosingError::Open`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum WhyOpen {
    /// The picks run out into the rest of the body: no one face goes round the pocket or boss
    /// they are on, as where a pocket is open at a side.
    RunsOut,
    /// The picks lie on a pocket or boss that would stand without them, so they do not say that
    /// the whole of it is meant.
    RestStands,
    /// The pocket or boss they lie on reaches across more than half of the body: it may as well be
    /// the body, and the rest what stands on it.
    TooLarge,
    /// The whole pocket or boss, or the faces that go along, do not close either.
    WholeStaysOpen,
}

/// Why [`closing_faces`] names no faces.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ClosingError {
    /// The picks do not close, and the faces they need are not clear.
    Open {
        /// Why.
        why: WhyOpen,
        /// The deletion's own refusal: of the picks, or of the whole where only that was asked.
        /// `None` where the size alone decided.
        cause: Option<Box<LocalError>>,
    },
    /// Bad input (no face, a face not in the body), a stop, a spent budget or a defect.
    Local(LocalError),
}

impl From<LocalError> for ClosingError {
    fn from(e: LocalError) -> Self {
        Self::Local(e)
    }
}

impl WhyOpen {
    /// The reason's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::RunsOut => "picks_run_out",
            Self::RestStands => "rest_stands",
            Self::TooLarge => "feature_too_large",
            Self::WholeStaysOpen => "whole_stays_open",
        }
    }
}

impl fmt::Display for WhyOpen {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::RunsOut => "the picked faces run out into the rest of the body",
            Self::RestStands => "the pocket or boss would stand without the picked faces",
            Self::TooLarge => "the pocket or boss reaches across more than half of the body",
            Self::WholeStaysOpen => "the whole pocket or boss does not close either",
        })
    }
}

impl ClosingError {
    /// The kind: [`ErrorKind::Refused`] for [`ClosingError::Open`], else the cause's.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Open { .. } => ErrorKind::Refused,
            Self::Local(e) => e.kind(),
        }
    }
}

impl fmt::Display for ClosingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Open { why, cause: None } => write!(f, "{why}"),
            Self::Open {
                why,
                cause: Some(cause),
            } => write!(f, "{why}: {cause}"),
            Self::Local(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for ClosingError {}

impl scx_brep::Located for ClosingError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Open { cause: None, .. } => Vec::new(),
            Self::Open {
                cause: Some(cause), ..
            } => cause.loci(),
            Self::Local(e) => e.loci(),
        }
    }
}

/// The faces `picked` needs so that its gap closes, and the body with the gap closed (module docs
/// for the reading). A floor or a top that stands for a whole pocket or boss gives the whole of it,
/// whether or not its own gap would close; any other pick gives `picked` alone where that closes by
/// itself. A face picked twice is one pick.
///
/// Where a larger set is asked after the picks were refused, the healed body's report owes
/// [`Owed::PinRetry`]: the pin retries its deletion too (`delete_faces_grown`).
///
/// One budget ([`Cx::budget`]) pays for all of it, from the first face read: the walks that find the
/// pocket or boss, a deletion that is refused and the one after it. The healed body's report gives
/// that work.
///
/// # Errors
///
/// [`ClosingError::Open`] with why the faces needed are not clear; [`ClosingError::Local`] for the
/// input's refusals, a stop, a spent budget or a defect.
pub fn closing_faces(
    body: &Brep,
    picked: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Closing, ClosingError> {
    let lost = cx.scratch.unreported();
    let (made, work) = cx.counted(|cx| {
        let mut budget = cx.budget();
        let made = closed(body, picked, &mut budget, cx);
        let work = budget.used();
        ((made, work), work)
    });
    // the steps' own notes of it are in `work`
    cx.scratch.take_unreported(lost);
    match made {
        Ok(mut closing) => {
            closing.healed.report.work = work;
            Ok(closing)
        }
        Err(e) => {
            cx.scratch.note_unreported(work);
            Err(e)
        }
    }
}

fn closed(
    body: &Brep,
    picked: &[FaceId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Closing, ClosingError> {
    let stop = cx.stop;
    pay(budget, stop, picked.len())?;
    let del: BTreeSet<FaceId> = picked.iter().copied().collect();
    if let Some(&f) = del.iter().find(|&&f| body.face(f).is_none()) {
        return Err(LocalError::from(LocalRefusal::NoFace(f)).into());
    }
    let lump = Lump::of(body, &del, &mut |n| pay(budget, stop, n))?;
    if let Some(l) = &lump
        && l.faces.len() > del.len()
        && are_bases(body, &del, l, &mut |n| pay(budget, stop, n))?
    {
        if small(body, &l.faces, &mut |n| pay(budget, stop, n))? != Some(true) {
            return Err(ClosingError::Open {
                why: WhyOpen::TooLarge,
                cause: None,
            });
        }
        return with(body, &del, &l.faces, budget, cx)?.map_err(|e| ClosingError::Open {
            why: WhyOpen::WholeStaysOpen,
            cause: Some(Box::new(e)),
        });
    }
    let refused = match with(body, &del, &del, budget, cx)? {
        Ok(closed) => return Ok(closed),
        Err(e) => e,
    };
    let open = |why, cause| ClosingError::Open {
        why,
        cause: Some(Box::new(cause)),
    };
    let whole = match lump {
        Some(l) if l.faces.len() == del.len() => {
            return Err(open(WhyOpen::WholeStaysOpen, refused));
        }
        Some(l) => {
            if !falls(body, &del, &l, budget, cx)? {
                return Err(open(WhyOpen::RestStands, refused));
            }
            if small(body, &l.faces, &mut |n| pay(budget, stop, n))? != Some(true) {
                return Err(open(WhyOpen::TooLarge, refused));
            }
            l.faces
        }
        None => {
            let mut going = Going::of(body, &del, &mut |n| pay(budget, stop, n))?;
            while going
                .take_alone(|_| true, &mut |n| pay(budget, stop, n))?
                .is_some()
            {}
            let mut gone = going.gone;
            if gone.len() == del.len() {
                let rounds = emptied_rounds_on(body, picked, budget, cx)?;
                gone.extend(rounds.into_iter().next_back().unwrap_or_default());
            }
            if gone.len() == del.len() || gone.len() == body.faces().len() {
                return Err(open(WhyOpen::RunsOut, refused));
            }
            gone
        }
    };
    let mut closed = with(body, &del, &whole, budget, cx)?
        .map_err(|_| open(WhyOpen::WholeStaysOpen, refused))?;
    // Owed::PinRetry (RD114): the pin's own (`delete_faces_grown`), one larger set after the picks
    // were refused
    let mark = cx.scratch.owed_mark();
    cx.scratch.owe(Owed::PinRetry, None);
    closed.healed.settle(cx.scratch, mark);
    Ok(closed)
}

/// `body` with `all` deleted, as the closing of the picks `del`. The inner error is a refusal, past
/// which another set may be asked; a stop, a spent budget or a defect is the outer one.
fn with(
    body: &Brep,
    del: &BTreeSet<FaceId>,
    all: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<Closing, LocalError>, ClosingError> {
    let faces: Vec<FaceId> = all.iter().copied().collect();
    let mark = cx.scratch.owed_mark();
    match cx.metered(budget, |cx| delete_faces(body, &faces, cx)) {
        Ok(healed) => Ok(Ok(Closing {
            added: all.difference(del).copied().collect(),
            healed,
        })),
        Err(e) if e.refused() => {
            // the refused try's notes are not the result's
            cx.scratch.take_owed(mark);
            Ok(Err(e))
        }
        Err(e) => Err(e.into()),
    }
}

/// Whether each of `del` is a floor or a top of `lump`: flat, and looking the way one of the flat
/// faces the lump stands on or opens into does.
fn are_bases(
    body: &Brep,
    del: &BTreeSet<FaceId>,
    lump: &Lump,
    pay: &mut Pay<'_>,
) -> Result<bool, LocalError> {
    let normal = |f: FaceId, pay: &mut Pay<'_>| -> Result<Option<Vec3>, LocalError> {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        if !matches!(face.surface(), Surface::Plane(_)) {
            return Ok(None);
        }
        pay(1 + uses_of(face))?;
        Ok(crate::outward_normal(body, f)
            .and_then(|(_, n)| n.normalized())
            .map(scx_num::math::UnitVec3::as_vec))
    };
    let on: BTreeSet<FaceId> = lump.bases.keys().map(|&(g, _)| g).collect();
    let mut looks = Vec::new();
    for g in on {
        looks.extend(normal(g, pay)?);
    }
    for &f in del {
        let Some(n) = normal(f, pay)? else {
            return Ok(false);
        };
        let mut as_one = false;
        for block in looks.chunks(BLOCK) {
            pay(1)?;
            as_one = (block.iter()).any(|m| m.dot(n) > 0.0 && m.cross(n).length() <= LUMP_SINE);
            if as_one {
                break;
            }
        }
        if !as_one {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether what is left of `lump` without the picks `del` falls (module docs, 3).
fn falls(
    body: &Brep,
    del: &BTreeSet<FaceId>,
    lump: &Lump,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let stop = cx.stop;
    let mut going = Going::of(body, del, &mut |n| pay(budget, stop, n))?;
    let mut todo: Vec<FaceId> = del.iter().copied().collect();
    loop {
        while let Some(f) = todo.pop() {
            for &g in going.near(f, &mut |n| pay(budget, stop, n))?.iter() {
                pay(budget, stop, 1)?;
                let (Some(from), Some(to)) = (body.face(f), body.face(g)) else {
                    continue;
                };
                if matches!(to.surface(), Surface::Plane(_))
                    || !lump.faces.contains(&g)
                    || going.gone.contains(&g)
                {
                    continue;
                }
                // the edges of the first are gone through: the face with fewer
                let (a, b) = if uses_of(to) < uses_of(from) {
                    (g, f)
                } else {
                    (f, g)
                };
                if cx.metered(budget, |cx| crate::blend::smooth_between(body, a, b, cx))? {
                    going.take(g, &mut |n| pay(budget, stop, n))?;
                    todo.push(g);
                }
            }
        }
        let among = |f: FaceId| lump.faces.contains(&f);
        match going.take_alone(among, &mut |n| pay(budget, stop, n))? {
            Some(f) => todo.push(f),
            None => break,
        }
    }
    if going.gone.len() == lump.faces.len() {
        return Ok(true);
    }
    let pay = &mut |n| pay(budget, stop, n);
    let mut bounds = Vec::new();
    for &f in lump.faces.difference(&going.gone) {
        bounds.push(bound(body, f, false, pay)?.unwrap_or(LumpBound::Closed));
    }
    for (&(g, _), edges) in &lump.bases {
        bounds.extend(base_bounds(body, g, edges, pay)?);
    }
    Ok(!stands_paid(&bounds, pay)?)
}

/// How the base `g` bounds a lump along its hole of `edges`: a flat one by its normal, a cylinder or a
/// ball by its normals at the ends and middles of those edges, any other closed.
fn base_bounds(
    body: &Brep,
    g: FaceId,
    edges: &[EdgeId],
    pay: &mut Pay<'_>,
) -> Result<Vec<LumpBound>, LocalError> {
    let closed = vec![LumpBound::Closed];
    let Some(face) = body.face(g) else {
        return Ok(closed);
    };
    let radial: Box<dyn Fn(Vec3) -> Vec3> = match face.surface() {
        Surface::Plane(_) => {
            return Ok(vec![
                bound(body, g, true, pay)?.unwrap_or(LumpBound::Closed),
            ]);
        }
        Surface::Cylinder(c) => {
            let a = c.frame().z().as_vec();
            Box::new(move |d| d - a * a.dot(d))
        }
        Surface::Sphere(_) => Box::new(|d| d),
        _ => return Ok(closed),
    };
    let origin = match face.surface() {
        Surface::Cylinder(c) => c.frame().origin(),
        Surface::Sphere(s) => s.frame().origin(),
        _ => return Ok(closed),
    };
    pay(1 + uses_of(face))?;
    let Some((at, n)) = crate::outward_normal(body, g) else {
        return Ok(closed);
    };
    let at = scx_num::vector3d::Point3::ORIGIN + at;
    let out = if radial(at - origin).dot(n) > 0.0 {
        1.0
    } else {
        -1.0
    };
    let mut bounds = Vec::new();
    for &e in edges {
        pay(1)?;
        let Some(e) = body.edge(e) else {
            return Ok(closed);
        };
        let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
            continue;
        };
        for t in [interval.min(), interval.mid(), interval.max()] {
            let n = radial(curve.point(t) - origin) * out;
            bounds.push(LumpBound::Base { n });
        }
    }
    Ok(bounds)
}
