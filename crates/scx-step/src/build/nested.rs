// Written for solidcorex. Apache-2.0.
//! The closed shells of one surface model that touch along edges they share
//! ([`crate::skeleton::touching`]), built as a solid each: [`split`].
//!
//! A shell that lies in another and is written the other way round is its hollow, which touches the
//! skin where they share an edge. As two solids they would hold the hollow's space twice. So the two
//! stay one body, which waits on [`Waits::NonManifold`](crate::import::Waits::NonManifold) where they
//! share an edge, as the body of all the model's shells did. A solid written inside out beside the
//! others is no such shell, and one that lies in another and faces the same way is a solid as read,
//! as in a model whose shells share nothing
//! ([`Note::ClosedShellWithin`]).
//!
//! That is told from the solids of all the shells. Where the budget ends before one of them is made,
//! or the build is stopped, nothing comes apart: the model is one body, refused for that reason.

use std::borrow::Cow;
use std::sync::Arc;

use scx_algo::box_tree::BoxTree;
use scx_base::union_find::Sets;
use scx_bodyq::{PointClass, classify_point_under};
use scx_brep::op::{Cx, Event, Proofs};
use scx_brep::{Brep, EdgeShape, Region};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;
use scx_p21::Exchange;

use super::{Result, instead, old, unnumbered};
use crate::import::{BuildError, Built, BuiltBodies, HollowDoubt, Note};
use crate::{ImportWarning, ImportedBody, ReadOptions, ShellPlan, SolidOrSheet};

#[cfg(test)]
mod tests;

/// The phase of the build of shells that a hollow ties together, as one body.
const TIED: &str = "nested.tied";
/// The phase after it, where the budget did not tell which of them are hollows.
const UNTOLD: &str = "nested.untold";

/// The bodies of `body`, whose closed shells touch ([`crate::skeleton::touching`]): one of each
/// shell, but one of all those that hollows tie together ([`opposed`]). `number` gives the number of
/// the shell at a place in the list under [`Numbering::V0_8`](crate::Numbering::V0_8), and a body has
/// that of its first; under the file's own lists a body has the numbers of its shells. One body of all
/// of them where a build ends for want of budget ([`short`]) or is stopped.
pub(super) fn split<'a>(
    ex: &Exchange,
    body: &ImportedBody,
    number: impl Fn(usize) -> usize,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> BuiltBodies<'a> {
    let mut budget = cx.budget();
    let found = cx.counted(|cx| {
        let places = body.shells.iter().map(|s| s.place);
        let least = (body.source).least_place(places, &mut budget, cx.stop);
        (least, budget.used().min(budget.limit()))
    });
    let (least, ended) = match found {
        Ok(least) => (least, None),
        Err(why) => (None, Some(why)),
    };
    let of = |k: usize, shells: Vec<ShellPlan>| {
        let source = body.source.of_shells(&shells, least, number(k));
        ImportedBody {
            entity: body.entity,
            number: source
                .numbers()
                .first()
                .copied()
                .unwrap_or_else(|| number(k)),
            name: body.name.clone(),
            kind: body.kind,
            representation: body.representation,
            context: body.context,
            shells,
            proved_to: body.proved_to,
            source: Arc::new(source),
        }
    };
    let build = |plan: ImportedBody, cx: &mut Cx<'_>| {
        let made = if cx.stop.is_set() {
            Err(BuildError::Cancelled)
        } else {
            unnumbered(ex, &plan, opts, cx)
        };
        (plan, made)
    };
    // The model as one body, which is never a solid: its shells share edges.
    let together = |why: BuildError, cx: &mut Cx<'_>| {
        let whole = of(0, body.shells.clone());
        let made = match why {
            BuildError::Cancelled => Err(why),
            why => instead(ex, &whole, why, opts, cx)
                .and_then(|made| old::numbered(ex, &whole, opts, made, cx)),
        };
        BuiltBodies {
            bodies: vec![(Cow::Owned(whole), made)],
            warnings: Vec::new(),
        }
    };
    if let Some(why) = ended {
        return together(why, cx);
    }
    let mut every: Vec<(ImportedBody, Result<Built>)> = Vec::with_capacity(body.shells.len());
    for (k, shell) in body.shells.iter().enumerate() {
        let before = cx.scratch.overruns();
        let (plan, made) = build(of(k, vec![shell.clone()]), cx);
        if cx.stop.is_set() {
            return together(BuildError::Cancelled, cx);
        }
        if let Some(why) = short(&made, cx.scratch.overruns() > before, cx) {
            return together(why, cx);
        }
        every.push((plan, made));
    }
    let (at, solids): (Vec<usize>, Vec<Piece<'_>>) = every
        .iter()
        .enumerate()
        .filter_map(|(k, (_, made))| {
            let b = made.as_ref().ok().filter(|b| b.surfaces.is_none())?;
            let turned = |n: &Note| matches!(n, Note::TurnedShell { .. });
            let turned = b.notes.iter().any(turned);
            let body = &b.body;
            Some((k, Piece { body, turned }))
        })
        .unzip();
    match opposed(&solids, cx) {
        Ok(tied) => {
            // The places in `at` rise, so the lowest of a set is its first shell.
            let mut groups: Vec<Vec<usize>> = vec![Vec::new(); body.shells.len()];
            for (i, &k) in at.iter().enumerate() {
                if let Some(of) = at
                    .get(tied.root(i))
                    .and_then(|&first| groups.get_mut(first))
                {
                    of.push(k);
                }
            }
            let mut gone = vec![false; body.shells.len()];
            for of_one in groups.into_iter().filter(|g| g.len() > 1) {
                let (Some(&first), Some((_, others))) = (of_one.first(), of_one.split_first())
                else {
                    continue;
                };
                for &k in others {
                    if let Some(gone) = gone.get_mut(k) {
                        *gone = true;
                    }
                }
                let shells = of_one.iter().filter_map(|&k| body.shells.get(k).cloned());
                let before = cx.scratch.overruns();
                cx.trace.event(Event::Phase(TIED));
                let (plan, mut made) = build(of(first, shells.collect()), cx);
                // One of these is another's hollow, or may be: a body that leaves it a solid for
                // want of budget is none.
                if cx.scratch.overruns() > before && made.as_ref().is_ok_and(untold) {
                    cx.trace.event(Event::Phase(UNTOLD));
                    made = instead(ex, &plan, exhausted(cx), opts, cx);
                }
                if let Some(slot) = every.get_mut(first) {
                    *slot = (plan, made);
                }
            }
            let mut gone = gone.into_iter();
            every.retain(|_| !gone.next().unwrap_or_default());
        }
        Err(why) => return together(why, cx),
    }
    // To 0.8.0 the model was one body, and its faces had their numbers in that.
    let mut built: Vec<&mut Built> = (every.iter_mut())
        .filter_map(|(_, made)| made.as_mut().ok())
        .collect();
    let numbered = old::number(ex, body, opts, &mut built, cx);
    if let Err(why) = numbered {
        return together(why, cx);
    }
    // A body stopped above may be refused for another reason, so the stop itself is asked.
    if cx.stop.is_set() {
        return together(BuildError::Cancelled, cx);
    }
    let model = body.entity;
    let mut warnings = Vec::new();
    if every.len() > 1 {
        let shells = body.shells.len();
        warnings.push(ImportWarning::ClosedShellsApart { model, shells });
        for (plan, made) in &every {
            warnings.extend(left_out(plan, made));
        }
    }
    let bodies = every.into_iter().map(|(p, m)| (Cow::Owned(p), m)).collect();
    BuiltBodies { bodies, warnings }
}

/// Why nothing is known of a shell that was `made` no solid: work or room ran out, in its own
/// build or in that of a face its sheet leaves out. With more it may be a solid, and another shell
/// its hollow. `None` for a solid, and for a shell refused for what the file says.
///
/// `ran_out` tells that a step's budget ended meanwhile ([`scx_brep::op::Scratch::overruns`]): what
/// a step answers then may name another cause.
fn short(made: &Result<Built>, ran_out: bool, cx: &Cx<'_>) -> Option<BuildError> {
    let ended = |why: &&BuildError| why.kind() == ErrorKind::Exhausted;
    let own = match made {
        Ok(b) => match &b.surfaces {
            Some(sheet) => {
                let faces = sheet.left_out.iter().map(|u| &u.why);
                core::iter::once(&sheet.refused).chain(faces).find(ended)
            }
            None if b.kind == SolidOrSheet::Solid => return None,
            None => None,
        },
        Err(why) => Some(why).filter(ended),
    };
    if ran_out {
        return Some(exhausted(cx));
    }
    own.cloned()
}

/// That the budget of the operation ran out, by the limit it was given.
pub(super) fn exhausted(cx: &Cx<'_>) -> BuildError {
    let limit = cx.settings.budget().limit();
    BuildError::Exhausted(Exhausted { limit })
}

/// Whether a shell of `built` is a solid only as nobody could tell whether it is a hollow.
fn untold(built: &Built) -> bool {
    let open = [HollowDoubt::Open, HollowDoubt::AroundUntold];
    let mut notes = built.notes.iter();
    notes.any(|n| matches!(n, Note::ClosedShellWithin { why, .. } if open.contains(why)))
}

/// The shells of `body`, one of several bodies of its model, where it was `made` none: not said of
/// a build that was stopped.
pub(super) fn left_out(
    body: &ImportedBody,
    made: &Result<Built>,
) -> impl Iterator<Item = ImportWarning> {
    let refused = matches!(made, Err(why) if !matches!(why, BuildError::Cancelled));
    let shells = body.shells.iter().filter(move |_| refused);
    shells.map(|s| ImportWarning::ShellLeftOut {
        model: body.entity,
        shell: s.entity,
    })
}

/// A closed shell built as a solid of its own.
struct Piece<'a> {
    body: &'a Brep,
    /// Whether the file wrote it inside out ([`Note::TurnedShell`](crate::Note::TurnedShell)).
    turned: bool,
}

/// The `pieces`, each by its place in the list, with those that lie in another written the other way
/// round in one set with that other. Pieces that all face one way ask nothing.
///
/// # Errors
///
/// [`BuildError::Cancelled`], and [`BuildError::Exhausted`] where the budget ends before every pair is
/// settled: which pairs are by then depends on the order of the list.
fn opposed(pieces: &[Piece<'_>], cx: &mut Cx<'_>) -> Result<Sets<usize>> {
    let turned = pieces.iter().filter(|p| p.turned).count();
    if turned == 0 || turned == pieces.len() {
        return Ok(Sets::default());
    }
    // perf: only a model with a shell inside out pays this: its boxes, and the points of each
    // shell whose box meets that of one the other way round, as far as the first that is outside.
    let mut budget = cx.budget();
    cx.counted(|cx| {
        let found = look(pieces, cx.settings.proofs, &mut budget, cx.stop);
        (found, budget.used().min(budget.limit()))
    })
}

/// [`opposed`] on `budget`.
fn look(
    pieces: &[Piece<'_>],
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sets<usize>> {
    let faces: usize = pieces.iter().map(|p| p.body.faces().len()).sum();
    charge(budget, (pieces.len() + faces) as u64)?;
    let (at, boxes): (Vec<usize>, Vec<Extent3d>) = pieces
        .iter()
        .enumerate()
        .filter_map(|(k, p)| Some((k, p.body.bounding_box()?)))
        .unzip();
    // A body with no box may lie in any and any in it.
    let mut out = Sets::default();
    if at.len() < pieces.len() {
        (1..pieces.len()).for_each(|k| {
            out.join(0, k);
        });
        return Ok(out);
    }
    let met = BoxTree::new(&boxes).self_pairs_until(0.0, || {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        charge(budget, 1)
    })?;
    for (a, b) in met {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        let (Some(x), Some(y)) = (pieces.get(a), pieces.get(b)) else {
            continue;
        };
        if x.turned == y.turned {
            continue;
        }
        // That the box of one is in the other's is not asked: a slanted face's box is wider than
        // the face.
        for (x, y) in [(x, y), (y, x)] {
            if !outside(x.body, y.body, proofs, budget, stop)? {
                out.join(a, b);
            }
        }
    }
    Ok(out)
}

fn charge(budget: &mut Budget, work: u64) -> Result<()> {
    budget.charge(work).map_err(BuildError::Exhausted)
}

/// Whether a point of `x` is found outside `y`, a point in each face, and the middles of the edges
/// where every face's is on `y`: then `x` does not lie in `y`.
fn outside(x: &Brep, y: &Brep, proofs: Proofs, budget: &mut Budget, stop: &Stop) -> Result<bool> {
    let mut within = false;
    for f in x.faces() {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        let point = f.inner_point_by(|n| budget.charge(1 + n));
        let point = point.map_err(BuildError::Exhausted)?;
        match side(y, point, proofs, budget, stop)? {
            Side::Out => return Ok(true),
            Side::In => within = true,
            Side::Open => {}
        }
    }
    if within {
        return Ok(false);
    }
    for e in x.edges() {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        charge(budget, 1)?;
        let point = match e.shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            EdgeShape::Collapsed => None,
        };
        match side(y, point, proofs, budget, stop)? {
            Side::Out => return Ok(true),
            Side::In => return Ok(false),
            Side::Open => {}
        }
    }
    Ok(false)
}

/// Where a point lies against a solid.
enum Side {
    In,
    Out,
    /// On it, or not told of this point: another may tell.
    Open,
}

fn side(
    y: &Brep,
    p: Option<Point3>,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Side> {
    let Some(p) = p else {
        return Ok(Side::Open);
    };
    match classify_point_under(y, p, proofs, budget, stop) {
        Ok(PointClass::In(r)) if y.region(r).is_some_and(Region::is_solid) => Ok(Side::In),
        Ok(PointClass::In(_)) => Ok(Side::Out),
        Err(e) if e.kind() == ErrorKind::Cancelled => Err(BuildError::Cancelled),
        Err(e) if e.kind() == ErrorKind::Exhausted => {
            let limit = budget.limit();
            Err(BuildError::Exhausted(Exhausted { limit }))
        }
        Ok(_) | Err(_) => Ok(Side::Open),
    }
}
