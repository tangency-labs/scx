// Written for solidcorex. Apache-2.0.
//! How many edge uses a body's faces have, against how many the file lists for them.
//!
//! A file may bound many faces by one `EDGE_LOOP`, one face many times by one bound, and list one
//! face many times in its shells, each in a few bytes. The build makes every face with uses of its
//! own, so such a body takes memory and time for its faces times its edges: a file of a megabyte
//! asks for gigabytes. A loop of a sound body bounds one face, or two where the body has both
//! sides of it, so a body with far more uses than the file lists is refused before any face is
//! made.

use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use scx_p21::error::{Counted, Limit};
use scx_p21::{Exchange, P21Error, Param};

use super::{MAX_BOUNDS, Result};
use crate::FacePlan;
use crate::import::BuildError;
use crate::skeleton::{Loop, flat};

/// How often a body may have each use the file lists, all its faces together: twice what the two
/// sides of every loop take.
const TIMES_LISTED: usize = 4;

/// The uses a body may have besides [`TIMES_LISTED`] times those the file lists: a small body's
/// faces may share one loop that often. Not [`MAX_BOUNDS`]: a face may have that many loops of its
/// own, which the file lists one by one, but not one loop that many times.
const ANY_BODY: usize = 10_000;

/// The uses of some of a body's faces ([`count`]).
pub(super) struct Uses {
    /// Those the file lists: of each loop, once.
    listed: usize,
    /// Those the faces have.
    used: usize,
    /// The first face with more than [`MAX_BOUNDS`] bounds, and how many it lists.
    crowded: Option<(u64, usize)>,
}

impl Uses {
    /// The most the faces may have.
    pub(super) const fn limit(&self) -> usize {
        self.listed
            .saturating_mul(TIMES_LISTED)
            .saturating_add(ANY_BODY)
    }

    /// Whether the faces, of the body `body`, have few enough uses to be built.
    ///
    /// # Errors
    ///
    /// [`Limit::TooManyItems`]: of the body's [`Counted::Uses`], or of the [`Counted::Bounds`] of
    /// its first face with more than [`MAX_BOUNDS`], which the build refuses the body for.
    pub(super) fn within(&self, body: u64) -> Result<()> {
        if self.used <= self.limit() {
            return Ok(());
        }
        Err(match self.crowded {
            Some((face, count)) => too_many_bounds(face, count),
            None => too_many(body, Counted::Uses, self.used, self.limit()),
        })
    }
}

/// Whether `faces`, those of the body `body` in the order it lists them, have few enough uses to
/// be built.
///
/// # Errors
///
/// As [`Uses::within`].
pub(super) fn bounded<'a>(
    ex: &Exchange,
    body: u64,
    faces: impl IntoIterator<Item = &'a FacePlan>,
) -> Result<()> {
    count(ex, faces).within(body)
}

/// Counts the uses of `faces`, in the order their body lists them.
///
/// Every face and every loop is read once, however often it is listed. A loop of no use, or a
/// bound the walk cannot follow, counts as one: the build refuses it, but only after its searches
/// have passed it once for each time it is listed. It is also one the file lists, so a body whose
/// every bound is such a one is refused by the first of them, as any other.
pub(super) fn count<'a>(ex: &Exchange, faces: impl IntoIterator<Item = &'a FacePlan>) -> Uses {
    let mut read: BTreeMap<u64, usize> = BTreeMap::new();
    let mut loops: BTreeMap<u64, usize> = BTreeMap::new();
    let (mut listed, mut used) = (0_usize, 0_usize);
    let mut crowded = None;
    for plan in faces {
        let uses = match read.entry(plan.entity) {
            Entry::Occupied(uses) => *uses.get(),
            Entry::Vacant(slot) => {
                let bounds = bounds(ex, plan.entity);
                if bounds.len() > MAX_BOUNDS {
                    crowded.get_or_insert((plan.entity, bounds.len()));
                }
                let mut uses = 0_usize;
                for bound in bounds {
                    // A bound with no loop to read is one by its own id, or its face's.
                    let bound = bound.as_ref_id().unwrap_or(plan.entity);
                    let l = loop_of(ex, bound).unwrap_or(bound);
                    uses = uses.saturating_add(*loops.entry(l).or_insert_with(|| {
                        let own = uses_of(ex, l).max(1);
                        listed = listed.saturating_add(own);
                        own
                    }));
                }
                *slot.insert(uses)
            }
        };
        used = used.saturating_add(uses);
    }
    Uses {
        listed,
        used,
        crowded,
    }
}

/// Whether `face` may be built by itself, of the body `body`.
///
/// # Errors
///
/// As [`bounded`], and for more than [`MAX_BOUNDS`] bounds whatever their uses: the build
/// refuses such a face before it reads one.
pub(super) fn alone(ex: &Exchange, body: u64, face: &FacePlan) -> Result<()> {
    let count = bounds(ex, face.entity).len();
    if count > MAX_BOUNDS {
        return Err(too_many_bounds(face.entity, count));
    }
    bounded(ex, body, [face])
}

/// The refusal of face `face`, which lists `count` bounds, more than [`MAX_BOUNDS`].
pub(super) fn too_many_bounds(face: u64, count: usize) -> BuildError {
    too_many(face, Counted::Bounds, count, MAX_BOUNDS)
}

fn too_many(id: u64, what: Counted, count: usize, limit: usize) -> BuildError {
    P21Error::Exhausted(Limit::TooManyItems {
        id,
        what,
        count,
        limit,
    })
    .into()
}

/// The bounds face `face` lists.
pub(super) fn bounds(ex: &Exchange, face: u64) -> &[Param] {
    ex.get(face)
        .and_then(|f| {
            f.record("ADVANCED_FACE")
                .or_else(|| f.record("FACE_SURFACE"))
                .or_else(|| flat(f, |i| ex.get(i)))
        })
        .and_then(|p| p.get(1)?.as_list())
        .unwrap_or_default()
}

/// The loop of bound `bound`.
pub(super) fn loop_of(ex: &Exchange, bound: u64) -> Option<u64> {
    let b = ex.get(bound)?;
    b.record("FACE_OUTER_BOUND")
        .or_else(|| b.record("FACE_BOUND"))?
        .get(1)?
        .as_ref_id()
}

/// How many uses loop `l` gives a face it bounds, as the build reads it ([`Loop::of`]): an
/// `EDGE_LOOP`'s oriented edges, a `POLY_LOOP`'s sides, and one for the point of a
/// `VERTEX_LOOP`. The searches for edges to join read an instance's `EDGE_LOOP` whatever other
/// loop it is, so a longer one counts instead.
fn uses_of(ex: &Exchange, l: u64) -> usize {
    let Some(e) = ex.get(l) else {
        return 0;
    };
    let len = |p: &[Param]| p.get(1).and_then(Param::as_list).map_or(0, <[Param]>::len);
    let read = match Loop::of(e) {
        Some(Loop::Vertex(_)) => 1,
        Some(Loop::Poly(p) | Loop::Edge(p)) => len(p),
        None => 0,
    };
    read.max(e.record("EDGE_LOOP").map_or(0, len))
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
mod tests;
