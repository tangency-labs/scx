// Written for solidcorex. Apache-2.0.
//! A face's inner loops nested inside its outer loop and outside each other: the pin's
//! `AssertValid` face test 37 (`sm_AssertTestFace37`, `topology/face/p4.rs`
//! `assert_test_face37`). [`run`] lists each inner loop that fails as
//! [`Finding::LoopNotNested`].
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `assert_test_face37`: the first loop is the outer one; each other loop's sample point must lie inside it and inside no other inner loop | [`run`], every scope (the pin runs it at every validity level with geometry) |
//! | `loop_sample_uv_point`: the uv point at the middle of the loop's first edge use that evaluates | [`sample`]: the middle of the first use with a pcurve |
//! | `SmLoop::ContainsUVPoint` to the face tolerance mapped to uv | [`FaceRecord::contains_uv`] of a record of that one loop: certified, [`UvSide::Near`] where the enclosures cannot part the point from the loop |
//! | the winding hull that skips a loop which cannot hold the point (not upstream) | none: each one-loop record's boundary tree prunes by its boxes |
//!
//! **The outer loop.** An scx face lists its outer loop first when it has one: the first loop
//! runs counter-clockwise in uv ([`LoopRecord::is_outer`]). A face whose loops are all holes
//! (a sphere or torus face with holes, the region holes in the whole domain) has no outer
//! loop to lie in; its loops are each asked only to lie outside every other.
//!
//! **Inside a loop.** A one-loop record's region is the loop's inside where the loop runs
//! counter-clockwise, and the rest of the domain where it runs clockwise (a hole). So a
//! point lies within a loop where that record answers [`UvSide::Inside`] for a
//! counter-clockwise loop and [`UvSide::Outside`] for a clockwise one.
//!
//! **What fails.** An inner loop whose sample is not inside the outer loop (outside it, or
//! [`UvSide::Near`] it: on its boundary, as the pin fails `OnBoundary`), or is within
//! another inner loop. As in the pin, a loop with no sample (all its uses points), a loop
//! whose turning does not show and a containment the enclosures leave open pass.
//!
//! The work charged is one unit per containment asked.

use scx_brep::{Brep, Face, FaceRecord, LoopRecord, UseGeom, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;

use crate::error::CheckError;
use crate::findings::Finding;

/// The inner loops of the body's faces that are not nested, by face id and loop index.
pub(crate) fn run(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    let mut out = Vec::new();
    for face in body.faces() {
        if face.record().loops.len() < 2 {
            continue;
        }
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let failed = unnested(face.record(), |asked| {
            budget
                .charge(asked)
                .map_err(|e| CheckError::Exhausted { limit: e.limit })
        })?;
        out.extend(failed.into_iter().map(|f| Finding::LoopNotNested {
            face: face.id(),
            inner: f.inner,
            within: f.within,
        }));
    }
    Ok(out)
}

/// Whether `face`'s loops are proved to bound no region of its surface: an inner loop lies
/// outside the outer one, or within another inner loop. [`check`](crate::check) also lists an
/// inner loop whose sample lies on the outer one ([`UvSide::Near`]); that is no proof, and is
/// not counted here.
#[must_use]
pub fn loops_unnested(face: Face<'_>) -> bool {
    let read = unnested(face.record(), |_| Ok::<(), core::convert::Infallible>(()));
    let Ok(failed) = read;
    failed.iter().any(|f| f.side != UvSide::Near)
}

/// An inner loop that is not nested.
struct Failed {
    inner: usize,
    /// The other inner loop it lies within; `None` where it fails against the outer loop.
    within: Option<usize>,
    /// Where its sample lies against the loop it fails.
    side: UvSide,
}

/// The inner loops of the face record `rec` that are not nested (module docs), `charge` asked
/// for the containments of each.
fn unnested<E>(
    rec: &FaceRecord,
    mut charge: impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<Failed>, E> {
    let mut out = Vec::new();
    if rec.loops.len() < 2 {
        return Ok(out);
    }
    let alone: Vec<Alone> = rec.loops.iter().map(|lp| Alone::of(rec, lp)).collect();
    // the outer loop, when the face has one: the first, turning counter-clockwise
    let outer = alone.first().filter(|a| a.ccw == Some(true));
    let first_inner = usize::from(outer.is_some());
    for (inner, lp) in rec.loops.iter().enumerate().skip(first_inner) {
        let Some(p) = sample(lp) else {
            continue;
        };
        charge((alone.len() - 1) as u64)?;
        if let Some(side @ (UvSide::Outside | UvSide::Near)) = outer.and_then(|o| o.holds(p)) {
            out.push(Failed {
                inner,
                within: None,
                side,
            });
            continue;
        }
        let within = alone
            .iter()
            .enumerate()
            .skip(first_inner)
            .find(|&(j, a)| j != inner && a.holds(p) == Some(UvSide::Inside))
            .map(|(j, _)| j);
        if within.is_some() {
            out.push(Failed {
                inner,
                within,
                side: UvSide::Inside,
            });
        }
    }
    Ok(out)
}

/// One loop of a face as a face record of its own, and which way it turns.
struct Alone {
    rec: FaceRecord,
    ccw: Option<bool>,
}

impl Alone {
    fn of(face: &FaceRecord, lp: &LoopRecord) -> Self {
        let rec = FaceRecord::new(face.surface.clone(), face.sides, vec![lp.clone()]);
        let ccw = rec.is_bounded_region();
        Self { rec, ccw }
    }

    /// Where `p` lies against the loop's inside: [`UvSide::Inside`] within it, `None` where
    /// the loop's turning or the point's side does not show.
    fn holds(&self, p: Point2) -> Option<UvSide> {
        let side = self.rec.contains_uv(p)?;
        Some(match (self.ccw?, side) {
            (_, UvSide::Near) => UvSide::Near,
            (true, s) => s,
            (false, UvSide::Inside) => UvSide::Outside,
            (false, UvSide::Outside) => UvSide::Inside,
        })
    }
}

/// The loop's sample point: the middle of its first use with a pcurve (the pin's
/// `loop_sample_uv_point`, the middle of the first edge use that evaluates); `None` for a
/// loop of points alone.
fn sample(lp: &LoopRecord) -> Option<Point2> {
    lp.uses.iter().find_map(|u| match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            let p = curve.point(0.5 * (interval.min() + interval.max()));
            (p.x.is_finite() && p.y.is_finite()).then_some(p)
        }
        UseGeom::Point(_) => None,
    })
}
