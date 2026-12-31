// Written for solidcorex. Apache-2.0.
//! Two flats whose bodies overlap by exactly the resolution, read as two places (issue 1052).
//!
//! An overlap of the resolution is a real one and stays; only a thinner one is gone (D103, D190).
//! Every stage here takes two places within the coincidence reach for one
//! ([`Operands::coincidence`]), the resolution and the rounding of copies past it, so stage 4 took
//! the two flats for one face and the guard then refused the slab between them, which it could not
//! prove thinner.
//!
//! The answer cannot turn at one site: a corner on a face, an edge along another and the pair
//! itself have to agree. So an operation refused for that slab is asked again with the resolution a
//! rounding finer ([`Finer`]): every stage then reads the flats as two, and nothing else reads
//! otherwise but what lies that rounding under the resolution, which is as drawn at it too
//! ([`least_apart_along`]). The body is finished under the document's own resolution. Where that is
//! refused, the first refusal stands: today the finish refuses the edges across such a slab, as long
//! as the resolution, all but where they measure a rounding over it
//! ([`GeometryCause::EdgeTooShort`](scx_brep::GeometryCause::EdgeTooShort)).
//! [`interference`](crate::interference) asks only whether something is shared, and finishes nothing
//! under the document's resolution.
//!
//! An operation that is built as it is stays so. A cut there leaves the overlap standing.
//!
//! Only flats that face each other, the material of both bodies between them. A floor or a wall a
//! cut leaves of one body is not asked about here.

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Document, Face, FaceSide};
use scx_num::extent3d::Extent3d;
use scx_num::tol::{least_apart_along, rounding_of_copies};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_surface::{Plane, Surface};

use crate::boolean::NoItems;
use crate::error::{BooleanError, BooleanRefusal};
use crate::geom::Operands;

/// How far two facing flats may lean and be asked about: past it they part by more than rounding
/// over any face of a body the resolution can hold.
const LEAN: f64 = 1e-9;

/// The operands under a resolution a rounding finer than their own, at which flats that overlap by
/// the resolution are two places. The ids are the operands'.
pub(crate) struct Finer {
    /// The document of that resolution.
    pub(crate) doc: Document,
    a: Brep,
    b: Brep,
}

impl Finer {
    /// `None` where no two flats of `ops` overlap by the resolution as drawn, or rounding does not
    /// let it be told.
    // perf: one test of two normals for each two planar faces near the common box, asked only of an
    // operation refused or a contact not told; the bodies are finished again where two flats are found.
    pub(crate) fn of(ops: Operands<'_>) -> Option<Self> {
        let least = least_overlap(ops)?;
        let finer = least - 2.0 * rounding_of_copies(ops.size()).mm();
        let zone = ops.a.resolution().zone().mm();
        if zone - finer > zone / 8.0 {
            return None;
        }
        let doc = Document::with_resolution(Resolution::new(Length::from_mm(finer))?);
        let under = |body: &Brep| {
            let made = body.edit().finish_sides_carried(&doc, &[body]);
            made.ok().map(|(body, _)| body)
        };
        Some(Self {
            a: under(ops.a)?,
            b: under(ops.b)?,
            doc,
        })
    }

    pub(crate) const fn ops(&self) -> Operands<'_> {
        Operands {
            a: &self.a,
            b: &self.b,
        }
    }
}

/// `run` on `a` and `b` again, where it was `refused` for what two flats that overlap by the
/// resolution share, with that overlap read as one; its body is finished under `cx`'s document.
///
/// # Errors
///
/// `refused` where that was not why, or it is refused so too. [`BooleanError::Cancelled`].
pub(crate) fn again(
    a: &Brep,
    b: &Brep,
    refused: BooleanError,
    cx: &mut Cx<'_>,
    run: impl FnOnce(&Brep, &Brep, &mut Cx<'_>) -> Result<Done<NoItems>, BooleanError>,
) -> Result<Done<NoItems>, BooleanError> {
    if !matches!(
        refused,
        BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })
    ) {
        return Err(refused);
    }
    let Some(finer) = Finer::of(Operands { a, b }) else {
        return Err(refused);
    };
    let mark = cx.scratch.owed_mark();
    let made = run(
        &finer.a,
        &finer.b,
        &mut Cx::new(&finer.doc, cx.settings, cx.scratch, cx.stop, cx.trace),
    );
    match made {
        Ok(mut done) => {
            let own = done.body.edit();
            if let Ok((body, _)) = own.finish_sides_carried(cx.doc, &[&done.body]) {
                done.body = body;
                return Ok(done);
            }
            cx.scratch.note_unreported(done.report.work);
        }
        Err(BooleanError::Cancelled) => return Err(BooleanError::Cancelled),
        Err(_) => {}
    }
    // what it noted goes with it
    let _ = cx.scratch.take_owed(mark);
    Err(refused)
}

/// A planar face with material on one side: its plane, the unit normal into that material, and its
/// box.
struct Flat<'a> {
    face: Face<'a>,
    plane: &'a Plane,
    into: Vec3,
    over: Extent3d,
}

impl<'a> Flat<'a> {
    fn of(face: Face<'a>) -> Option<Self> {
        let Surface::Plane(plane) = face.surface() else {
            return None;
        };
        let solid = |s| face.shell(s).region().is_solid();
        let n = plane.frame().z().as_vec();
        let into = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (true, false) => n,
            (false, true) => -n,
            _ => return None,
        };
        Some(Self {
            over: face.bounding_box()?,
            face,
            plane,
            into,
        })
    }

    /// Whether every place of `other` stands from `least` to `most` deep in the material behind
    /// this flat's plane: read at the corners of its uv box, as stage 4 reads two planes.
    fn holds(&self, other: &Self, [least, most]: [f64; 2]) -> bool {
        let Some(bx) = other.face.uv_box() else {
            return false;
        };
        let (lo, hi) = (bx.min(), bx.max());
        [(lo.x, lo.y), (hi.x, lo.y), (hi.x, hi.y), (lo.x, hi.y)]
            .into_iter()
            .all(|(u, v)| {
                let p = other.plane.point(Point2::new(u, v));
                let deep = (p - self.plane.frame().origin()).dot(self.into);
                least <= deep && deep <= most
            })
    }
}

/// The least a pair of facing flats of `ops` that overlap by the resolution may stand apart and be
/// two places ([`least_apart_along`]); `None` where there is no such pair.
fn least_overlap(ops: Operands<'_>) -> Option<f64> {
    let (ba, bb) = (ops.a.bounding_box()?, ops.b.bounding_box()?);
    let res = ops.a.resolution();
    let most = ops.coincidence(None, None);
    if ba.are_disjoint(&bb, most) {
        return None;
    }
    let both = ba.union(bb);
    let far = |lo: f64, hi: f64| lo.abs().max(hi.abs());
    let at = [
        far(both.min().x, both.max().x),
        far(both.min().y, both.max().y),
        far(both.min().z, both.max().z),
    ];
    let near = ba.intersect(bb)?;
    let flats = |body| -> Vec<Flat<'_>> { flats_near(body, near) };
    let theirs = flats(ops.b);
    if theirs.is_empty() {
        return None;
    }
    let mut out = f64::INFINITY;
    for mine in flats(ops.a) {
        for other in &theirs {
            if mine.into.dot(other.into) > LEAN - 1.0 || mine.over.are_disjoint(&other.over, most) {
                continue;
            }
            let Some(least) = least_apart_along(res, mine.into, at) else {
                continue;
            };
            let least = least.mm();
            let within = [least, most];
            if mine.holds(other, within) && other.holds(&mine, within) {
                out = out.min(least);
            }
        }
    }
    out.is_finite().then_some(out)
}

fn flats_near(body: &Brep, near: Extent3d) -> Vec<Flat<'_>> {
    body.faces_meeting(near).filter_map(Flat::of).collect()
}
