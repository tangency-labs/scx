// Written for solidcorex. Apache-2.0.
//! The pin's binary boolean under most of SolidCraft's rules for trying again, not the bare operation.
//!
//! The lab compares scx with what a SolidCraft user gets, and SolidCraft never hands on what one
//! call of `solidcore_ops::boolean::boolean` answers: its `boolean`
//! (`crates/kernel-solidcore/src/smlib_boolean.rs` at the pin) reads a doubtful contact again,
//! holds the answer against the dips an intersection added a crossing at
//! (`solidcore_ops::session::settling_contacts_held`), and with a ball face takes the latitudes
//! the other way and refuses a union that lost one of its pieces. Where two edges cross by a hair
//! it tries again with the crossing (`settling_short_lines`), and where an edge that grazes a face
//! crossed it twice close together it holds the answer against points of the two bodies' faces,
//! and tries again with one vertex for both (`settling_grazes`). The bare call can therefore
//! give a wrong body where the application refuses or builds the right one
//! (`tests/booleans.rs` has such cases). [`boolean`] follows that wrapper on `solidcore-ops`' bodies,
//! but for what is listed here.
//!
//! SolidCraft imports its operands from their records, so a caller with native bodies reads them
//! back first (the lab's `as_read`; the difftest's recorder has records to begin with).
//!
//! Not taken over, because only the application's own body has it: solids that touch along an
//! edge sharing it, a screw's shaft, and a body kept though it fails the check where its
//! operands already failed the same tests. Here such a body does not stand, which matters
//! only where another reading's answer does.
//!
//! Two decisions of the application are missing here for no such reason (row PF10501), so an
//! answer of [`boolean`] is not shown to be the application's where they act:
//! - It reads the contacts by `settling_splits_held`, which also tries again without the splits at
//!   a vertex just the tolerance off an edge where the answer came apart (`whole`). Here
//!   `settling_contacts_held` is called directly, and a region too many stands.
//! - Around that it calls `settling_poles`, which tries again with the points beside a surface's
//!   pole taken as on it where the answer does not integrate (`integrates`). Here only the choice
//!   of latitudes asks whether the volume can be measured, and only with a ball face.

use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_ops::boolean::BooleanOp;
use solidcore_ops::check::CheckLevel;
use solidcore_record::brep::Surface;

/// Why the application gives no body.
pub enum Refusal {
    /// The kernel's error.
    Pin(ops::Error),
    /// The answer is wrong where a side of one body dips through a face of the other.
    Refuted,
    /// The union holds less than the largest of its pieces.
    LostMaterial,
}

type Made = Result<Option<Body>, Refusal>;

/// How much smaller than its largest piece, as a share of it, a union may measure (the
/// application's `LOST`).
const LOST: f64 = 1e-4;

/// The accuracy the volumes are integrated to (the application's).
const VOLUME_ACCURACY: f64 = 1e-8;

fn stopped(e: &Refusal) -> bool {
    matches!(
        e,
        Refusal::Pin(ops::Error::Cancelled | ops::Error::OutOfFuel { .. })
    )
}

fn has_ball_face(body: &Body) -> bool {
    body.to_record().is_ok_and(|(record, _)| {
        record
            .faces
            .iter()
            .any(|f| matches!(f.surface, Surface::Sphere { .. }))
    })
}

/// Whether the full check accepts the answer; an empty result and stopped work stand. The
/// application checks the body its record gives (`validation::check_decoded`), not the native one:
/// the two can fail differently (`tests/booleans.rs`).
fn stands(made: &Made) -> bool {
    match made {
        Ok(Some(body)) => body
            .to_record()
            .and_then(|(record, _)| Body::from_record(&record, true))
            .and_then(|(read, _)| read.check(CheckLevel::All))
            .is_ok_and(|r| r.failures == 0),
        Ok(None) => true,
        Err(e) => stopped(e),
    }
}

/// Whether the union `made` measures less than the largest of `pieces`.
fn lost_a_piece(made: &Made, pieces: [&Body; 2]) -> bool {
    let Ok(Some(body)) = made else { return false };
    let Ok(volume) = body.volume(VOLUME_ACCURACY) else {
        return false;
    };
    let largest = pieces
        .iter()
        .filter_map(|p| p.volume(VOLUME_ACCURACY).ok())
        .fold(0.0, f64::max);
    volume < largest * (1.0 - LOST)
}

/// How many points of each operand's faces [`held_against`] takes, at most, and the spacing asked,
/// so small that it is coarsened to give that many (the application's).
const HELD_AGAINST: usize = 512;
const HELD_SPACING: f64 = 1e-3;

/// How far one vertex for two crossings can move the result's walls, in mm, at most (the
/// application's `MOVED`).
const MOVED: f64 = 0.02;

/// Which of `points` lie within `reach` of a face of `body`.
fn within(body: &Body, points: &[[f64; 3]], reach: f64) -> ops::Result<Vec<bool>> {
    let (_, order) = body.to_record()?;
    let faces = body.face_distances_within(&order, points, reach)?;
    let near = |i: usize| {
        let mut at = faces.iter().filter_map(|f| f.get(i).copied().flatten());
        at.any(|d| d <= reach)
    };
    Ok((0..points.len()).map(near).collect())
}

/// Whether a point spread over the faces of `a` and `b` proves `made`, `a` op `b`, wrong. A point
/// near both bodies' faces says nothing, nor does one the result has a wall as near to: as near as
/// [`MOVED`], or as the loosest edge of the two.
fn held_against(a: &Body, b: &Body, op: BooleanOp, made: Option<&Body>) -> ops::Result<bool> {
    let (mut points, mut moved) = (Vec::new(), MOVED);
    for body in [a, b] {
        let (record, order) = body.to_record()?;
        let taken = body.area_samples(
            &order,
            HELD_SPACING,
            HELD_AGAINST,
            ops::measure::AreaPart::ALL,
        )?;
        points.extend(taken.points.into_iter().map(|p| p.point));
        moved = record.edges.iter().fold(moved, |m, e| m.max(e.tolerance));
    }
    let (by_a, by_b) = (within(a, &points, moved)?, within(b, &points, moved)?);
    let points: Vec<_> = points
        .into_iter()
        .zip(by_a.into_iter().zip(by_b))
        .filter_map(|(p, (a, b))| (!(a && b)).then_some(p))
        .collect();
    // (a look can fill in what the body lacks: it looks at a copy)
    let made = made.map(Body::copy).transpose()?;
    let at = ops::boolean::refuting_point(a, b, op, made.as_ref(), &points, moved)?;
    Ok(at.is_some())
}

/// `a` op `b` under SolidCraft's contact and latitude rules; `None` for an empty result.
///
/// # Errors
/// [`Refusal`].
pub fn boolean(a: &Body, b: &Body, op: BooleanOp) -> Made {
    let balls = has_ball_face(a) || has_ball_face(b);
    let lost = |made: &Made| balls && op == BooleanOp::Union && lost_a_piece(made, [a, b]);
    let once = || {
        let (a, b) = (
            a.copy().map_err(Refusal::Pin)?,
            b.copy().map_err(Refusal::Pin)?,
        );
        ops::boolean::boolean(a, b, op).map_err(Refusal::Pin)
    };
    let read = || ops::session::settling_short_lines(once, stands);
    let refuted = |made: &Made, dips: &[[f64; 3]]| -> Option<Made> {
        let body = made.as_ref().ok()?.as_ref();
        // a point the kernel cannot place shows nothing
        let at = ops::boolean::refuting_point(a, b, op, body, dips, 0.0).ok()?;
        at.map(|_| Err(Refusal::Refuted))
    };
    // an answer in place of a refusal is to be right at every dip; one that cannot be placed says no
    let shown = |made: &Made, dips: &[[f64; 3]]| {
        made.as_ref().is_ok_and(|body| {
            ops::boolean::right_at_every_point(a, b, op, body.as_ref(), dips).unwrap_or(false)
        })
    };
    let contacts =
        || ops::session::settling_contacts_held(read, |m| stands(m) && !lost(m), refuted, shown);
    let attempt = || {
        if !balls {
            return contacts();
        }
        // perf: the full check once more on every boolean with a ball face, as the application
        let measured = |m: &Made| match m {
            Ok(Some(body)) => body.volume(VOLUME_ACCURACY).is_ok(),
            _ => true,
        };
        ops::session::settling_latitudes(contacts, |m| stands(m) && measured(m) && !lost(m))
    };
    let held = |m: &Made| {
        let made = m.as_ref().map_err(stopped)?;
        held_against(a, b, op, made.as_ref()).map_err(|e| stopped(&Refusal::Pin(e)))
    };
    // perf: where an edge grazes a face, up to 1024 points of the operands placed in the answer,
    // and the operation once more, as the application
    let made = ops::session::settling_grazes(
        attempt,
        |m| stands(m) && !lost(m),
        |m| matches!(held(m), Ok(true)).then_some(Err(Refusal::Refuted)),
        |m| held(m).map_or_else(|stop| stop, |wrong| !wrong),
    );
    if lost(&made) {
        return Err(Refusal::LostMaterial);
    }
    made
}
