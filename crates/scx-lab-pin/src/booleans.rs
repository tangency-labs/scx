// Written for solidcorex. Apache-2.0.
//! The pin's binary boolean under SolidCraft's contact and latitude rules, not the bare operation.
//!
//! The lab compares scx with what a SolidCraft user gets, and SolidCraft never hands on what one
//! call of `solidcore_ops::boolean::boolean` answers: its `boolean`
//! (`crates/kernel-solidcore/src/smlib_boolean.rs` at the pin) reads a doubtful contact again,
//! holds the answer against the dips an intersection added a crossing at
//! (`solidcore_ops::session::settling_contacts_held`), and with a ball face takes the latitudes
//! the other way and refuses a union that lost one of its pieces. The bare call can therefore
//! give a wrong body where the application refuses or builds the right one
//! (`tests/booleans.rs` has such cases). [`boolean`] is that wrapper on `solidcore-ops`' bodies.
//!
//! SolidCraft imports its operands from their records, so a caller with native bodies reads them
//! back first (the lab's `as_read`; the difftest's recorder has records to begin with).
//!
//! Not taken over, because only the application's own body has it: solids that touch along an
//! edge sharing it, a screw's shaft, and a body kept though it fails the check where its
//! operands already failed the same tests. Here such a body does not stand, which matters
//! only where another reading's answer does.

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
    let refuted = |made: &Made, dips: &[[f64; 3]]| -> Option<Made> {
        let body = made.as_ref().ok()?.as_ref();
        // a point the kernel cannot place shows nothing
        let at = ops::boolean::refuting_point(a, b, op, body, dips).ok()?;
        at.map(|_| Err(Refusal::Refuted))
    };
    let contacts =
        || ops::session::settling_contacts_held(once, |m| stands(m) && !lost(m), refuted);
    let made = if balls {
        // perf: the full check once more on every boolean with a ball face, as the application
        let measured = |m: &Made| match m {
            Ok(Some(body)) => body.volume(VOLUME_ACCURACY).is_ok(),
            _ => true,
        };
        ops::session::settling_latitudes(contacts, |m| stands(m) && measured(m) && !lost(m))
    } else {
        contacts()
    };
    if lost(&made) {
        return Err(Refusal::LostMaterial);
    }
    made
}
