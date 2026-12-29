// Written for solidcorex. Apache-2.0.
//! A pump housing hollowed inward where the round at the foot of its pipe just reaches the rounds of
//! the disc's rims (issue 907).
//!
//! The disc has radius 50 and height 40, both rims rounded 6. The pipe, radius 12, runs from its axis
//! at (35, 0, 20) along +y to y = 90, and the edge where it meets the disc is rounded. Above and
//! below the pipe the disc's side is straight for 2 mm, so a foot round of 2 touches both rims, each
//! at one point. There it cuts the side in two faces.
//!
//! **Volumes.** By quadrature, without the kernel. The wall is the solid less the one inside it: the
//! same housing with radius `50 - w`, ends at `w` and `40 - w`, rims `6 - w`, pipe `12 - w` and foot
//! round `f + w`. Each is
//! - the disc: `pi R^2` over its straight side and the rims' quarter circles turned about the axis;
//! - the pipe outside the disc: `90 - sqrt(R^2 - x^2)` over the pipe's section;
//! - the round: the ball's centre runs where the offsets by `f` of disc and pipe meet, a curve in
//!   closed form over the angle round the pipe. In the plane square to it the round fills what lies
//!   between the ball's arc and the first of disc and pipe along each ray from the centre; a slice
//!   at distance `r` from the centre weighs `r (1 - k r)`, `k` the curve's curvature toward the ray.

//!
//! Larger than 2 the ball runs over the rims' rounds too, and the foot round is one face for each wall
//! it runs over, each going smoothly on into the next.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::OnceLock;

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, Shelled, shell};
use scx_surface::blend::Size;
use scx_surface::{Definition, Plane, Surface};

use crate::sc_b11::{at, cylinder, face_at, fillet, mm, rel, solid_shells, union, vol, with_cx};

/// The end of the pipe that is left open.
const END: [f64; 3] = [35.0, 90.0, 20.0];

/// The solid housing: the disc with its rims rounded `rim` (none at zero), the pipe, and the foot of
/// the pipe rounded `foot`.
fn solid(rim: f64, foot: f64) -> Brep {
    let mut disc = cylinder([0.0; 3], [0.0, 0.0, 1.0], 50.0, 40.0);
    if rim > 0.0 {
        disc = fillet(&disc, &[[-50.0, 0.0, 40.0], [-50.0, 0.0, 0.0]], rim);
    }
    let pipe = cylinder([35.0, 0.0, 20.0], [0.0, 1.0, 0.0], 12.0, 90.0);
    let body = union(&disc, &pipe);
    if foot == 0.0 {
        return body;
    }
    // where the edge crosses the pipe's middle height, on its far side
    fillet(
        &body,
        &[[47.0, (2500.0f64 - 47.0 * 47.0).sqrt(), 20.0]],
        foot,
    )
}

/// The housing whose foot round touches both rims.
fn touching() -> &'static Brep {
    static BODY: OnceLock<Brep> = OnceLock::new();
    BODY.get_or_init(|| solid(6.0, 2.0))
}

/// `f` on the default document under `proofs`.
fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `body` hollowed to a wall of `wall`, the faces `open` left open.
fn hollowed(
    body: &Brep,
    open: &[FaceId],
    wall: f64,
    proofs: Proofs,
) -> Result<Done<Shelled>, OffsetError> {
    under(proofs, |cx| shell(body, open, mm(-wall), Join::Extend, cx))
}

/// The housing `body` hollowed to `wall` with its pipe's end open is one closed solid of volume `want`,
/// clean in the full check, and all of it is proved where proofs are asked for.
fn holds(body: &Brep, wall: f64, proofs: Proofs, want: f64) -> Brep {
    let tag = format!("wall {wall}, {proofs:?}");
    let done = hollowed(body, &[face_at(body, END)], wall, proofs)
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    if proofs == Proofs::Prove {
        assert!(done.report.warnings.is_empty(), "{tag}: {:?}", done.report);
    }
    let report = under(proofs, |cx| {
        scx_check::check(&done.body, cx, Scope::Full).unwrap()
    });
    assert!(report.is_clean(), "{tag}: {report:?}");
    assert_eq!(report.class, Class::Solid, "{tag}");
    assert_eq!(solid_shells(&done.body), 1, "{tag}");
    let got = vol(&done.body);
    assert!(rel(got, want) < 1e-9, "{tag}: {got}, {want}");
    done.body
}

/// The radii of the stored rounds of `body`, in order.
fn radii(body: &Brep) -> Vec<f64> {
    let mut out: Vec<f64> = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(b) => match b.base().blend().size() {
                    Size::Constant(r) => Some(r.mm()),
                    _ => None,
                },
                _ => None,
            },
            _ => None,
        })
        .collect();
    out.sort_by(f64::total_cmp);
    out
}

/// The foot round just touches both rims: hollowed at every wall, the round inside is the ball of
/// `2 + wall` on the walls inside.
#[test]
fn a_foot_round_that_touches_both_rims_is_hollowed() {
    let body = touching();
    assert!(rel(vol(body), 334_580.706_844_0) < 1e-10);
    for (wall, want) in [
        (4.0, 109_485.039_822_2),
        (2.0, 57_482.256_488_2),
        (1.0, 29_432.345_573_7),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = holds(body, wall, proofs, want);
            assert_eq!(radii(&made), [2.0, 2.0 + wall], "{wall}, {proofs:?}");
        }
    }
}

/// A hair under 2 the round stops short of the rims, a hair over it runs onto them, and the volume goes
/// on through.
#[test]
fn a_foot_round_a_hair_short_of_the_rims_or_over_them_is_hollowed() {
    for (foot, solid_volume, want, rounds) in [
        (1.9999, 334_580.698_027_8, 109_485.051_363_7, 1),
        (2.0001, 334_580.715_660_5, 109_485.028_280_8, 5),
    ] {
        let body = solid(6.0, foot);
        assert!(rel(vol(&body), solid_volume) < 1e-10, "{foot}");
        let made = holds(&body, 4.0, Proofs::Prove, want);
        assert_eq!(radii(&made).len(), 2 * rounds, "{foot}");
    }
}

/// Well over 2 the round runs over the side, both rims and the side again.
#[test]
fn a_foot_round_over_the_rims_is_hollowed() {
    let body = solid(6.0, 2.1);
    assert!(rel(vol(&body), 334_589.729_498_8) < 1e-10);
    for (wall, proofs, want) in [
        (4.0, Proofs::Prove, 109_473.562_618_6),
        (4.0, Proofs::Sample, 109_473.562_618_6),
        (1.0, Proofs::Prove, 29_428.716_570_8),
    ] {
        holds(&body, wall, proofs, want);
    }
}

/// The two housings that were hollowed before keep their volumes.
#[test]
fn a_sharp_foot_and_a_small_round_keep_their_volumes() {
    for (foot, want) in [(0.0, 110_026.220_059_5), (1.0, 109_606.194_674_9)] {
        holds(&solid(6.0, foot), 4.0, Proofs::Prove, want);
    }
}

/// The disc with sharp rims, its side split at the pipe's middle height: both pieces of the side border
/// the foot round, and the wall is that of the disc not split.
#[test]
fn a_side_split_beside_the_foot_round_is_hollowed_as_one() {
    let whole = solid(0.0, 2.0);
    let side = face_at(&whole, [-50.0, 0.0, 20.0]);
    let level = Surface::Plane(Plane::new(at([0.0, 0.0, 20.0])));
    let split = with_cx(|cx| split_faces(&whole, &[side], &[Tool::Surface(&level)], cx))
        .unwrap()
        .body;
    assert_eq!(split.faces().count(), whole.faces().count() + 1);
    for body in [&whole, &split] {
        holds(body, 4.0, Proofs::Prove, 113_717.720_831_8);
    }
}

/// Where the two pieces of the side do not move alike, one of them left open, the round is refused as
/// before.
#[test]
fn a_piece_of_the_side_left_open_is_still_refused() {
    let body = touching();
    let open = [face_at(body, END), face_at(body, [-50.0, 0.0, 20.0])];
    let made = hollowed(body, &open, 4.0, Proofs::Prove);
    assert!(
        matches!(
            made,
            Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                why: BlendWhy::Supports,
                ..
            }))
        ),
        "{made:?}"
    );
}
