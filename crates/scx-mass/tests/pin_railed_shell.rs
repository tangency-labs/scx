// Written for solidcorex. Apache-2.0.
//! The pin's own shell of its railed loft, 2 mm in with the top open (88 `PF2951`): five of
//! its faces are exact offsets of a net continued by a Ruled span of `8e-5` past a knot, with
//! trims reaching `1.5e-10` into that span. The exact offset's derivatives there round at
//! the base polygon's size over the span, far above their own; read with the fitted net's
//! rounding, the faces' inner integrals never met their piece's floor and the volume was a
//! `StepControl` defect.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;

/// The volume the pin's railed loft shells to, from an independent integration of its
/// walls' definitions (88 `PF2947`).
const TRUTH: f64 = 63_697.619_25;

fn shell() -> Brep {
    scx_record::read_text(
        include_str!("data/pf2951/pin-railed-loft-shell.txt"),
        &Document::default(),
        scx_record::Limits::DEFAULT,
    )
    .unwrap()
}

#[test]
fn the_pins_railed_loft_shell_measures_its_truth() {
    // perf: about 10 s
    let b = shell();
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let m = mass(
        &b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    // The offset faces are read by the stuck-face last attempt, recorded as ever.
    assert_eq!(m.owed, Some(Owed::ScxRetry));
    // The truth's own digits are the last term: half a unit of its last place.
    let off = (m.volume - TRUTH).abs();
    assert!(
        off <= m.error.volume + 5e-6,
        "{} against {TRUTH}: {off:e} over {:e}",
        m.volume,
        m.error.volume
    );
}

/// The rounding the last attempt states for the offset at a sample is the distance of its
/// reading from the far end of the offset's enclosure there
/// ([`scx_surface::Offset::partials_enclosed`]). In the sliver past face 11's knot the
/// readings of `S_u` and `S_v` at points `1e-11` apart differ by rounding alone (the exact
/// partials move by far less), so each neighbouring pair must differ by no more than the
/// two stated errors: a bound that understated the noise would fail here. The readings do
/// differ, so the check has noise to catch.
#[test]
fn the_offsets_stated_rounding_covers_its_readings_noise_past_the_knot() {
    use scx_num::interval::Ivl;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::Approach;
    let b = shell();
    let face = b.faces().find(|f| f.id().raw() == 11).unwrap();
    let surface = face.surface();
    let scx_surface::Surface::Procedural(p) = surface else {
        panic!("face 11 is an exact offset")
    };
    let scx_surface::Definition::Offset(offset) = p.definition() else {
        panic!("face 11 is an exact offset")
    };
    let far = |i: Ivl, x: f64| (x - i.lo).abs().max((i.hi - x).abs());
    let stated =
        |at: [Ivl; 3], x: Vec3| Vec3::new(far(at[0], x.x), far(at[1], x.y), far(at[2], x.z));
    let side = [Approach::Above; 2];
    let mut noise = 0.0_f64;
    for u in [0.3, 0.6] {
        let mut before: Option<[(Vec3, Vec3); 2]> = None;
        for k in 1..=32 {
            let uv = Point2::new(u, 7.0 + f64::from(k) * 1e-11);
            let read = surface.jet::<1>(uv, side);
            let enclosed = offset.partials_enclosed(uv, side);
            let now = [(1, 0), (0, 1)].map(|(i, j)| {
                let x = read.get(i, j).unwrap();
                (x, stated(enclosed.get(i, j).unwrap(), x))
            });
            if let Some(before) = before {
                for ((x, e), (y, f)) in now.iter().zip(before.iter()) {
                    let d = *x - *y;
                    let apart = Vec3::new(d.x.abs(), d.y.abs(), d.z.abs());
                    noise = noise.max(apart.x.max(apart.y).max(apart.z));
                    let room = *e + *f;
                    assert!(
                        apart.x <= room.x && apart.y <= room.y && apart.z <= room.z,
                        "u {u} k {k}: {apart:?} over {room:?}"
                    );
                }
            }
            before = Some(now);
        }
    }
    assert!(noise > 0.0, "the readings past the knot are noisy");
}
