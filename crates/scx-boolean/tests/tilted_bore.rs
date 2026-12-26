// Written for solidcorex. Apache-2.0.
//! A counterbore whose bore is tilted over its pilot hole (PF2858). Everything is judged
//! against closed forms; nothing is read from the pin.
//!
//! A 2.5 thick plate with a radius 1.5 pilot hole, less a ring (radius 3 out, 1 deep from the
//! top) whose bore, of radius `1.5 + w`, leans `a` radians about y from the point `(w, 0, 1)`
//! on the hole's axis, half a unit under the counterbore's floor. In each level cut the bore's
//! circle stands `d = w + (z - 1) tan a` off the hole's: the plate keeps the crescent of the
//! bore's disc outside the hole, `d + w` thick at most, from `0.5 a + 2 w` at the floor to
//! `1.5 a + 2 w` at the top.
//!
//! The bore's wall meets the hole's in lines along the walls (where the circles cross). The
//! closed form clips them to the bore's uv box, and the floor's rim, a level cut of a leaning
//! wall, is no iso line of it: the lines ran `1.5 a` past the rim. Where the rim lies within
//! the coincidence of the hole's wall all round (the crescent thinner than the resolution at
//! the floor), stage 2 makes no contact on it to cut them, and the lines' ends were left open:
//! `Defect(LooseSection)` at `a` = 8e-6 and 1.5e-5, and at 3e-5 with the bore `a / 4` wider.
//! An open end outside a face is now brought back to the face's boundary first
//! (`faceface::back_on`).
//!
//! - Crescent thinner than the resolution at the floor: refused `ThinnerThanResolution`. The
//!   floor's rim lies on the hole's wall, the crescent above it a wall between the hole and the
//!   counterbore; opening its thin part would cut off the part above the resolution (Brett's
//!   sub-resolution ruling (b), (c)). The pin builds these (docs/12
//!   `sub-resolution-wall-pinched-to-four-fins`).
//! - Crescent past the resolution everywhere: built, its contract held, the crescent kept.
//!   Where the walls cross at a small angle the band within the tolerance about each crossing is
//!   one place (PF670), so the kept crescent lies between the exact one and the part of it more
//!   than the tolerance thick.
//! - The bore `a / 4` wider at 3e-5 is one of these, `3e-5` thick at the floor. It was refused
//!   `ThinnerThanResolution`: the walls' section was read as two ellipses crossing in nodes, and the
//!   floor's rim ran along the hole's wall about a crossing (PF2740). The walls do not cross there:
//!   their branches pass each other `2 sqrt(2 r dr / a)` = 1.7 apart (PF7179). The pin fails it.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// The document's resolution, the walls' coincidence (an exact pair, no recorded accuracy).
const ZONE: f64 = 1e-5;

/// A frame at `c` along z.
fn upright(c: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A frame at `c` along z leant `a` radians about y.
fn leant(c: [f64; 3], a: f64) -> Frame {
    let (s, k) = a.sin_cos();
    Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(s, 0.0, k),
        Vec3::new(k, 0.0, -s),
    )
    .unwrap()
}

fn cyl(f: &Frame, r: f64, h: f64) -> Brep {
    cylinder(
        f,
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default())).map(|d| d.body)
}

fn volume(b: &Brep) -> f64 {
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut s,
        &mut budget,
        &stop,
    )
    .unwrap()
    .value
}

/// The plate with its pilot hole.
fn plate() -> Brep {
    let slab = block(
        &upright([-10.0, -10.0, 0.0]),
        [20.0, 20.0, 2.5].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    run(
        &slab,
        &cyl(&upright([0.0, 0.0, -1.0]), 1.5, 5.0),
        BooleanOp::Subtract,
    )
    .unwrap()
}

/// The ring: its bore `w` wider than the hole, leant `a` from `(w, 0, 1)`.
fn ring(a: f64, w: f64) -> Brep {
    let bore = cyl(&leant([w, 0.0, 1.0], a), 1.5 + w, 3.0);
    run(
        &cyl(&upright([0.0, 0.0, 1.5]), 3.0, 2.0),
        &bore,
        BooleanOp::Subtract,
    )
    .unwrap()
}

/// The area of the disc of radius `r` centred `d` off the origin outside the circle of radius
/// `big` about it (`d` past `|big - r|`: the circles cross), in closed form.
fn crescent_area(big: f64, r: f64, d: f64) -> f64 {
    let x = ((d * d + big * big - r * r) / (2.0 * d * big)).acos();
    let y = ((d * d + r * r - big * big) / (2.0 * d * r)).acos();
    let k = (-d + big + r) * (d + big - r) * (d - big + r) * (d + big + r);
    let lens = big * big * x + r * r * y - 0.5 * k.sqrt();
    core::f64::consts::PI * r * r - lens
}

/// The crescent kept between the floor and the top (z 1.5 to 2.5) for the bore of radius `r`
/// standing `w + (z - 1) tan a` off the hole: the level cuts' areas integrated over the height
/// (Gauss-Legendre, 5 points on each of 16 pieces of a smooth integrand).
fn crescent(a: f64, w: f64, r: f64) -> f64 {
    const X: [f64; 5] = [
        0.0,
        -0.538_469_310_105_683_1,
        0.538_469_310_105_683_1,
        -0.906_179_845_938_664,
        0.906_179_845_938_664,
    ];
    const W: [f64; 5] = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    let n = 16;
    let h = 1.0 / f64::from(n);
    (0..n)
        .map(|i| {
            let mid = 1.5 + h * (f64::from(i) + 0.5);
            X.iter()
                .zip(W)
                .map(|(x, wt)| {
                    let z = mid + 0.5 * h * x;
                    wt * 0.5 * h * crescent_area(1.5, r, w + (z - 1.0) * a.tan())
                })
                .sum::<f64>()
        })
        .sum()
}

/// Whether `got` is the refusal of a wall thinner than the resolution.
fn thinner(got: &Result<Brep, BooleanError>) -> bool {
    matches!(
        got,
        Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution { .. }
        ))
    )
}

/// The crescent thinner than the resolution at the floor (`0.5 a + 2 w` under the zone):
/// refused as a wall thinner than the resolution, never a defect. On main
/// `Defect(LooseSection)`.
#[test]
fn a_tilted_bore_whose_crescent_is_thinner_than_the_resolution_at_the_floor_is_refused() {
    let plate = plate();
    let mut wrong = Vec::new();
    for (a, w) in [
        (8e-6, 0.0),
        (8e-6, 2e-6),
        (1.5e-5, 0.0),
        // `a / 4` wider, 9.5e-6 at the floor.
        (9.5e-6, 2.375e-6),
    ] {
        let got = run(&plate, &ring(a, w), BooleanOp::Subtract);
        if !thinner(&got) {
            wrong.push(format!("{a} {w}: {:?}", got.map(|b| b.faces().count())));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The crescent past the resolution everywhere: built, its contract held, and the crescent
/// kept, between the exact one and its part more than the zone thick (the band about each
/// crossing, PF670). Before PF2858 `Defect(LooseSection)` for the wider bore at 1.5e-5. The full
/// check finds nothing; what it leaves undecided is not asked: the hole's wall and the counterbore's
/// floor (`FacesCross`, its search exhausted), as for the counterbore off axis.
#[test]
fn a_tilted_bore_whose_crescent_is_past_the_resolution_builds() {
    let plate = plate();
    let whole = volume(&plate);
    // The ring's material within the plate on axis: radius 3 less the hole's 1.5, 1 high.
    let ring_cut = core::f64::consts::PI * (9.0 - 2.25);
    let mut wrong = Vec::new();
    for (a, w) in [
        // `a / 4` wider, 1.05e-5, 1.5e-5 and 3e-5 at the floor.
        (1.05e-5, 2.625e-6),
        (1.5e-5, 3.75e-6),
        (3e-5, 7.5e-6),
        (3e-5, 0.0),
    ] {
        let body = match run(&plate, &ring(a, w), BooleanOp::Subtract) {
            Ok(b) => b,
            Err(e) => {
                wrong.push(format!("{a} {w}: {e:?}"));
                continue;
            }
        };
        let doc = Document::default();
        let mut plain = PlainCx::new();
        if let Err(e) = scx_check::contract(&body, &mut plain.cx(&doc), Contacts::Radial) {
            wrong.push(format!("{a} {w}: contract {e:?}"));
        }
        match scx_check::check(&body, &mut plain.cx(&doc), scx_check::Scope::Full) {
            Ok(found) if found.list.is_empty() => {}
            Ok(found) => wrong.push(format!("{a} {w}: check {:?}", found.list)),
            Err(e) => wrong.push(format!("{a} {w}: check {e:?}")),
        }
        let kept = ring_cut - (whole - volume(&body));
        let r = 1.5 + w;
        let (lo, hi) = (crescent(a, w, r - ZONE), crescent(a, w, r));
        // The two volumes' certified relative accuracy, on the plate's volume.
        let slack = 2e-10 * whole;
        if !(lo - slack <= kept && kept <= hi + slack) {
            wrong.push(format!("{a} {w}: kept {kept:e} outside [{lo:e}, {hi:e}]"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The plate whose pilot hole steps at `h` from radius `lo` below to 1.5 above: the hole's
/// upper wall's bottom rim lies at the step.
fn stepped_plate(lo: f64, h: f64) -> Brep {
    let slab = block(
        &upright([-10.0, -10.0, 0.0]),
        [20.0, 20.0, 2.5].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    let bored = run(
        &slab,
        &cyl(&upright([0.0, 0.0, -1.0]), lo, 5.0),
        BooleanOp::Subtract,
    )
    .unwrap();
    run(
        &bored,
        &cyl(&upright([0.0, 0.0, h]), 1.5, 4.0 - h),
        BooleanOp::Subtract,
    )
    .unwrap()
}

/// PF3546 (lw-review-1): the pilot hole stepped at the counterbore's floor (radius 1.4 or 1.49
/// below, the step at 1.5 or `3e-6` either side), the crescent thinner than the resolution at
/// the floor. The floor's rim now lies within the zone of the hole's upper wall's bottom rim,
/// but the crescent above it stands on the plate under the step (the wall does not end at
/// the rim) and grows past the zone: refused as on the plain plate, not pinched to an edge
/// (which left it `Unsupported(NonManifold)`).
#[test]
fn a_tilted_bore_over_a_stepped_hole_whose_crescent_is_thinner_at_the_floor_is_refused() {
    let mut wrong = Vec::new();
    for (lo, h) in [
        (1.4, 1.5),
        (1.49, 1.5),
        (1.4, 1.5 + 3e-6),
        (1.4, 1.5 - 3e-6),
    ] {
        let plate = stepped_plate(lo, h);
        for (a, w) in [(8e-6, 0.0), (1.5e-5, 0.0)] {
            let got = run(&plate, &ring(a, w), BooleanOp::Subtract);
            if !thinner(&got) {
                wrong.push(format!(
                    "{lo} {h} {a} {w}: {:?}",
                    got.map(|b| b.faces().count())
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
