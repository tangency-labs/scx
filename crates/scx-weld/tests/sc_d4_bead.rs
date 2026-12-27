// Written for solidcorex. Apache-2.0.
//! The pin's bead tests of SolidCraft's delta 3ca17ff6e4..22d4cd3e4c (row PF5057, batch D4),
//! restated on [`scx_weld::beads`]: solidcore `tests/blend_bead_section.rs`, its tube joints.
//! Its two-half crown tests wait on the two-half crown's port (row `PF4929`).
//!
//! The pin's tubes (its `spun_tubes`) are cylinders whose seam lies on `helper x d` turned
//! by the tube's spin about its axis `d`, `helper` being z (x for an axis within 26 degrees
//! of z); the joints are the edges lying on two tubes.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_weld::{BeadJoint, BeadRun, BeadsError, Crown, Joint, Legs, Weld, beads};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

/// A tube of radius `r` from `o` along `d` for `len`, turned `spin` radians about `d`.
struct Tube {
    o: [f64; 3],
    d: Vec3,
    r: f64,
    len: f64,
    spin: f64,
}

fn tube(t: &Tube) -> Brep {
    let helper = if t.d.z.abs() >= 0.9 { Vec3::X } else { Vec3::Z };
    let x = helper.cross(t.d).normalized().unwrap();
    let y = t.d.cross(*x);
    let (s, c) = (fmath::sin(t.spin), fmath::cos(t.spin));
    let x = *x * c + y * s;
    let f = Frame::new(Point3::new(t.o[0], t.o[1], t.o[2]), t.d, x).unwrap();
    with(|cx| scx_make::cylinder(&f, mm(t.r), mm(t.len), cx).unwrap().body)
}

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The tubes united, and the edges lying on two of them (the pin's joints).
fn tubes(ts: &[Tube]) -> (Brep, Vec<EdgeId>) {
    let mut part = tube(&ts[0]);
    for t in &ts[1..] {
        let b = tube(t);
        part = with(|cx| boolean(&part, &b, BooleanOp::Union, cx))
            .unwrap()
            .body;
    }
    let on = |t: &Tube, p: Point3| {
        let w = p - Point3::new(t.o[0], t.o[1], t.o[2]);
        let along = w.dot(t.d);
        ((w - t.d * along).length() - t.r).abs() < 1e-5 && along > -1e-5 && along < t.len + 1e-5
    };
    let joints = part
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            ts.iter().filter(|t| on(t, p)).count() >= 2
        })
        .map(scx_brep::Edge::id)
        .collect();
    (part, joints)
}

/// The pin's `branch_on_main(r, d)`: a main tube of radius 20 along z from z = -60 to 60, and
/// a branch of radius `r` from its axis along `d`, 60 long.
fn branch_on_main(r: f64, d: Vec3, spin: f64) -> [Tube; 2] {
    [
        Tube {
            o: [0.0, 0.0, -60.0],
            d: Vec3::Z,
            r: 20.0,
            len: 120.0,
            spin: 0.0,
        },
        Tube {
            o: [0.0; 3],
            d,
            r,
            len: 60.0,
            spin,
        },
    ]
}

/// Equal legs `leg` on every joint, crowned `crown`.
fn weld(part: &Brep, joints: &[EdgeId], leg: f64, crown: Crown) -> Result<Vec<Weld>, BeadsError> {
    let joints: Vec<BeadJoint> = joints
        .iter()
        .map(|&edge| BeadJoint::Edge {
            part: 0,
            joint: Joint {
                edge,
                legs: Legs::Distances([mm(leg), mm(leg)]),
                along: None,
                across: None,
            },
        })
        .collect();
    with(|cx| beads(&[part], &joints, crown, &BeadRun::whole(), cx))
}

/// Each weld's body is a sound solid.
fn sound(what: &str, ws: &[Weld]) {
    assert!(!ws.is_empty(), "{what}: no weld");
    for w in ws {
        let class = with(|cx| scx_check::check(w.body(), cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{what}");
    }
}

/// The pin's `a_chain_step_not_proved_whole_is_halved_up_the_leg` (#24180 W80): a bead of
/// legs 2 round a branch of radius 5 leaning 50 degrees on the main tube, and one of legs 6
/// round a branch of radius 10 turned 45 degrees about its axis, each build sound, the tubes
/// unchanged.
#[test]
fn beads_round_a_leaning_and_a_turned_branch_build() {
    let (sin, cos) = (
        fmath::sin(50.0_f64.to_radians()),
        fmath::cos(50.0_f64.to_radians()),
    );
    for (what, r, d, turn, leg) in [
        (
            "a branch of 10 leaning 50",
            5.0,
            Vec3::new(sin, 0.0, cos),
            0.0_f64,
            2.0,
        ),
        ("a branch of 20 turned 45", 10.0, Vec3::X, 45.0, 6.0),
    ] {
        let (part, joints) = tubes(&branch_on_main(r, d, turn.to_radians()));
        assert!(!joints.is_empty(), "{what}");
        let before = scx_record::encode(&part).unwrap();
        let ws = weld(&part, &joints, leg, Crown::Flat).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(what, &ws);
        assert_eq!(
            scx_record::encode(&part).unwrap(),
            before,
            "{what}: the tubes changed"
        );
    }
}

/// The pin's `a_chain_that_starts_on_the_support_s_seam_is_proved` (#24180 W80): round the
/// tee of a branch of radius 10 along x, whose joint starts on the branch's seam, the bead of
/// legs 3 builds sound.
#[test]
fn a_bead_whose_joint_starts_on_the_branchs_seam_builds() {
    let (part, joints) = tubes(&branch_on_main(10.0, Vec3::X, 0.0));
    assert!(!joints.is_empty());
    let ws = weld(&part, &joints, 3.0, Crown::Flat).unwrap_or_else(|e| panic!("{e:?}"));
    sound("legs 3 round the tee", &ws);
}

/// The pin's `a_sagitta_too_large_is_refused_with_a_sagitta_that_builds`: legs 4 round a
/// branch of radius 10 off the main tube's axis (from (0, 6, 0) along (1, 0, 0.3)), crowned
/// concave 0.5 and convex 1: refused as cutting a face, naming a sagitta under the one asked,
/// at which the bead builds sound.
#[test]
fn a_crown_too_large_is_refused_naming_a_crown_that_builds() {
    let ts = [
        Tube {
            o: [0.0, 0.0, -60.0],
            d: Vec3::Z,
            r: 20.0,
            len: 120.0,
            spin: 0.0,
        },
        Tube {
            o: [0.0, 6.0, 0.0],
            d: *Vec3::new(1.0, 0.0, 0.3).normalized().unwrap(),
            r: 10.0,
            len: 60.0,
            spin: 0.0,
        },
    ];
    let (part, joints) = tubes(&ts);
    assert!(!joints.is_empty());
    for (h, crown) in [
        (0.5, Crown::Concave as fn(Length) -> Crown),
        (1.0, Crown::Convex),
    ] {
        let err = weld(&part, &joints, 4.0, crown(mm(h))).unwrap_err();
        let fit = err
            .largest_sagitta(mm(1e-5))
            .unwrap_or_else(|| panic!("{h}: no sagitta named: {err:?}"))
            .mm();
        assert!(fit > 0.0 && fit < h, "{h}: {fit}");
        let ws =
            weld(&part, &joints, 4.0, crown(mm(fit))).unwrap_or_else(|e| panic!("{fit}: {e:?}"));
        sound(&format!("the crown named, {fit}"), &ws);
    }
}
