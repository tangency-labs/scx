// Written for solidcorex. Apache-2.0.
//! [`finger_joint`] judged against closed-form volumes and face counts. Plate A is
//! [0, 100] x [0, 40] x [0, 10] (its axis z). Plate B is [0, 100] x [30, 40] x [0, 50]
//! (its axis y). They overlap in [0, 100] x [30, 40] x [0, 10], and the joint line runs
//! along x.
//!
//! With `n` fingers the overlap is split into `2n + 1` segments of width `w = 100 / (2n+1)`.
//! - A keeps the even segments, so `n` notches of `w x 10 x 10` are cut from it.
//! - B keeps the odd segments, so `n + 1` notches are cut from it.
//!
//! Each notch adds three faces (or two at an end) and splits the face it opens through.
//! Either plate ends with `4n + 6` faces.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_fabrication::{
    Dogbone, FingerCause, FingerError, FingerJoint, Jointed, ParamError, Plate, Stage, Style,
    decode, encode, finger_joint,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cut_sphere, cylinder, sphere};

fn plate(o: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&at, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn a() -> Brep {
    plate([0.0; 3], [100.0, 40.0, 10.0])
}

fn b() -> Brep {
    plate([0.0, 30.0, 0.0], [100.0, 10.0, 50.0])
}

const A: f64 = 100.0 * 40.0 * 10.0;
const B: f64 = 100.0 * 10.0 * 50.0;
const NOTCH_SECTION: f64 = 10.0 * 10.0;

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn params(count: u32) -> FingerJoint {
    FingerJoint {
        count,
        clearance: 0.0,
        edge_offset: 0.0,
        inverted: false,
    }
}

/// The joint run twice: the same bodies, the inputs unchanged.
fn twice(first: &Brep, second: &Brep, p: &FingerJoint) -> Result<Jointed, FingerError> {
    let (f0, s0) = (first.clone(), second.clone());
    let x = run(|cx| finger_joint(first, second, p, cx));
    let y = run(|cx| finger_joint(first, second, p, cx));
    assert!(
        first.same_content(&f0) && second.same_content(&s0),
        "inputs unchanged"
    );
    match (&x, &y) {
        (Ok(x), Ok(y)) => {
            assert!(x.first.body.body().same_content(y.first.body.body()));
            assert!(x.second.body.body().same_content(y.second.body.body()));
            assert_eq!(x.first.changes, y.first.changes);
            assert_eq!(x.second.changes, y.second.changes);
        }
        (Err(x), Err(y)) => assert_eq!(x.to_string(), y.to_string()),
        _ => panic!("one run failed and the other did not"),
    }
    x
}

fn check(n: u32, inverted: bool) {
    let p = FingerJoint {
        inverted,
        ..params(n)
    };
    let j = twice(&a(), &b(), &p).unwrap();
    let k = f64::from(n);
    let w = 100.0 / (2.0 * k + 1.0);
    let (cut_a, cut_b) = if inverted { (k + 1.0, k) } else { (k, k + 1.0) };
    let (fa, fb) = (j.first.body.body(), j.second.body.body());
    near(volume(fa), A - cut_a * w * NOTCH_SECTION, "first");
    near(volume(fb), B - cut_b * w * NOTCH_SECTION, "second");
    let faces = 4 * n as usize + 6;
    assert_eq!(fa.faces().count(), faces, "first faces");
    assert_eq!(fb.faces().count(), faces, "second faces");
}

#[test]
fn one_finger() {
    check(1, false);
}

#[test]
fn three_fingers() {
    check(3, false);
}

#[test]
fn inverted_swaps_the_plates() {
    check(2, true);
}

#[test]
fn clearance_widens_every_notch() {
    let (n, c) = (2_u32, 0.5);
    let p = FingerJoint {
        clearance: c,
        ..params(n)
    };
    let j = twice(&a(), &b(), &p).unwrap();
    let w = 100.0 / 5.0;
    // Every tool grows by c/2 on each side along the line and in depth (the pin's
    // `cutter_box`). Each notch is then `10 + c/2` deep. A's two inner notches are
    // `w + c` wide. B's end notches run off the plate, so only their inner sides grow.
    let section = 10.0 * (10.0 + c / 2.0);
    near(
        volume(j.first.body.body()),
        A - 2.0 * (w + c) * section,
        "first",
    );
    near(
        volume(j.second.body.body()),
        B - (3.0 * w + 2.0 * c) * section,
        "second",
    );
}

#[test]
fn edge_offset_grows_the_end_segments() {
    let p = FingerJoint {
        edge_offset: 5.0,
        ..params(1)
    };
    let j = twice(&a(), &b(), &p).unwrap();
    // Three segments of (100 - 10) / 3 = 30: the middle one [35, 65] is A's notch; B loses
    // the ends [0, 35] and [65, 100].
    near(
        volume(j.first.body.body()),
        A - 30.0 * NOTCH_SECTION,
        "first",
    );
    near(
        volume(j.second.body.body()),
        B - 70.0 * NOTCH_SECTION,
        "second",
    );
}

#[test]
fn stepped_overlap_clips_the_tools() {
    // A with a step [0, 20] x [30, 40] x [5, 10] cut from its joint edge: the overlap is
    // not its own box, so the tools are clipped to it. B keeps its material over the step,
    // which an unclipped tool would take.
    let step = plate([0.0, 30.0, 5.0], [20.0, 10.0, 5.0]);
    let stepped = run(|cx| boolean(&a(), &step, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let j = twice(&stepped, &b(), &params(1)).unwrap();
    let w = 100.0 / 3.0;
    let step = 20.0 * 10.0 * 5.0;
    near(
        volume(j.first.body.body()),
        A - step - w * NOTCH_SECTION,
        "first",
    );
    near(
        volume(j.second.body.body()),
        B - 2.0 * w * NOTCH_SECTION + step,
        "second",
    );
}

fn refused(first: &Brep, second: &Brep, p: &FingerJoint, stage: Stage, want: &str) {
    let err = twice(first, second, p).err().unwrap();
    assert_eq!(err.stage, stage, "{err}");
    assert_eq!(err.cause.name(), want, "{err}");
    assert_eq!(err.kind(), ErrorKind::Refused);
}

#[test]
fn bad_parameters_are_refused() {
    let (a, b) = (a(), b());
    refused(&a, &b, &params(0), Stage::Params, "count");
    refused(&a, &b, &params(65), Stage::Params, "count");
    let mut p = params(2);
    p.clearance = -1.0;
    refused(&a, &b, &p, Stage::Params, "clearance");
    p.clearance = 25.0;
    refused(&a, &b, &p, Stage::Select, "clearance_width");
    let mut p = params(2);
    p.edge_offset = f64::INFINITY;
    refused(&a, &b, &p, Stage::Params, "offset");
    p.edge_offset = 50.0;
    refused(&a, &b, &p, Stage::Select, "offset");
}

#[test]
fn parallel_and_apart_plates_are_refused() {
    let a = a();
    let over = plate([50.0, 0.0, 5.0], [100.0, 40.0, 10.0]);
    refused(&a, &over, &params(2), Stage::Params, "parallel");
    let away = plate([0.0, 30.0, 20.0], [100.0, 10.0, 50.0]);
    refused(&a, &away, &params(2), Stage::Select, "apart");
}

/// `body` less a round hole of radius 2 along z through all of it, its axis at `(x, y)`.
fn drilled(body: &Brep, [x, y]: [f64; 2]) -> Brep {
    let at = Frame::new(Point3::new(x, y, -5.0), Vec3::Z, Vec3::X).unwrap();
    let [r, length] = [2.0, 60.0].map(Length::from_mm);
    let drill = cylinder(&at, r, length, &Document::default()).unwrap().body;
    run(|cx| boolean(body, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// A plate's axis is the direction with the most flat area both ways. Where another direction has as much, the plate
/// has none, whichever of the two it is; a little less is enough to tell them apart.
#[test]
fn a_plate_as_thick_as_it_is_wide_has_no_axis() {
    let upright = plate([0.0, 10.0, 0.0], [20.0, 10.0, 50.0]);
    // within a millionth of a millimetre of a cube
    for thick in [20.0, 20.0 - 1e-6] {
        let cube = plate([0.0; 3], [20.0, 20.0, thick]);
        for (first, second, which) in [
            (&cube, &upright, Plate::First),
            (&upright, &cube, Plate::Second),
        ] {
            refused(first, second, &params(1), Stage::Params, "axis");
            let err = run(|cx| finger_joint(first, second, &params(1), cx));
            let cause = err.err().unwrap().cause;
            assert!(
                matches!(cause, FingerCause::Axis(p) if p == which),
                "{cause}"
            );
        }
    }
    let thick = 19.999;
    let near = plate([0.0; 3], [20.0, 20.0, thick]);
    let j = twice(&near, &upright, &params(1)).unwrap();
    let notch = 20.0 / 3.0 * 10.0 * thick;
    near_volumes(&j, [400.0 * thick - notch, 10_000.0 - 2.0 * notch]);
    // no flat face at all
    let ball = sphere(&Frame::WORLD, Length::from_mm(10.0), &Document::default());
    let ball = ball.unwrap().body;
    // one, and nothing opposite
    let [r, cut] = [10.0, 5.0].map(Length::from_mm);
    let cap = cut_sphere(&Frame::WORLD, r, cut, &Document::default());
    for body in [&ball, &cap.unwrap().body] {
        refused(body, &upright, &params(1), Stage::Params, "axis");
        refused(&upright, body, &params(1), Stage::Params, "axis");
    }
}

fn near_volumes(j: &Jointed, [first, second]: [f64; 2]) {
    near(volume(j.first.body.body()), first, "first");
    near(volume(j.second.body.body()), second, "second");
}

/// The fingers are laid out from the overlap's corners, so a round face in it is refused, wherever in it that is and
/// whichever plate has it. Beside the overlap a round hole changes nothing.
#[test]
fn a_round_face_in_the_overlap_is_refused_and_one_beside_it_is_not() {
    let hole = 4.0 * core::f64::consts::PI * 10.0;
    for at in [[50.0, 35.0], [20.0, 35.0], [50.0, 29.0]] {
        let err = twice(&drilled(&a(), at), &b(), &params(1)).err().unwrap();
        assert_eq!((err.stage, err.cause.name()), (Stage::Select, "curved"));
        assert_eq!(err.kind(), ErrorKind::Unsupported);
        let err = twice(&b(), &drilled(&a(), at), &params(1)).err().unwrap();
        assert_eq!((err.stage, err.cause.name()), (Stage::Select, "curved"));
    }
    let j = twice(&drilled(&a(), [50.0, 20.0]), &b(), &params(1)).unwrap();
    let notch = 100.0 / 3.0 * NOTCH_SECTION;
    near_volumes(&j, [A - hole - notch, B - 2.0 * notch]);
}

/// A finger no wider than the resolution is refused, however large the plates are.
#[test]
fn an_overlap_too_short_for_its_fingers_is_refused() {
    let zone = Document::default().resolution().zone().mm();
    let by = |length: f64| plate([length - 100.0, 30.0, 0.0], [100.0, 10.0, 50.0]);
    // 2 * 64 + 1 fingers
    refused(&a(), &by(100.0 * zone), &params(64), Stage::Select, "short");
    let most = 129.0 * zone * (1.0 - 1e-6);
    refused(&a(), &by(most), &params(64), Stage::Select, "short");
    let long = 200.0 * zone;
    let j = twice(&a(), &by(long), &params(2)).unwrap();
    let finger = long / 5.0 * NOTCH_SECTION;
    near_volumes(&j, [A - 2.0 * finger, B - 3.0 * finger]);
}

#[test]
fn parameters_are_canonical() {
    let p = FingerJoint {
        count: 5,
        clearance: 0.1,
        edge_offset: 2.0,
        inverted: true,
    };
    let bytes = encode(&p).unwrap();
    assert_eq!(decode::<FingerJoint>(&bytes).unwrap(), p);
    assert_eq!(
        encode(&decode::<FingerJoint>(&bytes).unwrap()).unwrap(),
        bytes
    );
}

#[test]
fn another_features_record_is_refused() {
    let d = Dogbone {
        edges: vec![],
        faces: vec![],
        radius: 1.0,
        style: Style::Normal,
        max_angle: 1.0,
        along: None,
    };
    let bytes = encode(&d).unwrap();
    assert!(matches!(
        decode::<FingerJoint>(&bytes),
        Err(ParamError::Kind { .. })
    ));
}
