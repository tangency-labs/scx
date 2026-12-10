// Written for solidcorex. Apache-2.0.
//! Row `PF2692`: an M10 thread cut into a boss (radius 5, from `z = 1` to `17`) standing on a
//! plate, its free end at the top chamfered first and its groove easing out over 1.25 turns
//! at the inner end (ISO 3508's short runout): the groove's section moves 0.8869 out of the
//! boss, radially, from turn 9.983 to 11.233.
//!
//! The groove's lower flank starts on the radial law's knot (the screw's `u` at turn 9.983, a
//! crease of the flank's net), and the subtract stores its trim along the boss's cylinder one
//! ulp below that knot. The volume integral read the samples of that sliver from the net's
//! span below the knot, whose `S_u` differs, so `G` jumped by 7.5e-4 of itself where `u`
//! reached the knot and the outer rule gave up (`StepControl`): an Ok body whose volume could
//! not be measured. The sliver is now read on the knot from the face's side.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Finding, Scope};
use scx_make::{LawPoint, Screw, ScrewAxis, Turn, cylinder, revolve, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn closed(points: &[(f64, f64)]) -> Region {
    let p: Vec<Point2> = points.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = p
        .iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

/// A cylinder about the z axis, radius `r`, from `z0` to `z1`.
fn can(r: f64, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let f = Frame::new(Point3::new(0.0, 0.0, z0), Vec3::Z, Vec3::X).unwrap();
    cylinder(
        &f,
        Length::from_mm(r),
        Length::from_mm(z1 - z0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The plate (radius 20, 1 thick) and the boss on it, the boss's top end chamfered: the
/// ring past the chamfer's cone, its section drawn in the plane through the axis at the top
/// (x the radius along y, y the height), turned a whole turn and cut away.
fn chamfered_boss() -> Brep {
    let boss = run(&can(20.0, 0.0, 1.0), &can(5.0, 1.0, 17.0), BooleanOp::Union);
    let region = closed(&[
        (3.619_772_012_718_550_4, 0.460_075_995_760_483_25),
        (5.230_037_997_880_242, -1.150_189_989_401_208_2),
        (6.650_189_989_401_208, -1.150_189_989_401_208_2),
        (6.650_189_989_401_208, 0.460_075_995_760_483_25),
    ]);
    let doc = Document::default();
    let plane = Frame::new(Point3::new(0.0, 0.0, 17.0), Vec3::X, Vec3::Y).unwrap();
    let ring = revolve(&region, &plane, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    run(&boss, &ring, BooleanOp::Subtract)
}

/// The M10 groove (pitch 1.5, its section from the root radius 4.1881 out past the crest to
/// 5.075), screwed 11.233 turns up from `z = 0.15`, easing out over its last 1.25 turns, and
/// trimmed at the plate's top (the shoulder).
fn groove() -> Brep {
    let region = closed(&[
        (4.188_101_183_952_089, -0.1875),
        (5.075, -0.699_551_270_189_222),
        (5.075, 0.699_551_270_189_222),
        (4.188_101_183_952_089, 0.1875),
    ]);
    let motion = Screw {
        pitch: 1.5,
        turns: 11.233_034_180_126_149,
        law: vec![
            LawPoint {
                turn: 9.983_034_180_126_149,
                offset: 0.0,
            },
            LawPoint {
                turn: 11.233_034_180_126_149,
                offset: 0.886_898_816_047_911_2,
            },
        ],
    };
    let doc = Document::default();
    let plane = Frame::new(
        Point3::new(0.0, 0.0, 0.150_448_729_810_777_95),
        Vec3::X,
        Vec3::Y,
    )
    .unwrap();
    let made = screw(
        &region,
        &plane,
        ScrewAxis::of(&plane),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    run(&made, &can(10.0, 1.0, 30.0), BooleanOp::Intersect)
}

/// The threaded boss is a solid whose volume measures at 1e-10 with no retry, and the
/// subtract takes from the chamfered boss exactly the groove's part inside it: the volumes
/// add up.
#[test]
fn a_chamfered_boss_with_a_short_runout_thread_measures_its_volume() {
    let (boss, tool) = (chamfered_boss(), groove());
    let threaded = run(&boss, &tool, BooleanOp::Subtract);
    let doc = Document::default();
    let found = scx_check::check(&threaded, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid);
    let defects: Vec<&Finding> = found.list.iter().collect();
    assert!(defects.is_empty(), "{defects:?}");
    let volume = |b: &Brep| {
        scx_mass::volume(
            b,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{e:?}"))
    };
    let common = run(&boss, &tool, BooleanOp::Intersect);
    let measured = [volume(&boss), volume(&threaded), volume(&common)];
    // each face integrates on its first attempt: no retry (PF1222's ScxRetry) made any of it
    assert!(measured.iter().all(|m| m.owed.is_none()), "{measured:?}");
    let [whole, cut, taken] = measured.map(|m| m.value);
    assert!(
        (whole - cut - taken).abs() <= 1e-8 * whole,
        "{whole} - {cut} = {} against {taken}",
        whole - cut
    );
}
