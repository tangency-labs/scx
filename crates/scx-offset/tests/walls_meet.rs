// Written for solidcorex. Apache-2.0.
//! A tapered top raised until its walls meet, on a body whose flat faces are planes and on its spline
//! copy, which stores each as a net. The direct moves and the face offset read both alike: the body ends in
//! the walls' point or ridge, one warning says where, and the changes list the top as removed (row `PF7500`,
//! issue #1241). Every volume is worked out by hand.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_base::error::ErrorKind;
use scx_brep::op::{Cx, Done, Mm, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::{DraftAngle, Motion, draft_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{Join, OffsetError, direct, offset_faces};
use scx_surface::{Plane, Surface};

const LEAN: f64 = 20.0 * PI / 180.0;
/// How high the drafted block stands before its top is moved.
const HIGH: f64 = 13.0;
const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const WAYS: [Way; 4] = [Way::Translate, Way::Offset, Way::Plane, Way::Faces];

/// One way to ask for the top.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Way {
    /// [`direct::move_faces`] along z.
    Translate,
    /// [`direct::move_faces`] along each face's normal.
    Offset,
    /// [`direct::replace_faces`] by a plane.
    Plane,
    /// [`offset_faces`].
    Faces,
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// How high four walls meet that lean in by `lean`.
fn peak(lean: f64) -> f64 {
    5.0 / fmath::tan(lean)
}

fn level(z: f64) -> Plane {
    Plane::new(Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap())
}

/// The face of `b` that looks along `n`.
fn facing(b: &Brep, n: [f64; 3]) -> FaceId {
    let n = Vec3::new(n[0], n[1], n[2]);
    let mut all = b
        .faces()
        .filter(|f| f.outward_flat().is_some_and(|(_, m)| m.dot(n) > 0.9));
    let face = all.next().unwrap().id();
    assert!(all.next().is_none());
    face
}

/// The block 10 x 10 x `high` about the z axis, its four sides leaning in by `lean` about the floor.
fn tapered(lean: f64, high: f64) -> Brep {
    with_cx(Proofs::Prove, |cx| {
        let at = Frame::new(Point3::new(-5.0, -5.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&at, [10.0, 10.0, high].map(mm), cx)
            .unwrap()
            .body;
        let sides = block
            .faces()
            .filter(|f| f.outward_flat().unwrap().1.z.abs() < 0.5);
        let sides: Vec<FaceId> = sides.map(scx_brep::Face::id).collect();
        draft_faces(
            &block,
            &sides,
            &level(0.0),
            UnitVec3::Z,
            DraftAngle::FromPull(lean),
            cx,
        )
        .unwrap()
        .body
    })
}

/// `b`, its spline copy, and copies of its top and of its walls alone.
fn copies(b: &Brep) -> Vec<(&'static str, Brep)> {
    let top = facing(b, [0.0, 0.0, 1.0]);
    let twin = |keep: &[FaceId]| {
        let made = scx_bodyq::nurbs_twin(b, keep).unwrap();
        assert_eq!(made.rewritten.len() + keep.len(), b.faces().len());
        made.body
    };
    let rest: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != top)
        .collect();
    vec![
        ("planes", b.clone()),
        ("spline copy", twin(&[])),
        ("top a net", twin(&rest)),
        ("walls nets", twin(&[top])),
    ]
}

/// What a move made: the body, its warnings, and whether the first face moved is listed as removed.
struct Made {
    body: Brep,
    warnings: Vec<(Entity, WarningKind)>,
    lost: bool,
}

impl Made {
    fn quiet(&self) -> bool {
        self.warnings.is_empty()
    }
}

fn made<K>(done: Done<K>, face: FaceId) -> Made {
    // sampled proofs also name what they leave owed
    let own = |k: &WarningKind| !matches!(k, WarningKind::Decided { .. });
    let warnings = done.report.warnings.iter().filter(|w| own(&w.kind));
    Made {
        warnings: warnings.map(|w| (w.entity, w.kind)).collect(),
        lost: done.changes.faces.removed.contains(&face),
        body: done.body,
    }
}

/// `faces` of `b` moved up by `by`, along z or each along its own normal as far as that takes it.
fn moved(
    b: &Brep,
    faces: &[FaceId],
    by: Vec3,
    way: Way,
    proofs: Proofs,
) -> Result<Made, OffsetError> {
    let out = |f: FaceId| b.face(f).unwrap().outward_flat().unwrap();
    let along = |f: FaceId| mm(out(f).1.dot(by));
    with_cx(proofs, |cx| {
        let first = faces[0];
        let lifted = |f: FaceId| {
            let (o, n) = out(f);
            let frame = Frame::toward_first(o + by, n, &[Vec3::X, Vec3::Y]).unwrap();
            (f, Surface::Plane(Plane::new(frame)))
        };
        let motion = match way {
            Way::Translate => Motion::Translate(by),
            Way::Offset => Motion::Offset(along(first)),
            Way::Plane => {
                let with: Vec<_> = faces.iter().map(|&f| lifted(f)).collect();
                return Ok(made(direct::replace_faces(b, &with, cx)?, first));
            }
            Way::Faces => {
                let asks: Vec<_> = faces.iter().map(|&f| (f, along(f))).collect();
                return Ok(made(offset_faces(b, &asks, Join::Extend, cx)?, first));
            }
        };
        Ok(made(direct::move_faces(b, faces, motion, cx)?, first))
    })
}

/// Holds `b` to a solid with nothing found and nothing undecided, of this volume and these faces.
fn holds(b: &Brep, want: f64, faces: usize, what: &str) {
    let check = with_cx(Proofs::Prove, |cx| {
        scx_check::check(b, cx, Scope::Full).unwrap()
    });
    assert!(
        check.is_clean() && check.class == Class::Solid,
        "{what}: {check:?}"
    );
    let v = volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let v = v.unwrap().value;
    assert!((v - want).abs() < 1e-7, "{what}: {v}, not {want}");
    assert_eq!(b.faces().len(), faces, "{what}");
}

fn near(p: [Mm; 3], want: [f64; 3]) -> bool {
    p.iter().zip(want).all(|(a, b)| (a.mm() - b).abs() < 1e-9)
}

/// Holds what `made` says of the `top` it lost at `at`, `reached` over where it stood, to one warning: that the
/// part ended short of the `asked` move, or, with none, that the top was used up on the way.
fn says(made: &Made, top: FaceId, (at, reached): ([f64; 3], f64), asked: Option<f64>, what: &str) {
    let [(entity, kind)] = made.warnings[..] else {
        panic!("{what}: {:?}", made.warnings)
    };
    let same = |a: Mm, b: f64| (a.mm() - b).abs() < 1e-9;
    let right = match (kind, asked) {
        (
            WarningKind::EndedShort {
                at: p,
                reached: Some(h),
                asked: a,
                lost: Some(f),
                ..
            },
            Some(far),
        ) => {
            let v = match entity {
                Entity::Vertex(v) => made.body.vertex(v).unwrap().point(),
                _ => panic!("{what}: {entity:?}"),
            };
            near(p, at)
                && same(h, reached)
                && same(a, far)
                && f == top
                && (v.z - at[2]).abs() < 1e-9
        }
        (
            WarningKind::FaceUsedUp {
                at: p,
                after: Some(h),
                clear: Some(clear),
                others: 0,
            },
            None,
        ) => near(p, at) && same(h, reached) && same(clear, 0.0) && entity == Entity::Face(top),
        _ => false,
    };
    assert!(right && made.lost, "{what}: {entity:?} {kind:?}");
}

/// The top sent 37 up from 13 ends in the walls' point, 13.737387 over the floor, a pyramid of 100 / 3 times
/// that; sent just there it is used up. Sent 0.001 less it stays, 2 * 0.001 * tan 20 wide.
#[test]
fn a_raised_top_ends_where_the_walls_meet_on_planes_and_on_nets() {
    let (b, peak) = (tapered(LEAN, HIGH), peak(LEAN));
    let top = facing(&b, [0.0, 0.0, 1.0]);
    let whole = 100.0 * peak / 3.0;
    assert!((peak - 13.737_387_097_273).abs() < 1e-12 && (whole - 457.912_903_242).abs() < 1e-9);
    let left = 2.0 * 0.001 * fmath::tan(LEAN);
    let reached = ([0.0, 0.0, peak], peak - HIGH);
    for (name, b) in copies(&b) {
        for way in WAYS {
            for proofs in PROOFS {
                let run = |by: f64| {
                    let what = format!("{name}, {way:?}, {proofs:?}, {by}");
                    let made = moved(&b, &[top], Vec3::new(0.0, 0.0, by), way, proofs);
                    (made.unwrap_or_else(|e| panic!("{what}: {e:?}")), what)
                };
                let (over, what) = run(37.0);
                holds(&over.body, whole, 5, &what);
                says(&over, top, reached, Some(37.0), &what);
                let (at, what) = run(peak - HIGH);
                holds(&at.body, whole, 5, &what);
                says(&at, top, reached, None, &what);
                let (under, what) = run(peak - 0.001 - HIGH);
                holds(&under.body, whole - left * left * 0.001 / 3.0, 6, &what);
                assert!(!under.lost && under.quiet(), "{what}: {:?}", under.warnings);
            }
        }
    }
}

/// The top raised together with the wall that looks along x, which goes out as it goes up: by `s` at the floor.
/// The two walls beside them meet at the same height, 5 / t for the tangent t, in a ridge `s` long, over a floor
/// 10 + s by 10: 25 (10 + s) / t less the 250 / (3 t) the two sloped ends take off.
#[test]
fn a_top_raised_with_a_wall_ends_in_a_ridge_on_planes_and_on_nets() {
    let (b, peak, t) = (tapered(LEAN, HIGH), peak(LEAN), fmath::tan(LEAN));
    let faces = [facing(&b, [0.0, 0.0, 1.0]), facing(&b, [1.0, 0.0, 0.0])];
    let up = Vec3::new(0.0, 0.0, 37.0);
    let along = Vec3::new(1.0, 0.0, 37.0);
    for (by, ways, s, want) in [
        (
            up,
            [Way::Translate, Way::Faces],
            37.0 * t,
            1_382.912_903_242,
        ),
        (
            along,
            [Way::Translate, Way::Faces],
            37.0 * t + 1.0,
            1_451.599_838_729,
        ),
        // each 37 along its own normal
        (
            up,
            [Way::Offset; 2],
            37.0 / fmath::cos(LEAN),
            3_162.431_973_393,
        ),
    ] {
        let whole = 25.0 * (10.0 + s) / t - 250.0 / (3.0 * t);
        assert!((whole - want).abs() < 1e-8, "{whole}, not {want}");
        for (name, b) in copies(&b) {
            for way in ways {
                for proofs in PROOFS {
                    let what = format!("{name}, {way:?}, {proofs:?}, {by:?}");
                    let made = moved(&b, &faces, by, way, proofs);
                    let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    holds(&made.body, whole, 5, &what);
                    let reached = ([0.5 * s, 0.0, peak], peak - HIGH);
                    says(&made, faces[0], reached, Some(37.0), &what);
                }
            }
        }
    }
}

/// A top sent to the resolution, 0.00001, under where the walls meet stays: it is twice that times the tangent
/// wide, and as much as the resolution stays (ruling D190). Sent a tenth of it short, it is used up. The face
/// offset has no answer for the first on nets at 45 degrees; it leaves nothing out there either.
#[test]
fn a_top_the_resolution_under_the_meeting_stays() {
    for lean in [30.0_f64, 45.0].map(f64::to_radians) {
        let (peak, high) = (peak(lean), 0.9 * peak(lean));
        let b = tapered(lean, high);
        let top = facing(&b, [0.0, 0.0, 1.0]);
        for (name, b) in copies(&b) {
            for way in WAYS {
                for proofs in PROOFS {
                    let run = |gap: f64| {
                        let by = Vec3::new(0.0, 0.0, peak - gap - high);
                        moved(&b, &[top], by, way, proofs)
                    };
                    let what = format!("{name}, {way:?}, {proofs:?}, {lean}");
                    match run(0.000_01) {
                        Ok(made) => {
                            holds(&made.body, 100.0 * peak / 3.0, 6, &what);
                            assert!(!made.lost && made.quiet(), "{what}: {:?}", made.warnings);
                        }
                        Err(e) => {
                            assert!(way == Way::Faces && name != "planes", "{what}: {e:?}");
                            assert_eq!(e.kind(), ErrorKind::Unsupported, "{what}: {e:?}");
                        }
                    }
                    let made = run(0.000_001).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    holds(&made.body, 100.0 * peak / 3.0, 5, &what);
                    let used = |(_, k): &(Entity, WarningKind)| {
                        matches!(k, WarningKind::FaceUsedUp { .. })
                    };
                    assert!(made.lost && made.warnings.len() == 1, "{what}");
                    assert!(
                        made.warnings.iter().all(used),
                        "{what}: {:?}",
                        made.warnings
                    );
                }
            }
        }
    }
}
