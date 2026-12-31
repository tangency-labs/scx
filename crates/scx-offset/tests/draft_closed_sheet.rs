// Written for solidcorex. Apache-2.0.
//! Faces of a closed sheet that records the space it encloses (a solid's faces with its material
//! taken out) drafted and moved, by `scx-offset` and by `scx-local`: each result is the solid's own
//! with its material taken out, and still records its inside.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, FaceId, compound};
use scx_local::{
    DraftAngle, DraftRefusal, LocalError, LocalRefusal, Motion, MoveRefusal, remove_faces,
};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath::tan;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::OffsetError;
use scx_surface::Plane;

use crate::blunt_end::with;
use crate::sc_b11::{
    at, block, circle, cut, extrude_in, face_at, fillet, inside, mm, sound, vol, with_cx,
};

const TWO: f64 = PI / 90.0;
const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// `b` with its material taken out.
fn hollowed(b: &Brep) -> Brep {
    with_cx(|cx| {
        let mut d = b.edit();
        for r in b.regions().filter(|r| r.is_solid()) {
            d.region_mut(r.id()).unwrap().solid = false;
        }
        d.finish(cx.doc).unwrap().0
    })
}

fn cube() -> Brep {
    block([0.0; 3], [20.0, 20.0, 10.0])
}

/// Radii 10 and 20, height 10, about z from the origin.
fn ring() -> Brep {
    let hole = vec![circle([0.0; 2], 10.0)];
    extrude_in(&at([0.0; 3]), circle([0.0; 2], 20.0), hole, 0.0, 10.0)
}

/// `b` seen in the plane x = 0: every stored face looks the other way.
fn mirrored(b: &Brep) -> Brep {
    with_cx(|cx| {
        let mut d = b.edit();
        let m = Affine::reflection(Point3::ORIGIN, Vec3::X).unwrap();
        d.transform(&m, cx.doc).unwrap();
        d.finish(cx.doc).unwrap().0
    })
}

/// What is done to a face.
#[derive(Debug, Clone, Copy)]
enum Step {
    /// Drafted by two degrees about z = 0.
    Draft,
    Move(Motion),
}

/// A step's result: the body, what it changed, and what it says.
type Made = (Brep, Changes, String);

fn told<K>(done: Done<K>) -> Made {
    let said = format!("{:?} {:?}", done.report.warnings, done.report.closed);
    (done.body, done.changes, said)
}

/// `step` on `face` of `b`: by `scx-offset`, and by `scx-local`.
fn made(b: &Brep, face: FaceId, step: Step, proofs: Proofs) -> [Result<Made, LocalError>; 2] {
    let local = |e| match e {
        OffsetError::Local(e) => e,
        other => panic!("{other:?}"),
    };
    let (floor, pull) = (Plane::new(at([0.0; 3])), UnitVec3::Z);
    let angle = DraftAngle::FromPull(TWO);
    let faces = [face];
    match step {
        Step::Draft => [
            with(proofs, |cx| {
                scx_offset::draft_faces(b, &faces, &floor, pull, angle, cx).map(told)
            })
            .map_err(local),
            with(proofs, |cx| {
                scx_local::draft_faces(b, &faces, &floor, pull, angle, cx).map(told)
            }),
        ],
        Step::Move(by) => [
            with(proofs, |cx| {
                scx_offset::direct::move_faces(b, &faces, by, cx).map(told)
            })
            .map_err(local),
            with(proofs, |cx| {
                scx_local::move_faces(b, &faces, by, cx).map(told)
            }),
        ],
    }
}

/// `step` on the face of `solid` at `pick`, on the solid and on its faces alone: the same body but
/// for the material, of volume `right` once filled.
fn like_its_solid(name: &str, solid: &Brep, pick: [f64; 3], step: Step, right: f64) {
    let sheet = hollowed(solid);
    let face = face_at(solid, pick);
    for proofs in BOTH {
        let twins = made(solid, face, step, proofs);
        for (twin, own) in twins.into_iter().zip(made(&sheet, face, step, proofs)) {
            let case = format!("{name} {step:?} {proofs:?}");
            let (twin, own) = (
                twin.unwrap(),
                own.unwrap_or_else(|e| panic!("{case}: {e:?}")),
            );
            assert_eq!((&own.1, &own.2), (&twin.1, &twin.2), "{case}");
            let bytes = |b: &Brep| scx_record::encode(b).unwrap();
            assert_eq!(bytes(&own.0), bytes(&hollowed(&twin.0)), "{case}");
            let record = own.0.enclosed_region(|_| Ok::<(), ()>(())).unwrap();
            assert!(record.is_some(), "{case}: no inside recorded");
            let full = with_cx(|cx| own.0.fill_closed_shells(cx.doc).unwrap());
            sound(&case, &full);
            let got = vol(&full);
            assert!(
                (got - right).abs() < 1e-8 * right,
                "{case}: {got} for {right}"
            );
        }
    }
}

/// The box less the wedge the draft takes, or with the slab the move adds.
#[test]
fn a_boxs_faces_draft_and_move_as_the_box() {
    let drafted = 4000.0 - 20.0 * 100.0 * tan(TWO) / 2.0;
    let out = Step::Move(Motion::Offset(mm(2.0)));
    let back = Step::Move(Motion::Translate(Vec3::X * -3.0));
    let flipped = mirrored(&cube());
    for (name, solid, x) in [("box", &cube(), 20.0), ("mirrored box", &flipped, -20.0)] {
        let pick = [x, 9.0, 4.0];
        like_its_solid(name, solid, pick, Step::Draft, drafted);
        like_its_solid(name, solid, pick, out, 4400.0);
        let moved = if x > 0.0 { 3400.0 } else { 4600.0 };
        like_its_solid(name, solid, pick, back, moved);
    }
}

/// Outer wall: a cone frustum less the bore, or a wider disc less it. Bore: the ring with a bore
/// that opens up along the pull, or one narrower by 2.
#[test]
fn a_rings_walls_draft_and_move_as_the_ring() {
    let t = 10.0 * tan(TWO);
    let frustum = |a: f64, b: f64| PI * 10.0 / 3.0 * (a * a + a * b + b * b);
    let (outer, bore) = (frustum(20.0, 20.0), frustum(10.0, 10.0));
    let grown = Step::Move(Motion::Offset(mm(2.0)));
    let flipped = mirrored(&ring());
    for (name, solid) in [("ring", &ring()), ("mirrored ring", &flipped)] {
        let (wall, hole) = ([0.0, 20.0, 4.0], [0.0, 10.0, 4.0]);
        like_its_solid(
            name,
            solid,
            wall,
            Step::Draft,
            frustum(20.0, 20.0 - t) - bore,
        );
        like_its_solid(name, solid, wall, grown, frustum(22.0, 22.0) - bore);
        like_its_solid(
            name,
            solid,
            hole,
            Step::Draft,
            outer - frustum(10.0, 10.0 + t),
        );
        like_its_solid(name, solid, hole, grown, outer - frustum(8.0, 8.0));
    }
}

/// The box with its top edge at x = 20 and its upright edge at (20, 20) rounded by 2, and its mirror
/// image; and the move that takes a face up by 9 and across by 7.
fn rounded() -> ([(Brep, f64); 2], Motion) {
    let rounds = [[20.0, 10.0, 10.0], [20.0, 20.0, 5.0]];
    let solid = fillet(&cube(), &rounds, 2.0);
    let twin = mirrored(&solid);
    let by = Motion::Translate(Vec3::new(-7.0, 0.0, 9.0));
    ([(solid, 1.0), (twin, -1.0)], by)
}

/// A move the solid is refused, the sheet is refused for the same cause: the floor of a rounded box
/// taken up into its rounds, alone and with the side at x = 0 or the one between the rounds.
#[test]
fn a_refused_move_names_the_solids_cause() {
    let (solids, by) = rounded();
    for (solid, side) in &solids {
        let sheet = hollowed(solid);
        let [floor, plain, round] = [[9.0, 9.0, 0.0], [0.0, 9.0, 4.0], [20.0, 9.0, 4.0]]
            .map(|[x, y, z]| face_at(solid, [side * x, y, z]));
        for picks in [vec![floor], vec![floor, plain], vec![floor, round]] {
            for proofs in BOTH {
                let offset = |b: &Brep| {
                    with(proofs, |cx| {
                        scx_offset::direct::move_faces(b, &picks, by, cx).err()
                    })
                };
                let local =
                    |b: &Brep| with(proofs, |cx| scx_local::move_faces(b, &picks, by, cx).err());
                let case = format!("{side} {picks:?} {proofs:?}");
                let (own, twin) = (offset(&sheet), offset(solid));
                assert!(twin.is_some(), "{case}: scx-offset moves the solid");
                assert_eq!(format!("{own:?}"), format!("{twin:?}"), "{case}");
                let (own, twin) = (local(&sheet), local(solid));
                assert!(twin.is_some(), "{case}: scx-local moves the solid");
                assert_eq!(own, twin, "{case}");
            }
        }
    }
}

/// The top of the same box goes up by 9: `scx-offset` takes the round along, `scx-local` leaves it
/// and the top's own 18 x 20 stands on the box.
#[test]
fn a_rounded_boxs_top_moves_as_the_box() {
    // a round of radius 2 cuts this from a unit of its edge, and the two cut this both
    let (cut, both) = (4.0 - PI, 40.0 / 3.0 - 4.0 * PI);
    let taken = 400.0 * 19.0 - cut * 39.0 + both;
    let left = 4000.0 - cut * 30.0 + both + 9.0 * 360.0;
    let (solids, by) = rounded();
    for (solid, side) in &solids {
        let sheet = hollowed(solid);
        let top = face_at(solid, [side * 9.0, 9.0, 10.0]);
        for proofs in BOTH {
            let moved = made(&sheet, top, Step::Move(by), proofs);
            for (own, right) in moved.into_iter().zip([taken, left]) {
                let case = format!("{side} {proofs:?} {right}");
                let full = with_cx(|cx| own.unwrap().0.fill_closed_shells(cx.doc).unwrap());
                sound(&case, &full);
                let got = vol(&full);
                assert!((got - right).abs() < 1e-8 * right, "{case}: {got}");
            }
        }
    }
}

/// Neither records one inside: the open box none, the two boxes and the box round a cavity two
/// shells each. A draft and an offset ask for a side of material and are refused; a straight move
/// of the open box's wall asks for none.
#[test]
fn a_sheet_without_one_inside_has_no_material_side() {
    let solid = cube();
    let lid = face_at(&solid, [9.0, 9.0, 10.0]);
    let open = with_cx(|cx| remove_faces(&solid, &[lid], cx).unwrap().done.body);
    let face = face_at(&open, [20.0, 9.0, 4.0]);
    let along = Step::Move(Motion::Translate(Vec3::X));
    for moved in made(&open, face, along, Proofs::Prove) {
        let (moved, ..) = moved.unwrap();
        assert_eq!((moved.faces().len(), moved.regions().len()), (5, 1));
        let there = moved
            .vertices()
            .filter(|v| (v.point().x - 21.0).abs() < 1e-9);
        assert_eq!(there.count(), 4);
    }
    let far = block([50.0, 0.0, 0.0], [5.0; 3]);
    let two = with_cx(|cx| compound(&[&solid, &far], cx.doc).unwrap().0);
    let hollow = cut(&solid, &block([5.0, 5.0, 3.0], [4.0; 3]));
    assert!(!inside(&hollow, [7.0, 7.0, 5.0]));
    for (name, sheet) in [
        ("open", open),
        ("two", hollowed(&two)),
        ("hollow", hollowed(&hollow)),
    ] {
        let face = face_at(&sheet, [20.0, 9.0, 4.0]);
        for refused in made(&sheet, face, Step::Draft, Proofs::Prove) {
            let why = LocalRefusal::Draft(DraftRefusal::NoMaterialSide { face });
            assert_eq!(refused.err(), Some(LocalError::Refused(why)), "{name}");
        }
        for refused in made(
            &sheet,
            face,
            Step::Move(Motion::Offset(mm(2.0))),
            Proofs::Prove,
        ) {
            let why = LocalRefusal::Move(MoveRefusal::NoMaterialSide { face });
            assert_eq!(refused.err(), Some(LocalError::Refused(why)), "{name}");
        }
    }
}

/// Reading the sheet is in the step's work, and a budget that ends in it says so.
#[test]
fn the_reading_of_the_sheet_is_charged() {
    let (solid, by) = (ring(), Motion::Offset(mm(2.0)));
    let face = face_at(&solid, [0.0, 20.0, 4.0]);
    let sheet = hollowed(&solid);
    let moved = |b: &Brep, budget: u64| {
        let (doc, stop) = (Document::default(), Stop::new());
        let (settings, mut scratch) = (Settings::new().with_budget(budget), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_local::move_faces(b, &[face], by, &mut cx).map(|d| d.report.work)
    };
    let whole = moved(&solid, u64::MAX).unwrap();
    // its four faces, and the shells of the outside and the inside
    assert_eq!(moved(&sheet, u64::MAX), Ok(whole + 6));
    assert_eq!(moved(&sheet, 5).unwrap_err().kind(), ErrorKind::Exhausted);
}
