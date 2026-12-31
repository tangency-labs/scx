// Written for solidcorex. Apache-2.0.
//! `prism_to_next` (PF2883), the pin's ops `stop::extrude_to_next` on a prism the caller
//! made: its tests `a_prism_to_next_ends_at_the_first_face_in_its_way` and
//! `a_prism_to_next_from_inside_and_its_refusals`, SolidCraft's
//! `a_solid_to_next_ends_at_the_first_body`, and a body wholly inside the prism's way. Every
//! expected volume is a formula of the sizes given; the inputs are unchanged and the result
//! is the same twice.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_prismatic::{
    Caused, FeatureError, MixedStart, Next, NextFace, PrismEnds, UpToCause, prism_to_next,
};
use scx_testkit::bodies::made::{block, cone, cylinder};

type Out = Result<Next, FeatureError<UpToCause>>;

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const DOWN: Vec3 = Vec3::new(0.0, 0.0, -1.0);

fn doc() -> Document {
    Document::default()
}

fn frame_at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The pin's `make_box(origin, size)`.
fn make_box(o: [f64; 3], size: [f64; 3]) -> Brep {
    block(&frame_at(o), size.map(Length::from_mm), &doc())
        .unwrap()
        .body
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn union(bodies: &[&Brep]) -> Brep {
    run(|cx| boolean_all(bodies[0], &bodies[1..], BooleanOp::Union, cx).unwrap()).body
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(m.error.volume <= 1e-9 * m.volume.abs());
    m.volume
}

/// The pin's `close`.
fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-6 * b.abs().max(1.0)
}

/// `prism_to_next` of a prism square to its way.
fn square_to_next(prism: &Brep, along: Vec3, bodies: &[&Brep], cx: &mut Cx<'_>) -> Out {
    let ends = PrismEnds::square(prism, along, cx)?;
    prism_to_next(prism, &ends, along, bodies, MixedStart::Refuse, cx)
}

/// `prism_to_next` twice, the inputs unchanged and the two answers the same.
fn next_of(prism: &Brep, bodies: &[&Brep], along: Vec3) -> Out {
    let before: Vec<Brep> = bodies.iter().map(|b| (*b).clone()).collect();
    let prism_before = prism.clone();
    let a = run(|cx| square_to_next(prism, along, bodies, cx));
    let b = run(|cx| square_to_next(prism, along, bodies, cx));
    for (s, o) in bodies.iter().zip(&before) {
        assert!(s.same_content(o), "body unchanged");
    }
    assert!(prism.same_content(&prism_before), "prism unchanged");
    match (&a, &b) {
        (Ok(a), Ok(b)) => {
            assert!(
                a.kept.body.body().same_content(b.kept.body.body()),
                "same twice"
            );
            assert_eq!(a.kept.changes, b.kept.changes);
            assert_eq!((&a.from, &a.hit, a.inside), (&b.from, &b.hit, b.inside));
        }
        (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
        _ => panic!("one run failed and the other did not"),
    }
    a
}

/// The kept solid's volume, its hit bodies and whether it started inside (the pin's
/// `kept`); every face says what it is a piece of.
#[track_caller]
fn kept(out: Out) -> (f64, Vec<usize>, bool) {
    let n = out.unwrap_or_else(|e| panic!("not stopped: {e}"));
    let body = n.kept.body.body();
    assert_eq!(n.from.len(), body.faces().len());
    (volume(body), n.hit, n.inside)
}

#[track_caller]
fn refused(out: Out) -> UpToCause {
    match out.expect_err("refused") {
        FeatureError::Op { cause, .. } => cause,
        e => panic!("not an op failure: {e}"),
    }
}

/// A 10 x 10 column from z = 0 run up To Next ends on the first face it meets: the volumes
/// are its section times the height up to that face (the pin's
/// `a_prism_to_next_ends_at_the_first_face_in_its_way`).
#[test]
fn a_prism_to_next_ends_at_the_first_face_in_its_way() {
    let column = make_box([0.0; 3], [10.0, 10.0, 50.0]);
    // A slab across it at z = 20 to 22: 10 x 10 x 20, the end on the slab.
    let slab = make_box([-1.0, -1.0, 20.0], [12.0, 12.0, 2.0]);
    let (v, hit, inside) = kept(next_of(&column, &[&slab], UP));
    assert!(close(v, 2000.0) && hit == [0] && !inside, "{v} {hit:?}");
    // A nearer slab at z = 8 ends it there, whichever comes first.
    let low = make_box([-1.0, -1.0, 8.0], [12.0, 12.0, 1.0]);
    let (v, hit, _) = kept(next_of(&column, &[&slab, &low], UP));
    assert!(close(v, 800.0) && hit == [1], "{v} {hit:?}");
    let (v, hit, _) = kept(next_of(&column, &[&low, &slab], UP));
    assert!(close(v, 800.0) && hit == [0], "{v} {hit:?}");
    // Run down from z = 30 over a block stepped from a top at 20 (x < 5) to one at 10:
    // 5 x 10 x 10 + 5 x 10 x 20.
    let column = make_box([0.0, 0.0, -20.0], [10.0, 10.0, 50.0]);
    let step = union(&[
        &make_box([-1.0, -1.0, 0.0], [12.0, 12.0, 10.0]),
        &make_box([-1.0, -1.0, 0.0], [6.0, 12.0, 20.0]),
    ]);
    let (v, hit, _) = kept(next_of(&column, &[&step], DOWN));
    assert!(close(v, 1500.0) && hit == [0], "{v} {hit:?}");
    // A round column of radius 7 down from z = 30 onto a frustum, radius 10 at z = 0 to 5
    // at z = 10 (its side at z = 2 (10 - r)): 20 x 25 pi = 500 pi over the top disc and
    // 2 pi r (10 + 2 r) dr from 5 to 7 = 1592 pi / 3 over the ring, 3092 pi / 3 in all.
    let round = cylinder(
        &frame_at([0.0, 0.0, -20.0]),
        Length::from_mm(7.0),
        Length::from_mm(50.0),
        &doc(),
    )
    .unwrap()
    .body;
    let frustum = cone(
        &frame_at([0.0; 3]),
        [Length::from_mm(10.0), Length::from_mm(5.0)],
        Length::from_mm(10.0),
        &doc(),
    )
    .unwrap()
    .body;
    let (v, hit, _) = kept(next_of(&round, &[&frustum], DOWN));
    assert!(
        close(v, 3092.0 * core::f64::consts::PI / 3.0) && hit == [0],
        "{v}"
    );
}

/// A profile that starts inside a body runs on to the face it leaves by; one that starts
/// partly inside, or that meets no body somewhere, or that runs on past a body's side, is
/// refused (the pin's `a_prism_to_next_from_inside_and_its_refusals`).
#[test]
fn a_prism_to_next_from_inside_and_its_refusals() {
    let column = make_box([0.0; 3], [10.0, 10.0, 50.0]);
    // Inside a block from z = -5 to 15: kept up to 15, 10 x 10 x 15.
    let block = make_box([-1.0, -1.0, -5.0], [12.0, 12.0, 20.0]);
    let (v, _, inside) = kept(next_of(&column, &[&block], UP));
    assert!(close(v, 1500.0) && inside, "{v}");
    // Started on the block's bottom face, z = 0 to 15: the same.
    let flush = make_box([-1.0, -1.0, 0.0], [12.0, 12.0, 15.0]);
    let (v, _, inside) = kept(next_of(&column, &[&flush], UP));
    assert!(close(v, 1500.0) && inside, "{v}");
    // Inside a block under half of it only (x < 5): refused as mixed.
    let half_in = make_box([-1.0, -1.0, -5.0], [6.0, 12.0, 20.0]);
    let e = refused(next_of(&column, &[&half_in], UP));
    assert_eq!(e, UpToCause::Mixed);
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    // A slab over half of it only: the other half runs on to the far cap at z = 50.
    let half = make_box([-1.0, -1.0, 20.0], [6.0, 12.0, 2.0]);
    match refused(next_of(&column, &[&half], UP)) {
        UpToCause::PartlyClear { near } => assert!(close(near.z, 50.0), "{near:?}"),
        e => panic!("{e:?}"),
    }
    // That slab under a whole one at z = 30: the half beside the slab runs on past its
    // side, over its top face (which faces away from the start). Refused, naming that face.
    let lid = make_box([-1.0, -1.0, 30.0], [12.0, 12.0, 2.0]);
    match refused(next_of(&column, &[&half, &lid], UP)) {
        UpToCause::RunsOnPast { body, face } => {
            assert_eq!(body, 0);
            // The slab's top, at z = 22.
            let b = half.face(face).unwrap().bounding_box().unwrap();
            assert!((b.z_min() - 22.0).abs() < 1e-3 && (b.z_max() - 22.0).abs() < 1e-3);
        }
        e => panic!("{e:?}"),
    }
    // No body, or a direction of no length: refused at the parameters.
    assert_eq!(refused(next_of(&column, &[], UP)), UpToCause::NoStops);
    assert_eq!(
        refused(next_of(&column, &[&block], Vec3::new(0.0, 0.0, 0.0))),
        UpToCause::Direction
    );
}

/// A solid To Next keeps the column up to the first body's underside, each face a piece of
/// the prism's or the body's, and names the body it ends on (SolidCraft's
/// `a_solid_to_next_ends_at_the_first_body`, #24796). 10 x 10 x 20 = 2000. A body apart
/// from the column stops nothing.
#[test]
fn a_solid_to_next_ends_at_the_first_body() {
    let column = make_box([0.0; 3], [10.0, 10.0, 50.0]);
    let aside = make_box([40.0, 40.0, 0.0], [10.0, 10.0, 10.0]);
    let slab = make_box([-1.0, -1.0, 20.0], [12.0, 12.0, 2.0]);
    let n = next_of(&column, &[&aside, &slab], UP).unwrap();
    assert!(n.hit == [1] && !n.inside, "{:?}", n.hit);
    assert!(close(volume(n.kept.body.body()), 2000.0));
    assert_eq!(n.from.len(), 6);
    let on_slab = n
        .from
        .values()
        .filter(|f| matches!(f, NextFace::Body { body: 1, .. }))
        .count();
    assert_eq!(on_slab, 1, "{:?}", n.from);
    // Nothing in the way: nothing within; a direction of no length: refused.
    assert_eq!(
        refused(next_of(&column, &[&aside], UP)),
        UpToCause::NothingWithin
    );
    assert_eq!(
        refused(next_of(&column, &[&slab], Vec3::new(0.0, 0.0, 0.0))),
        UpToCause::Direction
    );
}

/// A block wholly inside the column's way, under the slab, touching none of its walls: the
/// lines through it stop at its underside, so the lump kept from the start holds the
/// block's top face (facing back toward the start) and is refused, never kept with the
/// block's shadow filled.
#[test]
fn a_body_within_the_column_is_not_passed() {
    let column = make_box([0.0; 3], [10.0, 10.0, 50.0]);
    let slab = make_box([-1.0, -1.0, 20.0], [12.0, 12.0, 2.0]);
    let inner = make_box([4.0, 4.0, 10.0], [2.0, 2.0, 2.0]);
    let e = refused(next_of(&column, &[&slab, &inner], UP));
    assert!(matches!(e, UpToCause::RunsOnPast { body: 1, .. }), "{e:?}");
    // A box is a prism along any of its axes: along x from x = 0 to a wall at x = 20.
    let beam = make_box([0.0; 3], [30.0, 10.0, 10.0]);
    let wall = make_box([20.0, -1.0, -1.0], [2.0, 12.0, 12.0]);
    let (v, hit, _) = kept(next_of(&beam, &[&wall], Vec3::new(1.0, 0.0, 0.0)));
    assert!(close(v, 20.0 * 10.0 * 10.0) && hit == [0], "{v} {hit:?}");
}

/// A start face the air keeps under its own id but trimmed or holed by a body over part of
/// it: the profile starts partly inside, so it is refused as mixed, as the pin refuses it,
/// never kept as the part in air alone.
#[test]
fn a_start_face_kept_but_trimmed_is_mixed() {
    let column = make_box([0.0; 3], [10.0, 10.0, 50.0]);
    let slab = make_box([-1.0, -1.0, 20.0], [12.0, 12.0, 2.0]);
    // A block beside it over the strip x = 9 to 10, through the slab's height.
    let side = make_box([9.0, -1.0, -5.0], [6.0, 12.0, 60.0]);
    // The same strip, the block ending at z = 10, under the slab.
    let low_side = make_box([9.0, -1.0, -5.0], [6.0, 12.0, 15.0]);
    // An island under the middle of the start face, z = -5 to 5: the face is holed.
    let island = make_box([3.0, 3.0, -5.0], [4.0, 4.0, 10.0]);
    for (name, b) in [
        ("side", &side),
        ("low side", &low_side),
        ("island", &island),
    ] {
        let e = refused(next_of(&column, &[b, &slab], UP));
        assert_eq!(e, UpToCause::Mixed, "{name}");
        let e = refused(next_of(&column, &[&slab, b], UP));
        assert_eq!(e, UpToCause::Mixed, "{name}, the slab first");
    }
}

/// The operand numbers `changes` names: in new faces' origins, merges and coincidences.
fn operands_named(changes: &scx_brep::Changes) -> std::collections::BTreeSet<u32> {
    use scx_brep::Origin;
    let f = &changes.faces;
    f.created
        .iter()
        .flat_map(|(_, o)| o.iter().copied())
        .chain(f.merged.iter().flat_map(|m| m.taken.iter().copied()))
        .filter_map(|o| match o {
            Origin::Operand(k, _) => Some(k.raw()),
            _ => None,
        })
        .chain(f.coincident.iter().map(|c| c.operand.raw()))
        .collect()
}

/// The kept solid's changes name body `j` of the bodies given as operand `j + 1`, a body
/// apart from the prism's box before it or not.
#[test]
fn the_changes_name_each_body_by_its_place() {
    let column = make_box([0.0; 3], [10.0, 10.0, 50.0]);
    let aside = make_box([40.0, 40.0, 0.0], [10.0, 10.0, 10.0]);
    let slab = make_box([-1.0, -1.0, 20.0], [12.0, 12.0, 2.0]);
    let n = next_of(&column, &[&slab], UP).unwrap();
    assert_eq!(operands_named(&n.kept.changes), [1].into());
    let n = next_of(&column, &[&aside, &slab], UP).unwrap();
    assert_eq!(operands_named(&n.kept.changes), [2].into());
    let n = next_of(&column, &[&aside, &aside, &aside, &slab], UP).unwrap();
    assert_eq!(operands_named(&n.kept.changes), [4].into());
    assert!(n.hit == [3], "{:?}", n.hit);
}

/// More bodies in the column's way than one merge takes beside it (64 here, then 65): they
/// are united a group at a time, and the end still names the body it lies on, by its face
/// and in the changes, past the first group.
#[test]
fn more_bodies_than_one_merge_takes() {
    let column = make_box([0.0; 3], [10.0, 10.0, 50.0]);
    let slab = make_box([-1.0, -1.0, 20.0], [12.0, 12.0, 2.0]);
    // Thin slabs over the slab, z = 25 to 47.25 in steps of 0.35: none is reached.
    let over: Vec<Brep> = (0..64)
        .map(|i| make_box([-1.0, -1.0, 25.0 + 0.35 * f64::from(i)], [12.0, 12.0, 0.2]))
        .collect();
    for extra in [63, 64] {
        let mut bodies: Vec<&Brep> = over.iter().take(extra).collect();
        bodies.push(&slab);
        let n = next_of(&column, &bodies, UP).unwrap();
        assert!(close(volume(n.kept.body.body()), 2000.0));
        assert!(n.hit == [extra] && !n.inside, "{:?}", n.hit);
        let on_slab: Vec<_> = n
            .from
            .values()
            .filter(|f| matches!(f, NextFace::Body { .. }))
            .collect();
        assert!(
            matches!(on_slab[..], [NextFace::Body { body, .. }] if *body == extra),
            "{on_slab:?}"
        );
        let k = u32::try_from(extra + 1).unwrap();
        assert_eq!(operands_named(&n.kept.changes), [k].into());
    }
    // The slab first: it is in the first group united.
    let mut bodies: Vec<&Brep> = vec![&slab];
    bodies.extend(over.iter());
    let n = next_of(&column, &bodies, UP).unwrap();
    assert!(close(volume(n.kept.body.body()), 2000.0) && n.hit == [0]);
    assert_eq!(operands_named(&n.kept.changes), [1].into());
    // Past the pin's most bodies: refused before any work.
    let many = vec![&slab; scx_prismatic::MAX_BODIES + 1];
    assert_eq!(
        refused(next_of(&column, &many, UP)),
        UpToCause::TooManyBodies(scx_prismatic::MAX_BODIES + 1)
    );
}
