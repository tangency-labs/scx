// Written for solidcorex. Apache-2.0.
//! `offset_faces` with `Join::Extend` (research 80 `OF3a`): bodies offset face by face and
//! held to closed-form volumes, the check and equal record bytes on a second run; an inward
//! offset past half the least width is `Collapses` with its overshoot; the unsupported joins
//! and kinds are typed; `outline_touch` reads a clean body as clean.
//!
//! The pin's `offset/tests.rs` volume cases that need no change of topology are ported here
//! as closed forms (its 30 x 20 x 10 block, the top moved out); its step-gap cases need gap
//! closes (research 80 `OF3a` open half).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Offset, OffsetError, OffsetFacesError, offset_faces, outline_touch};
use scx_planar::{Region, Segment};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn off(b: &Brep, asks: &[(FaceId, f64)]) -> Result<Done<Offset>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
}

/// Offsets, then holds the result to its volume, the check and a second run's bytes.
fn offset(b: &Brep, asks: &[(FaceId, f64)], want: f64) -> Brep {
    let done = off(b, asks).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = off(b, asks).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done.body
}

fn all(faces: &[FaceId], d: f64) -> Vec<(FaceId, f64)> {
    faces.iter().map(|&f| (f, d)).collect()
}

fn block(a: f64, b: f64, c: f64) -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(
        &plain(),
        [mm(a), mm(b), mm(c)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

fn block_faces(m: &scx_make::Made<scx_make::BlockFaces>) -> Vec<FaceId> {
    let mut f = vec![m.faces.bottom, m.faces.top];
    f.extend(m.faces.sides);
    f
}

#[test]
fn the_top_moves_out() {
    // The pin's first case: 30 x 20 x 10, the top out by 2.
    let m = block(30.0, 20.0, 10.0);
    offset(&m.body, &[(m.faces.top, 2.0)], 6000.0 + 1200.0);
}

#[test]
fn a_block_offset_by_d_is_the_block_grown_by_2d() {
    let m = block(30.0, 20.0, 10.0);
    let faces = block_faces(&m);
    for d in [1.0, 2.5, -2.0, -4.5] {
        let want = (30.0 + 2.0 * d) * (20.0 + 2.0 * d) * (10.0 + 2.0 * d);
        offset(&m.body, &all(&faces, d), want);
    }
    // Each face its own distance: the box's sides move independently.
    let mut asks = all(&faces, 0.0);
    for (k, a) in asks.iter_mut().enumerate() {
        a.1 = 0.5 * (k as f64 + 1.0);
    }
    // bottom 0.5, top 1, sides 1.5, 2, 2.5, 3 (y = 0, x = 30, y = 20, x = 0 in the block's order).
    let (x, y, z) = (30.0 + 2.0 + 3.0, 20.0 + 1.5 + 2.5, 10.0 + 0.5 + 1.0);
    let done = off(&m.body, &asks).unwrap();
    close(vol(&done.body), x * y * z);
}

/// `NoRoom` for a move in by `wall`, the deepest point reached within a thousandth of `half`
/// (the half width) and not past it.
fn no_room(made: Result<Done<Offset>, OffsetError>, wall: f64, half: f64) {
    match made {
        Err(OffsetError::NoRoom {
            wall: w,
            needs,
            deepest: Some(deepest),
        }) => {
            close(w.mm(), wall);
            assert!(needs.mm() > wall, "{wall}: needs {needs:?}");
            let deepest = deepest.mm();
            assert!(
                deepest <= half + 1e-9 && deepest > half - 1e-3,
                "{wall}: deepest {deepest}, half {half}"
            );
        }
        other => panic!("{wall}: not NoRoom: {:?}", other.map(|r| r.report.work)),
    }
}

/// Until PF4533 these were `Collapses` with the overshoot; the pin's `offset_faces_with` tests
/// the room behind faces moved in first and refuses `NoRoom` (its `offset_pin` record
/// `block-top-moves-in-10-no-room`), and scx now names a refused move in by that room test.
#[test]
fn an_inward_offset_past_half_the_least_width_has_no_room() {
    let m = block(10.0, 10.0, 10.0);
    let faces = block_faces(&m);
    for d in [-6.0, -7.5, -5.0] {
        no_room(off(&m.body, &all(&faces, d)), -d, 5.0);
    }
    // A thin slab: the least width decides, not the others.
    let m = block(30.0, 20.0, 4.0);
    no_room(off(&m.body, &all(&block_faces(&m), -3.0)), 3.0, 2.0);
    // One face moved in past the block's height (the pin's no-room record).
    let m = block(30.0, 20.0, 10.0);
    no_room(off(&m.body, &[(m.faces.top, -10.0)]), 10.0, 10.0);
}

#[test]
fn a_cylinder_offset_by_d() {
    let m =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let faces = [m.faces.bottom, m.faces.top, m.faces.wall];
    for d in [1.0, -2.0] {
        offset(
            &m.body,
            &all(&faces, d),
            PI * (5.0 + d) * (5.0 + d) * (10.0 + 2.0 * d),
        );
    }
    // The wall alone, inward past the radius: no room behind it (the pin's room test; the
    // surface's collapse, `Faces(Face)`, until PF4533).
    no_room(off(&m.body, &[(m.faces.wall, -6.0)]), 6.0, 5.0);
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

#[test]
fn a_non_convex_prism_offset_by_d_extends_every_corner() {
    // The L of 20 x 20 with a 10 x 10 notch: area 300, perimeter 80, five convex corners and
    // one reflex. Mitred (extended) corners add d^2 tan(turn / 2) each: 5 - 1 = 4.
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let made = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(8.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let mut faces = vec![made.faces.start, made.faces.end];
    faces.extend(made.faces.walls[0].iter().copied());
    for d in [1.0, -2.0] {
        let area = 300.0 + 80.0 * d + 4.0 * d * d;
        offset(&made.body, &all(&faces, d), area * (8.0 + 2.0 * d));
    }
}

#[test]
fn a_sphere_past_its_radius_collapses_and_grows_past_its_seam() {
    let m = scx_make::sphere(&plain(), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    // Offset to its centre the ball leaves no solid (80 `OF10`): no room (the pin's room
    // test; `Collapses` with no overshoot until PF4533).
    no_room(off(&m.body, &[(m.faces.face, -10.0)]), 10.0, 10.0);
    // The replacement moves a sphere's seam and poles since 78 `LO3s`: the ball grows to
    // radius 12.
    offset(
        &m.body,
        &[(m.faces.face, 2.0)],
        4.0 / 3.0 * PI * 12.0 * 12.0 * 12.0,
    );
}

#[test]
fn the_unbuilt_joins_and_asks_are_typed() {
    let m = block(10.0, 10.0, 10.0);
    let asks = [(m.faces.top, mm(1.0))];
    // Round is built since OF4: with one face asked no edge lies between two asked faces,
    // so there is no tube and the result is the extended join's (offset_round.rs).
    let round = with_cx(|cx| offset_faces(&m.body, &asks, Join::Round, cx)).unwrap();
    close(vol(&round.body), 1100.0);
    let none = with_cx(|cx| offset_faces(&m.body, &[], Join::Extend, cx));
    assert!(matches!(none, Err(OffsetError::NoFaces)));
    let twice = off(&m.body, &[(m.faces.top, 1.0), (m.faces.top, 2.0)]);
    assert!(matches!(
        twice,
        Err(OffsetError::Faces(OffsetFacesError::Repeated { .. }))
    ));
}

/// A face asked for twice is refused by its name on every route, also where the move takes a piece out before
/// any face is offset: a post closed by its sides, a cavity filled, a groove's floor raised to its rim and a riser gone
/// past. Each is asked with its own distance twice and with none, first and last.
#[test]
fn a_face_asked_twice_is_refused_whatever_the_move_takes_out() {
    use crate::sc_b11::{block, cut, extrude_xy, face_at, polygon, union};
    let cube = block([0.; 3], [10.; 3]);
    let post = union(&cube, &block([4., 4., 10.], [1., 1., 5.]));
    let hollow = cut(&cube, &block([3.; 3], [4.; 3]));
    let groove = cut(&cube, &block([4., -1., 8.], [1., 12., 3.]));
    let outline = [
        [0., 0.],
        [21., 0.],
        [21., 5.],
        [15., 5.],
        [15., 8.],
        [13., 9.],
        [0., 9.],
    ];
    let step = extrude_xy(polygon(&outline), 0., 11.);
    let at = |b: &Brep, ps: &[[f64; 3]]| ps.iter().map(|&p| face_at(b, p)).collect::<Vec<_>>();
    for (name, b, faces, d) in [
        (
            "post",
            &post,
            at(&post, &[[4., 4.5, 12.], [5., 4.5, 12.]]),
            -5.,
        ),
        (
            "cavity",
            &hollow,
            hollow.faces().map(scx_brep::Face::id).collect(),
            2.,
        ),
        ("groove", &groove, at(&groove, &[[4.5, 5., 8.]]), 2.),
        (
            "riser",
            &step,
            at(&step, &[[15., 6.5, 5.], [14., 8.5, 5.], [5., 9., 5.]]),
            -2.,
        ),
    ] {
        for &face in &faces {
            let once = faces.iter().map(|&f| (f, d));
            for again in [d, 0.] {
                let first = [(face, again)].into_iter().chain(once.clone());
                let last = once.clone().chain([(face, again)]);
                for asks in [first.collect::<Vec<_>>(), last.collect()] {
                    let made = off(b, &asks);
                    assert!(
                        matches!(made, Err(OffsetError::Faces(OffsetFacesError::Repeated { face: f })) if f == face),
                        "{name} {asks:?}: {made:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn a_clean_body_has_no_outline_touch() {
    let m = block(30.0, 20.0, 10.0);
    let done = off(&m.body, &[(m.faces.top, 2.0)]).unwrap();
    for b in [&m.body, &done.body] {
        let found = outline_touch(b, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(found, None);
    }
}
