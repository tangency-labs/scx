// Written for solidcorex. Apache-2.0.
//! FR1 (research 86 §4): members judged against closed forms. Ordering keeps the picks'
//! order and reverses pieces to join; the axes are orthonormal with `x × y` the tangent and
//! `y` nearest up; the end frame is the start's carried by the bends' rotations (composed
//! here independently); a straight member's volume is area × length and a bent one's adds
//! Pappus's `A R theta` (the section's centroid on the path); every body passes the result
//! contract, which the caller runs (86 R19, 80 R17); every refusal is its typed cause.
//!
//! The pin's `frame_member` test (`a_pieces_data_makes_it_again_and_other_data_is_refused`,
//! the inventory's one FR1 row) is ported as
//! [`back_to_front_picks_are_reversed_and_a_path_rebuilds_from_its_own_pieces`]: scx-make's
//! pieces are plain data, so "data makes it again" is the path rebuilt from its own pieces,
//! and "other data is refused" is a moved piece (a gap) and a turned one (a corner).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_frames::{
    Axes, Cut, End, Ends, FramesError, Member, Turn, VERTICAL_SINE, Which, member, order, reversed,
};
use scx_make::{FrameError, Path, Piece};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

fn near(a: Vec3, b: Vec3, tol: f64) -> bool {
    (a - b).length() <= tol
}

fn assert_near(a: Vec3, b: Vec3, what: &str) {
    assert!(
        near(a, b, 1e-12 * (1.0 + b.length())),
        "{what}: {a:?} vs {b:?}"
    );
}

/// The pin test's picks: a line up `x = 100` to `(100, 0)`, then a quarter arc about `+z`
/// to `(0, 100)`.
fn line_and_arc() -> Vec<Piece> {
    vec![
        line(p3(100.0, -200.0, 0.0), p3(100.0, 0.0, 0.0)),
        Piece::Arc {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start: p3(100.0, 0.0, 0.0),
            angle: FRAC_PI_2,
        },
    ]
}

fn pieces(path: &Path) -> Vec<Piece> {
    path.joints().map(|(p, _, _)| *p).collect()
}

fn ends(path: &Path) -> (Point3, Point3) {
    let s = scx_make::frames(path, &[scx_make::Stop::At(0.0), scx_make::Stop::At(1.0)]).unwrap();
    (s[0].at, s[1].at)
}

#[test]
fn back_to_front_picks_are_reversed_and_a_path_rebuilds_from_its_own_pieces() {
    let res = doc().resolution();
    let mut picks = line_and_arc();
    // Picked back to front: orienting reverses both, keeping the pick order.
    picks.reverse();
    let path = order(&picks, res).unwrap();
    let got = pieces(&path);
    match got[0] {
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => {
            assert_eq!(centre, Point3::ORIGIN);
            assert_eq!(axis.as_vec(), -Vec3::Z);
            assert_near(v(start), Vec3::new(0.0, 100.0, 0.0), "arc start");
            assert_eq!(angle, FRAC_PI_2);
        }
        other => panic!("first piece {other:?}"),
    }
    assert_eq!(
        got[1],
        line(p3(100.0, 0.0, 0.0), p3(100.0, -200.0, 0.0)),
        "the line reversed"
    );
    let (a, b) = ends(&path);
    assert_near(v(a), Vec3::new(0.0, 100.0, 0.0), "start");
    assert_near(v(b), Vec3::new(100.0, -200.0, 0.0), "end");
    assert!((path.length() - (200.0 + 50.0 * PI)).abs() <= 1e-12 * path.length());

    // Its own pieces make it again, and ordering an ordered path changes nothing.
    assert_eq!(Path::new(&got, res).unwrap(), path);
    assert_eq!(order(&got, res).unwrap(), path);

    // Other data is refused: a piece moved off the joint is a gap, a turned one a corner.
    let moved = vec![got[0], line(p3(100.0, 0.0, 5.0), p3(100.0, -200.0, 5.0))];
    assert!(matches!(
        order(&moved, res),
        Err(FramesError::Path(FrameError::Gap { index: 1, .. }))
    ));
    let turned = vec![got[0], line(p3(100.0, 0.0, 0.0), p3(300.0, 0.0, 0.0))];
    match order(&turned, res) {
        Err(FramesError::NotTangent { index: 1, angle }) => {
            assert!((angle - FRAC_PI_2).abs() < 1e-12, "{angle}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn order_keeps_the_pick_order_and_refuses_closed_paths_and_no_picks() {
    let res = doc().resolution();
    // Two half circles make a closed path.
    let half = |start: Point3| Piece::Arc {
        centre: Point3::ORIGIN,
        axis: UnitVec3::Z,
        start,
        angle: PI,
    };
    let closed = [half(p3(10.0, 0.0, 0.0)), half(p3(-10.0, 0.0, 0.0))];
    assert_eq!(order(&closed, res), Err(FramesError::Closed));
    assert!(matches!(
        order(&[], res),
        Err(FramesError::Path(FrameError::Pieces(0)))
    ));
    // Picks out of path order are not sorted: the second does not meet the first.
    let a = line(p3(0.0, 0.0, 0.0), p3(10.0, 0.0, 0.0));
    let b = line(p3(10.0, 0.0, 0.0), p3(20.0, 0.0, 0.0));
    let c = line(p3(20.0, 0.0, 0.0), p3(30.0, 0.0, 0.0));
    assert!(matches!(
        order(&[a, c, b], res),
        Err(FramesError::Path(FrameError::Gap { index: 1, .. }))
    ));
    // Each drawn backwards, in path order: all reversed.
    let back = |p: Piece| reversed(&p, res).unwrap();
    let path = order(&[back(c), back(b), back(a)], res).unwrap();
    let (s, e) = ends(&path);
    assert_eq!((s, e), (p3(30.0, 0.0, 0.0), p3(0.0, 0.0, 0.0)));
}

#[test]
fn a_piece_reversed_twice_is_itself_and_runs_through_the_same_points() {
    let res = doc().resolution();
    let helix = Piece::Helix {
        centre: p3(1.0, 2.0, 3.0),
        axis: unit(0.0, 1.0, 1.0),
        start: p3(6.0, 2.0, 3.0),
        angle: 2.5,
        rise: 0.7,
    };
    for p in [line_and_arc()[0], line_and_arc()[1], helix] {
        let r = reversed(&p, res).unwrap();
        let fwd = Path::new(&[p], res).unwrap();
        let back = Path::new(&[r], res).unwrap();
        assert!((fwd.length() - back.length()).abs() <= 1e-12 * fwd.length());
        for f in [0.0, 0.3, 0.5, 1.0] {
            let at =
                |path: &Path, f: f64| scx_make::frames(path, &[scx_make::Stop::At(f)]).unwrap()[0];
            let (a, b) = (at(&fwd, f), at(&back, 1.0 - f));
            assert_near(v(a.at), v(b.at), "same point");
            assert_near(a.tangent.as_vec(), -b.tangent.as_vec(), "opposite tangent");
        }
        let rr = reversed(&r, res).unwrap();
        let again = Path::new(&[rr], res).unwrap();
        let (a0, a1) = ends(&fwd);
        let (b0, b1) = ends(&again);
        assert_near(v(a0), v(b0), "start again");
        assert_near(v(a1), v(b1), "end again");
    }
}

fn assert_axes(a: Axes, t: UnitVec3) {
    let (x, y, t) = (a.x.as_vec(), a.y.as_vec(), t.as_vec());
    assert!((x.length() - 1.0).abs() < 1e-15 && (y.length() - 1.0).abs() < 1e-15);
    assert!(x.dot(y).abs() < 1e-15 && x.dot(t).abs() < 1e-15 && y.dot(t).abs() < 1e-15);
    assert_near(x.cross(y), t, "x × y is the tangent");
}

#[test]
fn axes_are_square_with_y_nearest_up_and_turned_about_the_tangent() {
    // Horizontal: y is up exactly.
    let t = unit(1.0, 2.0, 0.0);
    let a = Axes::square_to(t, Turn::NONE);
    assert_axes(a, t);
    assert_near(a.y.as_vec(), Vec3::Z, "y up");
    // Leaning: y is the part of up square to the tangent, and points up.
    let t = unit(1.0, -1.0, 3.0);
    let a = Axes::square_to(t, Turn::NONE);
    assert_axes(a, t);
    let up = Vec3::Z - t.as_vec() * t.z;
    assert_near(
        a.y.as_vec(),
        up.normalized().unwrap().as_vec(),
        "y nearest up",
    );
    // A turn rotates both about the tangent by its angle.
    let turned = Axes::square_to(t, Turn::radians(0.4).unwrap());
    assert_axes(turned, t);
    assert!((turned.x.dot(a.x.as_vec()) - scx_num::fmath::cos(0.4)).abs() < 1e-15);
    assert!((turned.x.dot(a.y.as_vec()) - scx_num::fmath::sin(0.4)).abs() < 1e-15);
    // Vertical, up or down: x is world X.
    for t in [UnitVec3::Z, -UnitVec3::Z] {
        let a = Axes::square_to(t, Turn::NONE);
        assert_axes(a, t);
        assert_eq!(a.x.as_vec(), Vec3::X);
    }
    // Leaning under the switch: x is world X's part square to the tangent, still square.
    let t = unit(0.5 * VERTICAL_SINE, 0.0, 1.0);
    let a = Axes::square_to(t, Turn::NONE);
    assert_axes(a, t);
    assert!(a.x.dot(Vec3::X) > 1.0 - 1e-12);
    // A turn that is not finite is refused.
    assert!(matches!(Turn::radians(f64::NAN), Err(FramesError::Turn(t)) if t.is_nan()));
    assert!(matches!(
        Turn::radians(f64::INFINITY),
        Err(FramesError::Turn(_))
    ));
}

fn rect(w: f64, h: f64) -> Region {
    let p = Point2::new;
    let (a, b) = (0.5 * w, 0.5 * h);
    let c = [p(-a, -b), p(a, -b), p(a, b), p(-a, b)];
    Region::new(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

fn tube(r: f64, wall: f64) -> Region {
    let o = Point2::new(0.0, 0.0);
    Region::new(
        vec![Segment::circle(o, r, Sense::Forward)],
        vec![vec![Segment::circle(o, r - wall, Sense::Reversed)]],
        doc().resolution(),
    )
    .unwrap()
}

const SQUARE: Ends<End> = Ends {
    start: End::Square,
    end: End::Square,
};

fn laid(pieces: &[Piece], section: Region, ends: Ends<End>) -> Result<Member, FramesError> {
    let path = Path::new(pieces, doc().resolution()).unwrap();
    Member::new(path, section, Turn::NONE, ends)
}

/// Line up `+z` to `(0, 0, l)`, a quarter bend of radius `r` about `+y` to heading `+x`,
/// then `l2` along `+x`.
fn bent(l: f64, r: f64, l2: f64) -> Vec<Piece> {
    vec![
        line(Point3::ORIGIN, p3(0.0, 0.0, l)),
        Piece::Arc {
            centre: p3(r, 0.0, l),
            axis: UnitVec3::Y,
            start: p3(0.0, 0.0, l),
            angle: FRAC_PI_2,
        },
        line(p3(r, 0.0, l + r), p3(r + l2, 0.0, l + r)),
    ]
}

#[test]
fn end_frames_carry_the_section_round_the_bends() {
    // Straight: the end frame is the start's moved along.
    let m = laid(
        &[line(Point3::ORIGIN, p3(30.0, 40.0, 0.0))],
        rect(4.0, 2.0),
        SQUARE,
    )
    .unwrap();
    let f = m.end_frames().unwrap();
    assert_eq!(f.end.x(), f.start.x());
    assert_eq!(f.end.z(), f.start.z());
    assert_near(
        f.end.origin() - Point3::ORIGIN,
        Vec3::new(30.0, 40.0, 0.0),
        "end at the path's end",
    );
    assert_near(f.start.y().as_vec(), Vec3::Z, "y up");

    // A quarter bend about +y: the frame turns a quarter about +y. Starting up +z, x is world X
    // (vertical), so at the end (heading +x) x is -z.
    let m = laid(&bent(10.0, 5.0, 7.0), rect(4.0, 2.0), SQUARE).unwrap();
    let f = m.end_frames().unwrap();
    assert_eq!(f.start.x().as_vec(), Vec3::X);
    assert_near(f.end.z().as_vec(), Vec3::X, "end along travel");
    assert_near(f.end.x().as_vec(), -Vec3::Z, "x turned about +y");
    assert_near(f.end.y().as_vec(), Vec3::Y, "y kept along the axis");
    assert_near(
        f.end.origin() - Point3::ORIGIN,
        Vec3::new(12.0, 0.0, 15.0),
        "at the end",
    );

    // The pin's compound path: a bend about +z, then one about +y. The end frame is the
    // start's turned by the first bend, then the second: composed here by hand.
    let compound = vec![
        line(p3(100.0, -200.0, 0.0), p3(100.0, 0.0, 0.0)),
        Piece::Arc {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start: p3(100.0, 0.0, 0.0),
            angle: FRAC_PI_2,
        },
        Piece::Arc {
            centre: p3(0.0, 100.0, 100.0),
            axis: UnitVec3::Y,
            start: p3(0.0, 100.0, 0.0),
            angle: FRAC_PI_2,
        },
        line(p3(-100.0, 100.0, 100.0), p3(-100.0, 100.0, 300.0)),
    ];
    let m = laid(&compound, rect(4.0, 2.0), SQUARE).unwrap();
    let f = m.end_frames().unwrap();
    // Start heading +y: y is up (+z), x = y × t = z × y = -x.
    assert_near(f.start.x().as_vec(), -Vec3::X, "start x");
    // A quarter about +z takes -x to -y; a quarter about +y keeps -y.
    assert_near(f.end.x().as_vec(), -Vec3::Y, "end x");
    // z: +y about +z is -x; -x about +y is +z.
    assert_near(f.end.z().as_vec(), Vec3::Z, "end along travel");
    assert_near(
        f.end.origin() - Point3::ORIGIN,
        Vec3::new(-100.0, 100.0, 300.0),
        "at the end",
    );
}

#[test]
fn end_planes_are_square_the_callers_or_the_mitres_bisector() {
    let t = unit(1.0, 0.0, 0.0);
    let pieces = [line(Point3::ORIGIN, p3(10.0, 0.0, 0.0))];
    // A caller's plane, its normal flipped along travel at the start.
    let slant = Cut {
        at: p3(-1.0, 0.0, 0.0),
        normal: unit(-1.0, 1.0, 0.0),
    };
    let m = laid(
        &pieces,
        rect(2.0, 2.0),
        Ends {
            start: End::Plane(slant),
            end: End::Mitre { other: UnitVec3::Y },
        },
    )
    .unwrap();
    let e = m.end_planes();
    assert_eq!(e.start.at, slant.at);
    assert_eq!(e.start.normal, -slant.normal);
    // A right-angle mitre with a member leaving along +y: the plane at 45°.
    assert_eq!(e.end.at, p3(10.0, 0.0, 0.0));
    assert_near(
        e.end.normal.as_vec(),
        unit(1.0, 1.0, 0.0).as_vec(),
        "mitre normal",
    );
    // A mate running on along the member gives the square plane, at either end.
    let m = laid(
        &pieces,
        rect(2.0, 2.0),
        Ends {
            start: End::Mitre { other: -t },
            end: End::Mitre { other: t },
        },
    )
    .unwrap();
    let e = m.end_planes();
    assert_eq!(e.start.normal.as_vec(), Vec3::X);
    assert_eq!(e.end.normal.as_vec(), Vec3::X);
    // Square ends.
    let e = laid(&pieces, rect(2.0, 2.0), SQUARE).unwrap().end_planes();
    assert_eq!((e.start.at, e.start.normal), (Point3::ORIGIN, t));
    assert_eq!((e.end.at, e.end.normal), (p3(10.0, 0.0, 0.0), t));

    // Refused: a plane along the member; a mate folding back over it.
    let along = Cut {
        at: Point3::ORIGIN,
        normal: UnitVec3::Y,
    };
    assert_eq!(
        laid(
            &pieces,
            rect(2.0, 2.0),
            Ends {
                start: End::Square,
                end: End::Plane(along)
            }
        ),
        Err(FramesError::CutAlong { end: Which::End })
    );
    assert_eq!(
        laid(
            &pieces,
            rect(2.0, 2.0),
            Ends {
                start: End::Mitre { other: t },
                end: End::Square
            }
        ),
        Err(FramesError::MitreFolds { end: Which::Start })
    );
    assert_eq!(
        laid(
            &pieces,
            rect(2.0, 2.0),
            Ends {
                start: End::Square,
                end: End::Mitre { other: -t }
            }
        ),
        Err(FramesError::MitreFolds { end: Which::End })
    );
}

fn with_cx<T>(budget: u64, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let settings = Settings::new().with_budget(budget);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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
    assert!(m.error.volume <= 1e-10 * m.volume.abs());
    m.volume
}

/// The member's body, after the result contract the caller runs.
fn made(m: &Member) -> Brep {
    with_cx(u64::MAX, |cx| {
        let framed = member(m, cx).unwrap();
        assert!(
            framed.done.changes.is_empty(),
            "a new body: no changes to an input"
        );
        assert!(framed.done.report.is_clean());
        assert!(framed.faces.start.len() == 1 && framed.faces.end.len() == 1);
        scx_check::contract(&framed.done.body, cx, Contacts::Refused).unwrap();
        framed.done.body
    })
}

fn assert_rel(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} vs {want}");
}

#[test]
fn a_straight_member_is_area_times_length_and_a_bent_one_adds_pappus() {
    // Straight, turned: the volume does not depend on the turn.
    let path = Path::new(
        &[line(Point3::ORIGIN, p3(30.0, 40.0, 12.0))],
        doc().resolution(),
    )
    .unwrap();
    let length = path.length();
    let m = Member::new(path, rect(4.0, 2.0), Turn::radians(0.3).unwrap(), SQUARE).unwrap();
    assert_rel(volume(&made(&m)), 8.0 * length, "straight");

    // Bent rectangle and round tube: the centroid on the path, so A (l + r pi/2 + l2).
    let along = 10.0 + 5.0 * FRAC_PI_2 + 7.0;
    let m = laid(&bent(10.0, 5.0, 7.0), rect(4.0, 2.0), SQUARE).unwrap();
    assert_rel(volume(&made(&m)), 8.0 * along, "bent rectangle");
    let m = laid(&bent(10.0, 5.0, 7.0), tube(2.0, 0.5), SQUARE).unwrap();
    let area = PI * (4.0 - 2.25);
    assert_rel(volume(&made(&m)), area * along, "bent tube");
}

#[test]
fn a_member_refuses_tight_bends_and_an_empty_budget() {
    // The section reaches 0.5 past the bend's axis. Between two lines the bend sweeps by its
    // two sides (scx-make `sweep::bent`, KC-1): the extrusion along y (4) of the legs (40 and
    // 28, sharing a 0.5 square) and the near side's quarter disc of radius 3.5; the far side's
    // lies inside the legs.
    let m = laid(&bent(10.0, 1.5, 7.0), rect(4.0, 4.0), SQUARE).unwrap();
    let made = with_cx(u64::MAX, |cx| member(&m, cx)).unwrap();
    let want = 4.0 * (67.75 + 3.0625 * PI);
    let got = volume(&made.done.body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} {want}");
    // Ending on the bend, the same without the second leg (PF3238): the bend's two sides
    // close the sweep, the far side's quarter disc inside the first leg.
    let m = laid(&bent(10.0, 1.5, 7.0)[..2], rect(4.0, 4.0), SQUARE).unwrap();
    let made = with_cx(u64::MAX, |cx| member(&m, cx)).unwrap();
    let want = 4.0 * (40.0 + 3.0625 * PI);
    let got = volume(&made.done.body);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "ending on the bend: {got} {want}"
    );
    // Work: 3 pieces × 4 segments + 2 caps = 14 units, charged before the sweep.
    let m = laid(&bent(10.0, 5.0, 7.0), rect(2.0, 2.0), SQUARE).unwrap();
    assert!(matches!(
        with_cx(13, |cx| member(&m, cx)),
        Err(FramesError::Exhausted(_))
    ));
    let work = with_cx(14, |cx| member(&m, cx).unwrap().done.report.work);
    assert_eq!(work, 14);
    // A path with a corner is not a member.
    let corner = [
        line(Point3::ORIGIN, p3(10.0, 0.0, 0.0)),
        line(p3(10.0, 0.0, 0.0), p3(10.0, 10.0, 0.0)),
    ];
    assert!(matches!(
        laid(&corner, rect(2.0, 2.0), SQUARE),
        Err(FramesError::NotTangent { index: 1, .. })
    ));
}

fn v(p: Point3) -> Vec3 {
    p - Point3::ORIGIN
}
