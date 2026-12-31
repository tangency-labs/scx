// Written for solidcorex. Apache-2.0.
//! `Roles` filled from each maker's own map (extrude, revolve, sweep, loft), and recorded in a
//! `History`. The truths: every face of the body has exactly one role and every role names a
//! face of it; the role of a wall or cap is where the profile put it (read from the face's
//! bounding box against the profile's own coordinates); the history refuses roles naming a
//! face the step did not make. No number is taken from the pin.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use core::f64::consts::FRAC_PI_2;
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, FaceId};
use scx_fates::{
    Conflict, End, FateError, History, Part, Role, RoleError, Roles, SegmentFaces, Step,
};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Path, PathFrame, Piece, Shape, Span, Turn, Wall, extrude, revolve, sweep};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Axis, Point3, Vec3};
use scx_planar::{Region, Segment};

const TOL: f64 = 0.05;

fn doc() -> Document {
    Document::default()
}

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn square(h: f64) -> Vec<Segment> {
    polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]])
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

/// The face's box `[min, max]` along `axis`.
fn span(b: &Brep, f: FaceId, axis: Axis) -> [f64; 2] {
    let e = b.face(f).unwrap().bounding_box().unwrap();
    [e.min_at(axis), e.max_at(axis)]
}

fn near(got: [f64; 2], want: [f64; 2]) {
    assert!(
        (got[0] - want[0]).abs() < TOL && (got[1] - want[1]).abs() < TOL,
        "{got:?} vs {want:?}"
    );
}

/// Every face of `b` has a role, every role names a face of `b`, and `face` inverts `role`.
fn partitions(b: &Brep, roles: &Roles) {
    assert_eq!(roles.len(), b.faces().len());
    for f in b.faces() {
        let role = roles.role(f.id()).expect("a face without a role");
        assert!(roles.faces(role).contains(&f.id()));
    }
    for (f, _) in roles.iter() {
        assert!(b.face(f).is_some());
    }
}

fn wall(piece: u32, lp: u32, segment: u32) -> Role {
    Role::Wall {
        piece,
        lp,
        segment,
        part: Part::Whole,
    }
}

#[test]
fn an_extrusions_walls_and_caps_are_where_the_profile_put_them() {
    // A square of half-side 5 with a square hole of half-side 2, from z = 1 to z = 8.
    let r = region(square(5.0), vec![square(2.0)]);
    let m = extrude(
        &r,
        &level(0.0),
        Span::new(Length::from_mm(1.0), Length::from_mm(8.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let f = &m.faces;
    let roles = Roles::walls(&f.walls, &[f.start], &[f.end]).unwrap();
    partitions(&m.body, &roles);
    near(
        span(&m.body, roles.face(Role::Cap(End::Start)).unwrap(), Axis::Z),
        [1.0, 1.0],
    );
    near(
        span(
            &m.body,
            roles.face(Role::Cap(End::Finish)).unwrap(),
            Axis::Z,
        ),
        [8.0, 8.0],
    );
    // Segment k of the outer loop runs from corner k to corner k + 1 as given.
    let (ox, oy) = ([-5.0, 5.0], [-5.0, 5.0]);
    let corner = |i: usize| -> [f64; 2] { [ox[[0, 1, 1, 0][i % 4]], oy[[0, 0, 1, 1][i % 4]]] };
    for k in 0..4 {
        let w = roles.face(wall(0, 0, k as u32)).unwrap();
        let (a, c) = (corner(k), corner(k + 1));
        near(span(&m.body, w, Axis::X), [a[0].min(c[0]), a[0].max(c[0])]);
        near(span(&m.body, w, Axis::Y), [a[1].min(c[1]), a[1].max(c[1])]);
        near(span(&m.body, w, Axis::Z), [1.0, 8.0]);
        // The hole's wall is loop 1, inside the outer one.
        let h = roles.face(wall(0, 1, k as u32)).unwrap();
        assert!(span(&m.body, h, Axis::X)[1] <= 2.0 + TOL);
    }
}

#[test]
fn a_revolutions_walls_caps_axis_segments_and_split_walls() {
    // A rectangle off the axis, a quarter turn: four walls and two caps.
    let r = region(
        polygon(&[[2.0, 0.0], [5.0, 0.0], [5.0, 4.0], [2.0, 4.0]]),
        vec![],
    );
    let m = revolve(
        &r,
        &level(0.0),
        Turn::Partial {
            from: 0.0,
            to: FRAC_PI_2,
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let rows = |w: &[Vec<Wall>]| -> Vec<Vec<SegmentFaces>> {
        w.iter()
            .map(|l| {
                l.iter()
                    .map(|w| match *w {
                        // a revolve names no buried wall
                        Wall::OnAxis | Wall::Buried => SegmentFaces::OnAxis,
                        Wall::Face(f) => SegmentFaces::Whole(f),
                        Wall::Split { before, after } => SegmentFaces::Split { before, after },
                        Wall::Pieces(ref fs) => SegmentFaces::Pieces(fs.clone()),
                    })
                    .collect()
            })
            .collect()
    };
    let roles = Roles::revolved(
        &rows(&m.faces.walls),
        m.faces.start.as_slice(),
        m.faces.end.as_slice(),
    )
    .unwrap();
    partitions(&m.body, &roles);
    // The start cap lies in the profile's plane (z = 0); the end cap is a quarter turn about y
    // from it, in the plane x = 0.
    near(
        span(&m.body, roles.face(Role::Cap(End::Start)).unwrap(), Axis::Z),
        [0.0, 0.0],
    );
    near(
        span(
            &m.body,
            roles.face(Role::Cap(End::Finish)).unwrap(),
            Axis::X,
        ),
        [0.0, 0.0],
    );

    // A full turn has no caps; a segment on the axis makes no face and so has no role.
    let r = region(
        polygon(&[[0.0, 0.0], [5.0, 0.0], [5.0, 4.0], [0.0, 4.0]]),
        vec![],
    );
    let m = revolve(&r, &level(0.0), Turn::Full, &mut PlainCx::new().cx(&doc())).unwrap();
    let roles = Roles::revolved(
        &rows(&m.faces.walls),
        m.faces.start.as_slice(),
        m.faces.end.as_slice(),
    )
    .unwrap();
    partitions(&m.body, &roles);
    assert!(roles.face(Role::Cap(End::Start)).is_none());
    let on_axis = m.faces.walls[0]
        .iter()
        .position(|w| matches!(w, Wall::OnAxis))
        .unwrap();
    assert_eq!(roles.face(wall(0, 0, on_axis as u32)), None);

    // An arc touching the axis inside itself is cut there: two faces, `Before` and `After`.
    let rad = 2.0;
    let p = vec![
        Segment::arc(
            Point2::new(rad, 0.0),
            Point2::new(rad, rad),
            Point2::new(rad, -rad),
            Sense::Forward,
        ),
        Segment::line(Point2::new(rad, -rad), Point2::new(rad, rad)),
    ];
    let m = revolve(
        &region(p, vec![]),
        &level(0.0),
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let Wall::Split { before, after } = m.faces.walls[0][0] else {
        panic!("not split");
    };
    let roles = Roles::revolved(&rows(&m.faces.walls), &[], &[]).unwrap();
    partitions(&m.body, &roles);
    let part = |part| Role::Wall {
        piece: 0,
        lp: 0,
        segment: 0,
        part,
    };
    assert_eq!(roles.face(part(Part::Before)), Some(before));
    assert_eq!(roles.face(part(Part::After)), Some(after));
    assert_eq!(roles.face(part(Part::Whole)), None);
}

#[test]
fn a_sweeps_walls_by_piece_and_its_caps() {
    // A square of half-side 1 along +z for 5, then along +x for 4, mitred at the corner.
    let p3 = Point3::new;
    let path = Path::new(
        &[
            Piece::Line {
                from: p3(0.0, 0.0, 0.0),
                to: p3(0.0, 0.0, 5.0),
            },
            Piece::Line {
                from: p3(0.0, 0.0, 5.0),
                to: p3(4.0, 0.0, 5.0),
            },
        ],
        doc().resolution(),
    )
    .unwrap();
    let m = sweep(
        &region(square(1.0), vec![]),
        &level(0.0),
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let f = &m.faces;
    assert_eq!(f.walls.len(), 2);
    let pieces: Vec<Vec<Vec<SegmentFaces>>> = f
        .walls
        .iter()
        .map(|lps| {
            lps.iter()
                .map(|l| {
                    l.iter()
                        .map(|w| match *w {
                            // a revolve names no buried wall
                            Wall::OnAxis | Wall::Buried => SegmentFaces::OnAxis,
                            Wall::Face(f) => SegmentFaces::Whole(f),
                            Wall::Split { before, after } => SegmentFaces::Split { before, after },
                            Wall::Pieces(ref fs) => SegmentFaces::Pieces(fs.clone()),
                        })
                        .collect()
                })
                .collect()
        })
        .collect();
    let roles = Roles::swept(&pieces, &f.start, &f.end).unwrap();
    partitions(&m.body, &roles);
    near(
        span(&m.body, roles.face(Role::Cap(End::Start)).unwrap(), Axis::Z),
        [0.0, 0.0],
    );
    // The end cap is across the path's last direction, at x = 4.
    near(
        span(
            &m.body,
            roles.face(Role::Cap(End::Finish)).unwrap(),
            Axis::X,
        ),
        [4.0, 4.0],
    );
    for seg in 0..4 {
        let first = roles.face(wall(0, 0, seg)).unwrap();
        let second = roles.face(wall(1, 0, seg)).unwrap();
        assert!(span(&m.body, first, Axis::X)[1] <= 1.0 + TOL);
        assert!(span(&m.body, second, Axis::X)[1] >= 4.0 - TOL);
    }
}

#[test]
fn a_lofts_sides_and_caps() {
    let sections = [
        Section::new(level(0.0), square(5.0)),
        Section::new(level(20.0), square(3.0)),
    ];
    let m = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let f = &m.faces;
    let roles = Roles::skinned(&f.walls, f.start.as_slice(), f.end.as_slice()).unwrap();
    partitions(&m.body, &roles);
    assert_eq!(f.walls.len(), 4);
    for j in 0..4 {
        let s = roles.face(Role::Side(j)).unwrap();
        near(span(&m.body, s, Axis::Z), [0.0, 20.0]);
    }
    near(
        span(&m.body, roles.face(Role::Cap(End::Start)).unwrap(), Axis::Z),
        [0.0, 0.0],
    );
    near(
        span(
            &m.body,
            roles.face(Role::Cap(End::Finish)).unwrap(),
            Axis::Z,
        ),
        [20.0, 20.0],
    );
}

#[test]
fn a_face_or_a_role_given_twice_is_refused() {
    let (a, b) = (FaceId::from_raw(1), FaceId::from_raw(2));
    let mut r = Roles::new();
    r.insert(a, Role::Side(0)).unwrap();
    assert_eq!(
        r.insert(a, Role::Side(1)),
        Err(RoleError::FaceTwice {
            face: a,
            had: Role::Side(0)
        })
    );
    let e = r.insert(b, Role::Side(0)).unwrap_err();
    assert_eq!(
        e,
        RoleError::RoleTwice {
            role: Role::Side(0),
            had: a
        }
    );
    assert_eq!(e.name(), "role_twice");
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
    assert!(!e.to_string().is_empty());
    assert_eq!(r.len(), 1, "a refused insert adds nothing");
    assert!(Roles::skinned(&[a, a], &[], &[]).is_err());
}

/// An extrusion recorded as the first step of a history, a boolean after it, and the roles
/// asked back.
#[test]
fn roles_are_recorded_with_the_step_that_made_the_faces() {
    let r = region(square(5.0), vec![]);
    let m = extrude(
        &r,
        &level(0.0),
        Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let f = &m.faces;
    let roles = Roles::walls(&f.walls, &[f.start], &[f.end]).unwrap();

    let mut h = History::default();
    h.push(Step::new(Changes::made(&m.body)).with_roles(roles.clone()))
        .unwrap();
    h.check_head(&m.body).unwrap();
    assert_eq!(h.roles(0).unwrap(), Some(&roles));
    assert_eq!(h.role(f.end, 0).unwrap(), Some(Role::Cap(End::Finish)));
    assert!(matches!(
        h.roles(1),
        Err(FateError::StepOutOfRange { step: 1, len: 1 })
    ));

    // A slot cut through the end cap: the cap is split, and the history says where it went.
    let tool = scx_make::block(
        &Frame::new(
            Point3::new(-1.0, -6.0, 8.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [2.0, 12.0, 4.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let cut = boolean(&m.body, &tool, BooleanOp::Subtract, &mut cx).unwrap();
    h.push(Step::new(cut.changes)).unwrap();
    h.check_head(&cut.body).unwrap();
    assert_eq!(h.roles(1).unwrap(), None);
    let heirs = h.follow(f.end, 1, 2).unwrap();
    assert!(heirs.len() >= 2, "{heirs:?}");
    assert!(heirs.iter().all(|&x| cut.body.face(x).is_some()));
    // The role stays the record of step 0; the walls it names are still answerable.
    assert_eq!(h.role(f.start, 0).unwrap(), Some(Role::Cap(End::Start)));

    // Roles naming a face the step does not make are refused, and the history is unchanged.
    let mut bad = Roles::new();
    bad.insert(FaceId::from_raw(9_999), Role::Cap(End::Start))
        .unwrap();
    let mut h2 = History::default();
    let before = h2.clone();
    let e = h2
        .push(Step::new(Changes::made(&m.body)).with_roles(bad))
        .unwrap_err();
    assert!(matches!(
        e,
        FateError::Conflict {
            step: 0,
            cause: Conflict::NotAlive,
            ..
        }
    ));
    assert_eq!(h2, before);
}

/// A cap's role holds every face of the cap (PF3238's lone bend names a face per side, a union
/// can split a cap), where any other role still refuses a second face.
#[test]
fn a_cap_role_holds_every_face_of_a_split_cap() {
    let ids: Vec<FaceId> = (1..=5).map(FaceId::from_raw).collect();
    let (cap_a, cap_b, end, side) = (ids[0], ids[1], ids[2], ids[3]);
    let roles = Roles::swept(&[], &[cap_b, cap_a], &[end]).unwrap();
    assert_eq!(roles.faces(Role::Cap(End::Start)), vec![cap_a, cap_b]);
    assert_eq!(roles.faces(Role::Cap(End::Finish)), vec![end]);
    assert_eq!(roles.role(cap_a), Some(Role::Cap(End::Start)));
    assert_eq!(roles.role(cap_b), Some(Role::Cap(End::Start)));
    assert_eq!(roles.len(), 3);
    // `face` names the face of a role only where one face holds it.
    assert_eq!(roles.face(Role::Cap(End::Start)), None);
    assert_eq!(roles.face(Role::Cap(End::Finish)), Some(end));
    assert!(roles.faces(Role::Side(0)).is_empty());
    // A face still has one role, and a side still one face.
    let mut r = roles.clone();
    assert!(matches!(
        r.insert(cap_a, Role::Cap(End::Finish)),
        Err(RoleError::FaceTwice { .. })
    ));
    r.insert(side, Role::Side(0)).unwrap();
    assert!(matches!(
        r.insert(ids[4], Role::Side(0)),
        Err(RoleError::RoleTwice { .. })
    ));
    // The same face twice in one cap is the face given twice.
    assert!(Roles::swept(&[], &[cap_a, cap_a], &[]).is_err());
    // No faces: no cap (a closed path).
    assert!(Roles::swept(&[], &[], &[]).unwrap().is_empty());
}

/// PF3266: a lone bend the square reaches past is swept by its two sides, so each cap is two
/// faces (PF3238): the roles take both under the one cap role, every face has a role, and
/// each cap's faces lie in one plane.
#[test]
fn a_lone_bends_two_face_caps_are_one_cap_role_each() {
    let p3 = Point3::new;
    let path = Path::new(
        &[Piece::Arc {
            centre: p3(2.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 1.0, 0.0).normalized().unwrap(),
            start: p3(0.0, 0.0, 0.0),
            angle: FRAC_PI_2,
        }],
        doc().resolution(),
    )
    .unwrap();
    let m = sweep(
        &region(square(3.0), vec![]),
        &level(0.0),
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let f = &m.faces;
    assert_eq!((f.start.len(), f.end.len()), (2, 2), "{f:?}");
    let pieces: Vec<Vec<Vec<SegmentFaces>>> = f
        .walls
        .iter()
        .map(|lps| {
            lps.iter()
                .map(|l| {
                    l.iter()
                        .map(|w| match *w {
                            Wall::OnAxis | Wall::Buried => SegmentFaces::OnAxis,
                            Wall::Face(f) => SegmentFaces::Whole(f),
                            Wall::Split { before, after } => SegmentFaces::Split { before, after },
                            Wall::Pieces(ref fs) => SegmentFaces::Pieces(fs.clone()),
                        })
                        .collect()
                })
                .collect()
        })
        .collect();
    let roles = Roles::swept(&pieces, &f.start, &f.end).unwrap();
    partitions(&m.body, &roles);
    let mut start = f.start.clone();
    start.sort();
    assert_eq!(roles.faces(Role::Cap(End::Start)), start);
    let mut end = f.end.clone();
    end.sort();
    assert_eq!(roles.faces(Role::Cap(End::Finish)), end);
    assert_eq!(roles.face(Role::Cap(End::Start)), None);
    // every face of a cap lies in the cap's plane (z = 0 at the start)
    for &c in &f.start {
        near(span(&m.body, c, Axis::Z), [0.0, 0.0]);
    }
}

/// PF4892: a sweep's bend cut that keeps more than two faces of one segment names them
/// [`Wall::Pieces`]; the roles give each its own place in the segment's list. The arc cut twice
/// past a lone bend's axis (a circle drawn as one arc with a V notch): the arc's wall is three
/// faces, the notch's two lines one each.
#[test]
fn a_bend_cut_that_keeps_every_piece_of_a_segment_names_each_one() {
    let (big, r, e, th, tip) = (
        2.0_f64,
        1.0_f64,
        0.5_f64,
        core::f64::consts::PI / 6.0,
        2.2_f64,
    );
    let cx = big - r + e;
    let (s, c) = (fmath::sin(th), fmath::cos(th));
    let a0 = Point2::new(cx + r * c, r * s);
    let a1 = Point2::new(cx + r * c, -r * s);
    let tip = Point2::new(tip, 0.0);
    let outer = vec![
        Segment::arc(Point2::new(cx, 0.0), a0, a1, Sense::Forward),
        Segment::line(a1, tip),
        Segment::line(tip, a0),
    ];
    let path = Path::new(
        &[Piece::Arc {
            centre: Point3::new(big, 0.0, 0.0),
            axis: Vec3::new(0.0, 1.0, 0.0).normalized().unwrap(),
            start: Point3::ORIGIN,
            angle: 1.0,
        }],
        doc().resolution(),
    )
    .unwrap();
    let m = sweep(
        &region(outer, vec![]),
        &level(0.0),
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let f = &m.faces;
    let Wall::Pieces(arcs) = &f.walls[0][0][0] else {
        panic!("{:?}", f.walls[0][0]);
    };
    assert_eq!(arcs.len(), 3);
    let rows: Vec<Vec<Vec<SegmentFaces>>> = f
        .walls
        .iter()
        .map(|lps| {
            lps.iter()
                .map(|l| {
                    l.iter()
                        .map(|w| match *w {
                            Wall::OnAxis | Wall::Buried => SegmentFaces::OnAxis,
                            Wall::Face(f) => SegmentFaces::Whole(f),
                            Wall::Split { before, after } => SegmentFaces::Split { before, after },
                            Wall::Pieces(ref fs) => SegmentFaces::Pieces(fs.clone()),
                        })
                        .collect()
                })
                .collect()
        })
        .collect();
    let roles = Roles::swept(&rows, &f.start, &f.end).unwrap();
    // every face of the body has a role: no piece is left out
    partitions(&m.body, &roles);
    for (k, face) in arcs.iter().enumerate() {
        let role = Role::Wall {
            piece: 0,
            lp: 0,
            segment: 0,
            part: Part::Piece(u32::try_from(k).unwrap()),
        };
        assert_eq!(roles.role(*face), Some(role));
        assert_eq!(roles.face(role), Some(*face));
    }
    // the segment as a whole is not a role: only its pieces are
    assert_eq!(roles.face(wall(0, 0, 0)), None);
    // the notch's lines keep their one face each
    for seg in 1..3 {
        assert!(roles.face(wall(0, 0, seg)).is_some());
    }
}
