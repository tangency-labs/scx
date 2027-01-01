// Written for solidcorex. Apache-2.0.
//! An open chain that leans to its path, carried back by an arc of it (issue 3921): the arc's own
//! walls keep clear of each other, and still may run into the walls of the piece beside it.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{
    LawFault, MakeError, Path, PathFrame, Piece, Refusal, Shape, SweepFaces, Unsupported,
    sweep_open,
};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Polycurve, Segment};

/// Lies partly past the line where the arc carries it back, `10 / sqrt(2)` from the path.
const PARTLY: [[f64; 2]; 3] = [[6.0, 0.0], [7.25, 1.0], [8.5, 0.0]];
/// Lies wholly before it: carried one way.
const BEFORE: [[f64; 2]; 3] = [[2.0, 0.0], [3.25, 1.0], [4.5, 0.0]];
/// Lies wholly past it: carried back whole.
const PAST: [[f64; 2]; 3] = [[15.0, 0.0], [16.25, 1.0], [18.0, 0.0]];

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn chain(points: &[[f64; 2]]) -> Polycurve {
    let at = |p: &[f64; 2]| Point2::new(p[0], p[1]);
    let lines = points
        .windows(2)
        .map(|w| Segment::line(at(&w[0]), at(&w[1])))
        .collect();
    Polycurve::new(lines, doc().resolution()).unwrap()
}

/// 10 along `y`, then an eighth of a turn to the right about `(10, 10, 0)`.
fn line_and_arc() -> [Piece; 2] {
    line_and_arc_of(10.0)
}

/// The same with another radius.
fn line_and_arc_of(radius: f64) -> [Piece; 2] {
    [
        Piece::Line {
            from: Point3::ORIGIN,
            to: p3(0.0, 10.0, 0.0),
        },
        Piece::Arc {
            centre: p3(radius, 10.0, 0.0),
            axis: -UnitVec3::Z,
            start: p3(0.0, 10.0, 0.0),
            angle: FRAC_PI_4,
        },
    ]
}

/// The plane through the path's start that holds `z` and leans 45 degrees to the path: its `x`
/// along `(1, 1, 0)`, its `y` along `z`.
fn leaning() -> Frame {
    let s = FRAC_1_SQRT_2;
    Frame::new(Point3::ORIGIN, Vec3::new(s, -s, 0.0), Vec3::new(s, s, 0.0)).unwrap()
}

fn swept(
    points: &[[f64; 2]],
    plane: &Frame,
    pieces: &[Piece],
    own: &mut PlainCx,
) -> Result<scx_make::Made<SweepFaces>, MakeError> {
    sweep_open(
        &chain(points),
        plane,
        &Path::new(pieces, doc().resolution()).unwrap(),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut own.cx(&doc()),
    )
}

/// The two pieces refused, and where they cross.
#[track_caller]
fn refused(points: &[[f64; 2]], plane: &Frame, pieces: &[Piece]) -> (usize, usize, Point3) {
    let e = swept(points, plane, pieces, &mut PlainCx::new()).unwrap_err();
    let MakeError::Refused(Refusal::TurnsBack { piece, beside, at }) = e else {
        panic!("{e:?}");
    };
    let said = e.to_string();
    let help = "give the arc a larger radius or move the chain nearer to the path";
    assert!(said.contains(help), "{said}");
    (piece, beside, at)
}

/// The sheet's area, its full check finding nothing and leaving nothing open.
#[track_caller]
fn sound(points: &[[f64; 2]], plane: &Frame, pieces: &[Piece]) -> f64 {
    let made = swept(points, plane, pieces, &mut PlainCx::new()).unwrap();
    let found = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert!(made.body.noted().is_empty(), "{:?}", made.body.noted());
    area_of(&made.body)
}

fn area_of(body: &Brep) -> f64 {
    area(
        body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What the line sweeps lies over `y = x + t`, `t` from 0 to 10, at each `x`; so a point where the
/// two pieces cross stands over it, between the chain's ends.
#[track_caller]
fn on_the_lines_walls(at: Point3, points: &[[f64; 2]]) {
    let along = at.x / FRAC_1_SQRT_2;
    let (first, last) = (points[0][0], points[2][0]);
    assert!((first..=last).contains(&along), "{at:?}");
    assert!((-1e-5..=10.0 + 1e-5).contains(&(at.y - at.x)), "{at:?}");
    let (a, b) = if along <= points[1][0] {
        (points[0], points[1])
    } else {
        (points[1], points[2])
    };
    let height = a[1] + (b[1] - a[1]) * (along - a[0]) / (b[0] - a[0]);
    assert!((at.z - height).abs() < 1e-5, "{at:?} for {height}");
}

/// The three chains of issue 3921. Two came out as sheets that run through themselves.
#[test]
fn a_leaning_chain_carried_back_into_the_line_before_is_refused() {
    for points in [PARTLY, PAST] {
        let (piece, beside, at) = refused(&points, &leaning(), &line_and_arc());
        assert_eq!((piece, beside), (1, 0));
        on_the_lines_walls(at, &points);
    }
    sound(&BEFORE, &leaning(), &line_and_arc());
}

/// What the refusal says to change helps the chain farthest out as well: the arc carries it back from
/// `radius / sqrt(2)` on, 18.4 for a radius of 26 with the chain's end at 18, and 7.07 for the radius
/// of 10 with the chain moved in to end at 5.
#[test]
fn a_larger_radius_or_a_chain_nearer_to_the_path_helps_as_the_refusal_says() {
    refused(&PAST, &leaning(), &line_and_arc());
    sound(&PAST, &leaning(), &line_and_arc_of(26.0));
    let nearer = PAST.map(|[x, y]| [x - 13.0, y]);
    sound(&nearer, &leaning(), &line_and_arc());
}

/// The same sheets drawn from the other end: the arc comes first, and the piece after it is asked. The
/// chain carried back whole sets the sign there, and the line that carries it the other way is refused
/// for that already.
#[test]
fn a_leaning_chain_carried_back_is_refused_from_the_paths_other_end_too() {
    let turn = |v: Vec3| {
        let s = FRAC_1_SQRT_2;
        Vec3::new(s * (v.x + v.y), s * (v.y - v.x), v.z)
    };
    let centre = p3(10.0, 10.0, 0.0);
    let start = centre + turn(p3(0.0, 10.0, 0.0) - centre);
    let first = leaning();
    let origin = centre + turn(Point3::new(0.0, 10.0, 0.0) - centre);
    let plane = Frame::new(origin, turn(first.z().as_vec()), turn(first.x().as_vec())).unwrap();
    let pieces = [
        Piece::Arc {
            centre,
            axis: UnitVec3::Z,
            start,
            angle: FRAC_PI_4,
        },
        Piece::Line {
            from: p3(0.0, 10.0, 0.0),
            to: Point3::ORIGIN,
        },
    ];
    let (piece, beside, at) = refused(&PARTLY, &plane, &pieces);
    assert_eq!((piece, beside), (0, 1));
    on_the_lines_walls(at, &PARTLY);
    let e = swept(&PAST, &plane, &pieces, &mut PlainCx::new()).unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Law(LawFault::Crossing { .. }))
        ),
        "{e:?}"
    );
    sound(&BEFORE, &plane, &pieces);
}

/// A corner further on sends the path to the runs cut and stitched at it: the arc is asked there
/// against the line before it as well. 14 along `y`, 12 about `(-12, 14, 0)` to the left by 1.6, and on
/// in a line turned back by 0.5; the chain leans by 1.15 and lies to the arc's inside.
#[test]
fn a_leaning_chain_carried_back_is_refused_on_a_path_with_a_corner() {
    let centre = p3(-12.0, 14.0, 0.0);
    let end = centre + Vec3::new(fmath::cos(1.6), fmath::sin(1.6), 0.0) * 12.0;
    let pieces = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: p3(0.0, 14.0, 0.0),
        },
        Piece::Arc {
            centre,
            axis: UnitVec3::Z,
            start: p3(0.0, 14.0, 0.0),
            angle: 1.6,
        },
        Piece::Line {
            from: end,
            to: end + Vec3::new(-fmath::sin(1.1), fmath::cos(1.1), 0.0) * 13.0,
        },
    ];
    let (sin, cos) = fmath::sin_cos(-1.15);
    let plane = Frame::new(
        Point3::ORIGIN,
        Vec3::new(sin, -cos, 0.0),
        Vec3::new(cos, sin, 0.0),
    )
    .unwrap();
    let past = [[-8.5, 0.0], [-9.9, 2.1], [-11.3, 0.5]];
    let (piece, beside, _) = refused(&past, &plane, &pieces);
    assert_eq!((piece, beside), (1, 0));
}

/// A single slope past the place where the arc turns it back: at each height the line and the arc
/// each sweep one curve, the arc's goes off to the right of the line's, and the two only meet at
/// the joint. It stays the sheet it was, as does the chain carried one way.
#[test]
fn a_leaning_chain_carried_back_clear_of_the_line_stays_as_it_was() {
    let slope = [[15.0, 0.0], [18.0, 1.0]];
    for (points, was) in [(&slope[..], SLOPE), (&BEFORE[..], ONE_WAY)] {
        let got = sound(points, &leaning(), &line_and_arc());
        assert_eq!(got.to_bits(), was.to_bits(), "{got:?}");
    }
}
/// The two areas as 0.8.0 made them, to the last bit.
const SLOPE: f64 = 47.524_916_200_403_17;
const ONE_WAY: f64 = 41.443_544_130_791_99;

/// Whether two walls cross is not decided: the sheet is built as before, and says what it owes. An arched
/// chain facing back along two quarter turns with a corner between, a sheet of `sweep_open` with its area
/// by hand: the walk from the first arc to the corner and the second arc's wall lie in one plane.
#[test]
fn a_leaning_chain_carried_back_undecided_is_built_and_owed() {
    let quarter = |y: f64, z: f64, start: Point3| Piece::Arc {
        centre: p3(0.0, y, z),
        axis: UnitVec3::X,
        start,
        angle: FRAC_PI_2,
    };
    let pieces = [
        quarter(-5.0, 0.0, Point3::ORIGIN),
        quarter(-10.0, 5.0, p3(0.0, -5.0, 5.0)),
    ];
    let at = Point2::new;
    let arched = Polycurve::new(
        vec![
            Segment::line(at(0.0, 0.0), at(0.0, 4.0)),
            Segment::arc(at(1.5, 4.0), at(0.0, 4.0), at(3.0, 4.0), Sense::Reversed),
        ],
        doc().resolution(),
    )
    .unwrap();
    let plane = Frame::new(Point3::ORIGIN, -Vec3::new(0.0, 0.1, 1.0), Vec3::X).unwrap();
    let mut own = PlainCx::new();
    let made = sweep_open(
        &arched,
        &plane,
        &Path::new(&pieces, doc().resolution()).unwrap(),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut own.cx(&doc()),
    )
    .unwrap();
    let owed = Owed::CrossingUndecided;
    assert_eq!(made.body.noted(), [Basis::Sampled { owed }]);
    let got = area_of(&made.body);
    assert!((got - UNDECIDED).abs() < 1e-6, "{got:?}");
}

/// Its area from the lengths the path carries each point, as `sweep_open` works it out.
const UNDECIDED: f64 = 107.801_238_188;

/// The budget spent before the walls are asked is no sheet: the budget's end is told.
#[test]
fn a_leaning_chain_carried_back_ends_with_its_budget() {
    let slope = [[15.0, 0.0], [18.0, 1.0]];
    let e = swept(
        &slope,
        &leaning(),
        &line_and_arc(),
        &mut PlainCx::with_budget(3),
    )
    .unwrap_err();
    assert!(
        matches!(e, MakeError::Unsupported(Unsupported::CrossingWork(_))),
        "{e:?}"
    );
}

/// Whatever the grant, the sweep ends as the budget's end or as the sheet it is without one, and a stop
/// ends it as a stop.
#[test]
fn a_leaning_chain_carried_back_is_the_same_sheet_on_any_budget_that_pays() {
    let slope = [[15.0, 0.0], [18.0, 1.0]];
    let on = |own: &mut PlainCx| swept(&slope, &leaning(), &line_and_arc(), own);
    let mut built = 0;
    for k in 0..40 {
        match on(&mut PlainCx::with_budget(1 << k)) {
            Ok(made) => {
                assert!(made.body.noted().is_empty(), "{:?}", made.body.noted());
                assert_eq!(area_of(&made.body).to_bits(), SLOPE.to_bits());
                built += 1;
            }
            Err(e) => {
                let spent = matches!(e, MakeError::Unsupported(Unsupported::CrossingWork(_)));
                assert!(spent && built == 0, "{k}: {e:?}");
            }
        }
    }
    assert!((1..40).contains(&built), "{built}");
    let (doc, stop) = (doc(), Stop::new());
    stop.set();
    let e = sweep_open(
        &chain(&slope),
        &leaning(),
        &Path::new(&line_and_arc(), doc.resolution()).unwrap(),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx_stopping(&doc, &stop),
    );
    assert!(matches!(e, Err(MakeError::Stopped(_))));
}

/// The work a sweep reports is the grant to do it again on: the sheet comes out sound on it, and the two
/// chains that cross are refused at the same place. One unit less is the budget's end, never another answer.
/// The first chain's two walls cost unlike amounts, so a share of what is left would starve one of them.
#[test]
fn a_leaning_chain_carried_back_takes_the_work_it_reports() {
    let two = [[15.0, 0.0], [16.5, 0.6], [18.0, 1.0]];
    for (points, crosses) in [(two, false), (PARTLY, true), (PAST, true)] {
        let on = |own: &mut PlainCx| {
            let made = swept(&points, &leaning(), &line_and_arc(), own);
            made.map(|m| (area_of(&m.body).to_bits(), m.body.noted().len()))
        };
        let mut own = PlainCx::new();
        let first = on(&mut own);
        match &first {
            Ok((_, owed)) => assert!(!crosses && *owed == 0),
            Err(MakeError::Refused(Refusal::TurnsBack { .. })) => assert!(crosses),
            Err(e) => panic!("{e:?}"),
        }
        let work = own.charged();
        for grant in [work, work + 1, 2 * work] {
            let mut again = PlainCx::with_budget(grant);
            assert_eq!(format!("{:?}", on(&mut again)), format!("{first:?}"));
            assert_eq!(again.charged(), work);
        }
        for grant in [work - 1, work / 2] {
            let e = on(&mut PlainCx::with_budget(grant)).unwrap_err();
            let spent = matches!(e, MakeError::Unsupported(Unsupported::CrossingWork(_)));
            assert!(spent, "{grant} of {work}: {e:?}");
        }
        let (doc, stop) = (doc(), Stop::new());
        stop.set();
        let e = sweep_open(
            &chain(&points),
            &leaning(),
            &Path::new(&line_and_arc(), doc.resolution()).unwrap(),
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx_stopping(&doc, &stop),
        );
        assert!(matches!(e, Err(MakeError::Stopped(_))));
    }
}

/// The answer is the shape's: with the chain drawn from its other end, its plane facing back, all of it
/// turned and 7 m off, the same two pieces are refused, at a place on the line's walls, and the sound sheet
/// keeps its area.
#[test]
fn a_leaning_chain_carried_back_is_told_alike_however_it_is_drawn() {
    let k = Vec3::new(1.0, 2.0, -0.5).normalized().unwrap();
    let off = Vec3::new(5000.0, -4000.0, 3000.0);
    let by = |angle: f64, v: Vec3| {
        let (s, c) = fmath::sin_cos(angle);
        let k = k.as_vec();
        v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
    };
    let turn = |v: Vec3| by(0.8, v);
    let moved = |p: Point3| Point3::ORIGIN + off + turn(p - Point3::ORIGIN);
    let home = |p: Point3| Point3::ORIGIN + by(-0.8, p - Point3::ORIGIN - off);
    let pieces = line_and_arc().map(|p| match p {
        Piece::Line { from, to } => Piece::Line {
            from: moved(from),
            to: moved(to),
        },
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => Piece::Arc {
            centre: moved(centre),
            axis: turn(axis.as_vec()).normalized().unwrap(),
            start: moved(start),
            angle,
        },
        p @ Piece::Helix { .. } => p,
    });
    let (z, x) = (leaning().z().as_vec(), leaning().x().as_vec());
    let there = Frame::new(moved(Point3::ORIGIN), turn(z), turn(x)).unwrap();
    // the plane turned over about its `y`: the chain's `x` runs the other way
    let over = |f: &Frame| Frame::new(f.origin(), -f.z().as_vec(), -f.x().as_vec()).unwrap();
    let slope = [[15.0, 0.0], [18.0, 1.0]];
    for (plane, pieces, stays) in [(leaning(), line_and_arc(), true), (there, pieces, false)] {
        for (back, faced) in [(false, false), (true, false), (false, true), (true, true)] {
            let drawn = |points: &[[f64; 2]]| {
                let side = if faced { -1.0 } else { 1.0 };
                let mut to: Vec<[f64; 2]> = points.iter().map(|p| [side * p[0], p[1]]).collect();
                if back {
                    to.reverse();
                }
                to
            };
            let plane = if faced { over(&plane) } else { plane };
            let (piece, beside, at) = refused(&drawn(&PARTLY), &plane, &pieces);
            assert_eq!((piece, beside), (1, 0));
            on_the_lines_walls(if stays { at } else { home(at) }, &PARTLY);
            let got = sound(&drawn(&slope), &plane, &pieces);
            assert!((got - SLOPE).abs() < 1e-7, "{got:?}");
        }
    }
}
