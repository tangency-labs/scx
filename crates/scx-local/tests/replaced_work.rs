// Written for solidcorex. Apache-2.0.
//! The work a replacement or a face move tells is the work it charges, and the first limit that is
//! enough: a unit less ends as spent, naming the limit given.
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common;

use common::{doc, mm, plain, with_cx};
use scx_base::error::ErrorKind;
use scx_bodyq::BodyqError;
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{PlainCx, Warning};
use scx_brep::{Brep, FaceId, FitCause, PcurveWriteError};
use scx_curve::CurveError;
use scx_local::{
    LocalCause, LocalDefect, LocalError, Motion, MoveUnsupported, move_faces, move_faces_unread,
    replace_faces,
};
use scx_make::{ExtrudeFaces, Made, Span};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Plane, Surface, SurfaceError};

use std::sync::Arc;

/// A block 20 x 20 x 20 with a bore of radius 3 up through (8, 8) and its edge at (20, 20) rounded by 5.
/// Its sides by segment: y = 0, x = 20, the round, y = 20, x = 0.
fn block() -> Made<ExtrudeFaces> {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 15.0)),
        Segment::arc(p(15.0, 15.0), p(20.0, 15.0), p(15.0, 20.0), Sense::Forward),
        Segment::line(p(15.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    let bore = vec![Segment::circle(p(8.0, 8.0), 3.0, Sense::Reversed)];
    let region = Region::new(outer, vec![bore], doc().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(20.0));
    with_cx(|cx| scx_make::extrude(&region, &plain(), span, cx)).unwrap()
}

/// A block 20 x 20 x 10 with a boss of radius 4 along x, 3 high, on its side x = 20 about (20, 10, 5), and
/// that side.
fn with_boss() -> (Brep, FaceId) {
    let along_x = Frame::new(Point3::new(20.0, 10.0, 5.0), Vec3::X, -Vec3::Z).unwrap();
    let boss = with_cx(|cx| scx_make::cylinder(&along_x, mm(4.0), mm(3.0), cx)).unwrap();
    let block = with_cx(|cx| scx_make::block(&plain(), [20.0, 20.0, 10.0].map(mm), cx)).unwrap();
    let b = with_cx(|cx| boolean(&block.body, &boss.body, BooleanOp::Union, cx));
    let b = b.unwrap().body;
    let on = |x: f64| (x - 20.0).abs() < 1e-3;
    let side = b.faces().find(|f| {
        let reach = f.bounding_box().unwrap();
        matches!(f.surface(), Surface::Plane(_)) && on(reach.min().x) && on(reach.max().x)
    });
    let side = side.unwrap().id();
    (b, side)
}

/// The plane through `at` along `x` and `y`.
fn flat(at: [f64; 3], x: Vec3, y: Vec3) -> Surface {
    let [a, b, c] = at;
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(a, b, c), x.cross(y), x).unwrap(),
    ))
}

/// What an edit made: its body written out, its warnings, and the work it told.
type Edit = (Vec<u8>, Vec<Warning>, u64);

/// An edit under a limit, with what it charged.
type Run<'a> = Box<dyn Fn(u64) -> (Result<Edit, LocalError>, u64) + 'a>;

fn replaced(b: &Brep, f: FaceId, to: Surface) -> Run<'_> {
    Box::new(move |limit| {
        let mut own = PlainCx::with_budget(limit);
        let made = replace_faces(b, &[(f, to.clone())], &mut own.cx(&doc()));
        let made = made.map(|d| {
            let body = scx_record::encode(&d.body).unwrap();
            (body, d.report.warnings, d.report.work)
        });
        (made, own.charged())
    })
}

fn moved(b: &Brep, f: FaceId, by: Motion) -> Run<'_> {
    Box::new(move |limit| {
        let mut own = PlainCx::with_budget(limit);
        let made = move_faces(b, &[f], by, &mut own.cx(&doc()));
        let made = made.map(|d| {
            let body = scx_record::encode(&d.body).unwrap();
            (body, d.report.warnings, d.report.work)
        });
        (made, own.charged())
    })
}

fn unread(b: &Brep, f: FaceId, by: Motion) -> Run<'_> {
    Box::new(move |limit| {
        let mut own = PlainCx::with_budget(limit);
        let made = move_faces_unread(b, &[f], by, &mut own.cx(&doc()));
        let made = made.map(|d| {
            let body = scx_record::encode(&d.body).unwrap();
            (body, d.report.warnings, d.report.work)
        });
        (made, own.charged())
    })
}

/// The biquadratic net over the square `[0, 20]^2`, 20 high at its rim and 22 in the middle of its points.
fn bulged() -> Surface {
    let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = (0..9_u8).map(|i| {
        let z = if i == 4 { 22.0 } else { 20.0 };
        [10.0 * f64::from(i / 3), 10.0 * f64::from(i % 3), z]
    });
    let net = Net::new(3, 3, points.collect()).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots(), knots(), net, None).unwrap(),
    ))
}

/// The limit a spent budget names; none where it names the edge or the face it ran out at.
fn named(e: &LocalError) -> Option<u64> {
    match e {
        LocalError::Defect(
            LocalDefect::Curve(CurveError::Exhausted(x))
            | LocalDefect::Surface(SurfaceError::Exhausted(x))
            | LocalDefect::Pcurves(PcurveWriteError::Fit {
                cause: FitCause::Exhausted(x),
                ..
            }),
        ) => Some(x.limit),
        LocalError::Defect(LocalDefect::Query(BodyqError::Exhausted { limit }))
        | LocalError::Boolean(BooleanError::Exhausted { limit }) => Some(*limit),
        LocalError::Unsupported(LocalCause::Move(
            MoveUnsupported::TangencyUndecided { .. } | MoveUnsupported::ClipBudget { .. },
        )) => None,
        other => panic!("{other:?}"),
    }
}

/// Planes, a bore, a face moved out, in and turned, one beside a round, one beside a boss that is leant past
/// the boss's end, and one that becomes a net: the work told is the work charged. On that limit the
/// edit is made as without one, and on each below it that is tried it is spent and names that limit.
#[test]
fn the_work_told_is_charged_and_the_first_limit_that_is_enough() {
    let (m, (bossed, side)) = (block(), with_boss());
    let [south, east, _, _, _] = m.faces.walls[0][..] else {
        panic!("five sides");
    };
    let (b, top, bore) = (&m.body, m.faces.end, m.faces.walls[1][0]);
    let axis = Frame::new(Point3::new(8.0, 8.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let wider = Surface::Cylinder(Cylinder::new(axis, mm(4.0), Sense::Forward).unwrap());
    let higher = flat([0.0, 0.0, 22.0], Vec3::X, Vec3::Y);
    let nearer = flat([19.0, 0.0, 0.0], Vec3::Y, Vec3::Z);
    let (sin, cos) = fmath::sin_cos(20f64.to_radians());
    let leant = flat([20.0, 0.0, 0.0], Vec3::Y, Vec3::new(sin, 0.0, cos));
    let by = |d: f64| Motion::Offset(mm(d));
    let turn = Motion::Rotate {
        point: Point3::new(0.0, 0.0, 20.0),
        axis: UnitVec3::Y,
        angle: 0.1,
    };
    let cases: [(&str, Run<'_>, u64); 12] = [
        ("top replaced", replaced(b, top, higher), 160),
        ("bore replaced", replaced(b, bore, wider), 208),
        ("top out", moved(b, top, by(2.0)), 1364),
        ("top in", moved(b, top, by(-2.0)), 1391),
        ("bore wider", moved(b, bore, by(-1.0)), 359),
        ("top turned", moved(b, top, turn), 1465),
        ("beside a round, replaced", replaced(b, east, nearer), 288),
        ("across from a round", moved(b, south, by(1.0)), 377),
        ("leant past a boss", replaced(&bossed, side, leant), 190),
        ("under a boss", moved(&bossed, side, by(1.0)), 632),
        ("to a net", replaced(b, top, bulged()), 64_101),
        ("top unread", unread(b, top, by(2.0)), 310),
    ];
    let mut wrong = Vec::new();
    for (name, run, want) in cases {
        let (free, charged) = run(u64::MAX);
        let free = free.unwrap();
        let work = free.2;
        if (work, charged) != (want, want) {
            wrong.push(format!(
                "{name}: told {work}, charged {charged}, {want} wanted"
            ));
        }
        let (made, charged) = run(work);
        if made.as_ref() != Ok(&free) || charged != work {
            wrong.push(format!("{name}: {charged} on {work}, {:?}", made.err()));
        }
        // Each of them, but of the net's one in so many.
        let step = if work < 5000 { 1 } else { work / 40 };
        let step = usize::try_from(step).unwrap();
        for limit in (0..work).step_by(step).chain([1, work - 1]) {
            let short = run(limit).0.unwrap_err();
            let limit_named = named(&short).is_none_or(|x| x == limit);
            if short.kind() != ErrorKind::Exhausted || !limit_named {
                wrong.push(format!("{name}, {limit} of {work}: {short:?}"));
            }
        }
    }
    let few: Vec<_> = wrong.iter().take(60).collect();
    assert!(wrong.is_empty(), "{} wrong: {few:#?}", wrong.len());
}
