// Written for solidcorex. Apache-2.0.
//! A spline face of more than 32 spans a side, whose offset's fit ends at the search's cap (issue
//! #4013), as the top of a block: moved with the floor a blind hole opens on, and shelled.
//! Such a move was refused as uncertified, and with a plain hole in a moved flat it was tried once
//! more with the hole filled, which met the same face and was refused too.
//!
//! The top is `z = 0.15 cos(pi x / 2) cos(pi y / 2)` read at the Greville points of 56 spans of degree
//! 5 each way, over `[8, 48]` of its `[0, 56]`. The sides stand on its crests, where the net is
//! symmetric and its normal lies in the side, so the offset by `d` over the same square holds
//! `d A - d^2 I(H) + d^3 I(K) / 3` more (`H`, `K` the mean and Gaussian curvature toward the move):
//! 1601.785136 for 1 either way, integrated over the net by 10 Gauss points a span each way in a
//! program apart from scx. The waves cancel over the square, so the block holds 9600.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Report, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace};
use scx_num::Proofs;
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_offset::{Join, Thicken, offset_faces, shell, thicken};
use scx_surface::{Plane, Surface};

use crate::thicken_spline::vol;

/// What the offset of the top by 1, out or in, holds over the square.
const MOVED: f64 = 1_601.785_136;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn wavy() -> NurbsSurface<3> {
    let (n, p) = (56_u32, 5);
    let mut knots = vec![0.0; p + 1];
    knots.extend((1..n).map(f64::from));
    knots.extend(vec![f64::from(n); p + 1]);
    let k = KnotVector::new(p, knots).unwrap();
    let count = k.point_count();
    let at: Vec<f64> = (0..count)
        .map(|i| k.knots()[i + 1..=i + p].iter().sum::<f64>() / 5.0)
        .collect();
    let c = |x: f64| scx_num::fmath::cos(FRAC_PI_2 * x);
    let points = at
        .iter()
        .flat_map(|&x| at.iter().map(move |&y| [x, y, 0.15 * c(x) * c(y)]))
        .collect();
    NurbsSurface::new(k.clone(), k, Net::new(count, count, points).unwrap(), None).unwrap()
}

/// The block under the wavy top, 40 x 40 and 6 deep.
fn block() -> Brep {
    let top = wavy();
    let plan = [(8.0, 8.0), (48.0, 8.0), (48.0, 48.0), (8.0, 48.0)];
    let low = plan.map(|(x, y)| Point3::new(x, y, -6.0));
    let up =
        plan.map(|(x, y)| Point3::from_array(top.point([x, y], [Approach::Above; 2]).unwrap()));
    let line = |a: Point3, b: Point3, ends: [usize; 2]| SplineEdge {
        curve: Curve::Line(Line::new(a, b - a).unwrap()),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
        ends,
        accuracy: None,
    };
    let next = |i: usize| (i + 1) % 4;
    let mut edges: Vec<SplineEdge> = (0..4)
        .map(|i| line(low[i], low[next(i)], [i, next(i)]))
        .chain((0..4).map(|i| line(low[i], up[i], [i, 4 + i])))
        .collect();
    let rim = [
        (ParamAxis::V, 8.0, [4, 5]),
        (ParamAxis::U, 48.0, [5, 6]),
        (ParamAxis::V, 48.0, [7, 6]),
        (ParamAxis::U, 8.0, [4, 7]),
    ];
    edges.extend(rim.map(|(axis, t, ends)| SplineEdge {
        curve: Curve::Nurbs(Arc::new(top.iso(axis, t).unwrap())),
        interval: Extent1d::new(8.0, 48.0).unwrap(),
        ends,
        accuracy: None,
    }));
    let (f, r) = (Sense::Forward, Sense::Reversed);
    let face = |surface: Surface, uses: [(usize, Sense); 4]| SplineFace {
        surface,
        front: f,
        loops: vec![uses.to_vec()],
        pcurves: Vec::new(),
    };
    let flat =
        |o: Point3, n: Vec3, x: Vec3| Surface::Plane(Plane::new(Frame::new(o, n, x).unwrap()));
    let faces = vec![
        face(
            flat(low[0], -Vec3::Z, Vec3::X),
            [(3, r), (2, r), (1, r), (0, r)],
        ),
        face(
            flat(low[0], -Vec3::Y, Vec3::X),
            [(0, f), (5, f), (8, r), (4, r)],
        ),
        face(
            flat(low[1], Vec3::X, Vec3::Y),
            [(1, f), (6, f), (9, r), (5, r)],
        ),
        face(
            flat(low[2], Vec3::Y, Vec3::X),
            [(2, f), (7, f), (10, f), (6, r)],
        ),
        face(
            flat(low[3], -Vec3::X, Vec3::Y),
            [(3, f), (4, f), (11, f), (7, r)],
        ),
        face(
            Surface::Nurbs(Arc::new(top)),
            [(8, f), (9, f), (10, r), (11, r)],
        ),
    ];
    let body = SplineBody {
        points: low.into_iter().chain(up).collect(),
        edges,
        collapsed: Vec::new(),
        faces,
        kind: BodyKind::Solid,
    };
    let made = with(|cx| scx_make::spline_body(&body, cx)).unwrap().body;
    near("the block", vol(&made), 9600.0, 1e-6);
    made
}

/// The block with a hole of radius 3, 3 deep, drilled up into its floor.
fn drilled() -> Brep {
    let foot = Frame::new(Point3::new(20.0, 25.0, -7.0), Vec3::Z, Vec3::X).unwrap();
    let drill = with(|cx| scx_make::cylinder(&foot, mm(3.0), mm(4.0), cx)).unwrap();
    let cut = with(|cx| boolean(&block(), &drill.body, BooleanOp::Subtract, cx)).unwrap();
    near(
        "the drilled block",
        vol(&cut.body),
        9600.0 - 27.0 * PI,
        1e-6,
    );
    cut.body
}

fn near(what: &str, got: f64, want: f64, tol: f64) {
    assert!((got - want).abs() <= tol, "{what}: {got} vs {want}");
}

/// The wavy top of `b` and its flat floor.
fn top_and_floor(b: &Brep) -> [FaceId; 2] {
    let one = |is: &dyn Fn(&Surface) -> bool| b.faces().find(|f| is(f.surface())).unwrap().id();
    [
        one(&|s| matches!(s, Surface::Nurbs(_))),
        one(&|s| {
            matches!(s, Surface::Plane(p) if p.frame().z().as_vec().z < -0.9
                && (p.frame().origin().z + 6.0).abs() < 1e-9)
        }),
    ]
}

/// The moved top is within a ten-thousandth of the distance of the exact offset, over about 1600:
/// the volume is held closer than that allows. The body is a solid by the full check.
fn holds(what: &str, b: &Brep, want: f64) {
    near(what, vol(b), want, 5e-3);
    let checked = with(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(checked.class, Class::Solid, "{what}: {:?}", checked.list);
}

/// `report` says how far `face` may be off, past the body's aim and at most `most`, and `b` owes
/// the retry.
fn says<C>(what: &str, (b, report): (&Brep, &Report<C>), face: FaceId, most: f64) {
    let raised = &report.raised;
    let r = raised
        .iter()
        .find(|r| r.entity == Entity::Face(face))
        .unwrap_or_else(|| panic!("{what}: {raised:?}"));
    let off = r.after.length().mm();
    assert!(
        off > r.before.length().mm() && off <= most,
        "{what}: {off:e}"
    );
    assert!(
        b.noted().iter().any(|n| n.owes() == Some(Owed::PinRetry)),
        "{what}: {:?}",
        report.warnings
    );
}

/// The top moved out by 1, with the floor its blind hole opens on. One move, since proving the
/// fit takes most of a minute; moved in by 1, and with the picks the other way round, the volumes
/// were as right when this was written.
#[test]
fn a_face_of_many_spans_moves_with_a_hole_in_the_floor() {
    let b = drilled();
    let [top, floor] = top_and_floor(&b);
    let asks = [(top, mm(1.0)), (floor, mm(1.0))];
    let made = with(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
    let grown = 9600.0 + MOVED + 1600.0 - 9.0 * PI * 4.0;
    holds("the top and the floor", &made.body, grown);
    assert_eq!(made.body.faces().len(), 8);
    says("the top", (&made.body, &made.report), top, 1e-4);
}

/// The plain block shelled 0.5 thick, its floor open, the wall outside and inside. The other skin's
/// height, found by Newton's method at 5 Gauss points in each half span in a program apart from
/// scx, integrates to a shell of 1327.472196 outside, over 41 x 41, and 1235.313615 inside, over
/// 39 x 39.
#[test]
fn a_block_under_a_face_of_many_spans_is_shelled() {
    let b = block();
    let [top, floor] = top_and_floor(&b);
    for (d, want) in [(0.5, 1_327.472_196), (-0.5, 1_235.313_615)] {
        let what = format!("shell {d}");
        let made = with(|cx| shell(&b, &[floor], mm(d), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        holds(&what, &made.body, want);
        says(&what, (&made.body, &made.report), top, 0.5e-4);
    }
}

/// Issue #2654: a dome 14 high over a circle of radius 40 in a square sheet of 48 spans each way,
/// `14 (1 - r^2 / 1600)^2` with a ripple of 0.003 on its control points, as a filled opening's net has
/// one of its own: thickened by 2 to either side. Its offset's fit ends at the cap 5.8e-6 and 8.0e-6
/// off, past the body's 5e-6, and was refused. The volumes are the Steiner integral over the net, 5
/// Gauss points a span each way, in a program apart from scx.
#[test]
fn a_dome_of_many_spans_is_thickened_to_either_side() {
    let (n, p, r) = (48_u32, 5, 40.0);
    let side = 1.02 * r;
    let step = 2.0 * side / f64::from(n);
    let mut knots = vec![-side; p + 1];
    knots.extend((1..n).map(|i| -side + 2.0 * side * f64::from(i) / f64::from(n)));
    knots.extend(vec![side; p + 1]);
    let k = KnotVector::new(p, knots).unwrap();
    let count = k.point_count();
    let at: Vec<f64> = (0..count)
        .map(|i| k.knots()[i + 1..=i + p].iter().sum::<f64>() / 5.0)
        .collect();
    let wave = |x: f64| scx_num::fmath::cos(FRAC_PI_2 * x / step);
    let height = &|x: f64, y: f64| {
        let q = 1.0 - (x * x + y * y) / (r * r);
        if q <= 0.0 {
            0.0
        } else {
            14.0 * q * q + 0.003 * wave(x) * wave(y)
        }
    };
    let points = at
        .iter()
        .flat_map(|&x| at.iter().map(move |&y| [x, y, height(x, y)]))
        .collect();
    let net = Net::new(count, count, points).unwrap();
    let dome = NurbsSurface::new(k.clone(), k, net, None).unwrap();
    let sheet = with(|cx| scx_make::nurbs_sheet(dome, None, cx))
        .unwrap()
        .body;
    for (how, want) in [
        (Thicken::Out(mm(2.0)), 14_097.120_359),
        (Thicken::In(mm(2.0)), 14_077.206_370),
    ] {
        let what = format!("{how:?}");
        let made = with(|cx| thicken(&sheet, how, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        holds(&what, &made.body, want);
        let owes =
            |k: &WarningKind| matches!(k, WarningKind::Sampled { owed } if *owed == Owed::PinRetry);
        assert!(
            made.report.warnings.iter().any(|w| owes(&w.kind)),
            "{what}: {:?}",
            made.report.warnings
        );
        let [raised] = made.report.raised.as_slice() else {
            panic!("{what}: {:?}", made.report.raised)
        };
        assert!(raised.after.length().mm() <= 2e-4, "{what}: {raised:?}");
    }
}
