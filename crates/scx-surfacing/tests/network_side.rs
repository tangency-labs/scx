// Written for solidcorex. Apache-2.0.
//! Which side the sheet through a network of curves faces (#2640): the normal is `u x v`, with
//! `v` the way the first of the curves given as V is drawn and `u` the way the U curve it starts
//! on is drawn. The side is read from the body a thickening makes, never from the net: where a
//! sheet is flat, the volume of the solid's part above it; where it is curved, a point beside it.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, RegionId};
use scx_curve::{Circle, Curve, Line};
use scx_make::{EndOrder, PatchError, PatchRefusal, PatchSide};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_offset::{Join, Thicken, thicken};
use scx_surfacing::bridge::{BoundaryCurve, BridgeError, CurveSource, boundary_surface};
use scx_testkit::bodies::made;

/// How far each sheet is thickened to the side it faces.
const WALL: f64 = 2.0;

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn given(source: CurveSource) -> BoundaryCurve {
    BoundaryCurve {
        source,
        order: EndOrder::G0,
        strength: None,
    }
}

fn line(a: Point3, b: Point3) -> BoundaryCurve {
    given(CurveSource::Side(PatchSide::new(
        Curve::Line(Line::new(a, b - a).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )))
}

fn sheet(u: &[BoundaryCurve], v: &[BoundaryCurve]) -> Brep {
    boundary_surface(u, v, &mut PlainCx::new().cx(&doc()))
        .unwrap_or_else(|e| panic!("boundary surface: {e:?}"))
        .body
}

/// The block of `size` from its corner `at`.
fn block(at: Point3, size: [f64; 3]) -> Brep {
    let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
    made::block(&frame, size.map(Length::from_mm), &doc())
        .unwrap()
        .body
}

/// `sheet` thickened by [`WALL`] to the side it faces.
fn wall(sheet: &Brep) -> Brep {
    let how = Thicken::Both {
        out: Length::from_mm(WALL),
        inside: Length::ZERO,
    };
    thicken(sheet, how, Join::Extend, &mut PlainCx::new().cx(&doc()))
        .unwrap_or_else(|e| panic!("thicken: {e:?}"))
        .body
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The volume above and below `z = 0` of `sheet` thickened, for a sheet inside
/// `[0, 40] x [0, 40]` on `z = 0`.
fn above_and_below(sheet: &Brep) -> [f64; 2] {
    let solid = wall(sheet);
    [0.0, -10.0].map(|z| {
        let half = block(p(-1.0, -1.0, z), [42.0, 42.0, 10.0]);
        boolean(
            &solid,
            &half,
            BooleanOp::Intersect,
            &mut PlainCx::new().cx(&doc()),
        )
        .map_or_else(|e| panic!("intersect: {e:?}"), |d| volume_of(&d.body))
    })
}

/// Asserts that the flat `sheet` of area `area`, thickened, lies wholly on the side `up` of
/// `z = 0`.
#[track_caller]
fn flat_side(sheet: &Brep, area: f64, up: bool, what: &str) {
    let got = above_and_below(sheet);
    let want = if up {
        [WALL * area, 0.0]
    } else {
        [0.0, WALL * area]
    };
    assert!(
        got.iter()
            .zip(want)
            .all(|(g, w)| (g - w).abs() <= 1e-6 * area),
        "{what}: {got:?} above and below, not {want:?}"
    );
}

/// Whether `sheet`, thickened, is on the side `up` of its point `at`.
#[track_caller]
fn curved_side(sheet: &Brep, at: Point3, up: Vec3, what: &str) {
    let solid = wall(sheet);
    let inside = |q: Point3| {
        matches!(
            classify_point(&solid, q, &mut Budget::unlimited(), &Stop::new()).unwrap(),
            PointClass::In(r) if r != RegionId::OUTSIDE
        )
    };
    let got = [inside(at + up * 0.5), inside(at - up * 0.5)];
    assert_eq!(got, [true, false], "{what}: solid above, below");
}

/// The square's line `k` (0 to 3) of the square (5, 5) to (25, 25): `y = 5` and `y = 25` along
/// x, `x = 5` and `x = 25` along y; drawn back where `back`.
fn square(k: usize, back: bool) -> BoundaryCurve {
    let (a, b) = [
        (p(5.0, 5.0, 0.0), p(25.0, 5.0, 0.0)),
        (p(5.0, 25.0, 0.0), p(25.0, 25.0, 0.0)),
        (p(5.0, 5.0, 0.0), p(5.0, 25.0, 0.0)),
        (p(25.0, 5.0, 0.0), p(25.0, 25.0, 0.0)),
    ][k];
    if back { line(b, a) } else { line(a, b) }
}

/// Every way of drawing the four lines of a square, listed in both orders, with the two
/// directions exchanged too: 128 sheets. By hand, for U the lines along x: V's first line
/// runs up or down; it starts on `y = 5` going up and on `y = 25` going down; the normal is
/// that U line's direction times V's. Exchanged, the same with x and y exchanged, which
/// turns the product over.
#[test]
fn a_square_faces_the_way_its_lines_are_drawn() {
    for case in 0..128_u32 {
        let bit = |k: u32| case >> k & 1 == 1;
        let back = |k: usize| case >> k & 1 == 1;
        let order = |at: [usize; 2], turned: bool| if turned { [at[1], at[0]] } else { at };
        let (along_x, along_y) = (order([0, 1], bit(4)), order([2, 3], bit(5)));
        let (u, v) = if bit(6) {
            (along_y, along_x)
        } else {
            (along_x, along_y)
        };
        let curves = |ks: [usize; 2]| ks.map(|k| square(k, back(k)));
        let made = sheet(&curves(u), &curves(v));
        // V's first line, and the U line at its start: the lower of the two where it runs on.
        let first = v[0];
        let start = u[0].min(u[1]) + usize::from(back(first));
        let up = (back(first) == back(start)) != bit(6);
        flat_side(
            &made,
            400.0,
            up,
            &format!("U {u:?} V {v:?} drawn {case:07b}"),
        );
    }
}

/// The square drawn round from (5, 5), counter-clockwise, U its sides 1 and 3, V its sides 2
/// and 4 or 4 and 2: side 2 runs up from side 1, which runs right; side 4 runs down from side
/// 3, which runs left. Both face up.
#[test]
fn a_square_drawn_round_faces_up_in_either_order_of_the_list() {
    let c = [
        p(5.0, 5.0, 0.0),
        p(25.0, 5.0, 0.0),
        p(25.0, 25.0, 0.0),
        p(5.0, 25.0, 0.0),
    ];
    let side = |k: usize| line(c[k - 1], c[k % 4]);
    for v in [[2, 4], [4, 2]] {
        let made = sheet(&[side(1), side(3)], &v.map(side));
        flat_side(&made, 400.0, true, &format!("V {v:?}"));
    }
}

/// The height of the curved sheet over `(x, y)`: every curve of the grid has it.
fn height(x: f64, y: f64) -> f64 {
    0.01 * (x - 5.0) * (25.0 - x) + 0.005 * (y - 5.0) * (25.0 - y)
}

/// The curve of the curved sheet at `at` (its y along x, its x along y): a parabola as a net's
/// curve of degree 2.
fn arched(along_x: bool, at: f64, back: bool) -> BoundaryCurve {
    let on = |t: f64, z: f64| if along_x { [t, at, z] } else { [at, t, z] };
    let h = |t: f64| {
        if along_x {
            height(t, at)
        } else {
            height(at, t)
        }
    };
    // the middle control point that takes the curve over `t = 15` at its height there
    let top = 2.0 * h(15.0) - 0.5 * (h(5.0) + h(25.0));
    let mut net = vec![on(5.0, h(5.0)), on(15.0, top), on(25.0, h(25.0))];
    if back {
        net.reverse();
    }
    parabola(net)
}

/// The parabola of three control points.
fn parabola(net: Vec<[f64; 3]>) -> BoundaryCurve {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let curve = NurbsCurve::new(knots, net, None).unwrap();
    given(CurveSource::Side(PatchSide::new(
        Curve::Nurbs(std::sync::Arc::new(curve)),
        Extent1d::new(0.0, 1.0).unwrap(),
    )))
}

/// Three curves each way over an arched sheet, listed first, middle or last first and drawn on
/// or back: only V's first curve and the U curve it starts on count, the outer one at its
/// start, and the others' ways and places in the list do not.
#[test]
fn a_curved_net_of_three_each_way_faces_the_way_two_of_its_curves_are_drawn() {
    let at = [5.0, 15.0, 25.0];
    let middle = p(15.0, 15.0, height(15.0, 15.0));
    for (list, first) in [
        ([0, 1, 2], 0),
        ([2, 1, 0], 2),
        ([1, 2, 0], 1),
        ([2, 0, 1], 2),
    ] {
        for ways in 0..8_u32 {
            let [v_back, low_back, high_back] = [0, 1, 2].map(|k| ways >> k & 1 == 1);
            // The middle U curve and V's others run against V's first: they have no say.
            let us = list.map(|k| arched(true, at[k], [low_back, !v_back, high_back][k]));
            let vs = list.map(|k| arched(false, at[k], (k == first) == v_back));
            let u_back = if v_back { high_back } else { low_back };
            let up = if u_back == v_back { Vec3::Z } else { -Vec3::Z };
            let what = format!("listed {list:?}, drawn {ways:03b}");
            curved_side(&sheet(&us, &vs), middle, up, &what);
        }
    }
}

/// One curve `x = 15` across two lines along x: it runs up from `y = 5` or down from `y = 25`,
/// and the line it starts on, drawn on or back, gives `u`. With one curve in a direction the other
/// direction counts as U, so the sheet is the same given the other way round.
#[test]
fn one_curve_across_two_faces_the_way_it_and_the_line_it_starts_on_are_drawn() {
    for case in 0..16_u32 {
        let [low, high, down, turned] = [0, 1, 2, 3].map(|k| case >> k & 1 == 1);
        let mut us = [square(0, low), square(1, high)];
        if turned {
            us.reverse();
        }
        let (a, b) = (p(15.0, 5.0, 0.0), p(15.0, 25.0, 0.0));
        let across = if down { line(b, a) } else { line(a, b) };
        let up = down == if down { high } else { low };
        let across = [across];
        for (u, v) in [(&us[..], &across[..]), (&across[..], &us[..])] {
            let what = format!("case {case:04b}, {} as U", u.len());
            flat_side(&sheet(u, v), 400.0, up, &what);
        }
    }
}

/// The edge of `b` whose middle is `at`, and whether its curve runs towards `to`.
fn edge_at(b: &Brep, at: Point3, to: Vec3) -> (EdgeId, bool) {
    b.edges()
        .find_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let [s, t] = [interval.min(), interval.max()].map(|t| curve.point(t));
                (s.lerp(t, 0.5).distance(at) < 1e-9).then(|| (e.id(), (t - s).dot(to) > 0.0))
            }
            EdgeShape::Collapsed => None,
        })
        .unwrap_or_else(|| panic!("no edge through {at:?}"))
}

/// The four edges of a block's face at `z = 0` as the curves: an edge is drawn the way its
/// curve runs in the body. Thickened, the sheet lies on the side those two edges give, in every
/// order of the lists.
#[test]
fn edges_of_a_body_count_as_drawn_the_way_they_run() {
    let b = block(p(5.0, 5.0, 0.0), [20.0, 20.0, 10.0]);
    let rim = [
        (p(15.0, 5.0, 0.0), Vec3::X),
        (p(15.0, 25.0, 0.0), Vec3::X),
        (p(5.0, 15.0, 0.0), Vec3::Y),
        (p(25.0, 15.0, 0.0), Vec3::Y),
    ]
    .map(|(at, to)| edge_at(&b, at, to));
    let edge = |k: usize| {
        given(CurveSource::Edge {
            body: b.clone(),
            edge: rim[k].0,
        })
    };
    for u in [[0, 1], [1, 0]] {
        for v in [[2, 3], [3, 2]] {
            let on = rim[v[0]].1;
            let up = on == rim[usize::from(!on)].1;
            let made = sheet(&u.map(edge), &v.map(edge));
            flat_side(&made, 400.0, up, &format!("U {u:?} V {v:?}"));
        }
    }
}

/// Lines in one direction only are a loft: it runs from the first given to the next, and faces
/// the first one's way times that, as before.
#[test]
fn a_loft_faces_the_way_its_first_line_and_its_list_run() {
    for case in 0..8_u32 {
        let [low, high, turned] = [0, 1, 2].map(|k| case >> k & 1 == 1);
        let mut us = [square(0, low), square(1, high)];
        if turned {
            us.reverse();
        }
        let up = turned == if turned { high } else { low };
        flat_side(&sheet(&us, &[]), 400.0, up, &format!("case {case:03b}"));
    }
}

/// A triangle: the line from (5, 5) to (25, 5) and the apex (15, 25) as U, the two legs as V.
/// The apex runs no way, so the line gives `u` whichever end the first leg starts at.
#[test]
fn a_three_sided_sheet_faces_the_way_its_line_and_first_leg_are_drawn() {
    let (a, b, c) = (p(5.0, 5.0, 0.0), p(25.0, 5.0, 0.0), p(15.0, 25.0, 0.0));
    let drawn = |a: Point3, b: Point3, back: bool| if back { line(b, a) } else { line(a, b) };
    for case in 0..32_u32 {
        let [base, left, right, apex_first, right_first] =
            [0, 1, 2, 3, 4].map(|k| case >> k & 1 == 1);
        let mut us = [drawn(a, b, base), given(CurveSource::Point(c))];
        let mut vs = [drawn(a, c, left), drawn(b, c, right)];
        if apex_first {
            us.reverse();
        }
        if right_first {
            vs.reverse();
        }
        let up = base == if right_first { right } else { left };
        flat_side(&sheet(&us, &vs), 200.0, up, &format!("case {case:05b}"));
    }
}

/// Asserts the area of the flat `sheet` and that its normal at the middle of the face is `+z`
/// (`up`) or `-z`: for a sheet that closes to a point where its curves meet, which no thickening
/// here takes.
#[track_caller]
fn normal_side(sheet: &Brep, size: f64, up: bool, what: &str) {
    let got = area(
        sheet,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - size).abs() <= 1e-6 * size, "{what}: area {got}");
    let face = sheet.faces().next().unwrap();
    let uv = face.uv_box().unwrap();
    let (lo, hi) = (uv.min(), uv.max());
    let middle = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    let normal = face
        .surface()
        .normal(middle, [Approach::Above; 2])
        .unwrap()
        .as_vec();
    let want = if up { Vec3::Z } else { -Vec3::Z };
    assert!((normal - want).length() < 1e-9, "{what}: {normal:?}");
}

/// An arc or parabola from (5, 15) to (25, 15), below the line between them or above it, drawn
/// back where `back`: arcs meet tangent at the ends, parabolas at an angle.
fn bow(round: bool, above: bool, back: bool) -> BoundaryCurve {
    let up = if above { 1.0 } else { -1.0 };
    if !round {
        let mut net = vec![
            [5.0, 15.0, 0.0],
            [15.0, 15.0 + 16.0 * up, 0.0],
            [25.0, 15.0, 0.0],
        ];
        if back {
            net.reverse();
        }
        return parabola(net);
    }
    // about +z it runs from +x over +y: over the top drawn from the right, under it from the left
    let z = if above == back { Vec3::Z } else { -Vec3::Z };
    let x = if back { Vec3::X } else { -Vec3::X };
    let frame = Frame::new(p(15.0, 15.0, 0.0), z, x).unwrap();
    given(CurveSource::Side(PatchSide::new(
        Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap()),
        Extent1d::new(0.0, core::f64::consts::PI).unwrap(),
    )))
}

/// The area between the two bows of [`bow`]: a disc of radius 10, or twice two thirds of 20 x 8.
fn between(round: bool) -> f64 {
    if round {
        100.0 * core::f64::consts::PI
    } else {
        640.0 / 3.0
    }
}

/// Two curves between two points, the points given as the other direction, in every order and
/// with U and V exchanged. Drawn one each way they run round the sheet: it faces up where that is
/// counter-clockwise. Drawn the same way nothing in the drawing chooses a side, and the refusal
/// names the two curves; without the points they are a loft.
#[test]
fn two_points_and_two_curves_face_by_the_loop_or_are_refused() {
    let point = |x: f64| given(CurveSource::Point(p(x, 15.0, 0.0)));
    for case in 0..64_u32 {
        let [round, low, high, points_first, curves_turned, points_turned] =
            [0, 1, 2, 3, 4, 5].map(|k| case >> k & 1 == 1);
        let mut points = [point(5.0), point(25.0)];
        let mut curves = [bow(round, false, low), bow(round, true, high)];
        if points_turned {
            points.reverse();
        }
        if curves_turned {
            curves.reverse();
        }
        let (us, vs) = if points_first {
            (&points, &curves)
        } else {
            (&curves, &points)
        };
        let what = format!("case {case:06b}");
        if low == high {
            let e = boundary_surface(us, vs, &mut PlainCx::new().cx(&doc())).unwrap_err();
            let (a, b) = if points_first { (2, 3) } else { (0, 1) };
            assert_eq!(e, BridgeError::NoSide { a, b }, "{what}");
            // the loft of the two: the first one's way times the way to the second
            let up = curves_turned == low;
            normal_side(&sheet(&curves, &[]), between(round), up, &what);
        } else {
            normal_side(&sheet(us, vs), between(round), high, &what);
        }
    }
}

/// One point each way: the same two curves, one given as U and one as V, each beside the point at
/// its one end. The curves meet at an angle or tangent at the other end, and `u x v` is read
/// there: with the lower curve as U it is up where the two are drawn one each way.
#[test]
fn a_point_each_way_and_two_curves_face_the_way_the_curves_are_drawn() {
    for case in 0..128_u32 {
        let [round, low, high, right, exchanged, u_turned, v_turned] =
            [0, 1, 2, 3, 4, 5, 6].map(|k| case >> k & 1 == 1);
        let at = if right { 25.0 } else { 5.0 };
        let point = || given(CurveSource::Point(p(at, 15.0, 0.0)));
        let mut us = [point(), bow(round, exchanged, low)];
        let mut vs = [point(), bow(round, !exchanged, high)];
        if u_turned {
            us.reverse();
        }
        if v_turned {
            vs.reverse();
        }
        // at the true corner the lower curve heads out (1, 1) or back, the upper (1, -1) or back,
        // mirrored where that corner is on the left
        let up = (low != high) ^ exchanged ^ right;
        normal_side(
            &sheet(&us, &vs),
            between(round),
            up,
            &format!("case {case:07b}"),
        );
    }
}

/// A point at the origin and two parabolas past it from `(-h, 0)` to `(h, 0)`, one over it and
/// one under it, one of them and the point in each direction. Within the resolution (1e-5) both
/// ends of a parabola meet the point, so either could be the corner there, and the two choices
/// face opposite ways: refused, naming the two parabolas, in every order of the lists, drawn
/// either way, turned, mirrored and off the origin. Past it the curves miss the point.
#[test]
fn ends_too_close_to_tell_apart_are_refused_in_every_order() {
    let (s, c) = scx_num::fmath::sin_cos(0.7);
    let place = |k: u32, [x, y]: [f64; 2]| match k {
        0 => [x, y, 0.0],
        1 => [c * x - s * y, s * x + c * y, 0.0],
        2 => [-x, y, 0.0],
        _ => [30.0 + c * x, 40.0 + y, 50.0 + s * x],
    };
    for (h, near) in [(6e-6, true), (9e-6, true), (1.1e-5, false), (2e-5, false)] {
        for k in 0..4_u32 {
            let at = |q: [f64; 2]| place(k, q);
            let bow = |over: bool, back: bool| {
                let top = if over { 1.0 } else { -1.0 };
                let mut net = vec![at([-h, 0.0]), at([0.0, top]), at([h, 0.0])];
                if back {
                    net.reverse();
                }
                parabola(net)
            };
            let [x, y, z] = at([0.0, 0.0]);
            let point = || given(CurveSource::Point(p(x, y, z)));
            for case in 0..32_u32 {
                let [u_turned, v_turned, u_back, v_back, exchanged] =
                    [0, 1, 2, 3, 4].map(|bit| case >> bit & 1 == 1);
                let mut us = [point(), bow(!exchanged, u_back)];
                let mut vs = [point(), bow(exchanged, v_back)];
                if u_turned {
                    us.reverse();
                }
                if v_turned {
                    vs.reverse();
                }
                let what = format!("h {h}, place {k}, case {case:05b}");
                let e = boundary_surface(&us, &vs, &mut PlainCx::new().cx(&doc()))
                    .map(|_| ())
                    .expect_err(&what);
                if near {
                    let (a, b) = (usize::from(!u_turned), 2 + usize::from(!v_turned));
                    assert_eq!(e, BridgeError::NoSide { a, b }, "{what}");
                } else {
                    assert!(matches!(e, BridgeError::Miss { .. }), "{what}: {e:?}");
                }
            }
        }
    }
}

/// Four curves between the same two points: the first of V starts on both curves of U, so nothing
/// but the list could say which one it starts on. Refused in every order and drawing.
#[test]
fn four_curves_between_two_points_are_refused_in_every_order() {
    let bow = |top: f64, back: bool| {
        let mut net = vec![[5.0, 15.0, 0.0], [15.0, top, 0.0], [25.0, 15.0, 0.0]];
        if back {
            net.reverse();
        }
        parabola(net)
    };
    for case in 0..64_u32 {
        let [a, b, c, d, u_turned, v_turned] = [0, 1, 2, 3, 4, 5].map(|k| case >> k & 1 == 1);
        let mut us = [bow(0.0, a), bow(30.0, b)];
        let mut vs = [bow(10.0, c), bow(20.0, d)];
        if u_turned {
            us.reverse();
        }
        if v_turned {
            vs.reverse();
        }
        let e = boundary_surface(&us, &vs, &mut PlainCx::new().cx(&doc()))
            .map(|_| ())
            .expect_err("no side");
        assert_eq!(e, BridgeError::NoSide { a: 0, b: 2 }, "case {case:06b}");
    }
}

/// Four bows between two places, the second of U drawn `2 d` further along than the first. The
/// first of V runs from the one to the other, so its ends tell the two apart; both ends of the
/// second of V lie halfway, `d` from both. Within the zone (1e-5) it could run either way, so the
/// sheet is refused whichever of V is listed first, in every order, with U and V exchanged, drawn
/// either way, flat and in space. At `d` past the zone the second of V ends at neither: the four
/// close no loop, and as curves drawn on past their crossings they are none either, for two that
/// run between the same places cross twice.
#[test]
fn a_curve_with_its_ends_between_two_others_is_refused_in_every_order() {
    const ZONE: f64 = 1e-5;
    for (zones, meets) in [(0.0, true), (0.75, true), (1.5, false), (3.0, false)] {
        let d = zones * ZONE;
        for case in 0..256_u32 {
            let [
                u_turned,
                v_turned,
                exchanged,
                space,
                u0_back,
                u1_back,
                v0_back,
                v1_back,
            ] = [0, 1, 2, 3, 4, 5, 6, 7].map(|k| case >> k & 1 == 1);
            let bow = |[from, to]: [f64; 2], y: f64, z: f64, back: bool| {
                let z = if space { z } else { 0.0 };
                let mut net = vec![[2.0 + from, 7.0, 0.0], [11.0, y, z], [20.0 + to, 7.0, 0.0]];
                if back {
                    net.reverse();
                }
                parabola(net)
            };
            let mut us = [
                bow([0.0; 2], -6.0, 0.0, u0_back),
                bow([2.0 * d; 2], 19.0, 0.0, u1_back),
            ];
            let mut vs = [
                bow([0.0, 2.0 * d], 3.0, 1.5, v0_back),
                bow([d; 2], 12.0, -1.5, v1_back),
            ];
            if u_turned {
                us.reverse();
            }
            if v_turned {
                vs.reverse();
            }
            if exchanged {
                core::mem::swap(&mut us, &mut vs);
            }
            let what = format!("{zones} zones, case {case:08b}");
            let e = boundary_surface(&us, &vs, &mut PlainCx::new().cx(&doc()))
                .map(|_| ())
                .expect_err(&what);
            if meets {
                assert_eq!(e, BridgeError::NoSide { a: 0, b: 2 }, "{what}");
            } else {
                let named = matches!(
                    e,
                    BridgeError::Miss { .. }
                        | BridgeError::Patch(PatchError::Refused(PatchRefusal::Crossings {
                            count: 2,
                            ..
                        }))
                );
                assert!(named, "{what}: {e:?}");
            }
        }
    }
}

/// Two rings of radius 10 at z = 0 and 20 with one line or three across: a tube. Round the
/// rings times along the first line is out where the ring that line starts on runs
/// counter-clockwise and the line up, or both the other way.
#[test]
fn a_tube_faces_the_way_its_first_line_and_the_ring_it_starts_on_are_drawn() {
    let ring = |z: f64, back: bool| {
        let sense = if back {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        let frame = Frame::new(p(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        given(CurveSource::Side(PatchSide::new(
            Curve::Circle(Circle::new(frame, Length::from_mm(10.0), sense).unwrap()),
            Extent1d::new(0.0, core::f64::consts::TAU).unwrap(),
        )))
    };
    let across = |deg: f64, down: bool| {
        let (y, x) = scx_num::fmath::sin_cos(deg.to_radians());
        let at = |z: f64| p(10.0 * x, 10.0 * y, z);
        if down {
            line(at(20.0), at(0.0))
        } else {
            line(at(0.0), at(20.0))
        }
    };
    for case in 0..8_u32 {
        let [back, down, turned] = [0, 1, 2].map(|k| case >> k & 1 == 1);
        // The other ring is drawn against the one the first line starts on.
        let mut rings = [ring(0.0, back != down), ring(20.0, back == down)];
        if turned {
            rings.reverse();
        }
        for lines in [1_usize, 3] {
            // The lines after the first are drawn against it.
            let vs: Vec<BoundaryCurve> = [35.1, 155.1, 275.1]
                .into_iter()
                .take(lines)
                .enumerate()
                .map(|(k, deg)| across(deg, (k == 0) == down))
                .collect();
            let to = if back == down { Vec3::X } else { -Vec3::X };
            let what = format!("case {case:03b}, {lines} lines");
            curved_side(&sheet(&rings, &vs), p(10.0, 0.0, 10.0), to, &what);
        }
    }
}

/// A curve from `(10, y, 0)`, level there, to `(20, y, 5)`, `z = 5 t^2`; or the straight ramp.
fn rise(y: f64, level: bool, back: bool) -> BoundaryCurve {
    // the middle control point: level to x = 15, or the ramp's middle
    let middle = [15.0, y, if level { 0.0 } else { 2.5 }];
    let mut net = vec![[10.0, y, 0.0], middle, [20.0, y, 5.0]];
    if back {
        net.reverse();
    }
    parabola(net)
}

/// A network with one curve held tangent to the flat sheet beside it: the tangency stays with
/// that curve, and the sheet's side with the drawing, whichever end either is listed or drawn
/// from. Held at the other curve it would be refused, as the curves across meet that one at an
/// angle; so is a ramp among them, by its number in the list.
#[test]
fn a_held_curve_keeps_its_face_in_every_order() {
    let y_line = |x: f64, z: f64, back: bool| {
        let (a, b) = (p(x, 0.0, z), p(x, 6.0, z));
        if back { line(b, a) } else { line(a, b) }
    };
    let beside = sheet(&[y_line(0.0, 0.0, false), y_line(10.0, 0.0, false)], &[]);
    let (edge, on) = edge_at(&beside, p(10.0, 3.0, 0.0), Vec3::Y);
    let held = || BoundaryCurve {
        source: CurveSource::Edge {
            body: beside.clone(),
            edge,
        },
        order: EndOrder::G1,
        strength: None,
    };
    let build = |u: &[BoundaryCurve], v: &[BoundaryCurve]| {
        boundary_surface(u, v, &mut PlainCx::new().cx(&doc()))
    };
    for case in 0..16_u32 {
        let [far, back, held_last, y_last] = [0, 1, 2, 3].map(|k| case >> k & 1 == 1);
        let mut us = [held(), y_line(20.0, 5.0, far)];
        if held_last {
            us.reverse();
        }
        for at in [vec![0.0, 6.0], vec![0.0, 3.0, 6.0]] {
            let mut ys = at;
            if y_last {
                ys.reverse();
            }
            // The curves across after the first are drawn against it.
            let vs: Vec<BoundaryCurve> = ys
                .iter()
                .enumerate()
                .map(|(k, &y)| rise(y, true, (k == 0) == back))
                .collect();
            let what = format!("case {case:04b}, {} across", vs.len());
            let made = build(&us, &vs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            // U along y and V along x: y x x is down.
            let u_on = if back { !far } else { on };
            let up = u_on == back;
            // On the parabola at x = 15 the slope is 1/2.
            let normal = Vec3::new(-0.5, 0.0, 1.0) * (1.0 / 1.25_f64.sqrt());
            let to = if up { normal } else { -normal };
            curved_side(&made.body, p(15.0, 3.0, 1.25), to, &what);

            let mut ramped = vs;
            ramped[0] = rise(ys[0], false, back);
            assert_eq!(
                build(&us, &ramped).unwrap_err(),
                BridgeError::Patch(PatchError::Refused(PatchRefusal::CrossNotTangent {
                    curve: 2
                })),
                "{what}, the first across a ramp"
            );
        }
    }
}
