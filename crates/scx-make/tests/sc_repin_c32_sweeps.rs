// Written for solidcorex. Apache-2.0.
//! Bodies of solidcore's lofts, sweeps and turns of 12-24, asked of scx: grooves whose walls
//! cross, turned and typed to a few decimals (#37707, #38139), square ends between circles
//! (#38439), a connector where a space curve crosses itself (#38429), a coil whose turns overlap
//! (#38521), a bar turned about an axis a rounding beside its own (#38183) and a turn just short
//! of a whole one far out (#36792).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_curve::{Curve, Line};
use scx_make::loft::{
    Loft, LoftEnd, LoftError, LoftRefusal, LoftRules, OpenSection, Section, SectionPoint,
    SpaceSection, loft, loft_open_space_paired_points,
};
use scx_make::{
    MakeError, Motion, PatchSide, Screw, ScrewAxis, Turn, cylinder, revolve, screw, sweep_solid,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};

/// The body's volume, or what the full check finds in it.
fn judged(body: &Brep) -> Result<f64, String> {
    let doc = Document::default();
    let full = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    let got = volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    match full.list.first() {
        Some(first) => Err(format!("{first:?}, {got:?}")),
        None => Ok(got.unwrap().value),
    }
}

/// The outline through `corners`, turned by `degrees` in its plane at the height `z`, every
/// corner then rounded to `decimals` places.
fn outline(z: f64, corners: &[[f64; 2]], degrees: f64, decimals: Option<i32>) -> Section {
    let (sin, cos) = (
        fmath::sin(degrees.to_radians()),
        fmath::cos(degrees.to_radians()),
    );
    let typed = |v: f64| {
        decimals.map_or(v, |n| {
            let scale = fmath::powi(10.0, n);
            (v * scale).round() / scale
        })
    };
    let at = |[x, y]: [f64; 2]| Point2::new(typed(cos * x - sin * y), typed(sin * x + cos * y));
    let next = corners.iter().cycle().skip(1);
    let sides = corners.iter().zip(next);
    Section::new(
        level(z),
        sides.map(|(&a, &b)| Segment::line(at(a), at(b))).collect(),
    )
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn lofted(sections: &[Section], how: &Loft) -> Result<Brep, MakeError> {
    loft(sections, how, &mut PlainCx::new().cx(&Document::default())).map(|m| m.body)
}

/// The plate 60 by 30 with a V-groove 15 deep and 30 wide at its mouth, its flat floor `floor`
/// wide at the sections at 0, 30 and 60.
fn groove(floor: [f64; 3], degrees: f64, decimals: Option<i32>) -> Vec<Section> {
    let one = |(i, w): (usize, f64)| {
        let f = w / 2.0;
        let corners = [
            [-30.0, -15.0],
            [30.0, -15.0],
            [30.0, 15.0],
            [15.0, 15.0],
            [f, 0.0],
            [-f, 0.0],
            [-15.0, 15.0],
            [-30.0, 15.0],
        ];
        outline([0.0, 30.0, 60.0][i], &corners, degrees, decimals)
    };
    floor.into_iter().enumerate().map(one).collect()
}

/// The floor's width is the parabola through 10, 0.5 and 0.5, which dips to -0.69, and both sides
/// of the groove leave it upwards: they cross, whichever way the plate is turned, and also where
/// rounded corners leave the floor's direction a little different from section to section.
#[test]
fn a_groove_whose_sides_cross_is_refused_turned_and_typed() {
    let mut wrong = Vec::new();
    for degrees in [0.0, 17.0, 33.0, 90.0] {
        for decimals in [None, Some(2), Some(3), Some(4), Some(6)] {
            let made = lofted(
                &groove([10.0, 0.5, 0.5], degrees, decimals),
                &Loft::new(LoftRules::as_saved()),
            );
            if !matches!(
                made,
                Err(MakeError::Loft(LoftError::Refused(
                    LoftRefusal::WallsCross { .. }
                )))
            ) {
                wrong.push((degrees, decimals, made.map(|b| judged(&b))));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// The floor narrows through 10, 2.6 and 0.01: 9.62 t^2 - 19.61 t + 10 less a rounding, over 0 up
/// to t = 1. The section's area is 1575 - 7.5 w, and with the mean of w over the parabola (Simpson:
/// (10 + 4 x 2.6 + 0.01) / 6 where the sections stand evenly) the volume is 60 (1575 - 7.5 w).
#[test]
fn a_groove_narrowing_to_nearly_nothing_is_built() {
    let want = 60.0 * (1575.0 - 7.5 * (10.0 + 4.0 * 2.6 + 0.01) / 6.0);
    for (degrees, decimals) in [
        (0.0, Some(4)),
        (17.0, Some(4)),
        (33.0, Some(3)),
        (17.0, None),
    ] {
        let made = lofted(
            &groove([10.0, 2.6, 0.01], degrees, decimals),
            &Loft::new(LoftRules::as_saved()),
        )
        .unwrap();
        let got = judged(&made).unwrap();
        assert!(
            (got - want).abs() < 30.0,
            "{degrees} {decimals:?}: {got}, {want}"
        );
    }
}

/// A step whose edge turns round with its walls leaving to opposite sides is 6104 at every angle;
/// a square of side 20 turned 40 degrees from each section to the next never crosses itself. With
/// k = 1 - cos 40 its volume is 24000 (1 - 2 k^2 / 15).
#[test]
fn a_step_and_a_twisted_square_are_built_at_every_angle() {
    for degrees in [0.0, 17.0, 90.0] {
        let step = [(0.0, 8.0, 5.0), (30.0, 12.0, 7.0), (60.0, 8.0, 5.0)].map(|(z, w, h)| {
            let corners = [
                [0.0, 0.0],
                [10.0, 0.0],
                [10.0, h],
                [w, h],
                [w, 10.0],
                [0.0, 10.0],
            ];
            outline(z, &corners, degrees, None)
        });
        let got = judged(&lofted(&step, &Loft::new(LoftRules::as_saved())).unwrap()).unwrap();
        assert!((got - 6104.0).abs() < 1e-5, "{degrees}: {got}");
    }
    let square = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]];
    let twisted = [(0.0, -40.0), (30.0, 0.0), (60.0, 40.0)]
        .map(|(z, degrees)| outline(z, &square, degrees, None));
    let k = 1.0 - fmath::cos(40.0_f64.to_radians());
    let want = 24_000.0 * (1.0 - 2.0 * k * k / 15.0);
    let got = judged(&lofted(&twisted, &Loft::new(LoftRules::as_saved())).unwrap()).unwrap();
    assert!((got - want).abs() < 1e-4, "{got}, {want}");
}

/// Circles of radius 2 (z = 0) and 4.5 (z = 3) about one axis, both ends square. A point of the
/// one is sqrt(15.25) from its partner, all round, a middle control point of a quarter sqrt(21.5);
/// both ends leave at their mean `c` (`LoftEnd::Square`'s one length), so the wall is the meridian
/// r = 2 + 2.5 s, z = c (t - s) + 3 s with s = 3 t^2 - 2 t^3, turned about the axis: the volume
/// is pi times the integral of r^2 dz. Off one axis the wall is smooth all the same, which the
/// full check reads.
#[test]
fn square_ends_between_circles_leave_no_crease() {
    let circle = |x: f64, z: f64, r: f64| {
        let c = Segment::circle(Point2::new(x, 0.0), r, Sense::Forward);
        Section::new(level(z), vec![c])
    };
    let end = LoftEnd::Square {
        weight: 1.0,
        order: 1,
    };
    let how = Loft::new(LoftRules::as_saved()).with_ends(end, end);
    let c = 0.5 * (15.25_f64.sqrt() + 21.5_f64.sqrt());
    // r^2 dz/dt is of degree 8: Simpson's rule on 2000 steps is exact to rounding.
    let f = |t: f64| {
        let (s, ds) = (t * t * (3.0 - 2.0 * t), 6.0 * t * (1.0 - t));
        let r = 2.0 + 2.5 * s;
        r * r * (c * (1.0 - ds) + 3.0 * ds)
    };
    let mut sum = f(0.0) + f(1.0);
    for i in 1..2000 {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(f64::from(i) / 2000.0);
    }
    let want = PI * sum / 6000.0;
    let got = judged(&lofted(&[circle(0.0, 0.0, 2.0), circle(0.0, 3.0, 4.5)], &how).unwrap());
    assert!(
        (got.clone().unwrap() - want).abs() < 1e-7,
        "{got:?}, {want}"
    );
    let off = lofted(&[circle(0.0, 0.0, 2.0), circle(1.0, 3.0, 4.5)], &how).unwrap();
    judged(&off).unwrap();
}

/// The cubic of control points (24, -9), (-8, 13), (-8, -13), (24, 9) is at (6, 0) at a quarter
/// and at three quarters of its parameter. Each pairs with its own share of a line beside it, also
/// turned round, and the line's with the curve's.
#[test]
fn a_connector_where_a_curve_crosses_itself_pairs_on_its_own_pass() {
    let ring = |back: bool| {
        let mut points = vec![
            [24.0, -9.0, 0.0],
            [-8.0, 13.0, 0.0],
            [-8.0, -13.0, 0.0],
            [24.0, 9.0, 0.0],
        ];
        if back {
            points.reverse();
        }
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::new(knots, points, None).unwrap();
        PatchSide::new(Curve::Nurbs(c.into()), Extent1d::new(0.0, 1.0).unwrap())
    };
    let beside = |back: bool| {
        let (a, b) = (Point3::new(0.0, 0.0, 50.0), Point3::new(32.0, 0.0, 50.0));
        let (a, b) = if back { (b, a) } else { (a, b) };
        let line = Curve::Line(Line::new(a, b - a).unwrap());
        PatchSide::new(line, Extent1d::new(0.0, 1.0).unwrap())
    };
    let doc = Document::default();
    let mut wrong = Vec::new();
    for (ring_back, line_back) in [(false, false), (false, true), (true, false), (true, true)] {
        let both = [ring(ring_back), beside(line_back)]
            .map(|s| OpenSection::Space(SpaceSection::new(vec![s])));
        let pair = |section: usize, fraction: f64| {
            let at = SectionPoint {
                segment: 0,
                fraction,
            };
            loft_open_space_paired_points(&both, section, at, &mut PlainCx::new().cx(&doc))
                .map(|p| p.map(|p| p[1 - section].fraction))
        };
        for t in [0.25, 0.5, 0.75, 0.9] {
            let there = pair(0, t);
            let Ok(Some(u)) = there else {
                wrong.push(format!("{ring_back} {line_back} {t}: {there:?}"));
                continue;
            };
            let back = pair(1, u);
            let own = (u - t).abs().min((u - 1.0 + t).abs()) < 1e-6;
            if !own || !matches!(back, Ok(Some(b)) if (b - t).abs() < 1e-6) {
                wrong.push(format!("{ring_back} {line_back} {t}: {u}, back {back:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Two sections alike, 10 apart, each a zig-zag of three lines held as one curve and a line on from
/// its end, square to it. The corner between the two pairs with the corner, also far from the
/// origin, where the zig-zag's first line passes 0.14 from it going half way between the two
/// (review 1289J: a place 0.32 off was read as the same there).
#[test]
fn a_corner_far_out_pairs_with_the_corner() {
    let sides = |z: f64| {
        let third = 1.0 / 3.0;
        let knots = KnotVector::new(1, vec![0.0, 0.0, third, 2.0 * third, 1.0, 1.0]).unwrap();
        let points = [[1.0, 0.8], [-1.0, -1.2], [-1.0, 0.0], [0.0, 0.0]];
        let points = points.map(|[x, y]| [x, y, z]).to_vec();
        let zig = Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into());
        let up = Line::new(Point3::new(0.0, 0.0, z), Vec3::new(0.0, 3.0, 0.0)).unwrap();
        let side = |c: Curve| PatchSide::new(c, Extent1d::new(0.0, 1.0).unwrap());
        OpenSection::Space(SpaceSection::new(vec![side(zig), side(Curve::Line(up))]))
    };
    let doc = Document::default();
    let mut wrong = Vec::new();
    for h in [0.0, 32_768.0, -32_768.0] {
        let both = [sides(h - 10.0), sides(h)];
        for section in [0, 1] {
            let at = SectionPoint {
                segment: 0,
                fraction: 1.0,
            };
            let mut plain = PlainCx::new();
            let pair = loft_open_space_paired_points(&both, section, at, &mut plain.cx(&doc));
            let other = pair.unwrap().map(|p| p[1 - section]);
            // The corner is the zig-zag's end and the line's start.
            let corner = other.is_some_and(|p| {
                let end = if p.segment == 0 { 1.0 } else { 0.0 };
                (p.fraction - end).abs() < 1e-9
            });
            if !corner {
                wrong.push(format!("{h} from {section}: {other:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A section 1 wide and `h` high from radius 20, coiled `turns` turns at a pitch well under `h`.
/// Over a turn or more the copies at one angle are one rectangle h + (n - 1) p high, n averaging
/// the turns, so the union's volume is 41 pi (h + (turns - 1) p).
#[test]
fn turns_that_overlap_deeply_make_their_union() {
    let meridian = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let doc = Document::default();
    let mut wrong = Vec::new();
    for (h, pitch, turns) in [(10.0, 4.0, 1.0), (10.0, 4.99, 1.5), (10.0, 3.0, 2.0)] {
        let p = Point2::new;
        let corners = [p(20.0, 0.0), p(21.0, 0.0), p(21.0, h), p(20.0, h)];
        let next = corners.iter().cycle().skip(1);
        let sides = corners.iter().zip(next);
        let section = Region::new(
            sides.map(|(&a, &b)| Segment::line(a, b)).collect(),
            vec![],
            doc.resolution(),
        )
        .unwrap();
        let motion = Screw {
            pitch,
            turns,
            law: vec![],
        };
        let axis = ScrewAxis::of(&meridian);
        let made = screw(
            &section,
            &meridian,
            axis,
            &motion,
            &mut PlainCx::new().cx(&doc),
        );
        let want = 41.0 * PI * (h + (turns - 1.0) * pitch);
        let got = made.map(|m| judged(&m.body));
        if !matches!(&got, Ok(Ok(v)) if (v - want).abs() <= 1e-7 * want) {
            wrong.push(format!("{h} {pitch} {turns}: {got:?}, want {want}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A cylinder of radius 3 and length 8 lying across the turn's axis, 10 from it, its own axis a
/// rounding beside: it sweeps what it sweeps on the axis (`sc_repin_c30_sweep`'s volumes).
#[test]
fn a_cylinder_lying_a_rounding_beside_the_axis_is_turned() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for (degrees, want) in [
        (30.0_f64, 590.995_923_6),
        (90.0, 1_313.562_233_9),
        (200.0, 2_638.267_136_2),
    ] {
        for beside in [1e-10, -1e-10, 1e-9, 5e-9] {
            let frame = Frame::new(Point3::new(10.0, beside, 0.0), Vec3::X, Vec3::Y).unwrap();
            let mm = Length::from_mm;
            let tool = cylinder(&frame, mm(3.0), mm(8.0), &mut PlainCx::new().cx(&doc)).unwrap();
            for up in [1.0, -1.0] {
                let motion = Motion::Turn {
                    origin: Point3::ORIGIN,
                    axis: Vec3::new(0.0, 0.0, up),
                    angle: degrees.to_radians(),
                };
                let got = sweep_solid(&tool.body, &motion, &mut PlainCx::new().cx(&doc))
                    .map(|m| judged(&m.body));
                // (the far end moves out by no more than `beside`, over about 400)
                if !matches!(&got, Ok(Ok(v)) if (v - want).abs() < 1e-5) {
                    wrong.push(format!("{degrees} {beside} {up}: {got:?}, want {want}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A rectangle 10 by 20, 5 from the axis, turned by 359.999 degrees at the origin and far from it.
#[test]
fn a_turn_a_hair_short_of_whole_is_built_far_out() {
    let doc = Document::default();
    let p = Point2::new;
    let corners = [p(5.0, 0.0), p(15.0, 0.0), p(15.0, 20.0), p(5.0, 20.0)];
    let next = corners.iter().cycle().skip(1);
    let sides = corners.iter().zip(next);
    let section = Region::new(
        sides.map(|(&a, &b)| Segment::line(a, b)).collect(),
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let to = 359.999_f64.to_radians();
    for o in [[0.0; 3], [1000.0; 3], [100_000.0, -200_000.0, 50_000.0]] {
        let frame = Frame::new(Point3::from_array(o), -Vec3::Y, Vec3::X).unwrap();
        let turn = Turn::Partial { from: 0.0, to };
        let body = revolve(&section, &frame, turn, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{o:?}: {e:?}"))
            .body;
        let got = judged(&body).unwrap();
        let want = to * 10.0 * 200.0;
        assert!((got - want).abs() < 1e-6 * want, "{o:?}: {got}, {want}");
    }
}
