// Written for solidcorex. Apache-2.0.
//! Turned and lofted shapes reported against another kernel, built here from their sizes.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::Scratch;
use scx_check::Class;
use scx_curve::{Circle, Curve};
use scx_make::loft::{
    Loft, LoftEnd, LoftRules, Section, loft, loft_centerline, loft_rails, loft_sheet_with_ends,
    loft_to_point,
};
use scx_make::{PatchSide, Path, Piece, RailFit, Turn, revolve_sheet};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{asin, atan2, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, Param, interpolate, parameters};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_planar::spline::{Closure, fit_beziers};
use scx_surface::Surface;

use crate::issue_kit::{
    BOTH, Kit, Wrong, X, Y, Z, area_at, circle, frame, misses, mm, p, polygon, short, volume, world,
};

/// The plane of a meridian, `x` the distance from the world's z axis and `y` the height.
fn meridian() -> Frame {
    frame([0.0; 3], [0.0, -1.0, 0.0], X)
}

/// A region with a side on the axis turned to a sheet (#29): the side sweeps nothing, and the
/// cone and the two discs are left.
#[test]
fn a_sheet_turned_from_a_region_drops_the_side_on_the_axis() {
    let want = PI * (30.0 + 20.0) * 1700f64.sqrt() + PI * 900.0 + PI * 400.0;
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let r = k.region(polygon(&[
            [0.0, 0.0],
            [30.0, 0.0],
            [20.0, 40.0],
            [0.0, 40.0],
        ]));
        let b: Brep = k.cx(|cx| revolve_sheet(&r, &meridian(), Turn::Full, cx).unwrap().body);
        let got = scx_mass::area(
            &b,
            RelAccuracy::new(1e-11).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        if misses(got, want, 1e-7) {
            wrong.say("sheet", k, format!("area {got}, not {want}"));
        }
        let cones = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cone(_)))
            .count();
        if (b.faces().count(), cones) != (3, 1) {
            wrong.say(
                "sheet",
                k,
                format!("{} faces, {cones} cones", b.faces().count()),
            );
        }
        if let Some(e) = k.unsound(&b, Class::Sheet) {
            wrong.say("sheet", k, e);
        }
    }
    wrong.done();
}

/// A profile turned about an axis 4.4e-6 off its own straight side, and a quadrant cut out of
/// it (#53): three quarters of the solid on the axis, to what the shift can change.
#[test]
fn a_quadrant_is_cut_from_a_solid_turned_a_hair_off_its_axis() {
    let whole = 2.0 * PI * (17.0 * 17.0 / 2.0 + 7.0 * 17.0 * 17.0 / 3.0);
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for d in [0.0, 4.4e-6, -4.4e-6] {
            let b = k.turned(
                &meridian(),
                polygon(&[[d, 0.0], [17.0 + d, 0.0], [17.0 + d, 8.0], [d, 1.0]]),
            );
            let what = format!("axis {d} off");
            let r = k.join(
                &b,
                &k.block([0.0, 0.0, -1.0], [40.0, 40.0, 20.0]),
                BooleanOp::Subtract,
            );
            wrong.solid((&what, k), r, (0.75 * whole, 0.01), None);
        }
    }
    wrong.done();
}

/// Two squares that share an edge, lofted (#75): the closed wedge.
#[test]
fn a_loft_of_two_squares_with_an_edge_in_common_is_the_wedge() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let a = polygon(&[[0.0, 0.0], [0.0, -10.0], [10.0, -10.0], [10.0, 0.0]]);
        let b = polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
        let sections = [
            Section::new(frame([0.0; 3], Y, Z), a),
            Section::new(frame([0.0; 3], X, Y), b),
        ];
        let r = k.cx(|cx| {
            loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
                .map(|m| m.body)
                .map_err(|e| short(&e))
        });
        if let Some(b) = wrong.solid(("wedge", k), r, (500.0, 1e-9), Some(5))
            && !b.faces().all(|f| matches!(f.surface(), Surface::Plane(_)))
        {
            wrong.say("wedge", k, "a face that is no plane");
        }
    }
    wrong.done();
}

/// A spindle (an arc of radius 85 turned about its own chord of 72) cut along the rim of a
/// pocket, its two tips on the pocket's corners (#99). A quarter of it holds material.
#[test]
fn a_spindle_is_cut_with_its_tips_on_a_pockets_corners() {
    // pi times the integral of (sqrt(85^2 - x^2) - 77)^2 over the chord
    let (r, h, c) = (85.0f64, 36.0f64, 77.0f64);
    let root = h * c + r * r * asin(h / r);
    let spindle = PI * (2.0 * h * r * r - 2.0 * h * h * h / 3.0 - 2.0 * c * root + 2.0 * h * c * c);
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let tray = k.cut(
            &k.block([-50.0, -59.0, 0.0], [100.0, 130.0, 20.0]),
            &k.block([-36.0, -45.0, 10.0], [72.0, 102.0, 20.0]),
        );
        let q = k.turned(
            &frame([0.0, -45.0, 20.0], Z, [0.0, -1.0, 0.0]),
            vec![
                Segment::arc(p(-c, 0.0), p(0.0, -h), p(0.0, h), Sense::Forward),
                Segment::line(p(0.0, h), p(0.0, -h)),
            ],
        );
        if misses(volume(&q), spindle, 1e-6) {
            wrong.say("spindle", k, format!("{}, not {spindle}", volume(&q)));
        }
        let r = k.join(&tray, &q, BooleanOp::Subtract);
        wrong.solid(("cut", k), r, (186560.0 - spindle / 4.0, 1e-5), None);
    }
    wrong.done();
}

/// A sheet lofted from a plane arc, square to the arc's plane, to a plane spline (#9): along the
/// arc its normal lies in the arc's plane.
#[test]
fn a_sheet_lofted_from_an_arc_to_a_spline_leaves_the_arc_square() {
    // the arc on z = 50 through (0, 3), (20, 11) and (40, 4)
    let [a, m, b] = [[0.0, 3.0], [20.0, 11.0], [40.0, 4.0]].map(|[x, y]| Point3::new(x, y, 50.0));
    let (u, v) = (m - a, b - a);
    let n = u.cross(v);
    let c = a + (n.cross(u) * v.dot(v) + v.cross(n) * u.dot(u)) * (0.5 / n.dot(n));
    let f = Frame::new(c, n, a - c).unwrap();
    let turn = atan2((b - c).dot(f.y().as_vec()), (b - c).dot(f.x().as_vec()));
    let circle = Circle::new(f, mm((a - c).length()), Sense::Forward).unwrap();
    let arc = PatchSide::new(Curve::Circle(circle), Extent1d::new(0.0, turn).unwrap());
    let points = [
        [0.0, 0.0, 0.0],
        [15.0, 8.0, 0.0],
        [30.0, -4.0, 0.0],
        [40.0, 5.0, 0.0],
    ];
    let t = parameters(&points, Param::ChordLength).unwrap();
    let spline = interpolate(&points, &t, 3, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap();
    let over = spline.domain();
    let spline = PatchSide::new(Curve::Nurbs(spline.into()), over);
    let square = LoftEnd::Square {
        weight: 1.0,
        order: 1,
    };
    for k in BOTH.map(Kit) {
        let sections = [vec![arc.clone()], vec![spline.clone()]];
        let b = k.cx(|cx| {
            loft_sheet_with_ends(&sections, [square, LoftEnd::Free], cx)
                .unwrap()
                .body
        });
        assert_eq!(k.unsound(&b, Class::Sheet), None);
        let on = |q: [f64; 3]| {
            let _ = crate::issue_kit::edge_at(&b, q);
        };
        on([20.0, 11.0, 50.0]);
        on([15.0, 8.0, 0.0]);
        on([30.0, -4.0, 0.0]);
        let face = b.faces().next().unwrap();
        let Surface::Nurbs(s) = face.surface() else {
            panic!("no net")
        };
        let (lo, hi) = (s.domain().min(), s.domain().max());
        for i in 0..=20 {
            let u = lo.x + (hi.x - lo.x) * f64::from(i) / 20.0;
            let n = face
                .surface()
                .normal(Point2::new(u, lo.y), [Approach::Below; 2])
                .unwrap();
            assert!(n.as_vec().z.abs() < 1e-9, "at {u}: {n:?}");
        }
    }
}

/// A slot lofted to a circle along the straight line between their middles (#74): the same
/// solid as without that line, its ends the slot and the circle.
#[test]
fn a_slot_lofted_to_a_circle_along_a_straight_centerline_is_the_plain_loft() {
    let f = Sense::Forward;
    let slot = vec![
        Segment::line(p(-2.0, -1.0), p(2.0, -1.0)),
        Segment::arc(p(2.0, 0.0), p(2.0, -1.0), p(2.0, 1.0), f),
        Segment::line(p(2.0, 1.0), p(-2.0, 1.0)),
        Segment::arc(p(-2.0, 0.0), p(-2.0, 1.0), p(-2.0, -1.0), f),
    ];
    let sections = [
        Section::new(world(), slot),
        Section::new(
            frame([0.0, 0.0, 10.0], Z, X),
            vec![Segment::circle(p(0.0, 0.0), 1.0, f)],
        ),
    ];
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let plain = k.cx(|cx| {
            loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
                .unwrap()
                .body
        });
        let along = k.cx(|cx| {
            let line = Piece::Line {
                from: Point3::ORIGIN,
                to: Point3::new(0.0, 0.0, 10.0),
            };
            let path = Path::new(&[line], cx.doc.resolution()).unwrap();
            loft_centerline(&sections, path, cx)
                .map(|m| m.body)
                .map_err(|e| short(&e))
        });
        // the volume the issue has for the loft without the line
        wrong.solid(("plain", k), Ok(plain.clone()), (66.616, 5e-4), None);
        let want = (volume(&plain), 1e-9);
        let along = wrong.solid(("along", k), along, want, Some(plain.faces().count()));
        for (z, want) in [(0.0, 8.0 + PI), (10.0, PI)] {
            let Some(b) = &along else { continue };
            let got = area_at(b, [0.0, 0.0, z]);
            if misses(got, want, 1e-8) {
                wrong.say(&format!("end at {z}"), k, format!("area {got}, not {want}"));
            }
        }
    }
    wrong.done();
}

/// Teeth lofted to a point, all cut from a cone's ring at once (#61). Each takes the profile's
/// area within the ring's edge, drawn in to the point.
#[test]
fn a_ring_of_teeth_lofted_to_a_point_is_cut_from_a_cone() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for (n, area) in [(8, 38.8706), (16, 19.0530), (32, 9.4786)] {
            ring_of_teeth(&mut wrong, k, n, area);
        }
    }
    wrong.done();
}

/// `n` teeth cut at once; `area` is the profile's within the ring's edge.
fn ring_of_teeth(wrong: &mut Wrong, k: Kit, n: u32, area: f64) {
    let pitch = 2.0 * PI / f64::from(n);
    let at = |r: f64, a: f64| p(r * cos(a * pitch), r * sin(a * pitch));
    let flank = |s: f64| {
        [(22.0, 0.18), (24.3, 0.20), (26.7, 0.28), (29.0, 0.40)].map(|(r, a)| at(r, s * a))
    };
    // drawn from below, so that the point lies ahead: the two flanks change sides
    let ([a, b, c, d], [e, f, g, h]) = (flank(-1.0), flank(1.0));
    let tooth = vec![
        Segment::cubic(a, b, c, d),
        Segment::line(d, h),
        Segment::cubic(h, g, f, e),
        Segment::line(e, a),
    ];
    let blank = k.turned(
        &meridian(),
        polygon(&[[0.0, 30.0], [18.0, 30.0], [24.0, 40.0], [0.0, 40.0]]),
    );
    let r = k.cx(|cx| {
        let teeth: Vec<Brep> = (0..n)
            .map(|i| {
                let t = f64::from(i) * pitch;
                let x = Vec3::new(cos(t), sin(t), 0.0);
                let plane = Frame::new(Point3::new(0.0, 0.0, 44.0), -Vec3::Z, x).unwrap();
                let section = Section::new(plane, tooth.clone());
                loft_to_point(&[section], Point3::ORIGIN, LoftEnd::Free, cx)
                    .unwrap()
                    .body
            })
            .collect();
        let all: Vec<&Brep> = teeth.iter().collect();
        let (tool, _) = scx_brep::compound(&all, cx.doc).unwrap();
        boolean(&blank, &tool, BooleanOp::Subtract, cx)
            .map(|d| d.body)
            .map_err(|e| short(&e))
    });
    let start = 10.0 / 3.0 * PI * (324.0 + 432.0 + 576.0);
    let want = start - f64::from(n) * area * 37000.0 / (3.0 * 1936.0);
    // the area is given to four digits
    let by = f64::from(n) * 5e-5 * 37000.0 / (3.0 * 1936.0) + 1e-3;
    wrong.solid((&format!("{n} teeth"), k), r, (want, by), None);
}

/// A closed outline of eight Beziers with a corner at (500, 0), and a shallow round pocket that
/// passes 0.00002 from that corner (#69), or a little more. The outline's area is Green's
/// integral of the control points in whole fractions, what the pocket takes is the issue's.
#[test]
fn a_pocket_is_cut_a_hair_from_a_spline_outlines_corner() {
    let c = [
        [500.0, 0.0],
        [462.7794889, 34.96334406],
        [422.593699, 60.30711524],
        [379.0, 75.7],
        [263.1594932, 116.6031491],
        [123.2553389, 87.24191724],
        [0.0, 90.0],
        [-123.2553389, 92.75808276],
        [-229.8618622, 127.6354802],
        [-379.0, 75.7],
        [-435.1244358, 56.15537132],
        [-497.272226, 24.31624758],
        [-500.0, 0.0],
        [-503.5009968, -31.20900292],
        [-409.1207586, -50.02574383],
        [-329.0, -65.7],
        [-183.8062266, -94.10467861],
        [-85.44087844, -112.1893724],
        [0.0, -110.0],
        [85.44087844, -107.8106276],
        [157.9572872, -85.34718888],
        [329.0, -65.7],
        [423.384708, -54.85829763],
        [547.771147, -44.8741568],
        [500.0, 0.0],
    ];
    let c = c.map(|[x, y]| p(x, y));
    let mut outline = Vec::new();
    for i in 0..8 {
        let at = |j: usize| c[3 * i + j];
        outline.push(Segment::cubic(at(0), at(1), at(2), at(3)));
    }
    let start = 159_748.081_307_376_18;
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let plate = k.prism(&world(), outline.clone(), 1.0);
        wrong.solid(("plate", k), Ok(plate.clone()), (start, 1e-6), None);
        // what the pocket takes: the issue's volumes less its plate's
        for (x, taken) in [(499.75998, 0.08132414), (499.75898, 0.08144367)] {
            let pocket = k.rod(&frame([x, 0.0, 0.0], Z, X), 0.24, 0.5);
            let r = k.join(&plate, &pocket, BooleanOp::Subtract);
            let what = format!("pocket at {x}");
            wrong.solid((&what, k), r, (start - taken, 1e-6), Some(12));
        }
    }
    wrong.done();
}

/// A circle, a slot and a circle lofted along one rail or along it and its mirror image (#302).
/// Stretched towards the rails the loft stays as far out along y as without them; scaled
/// evenly it grows along y as it does along x. The issue's other kernel reaches 80 with a rail.
#[test]
fn a_loft_through_a_slot_with_a_rail_stays_near_its_sections() {
    let mut wrong = Wrong::default();
    let up = |z: f64| frame([0.0, 0.0, z], Z, X);
    let (r, h) = (3.0, 16.5);
    let turn = |y: f64, a: f64| Segment::arc(p(0.0, y), p(a, y), p(-a, y), Sense::Forward);
    let slot = vec![
        Segment::line(p(r, -h), p(r, h)),
        turn(h, r),
        Segment::line(p(-r, h), p(-r, -h)),
        turn(-h, -r),
    ];
    let sections = [
        Section::new(up(-20.0), circle(1.5)),
        Section::new(up(0.0), slot),
        Section::new(up(22.0), circle(18.0)),
    ];
    let points = [[1.5, -20.0], [3.0, 0.0], [15.5, 13.0], [18.0, 22.0]].map(|[x, z]| p(x, z));
    let pieces = fit_beziers(&points, Closure::Open).unwrap();
    // the pieces end to end as one cubic
    let rail = |side: f64| {
        let at = |q: Point2| [side * q.x, 0.0, q.y];
        let mut control = vec![at(pieces[0][0])];
        for q in &pieces {
            control.extend([at(q[1]), at(q[2]), at(q[3])]);
        }
        let mut knots = vec![0.0; 4];
        for (i, _) in pieces.iter().enumerate().skip(1) {
            knots.extend([f64::from(u8::try_from(i).unwrap()); 3]);
        }
        knots.extend([f64::from(u8::try_from(pieces.len()).unwrap()); 4]);
        NurbsCurve::<3>::new(KnotVector::new(3, knots).unwrap(), control, None).unwrap()
    };
    let (a, b) = (rail(1.0), rail(-1.0));
    let near = Accuracy::new(mm(0.01)).unwrap();
    for k in BOTH.map(Kit) {
        let free = k.cx(|cx| {
            loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
                .unwrap()
                .body
        });
        reaches(&mut wrong, ("no rail", k), &free, 14_464.169, 21.1243);
        for (what, rails) in [
            ("one rail", vec![a.clone()]),
            ("two rails", vec![a.clone(), b.clone()]),
        ] {
            for (fit, volume, y) in [
                (RailFit::Stretch, 18_514.428, 21.1243),
                (RailFit::Scale, 24_447.417, 33.5333),
            ] {
                let made = k.cx(|cx| {
                    loft_rails(
                        &sections,
                        &Loft::new(LoftRules::as_saved()),
                        &rails,
                        fit,
                        near,
                        cx,
                    )
                    .map(|m| m.body)
                });
                match made {
                    Ok(b) => reaches(&mut wrong, (&format!("{what}, {fit:?}"), k), &b, volume, y),
                    Err(e) => wrong.say(what, k, short(&e)),
                }
            }
        }
    }
    wrong.done();
}

/// `b` is one clean solid of `volume` that reaches `y` to both sides and 18 along x.
fn reaches(wrong: &mut Wrong, (what, k): (&str, Kit), b: &Brep, volume: f64, y: f64) {
    wrong.solid((what, k), Ok(b.clone()), (volume, 0.05), Some(6));
    let e = k.cx(|cx| scx_bodyq::tight_body_box(b, cx).unwrap());
    for (got, want) in [
        (e.x_max(), 18.0),
        (-e.x_min(), 18.0),
        (e.y_max(), y),
        (-e.y_min(), y),
    ] {
        if misses(got, want, 1e-3) {
            wrong.say(what, k, format!("reaches {got}, not {want}"));
        }
    }
}
