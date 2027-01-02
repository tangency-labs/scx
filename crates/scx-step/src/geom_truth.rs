// Written for solidcorex. Apache-2.0.
//! The kernel kinds a file's geometry becomes, judged against closed forms (research 81 §27,
//! TP-step-a). Each case writes the entities as a file would, reads them with `scx-p21`'s
//! reader in the file's units, makes the kind with [`geom::curve`] or [`geom::surface`], and
//! compares points with the kind's definition in ISO 10303-42, computed here from the numbers
//! in the snippet and the frame worked out by hand. No pin output is used.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::many_single_char_names
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_p21::part42::read::Reader;
use scx_p21::units::Units;
use scx_p21::{Exchange, parse};
use scx_surface::{Surface, SurfaceError};

use crate::GeomCause;
use crate::geom::{NotMade, Recognize, curve, frame, surface};

const MM: Units = Units { len: 1.0, ang: 1.0 };
const INCH_DEG: Units = Units {
    len: 25.4,
    ang: PI / 180.0,
};

/// Common entities: #1 origin, #2 +Z, #3 +X, #4 the world placement, then a placed frame #13
/// at (1, -2, 3) with axis (0, 0, 2) and reference direction (1, 0, 1), which is not square
/// to the axis, so the frame is z = +Z, x = +X, y = +Y.
const BASE: &str = "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=DIRECTION('',(0.,0.,1.));\
#3=DIRECTION('',(1.,0.,0.));#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\
#10=CARTESIAN_POINT('',(1.,-2.,3.));#11=DIRECTION('',(0.,0.,2.));\
#12=DIRECTION('',(1.,0.,1.));#13=AXIS2_PLACEMENT_3D('',#10,#11,#12);";

/// A second placed frame #23 at the origin with axis +X and reference direction +Z:
/// z = +X, x = +Z, y = z cross x = -Y.
const TURNED: &str = "#20=DIRECTION('',(2.,0.,0.));#21=DIRECTION('',(0.,0.,3.));\
#23=AXIS2_PLACEMENT_3D('',#1,#20,#21);";

fn file(data: &str) -> Exchange {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{BASE}{TURNED}{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{t}", e.one_line()),
    }
}

type V = [f64; 3];

fn near(got: V, want: V, what: &str) {
    let (dx, dy, dz) = (got[0] - want[0], got[1] - want[1], got[2] - want[2]);
    let d = (dx * dx + dy * dy + dz * dz).sqrt();
    assert!(
        d < 1e-12 * (1.0 + want.iter().map(|c| c.abs()).sum::<f64>()),
        "{what}: {got:?} against {want:?}"
    );
}

fn rec<'a>(budget: &'a mut Budget, stop: &'a Stop) -> Recognize<'a> {
    Recognize {
        accuracy: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
        kind: crate::geom::KIND,
        rims: Vec::new(),
        ends: crate::geom::Ends::EACH,
        hull: None,
        budget,
        stop,
    }
}

fn made_curve(data: &str, id: u64, units: Units) -> scx_curve::Curve {
    let ex = file(data);
    let c = Reader::new(&ex, units).curve(id).unwrap();
    curve(&c).unwrap()
}

fn made_surface(data: &str, id: u64, units: Units) -> Surface {
    let ex = file(data);
    let s = Reader::new(&ex, units).surface(id).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    surface(&s, &mut rec(&mut budget, &stop)).unwrap().0
}

fn pt(p: scx_num::vector3d::Point3) -> V {
    [p.x, p.y, p.z]
}

/// The point of `s` at STEP's `(u, v)`, on the kind's own chart.
fn at_step(s: &Surface, u: f64, v: f64) -> V {
    let uv = Point2::new(u, v);
    match s {
        Surface::Plane(p) => pt(p.point(uv)),
        Surface::Cylinder(c) => pt(s.point(c.from_step(uv))),
        Surface::Cone(c) => pt(s.point(c.from_step(uv))),
        Surface::Sphere(c) => pt(s.point(c.from_step(uv))),
        Surface::Torus(c) => pt(s.point(c.from_step(uv))),
        other => panic!("{other:?}"),
    }
}

/// A placement whose axis is not unit and whose reference direction is not square to it is the
/// frame ISO 10303-42 defines: z the unit axis, x the reference direction made square to it,
/// y = z cross x.
#[test]
fn a_placement_is_made_orthonormal_by_the_standards_construction() {
    let ex = file("");
    let r = Reader::new(&ex, MM);
    for (id, o, x, y, z) in [
        (
            13,
            [1.0, -2.0, 3.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ),
        (
            23,
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
    ] {
        let f = frame(&r.placement(id).unwrap()).unwrap();
        near(pt(f.origin()), o, "origin");
        let v = |u: scx_num::vector3d::UnitVec3| [u.as_vec().x, u.as_vec().y, u.as_vec().z];
        near(v(f.x()), x, "x");
        near(v(f.y()), y, "y");
        near(v(f.z()), z, "z");
    }
    // A reference direction along the axis has no square part: no frame.
    let ex = file("#30=DIRECTION('',(0.,0.,5.));#31=AXIS2_PLACEMENT_3D('',#1,#2,#30);");
    assert!(frame(&Reader::new(&ex, MM).placement(31).unwrap()).is_none());
}

/// ISO 10303-42 defaults for a placement that omits its axis or reference direction (research
/// 81 §40): an omitted axis is +Z; an omitted reference direction is any unit direction square to
/// the axis; a reference direction given is kept. In every case the frame is orthonormal with
/// y = z cross x, at the given origin.
#[test]
fn an_omitted_placement_axis_is_z_and_an_omitted_reference_is_square_to_it() {
    let ex = file(
        "#40=AXIS2_PLACEMENT_3D('',#10,$,$);\
#41=AXIS2_PLACEMENT_3D('',#10,#20,$);\
#42=AXIS2_PLACEMENT_3D('',#10,$,#3);\
#43=DIRECTION('',(0.,-3.,0.));\
#44=AXIS2_PLACEMENT_3D('',#10,#43,$);\
#45=AXIS2_PLACEMENT_3D('',#10,#21,$);",
    );
    let r = Reader::new(&ex, MM);
    let v = |u: scx_num::vector3d::UnitVec3| [u.as_vec().x, u.as_vec().y, u.as_vec().z];
    let dot = |a: V, b: V| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: V, b: V| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    // (placement, the axis it ends with, the reference it is given or None)
    for (id, z, x) in [
        (40, [0.0, 0.0, 1.0], None),
        (41, [1.0, 0.0, 0.0], None),
        (42, [0.0, 0.0, 1.0], Some([1.0, 0.0, 0.0])),
        (44, [0.0, -1.0, 0.0], None),
        (45, [0.0, 0.0, 1.0], None),
    ] {
        let f = frame(&r.placement(id).unwrap()).unwrap();
        near(pt(f.origin()), [1.0, -2.0, 3.0], "origin");
        near(v(f.z()), z, "z");
        let (fx, fy, fz) = (v(f.x()), v(f.y()), v(f.z()));
        assert!((dot(fx, fx) - 1.0).abs() < 1e-12, "{id}: x is a unit");
        assert!(dot(fx, fz).abs() < 1e-12, "{id}: x is square to z");
        near(fy, cross(fz, fx), "y = z cross x");
        if let Some(x) = x {
            near(fx, x, "the reference given");
        }
    }
}

/// A circle, an ellipse, a hyperbola and a parabola in a placed frame are
/// `o + x(t) X + y(t) Y` for the kind's own `x(t), y(t)`; a line is `o + t d` at unit speed
/// (the file's vector magnitude is a parameter scale the build does not keep: an edge is
/// bounded by its vertices; the orientation is a direction, so a unit one here).
#[test]
fn conics_and_lines_are_their_closed_forms_in_a_placed_frame() {
    // The frame is x = +X, y = +Y at (1, -2, 3): the point at (a, b) in it.
    let at = |a: f64, b: f64| [1.0 + a, -2.0 + b, 3.0];
    let c = made_curve("#30=CIRCLE('',#13,10.);", 30, MM);
    let e = made_curve("#31=ELLIPSE('',#13,10.,4.);", 31, MM);
    let h = made_curve("#32=HYPERBOLA('',#13,2.,3.);", 32, MM);
    let p = made_curve("#33=PARABOLA('',#13,0.5);", 33, MM);
    for t in [-1.3, 0.0, 0.7, FRAC_PI_2, 2.9] {
        near(
            pt(c.point(t)),
            at(10.0 * fmath::cos(t), 10.0 * fmath::sin(t)),
            "circle",
        );
        near(
            pt(e.point(t)),
            at(10.0 * fmath::cos(t), 4.0 * fmath::sin(t)),
            "ellipse",
        );
        near(
            pt(h.point(t)),
            at(2.0 * fmath::cosh(t), 3.0 * fmath::sinh(t)),
            "hyperbola",
        );
        near(pt(p.point(t)), at(0.5 * t * t, 2.0 * 0.5 * t), "parabola");
    }
    // The ellipse's major axis is the first semi-axis: its point at t = pi/2 is on the second.
    near(pt(e.point(FRAC_PI_2)), at(0.0, 4.0), "ellipse minor end");
    // A line at unit speed along its orientation, whatever the vector's magnitude.
    for magnitude in ["5.", "1.E8"] {
        let l = made_curve(
            &format!(
                "#30=CARTESIAN_POINT('',(1.,2.,3.));#31=DIRECTION('',(0.,1.,0.));#32=VECTOR('',#31,{magnitude});#33=LINE('',#30,#32);"
            ),
            33,
            MM,
        );
        for t in [-2.0, 0.0, 4.5] {
            near(pt(l.point(t)), [1.0, 2.0 + t, 3.0], "line");
        }
    }
    // Rotated frame: z = X, x = Z, y = -Y.
    let turned = made_curve("#30=CIRCLE('',#23,3.);", 30, MM);
    for t in [0.0, 0.6, 2.0] {
        near(
            pt(turned.point(t)),
            [0.0, -3.0 * fmath::sin(t), 3.0 * fmath::cos(t)],
            "circle in a turned frame",
        );
    }
}

/// Plane, cylinder, cone, sphere and torus at STEP's `(u, v)`, in the placed frame, are the
/// definitions of ISO 10303-42 (Part 42 section 4.4).
#[test]
fn analytic_surfaces_are_their_closed_forms_at_steps_parameters() {
    let o = [1.0, -2.0, 3.0];
    // In the frame x = X, y = Y, z = Z: `radial` is cos u X + sin u Y.
    let radial = |u: f64, rho: f64, h: f64| {
        [
            o[0] + rho * fmath::cos(u),
            o[1] + rho * fmath::sin(u),
            o[2] + h,
        ]
    };
    let plane = made_surface("#30=PLANE('',#13);", 30, MM);
    let cyl = made_surface("#31=CYLINDRICAL_SURFACE('',#13,5.);", 31, MM);
    let (r, a) = (5.0, FRAC_PI_4);
    let cone = made_surface(&format!("#32=CONICAL_SURFACE('',#13,5.,{a:.17E});"), 32, MM);
    let ball = made_surface("#33=SPHERICAL_SURFACE('',#13,3.);", 33, MM);
    let ring = made_surface("#34=TOROIDAL_SURFACE('',#13,10.,2.);", 34, MM);
    for (u, v) in [
        (0.0, 0.0),
        (0.4, 1.5),
        (FRAC_PI_2, -0.7),
        (3.0, 2.0),
        (-2.2, 0.3),
    ] {
        near(at_step(&plane, u, v), [o[0] + u, o[1] + v, o[2]], "plane");
        near(at_step(&cyl, u, v), radial(u, 5.0, v), "cylinder");
        near(
            at_step(&cone, u, v),
            radial(u, r + v * fmath::tan(a), v),
            "cone",
        );
        near(
            at_step(&ball, u, v),
            [
                o[0] + 3.0 * fmath::cos(v) * fmath::cos(u),
                o[1] + 3.0 * fmath::cos(v) * fmath::sin(u),
                o[2] + 3.0 * fmath::sin(v),
            ],
            "sphere",
        );
        near(
            at_step(&ring, u, v),
            [
                o[0] + (10.0 + 2.0 * fmath::cos(v)) * fmath::cos(u),
                o[1] + (10.0 + 2.0 * fmath::cos(v)) * fmath::sin(u),
                o[2] + 2.0 * fmath::sin(v),
            ],
            "torus",
        );
    }
    // The sphere's poles and the equator point of its seam, by name.
    near(
        at_step(&ball, 0.0, FRAC_PI_2),
        [1.0, -2.0, 6.0],
        "north pole",
    );
    near(
        at_step(&ball, PI, 0.0),
        [-2.0, -2.0, 3.0],
        "far side of the equator",
    );
}

/// A file in inches and degrees: lengths are scaled by 25.4 and angles by pi/180, directions
/// not at all; a cone's radius is a length and its semi-angle an angle, its height `v` a length.
#[test]
fn a_file_in_inches_and_degrees_is_scaled_length_by_length_and_angle_by_angle() {
    let cone = made_surface("#30=CONICAL_SURFACE('',#4,1.,45.);", 30, INCH_DEG);
    // Radius 25.4 mm at height 0, widening by tan 45 degrees = 1 per mm of height.
    for (u, v) in [(0.0, 0.0), (0.5, 2.0), (2.0, 10.0)] {
        near(
            at_step(&cone, u, v),
            [(25.4 + v) * fmath::cos(u), (25.4 + v) * fmath::sin(u), v],
            "cone",
        );
    }
    let torus = made_surface("#31=TOROIDAL_SURFACE('',#4,4.,1.);", 31, INCH_DEG);
    near(
        at_step(&torus, 0.0, 0.0),
        [5.0 * 25.4, 0.0, 0.0],
        "torus outer equator",
    );
    let l = made_curve(
        "#40=CARTESIAN_POINT('',(1.,0.,0.));#41=VECTOR('',#3,2.);#42=LINE('',#40,#41);",
        42,
        INCH_DEG,
    );
    near(pt(l.point(0.0)), [25.4, 0.0, 0.0], "line origin");
    near(
        pt(l.point(1.0)),
        [26.4, 0.0, 0.0],
        "unit speed in millimetres",
    );
}

/// A cone written a hair under a right angle is the cone it says, never silently the plane:
/// the plane is a different surface (a normal that does not move along the axis). A right
/// angle or more is a typed refusal, and a zero angle is the cylinder of its own kind.
#[test]
fn a_cone_a_hair_under_a_right_angle_is_a_cone_and_a_right_angle_is_refused() {
    let steep = FRAC_PI_2 - 7e-12;
    let s = made_surface(
        &format!("#30=CONICAL_SURFACE('',#4,1.,{steep:.17E});"),
        30,
        MM,
    );
    let Surface::Cone(c) = &s else {
        panic!("{s:?}")
    };
    assert_eq!(c.half_angle(), steep);
    // At height v the radius is 1 + v tan(steep): the closed form of the standard.
    let v = 1e-9;
    let want = 1.0 + v * fmath::tan(steep);
    let p = at_step(&s, 0.0, v);
    assert!((p[0] - want).abs() < 1e-12 * want && p[2] == v, "{p:?}");
    let ex = file(&format!("#30=CONICAL_SURFACE('',#4,1.,{FRAC_PI_2:.17E});"));
    let read = Reader::new(&ex, MM).surface(30);
    // Either the reader or the kind refuses it; nothing is built as a plane.
    if let Ok(read) = read {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let made = surface(&read, &mut rec(&mut budget, &stop));
        assert!(
            matches!(
                made,
                Err(NotMade::Bad(GeomCause::Surface(
                    SurfaceError::Degenerate { .. }
                )))
            ),
            "{made:?}"
        );
    }
}

/// A torus whose tube crosses its axis (a spindle: minor above major) is refused as
/// self-intersecting from the surface alone (the build makes the part its face is on,
/// PF1067); one whose tube touches it (a horn:
/// minor equal to major) is the horn torus, its pole at the centre, exactly; only a major
/// radius within 1e-5 of zero is the sphere of the minor radius, with the deviation recorded,
/// however coarse the file's accuracy (#4145).
#[test]
fn a_spindle_torus_is_refused_a_horn_read_and_only_a_near_sphere_is_recognised() {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let ex = file("#30=TOROIDAL_SURFACE('',#4,1.3,1.3);");
    let read = Reader::new(&ex, MM).surface(30).unwrap();
    let (s, dev) = surface(&read, &mut rec(&mut budget, &stop)).unwrap();
    assert!(
        matches!(&s, Surface::Torus(t) if t.pole().is_some()),
        "{s:?}"
    );
    assert_eq!(dev, None);
    for (major, minor) in [(1.3, 1.3 + 1e-9), (0.5, 2.0), (5e-4, 2.0)] {
        let ex = file(&format!(
            "#30=TOROIDAL_SURFACE('',#4,{major:.17E},{minor:.17E});"
        ));
        let read = Reader::new(&ex, MM).surface(30).unwrap();
        let made = surface(&read, &mut rec(&mut budget, &stop));
        assert!(
            matches!(
                made,
                Err(NotMade::Bad(GeomCause::Surface(
                    SurfaceError::SelfIntersecting { .. }
                )))
            ),
            "{major} {minor}: {made:?}"
        );
    }
    let ex = file("#30=TOROIDAL_SURFACE('',#4,5.E-6,2.);");
    let read = Reader::new(&ex, MM).surface(30).unwrap();
    let (s, dev) = surface(&read, &mut rec(&mut budget, &stop)).unwrap();
    assert!(matches!(&s, Surface::Sphere(b) if b.radius().mm() == 2.0));
    assert_eq!(dev, Some(Length::from_mm(5e-6)));
}

/// Entities whose numbers make no kind are refused as a typed error at the read or at the
/// build, and none panics: a negative or absurd size, a zero direction, a vector of no length.
#[test]
fn hostile_geometry_is_a_typed_refusal_at_the_read_or_the_build() {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let curves = [
        "#30=CIRCLE('',#4,-1.);",
        "#30=CIRCLE('',#99,1.);",
        "#30=CIRCLE('',#4,1.E300);",
        "#30=LINE('',#1,#1);",
        "#30=DIRECTION('',(0.,0.,0.));#31=VECTOR('',#30,1.);#32=LINE('',#1,#31);",
        "#30=ELLIPSE('',#4,1.,0.);",
        "#30=PARABOLA('',#4,0.);",
        "#30=HYPERBOLA('',#4,-1.,1.);",
        "#30=DIRECTION('',(0.,0.,0.));#31=AXIS2_PLACEMENT_3D('',#1,#30,$);#32=CIRCLE('',#31,1.);",
        "#30=TRIMMED_CURVE('',#30,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.);",
    ];
    for c in curves {
        let ex = file(c);
        let id = if c.contains("#32=") { 32 } else { 30 };
        let made = Reader::new(&ex, MM).curve(id).map(|read| curve(&read));
        assert!(!matches!(made, Ok(Ok(_))), "{c}: {made:?}");
    }
    let surfaces = [
        "#30=CYLINDRICAL_SURFACE('',#4,-1.);",
        "#30=SPHERICAL_SURFACE('',#4,0.);",
        "#30=TOROIDAL_SURFACE('',#4,-1.,2.);",
        "#30=CONICAL_SURFACE('',#4,1.,3.14159265358979);",
        "#30=CONICAL_SURFACE('',#4,-1.,0.5);",
        "#30=PLANE('',#99);",
        "#30=OFFSET_SURFACE('',#30,1.,.F.);",
    ];
    for s in surfaces {
        let ex = file(s);
        let made = Reader::new(&ex, MM)
            .surface(30)
            .map(|read| surface(&read, &mut rec(&mut budget, &stop)).map(|_| ()));
        assert!(!matches!(made, Ok(Ok(()))), "{s}: {made:?}");
    }
}
