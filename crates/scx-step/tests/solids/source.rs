// Written for solidcorex. Apache-2.0.
//! What a body by construction says it was made from (`Built::source_solid`, issue 705): of the
//! right body, and of the sizes that body measures, whatever the file's units, trees and
//! placements.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_p21::part42::geom::SolidOperator;

use super::*;

/// The volume and the area of a primitive by its own numbers; none of a sweep, whose area the
/// file has.
fn sizes(solid: &Solid) -> Option<(f64, f64)> {
    Some(match *solid {
        Solid::Block {
            size: [x, y, z], ..
        } => (x * y * z, 2.0 * (x * y + y * z + z * x)),
        Solid::Cylinder { height, radius, .. } => (
            PI * radius * radius * height,
            TAU * radius * (radius + height),
        ),
        Solid::Cone {
            height,
            radius: r,
            semi_angle,
            ..
        } => {
            let base = r + height * fmath::tan(semi_angle);
            let side = height / fmath::cos(semi_angle);
            (
                PI * height * (r * r + r * base + base * base) / 3.0,
                PI * (r * r + base * base + (r + base) * side),
            )
        }
        Solid::Sphere { radius, .. } => (
            4.0 / 3.0 * PI * radius * radius * radius,
            4.0 * PI * radius * radius,
        ),
        Solid::Torus {
            major_radius: a,
            minor_radius: b,
            ..
        } => (TAU * PI * a * b * b, 2.0 * TAU * PI * a * b),
        Solid::Wedge {
            size: [x, y, z],
            ltx,
            ..
        } => {
            let front = (x + ltx) * y / 2.0;
            let slope = ((x - ltx) * (x - ltx) + y * y).sqrt();
            (front * z, 2.0 * front + z * (x + y + ltx + slope))
        }
        _ => return None,
    })
}

/// A primitive has the volume and the area `m` that were measured of its body.
pub(super) fn fits(solid: &Solid, m: &Mass, what: &str) {
    if let Some((volume, area)) = sizes(solid) {
        near(m.volume, volume, volume, &format!("{what}: volume kept"));
        near(m.area, area, area, &format!("{what}: area kept"));
    }
}

/// The unit #11 of [`part`] made the degree.
fn in_degrees(text: &str) -> String {
    let radian = "#11=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));";
    assert!(text.contains(radian));
    text.replace(
        radian,
        "#11=(CONVERSION_BASED_UNIT('DEGREE',#93)NAMED_UNIT(#94)PLANE_ANGLE_UNIT());
#93=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#95);
#94=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);
#95=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));",
    )
}

/// In a file in inches and degrees all that is kept is in millimetres and radians, and is what the
/// bodies measure: a cone, and a rectangle 2 x 3 pushed at 60 degrees to its plane and turned.
#[test]
fn inches_and_degrees() {
    let records = format!(
        "{}#40=RIGHT_CIRCULAR_CONE('',#31,4.,1.,30.);
#41=EXTRUDED_AREA_SOLID('',#50,#43,7.);
#42=REVOLVED_AREA_SOLID('',#50,#44,90.);
#43=DIRECTION('',(0.5,0.,0.8660254037844386));
#44=AXIS1_PLACEMENT('',#32,#45);
#45=DIRECTION('',(0.,1.,0.));
#50=CURVE_BOUNDED_SURFACE('',#51,(#52),.F.);
#51=PLANE('',#30);
#52=OUTER_BOUNDARY_CURVE('',(#53),.F.);
#53=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#54);
#54=POLYLINE('',(#55,#56,#57,#58,#55));
#55=CARTESIAN_POINT('',(1.,0.,0.));
#56=CARTESIAN_POINT('',(3.,0.,0.));
#57=CARTESIAN_POINT('',(3.,3.,0.));
#58=CARTESIAN_POINT('',(1.,3.,0.));",
        PLAIN.records()
    );
    let got = read(&in_degrees(&part(Unit::Inch, "#40,#41,#42", &records)));
    assert!(got.read.skipped.is_empty(), "{:?}", got.read.skipped);
    let [cone, pushed, turned] = &got.built[..] else {
        panic!("{:?}", got.unbuilt);
    };
    let of = |b: &scx_step::Built| *b.source_solid.as_deref().unwrap();
    let volume = |b: &scx_step::Built| measure(&b.body).volume;

    let kept = of(cone).solid;
    fits(&kept, &measure(&cone.body), "cone");
    let Solid::Cone {
        height,
        radius,
        semi_angle,
        ..
    } = kept
    else {
        panic!("{kept:?}");
    };
    near(height, 101.6, 101.6, "height");
    near(radius, 25.4, 25.4, "radius");
    near(semi_angle, PI / 6.0, 1.0, "half angle");

    let kept = of(pushed).solid;
    let Solid::Extruded { depth, .. } = kept else {
        panic!("{kept:?}");
    };
    near(depth, 7.0 * 25.4, 100.0, "depth");
    let area = 6.0 * 25.4 * 25.4;
    let pushes = area * depth * fmath::sin(PI / 3.0);
    near(volume(pushed), pushes, pushes, "pushed");

    let kept = of(turned).solid;
    let Solid::Revolved { angle, written, .. } = kept else {
        panic!("{kept:?}");
    };
    near(angle, FRAC_PI_2, 1.0, "angle");
    assert_eq!(angle, written);
    // Pappus: the middle of the rectangle is 2 inches from the axis.
    let turns = area * 50.8 * angle;
    near(volume(turned), turns, turns, "turned");
}

/// A swept disc has its radii in millimetres, and what it is swept along by its entity: from where to
/// where is as the file has it, here in degrees on a circle.
#[test]
fn a_swept_disc() {
    let records = format!(
        "{}#40=SWEPT_DISK_SOLID('',#42,2.,1.,30.,120.);
#42=CIRCLE('',#30,10.);",
        PLAIN.records()
    );
    let got = read(&in_degrees(&part(Unit::Inch, "#40", &records)));
    assert_eq!(got.built.len(), 1, "{:?}", got.unbuilt);
    for b in &got.built {
        let source = b.source_solid.as_deref().unwrap();
        assert_eq!(source.entity, 40);
        let Solid::SweptDisk {
            directrix,
            radius,
            inner_radius: Some(inner),
            span,
        } = source.solid
        else {
            panic!("{source:?}");
        };
        assert_eq!((directrix, span), (42, [30.0, 120.0]));
        near(radius, 50.8, 50.8, "radius");
        near(inner, 25.4, 25.4, "inner radius");
        // Pappus, on what is kept.
        let ring = PI * (radius * radius - inner * inner);
        let volume = ring * 254.0 * FRAC_PI_2;
        near(measure(&b.body).volume, volume, volume, "volume");
    }
}

/// A primitive listed by itself and in two trees is what three bodies were made from: each says so
/// with the primitive's number, and keeps its own.
#[test]
fn one_primitive_of_three_bodies() {
    let records = format!(
        "{}#40=CSG_SOLID('a',#41);\n#41=BLOCK('b',#30,4.,5.,6.);\n#42=CSG_SOLID('c',#41);
#43=CSG_SOLID('d',#44);\n#44=SPHERE('',2.,#32);",
        TURNED.records()
    );
    let got = read(&part(Unit::Mm, "#40,#41,#42,#43", &records));
    let of = |b: &scx_step::Built| (b.entity, b.source_solid.as_deref().unwrap().entity);
    let mut from: Vec<_> = got.built.iter().map(of).collect();
    from.sort_unstable();
    assert_eq!(from, [(40, 41), (41, 41), (42, 41), (43, 44)]);
    for b in &got.built {
        let source = b.source_solid.as_deref().unwrap();
        fits(&source.solid, &measure(&b.body), &b.name);
    }
}

/// What is kept is of the part. A copy that is mirrored and half as large again has its sizes and
/// its place by the map of that copy, as its body does.
#[test]
fn a_mirrored_and_scaled_copy() {
    let records = format!(
        "{}#40=RIGHT_ANGULAR_WEDGE('',#30,6.,8.,5.,2.);
#41=SHAPE_REPRESENTATION('',(#40),#14);
#42=REPRESENTATION_MAP(#47,#41);
#43=MAPPED_ITEM('',#42,#47);
#44=MAPPED_ITEM('',#42,#45);
#45=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#46,#49,#48,1.5,#50);
#46=DIRECTION('',(-1.,0.,0.));
#47=AXIS2_PLACEMENT_3D('',#48,$,$);
#48=CARTESIAN_POINT('',(0.,0.,0.));
#49=DIRECTION('',(0.,1.,0.));
#50=DIRECTION('',(0.,0.,1.));",
        TURNED.records()
    );
    for unit in [Unit::Mm, Unit::Inch] {
        let mm = unit.mm();
        let got = read(&part(unit, "#43,#44", &records));
        let [b] = &got.built[..] else {
            panic!("{:?}, {:?}", got.unbuilt, got.read.skipped);
        };
        let m = measure(&b.body);
        let source = b.source_solid.as_deref().unwrap();
        fits(&source.solid, &m, "the part's");
        let Solid::Wedge {
            position,
            size,
            ltx,
        } = source.solid
        else {
            panic!("{source:?}");
        };
        for (got, want) in size.into_iter().chain([ltx]).zip([6.0, 8.0, 5.0, 2.0]) {
            near(got, want * mm, 10.0 * mm, "size");
        }
        // The far corner of the longest edges, by the numbers kept and by the file's.
        let [x, y, z] = position.origin;
        let [axis, across] =
            [position.axis, position.ref_direction].map(|d| Vec3::from(d.unwrap()));
        let frame = Frame::new(Point3::new(x, y, z), axis, across).unwrap();
        let corner = frame.to_world(Point3::new(size[0], 0.0, size[2]));
        let [x, y, z] = TURNED.point([6.0, 0.0, 5.0]).map(|c| c * mm);
        let copies: Vec<_> = got.read.products.placements_of(b.entity).collect();
        assert_eq!(copies.len(), 2);
        for (copy, want) in copies.iter().zip([[x, y, z], [-1.5 * x, 1.5 * y, 1.5 * z]]) {
            let map = copy.world.placed().unwrap();
            let at = map.apply(corner);
            for (got, want) in [at.x, at.y, at.z].into_iter().zip(want) {
                near(got, want, 100.0 * mm, "corner");
            }
        }
    }
}

/// Of a tree with operations the last one is kept, with its operands by number; of a copy the copy,
/// with its move, and what it copies by number, also where that is a copy itself.
#[test]
fn operations_and_copies() {
    let records = format!(
        "{}#40=CSG_SOLID('a',#41);
#41=BOOLEAN_RESULT('',.DIFFERENCE.,#42,#43);
#42=BOOLEAN_RESULT('',.UNION.,#44,#45);
#43=SPHERE('',1.,#32);
#44=BLOCK('',#30,10.,20.,30.);
#45=BLOCK('',#30,20.,10.,30.);
#46=SOLID_REPLICA('b',#40,#47);
#47=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#48,1.,$);
#48=CARTESIAN_POINT('',(1.,2.,3.));
#49=SOLID_REPLICA('c',#46,#47);
",
        PLAIN.records()
    );
    for unit in [Unit::Mm, Unit::Inch] {
        let got = read(&part(unit, "#40,#46,#49", &records));
        assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
        assert!(got.read.skipped.is_empty(), "{:?}", got.read.skipped);
        let of = |id: u64| {
            let b = got.built.iter().find(|b| b.entity == id);
            b.unwrap().source_solid.as_deref().copied()
        };
        let cut = of(40).unwrap();
        assert_eq!(cut.entity, 41);
        let Solid::Boolean {
            operator,
            first,
            second,
        } = cut.solid
        else {
            panic!("{cut:?}");
        };
        assert_eq!(
            (operator, first, second),
            (SolidOperator::Difference, 42, 43)
        );
        for (id, of_solid) in [(46, 40), (49, 46)] {
            let copy = of(id).unwrap();
            assert_eq!(copy.entity, id);
            let Solid::Replica {
                parent,
                transformation,
            } = copy.solid
            else {
                panic!("{copy:?}");
            };
            assert_eq!(parent, of_solid);
            assert_eq!(
                transformation.origin,
                [1.0, 2.0, 3.0].map(|c| c * unit.mm())
            );
        }
    }
}
