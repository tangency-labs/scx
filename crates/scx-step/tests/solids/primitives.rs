// Written for solidcorex. Apache-2.0.
//! The primitives of ISO 10303-42, each against its formulas.

use std::f64::consts::PI;

use scx_num::fmath;

use super::*;

/// The primitive `record`, by itself and as the whole tree of a `CSG_SOLID`, which then has the
/// name, listed as any solid and as the schema has a tree listed.
fn holds(record: &str, faces: usize, volume: f64, area: f64, centroid: [f64; 3]) {
    let alone = format!("#40={};", record.replace("NAME", NAME));
    let tree = record.replace("NAME", "");
    let tree = format!("#40=CSG_SOLID('{NAME}',#41);\n#41={tree};");
    for (kind, records) in [
        ("SHAPE_REPRESENTATION", alone),
        ("SHAPE_REPRESENTATION", tree.clone()),
        ("CSG_SHAPE_REPRESENTATION", tree),
    ] {
        let row = Row {
            what: records.clone(),
            records: Box::new(move |_| records.clone()),
            faces,
            volume,
            area,
            centroid,
        };
        holds_in(kind, &row);
    }
}

/// 10 x 20 x 30 from its corner.
#[test]
fn a_block() {
    let record = "BLOCK('NAME',#30,10.,20.,30.)";
    holds(record, 6, 6000.0, 2200.0, [5.0, 10.0, 15.0]);
}

/// Of radius 5, 20 high, up from the centre of its lower face.
#[test]
fn a_cylinder() {
    let record = "RIGHT_CIRCULAR_CYLINDER('NAME',#31,20.,5.)";
    holds(record, 3, 500.0 * PI, 250.0 * PI, [0.0, 0.0, 10.0]);
}

/// To its apex, 12 high on a base of radius 5: the point of its placement is the apex, and the
/// base is 12 from there against the axis.
#[test]
fn a_cone() {
    let half = fmath::atan(5.0 / 12.0);
    let record = format!("RIGHT_CIRCULAR_CONE('NAME',#31,12.,0.,{half:?})");
    holds(&record, 2, 100.0 * PI, 90.0 * PI, [0.0, 0.0, -9.0]);
}

/// Cut off where it is 2 in radius, 9 above a base of radius 5: the point of its placement is the
/// centre of the smaller face.
#[test]
fn a_truncated_cone() {
    let half = fmath::atan(1.0 / 3.0);
    let record = format!("RIGHT_CIRCULAR_CONE('NAME',#31,9.,2.,{half:?})");
    // h (R² + 2Rr + 3r²) / 4 (R² + Rr + r²) above the base.
    let up = 9.0 * (25.0 + 20.0 + 12.0) / (4.0 * (25.0 + 10.0 + 4.0));
    let area = PI * (4.0 + 25.0 + 7.0 * 90.0f64.sqrt());
    holds(&record, 3, 117.0 * PI, area, [0.0, 0.0, up - 9.0]);
}

/// A cone of no angle is the cylinder the same numbers give, against the axis.
#[test]
fn a_cone_of_no_angle() {
    let record = "RIGHT_CIRCULAR_CONE('NAME',#31,20.,5.,0.)";
    holds(record, 3, 500.0 * PI, 250.0 * PI, [0.0, 0.0, -10.0]);
}

/// Of radius 6 about its centre.
#[test]
fn a_sphere() {
    let record = "SPHERE('NAME',6.,#32)";
    holds(record, 1, 288.0 * PI, 144.0 * PI, [0.0; 3]);
}

/// Of radii 10 and 2 about its centre.
#[test]
fn a_torus() {
    let record = "TORUS('NAME',#31,10.,2.)";
    let both = 80.0 * PI * PI;
    holds(record, 1, both, both, [0.0; 3]);
}

/// 10 x 20 x 30, 4 long in x at its far side in y: a trapezium swept along z.
#[test]
fn a_wedge() {
    let record = "RIGHT_ANGULAR_WEDGE('NAME',#30,10.,20.,30.,4.)";
    let slope = (6.0f64 * 6.0 + 20.0 * 20.0).sqrt();
    let area = 2.0 * 140.0 + 30.0 * (10.0 + 20.0 + 4.0 + slope);
    // (a² + ab + b²) / 3 (a + b) in x, h (a + 2b) / 3 (a + b) in y.
    let centroid = [156.0 / 42.0, 20.0 * 18.0 / 42.0, 15.0];
    holds(record, 6, 4200.0, area, centroid);
}

/// The same to an edge: a triangle swept along z.
#[test]
fn a_wedge_to_an_edge() {
    let record = "RIGHT_ANGULAR_WEDGE('NAME',#30,10.,20.,30.,0.)";
    let slope = (10.0f64 * 10.0 + 20.0 * 20.0).sqrt();
    let area = 2.0 * 100.0 + 30.0 * (10.0 + 20.0 + slope);
    let centroid = [10.0 / 3.0, 20.0 / 3.0, 15.0];
    holds(record, 5, 3000.0, area, centroid);
}

/// The angle of a cone is in the file's unit of angles.
#[test]
fn a_cone_in_degrees() {
    let degrees = "#11=(CONVERSION_BASED_UNIT('DEGREE',#93)NAMED_UNIT(#94)PLANE_ANGLE_UNIT());
#93=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#95);
#94=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);
#95=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));";
    let cone = "#40=RIGHT_CIRCULAR_CONE('',#31,10.,0.,45.);";
    let text = part(Unit::Mm, "#40", &(PLAIN.records() + cone)).replace(
        "#11=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));",
        degrees,
    );
    let got = read(&text);
    let volume = PI * 1000.0 / 3.0;
    near(measure(&got.built[0].body).volume, volume, volume, "volume");
}

/// An axis the file leaves out is z, as ISO 10303-42 has it.
#[test]
fn an_axis_left_out_is_z() {
    let records = "#30=AXIS2_PLACEMENT_3D('',#32,$,$);\n#31=AXIS1_PLACEMENT('',#32,$);
#32=CARTESIAN_POINT('',(1.,2.,3.));\n#40=BLOCK('',#30,2.,2.,2.);
#41=RIGHT_CIRCULAR_CYLINDER('',#31,2.,1.);";
    let got = read(&part(Unit::Mm, "#40,#41", records));
    let at = |k: usize| {
        let c = measure(&got.built[k].body).centroid().unwrap();
        [c.x, c.y, c.z]
    };
    for (k, want) in [[2.0, 3.0, 4.0], [1.0, 2.0, 4.0]].into_iter().enumerate() {
        for (got, want) in at(k).into_iter().zip(want) {
            near(got, want, 10.0, "centroid");
        }
    }
}
