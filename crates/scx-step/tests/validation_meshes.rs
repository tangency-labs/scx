// Written for solidcorex. Apache-2.0.
//! What a file states of its tessellated shapes, compared with the meshes read from them and
//! written with those a part is given ([`scx_step::validation::compare`],
//! [`scx_step::write::WriteOptions::meshes`]).
//!
//! The meshes are a box of 1 x 2 x 3 mm, single triangles and polylines, so every expected value
//! is worked out by hand in the test's documentation: the box has 12 triangles, an area of
//! 2 (2 + 3 + 6) = 22 mm² and its centre at (0.5, 1, 1.5).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::fmt::Write as _;

use scx_num::vector3d::{Point3, Vec3};
use scx_step::pmi::counts::Count;
use scx_step::validation::{
    Answer, AttributeCount, Found, Kind, Limits, Near, On, Outcome, Report, Value, Why, compare,
};
use scx_step::write::{
    Body, Child, FileNames, ItemValidation, Mesh, MeshFace, MeshValidation, Omitted, Part,
    WriteOptions, Written, write, write_files,
};
use scx_step::{World, attributes, pmi};

mod validation_files;

use validation_files::{Opened, block, described, file, frame, open, run};

/// The corners of the box, and its triangles from outside.
const CORNERS: &str =
    "(0.,0.,0.),(1.,0.,0.),(1.,2.,0.),(0.,2.,0.),(0.,0.,3.),(1.,0.,3.),(1.,2.,3.),(0.,2.,3.)";
const TRIANGLES: [[u32; 3]; 12] = [
    [0, 3, 2],
    [0, 2, 1],
    [4, 5, 6],
    [4, 6, 7],
    [0, 1, 5],
    [0, 5, 4],
    [1, 2, 6],
    [1, 6, 5],
    [2, 3, 7],
    [2, 7, 6],
    [3, 0, 4],
    [3, 4, 7],
];

/// The box as the tessellated solid #`id` of one face.
fn solid(id: u64) -> String {
    let triangles: Vec<String> = TRIANGLES
        .iter()
        .map(|t| format!("({},{},{})", t[0] + 1, t[1] + 1, t[2] + 1))
        .collect();
    format!(
        "#{id}=TESSELLATED_SOLID('box',(#{}),$);\n#{}=TRIANGULATED_FACE('',#{},8,(),$,(),({}));\n\
         #{}=COORDINATES_LIST('',8,({CORNERS}));\n",
        id + 1,
        id + 1,
        id + 2,
        triangles.join(","),
        id + 2,
    )
}

/// A file of one part (`PRODUCT_DEFINITION` #12, its shape #13) with the tessellated `items` in
/// its shape #30 in millimetres (context #5; #6 is one in inches), and `entities`.
fn part(items: &str, entities: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n\
         #1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
         #2=( CONVERSION_BASED_UNIT('INCH',#3) LENGTH_UNIT() NAMED_UNIT(#4) );\n\
         #3=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
         #4=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('','3D') );\n\
         #6=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#2)) REPRESENTATION_CONTEXT('','3D') );\n\
         #10=PRODUCT('box','box','',());\n#11=PRODUCT_DEFINITION_FORMATION('','',#10);\n\
         #12=PRODUCT_DEFINITION('design','',#11,$);\n#13=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
         #30=TESSELLATED_SHAPE_REPRESENTATION('',({items}),#5);\n#31=SHAPE_DEFINITION_REPRESENTATION(#13,#30);\n\
         #42=DERIVED_UNIT((#43));\n#43=DERIVED_UNIT_ELEMENT(#1,2.);\n\
         #44=DERIVED_UNIT((#45));\n#45=DERIVED_UNIT_ELEMENT(#2,2.);\n\
         {entities}ENDSEC;\nEND-ISO-10303-21;\n"
    )
}

/// The property #`id` of `#of` with `items` in the context `#context`, each an entity's text
/// after its name in quotes: `KIND|name|the rest`.
fn property(id: u64, of: u64, context: u64, items: &[&str]) -> String {
    let mut out = String::new();
    let mut ids = Vec::new();
    for (k, item) in (id + 10..).zip(items) {
        let [kind, name, rest] = item.split('|').collect::<Vec<_>>()[..] else {
            panic!("{item}")
        };
        writeln!(out, "#{k}={kind}('{name}',{rest});").unwrap();
        ids.push(format!("#{k}"));
    }
    format!(
        "{out}#{id}=PROPERTY_DEFINITION('tessellated validation property','',#{of});\n\
         #{}=REPRESENTATION('',({}),#{context});\n\
         #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#{});\n",
        id + 1,
        ids.join(","),
        id + 2,
        id + 1,
    )
}

/// What the box measures, as items.
const BOX: [&str; 5] = [
    "INTEGER_REPRESENTATION_ITEM|number of facets|12.",
    "MEASURE_REPRESENTATION_ITEM|tessellated surface area|AREA_MEASURE(22.),#42",
    "CARTESIAN_POINT|tessellated surface centre point|(0.5,1.,1.5)",
    "CARTESIAN_POINT|bounding box corner point|(0.,0.,0.)",
    "CARTESIAN_POINT|bounding box corner point|(1.,2.,3.)",
];

/// All that was read.
fn found(o: &Opened) -> Found<'_> {
    o.found().meshes(&o.import.meshes)
}

fn report(text: &str) -> Report {
    let o = open(text);
    compare(&o.ex, &found(&o))
}

/// What the answers say, in order.
fn said(report: &Report) -> Vec<(On, Kind, Outcome)> {
    report
        .answers
        .iter()
        .map(|a| (a.on, a.kind, a.outcome))
        .collect()
}

/// The outcome of the only value `item` states of the part of `items` and `entities`; what the
/// file does not state besides is passed over.
#[track_caller]
fn one(items: &str, entities: &str, item: &str) -> Outcome {
    let text = part(
        items,
        &format!("{entities}{}", property(100, 13, 5, &[item])),
    );
    let report = report(&text);
    let stated: Vec<_> = report
        .answers
        .iter()
        .filter(|a| a.outcome != Outcome::NotStated)
        .collect();
    let [only] = stated[..] else {
        panic!("{stated:?}")
    };
    only.outcome
}

const fn not(why: Why) -> Outcome {
    Outcome::NotChecked { why }
}

/// The box as a mesh to write.
fn mesh() -> Mesh {
    let at = |x: [f64; 3]| Point3::new(x[0], x[1], x[2]);
    let positions = [
        [0., 0., 0.],
        [1., 0., 0.],
        [1., 2., 0.],
        [0., 2., 0.],
        [0., 0., 3.],
        [1., 0., 3.],
        [1., 2., 3.],
        [0., 2., 3.],
    ];
    Mesh::new(
        "box",
        positions.map(at).to_vec(),
        vec![MeshFace::new(TRIANGLES.to_vec())],
    )
}

/// The box's values, stated of the part in one property as the practice's section 8.5 allows,
/// match; without the meshes, or without the product tree, none is checked and the file is not
/// said to be right.
#[test]
fn the_values_of_a_part_s_mesh_match() {
    let text = part("#50", &(solid(50) + &property(100, 13, 5, &BOX)));
    let o = open(&text);
    let kinds = [
        Kind::Facets,
        Kind::MeshArea,
        Kind::MeshCentre,
        Kind::MeshBox,
    ];
    let of = On::Part(12);
    let all = |outcome| kinds.map(|k| (of, k, outcome));
    assert_eq!(
        said(&compare(&o.ex, &found(&o))),
        all(Outcome::Matches),
        "in the file's order, the box last"
    );
    let without = compare(&o.ex, &o.found());
    assert_eq!(said(&without), all(not(Why::NoMeshes)));
    let unplaced = Found::new(&o.parts, &o.measured).meshes(&o.import.meshes);
    assert_eq!(said(&compare(&o.ex, &unplaced)), all(not(Why::NotRead)));
}

/// A value that is not the box's differs, with what was found: a facet more or less, an area
/// 0.14 % off where 0.09 % still matches, a centre 0.0045 mm away where the limit is 0.0001 mm
/// and a thousandth of the diagonal √14 = 3.742 mm, a corner 0.01 mm away.
#[test]
fn a_value_that_is_not_the_mesh_s_differs() {
    let of = |item: &str| one("#50", &solid(50), item);
    let count = |n: u64| {
        of(&format!(
            "INTEGER_REPRESENTATION_ITEM|number of facets|{n}."
        ))
    };
    for n in [11, 13] {
        let (stated, found) = (Value::Count(n), Value::Count(12));
        assert_eq!(count(n), Outcome::Differs { stated, found });
    }
    assert_eq!(count(12), Outcome::Matches);
    let area = |a: f64| {
        of(&format!(
            "MEASURE_REPRESENTATION_ITEM|tessellated surface area|AREA_MEASURE({a:?}),#42"
        ))
    };
    let (stated, found) = (Value::Number(22.03), Value::Number(22.0));
    assert_eq!(area(22.03), Outcome::Differs { stated, found });
    assert_eq!(area(22.02), Outcome::Matches);
    let centre = |z: f64| {
        of(&format!(
            "CARTESIAN_POINT|tessellated surface centre point|(0.5,1.,{z:?})"
        ))
    };
    let (stated, found) = (
        Value::Point([0.5, 1.0, 1.5045]),
        Value::Point([0.5, 1.0, 1.5]),
    );
    let Outcome::Differs {
        stated: s,
        found: f,
    } = centre(1.5045)
    else {
        panic!()
    };
    assert!(s.distance(stated) < Some(1e-12) && f.distance(found) < Some(1e-12));
    assert_eq!(centre(1.5035), Outcome::Matches);
    let mut moved = BOX;
    moved[4] = "CARTESIAN_POINT|bounding box corner point|(1.,2.,3.01)";
    let report = report(&part(
        "#50",
        &(solid(50) + &property(100, 13, 5, &moved[3..])),
    ));
    let (stated, found) = (
        Value::Box([[0.0; 3], [1.0, 2.0, 3.01]]),
        Value::Box([[0.0; 3], [1.0, 2.0, 3.0]]),
    );
    assert_eq!(
        said(&report)[0],
        (
            On::Part(12),
            Kind::MeshBox,
            Outcome::Differs { stated, found }
        )
    );
}

/// A caller's own limits hold: the practice's green end (0.01 %) in place of its red one.
#[test]
fn the_limits_are_the_callers() {
    let area = "MEASURE_REPRESENTATION_ITEM|tessellated surface area|AREA_MEASURE(22.02),#42";
    let text = part("#50", &(solid(50) + &property(100, 13, 5, &[area, BOX[2]])));
    let o = open(&text);
    let mut limits = Limits::default();
    assert_eq!(
        (limits.mesh, limits.mesh_point),
        (1e-3, Near::new(1e-4, 1e-3))
    );
    limits.mesh = 1e-4;
    limits.mesh_point = Near::new(0.0, 1e-4);
    let outcomes: Vec<_> = said(&compare(&o.ex, &found(&o).within(limits)))
        .iter()
        .map(|a| a.2)
        .take(2)
        .collect();
    let (stated, found) = (Value::Number(22.02), Value::Number(22.0));
    assert_eq!(
        outcomes,
        [Outcome::Differs { stated, found }, Outcome::Matches]
    );
}

/// A triangle with no area is one the file states (the practice's section 8.4.1.1): the box with
/// one more, two corners of it at one point, has 13 facets, the same area and centre.
#[test]
fn a_flat_triangle_counts() {
    let flat = solid(50).replace("(),((1,4,3)", "(),((1,2,2),(1,4,3)");
    let mut values = BOX;
    values[0] = "INTEGER_REPRESENTATION_ITEM|number of facets|13.";
    let report = report(&part("#50", &(flat + &property(100, 13, 5, &values))));
    assert_eq!(report.answers.len(), 4);
    assert!(
        report.answers.iter().all(|a| a.outcome == Outcome::Matches),
        "{report:?}"
    );
}

/// Polylines and points: (0,0,0), (3,0,0), (3,4,0), (3,4,0) has 3 segments, the last of no
/// length, 7 mm of length and its centre at (3 (1.5,0,0) + 4 (3,2,0)) / 7; the points (0,0,0),
/// (0,0,6), (3,0,0) have the mean (1,0,2). A part of them alone states no facet, and is not
/// said to miss any.
#[test]
fn the_values_of_curves_and_points_match() {
    let data = "#50=TESSELLATED_CURVE_SET('',#51,((1,2,3,4)));\n\
                #51=COORDINATES_LIST('',4,((0.,0.,0.),(3.,0.,0.),(3.,4.,0.),(3.,4.,0.)));\n\
                #52=TESSELLATED_POINT_SET('',#53,(1,2,3));\n\
                #53=COORDINATES_LIST('',3,((0.,0.,0.),(0.,0.,6.),(3.,0.,0.)));\n";
    let centre = format!(
        "CARTESIAN_POINT|tessellated curve centre point|({:?},{:?},0.)",
        16.5 / 7.0,
        8.0 / 7.0
    );
    let values = [
        "INTEGER_REPRESENTATION_ITEM|number of segments|3.",
        "MEASURE_REPRESENTATION_ITEM|tessellated curve length|LENGTH_MEASURE(7.),#1",
        &centre,
        "CARTESIAN_POINT|tessellated point set centre point|(1.,0.,2.)",
        "CARTESIAN_POINT|bounding box corner point|(3.,4.,6.)",
        "CARTESIAN_POINT|bounding box corner point|(0.,0.,0.)",
    ];
    let text = part(
        "#50,#52",
        &(data.to_owned() + &property(100, 13, 5, &values)),
    );
    let kinds = [
        Kind::Segments,
        Kind::CurveLength,
        Kind::CurveCentre,
        Kind::PointsCentre,
        Kind::MeshBox,
    ];
    let want = kinds.map(|k| (On::Part(12), k, Outcome::Matches));
    assert_eq!(said(&report(&text)), want);
    // The schema's other name of a length's type, and a length that is not the curve's.
    let length = |l: f64| {
        let item = format!(
            "MEASURE_REPRESENTATION_ITEM|tessellated curve length|POSITIVE_LENGTH_MEASURE({l:?}),#1"
        );
        one("#50,#52", data, &item)
    };
    assert_eq!(length(7.0), Outcome::Matches);
    let (stated, found) = (Value::Number(7.1), Value::Number(7.0));
    assert_eq!(length(7.1), Outcome::Differs { stated, found });
}

/// Values in inches are compared in millimetres: 22 mm² is 22 / 645.16 square inches, and the
/// centre is each coordinate over 25.4. A value in a unit that is none, a count that is none, and
/// a name nobody knows are not checked.
#[test]
fn a_value_is_read_in_its_unit() {
    let inches = [
        format!(
            "MEASURE_REPRESENTATION_ITEM|tessellated surface area|AREA_MEASURE({:?}),#44",
            22.0 / 645.16
        ),
        format!(
            "CARTESIAN_POINT|Tessellated Surface Centre Point|({:?},{:?},{:?})",
            0.5 / 25.4,
            1.0 / 25.4,
            1.5 / 25.4
        ),
    ];
    let inches = inches.each_ref().map(String::as_str);
    let text = part("#50", &(solid(50) + &property(100, 13, 6, &inches)));
    let said = said(&report(&text));
    assert_eq!(said[0], (On::Part(12), Kind::MeshArea, Outcome::Matches));
    assert_eq!(said[1], (On::Part(12), Kind::MeshCentre, Outcome::Matches));
    let of = |item: &str| one("#50", &solid(50), item);
    let area = "MEASURE_REPRESENTATION_ITEM|tessellated surface area|AREA_MEASURE(22.),#1";
    assert_eq!(of(area), not(Why::Unit { unit: Some(1) }));
    let unreadable = not(Why::Unreadable { entity: 110 });
    for count in ["-12.", "12.5", "'12'"] {
        let item = format!("INTEGER_REPRESENTATION_ITEM|number of facets|{count}");
        assert_eq!(of(&item), unreadable, "{count}");
    }
    let unknown = "INTEGER_REPRESENTATION_ITEM|number of strips|2.";
    assert_eq!(of(unknown), not(Why::Unsupported));
}

/// A part that has the box through a mapped item, turned a quarter about Z and moved by
/// (10, 0, 0), has it there: the centre (0.5, 1, 1.5) comes to (10 - 1, 0.5, 1.5), the box is
/// from (8, 0, 0) to (10, 1, 3). With the box itself beside it the part has 24 facets, 44 mm²
/// and the mean of the two centres.
#[test]
fn a_mapped_mesh_is_measured_where_the_part_has_it() {
    let map = "#60=MAPPED_ITEM('',#61,#62);\n#61=REPRESENTATION_MAP(#64,#63);\n\
               #62=AXIS2_PLACEMENT_3D('',#65,#66,#67);\n#64=AXIS2_PLACEMENT_3D('',#68,$,$);\n\
               #63=TESSELLATED_SHAPE_REPRESENTATION('',(#50),#5);\n\
               #65=CARTESIAN_POINT('',(10.,0.,0.));\n#66=DIRECTION('',(0.,0.,1.));\n\
               #67=DIRECTION('',(0.,1.,0.));\n#68=CARTESIAN_POINT('',(0.,0.,0.));\n";
    let mut values = BOX;
    values[2] = "CARTESIAN_POINT|tessellated surface centre point|(9.,0.5,1.5)";
    values[3] = "CARTESIAN_POINT|bounding box corner point|(8.,0.,0.)";
    values[4] = "CARTESIAN_POINT|bounding box corner point|(10.,1.,3.)";
    let data = solid(50) + map;
    let once = report(&part(
        "#60",
        &(data.clone() + &property(100, 13, 5, &values)),
    ));
    assert_eq!(once.answers.len(), 4);
    let all = |r: &Report| r.answers.iter().all(|a| a.outcome == Outcome::Matches);
    assert!(all(&once), "{once:?}");
    let values = [
        "INTEGER_REPRESENTATION_ITEM|number of facets|24.",
        "MEASURE_REPRESENTATION_ITEM|tessellated surface area|AREA_MEASURE(44.),#42",
        "CARTESIAN_POINT|tessellated surface centre point|(4.75,0.75,1.5)",
        "CARTESIAN_POINT|bounding box corner point|(0.,0.,0.)",
        "CARTESIAN_POINT|bounding box corner point|(10.,2.,3.)",
    ];
    let twice = report(&part("#60,#50", &(data + &property(100, 13, 5, &values))));
    assert_eq!(twice.answers.len(), 4);
    assert!(all(&twice), "{twice:?}");
}

/// The aspect #`id` of the part's shape that names `item`.
fn aspect(id: u64, item: u64) -> String {
    format!(
        "#{id}=SHAPE_ASPECT('a','',#13,.F.);\n\
         #{}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{id},#30,#{item});\n",
        id + 1
    )
}

/// Values of one mesh are those of the item their aspect names, not the part's: the part of the
/// box and a triangle of 2 x 2 mm has 13 facets, the box 12 and the triangle 1, of 2 mm². What
/// is no tessellated item a shape lists (a face of the solid) and an exact body have none.
#[test]
fn values_of_one_mesh_are_its_own() {
    let triangle = "#70=TRIANGULATED_SURFACE_SET('',#71,3,(),(),((1,2,3)));\n\
                    #71=COORDINATES_LIST('',3,((5.,0.,0.),(7.,0.,0.),(5.,2.,0.)));\n";
    let one = [
        "INTEGER_REPRESENTATION_ITEM|number of facets|1.",
        "MEASURE_REPRESENTATION_ITEM|tessellated surface area|AREA_MEASURE(2.),#42",
    ];
    let thirteen = ["INTEGER_REPRESENTATION_ITEM|number of facets|13."];
    let data = [
        solid(50),
        triangle.to_owned(),
        "#75=MANIFOLD_SOLID_BREP('',#76);\n#76=CLOSED_SHELL('',());\n".to_owned(),
        aspect(80, 50),
        aspect(82, 70),
        aspect(84, 51),
        aspect(86, 75),
        property(100, 80, 5, &BOX[..3]),
        property(200, 82, 5, &one),
        property(300, 13, 5, &thirteen),
        property(400, 84, 5, &BOX[..1]),
        property(500, 86, 5, &BOX[..1]),
    ]
    .concat();
    let report = report(&part("#50,#70", &data));
    let right = Outcome::Matches;
    assert_eq!(
        said(&report),
        [
            (On::Aspect(80), Kind::Facets, right),
            (On::Aspect(80), Kind::MeshArea, right),
            (On::Aspect(80), Kind::MeshCentre, right),
            (On::Aspect(82), Kind::Facets, right),
            (On::Aspect(82), Kind::MeshArea, right),
            (On::Part(12), Kind::Facets, right),
            (On::Aspect(84), Kind::Facets, not(Why::Mesh { item: 51 })),
            (On::Aspect(86), Kind::Facets, not(Why::Item { item: 75 })),
            (On::Part(12), Kind::MeshArea, Outcome::NotStated),
            (On::Part(12), Kind::MeshCentre, Outcome::NotStated),
        ]
    );
}

/// A point cloud has no area to hold a stated one against: the values of an aspect that names one
/// stay unchecked, as before clouds were read, and are no difference.
#[test]
fn values_of_a_point_cloud_are_not_checked() {
    let cloud = "#70=POINT_CLOUD_DATASET('',((5.,0.,0.),(7.,0.,0.)));\n";
    let data = [
        solid(50),
        cloud.to_owned(),
        aspect(80, 70),
        property(100, 80, 5, &BOX[1..2]),
        property(200, 13, 5, &BOX[..1]),
    ]
    .concat();
    let said = said(&report(&part("#50,#70", &data)));
    let not = not(Why::Item { item: 70 });
    assert!(
        said.contains(&(On::Aspect(80), Kind::MeshArea, not)),
        "{said:?}"
    );
    // Nor does it take anything from the box beside it.
    let right = (On::Part(12), Kind::Facets, Outcome::Matches);
    assert!(said.contains(&right), "{said:?}");
}

/// A mesh that does not read leaves the part's totals open: neither a match nor a difference.
#[test]
fn a_mesh_that_does_not_read_leaves_the_values_unchecked() {
    let broken = "#70=TRIANGULATED_SURFACE_SET('',#71,3,(),(),((1,2,9)));\n\
                  #71=COORDINATES_LIST('',3,((5.,0.,0.),(7.,0.,0.),(5.,2.,0.)));\n";
    let data = solid(50) + broken;
    for item in &BOX[..3] {
        assert_eq!(one("#50,#70", &data, item), not(Why::Mesh { item: 70 }));
    }
}

/// The mapped item #`id` of what representation `#of` lists, at `target`, with its map #`id` + 1.
/// #64 is a placement at the origin.
fn mapped(id: u64, of: u64, target: u64) -> String {
    format!(
        "#{id}=MAPPED_ITEM('',#{},#{target});\n#{}=REPRESENTATION_MAP(#64,#{of});\n",
        id + 1,
        id + 1
    )
}

/// The placements #62, at (10, 0, 0), and #64, at the origin.
const FRAMES: &str = "#62=AXIS2_PLACEMENT_3D('',#65,$,$);\n#65=CARTESIAN_POINT('',(10.,0.,0.));\n\
                      #64=AXIS2_PLACEMENT_3D('',#68,$,$);\n#68=CARTESIAN_POINT('',(0.,0.,0.));\n";

/// A mapped item that does not read is left out of the part, so what it copies is missing: the
/// box beside a copy of it that has no place (#69 is a point) is not the twelve facets of the
/// part, whether the file states 12 or 24. A shape that lacks nothing is compared: the main one
/// where only an alternative lacks a copy.
#[test]
fn a_mapped_item_left_out_leaves_the_values_of_its_shape_unchecked() {
    let copy = mapped(60, 20, 69);
    let data = format!(
        "{}{FRAMES}{copy}#20=TESSELLATED_SHAPE_REPRESENTATION('',(#50),#5);\n\
         #69=CARTESIAN_POINT('',(10.,0.,0.));\n",
        solid(50)
    );
    let twice = "INTEGER_REPRESENTATION_ITEM|number of facets|24.";
    for item in BOX[..3].iter().chain([&twice]) {
        assert_eq!(one("#50,#60", &data, item), not(Why::Mesh { item: 60 }));
    }
    let alternative = "#80=TESSELLATED_SHAPE_REPRESENTATION('LOD',(#50,#60),#5);\n\
                       #81=SHAPE_DEFINITION_REPRESENTATION(#13,#80);\n\
                       #82=NAME_ATTRIBUTE('alternative shape representation',#81);\n";
    let data = data + alternative;
    assert_eq!(one("#50", &data, BOX[0]), Outcome::Matches);
    // The main shape has no triangle: the value is of the alternative.
    let curve = "#70=TESSELLATED_CURVE_SET('',#71,((1,2)));\n\
                 #71=COORDINATES_LIST('',2,((5.,0.,0.),(7.,0.,0.)));\n";
    let data = data + curve;
    assert_eq!(one("#70", &data, BOX[0]), not(Why::Mesh { item: 60 }));
}

/// The part `two` (#912, its shape #913) of a file whose representation #930 lists `items`.
fn second(items: &str) -> String {
    format!(
        "#910=PRODUCT('two','two','',());\n#911=PRODUCT_DEFINITION_FORMATION('','',#910);\n\
         #912=PRODUCT_DEFINITION('design','',#911,$);\n#913=PRODUCT_DEFINITION_SHAPE('','',#912);\n\
         #930=TESSELLATED_SHAPE_REPRESENTATION('',({items}),#5);\n\
         #931=SHAPE_DEFINITION_REPRESENTATION(#913,#930);\n"
    )
}

/// The outcomes of `number of facets` in the file of the part with the box, which states 12, and
/// of a second part with `items`, which states `facets`; `entities` are what they need.
fn both(items: &str, facets: &str, entities: &str) -> [Outcome; 2] {
    let data = [
        &solid(50),
        FRAMES,
        "#20=TESSELLATED_SHAPE_REPRESENTATION('',(#50),#5);\n",
        entities,
        &second(items),
        &property(100, 13, 5, &BOX[..1]),
        &property(200, 913, 5, &[facets]),
    ]
    .map(String::from);
    let report = report(&part("#50", &data.concat()));
    [12, 912].map(|part| {
        let of = |a: &&Answer| a.on == On::Part(part) && a.kind == Kind::Facets;
        report.answers.iter().find(of).unwrap().outcome
    })
}

/// The walk of a file's representations ends at a limit. The second part has the box, then
/// copies of copies, 2^17 of them, and then the box once more, which is not reached: whether its
/// twelve facets are all is not known. The first part was walked before that.
#[test]
fn a_part_the_walk_ends_in_has_its_values_unchecked() {
    let mut data = mapped(940, 1000, 64) + &mapped(60, 20, 62);
    for id in (1000..1170).step_by(10) {
        data += &mapped(id + 1, id + 10, 64);
        data += &mapped(id + 3, id + 10, 64);
        let items = format!("#{},#{}", id + 1, id + 3);
        writeln!(
            data,
            "#{id}=TESSELLATED_SHAPE_REPRESENTATION('',({items}),#5);"
        )
        .unwrap();
    }
    data += "#1170=TESSELLATED_SHAPE_REPRESENTATION('',(#64),#5);\n";
    assert_eq!(
        both("#50,#940,#60", BOX[0], &data),
        [Outcome::Matches, not(Why::TooMany)]
    );
}

/// 1,100 parts share a shape of 100 related representations, the first of which lists the box, and
/// two of the parts state its twelve facets: the first, and the last, which stands after the 1,000
/// that the walk comes to. Nothing of that one is walked, which is no answer to its value.
#[test]
fn a_part_after_the_walk_ended_has_its_values_unchecked() {
    let mut data = [&solid(50), FRAMES].map(String::from).concat();
    for id in 2000..2099 {
        let rep = format!(
            "#{id}=SHAPE_REPRESENTATION('',(#64),#5);\n\
             #{}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#30,#{id});\n",
            id + 100
        );
        data += &rep;
    }
    for id in (10_000..).step_by(10).take(1_099) {
        let part = format!(
            "#{id}=PRODUCT('p','p','',());\n#{}=PRODUCT_DEFINITION_FORMATION('','',#{id});\n\
             #{}=PRODUCT_DEFINITION('design','',#{},$);\n#{}=PRODUCT_DEFINITION_SHAPE('','',#{});\n\
             #{}=SHAPE_DEFINITION_REPRESENTATION(#{},#30);\n",
            id + 1,
            id + 2,
            id + 1,
            id + 3,
            id + 2,
            id + 4,
            id + 3,
        );
        data += &part;
    }
    let last = 10_000 + 10 * 1_098;
    data += &property(100, 13, 5, &BOX[..1]);
    data += &property(200, last + 3, 5, &BOX[..1]);
    let report = report(&part("#50", &data));
    let outcomes = [12, last + 2].map(|part| {
        let of = |a: &&Answer| a.on == On::Part(part) && a.kind == Kind::Facets;
        report.answers.iter().find(of).unwrap().outcome
    });
    assert_eq!(outcomes, [Outcome::Matches, not(Why::TooMany)]);
}

/// A file has 10,000 places for meshes. With the first part's box the second part's 9,999 boxes
/// of 12 facets each fill them, and nothing is missing; one more has no place.
#[test]
fn a_part_with_more_meshes_than_are_placed_has_its_values_unchecked() {
    for (copies, facets, second) in [
        (9_999, 119_988, Outcome::Matches),
        (10_000, 119_988, not(Why::TooMany)),
        (10_000, 120_000, not(Why::TooMany)),
    ] {
        let ids = (0..copies).map(|k| 2000 + 2 * k);
        let data: String = ids.clone().map(|id| mapped(id, 20, 64)).collect();
        let items: Vec<String> = ids.map(|id| format!("#{id}")).collect();
        let facets = format!("INTEGER_REPRESENTATION_ITEM|number of facets|{facets}.");
        assert_eq!(
            both(&items.join(","), &facets, &data),
            [Outcome::Matches, second],
            "{copies} {facets}"
        );
    }
}

/// Copies of copies are followed 32 deep. The box 33 deep is left out, by the item #1321 that has
/// it, so that the box beside them is not all.
#[test]
fn a_copy_too_deep_leaves_the_values_of_its_shape_unchecked() {
    let chain = |deep: u64| {
        let mut data = mapped(1000 + 10 * deep - 9, 20, 64);
        for id in (1001..1000 + 10 * deep - 9).step_by(10) {
            let next = id + 10;
            data += &mapped(id, id + 2, 64);
            writeln!(
                data,
                "#{}=TESSELLATED_SHAPE_REPRESENTATION('',(#{next}),#5);",
                id + 2
            )
            .unwrap();
        }
        data
    };
    let twice = "INTEGER_REPRESENTATION_ITEM|number of facets|24.";
    let right = Outcome::Matches;
    assert_eq!(both("#50,#1001", twice, &chain(32)), [right; 2]);
    assert_eq!(
        both("#50,#1001", BOX[0], &chain(33)),
        [right, not(Why::Mesh { item: 1321 })]
    );
}

/// The same shape too deep in two parts: each lacks it, though the walk says so once.
#[test]
fn a_copy_too_deep_in_two_parts_leaves_the_values_of_both_unchecked() {
    let mut data = [solid(50), FRAMES.to_owned(), second("#50,#1001")].concat();
    data += "#20=TESSELLATED_SHAPE_REPRESENTATION('',(#50),#5);\n";
    for id in (1001..1321).step_by(10) {
        data += &mapped(id, id + 2, 64);
        let next = id + 10;
        let rep = id + 2;
        writeln!(
            data,
            "#{rep}=TESSELLATED_SHAPE_REPRESENTATION('',(#{next}),#5);"
        )
        .unwrap();
    }
    data += &mapped(1321, 20, 64);
    data += &property(100, 13, 5, &BOX[..1]);
    data += &property(200, 913, 5, &BOX[..1]);
    let report = report(&part("#50,#1001", &data));
    for part in [12, 912] {
        let of = |a: &&Answer| a.on == On::Part(part) && a.kind == Kind::Facets;
        let answer = report.answers.iter().find(of).unwrap();
        assert_eq!(answer.outcome, not(Why::Mesh { item: 1321 }), "#{part}");
    }
}

/// What a sketch lists is no part of the shape: neither its box counts, nor that a mapped item of
/// it is left out.
#[test]
fn a_mesh_of_construction_geometry_is_not_in_the_values_of_its_part() {
    let data = [
        &solid(50),
        &solid(700),
        FRAMES,
        &mapped(60, 20, 69),
        "#20=TESSELLATED_SHAPE_REPRESENTATION('',(#50),#5);\n\
         #69=CARTESIAN_POINT('',(10.,0.,0.));\n\
         #90=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#700,#60),#5);\n\
         #91=SHAPE_REPRESENTATION_RELATIONSHIP('','',#30,#90);\n",
    ]
    .map(String::from)
    .concat();
    for item in &BOX[..3] {
        assert_eq!(one("#50", &data, item), Outcome::Matches, "{item}");
    }
    let o = open(&part("#50", &data));
    let of_sketch: Vec<_> = o
        .import
        .read
        .products
        .meshes
        .iter()
        .map(|m| m.construction)
        .collect();
    assert_eq!(of_sketch, [false, true]);
}

/// The assembly #912 of the part, whose occurrence #920 gives it no place.
const NOWHERE: &str = "#910=PRODUCT('two','two','',());\n\
                       #911=PRODUCT_DEFINITION_FORMATION('','',#910);\n\
                       #912=PRODUCT_DEFINITION('design','',#911,$);\n\
                       #920=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#912,#12,$);\n";

/// A part with no place in its assembly has its own box where the file has it. Where it has it
/// through a mapped item, 10 mm along x, or from a representation in inches, neither the centre
/// (10.5, 1, 1.5) nor the box's own (0.5, 1, 1.5) is compared: the tree has no place to tell by.
#[test]
fn a_mesh_mapped_into_a_part_with_no_place_is_not_compared() {
    let data = solid(50) + FRAMES + NOWHERE + &mapped(60, 20, 62);
    let listed = |context: u64| {
        format!("{data}#20=TESSELLATED_SHAPE_REPRESENTATION('',(#50),#{context});\n")
    };
    let moved = "CARTESIAN_POINT|tessellated surface centre point|(10.5,1.,1.5)";
    let unplaced = not(Why::Mesh { item: 50 });
    for centre in [BOX[2], moved] {
        assert_eq!(one("#60", &listed(5), centre), unplaced);
    }
    assert_eq!(one("#50", &data, BOX[2]), Outcome::Matches);
    // Read in #20, which is before the part's #30, and so 25.4 times as large.
    assert_eq!(one("#50", &listed(6), BOX[1]), unplaced);
}

/// The part's values are of its main shape. One whose main shape has no triangle has those of
/// its only alternative; with two that have some, the file does not say which it means.
#[test]
fn a_part_s_values_are_of_its_main_shape_or_its_one_alternative() {
    let alternative = |id: u64, item: u64| {
        format!(
            "#{id}=TESSELLATED_SHAPE_REPRESENTATION('LOD',(#{item}),#5);\n\
             #{}=SHAPE_DEFINITION_REPRESENTATION(#13,#{id});\n\
             #{}=NAME_ATTRIBUTE('alternative shape representation',#{});\n",
            id + 1,
            id + 2,
            id + 1
        )
    };
    let curve = "#70=TESSELLATED_CURVE_SET('',#71,((1,2)));\n\
                 #71=COORDINATES_LIST('',2,((5.,0.,0.),(7.,0.,0.)));\n";
    let triangle = "#75=TRIANGULATED_SURFACE_SET('',#76,3,(),(),((1,2,3)));\n\
                    #76=COORDINATES_LIST('',3,((5.,0.,0.),(7.,0.,0.),(5.,2.,0.)));\n";
    let data = |shapes: &[String]| format!("{}{curve}{triangle}{}", solid(50), shapes.concat());
    let facets = BOX[0];
    let fine = [alternative(80, 50)];
    let both = [alternative(80, 50), alternative(85, 75)];
    assert_eq!(one("#70", &data(&fine), facets), Outcome::Matches);
    assert_eq!(one("#70", &data(&both), facets), not(Why::Alternatives));
    assert_eq!(
        one("#75", &data(&fine), facets),
        Outcome::Differs {
            stated: Value::Count(12),
            found: Value::Count(1)
        },
        "the main shape is the triangle"
    );
    // No triangle anywhere: the twelve the file states were lost.
    assert_eq!(
        one("#70", &data(&[]), facets),
        Outcome::Differs {
            stated: Value::Count(12),
            found: Value::Count(0)
        }
    );
}

/// A box is about what is shown. Where the file hides all meshes of the main shape it is that of the
/// only alternative, as it is where the main shape has none; the number of facets, which counts the
/// hidden ones, stays that of the main shape.
#[test]
fn a_box_is_not_of_a_main_shape_that_is_hidden() {
    let triangle = "#75=TRIANGULATED_SURFACE_SET('',#76,3,(),(),((1,2,3)));\n\
                    #76=COORDINATES_LIST('',3,((5.,0.,0.),(7.,0.,0.),(5.,2.,0.)));\n";
    let alternative = "#80=TESSELLATED_SHAPE_REPRESENTATION('LOD',(#75),#5);\n\
                       #81=SHAPE_DEFINITION_REPRESENTATION(#13,#80);\n\
                       #82=NAME_ATTRIBUTE('alternative shape representation',#81);\n";
    let hidden = "#90=STYLED_ITEM('',(),#50);\n#91=INVISIBILITY((#90));\n";
    let stated = [
        BOX[0],
        "CARTESIAN_POINT|bounding box corner point|(5.,0.,0.)",
        "CARTESIAN_POINT|bounding box corner point|(7.,2.,0.)",
    ];
    // The facets and the box, against the solid #50 and `entities`.
    let of = |entities: &str| {
        let data = solid(50) + triangle + entities + &property(100, 13, 5, &stated);
        let report = report(&part("#50", &data));
        [Kind::Facets, Kind::MeshBox].map(|kind| {
            let of: Vec<_> = said(&report).into_iter().filter(|a| a.1 == kind).collect();
            let [(On::Part(12), _, outcome)] = of[..] else {
                panic!("{report:?}")
            };
            outcome
        })
    };
    let right = Outcome::Matches;
    assert_eq!(of(&(alternative.to_owned() + hidden)), [right; 2]);
    assert_eq!(of(hidden), [right, not(Why::NoSize)]);
    let [facets, shown] = of(alternative);
    assert_eq!(facets, right);
    assert!(matches!(shown, Outcome::Differs { .. }), "{shown:?}");
}

/// An alternative of two representations that are one shape is one: the box in #80 and the
/// triangle in #85, related to it, have 13 facets.
#[test]
fn an_alternative_of_two_representations_is_one_shape() {
    let data = "#70=TESSELLATED_CURVE_SET('',#71,((1,2)));\n\
                #71=COORDINATES_LIST('',3,((5.,0.,0.),(7.,0.,0.),(5.,2.,0.)));\n\
                #75=TRIANGULATED_SURFACE_SET('',#71,3,(),(),((1,2,3)));\n\
                #80=TESSELLATED_SHAPE_REPRESENTATION('LOD',(#50),#5);\n\
                #81=SHAPE_DEFINITION_REPRESENTATION(#13,#80);\n\
                #82=NAME_ATTRIBUTE('alternative shape representation',#81);\n\
                #85=TESSELLATED_SHAPE_REPRESENTATION('',(#75),#5);\n\
                #86=SHAPE_REPRESENTATION_RELATIONSHIP('','',#80,#85);\n";
    let thirteen = "INTEGER_REPRESENTATION_ITEM|number of facets|13.";
    let data = solid(50) + data;
    assert_eq!(one("#70", &data, thirteen), Outcome::Matches);
}

/// A part with triangles whose file states none of their values is said to miss them, when the
/// caller gives the meshes; the file's outcome is still that it states nothing. Another mesh that
/// does not read takes nothing away from that; one with no other beside it says nothing.
#[test]
fn what_a_file_does_not_state_of_its_meshes_is_said() {
    let report = report(&part("#50", &solid(50)));
    assert_eq!(report.outcome(), Outcome::NotStated);
    let kinds: Vec<_> = report.answers.iter().map(|a| a.kind).collect();
    let missing = [Kind::Facets, Kind::MeshArea, Kind::MeshCentre];
    assert_eq!(kinds, missing);
    let broken = "#70=TRIANGULATED_SURFACE_SET('',#71,3,(),(),((1,2,9)));\n\
                  #71=COORDINATES_LIST('',3,((5.,0.,0.),(7.,0.,0.),(5.,2.,0.)));\n";
    for (items, missing) in [("#50,#70", &missing[..]), ("#70", &[])] {
        let missing: Vec<_> = (missing.iter())
            .map(|&kind| (On::Part(12), kind, Outcome::NotStated))
            .collect();
        assert_eq!(
            said(&self::report(&part(items, &(solid(50) + broken)))),
            missing
        );
    }
}

/// The writer states of a part's meshes what they measure: two boxes, the second of them the
/// first moved by (0, 0, 4), are 24 facets, 44 mm², the centre (0.5, 1, 3.5) and the box to
/// (1, 2, 7). All of it reads back and matches, and nothing is missing. The part is turned and
/// moved in an assembly, which changes nothing of its own values.
#[test]
fn what_is_written_of_meshes_reads_back_and_matches() {
    let mut second = mesh();
    for p in &mut second.positions {
        p.z += 4.0;
    }
    let opts = WriteOptions::default().with_meshes([mesh(), second]);
    let parts = [
        Part {
            name: "box",
            ..Part::default()
        },
        Part {
            name: "assembly",
            children: vec![Child {
                name: "one",
                ..Child::new(0, frame([5.0, 6.0, 7.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]))
            }],
            ..Part::default()
        },
    ];
    let written = run(|cx| write(&parts, 1, &opts, cx)).unwrap();
    let [v] = written.mesh_validation[..] else {
        panic!("{:?}", written.mesh_validation)
    };
    let MeshValidation {
        part,
        facets,
        area,
        centroid,
        bounding_box,
        ..
    } = v;
    assert_eq!((part, facets, area), (0, 24, Some(44.0)));
    assert_eq!(centroid, Some([0.5, 1.0, 3.5]));
    assert_eq!(bounding_box, Some([[0.0; 3], [1.0, 2.0, 7.0]]));
    let text = written.into_parts().0.text;
    assert!(text.contains("INTEGER_REPRESENTATION_ITEM('number of facets',24.)"));
    let report = report(&text);
    let meshes: Vec<_> = said(&report)
        .into_iter()
        .filter(|a| !matches!(a.1, Kind::Children | Kind::NotionalCentre))
        .map(|a| (a.1, a.2))
        .collect();
    let kinds = [
        Kind::Facets,
        Kind::MeshArea,
        Kind::MeshCentre,
        Kind::MeshBox,
    ];
    assert_eq!(meshes, kinds.map(|k| (k, Outcome::Matches)));
    assert_eq!(report.outcome(), Outcome::Matches);
    // A facet lost on the way shows.
    let lost = text.replace("'number of facets',24.", "'number of facets',25.");
    assert_ne!(lost, text);
    let (stated, found) = (Value::Count(25), Value::Count(24));
    assert_eq!(
        crate::report(&lost).outcome(),
        Outcome::Differs { stated, found }
    );
}

/// Beside its exact body a mesh has values of its own, of the part and, where they are asked
/// for, of the mesh by itself; without validation there are none.
#[test]
fn a_mesh_beside_its_body_has_values_of_its_own() {
    let body = block([1.0, 2.0, 3.0]);
    let part = || Part {
        name: "box",
        bodies: vec![Body::new("body", &body)],
        ..Part::default()
    };
    let mut opts = WriteOptions::default().with_meshes([mesh()]);
    opts.item_validation = ItemValidation::ALL;
    let report = report(&file(&[part()], &opts));
    assert_eq!(report.outcome(), Outcome::Matches);
    let of = |kind: Kind| {
        let answers = report.answers.iter().filter(|a| a.kind == kind);
        answers.map(|a| (a.on, a.outcome)).collect::<Vec<_>>()
    };
    for kind in [Kind::Facets, Kind::MeshArea, Kind::MeshCentre] {
        let [(On::Aspect(_), a), (On::Part(_), b)] = of(kind)[..] else {
            panic!("{kind:?}: {:?}", of(kind))
        };
        assert_eq!([a, b], [Outcome::Matches; 2]);
    }
    assert_eq!(of(Kind::MeshBox).len(), 1, "of the part alone");
    assert_eq!(of(Kind::Volume).len(), 2);
    let none = file(&[part()], &opts.without_validation());
    assert!(!none.contains("validation property"));
}

/// A triangle 1000 mm long and 1e-10 mm high has 5e-8 mm² of area, of which rounding may take some
/// percent: nothing is said of the 5e-8 a file states, nor of its centre, and 1 mm² is wrong.
/// Written, both are left out and listed, and the number is stated.
#[test]
fn an_area_that_rounding_decides_is_not_compared_and_not_written() {
    let data = "#50=TESSELLATED_SHELL('',(#51),$);\n\
                #51=TRIANGULATED_FACE('',#52,3,(),$,(),((1,2,3)));\n\
                #52=COORDINATES_LIST('',3,((0.,0.,0.),(1000.,0.,0.),(1000.,1.E-10,0.)));\n";
    let area = |a: &str| {
        format!("MEASURE_REPRESENTATION_ITEM|tessellated surface area|AREA_MEASURE({a}),#42")
    };
    assert_eq!(one("#50", data, &area("5.E-08")), not(Why::Uncertain));
    assert!(matches!(
        one("#50", data, &area("1.")),
        Outcome::Differs { .. }
    ));
    let centre = "CARTESIAN_POINT|tessellated surface centre point|(666.6666666667,0.,0.)";
    assert_eq!(one("#50", data, centre), not(Why::Uncertain));

    let thin = Mesh::new(
        "thin",
        vec![
            Point3::ORIGIN,
            Point3::new(1000.0, 0.0, 0.0),
            Point3::new(1000.0, 1e-10, 0.0),
        ],
        vec![MeshFace::new(vec![[0, 1, 2]])],
    );
    let parts = [Part {
        name: "thin",
        ..Part::default()
    }];
    let opts = WriteOptions::default().with_meshes([thin]);
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let left: Vec<_> = w.omitted.iter().collect();
    let [
        (
            0,
            Omitted::MeshValue {
                mesh: None,
                kind: Kind::MeshArea,
                error,
            },
        ),
        (
            0,
            Omitted::MeshValue {
                mesh: None,
                kind: Kind::MeshCentre,
                ..
            },
        ),
    ] = left[..]
    else {
        panic!("{left:?}")
    };
    assert!(*error > 1e-9 && *error < 5e-8, "{error}");
    let [v] = &w.mesh_validation[..] else {
        panic!()
    };
    assert_eq!((v.facets, v.area, v.centroid), (1, None, None));
    let text = w.into_parts().0.text;
    assert!(!text.contains("tessellated surface"));
    let report = report(&text);
    let on = |kind| report.answers.iter().find(|a| a.kind == kind).unwrap();
    assert_eq!(on(Kind::Facets).outcome, Outcome::Matches);
    assert_eq!(on(Kind::MeshArea).outcome, Outcome::NotStated);
}

/// PF9211: a mesh whose value is left out of its part's file is named by its place among all
/// handed in, there the second.
#[test]
fn a_value_left_out_of_a_part_s_file_names_its_mesh() {
    let unit = block([1.0; 3]);
    let parts = [("one", 1.0), ("two", 1e-10)].map(|(name, height)| {
        let part = Part {
            name,
            bodies: vec![Body::new("body", &unit)],
            ..Part::default()
        };
        let corners = [[0.0, 0.0], [1000.0, 0.0], [1000.0, height]];
        let corners = corners.map(|[x, y]| Point3::new(x, y, 0.0)).to_vec();
        let mesh = Mesh::new(name, corners, vec![MeshFace::new(vec![[0, 1, 2]])]);
        (part, mesh)
    });
    let [(mut one, wide), (two, mut thin)] = parts;
    one.children = vec![Child::new(
        1,
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
    )];
    let parts = [one, two];
    thin.part = 1;
    let mut opts = WriteOptions::default().with_meshes([wide, thin]);
    opts.item_validation.meshes = true;
    let names = FileNames::of_parts("root.stp", &parts);
    let f = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    let left = |w: &Written| {
        let left = w.omitted.iter().map(|(part, o)| match o {
            Omitted::MeshValue { mesh, kind, .. } => (*part, *mesh, *kind),
            other => panic!("{other:?}"),
        });
        left.collect::<Vec<_>>()
    };
    let [one, two] = &f.parts[..] else {
        panic!("{} files", f.parts.len())
    };
    assert_eq!((left(&f.structure), left(&one.written)), (vec![], vec![]));
    let (area, centre) = (Kind::MeshArea, Kind::MeshCentre);
    let of = |mesh| [(0, mesh, area), (0, mesh, centre)];
    assert_eq!(left(&two.written), [of(Some(1)), of(None)].concat());
}

/// A part that stands 1e12 mm out has its mapped box 10 mm along x of its origin, to some thousandths
/// of a millimetre: that is more than the limit, so its centre is not compared. One 5 mm off is
/// wrong all the same. The area does not go by the place.
#[test]
fn a_mapped_mesh_of_a_part_far_out_is_compared_as_well_as_it_is_known() {
    let copy = mapped(60, 20, 62);
    let data = format!(
        "{}{FRAMES}{copy}#20=TESSELLATED_SHAPE_REPRESENTATION('',(#50),#5);\n",
        solid(50)
    );
    let far = |item: &str| {
        let text = part("#60", &format!("{data}{}", property(100, 13, 5, &[item])));
        let mut o = open(&text);
        let out = |x: f64| frame([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]).to_affine();
        let tree = &mut o.import.read.products;
        tree.instances[0].world = World::Placed(out(1e12));
        tree.meshes[0].world = World::Placed(out(1e12 + 10.0));
        let report = compare(&o.ex, &found(&o));
        let mut stated = report
            .answers
            .iter()
            .filter(|a| a.outcome != Outcome::NotStated);
        stated.next().unwrap().outcome
    };
    let centre =
        |x: f64| format!("CARTESIAN_POINT|tessellated surface centre point|({x:?},1.,1.5)");
    assert_eq!(far(&centre(10.5)), not(Why::Uncertain));
    assert!(matches!(far(&centre(15.5)), Outcome::Differs { .. }));
    assert_eq!(far(BOX[1]), Outcome::Matches);
}

/// `x` as a file has it: with a point, and `E` before the exponent.
fn real(x: f64) -> String {
    match format!("{x:?}").split_once('e') {
        Some((digits, exponent)) => {
            let point = if digits.contains('.') { "" } else { "." };
            format!("{digits}{point}E{exponent}")
        }
        None => format!("{x:?}"),
    }
}

/// #50 of `points`: one triangle of three, one segment of two.
fn drawn(points: &[[f64; 3]]) -> String {
    let list: Vec<_> = points
        .iter()
        .map(|p| format!("({})", p.map(real).join(",")))
        .collect();
    let n = list.len();
    let list = format!("#52=COORDINATES_LIST('',{n},({}));\n", list.join(","));
    let shape = if n == 3 {
        "#50=TESSELLATED_SHELL('',(#51),$);\n#51=TRIANGULATED_FACE('',#52,3,(),$,(),((1,2,3)));\n"
    } else {
        "#50=TESSELLATED_CURVE_SET('',#52,((1,2)));\n"
    };
    format!("{shape}{list}")
}

/// `data` with #60, a copy of #50 moved by `by`.
fn copied(data: &str, by: [f64; 3]) -> String {
    let by = format!("({})", by.map(real).join(","));
    let frames = FRAMES.replace("(10.,0.,0.)", &by);
    let list = "#20=TESSELLATED_SHAPE_REPRESENTATION('',(#50),#5);\n";
    format!("{data}{frames}{}{list}", mapped(60, 20, 62))
}

fn number(what: &str, x: f64) -> String {
    let (kind, unit) = match what {
        "tessellated surface area" => ("AREA_MEASURE", 42),
        _ => ("LENGTH_MEASURE", 1),
    };
    let x = real(x);
    format!("MEASURE_REPRESENTATION_ITEM|{what}|{kind}({x}),#{unit}")
}

/// A triangle with two legs of 2^-26 mm at a right angle that a mapped item moves by 2^28 mm along
/// x and y: its corners round to one place there, and it still has the area 2^-53 mm² and not
/// none. So has a needle 1 mm long whose short side is lost the area 2^-27 mm², and a segment of
/// 2^-26 mm its length.
#[test]
fn a_small_mesh_moved_far_out_keeps_its_size() {
    let (d, far) = (1.0 / 67_108_864.0, 268_435_456.0);
    let o = [0.0; 3];
    let area = "tessellated surface area";
    let length = "tessellated curve length";
    for (points, what, size) in [
        (vec![o, [d, 0.0, 0.0], [0.0, d, 0.0]], area, d * d / 2.0),
        (vec![o, [1.0, 0.0, 0.0], [1.0, d, 0.0]], area, d / 2.0),
        (vec![o, [d, 0.0, 0.0]], length, d),
    ] {
        let data = copied(&drawn(&points), [far, far, 0.0]);
        let of = |x: f64| one("#60", &data, &number(what, x));
        assert_eq!(of(size), Outcome::Matches, "{points:?}");
        for wrong in [0.0, 1.01 * size] {
            let said = of(wrong);
            assert!(matches!(said, Outcome::Differs { .. }), "{wrong}: {said:?}");
        }
    }
}

/// The triangle (0,0,10), (d,0,10), (0,d,10) with d = 2^-533 mm has an area of 128 times the
/// smallest number there is, and a third of it is no such number: the centre worked out with it is
/// at 10.08 and not at 10. A segment of three smallest numbers has a half that is none, and its
/// centre came to 13.3. Neither size nor centre is compared, where they are or moved, and the
/// number of facets and of segments is. The writer leaves the area and the centre out, says so,
/// and states the number and the box.
#[test]
fn a_mesh_too_small_for_its_products_has_no_size() {
    let d = f64::from_bits((1023 - 533) << 52);
    let short = 3.0 * f64::from_bits(1);
    let points = [[0.0, 0.0, 10.0], [d, 0.0, 10.0], [0.0, d, 10.0]];
    let line = [[0.0, 0.0, 10.0], [short, 0.0, 10.0]];
    for (points, kind, count, what, size) in [
        (
            &points[..],
            "surface",
            "facets",
            "tessellated surface area",
            d * d / 2.0,
        ),
        (
            &line[..],
            "curve",
            "segments",
            "tessellated curve length",
            short,
        ),
    ] {
        let data = copied(&drawn(points), [5.0, 0.0, 0.0]);
        for (item, x) in [("#50", 0.0), ("#60", 5.0)] {
            let of = |stated: &str| one(item, &data, stated);
            let centre = format!("CARTESIAN_POINT|tessellated {kind} centre point|({x:?},0.,10.)");
            assert_eq!(of(&centre), not(Why::Uncertain), "{kind} {item}");
            assert_eq!(
                of(&number(what, size)),
                not(Why::Uncertain),
                "{kind} {item}"
            );
            let count = format!("INTEGER_REPRESENTATION_ITEM|number of {count}|1.");
            assert_eq!(of(&count), Outcome::Matches, "{kind} {item}");
        }
    }

    let corners = points.map(|[x, y, z]| Point3::new(x, y, z)).to_vec();
    let small = Mesh::new("small", corners, vec![MeshFace::new(vec![[0, 1, 2]])]);
    let parts = [Part {
        name: "small",
        ..Part::default()
    }];
    let opts = WriteOptions::default().with_meshes([small]);
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let left = w.omitted.iter().map(|(_, o)| match o {
        Omitted::MeshValue { mesh, kind, .. } => (*mesh, *kind),
        other => panic!("{other:?}"),
    });
    let left: Vec<_> = left.collect();
    assert_eq!(left, [(None, Kind::MeshArea), (None, Kind::MeshCentre)]);
    let v = &w.mesh_validation[0];
    assert_eq!((v.facets, v.area, v.centroid), (1, None, None));
    assert!(v.bounding_box.is_some());
}

/// The only outcome of `item`, stated of the part of #50 in `data`: its file in metres where
/// `metres`, and points compared to within `near` mm.
#[track_caller]
fn to_within(data: &str, item: &str, metres: bool, near: f64) -> Outcome {
    let mut text = part("#50", &format!("{data}{}", property(100, 13, 5, &[item])));
    if metres {
        text = text.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.METRE.)");
    }
    let mut limits = Limits::PRACTICE;
    limits.mesh_point = Near::new(near, 0.0);
    only(&text, limits)
}

/// The only outcome a file has at `limits`.
#[track_caller]
fn only(text: &str, limits: Limits) -> Outcome {
    let o = open(text);
    let report = compare(&o.ex, &found(&o).within(limits));
    let stated = |a: &&Answer| a.outcome != Outcome::NotStated;
    let stated: Vec<_> = report.answers.iter().filter(stated).collect();
    let [only] = stated[..] else {
        panic!("{stated:?}")
    };
    only.outcome
}

fn centre(kind: &str, at: [f64; 3]) -> String {
    let at = at.map(real).join(",");
    format!("CARTESIAN_POINT|tessellated {kind} centre point|({at})")
}

/// In a file in metres a segment from x = 2^19 to 2^-33 further on has ends that are numbers, and
/// they are not in millimetres: the length comes out 2.4 % too long. The file's right length is
/// not said to differ, nor the area of a triangle with two such sides, nor either's centre at a
/// limit of 1e-9 mm. The counts match, and a size that is wrong by far more differs. At the
/// origin the same shapes are known, right and wrong.
#[test]
fn what_the_unit_takes_of_a_small_mesh_is_not_a_difference() {
    let d = 1.0 / 8_589_934_592.0;
    for (x, known) in [(524_288.0, false), (0.0, true)] {
        let (o, a, b) = ([x, x, 0.0], [x + d, x, 0.0], [x, x + d, 0.0]);
        let third = x + d / 3.0;
        for (points, kind, count, what, size, middle) in [
            (
                vec![o, a],
                "curve",
                "segments",
                "tessellated curve length",
                d,
                [x + d / 2.0, x, 0.0],
            ),
            (
                vec![o, a, b],
                "surface",
                "facets",
                "tessellated surface area",
                d * d / 2.0,
                [third, third, 0.0],
            ),
        ] {
            let data = drawn(&points);
            let of = |item: &str| to_within(&data, item, true, 1e-9);
            let right = if known {
                Outcome::Matches
            } else {
                not(Why::Uncertain)
            };
            assert_eq!(of(&number(what, size)), right, "{kind} {x}");
            assert_eq!(of(&centre(kind, middle)), right, "{kind} {x}");
            let count = format!("INTEGER_REPRESENTATION_ITEM|number of {count}|1.");
            assert_eq!(of(&count), Outcome::Matches, "{kind} {x}");
            let far = of(&number(what, 1e6 * size));
            assert!(
                matches!(far, Outcome::Differs { .. }),
                "{kind} {x}: {far:?}"
            );
            if known {
                let wrong = of(&number(what, 1.01 * size));
                assert!(
                    matches!(wrong, Outcome::Differs { .. }),
                    "{kind}: {wrong:?}"
                );
            }
        }
    }
}

/// A segment of 2^-26 mm that a placement of its own moves 2^28 mm along x has both ends at one
/// point there: the file's length is not said to differ. Moved out and back by two placements it
/// keeps its length, and that is known; the 2^-26 mm that a third one around them moves it are
/// lost, so at a limit of 1e-9 mm its centre is not compared.
#[test]
fn what_a_placement_takes_of_a_small_mesh_is_not_a_difference() {
    let (d, far) = (1.0 / 67_108_864.0, 268_435_456.0);
    let moved = |id: u64, by: u64, item: u64| {
        format!(
            "#{id}=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#{by})\
             REPRESENTATION_ITEM('')TESSELLATED_GEOMETRIC_SET((#{item}))TESSELLATED_ITEM());\n"
        )
    };
    let place = |id: u64, x: [f64; 3]| {
        let (x, point) = (x.map(real).join(","), id + 1);
        format!("#{id}=AXIS2_PLACEMENT_3D('',#{point},$,$);\n#{point}=CARTESIAN_POINT('',({x}));\n")
    };
    let segment = drawn(&[[0.0; 3], [d, 0.0, 0.0]]).replace("#50=", "#54=");
    let length = |data: &str, x: f64| {
        let item = number("tessellated curve length", x);
        to_within(data, &item, false, 1e-9)
    };

    let out = [
        moved(50, 72, 54),
        segment.clone(),
        place(72, [far, 0.0, 0.0]),
    ]
    .concat();
    assert_eq!(length(&out, d), not(Why::Uncertain));
    assert!(matches!(length(&out, 1e6 * d), Outcome::Differs { .. }));

    let back = [
        moved(50, 70, 51),
        moved(51, 74, 53),
        moved(53, 72, 54),
        segment,
        place(70, [d, 0.0, 0.0]),
        place(74, [far, 0.0, 0.0]),
        place(72, [-far, 0.0, 0.0]),
    ]
    .concat();
    assert_eq!(length(&back, d), Outcome::Matches);
    assert!(matches!(length(&back, 1.01 * d), Outcome::Differs { .. }));
    let middle = centre("curve", [1.5 * d, 0.0, 0.0]);
    assert_eq!(to_within(&back, &middle, false, 1e-9), not(Why::Uncertain));
}

/// A set #`id` of #`item`, put by placement #`by`.
fn put(id: u64, by: u64, item: u64) -> String {
    format!(
        "#{id}=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#{by})\
         REPRESENTATION_ITEM('')TESSELLATED_GEOMETRIC_SET((#{item}))TESSELLATED_ITEM());\n"
    )
}

/// The point #`id` + 1 and the directions #`id` + 2 and on, of those that are given.
fn directions(id: u64, at: [f64; 3], of: [Option<[f64; 3]>; 3]) -> (String, [String; 3]) {
    let list = |x: [f64; 3]| x.map(real).join(",");
    let mut data = format!("#{}=CARTESIAN_POINT('',({}));\n", id + 1, list(at));
    let mut k = id + 1;
    let names = of.map(|x| {
        k += 1;
        x.map_or_else(
            || "$".to_owned(),
            |x| {
                writeln!(data, "#{k}=DIRECTION('',({}));", list(x)).unwrap();
                format!("#{k}")
            },
        )
    });
    (data, names)
}

/// The placement #`id` at `at` with the axis and the reference direction `of`.
fn axes(id: u64, at: [f64; 3], of: [Option<[f64; 3]>; 2]) -> String {
    let [z, x] = of;
    let (data, [z, x, _]) = directions(id, at, [z, x, None]);
    format!("{data}#{id}=AXIS2_PLACEMENT_3D('',#{},{z},{x});\n", id + 1)
}

/// The operator #`id` at the origin with `axis1`, `axis2` and `axis3` `of`.
fn operator(id: u64, of: [Option<[f64; 3]>; 3]) -> String {
    let (data, [x, y, z]) = directions(id, [0.0; 3], of);
    let point = id + 1;
    format!("{data}#{id}=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',{x},{y},#{point},1.,{z});\n")
}

/// (1,1,1) and (1,1+d,1+2d): the part of the second square to the first is along (-1,0,1). In
/// units of rounding they are 1/d times farther from known than two that are square.
fn nearly_one(d: f64) -> [Option<[f64; 3]>; 2] {
    [Some([1.0; 3]), Some([1.0, 1.0 + d, 1.0 + 2.0 * d])]
}

const LENGTH: &str = "tessellated curve length";

/// `right` is not said to differ and neither matches, as nothing nearer than its limit is known;
/// the count of the segment and its length do, and what is far off differs.
#[track_caller]
fn unknown(data: &str, right: [f64; 3], length: f64) {
    let of = |item: &str| to_within(data, item, false, 1e-9);
    assert_eq!(of(&centre("curve", right)), not(Why::Uncertain));
    let far = of(&centre("curve", right.map(|x| x + 100.0)));
    assert!(matches!(far, Outcome::Differs { .. }), "{far:?}");
    assert_eq!(of(&number(LENGTH, length)), Outcome::Matches);
    let count = "INTEGER_REPRESENTATION_ITEM|number of segments|1.";
    assert_eq!(of(count), Outcome::Matches);
}

/// At the same limit `right` matches, and 1e-7 mm beside it differs.
#[track_caller]
fn known(data: &str, right: [f64; 3]) {
    let of = |at: [f64; 3]| to_within(data, &centre("curve", at), false, 1e-9);
    assert_eq!(of(right), Outcome::Matches);
    let [x, y, z] = right;
    let beside = of([x, y + 1e-7, z]);
    assert!(matches!(beside, Outcome::Differs { .. }), "{beside:?}");
}

/// The segment (0,0,0) to (2,0,0) in an item placed by two directions that are nearly one: with
/// d = 2^-33 its centre (-1/√2, 0, 1/√2) was found 5e-7 mm away and said to differ, at 2^-25 too.
/// Its length and count stand; the box from (-√2,0,0) to (0,0,√2) is not known either. With (1,0,0) for the second it is at (2,-1,-1)/√6 and known.
#[test]
fn a_placement_by_directions_that_are_nearly_one_says_little_of_the_place() {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let segment = drawn(&[[0.0; 3], [2.0, 0.0, 0.0]]).replace("#50=", "#54=");
    let data = |of| [put(50, 72, 54), segment.clone(), axes(72, [0.0; 3], of)].concat();
    for k in [25, 33] {
        let d = 1.0 / f64::from(1 << 15) / f64::from(1 << (k - 15));
        unknown(&data(nearly_one(d)), [-half, 0.0, half], 2.0);
        let corner = |x: f64, z: f64| {
            let (x, z) = (real(x), real(z));
            format!("CARTESIAN_POINT|bounding box corner point|({x},0.,{z})")
        };
        let corners = [corner(-2.0 * half, 0.0), corner(0.0, 2.0 * half)];
        let ends = property(100, 13, 5, &[&corners[0], &corners[1]]);
        let mut limits = Limits::PRACTICE;
        limits.mesh_point = Near::new(1e-9, 0.0);
        let text = part("#50", &format!("{}{ends}", data(nearly_one(d))));
        assert_eq!(only(&text, limits), not(Why::Uncertain));
    }
    let sixth = 1.0 / 6.0_f64.sqrt();
    let square = [Some([1.0; 3]), Some([1.0, 0.0, 0.0])];
    known(&data(square), [2.0 * sixth, -sixth, -sixth]);
}

/// The same directions, and in them a second item 2 mm along their x with a segment of 2e-6 mm
/// about its origin: what the directions are off by moves that origin, however small the segment
/// is. The centre is at √2 (-1, 0, 1).
#[test]
fn directions_that_are_nearly_one_move_the_places_in_them() {
    let two = std::f64::consts::SQRT_2;
    let data = |of, at: f64| {
        [
            put(50, 72, 53),
            put(53, 82, 54),
            drawn(&[[-1e-6, 0.0, 0.0], [1e-6, 0.0, 0.0]]).replace("#50=", "#54="),
            axes(72, [0.0; 3], of),
            axes(82, [at, 0.0, 0.0], [None; 2]),
        ]
        .concat()
    };
    let near = nearly_one(1.0 / 8_589_934_592.0);
    unknown(&data(near, 2.0), [-two, 0.0, two], 2e-6);
    // At the origin the segment has nowhere to be moved to.
    let there = centre("curve", [0.0; 3]);
    assert_eq!(
        to_within(&data(near, 0.0), &there, false, 1e-9),
        Outcome::Matches
    );
    let sixth = 2.0 / 6.0_f64.sqrt();
    let square = [Some([1.0; 3]), Some([1.0, 0.0, 0.0])];
    known(&data(square, 2.0), [2.0 * sixth, -sixth, -sixth]);
}

/// An axis of (1,1e-13,0) without a reference direction: the standard takes X, whose part square to
/// it is along (0,-1,0), and the reader takes the axis for X and then Y, the other way. For X
/// itself the standard takes Y as well.
#[test]
fn an_axis_beside_x_with_no_reference_leaves_the_place_uncertain() {
    let segment = drawn(&[[0.0; 3], [2.0, 0.0, 0.0]]).replace("#50=", "#54=");
    let data = |y: f64| {
        let of = [Some([1.0, y, 0.0]), None];
        [put(50, 72, 54), segment.clone(), axes(72, [0.0; 3], of)].concat()
    };
    unknown(&data(1e-13), [0.0, -1.0, 0.0], 2.0);
    known(&data(0.0), [0.0, 1.0, 0.0]);
}

/// The copy #50 of the segment `points` by a mapped item from `origin` to `target`, the text of the
/// placements #64 and #72.
fn copy_of(points: [[f64; 3]; 2], origin: &str, target: &str) -> String {
    let list = "#20=TESSELLATED_SHAPE_REPRESENTATION('',(#54),#5);\n";
    let segment = drawn(&points).replace("#50=", "#54=");
    [&mapped(50, 20, 72), list, &segment, origin, target].concat()
}

/// A mapped item is put by such directions as well: by those of its target, by those of the
/// map's origin, whose inverse takes the segment along (-1,0,1) onto x, and by those of an operator,
/// whose axes are not made square again.
#[test]
fn a_mapped_mesh_put_by_directions_that_are_nearly_one_is_uncertain() {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let two = std::f64::consts::SQRT_2;
    let near = nearly_one(1.0 / 8_589_934_592.0);
    let square = [Some([1.0; 3]), Some([1.0, 0.0, 0.0])];
    let along = [[0.0; 3], [2.0, 0.0, 0.0]];
    let at_origin = |id| axes(id, [0.0; 3], [None; 2]);
    let place = |id, of| axes(id, [0.0; 3], of);
    let by = |[z, x]: [Option<[f64; 3]>; 2]| operator(72, [x, None, z]);

    let across = [-half, 0.0, half];
    unknown(
        &copy_of(along, &at_origin(64), &place(72, near)),
        across,
        2.0,
    );
    unknown(&copy_of(along, &at_origin(64), &by(near)), across, 2.0);
    let back = [[0.0; 3], [-two, 0.0, two]];
    let onto_x = copy_of(back, &place(64, near), &at_origin(72));
    unknown(&onto_x, [1.0, 0.0, 0.0], 2.0);

    let sixth = 1.0 / 6.0_f64.sqrt();
    let there = [2.0 * sixth, -sixth, -sixth];
    known(&copy_of(along, &at_origin(64), &place(72, square)), there);
    known(&copy_of(along, &at_origin(64), &by(square)), there);
    let back = [[0.0; 3], there.map(|x| 2.0 * x)];
    let onto_x = copy_of(back, &place(64, square), &at_origin(72));
    known(&onto_x, [1.0, 0.0, 0.0]);

    // Nearer still, an operator's axes are so far from square that a length is not known either.
    let near = nearly_one(1.0 / 68_719_476_736.0);
    let of = |data: &str| to_within(data, &number(LENGTH, 2.0), false, 1e-9);
    let copy = copy_of(along, &at_origin(64), &by(near));
    assert_eq!(of(&copy), not(Why::Uncertain));
    let copy = copy_of(along, &at_origin(64), &place(72, near));
    assert_eq!(of(&copy), Outcome::Matches);
}

/// The numbers of user attributes and of PMI records are counts: in a file whose mesh has no known
/// length they are judged all the same. The part has one attribute, a text, and no datum; a file that
/// states two attributes differs.
#[test]
fn an_uncertain_mesh_leaves_the_numbers_of_attributes_and_pmi_judged() {
    let near = nearly_one(1.0 / 68_719_476_736.0);
    let turned = operator(72, [near[1], None, near[0]]);
    let along = [[0.0; 3], [2.0, 0.0, 0.0]];
    let copy = copy_of(along, &axes(64, [0.0; 3], [None; 2]), &turned);
    let attribute = "#200=GENERAL_PROPERTY('','finish',$);\n\
                     #201=PROPERTY_DEFINITION('finish','',#12);\n#202=REPRESENTATION('',(#203),#5);\n\
                     #203=DESCRIPTIVE_REPRESENTATION_ITEM('','matt');\n\
                     #204=PROPERTY_DEFINITION_REPRESENTATION(#201,#202);\n\
                     #205=GENERAL_PROPERTY_ASSOCIATION('','',#200,#201);\n";
    let of = |id, of, name: &str, items: &[&str]| {
        let name = format!("'{name} validation property'");
        property(id, of, 5, items).replace("'tessellated validation property'", &name)
    };
    let (on, texts) = (AttributeCount::Part, AttributeCount::Text);
    let count = |name: &str, n: u64| format!("INTEGER_REPRESENTATION_ITEM|{name}|{n}.");
    for n in [1, 2] {
        let numbers = [count(on.name(), n), count(texts.name(), 1)];
        let entities = [
            copy.as_str(),
            attribute,
            &of(100, 13, "tessellated", &[&number(LENGTH, 2.0)]),
            &of(300, 12, "attribute", &[&numbers[0], &numbers[1]]),
            &of(400, 13, "pmi", &[&count(Count::Datums.name(), 0)]),
        ];
        let o = open(&part("#50", &entities.concat()));
        let attributes = attributes::read(&o.ex, &attributes::Limits::default());
        let records = pmi::read(&o.ex);
        let found = found(&o).attributes(&attributes).pmi(&records);
        let mut limits = Limits::PRACTICE;
        limits.mesh_point = Near::new(1e-9, 0.0);
        let mut answers = said(&compare(&o.ex, &found.within(limits)));
        answers.retain(|a| a.2 != Outcome::NotStated);
        let first = if n == 1 {
            Outcome::Matches
        } else {
            let (stated, found) = (Value::Count(n), Value::Count(1));
            Outcome::Differs { stated, found }
        };
        let said = [
            (Kind::CurveLength, not(Why::Uncertain)),
            (Kind::Attributes(on), first),
            (Kind::Attributes(texts), Outcome::Matches),
            (Kind::Pmi(Count::Datums), Outcome::Matches),
        ];
        assert_eq!(answers, said.map(|(kind, is)| (On::Part(12), kind, is)));
    }
}

/// The operator #`id` of `scale` with X, Y and Z of its own.
fn scaled(id: u64, scale: f64) -> String {
    operator(id, [None; 3]).replace(",1.,", &format!(",{},", real(scale)))
}

/// How many meshes and bodies the tree of `data` places, with a body beside the mesh #54.
fn placed(data: &str) -> [usize; 2] {
    let units = "GLOBAL_UNIT_ASSIGNED_CONTEXT((#1";
    let text = part("#50", data)
        .replace("('',(#54),#5)", "('',(#54,#95),#5)")
        .replace(&format!("{units}))"), &format!("{units},#7))"))
        .replace(
            "ENDSEC;\nEND-ISO",
            "#7=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
             #95=MANIFOLD_SOLID_BREP('',#96);\n#96=CLOSED_SHELL('',());\nENDSEC;\nEND-ISO",
        );
    assert!(text.contains("(#54,#95)"));
    let o = open(&text);
    let tree = &o.import.read.products;
    [tree.meshes.len(), tree.placed.len()]
}

/// An operator of a scale of 1e-13 places what it copies, a mesh and a body, as one of 1 does: its
/// directions are read before they are scaled. So does one in another that undoes it, and the
/// segment along Y has its length and centre then.
#[test]
fn a_copy_of_any_scale_is_placed() {
    let list = |id: u64, items: &str| {
        format!("#{id}=TESSELLATED_SHAPE_REPRESENTATION('',({items}),#5);\n")
    };
    let shapes = [
        drawn(&[[0.0; 3], [0.0, 2.0, 0.0]]).replace("#50=", "#54="),
        axes(64, [0.0; 3], [None; 2]),
    ]
    .concat();
    for scale in [1.0, 1e-11, 1e-13, 1e-30, 1e13] {
        let one = [
            mapped(50, 20, 72),
            list(20, "#54"),
            scaled(72, scale),
            shapes.clone(),
        ];
        assert_eq!(placed(&one.concat()), [1, 1], "{scale:e}");

        let two = [
            mapped(50, 20, 72),
            list(20, "#150"),
            mapped(150, 22, 172),
            list(22, "#54"),
            scaled(72, scale),
            scaled(172, 1.0 / scale),
            shapes.clone(),
        ]
        .concat();
        assert_eq!(placed(&two), [1, 1], "{scale:e}");
        known(&two, [0.0, 1.0, 0.0]);
        let length = to_within(&two, &number(LENGTH, 2.0), false, 1e-9);
        assert_eq!(length, Outcome::Matches, "{scale:e}");
    }
}

/// An operator with X and Z along the axes and (1,e,0) for the second axis, whose part square to
/// them is Y or, with e below 0, -Y. The reader takes Z x X for one below 1e-12, the other way: a
/// segment of 2 mm along it is then not said to differ from its right centre (0,-1,0). Its mesh is
/// placed whatever is known of it. In the plane as it is written, or clearly on the side of
/// Z x X, the axis is known.
#[test]
fn an_operator_that_may_be_mirrored_leaves_the_place_uncertain() {
    let along = [[0.0; 3], [0.0, 2.0, 0.0]];
    let data = |x: [f64; 3], y: [f64; 3], z: [f64; 3]| {
        let target = operator(72, [Some(x), Some(y), Some(z)]);
        copy_of(along, &axes(64, [0.0; 3], [None; 2]), &target)
    };
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    for y in [
        [1.0, -5e-13, 0.0],
        [1.0, -9e-13, 0.0],
        [1.0, -1e-15, 0.0],
        [0.0, -5e-13, 0.0],
    ] {
        let data = data(x, y, z);
        assert_eq!(placed(&data), [1, 1], "{y:?}");
        for at in [-1.0, 1.0] {
            let of = to_within(&data, &centre("curve", [0.0, at, 0.0]), false, 1e-9);
            assert_eq!(of, not(Why::Uncertain), "{y:?} {at}");
        }
        let far = to_within(&data, &centre("curve", [0.0, 100.0, 0.0]), false, 1e-9);
        assert!(matches!(far, Outcome::Differs { .. }), "{y:?}: {far:?}");
        let length = to_within(&data, &number(LENGTH, 2.0), false, 1e-9);
        assert_eq!(length, Outcome::Matches, "{y:?}");
    }
    for (e, at) in [(-1.0, -1.0), (1.0, 1.0), (5e-13, 1.0), (0.0, 1.0)] {
        let data = data(x, [1.0, e, 0.0], z);
        assert_eq!(placed(&data), [1, 1], "{e:e}");
        known(&data, [0.0, at, 0.0]);
    }
    // In one plane by a product that rounds to it, and not by what is written.
    let (u, v) = ([1.0, 1.0, 1.0], [1.0, -1.0, 0.0]);
    let data = data(v, [2.0, 0.0, 1.0], u);
    assert_eq!(placed(&data), [1, 1]);
    let of = to_within(&data, &centre("curve", [0.0; 3]), false, 1e-9);
    assert_eq!(of, not(Why::Uncertain));
}

/// The text of an operator of the id it is given.
type Target = fn(u64) -> String;

/// #54 on `points` in mapped items in each other, to the operators `chain`, the outermost first.
fn chained(points: &[[f64; 3]], chain: &[Target]) -> String {
    let mut data = drawn(points).replace("#5", "#105").replace("#1050", "#54");
    data += &axes(64, [0.0; 3], [None; 2]);
    let last = chain.len() as u64;
    for (k, target) in (1..).zip(chain) {
        let next = if k == last { 54 } else { 100 * k + 50 };
        data += &mapped(100 * k - 50, 18 + 2 * k, 100 * k - 28);
        let list = format!("(#{next})");
        writeln!(
            data,
            "#{}=TESSELLATED_SHAPE_REPRESENTATION('',{list},#5);",
            18 + 2 * k
        )
        .unwrap();
        data += &target(100 * k - 28);
    }
    data
}

/// The operator #`id` with Z, X along (1,1,0) and (1,1+e,0) for its second axis.
fn leaning(id: u64, e: f64) -> String {
    let y = [1.0, 1.0 + e, 0.0];
    operator(id, [Some([1.0, 1.0, 0.0]), Some(y), Some([0.0, 0.0, 1.0])])
}

/// The operator #`id` that stretches Y twice.
fn stretching(id: u64) -> String {
    let name = "CARTESIAN_TRANSFORMATION_OPERATOR_3D";
    format!(
        "#{id}={name}_NON_UNIFORM('','',$,$,#{0},1.,$,2.,1.);\n#{0}=CARTESIAN_POINT('',(0.,0.,0.));\n",
        id + 1
    )
}

/// The segment (0,0,0) to (1,1,0), and the triangle of it and (0,0,1) with half its length for an
/// area. An operator that may be mirrored puts them along X or along Y, and one around it that
/// stretches Y makes them √2 or 2√2 long: neither is said to match nor to differ. What stands
/// further in than the uncertain one does not matter, what stands further out does unless it
/// scales all ways alike, however many there are. The copies are placed and the counts and a place
/// far off are decided all the same.
#[test]
fn an_uncertain_turn_with_a_stretch_further_out_leaves_the_size_uncertain() {
    let line = [[0.0; 3], [1.0, 1.0, 0.0]];
    let triangle = [[0.0; 3], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let (two, five) = (std::f64::consts::SQRT_2, 5.0_f64.sqrt());
    let area = "tessellated surface area";
    let loose: Target = |id| leaning(id, -5e-13);
    let looser: Target = |id| leaning(id, -9e-13);
    let sure: Target = |id| leaning(id, 5e-13);
    let surer: Target = |id| leaning(id, 9e-13);
    let turned: Target = |id| leaning(id, -1.0);
    let same: Target = |id| scaled(id, 1.0);
    let double: Target = |id| scaled(id, 2.0);
    let stretch: Target = stretching;

    let unsure: [&[Target]; 9] = [
        &[stretch, loose],
        &[stretch, looser],
        &[stretch, same, loose],
        &[same, stretch, loose],
        &[stretch, loose, same],
        &[double, stretch, looser],
        &[loose, stretch, loose],
        &[stretch, loose, stretch],
        &[stretch, loose, sure],
    ];
    for (k, chain) in unsure.iter().enumerate() {
        for (points, what) in [(&line[..], LENGTH), (&triangle[..], area)] {
            let data = chained(points, chain);
            assert_eq!(placed(&data), [1, 1], "{k}");
            let of = |item: &str| to_within(&data, item, false, 1e-9);
            for size in [two, 2.0 * two, two / 2.0, 100.0] {
                assert_eq!(of(&number(what, size)), not(Why::Uncertain), "{k} {size}");
            }
            let (kind, count) = if what == area {
                ("surface", "facets")
            } else {
                ("curve", "segments")
            };
            let count = format!("INTEGER_REPRESENTATION_ITEM|number of {count}|1.");
            assert_eq!(of(&count), Outcome::Matches, "{k}");
            let far = of(&centre(kind, [1000.0; 3]));
            assert!(matches!(far, Outcome::Differs { .. }), "{k}: {far:?}");
        }
    }

    // The length, and the area as so many halves.
    let known: [(&[Target], f64, f64); 9] = [
        (&[loose, stretch], five, five),
        (&[loose, same, stretch], five, five),
        (&[same, loose, stretch], five, five),
        (&[double, loose], 2.0 * two, 4.0 * two),
        (&[double, loose, double], 4.0 * two, 16.0 * two),
        (&[same, looser, same], two, two),
        (&[stretch, sure], 2.0 * two, 2.0 * two),
        (&[stretch, surer], 2.0 * two, 2.0 * two),
        (&[stretch, turned], two, two),
    ];
    for (k, (chain, length, halves)) in known.iter().enumerate() {
        for (points, what, size) in [
            (&line[..], LENGTH, *length),
            (&triangle[..], area, halves / 2.0),
        ] {
            let data = chained(points, chain);
            assert_eq!(placed(&data), [1, 1], "{k}");
            let of = |x: f64| to_within(&data, &number(what, x), false, 1e-9);
            assert_eq!(of(size), Outcome::Matches, "{k} {what}");
            for wrong in [1.01 * size, 2.0 * size, size / 2.0] {
                let said = of(wrong);
                assert!(
                    matches!(said, Outcome::Differs { .. }),
                    "{k} {what}: {said:?}"
                );
            }
        }
    }
}

/// So does the turn of a map's origin, which comes before its target's stretch, and that of a
/// placement in the mesh itself, by directions that are nearly one. Around neither a common scale
/// takes anything of the length.
#[test]
fn a_stretch_around_directions_that_are_nearly_one_leaves_the_size_uncertain() {
    let near = nearly_one(1.0 / 8_589_934_592.0);
    let line = [[0.0; 3], [1.0, 1.0, 0.0]];
    let by_origin = |target: String| copy_of(line, &axes(64, [0.0; 3], near), &target);
    let within = |target: String| {
        [
            mapped(50, 20, 72),
            "#20=TESSELLATED_SHAPE_REPRESENTATION('',(#54),#5);\n".to_owned(),
            put(54, 82, 55),
            drawn(&line).replace("#50=", "#55="),
            axes(82, [0.0; 3], near),
            axes(64, [0.0; 3], [None; 2]),
            target,
        ]
        .concat()
    };
    let two = std::f64::consts::SQRT_2;
    for (stretched, double) in [
        (by_origin(stretching(72)), by_origin(scaled(72, 2.0))),
        (within(stretching(72)), within(scaled(72, 2.0))),
    ] {
        assert_eq!(placed(&stretched), [1, 1]);
        let of = |data: &str, x: f64| to_within(data, &number(LENGTH, x), false, 1e-9);
        for size in [two, 2.0 * two] {
            assert_eq!(of(&stretched, size), not(Why::Uncertain));
        }
        assert_eq!(of(&double, 2.0 * two), Outcome::Matches);
        assert!(matches!(of(&double, two), Outcome::Differs { .. }));
    }
}

/// Three mapped items in each other move a segment of 2^-26 mm by 2^-26 mm, by 2^28 mm and back:
/// the first is lost in the second, and nothing of the way is left in the place they come to. Its
/// centre was found at half its length and not at one and a half.
#[test]
fn a_mapped_mesh_moved_out_and_back_is_as_uncertain_as_the_way() {
    let d = 1.0 / 67_108_864.0;
    let list =
        |id: u64, item: u64| format!("#{id}=TESSELLATED_SHAPE_REPRESENTATION('',(#{item}),#5);\n");
    let data = |far: f64| {
        let at = |id, x| axes(id, [x, 0.0, 0.0], [None; 2]);
        [
            mapped(50, 20, 62),
            mapped(150, 22, 162),
            mapped(250, 24, 262),
            list(20, 150),
            list(22, 250),
            list(24, 54),
            drawn(&[[0.0; 3], [d, 0.0, 0.0]]).replace("#50=", "#54="),
            at(64, 0.0),
            at(62, d),
            at(162, far),
            at(262, -far),
        ]
        .concat()
    };
    unknown(&data(268_435_456.0), [1.5 * d, 0.0, 0.0], d);
    known(&data(1.0), [1.5 * d, 0.0, 0.0]);
}

/// What the file's own figure is rounded by can turn a verdict alone: the limit is at the
/// difference, and the mesh is known far better. A limit well beside it decides.
#[test]
fn the_rounding_of_the_stated_figure_alone_can_decide() {
    // The segment is about the origin, and the centre is stated 2^20 mm away.
    let far = 1_048_576.0;
    let data = drawn(&[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let stated = centre("curve", [far, 0.0, 0.0]);
    let of = |near: f64| to_within(&data, &stated, false, near);
    assert_eq!(of(far), not(Why::Uncertain));
    assert_eq!(of(far.next_down()), not(Why::Uncertain));
    assert_eq!(of(far + 1e-6), Outcome::Matches);
    assert!(matches!(of(far - 1e-6), Outcome::Differs { .. }));

    // Two millimetres against 2^54 and 2^40 with the figure itself for the limit: two within it.
    let mut limits = Limits::PRACTICE;
    limits.mesh = 1.0;
    let of = |stated: f64| {
        let item = number(LENGTH, stated);
        let text = part("#50", &format!("{data}{}", property(100, 13, 5, &[&item])));
        only(&text, limits)
    };
    assert_eq!(of(18_014_398_509_481_984.0), not(Why::Uncertain));
    assert_eq!(of(1_099_511_627_776.0), Outcome::Matches);
}

/// A limit that is 2^20 times the size of a segment of 2 mm is off by as many times what the size
/// is: 5e-8 mm within it is more than the rounding of the centre, 2^21 mm away, and is not known.
#[test]
fn a_limit_is_as_uncertain_as_the_size_it_goes_by() {
    let data = drawn(&[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let mut limits = Limits::PRACTICE;
    limits.mesh_point = Near::new(0.0, 1_048_576.0);
    let of = |within: f64| {
        let item = centre("curve", [2_097_152.0 - within, 0.0, 0.0]);
        let text = part("#50", &format!("{data}{}", property(100, 13, 5, &[&item])));
        only(&text, limits)
    };
    assert_eq!(of(5e-8), not(Why::Uncertain));
    assert_eq!(of(1e-3), Outcome::Matches);
    assert!(matches!(of(-1e-3), Outcome::Differs { .. }));
}

/// A triangle 1 mm long and 1e-13 mm high has an area known to a few parts in a hundred, and as
/// much of its size is its centre uncertain by: the weight's rounding is in the mean. One 1 mm
/// high has none to speak of.
#[test]
fn a_centre_is_as_uncertain_as_its_weight() {
    for (high, right) in [(1e-13, not(Why::Uncertain)), (1.0, Outcome::Matches)] {
        let data = drawn(&[[0.0; 3], [1.0, 0.0, 0.0], [0.0, high, 0.0]]);
        let middle = centre("surface", [1.0 / 3.0, high / 3.0, 0.0]);
        assert_eq!(to_within(&data, &middle, false, 1e-9), right, "{high}");
        let far = to_within(&data, &centre("surface", [9.0; 3]), false, 1e-9);
        assert!(matches!(far, Outcome::Differs { .. }), "{high}: {far:?}");
    }
}

/// The triangle (0,0,0), (d,0,0), (0,d,0) with d = 2^-400 mm has an area with all its digits, and
/// each coordinate times it is below the smallest number there is: the centre came out at the
/// first corner, off by nothing. So did that of a segment of 2^-600 mm. The size matches; at a
/// limit of a thousandth of `d` the centre is compared neither there nor where it is.
#[test]
fn a_centre_whose_products_are_lost_is_not_compared() {
    let two = |k: u64| f64::from_bits((1023 - k) << 52);
    let (d, s) = (two(400), two(600));
    let o = [0.0; 3];
    for (points, kind, what, size, side, middle) in [
        (
            vec![o, [d, 0.0, 0.0], [0.0, d, 0.0]],
            "surface",
            "tessellated surface area",
            two(801),
            d,
            [d / 3.0, d / 3.0, 0.0],
        ),
        (
            vec![o, [s, 0.0, 0.0]],
            "curve",
            "tessellated curve length",
            s,
            s,
            [s / 2.0, 0.0, 0.0],
        ),
    ] {
        let data = drawn(&points);
        let of = |item: &str| to_within(&data, item, false, 1e-3 * side);
        assert_eq!(of(&number(what, size)), Outcome::Matches, "{kind}");
        for at in [o, middle] {
            assert_eq!(of(&centre(kind, at)), not(Why::Uncertain), "{kind} {at:?}");
        }
        let wrong = of(&centre(kind, [1.0, 0.0, 0.0]));
        assert!(
            matches!(wrong, Outcome::Differs { .. }),
            "{kind}: {wrong:?}"
        );
    }
}

/// A part that stands 2^28 mm out has a copy of the box 2^-26 mm along x of its origin: the two
/// places round to one, which says nothing of the copy's. With a limit of 1e-9 mm its centre is
/// compared neither where it is nor where the box was read; 0.01 mm off is wrong all the same, and
/// at the practice's limit both match. The box the part lists itself is where it was read.
#[test]
fn a_mapped_mesh_at_the_place_of_its_part_is_no_better_known() {
    let (d, far) = (1.0 / 67_108_864.0, 268_435_456.0);
    let of = |item: &str, x: f64, tight: bool| {
        // Listed by the copy's representation too it would be of either.
        let data = if item == "#60" {
            copied(&solid(50), [d, 0.0, 0.0])
        } else {
            solid(50)
        };
        let x = real(x);
        let centre = format!("CARTESIAN_POINT|tessellated surface centre point|({x},1.,1.5)");
        let data = format!("{data}{}", property(100, 13, 5, &[&centre]));
        let mut o = open(&part(item, &data));
        let out = |x: f64| frame([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]).to_affine();
        let tree = &mut o.import.read.products;
        assert_eq!(tree.meshes.len(), 1);
        tree.instances[0].world = World::Placed(out(far));
        tree.meshes[0].world = World::Placed(out(far + if item == "#60" { d } else { 0.0 }));
        let mut limits = Limits::PRACTICE;
        if tight {
            limits.mesh_point = Near {
                distance: 1e-9,
                of_size: 0.0,
            };
        }
        let report = compare(&o.ex, &found(&o).within(limits));
        let mut stated = report
            .answers
            .iter()
            .filter(|a| a.outcome != Outcome::NotStated);
        stated.next().unwrap().outcome
    };
    for x in [0.5, 0.5 + d] {
        assert_eq!(of("#60", x, true), not(Why::Uncertain), "{x}");
        assert_eq!(of("#60", x, false), Outcome::Matches, "{x}");
    }
    assert!(matches!(of("#60", 0.51, true), Outcome::Differs { .. }));
    assert_eq!(of("#50", 0.5, true), Outcome::Matches);
    assert!(matches!(of("#50", 0.5 + d, true), Outcome::Differs { .. }));
}

/// A flat grid of 70 x 70 squares on whole numbers, the kind of file whose text is widened so that
/// it reads back, states 9800 facets, 4900 mm² and its centre, and they match.
#[test]
fn a_grid_of_whole_numbers_reads_back_and_matches() {
    let n = 71_u32;
    let at = |k: u32| Point3::new(f64::from(k % n), f64::from(k / n), 0.0);
    let squares = (0..n * n).filter(|k| k % n < n - 1 && k / n < n - 1);
    let triangles = squares.flat_map(|k| [[k, k + 1, k + n + 1], [k, k + n + 1, k + n]]);
    let grid = Mesh::new(
        "grid",
        (0..n * n).map(at).collect(),
        vec![MeshFace::new(triangles.collect())],
    );
    let parts = [Part {
        name: "grid",
        ..Part::default()
    }];
    let opts = WriteOptions::default().with_meshes([grid]);
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(w.omitted, []);
    let v = w.mesh_validation[0];
    assert_eq!(v.facets, 9800);
    assert!((v.area.unwrap() - 4900.0).abs() <= v.area_error);
    let off = v.centroid.unwrap().map(|x| x - 35.0);
    assert!(off[0].abs() <= v.centroid_error && off[1].abs() <= v.centroid_error);
    let report = report(&w.into_parts().0.text);
    assert_eq!(report.outcome(), Outcome::Matches, "{report:?}");
}

/// A volume that is the double of the body's is wrong. Where the reader left out a mapped item that
/// copies the body, the body alone is not all of the part, and nothing is said of either volume.
#[test]
fn the_volume_of_a_part_that_lacks_a_copy_is_not_checked() {
    let body = block([1.0, 2.0, 3.0]);
    let parts = [Part {
        name: "box",
        bodies: vec![Body::new("body", &body)],
        ..Part::default()
    }];
    let text = file(&parts, &WriteOptions::default());
    let volume = |text: &str| {
        let report = report(text);
        let mut all = report.answers.iter().filter(|a| a.kind == Kind::Volume);
        all.next().unwrap().outcome
    };
    let from = text.find("VOLUME_MEASURE(").unwrap() + "VOLUME_MEASURE(".len();
    let to = from + text[from..].find(')').unwrap();
    let double = format!("{}12.{}", &text[..from], &text[to..]);
    // #9069 is a point and no placement.
    let lacking = |text: &str| {
        let list = "ADVANCED_BREP_SHAPE_REPRESENTATION(";
        let at = text.find(list).unwrap();
        let open = at + list.len() + text[at + list.len()..].find('(').unwrap() + 1;
        let rep = text[..at].rfind('#').unwrap();
        let rep = text[rep..at].trim_end_matches('=');
        let end = text.rfind("ENDSEC;").unwrap();
        format!(
            "{}#9060,{}#9060=MAPPED_ITEM('',#9061,#9069);\n#9061=REPRESENTATION_MAP(#9064,{rep});\n\
             #9064=AXIS2_PLACEMENT_3D('',#9069,$,$);\n#9069=CARTESIAN_POINT('',(0.,0.,0.));\n{}",
            &text[..open],
            &text[open..end],
            &text[end..],
        )
    };
    assert_eq!(volume(&text), Outcome::Matches);
    assert!(matches!(volume(&double), Outcome::Differs { .. }));
    for text in [&text, &double] {
        assert_eq!(volume(&lacking(text)), not(Why::LeftOut { item: 9060 }));
    }
}

/// The answers in words.
#[test]
fn the_answers_read_as_sentences() {
    let values = [
        "INTEGER_REPRESENTATION_ITEM|number of facets|11.",
        BOX[1],
        "CARTESIAN_POINT|tessellated surface centre point|(0.5,1.,2.5)",
    ];
    let text = part("#50", &(solid(50) + &property(100, 13, 5, &values)));
    let words = |r: &Report| -> Vec<String> { r.answers.iter().map(ToString::to_string).collect() };
    assert_eq!(
        words(&report(&text)),
        [
            "part 'box': the file states its number of facets as 11; it imported as 12",
            "part 'box': its tessellated area is as the file states, compared to within 0.022000 mm² \
             (0.000000 mm² off)",
            "part 'box': the file states its tessellated centre as (0.5000, 1.0000, 2.5000) mm; it imported as (0.5000, 1.0000, 1.5000) mm, 1.0000 mm away",
        ]
    );
    let o = open(&text);
    assert_eq!(
        words(&compare(&o.ex, &o.found()))[0],
        "part 'box': its number of facets the file states was not checked: the tessellated shapes were not given"
    );
}

/// The one NIST PMI file with tessellated geometry (a US Government work, fetched by `cargo xtask
/// corpus fetch nist-pmi`, never committed) states ten values: of its solid #11436 3388 facets,
/// 191437.91216 mm² and the centre, of its shell #25216 2 facets, 3406.445 mm² and the centre, and
/// of the part the solid's and the box. All match. Without `SCX_CORPUS_CACHE` (or the file) the
/// test says so and passes. A file that is there and cannot be read fails it.
#[test]
fn the_values_of_the_nist_file_match() {
    let Some(cache) = std::env::var_os("SCX_CORPUS_CACHE") else {
        eprintln!("SCX_CORPUS_CACHE not set: the NIST file is not read");
        return;
    };
    let name = "nist-pmi/NIST-PMI-STEP-Files/nist_ftc_08_asme1_ap242-e1-tg.stp";
    let path = std::path::Path::new(&cache).join(name);
    let bytes = match std::fs::read(&path) {
        Ok(bytes) => bytes,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            eprintln!("no {}: not read", path.display());
            return;
        }
        Err(e) => panic!("{}: {e}", path.display()),
    };
    let report = report(&String::from_utf8_lossy(&bytes));
    let of = |on: On| {
        said(&report)
            .into_iter()
            // The part's PMI property has values of other names.
            .filter(|a| a.0 == on && a.1 != Kind::Other)
            .map(|a| (a.1, a.2))
            .collect::<Vec<_>>()
    };
    let three = [Kind::Facets, Kind::MeshArea, Kind::MeshCentre].map(|k| (k, Outcome::Matches));
    assert_eq!(of(On::Aspect(11_441)), three);
    assert_eq!(of(On::Aspect(25_221)), three);
    let mut part = three.to_vec();
    part.push((Kind::MeshBox, Outcome::Matches));
    assert_eq!(of(On::Part(51)), part);
}

/// The values of tessellated shapes are found by the description of their property too: the answers
/// are the same ones, and a wrong number of facets differs.
#[test]
fn a_meshs_values_described_as_checks_are_compared() {
    let text = part("#50", &(solid(50) + &property(100, 13, 5, &BOX)));
    let (other, n) = described(&text, "tessellated");
    assert_eq!(n, 1);
    let is = report(&other);
    assert_eq!(is, report(&text));
    assert_eq!(is.outcome(), Outcome::Matches);
    let on = On::Part(12);
    assert!(said(&is).contains(&(on, Kind::Facets, Outcome::Matches)));
    let wrong = other.replace("('number of facets',12.)", "('number of facets',13.)");
    let (stated, found) = (Value::Count(13), Value::Count(12));
    let off = Outcome::Differs { stated, found };
    assert!(said(&report(&wrong)).contains(&(on, Kind::Facets, off)));
}

/// How the box far out is put into its part.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Put {
    /// By a mapped item whose target is turned.
    Target,
    /// By one whose map has the turned frame.
    Origin,
    /// By one with a turned target that is itself far out, the box near it.
    Beside,
    /// By a placement of the set's own.
    Itself,
}

/// The outcomes for the centre and the box of the box of [`BOX`], `far` mm along x, turned by 1 radian
/// about (1, 2, 3) in directions of so many decimals (`None`: with all digits). Both are stated `out`
/// mm further from the origin and `round` mm round the z axis from where they are.
fn far_out(put_by: Put, far: f64, decimals: Option<usize>, [out, round]: [f64; 2]) -> [Outcome; 2] {
    let turn = frame(
        [0.0; 3],
        [
            0.548_291_809_608_599_9,
            -0.027_879_282_947_946_23,
            0.835_822_252_095_764_2,
        ],
        [
            0.573_137_855_448_986_9,
            0.740_348_840_460_782,
            -0.351_278_512_123_516_9,
        ],
    )
    .to_affine();
    let map = if put_by == Put::Origin {
        turn.inverse().unwrap()
    } else {
        turn
    };
    let (own, shift) = if put_by == Put::Beside {
        (0.0, far)
    } else {
        (far, 0.0)
    };
    let list = |p: [f64; 3]| p.map(real).join(",");
    let at = |[x, y, z]: [f64; 3]| {
        let p = map.apply(Point3::new(x + own, y, z));
        [p.x + shift, p.y, p.z]
    };
    let corners = CORNERS.trim_matches(['(', ')']).split("),(").map(|c| {
        let c: Vec<f64> = c.split(',').map(|x| x.parse().unwrap()).collect();
        [c[0], c[1], c[2]]
    });
    let corners: Vec<[f64; 3]> = corners.collect();
    let end = |of: fn(f64, f64) -> f64| {
        let corners = corners.iter().map(|&c| at(c));
        corners
            .reduce(|a, b| [0, 1, 2].map(|i| of(a[i], b[i])))
            .unwrap()
    };
    let centre = at([0.5, 1.0, 1.5]);
    let [x, y, _] = centre;
    let across = (x * x + y * y).sqrt();
    let long = scx_num::fmath::hypot(across, centre[2]);
    let by = [
        out * x / long - round * y / across,
        out * y / long + round * x / across,
        out * centre[2] / long,
    ];
    let point = |name: &str, p: [f64; 3]| {
        format!(
            "CARTESIAN_POINT|{name}|({})",
            list([0, 1, 2].map(|i| p[i] + by[i]))
        )
    };
    let items = [
        point("tessellated surface centre point", centre),
        point("bounding box corner point", end(f64::min)),
        point("bounding box corner point", end(f64::max)),
    ];

    let written = |v: Vec3| {
        let each = |x: f64| decimals.map_or_else(|| real(x), |n| format!("{x:.n$}"));
        v.to_array().map(each).join(",")
    };
    let (to, from) = if put_by == Put::Origin {
        ("$,$", "#66,#67")
    } else {
        ("#66,#67", "$,$")
    };
    let moved: Vec<String> = corners
        .iter()
        .map(|&[x, y, z]| format!("({})", list([x + own, y, z])))
        .collect();
    let mut data = solid(50).replace(CORNERS, &moved.join(","));
    write!(
        data,
        "#62=AXIS2_PLACEMENT_3D('',#65,{to});\n#64=AXIS2_PLACEMENT_3D('',#68,{from});\n\
         #65=CARTESIAN_POINT('',({}));\n#68=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #66=DIRECTION('',({}));\n#67=DIRECTION('',({}));\n",
        list([shift, 0.0, 0.0]),
        written(turn.z_axis()),
        written(turn.x_axis()),
    )
    .unwrap();
    if put_by == Put::Itself {
        let triangles = TRIANGLES.map(|t| format!("({},{},{})", t[0] + 1, t[1] + 1, t[2] + 1));
        let triangles = triangles.join(",");
        writeln!(
            data,
            "#69=TRIANGULATED_SURFACE_SET('',#52,8,(),(),({triangles}));"
        )
        .unwrap();
        data += &put(60, 62, 69);
    } else {
        data += "#60=MAPPED_ITEM('',#61,#62);\n#61=REPRESENTATION_MAP(#64,#63);\n\
                 #63=TESSELLATED_SHAPE_REPRESENTATION('',(#50),#5);\n";
    }
    let items: Vec<&str> = items.iter().map(String::as_str).collect();
    let report = report(&part("#60", &(data + &property(100, 13, 5, &items))));
    [Kind::MeshCentre, Kind::MeshBox].map(|kind| {
        let mut of = report.answers.iter().filter(|a| a.kind == kind);
        let (first, more) = (of.next().unwrap(), of.next());
        assert!(more.is_none(), "{report:#?}");
        first.outcome
    })
}

/// A mapped item turns a mesh far out by its digits as an occurrence does, and so does the placement of a
/// tessellated item. At 1000000 mm seven decimals move the box by 0.06 mm, and at 10000 mm five by 0.014
/// mm: both are more than its limit of 0.0056 mm, and its right centre and bounding box differed. The centre
/// matches where directions are found that take it there, and nothing right differs. 1 mm further out
/// no turn takes the centre. With all digits nothing is left open, and beside the turned frame there is nothing to
/// turn.
#[test]
fn a_mesh_far_out_has_the_digits_of_its_place() {
    let differs = |o: Outcome| matches!(o, Outcome::Differs { .. });
    let open = not(Why::FewDigits);
    for by in [Put::Target, Put::Origin, Put::Itself] {
        for (far, decimals) in [(1e4, 5), (1e6, 7)] {
            let of = |off| far_out(by, far, Some(decimals), off);
            assert_eq!(of([0.0; 2]), [Outcome::Matches, open], "{by:?} {far}");
            assert!(of([1.0, 0.0]).into_iter().all(differs), "{by:?} {far}");
            assert!(of([0.0, 1.0]).into_iter().all(differs), "{by:?} {far}");
        }
        // Five decimals allow more than the box is large.
        assert_eq!(far_out(by, 1e6, Some(5), [0.0; 2]), [open; 2], "{by:?}");
        assert!(differs(far_out(by, 1e6, Some(5), [1.0, 0.0])[0]));
        assert_eq!(far_out(by, 1e6, None, [0.0; 2]), [Outcome::Matches; 2]);
        let round = far_out(by, 1e6, None, [0.0, 0.06]);
        assert!(round.into_iter().all(differs), "{by:?}");
    }
    let beside = |off| far_out(Put::Beside, 1e6, Some(5), off);
    assert_eq!(beside([0.0; 2]), [Outcome::Matches; 2]);
    assert!(beside([0.0, 0.1]).into_iter().all(differs));
}

/// The operator #`id` that stretches X `K` times.
fn along<const K: u32>(id: u64) -> String {
    stretched_along(id, f64::from(K))
}

/// The operator #`id` that stretches X 1/`K` times.
fn back_along<const K: u32>(id: u64) -> String {
    stretched_along(id, 1.0 / f64::from(K))
}

fn stretched_along(id: u64, k: f64) -> String {
    let name = "CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM";
    format!(
        "#{id}={name}('','',$,$,#{0},{1},$,1.,1.);\n#{0}=CARTESIAN_POINT('',(0.,0.,0.));\n",
        id + 1,
        real(k)
    )
}

/// A mesh in mapped items whose stretches cancel is off by what is turned between them, times each
/// of the stretches around it: that of the exact directions, which are written so with one decimal,
/// was said to differ. So it is where the inner turn is a placement of the mesh's own. With nothing
/// stretched and 200 mm off it differs.
#[test]
fn a_mesh_between_stretches_that_cancel_is_not_compared() {
    const Z: [f64; 3] = [0.0, 0.6, 0.8];
    let outer: Target = |id| axes(id, [0.0; 3], [Some(Z), Some([1.0, 0.0, 0.0])]);
    let inner: Target = |id| axes(id, [0.0, -60.0, -80.0], [Some(Z), Some([1.0, 0.0, 0.0])]);
    let v = (1.0 - 0.04_f64 * 0.04).sqrt();
    let (sin, cos) = (scx_num::fmath::sin(0.03), scx_num::fmath::cos(0.03));
    let turn = |origin: [f64; 3], z: [f64; 3]| {
        let along = Vec3::new(z[0], z[1], z[2]).normalized().unwrap();
        let x = (Vec3::X - *along * along.x).to_array();
        frame(origin, z, x).to_affine()
    };
    let there = turn(
        [0.0, -60.0, -80.0],
        [0.0, 0.6 * cos + 0.8 * sin, 0.8 * cos - 0.6 * sin],
    );
    let tipped = turn([0.0; 3], [0.04, 0.6 * v, 0.8 * v]);
    let exact = |k: f64| {
        let p = there.apply(Point3::new(0.0, 0.0, 100.0));
        let p = tipped.apply(Point3::new(p.x / k, p.y, p.z));
        [k * p.x, p.y, p.z]
    };
    // Small, so that its own size, stretched, does not make up for what is left out.
    let points = [
        [0.01, 0.0, 100.0],
        [-0.01, 0.01, 100.0],
        [0.0, -0.01, 100.0],
    ];
    let chains: [(f64, [Target; 2]); 4] = [
        (1.0, [along::<1>, back_along::<1>]),
        (100.0, [along::<100>, back_along::<100>]),
        (1000.0, [along::<1000>, back_along::<1000>]),
        (10_000.0, [along::<10_000>, back_along::<10_000>]),
    ];
    for (k, [wide, narrow]) in chains {
        let mapped = chained(&points, &[wide, outer, narrow, inner]);
        // The set #54 of the triangle #59, put by a placement of its own.
        let own = chained(&points, &[wide, outer, narrow]);
        let start = own.find("#54=").unwrap();
        let end = start + own[start..].find('\n').unwrap() + 1;
        let face = own
            .lines()
            .find(|l| l.contains("TRIANGULATED_FACE("))
            .unwrap();
        let list = face
            .split_once("('',")
            .unwrap()
            .1
            .split_once(',')
            .unwrap()
            .0;
        let own = format!(
            "{}{}#59=TRIANGULATED_SURFACE_SET('',{list},3,(),(),((1,2,3)));\n{}{}",
            &own[..start],
            put(54, 900, 59),
            inner(900),
            &own[end..]
        );
        for data in [mapped, own] {
            let of = |at| to_within(&data, &centre("surface", at), false, 0.01);
            assert_eq!(of(exact(k)), not(Why::FewDigits), "{k}");
            assert_eq!(of([0.0; 3]), Outcome::Matches, "{k}");
            if k < 2.0 {
                let far = of([0.0, 200.0, 0.0]);
                assert!(matches!(far, Outcome::Differs { .. }), "{far:?}");
            }
        }
    }
}
