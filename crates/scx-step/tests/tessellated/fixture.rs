// Written for solidcorex. Apache-2.0.
//! The files the tests read, and what they measure of a mesh.

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mesh::mesh_mass;
use scx_num::budget::Stop;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::{Exchange, parse};
use scx_step::tessellated::TessellatedMesh;
use scx_step::write::{Mesh, WriteOptions, write_bodies};
use scx_step::{Import, ImportedMesh, ReadOptions, import};

/// Millimetres.
pub const MM: &str = "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));";
/// Inches.
pub const INCH: &str = "#1=(CONVERSION_BASED_UNIT('INCH',#5)LENGTH_UNIT()NAMED_UNIT(#6));\
    #5=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#7);\
    #6=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\
    #7=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));";

pub fn exchange(data: &str) -> Exchange {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}", e.one_line()),
    }
}

fn run<R>(stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings) = (Document::default(), Settings::new());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace))
}

fn read_exchange(ex: &Exchange, opts: &ReadOptions, stop: &Stop) -> Import {
    run(stop, |cx| import(ex, opts, cx)).unwrap()
}

/// The file of a part with `mesh` and no body.
pub fn written(mesh: Mesh) -> String {
    let opts = WriteOptions::default().with_meshes([mesh]);
    let w = run(&Stop::new(), |cx| write_bodies("P", &[], &opts, cx)).unwrap();
    w.into_parts().0.text
}

/// The entities `data` read and built.
pub fn read_with(data: &str, opts: &ReadOptions, stop: &Stop) -> Import {
    read_exchange(&exchange(data), opts, stop)
}

/// The whole file `text` read and built.
pub fn read_file(text: &str) -> Import {
    let ex = parse(text).unwrap().exchange;
    read_exchange(&ex, &ReadOptions::default(), &Stop::new())
}

pub fn read(data: &str) -> Import {
    read_with(data, &ReadOptions::default(), &Stop::new())
}

/// The context #2 in the length unit #1 of `unit` and radians.
pub fn context(unit: &str) -> String {
    format!(
        "{unit}#3=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\
         #2=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#3))\
         REPRESENTATION_CONTEXT('',''));"
    )
}

/// A file of the tessellated representation #90 of `items` in the length unit `unit`, and the
/// entities `data`; no product.
pub fn loose(unit: &str, items: &str, data: &str) -> String {
    format!(
        "{}#90=TESSELLATED_SHAPE_REPRESENTATION('',({items}),#2);{data}",
        context(unit)
    )
}

/// The only mesh of `data`.
pub fn only(data: &str) -> ImportedMesh {
    let mut got = read(data).meshes;
    assert_eq!(got.len(), 1, "{got:?}");
    got.remove(0)
}

pub fn coords(points: &[[f64; 3]]) -> String {
    let one = |p: &[f64; 3]| format!("({:?},{:?},{:?})", p[0], p[1], p[2]);
    points.iter().map(one).collect::<Vec<_>>().join(",")
}

/// The eight corners of a box of 1 x 2 x 3 at the origin.
pub const CORNERS: [[f64; 3]; 8] = [
    [0., 0., 0.],
    [1., 0., 0.],
    [1., 2., 0.],
    [0., 2., 0.],
    [0., 0., 3.],
    [1., 0., 3.],
    [1., 2., 3.],
    [0., 2., 3.],
];

/// Its six sides, their corners (0-based) counter-clockwise from outside.
pub const SIDES: [[usize; 4]; 6] = [
    [0, 3, 2, 1],
    [4, 5, 6, 7],
    [0, 1, 5, 4],
    [1, 2, 6, 5],
    [2, 3, 7, 6],
    [3, 0, 4, 7],
];

/// The box as the solid #10 `Box` of the faces #20 to #25, `side 0` to `side 5`, each with a
/// list of its own (#30 to #35), the points of face `k` moved by `moved(k)`.
pub fn box_of_faces(moved: impl Fn(usize) -> [f64; 3]) -> String {
    let mut t = String::from("#10=TESSELLATED_SOLID('Box',(#20,#21,#22,#23,#24,#25),$);");
    for (k, side) in SIDES.iter().enumerate() {
        let d = moved(k);
        let p = side.map(|i| [0, 1, 2].map(|c| CORNERS[i][c] + d[c]));
        t += &format!(
            "#2{k}=TRIANGULATED_FACE('side {k}',#3{k},4,(),$,(),((1,2,3),(1,3,4)));\
             #3{k}=COORDINATES_LIST('',4,({}));",
            coords(&p)
        );
    }
    t
}

/// The box as the solid #10 of the six faces #20 to #25 of one shared list #30, each a strip,
/// with one normal.
pub fn box_of_strips() -> String {
    let mut t = format!(
        "#10=TESSELLATED_SOLID('Box',(#20,#21,#22,#23,#24,#25),$);\
         #30=COORDINATES_LIST('',8,({}));",
        coords(&CORNERS)
    );
    let out = [
        "0.,0.,-1.",
        "0.,0.,1.",
        "0.,-1.,0.",
        "1.,0.,0.",
        "0.,1.,0.",
        "-1.,0.,0.",
    ];
    for (k, side) in SIDES.iter().enumerate() {
        let [a, b, c, d] = side.map(|i| i + 1);
        t += &format!(
            "#2{k}=COMPLEX_TRIANGULATED_FACE('',#30,4,(({})),$,({a},{b},{c},{d}),((1,2,4,3)),());",
            out[k]
        );
    }
    t
}

/// A triangle's corners.
pub fn corners(m: &TessellatedMesh, t: usize) -> [Point3; 3] {
    m.triangles[t].map(|i| m.positions[i as usize])
}

/// Twice a triangle's area along its normal.
pub fn turn(m: &TessellatedMesh, t: usize) -> Vec3 {
    let [a, b, c] = corners(m, t);
    (b - a).cross(c - a)
}

pub fn area(m: &TessellatedMesh) -> f64 {
    (0..m.triangles.len())
        .map(|t| turn(m, t).length() / 2.0)
        .sum()
}

pub fn volume(m: &TessellatedMesh) -> f64 {
    mesh_mass(&m.positions, &m.triangles)
        .unwrap()
        .signed_volume()
}

#[track_caller]
pub fn near(got: f64, want: f64, by: f64) {
    assert!((got - want).abs() <= by, "{got} is not {want} within {by}");
}

/// Every list of the mesh is as long as it must be, and a face's triangles are where it says.
#[track_caller]
pub fn whole(m: &TessellatedMesh) {
    assert_eq!(m.normals.len(), m.triangles.len());
    assert_eq!(m.face_of.len(), m.triangles.len());
    let mut at = 0;
    for (k, f) in m.faces.iter().enumerate() {
        assert_eq!(f.triangles.start, at, "face {k}");
        assert!(
            m.face_of[f.triangles.clone()]
                .iter()
                .all(|&i| i == k as u32)
        );
        at = f.triangles.end;
    }
    assert_eq!(at, m.triangles.len());
}
