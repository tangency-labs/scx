// Written for solidcorex. Apache-2.0.
//! The solids a file gives by their construction alone (issue 562): each is a body like any
//! other, of the size and in the place its numbers say, in millimetres and in inches, placed
//! turned and in an assembly, and sound under the full check. The truths are the formulas of
//! each test, no file of such solids being public.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

#[path = "solids/copies.rs"]
mod copies;
#[path = "solids/discs.rs"]
mod discs;
#[path = "solids/export.rs"]
mod export;
#[path = "solids/faults.rs"]
mod faults;
#[path = "solids/files.rs"]
mod files;
#[path = "solids/half_spaces.rs"]
mod half_spaces;
#[path = "solids/numbers.rs"]
mod numbers;
#[path = "solids/operations.rs"]
mod operations;
#[path = "solids/placements.rs"]
mod placements;
#[path = "solids/points.rs"]
mod points;
#[path = "solids/primitives.rs"]
mod primitives;
#[path = "solids/source.rs"]
mod source;
#[path = "solids/straight_tubes.rs"]
mod straight_tubes;
#[path = "solids/swept.rs"]
mod swept;
#[path = "solids/tree_export.rs"]
mod tree_export;
#[path = "solids/trees.rs"]
mod trees;

use std::fmt::Write as _;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::part42::geom::Solid;
use scx_p21::{Exchange, parse};
use scx_step::write::{Body, Colour, FaceName, WriteOptions, write_bodies};
use scx_step::{
    Import, ImportReport, ImportWarning, MAX_PLACED, ReadOptions, SolidOrSheet, import,
};

/// Runs `f` with a context in the default document.
fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The length unit #10 of a file.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Unit {
    Mm,
    Inch,
}

impl Unit {
    /// Its size in millimetres.
    const fn mm(self) -> f64 {
        match self {
            Self::Mm => 1.0,
            Self::Inch => 25.4,
        }
    }

    const fn records(self) -> &'static str {
        match self {
            Self::Mm => "#10=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));",
            Self::Inch => {
                "#10=(CONVERSION_BASED_UNIT('INCH',#90)LENGTH_UNIT()NAMED_UNIT(#91));
#90=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#92);
#91=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);
#92=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));"
            }
        }
    }
}

/// A part `part` whose shape representation #20 lists `items`, with `records` beside it, in
/// `unit` and radians.
fn part(unit: Unit, items: &str, records: &str) -> String {
    let unit = unit.records();
    format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('part','2026-01-01T00:00:00',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 3 1 4 }}'));
ENDSEC;
DATA;
#1=APPLICATION_CONTEXT('managed model based 3d engineering');
#2=APPLICATION_PROTOCOL_DEFINITION('is','ap242_managed_model_based_3d_engineering',2020,#1);
#3=PRODUCT_CONTEXT('',#1,'mechanical');
#4=PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design');
#5=PRODUCT('part','part','',(#3));
#6=PRODUCT_DEFINITION_FORMATION('','',#5);
#7=PRODUCT_DEFINITION('design','',#6,#4);
#8=PRODUCT_DEFINITION_SHAPE('','',#7);
#9=SHAPE_DEFINITION_REPRESENTATION(#8,#20);
{unit}
#11=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#12=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#13=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#10,'distance_accuracy_value','');
#14=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#13))\
GLOBAL_UNIT_ASSIGNED_CONTEXT((#10,#11,#12))REPRESENTATION_CONTEXT('',''));
#20=SHAPE_REPRESENTATION('',({items}),#14);
{records}
ENDSEC;
END-ISO-10303-21;
"
    )
}

/// A placement: a location, and the axes z and x as the file writes them.
#[derive(Clone, Copy, Debug)]
struct Place {
    at: [f64; 3],
    z: [f64; 3],
    x: [f64; 3],
}

/// The placement at the origin.
const PLAIN: Place = Place {
    at: [0.0; 3],
    z: [0.0, 0.0, 1.0],
    x: [1.0, 0.0, 0.0],
};

/// One away from it and turned, its axes a third of (1, 2, 2), (2, 1, -2) and (-2, 2, -1).
const TURNED: Place = Place {
    at: [7.0, -3.0, 11.0],
    z: [1.0, 2.0, 2.0],
    x: [2.0, 1.0, -2.0],
};

impl Place {
    /// #30, the placement with both axes; #31, with z alone; #32, its location; and #33, #34, its
    /// directions.
    fn records(self) -> String {
        let (at, z, x) = (list(self.at), list(self.z), list(self.x));
        format!(
            "#30=AXIS2_PLACEMENT_3D('',#32,#33,#34);
#31=AXIS1_PLACEMENT('',#32,#33);
#32=CARTESIAN_POINT('',{at});
#33=DIRECTION('',{z});
#34=DIRECTION('',{x});
"
        )
    }

    /// Where the point `p` of its own frame is, in the file's unit.
    fn point(self, p: [f64; 3]) -> [f64; 3] {
        let d = self.direction(p);
        [0, 1, 2].map(|k| self.at[k] + d[k])
    }

    /// The direction `p` of its own frame.
    fn direction(self, p: [f64; 3]) -> [f64; 3] {
        let unit = |v: [f64; 3]| {
            let l = v.iter().map(|c| c * c).sum::<f64>().sqrt();
            v.map(|c| c / l)
        };
        let (z, x) = (unit(self.z), unit(self.x));
        let y = [
            z[1] * x[2] - z[2] * x[1],
            z[2] * x[0] - z[0] * x[2],
            z[0] * x[1] - z[1] * x[0],
        ];
        [0, 1, 2].map(|k| p[0] * x[k] + p[1] * y[k] + p[2] * z[k])
    }
}

/// Three numbers as a file lists them.
fn list(v: [f64; 3]) -> String {
    format!("({:?},{:?},{:?})", v[0], v[1], v[2])
}

/// A box from `at` in the frame `place`, `size` along its axes, by its faces: the solid #`id` of the
/// entity type `kind`, on the 45 records that are next.
fn faceted(kind: &str, id: u64, place: Place, at: [f64; 3], size: [f64; 3]) -> String {
    // A corner is the bits of x, y and z at the far end; the faces run left about their normals.
    const FACES: [[u64; 4]; 6] = [
        [0, 4, 6, 2],
        [1, 3, 7, 5],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 2, 3, 1],
        [4, 5, 7, 6],
    ];
    let mut text = format!("#{id}={kind}('',#{});\n", id + 1);
    let of = |face: u64| id + 10 + 6 * face;
    let faces: Vec<_> = (0..6).map(|f| format!("#{}", of(f))).collect();
    writeln!(text, "#{}=CLOSED_SHELL('',({}));", id + 1, faces.join(",")).unwrap();
    for corner in 0..8 {
        let far = |k: usize| f64::from(u32::from(corner >> k & 1 == 1));
        let p = place.point([0, 1, 2].map(|k| at[k] + size[k] * far(k)));
        writeln!(
            text,
            "#{}=CARTESIAN_POINT('',{});",
            id + 2 + corner,
            list(p)
        )
        .unwrap();
    }
    for (face, corners) in (0..).zip(FACES) {
        let (f, side) = (of(face), if face % 2 == 0 { -1.0 } else { 1.0 });
        let mut normal = [0.0; 3];
        normal[usize::try_from(face / 2).unwrap()] = side;
        let corners = corners.map(|c| format!("#{}", id + 2 + c));
        writeln!(
            text,
            "#{f}=FACE_SURFACE('',(#{}),#{},.T.);\n#{}=FACE_OUTER_BOUND('',#{},.T.);
#{}=POLY_LOOP('',({}));\n#{}=PLANE('',#{});
#{}=AXIS2_PLACEMENT_3D('',{},#{},$);\n#{}=DIRECTION('',{});",
            f + 1,
            f + 3,
            f + 1,
            f + 2,
            f + 2,
            corners.join(","),
            f + 3,
            f + 4,
            f + 4,
            corners[0],
            f + 5,
            f + 5,
            list(place.direction(normal))
        )
        .unwrap();
    }
    text
}

/// The assembly `whole` of `part` twice: at (100, 0, 0), and a quarter turn about z, 50 up.
const TWICE: &str = "#60=PRODUCT('whole','whole','',(#3));
#61=PRODUCT_DEFINITION_FORMATION('','',#60);
#62=PRODUCT_DEFINITION('design','',#61,#4);
#63=PRODUCT_DEFINITION_SHAPE('','',#62);
#64=SHAPE_DEFINITION_REPRESENTATION(#63,#65);
#65=SHAPE_REPRESENTATION('',(#66,#67,#68),#14);
#66=AXIS2_PLACEMENT_3D('',#69,$,$);
#67=AXIS2_PLACEMENT_3D('',#70,$,$);
#68=AXIS2_PLACEMENT_3D('',#71,#72,#73);
#69=CARTESIAN_POINT('',(0.,0.,0.));
#70=CARTESIAN_POINT('',(100.,0.,0.));
#71=CARTESIAN_POINT('',(0.,0.,50.));
#72=DIRECTION('',(0.,0.,1.));
#73=DIRECTION('',(0.,1.,0.));
#74=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#62,#7,$);
#75=PRODUCT_DEFINITION_SHAPE('','',#74);
#76=ITEM_DEFINED_TRANSFORMATION('','',#66,#67);
#77=(REPRESENTATION_RELATIONSHIP('','',#20,#65)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#76)\
SHAPE_REPRESENTATION_RELATIONSHIP());
#78=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#77,#75);
#79=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#62,#7,$);
#80=PRODUCT_DEFINITION_SHAPE('','',#79);
#81=ITEM_DEFINED_TRANSFORMATION('','',#66,#68);
#82=(REPRESENTATION_RELATIONSHIP('','',#20,#65)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#81)\
SHAPE_REPRESENTATION_RELATIONSHIP());
#83=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#82,#80);
";

/// A colour #50 of the item #40.
const RED: &str = "#50=STYLED_ITEM('',(#51),#40);
#51=PRESENTATION_STYLE_ASSIGNMENT((#52));
#52=SURFACE_STYLE_USAGE(.BOTH.,#53);
#53=SURFACE_SIDE_STYLE('',(#54));
#54=SURFACE_STYLE_FILL_AREA(#55);
#55=FILL_AREA_STYLE('',(#56));
#56=FILL_AREA_STYLE_COLOUR('',#57);
#57=COLOUR_RGB('red',1.,0.,0.);
";

fn exchange(text: &str) -> Exchange {
    match parse(text) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{text}", e.one_line()),
    }
}

/// The import of `text`.
fn read(text: &str) -> Import {
    run(|cx| import(&exchange(text), &ReadOptions::default(), cx)).unwrap()
}

/// The groups of a report's unused records: name, number, first record.
fn unused(report: &ImportReport) -> Vec<(&str, usize, u64)> {
    let of = report.warnings.iter().filter_map(|w| match w {
        ImportWarning::Unused { what, count, first } => Some((what.as_str(), *count, *first)),
        _ => None,
    });
    of.collect()
}

fn measure(b: &Brep) -> Mass {
    mass(
        b,
        &MassSpec::new(RelAccuracy::new(1e-11).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// A solid and what it has to be, in the file's unit and in the frame it is placed in.
struct Row {
    /// What it is.
    what: String,
    /// Its record #40 with [`NAME`] for the name, and those it needs beside that and #30 to #34 of
    /// its [`Place`].
    records: Box<dyn Fn(Place) -> String>,
    faces: usize,
    volume: f64,
    area: f64,
    centroid: [f64; 3],
}

/// The name of the solid of a [`Row`].
const NAME: &str = "the body";

/// How far a measure may be from its formula, relative to it: the integration's 1e-11 and the
/// roundings of a body a few inches from the origin.
const NEAR: f64 = 1e-10;

fn near(got: f64, want: f64, size: f64, what: &str) {
    assert!(
        (got - want).abs() <= NEAR * size,
        "{what}: {got} for {want}"
    );
}

/// Writes `body`, one that was read and has `faces` faces, as an exact body, red and with a face
/// named, and reads it again: the same solid in the same place, as sound as the first. A
/// `MANIFOLD_SOLID_BREP` has one outer shell, so one of several lumps comes back as a body for each.
fn comes_back(body: &Brep, faces: usize, what: &str) {
    let red = Colour::opaque([1.0, 0.0, 0.0]).unwrap();
    let opts = WriteOptions::default().naming_faces(body.faces().take(1).map(|f| FaceName {
        part: 0,
        body: 0,
        face: f.id(),
        name: "a face".to_owned(),
    }));
    let of = Body {
        colour: Some(&red),
        ..Body::new(NAME, body)
    };
    let text = run(|cx| write_bodies("part", &[of], &opts, cx)).unwrap();
    let text = text.into_parts().0.text;
    let (ex, got) = (exchange(&text), read(&text));
    assert!(got.read.skipped.is_empty(), "{what}: {:?}", got.read);
    assert!(got.unbuilt.is_empty(), "{what}: {:?}", got.unbuilt);
    assert_eq!(got.built.len(), body.lumps().count(), "{what}");
    let looks = scx_step::presentation::presentation(&ex);
    let (mut volume, mut area, mut moment, mut count) = (0.0, 0.0, Vec3::ZERO, 0);
    for b in &got.built {
        assert_eq!(&b.name[..], NAME, "{what}");
        assert_eq!(looks.styles[&b.entity].colour, [1.0, 0.0, 0.0], "{what}");
        assert_eq!(b.body.lumps().count(), 1, "{what}");
        assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings);
        let full = run(|cx| check(&b.body, cx, Scope::Full)).unwrap();
        assert!(full.list.is_empty(), "{what}: {full:?}");
        assert!(full.undecided.is_empty(), "{what}: {full:?}");
        let is = measure(&b.body);
        count += b.body.faces().count();
        volume += is.volume;
        area += is.area;
        moment += (is.centroid().unwrap() - Point3::ORIGIN) * is.volume;
    }
    let records = ex.in_id_order();
    let named = records.iter().filter(|(_, e)| {
        e.record("ADVANCED_FACE")
            .is_some_and(|p| p[0].as_str() == Some("a face"))
    });
    assert_eq!(named.count(), 1, "{what}");
    assert_eq!(count, faces, "{what}");
    let was = measure(body);
    near(volume, was.volume, was.volume, &format!("{what}: volume"));
    near(area, was.area, was.area, &format!("{what}: area"));
    let centre = was.centroid().unwrap() - Point3::ORIGIN;
    near(
        (moment / volume - centre).length(),
        0.0,
        100.0,
        &format!("{what}: centroid"),
    );
}

/// Reads `row` in each unit, plain and turned, alone and in an assembly: one body, red and with
/// its name, as large as it has to be and where, and no finding of the full check; and written
/// and read again the same.
fn holds(row: &Row) {
    holds_in("SHAPE_REPRESENTATION", row);
}

/// As [`holds`], listed by a representation of the entity type `kind`.
fn holds_in(kind: &str, row: &Row) {
    let what = &format!("{} in a {kind}", row.what);
    for unit in [Unit::Mm, Unit::Inch] {
        for place in [PLAIN, TURNED] {
            let records = format!("{}{}\n{RED}", place.records(), (row.records)(place));
            let alone = part(unit, "#40", &records);
            let twice = part(unit, "#40", &format!("{records}{TWICE}"));
            for (text, whole) in [(alone, false), (twice, true)] {
                let text = text.replace("#20=SHAPE_REPRESENTATION(", &format!("#20={kind}("));
                let ex = exchange(&text);
                let got = read(&text);
                let what = format!("{what} in {unit:?}, {place:?}, in an assembly: {whole}");
                assert!(
                    got.read.skipped.is_empty(),
                    "{what}: {:?}",
                    got.read.skipped
                );
                assert!(got.unbuilt.is_empty(), "{what}: {:?}", got.unbuilt);
                assert_eq!(got.read.report.warnings, [], "{what}");
                // The body, its name, its colour.
                let [b] = &got.built[..] else {
                    panic!("{what}: {} bodies", got.built.len());
                };
                assert_eq!((b.entity, &b.name[..]), (40, NAME), "{what}");
                // What it was made from is what the file has, with the swept area or face and the
                // axis as written, also where the build needed another frame.
                let units = got.read.bodies[0].context.units;
                let reader = scx_p21::part42::read::Reader::new(&ex, units);
                let (entity, solid) = match reader.solid(40).unwrap() {
                    Solid::Csg { root } => (root, reader.solid(root).unwrap()),
                    solid => (40, solid),
                };
                let source = b.source_solid.as_deref().unwrap();
                assert_eq!((source.entity, source.solid), (entity, solid), "{what}");
                assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
                assert_eq!((&b.notes[..], &b.raised[..]), (&[][..], &[][..]), "{what}");
                let looks = scx_step::presentation::presentation(&ex);
                assert_eq!(looks.styles[&40].colour, [1.0, 0.0, 0.0], "{what}");
                // Sound.
                assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings);
                let full = run(|cx| check(&b.body, cx, Scope::Full)).unwrap();
                assert!(full.list.is_empty(), "{what}: {full:?}");
                assert!(full.undecided.is_empty(), "{what}: {full:?}");
                // Its size and place.
                assert_eq!(b.body.faces().count(), row.faces, "{what}");
                let (m, mm) = (measure(&b.body), unit.mm());
                let (volume, area) = (row.volume * mm * mm * mm, row.area * mm * mm);
                source::fits(&source.solid, &m, &what);
                near(m.volume, volume, volume, &format!("{what}: volume"));
                near(m.area, area, area, &format!("{what}: area"));
                let centre = place.point(row.centroid).map(|c| c * mm);
                let c = m.centroid().unwrap();
                for (got, want) in [c.x, c.y, c.z].into_iter().zip(centre) {
                    near(got, want, 100.0 * mm, &format!("{what}: centroid"));
                }
                if matches!(
                    source.solid,
                    Solid::Extruded { .. } | Solid::Revolved { .. }
                ) {
                    swept::writing::never_another_body(&ex, &got, &what);
                }
                if matches!(source.solid, Solid::Boolean { .. } | Solid::Replica { .. }) {
                    tree_export::never_another_body(&ex, &got, &what);
                }
                if !whole {
                    comes_back(&b.body, row.faces, &format!("{what}, written"));
                }
                // Its part, and where that is.
                let tree = &got.read.products;
                let names: Vec<_> = tree
                    .placed
                    .iter()
                    .map(|p| &tree.parts[tree.instances[p.instance].part].name[..])
                    .collect();
                let at: Vec<Point3> = tree
                    .placements_of(b.entity)
                    .map(|p| p.world.placed().unwrap().apply(c))
                    .collect();
                let [x, y, z] = centre;
                let want = if whole {
                    vec![[x + 100.0 * mm, y, z], [-y, x, z + 50.0 * mm]]
                } else {
                    vec![[x, y, z]]
                };
                assert_eq!(names, vec!["part"; want.len()], "{what}");
                for (at, want) in at.iter().zip(want) {
                    for (got, want) in [at.x, at.y, at.z].into_iter().zip(want) {
                        near(got, want, 100.0 * mm, &format!("{what}: placed"));
                    }
                }
            }
        }
    }
}
