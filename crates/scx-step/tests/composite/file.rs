// Written for solidcorex. Apache-2.0.
//! A composite plate as the text of a file, record by record from the practice's figures.

use std::fmt::Write as _;

use scx_p21::{Exchange, parse};
use scx_step::composite::{Composites, read};
use scx_step::{Imported, ReadOptions};

/// The units and contexts every file starts with: #1 to #12.
/// #4 is the context in millimetres and degrees; #9 is the inch, #10 the degree.
const START: &str = "\
#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#3=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#10,#3))REPRESENTATION_CONTEXT('',''));
#5=APPLICATION_CONTEXT('managed model based 3d engineering');
#6=PRODUCT_CONTEXT('',#5,'mechanical');
#7=PRODUCT_DEFINITION_CONTEXT('part definition',#5,'design');
#8=(LENGTH_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1));
#9=(CONVERSION_BASED_UNIT('INCH',#8)LENGTH_UNIT()NAMED_UNIT(#11));
#10=(CONVERSION_BASED_UNIT('DEGREE',#12)NAMED_UNIT(#11)PLANE_ANGLE_UNIT());
#11=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);
#12=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.0174532925199432957),#2);
";

/// A file being written.
pub(crate) struct File {
    pub text: String,
    next: u64,
}

impl File {
    pub(crate) fn new() -> Self {
        Self {
            text: START.to_owned(),
            next: 20,
        }
    }

    /// Adds `#n=record;` and gives its id.
    pub(crate) fn add(&mut self, record: impl AsRef<str>) -> u64 {
        let id = self.next;
        self.next += 1;
        writeln!(self.text, "#{id}={};", record.as_ref()).unwrap();
        id
    }

    /// A product of the category `category`, and the definition of it: (formation, definition).
    pub(crate) fn product(&mut self, name: &str, category: &str) -> (u64, u64) {
        let p = self.add(format!("PRODUCT('{name}','{name}','',(#6))"));
        self.add(format!(
            "PRODUCT_RELATED_PRODUCT_CATEGORY('{category}','',(#{p}))"
        ));
        let f = self.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{p})"));
        (f, self.definition("PRODUCT_DEFINITION", "design", "", f))
    }

    /// A product definition of kind `kind`.
    pub(crate) fn definition(&mut self, kind: &str, id: &str, about: &str, of: u64) -> u64 {
        self.add(format!("{kind}('{id}','{about}',#{of},#7)"))
    }

    /// `parent` uses `child`.
    pub(crate) fn uses(&mut self, parent: u64, child: u64) -> u64 {
        self.uses_in(parent, child, "")
    }

    pub(crate) fn uses_in(&mut self, parent: u64, child: u64, zone: &str) -> u64 {
        let n = self.next;
        self.add(format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('{n}','','{zone}',#{parent},#{child},$)"
        ))
    }

    pub(crate) fn made_from(&mut self, made: u64, from: u64) -> u64 {
        let q = self.add("MEASURE_WITH_UNIT(COUNT_MEASURE(1.),#3)");
        let n = self.next;
        self.add(format!(
            "MAKE_FROM_USAGE_OPTION('{n}','','',#{made},#{from},1,'',#{q})"
        ))
    }

    /// The property `name` of `of`, given by representation `rep`.
    pub(crate) fn property(&mut self, name: &str, of: u64, rep: u64) {
        let p = self.add(format!("PROPERTY_DEFINITION('{name}','',#{of})"));
        self.add(format!("PROPERTY_DEFINITION_REPRESENTATION(#{p},#{rep})"));
    }

    /// The thickness of `of`, `value` of the unit `#unit`.
    pub(crate) fn thickness(&mut self, of: u64, value: f64, unit: u64) {
        let m = self.add(format!(
            "MEASURE_REPRESENTATION_ITEM('thickness',LENGTH_MEASURE({value:?}),#{unit})"
        ));
        let rep = self.add(format!("REPRESENTATION('thickness',(#{m}),#4)"));
        self.property("thickness", of, rep);
    }

    pub(crate) fn point(&mut self, p: [f64; 3]) -> u64 {
        let [x, y, z] = p;
        self.add(format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}))"))
    }

    pub(crate) fn direction(&mut self, d: [f64; 3]) -> u64 {
        let [x, y, z] = d;
        self.add(format!("DIRECTION('',({x:?},{y:?},{z:?}))"))
    }

    /// The basis of table `table` whose one item is `item`.
    pub(crate) fn basis(&mut self, table: u64, item: u64) -> u64 {
        let rob = self.add(format!("REINFORCEMENT_ORIENTATION_BASIS('',(#{item}),#4)"));
        self.property("basis", table, rob);
        rob
    }

    /// A placement at the origin, its Z up and its X at `degrees` from X, as the basis of
    /// `table`.
    pub(crate) fn cartesian(&mut self, table: u64, degrees: f64) -> u64 {
        let a = degrees.to_radians();
        let o = self.point([0.0; 3]);
        let z = self.direction([0.0, 0.0, 1.0]);
        #[allow(clippy::disallowed_methods)]
        let x = self.direction([a.cos(), a.sin(), 0.0]);
        let item = self.add(format!(
            "(AXIS2_PLACEMENT_3D(#{z},#{x})CARTESIAN_11()GEOMETRIC_REPRESENTATION_ITEM()\
             PLACEMENT(#{o})REPRESENTATION_ITEM('main'))"
        ));
        self.basis(table, item)
    }

    /// The angle of `ply`, measured from `basis`.
    pub(crate) fn angle(&mut self, ply: u64, degrees: f64, basis: u64) -> u64 {
        let m = self.add(format!(
            "MEASURE_REPRESENTATION_ITEM('{degrees}',PLANE_ANGLE_MEASURE({degrees:?}),#10)"
        ));
        let rep = self.add(format!("PLY_ANGLE_REPRESENTATION('',(#{m}),#4)"));
        self.property("orientation", ply, rep);
        self.add(format!("PLY_ORIENTATION_ANGLE('','',#{basis},#{rep})"));
        rep
    }

    /// The representation `rep` as the shape aspect `name` of `of`.
    pub(crate) fn aspect(&mut self, of: u64, name: &str, rep: u64) -> u64 {
        let pds = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{of})"));
        let a = self.add(format!("SHAPE_ASPECT('{name}','',#{pds},.T.)"));
        let p = self.add(format!("PROPERTY_DEFINITION('','',#{a})"));
        self.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{p},#{rep})"));
        a
    }

    /// The representation `rep` as the shape of `of`.
    pub(crate) fn shape(&mut self, of: u64, rep: u64) {
        let pds = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{of})"));
        self.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
    }

    /// The plane at height `z`.
    pub(crate) fn plane(&mut self, name: &str, z: f64) -> u64 {
        let o = self.point([0.0, 0.0, z]);
        let up = self.direction([0.0, 0.0, 1.0]);
        let x = self.direction([1.0, 0.0, 0.0]);
        let a = self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{up},#{x})"));
        self.add(format!("PLANE('{name}',#{a})"))
    }

    /// A surface model of the rectangle from the origin to (x, y) at height `z`.
    pub(crate) fn sheet(&mut self, [x, y]: [f64; 2], z: f64) -> u64 {
        let corners = [[0.0, 0.0, z], [x, 0.0, z], [x, y, z], [0.0, y, z]];
        let points = corners.map(|c| self.point(c));
        let vertices = points.map(|p| self.add(format!("VERTEX_POINT('',#{p})")));
        let mut edges = Vec::new();
        for i in 0..4 {
            let j = (i + 1) % 4;
            let d = [0, 1, 2].map(|k| corners[j][k] - corners[i][k]);
            let d = self.direction(d);
            let v = self.add(format!("VECTOR('',#{d},1.)"));
            let l = self.add(format!("LINE('',#{},#{v})", points[i]));
            let e = self.add(format!(
                "EDGE_CURVE('',#{},#{},#{l},.T.)",
                vertices[i], vertices[j]
            ));
            edges.push(self.add(format!("ORIENTED_EDGE('',*,*,#{e},.T.)")));
        }
        let [a, b, c, d] = edges[..] else {
            panic!("four edges")
        };
        let l = self.add(format!("EDGE_LOOP('',(#{a},#{b},#{c},#{d}))"));
        let bound = self.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        let plane = self.plane("", z);
        let f = self.add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"));
        let s = self.add(format!("OPEN_SHELL('',(#{f}))"));
        self.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{s}))"))
    }

    /// The sheet model `model` in a representation of a ply's laid shape.
    pub(crate) fn laid(&mut self, model: u64) -> u64 {
        self.add(format!(
            "(COMPOSITE_SHEET_REPRESENTATION()MANIFOLD_SURFACE_SHAPE_REPRESENTATION()\
             REPRESENTATION('',(#{model}),#4)SHAPE_REPRESENTATION())"
        ))
    }

    /// The base surface of `table`: the plane at 0, the material above it.
    pub(crate) fn base(&mut self, table: u64) {
        let plane = self.plane("base_surface", 0.0);
        let up = self.direction([0.0, 0.0, 1.0]);
        let rep = self.add(format!("SHAPE_REPRESENTATION('',(#{plane},#{up}),#4)"));
        self.aspect(table, "base surface", rep);
    }

    /// The whole text of the file in `schema`.
    pub(crate) fn whole(&self) -> String {
        format!(
            "ISO-10303-21;\nHEADER;\n\
             FILE_DESCRIPTION(('CAx-IF Rec.Pracs.---Composite Materials---4.4---2025-12-03'),'2;1');\n\
             FILE_NAME('','',(''),(''),'','','');\n\
             FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 7 1 4 }}'));\n\
             ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.text
        )
    }

    pub(crate) fn exchange(&self) -> Exchange {
        parse(&self.whole()).unwrap().exchange
    }

    pub(crate) fn composites(&self) -> Composites {
        read(&self.exchange(), &ReadOptions::default())
    }

    pub(crate) fn imported(&self) -> Imported {
        scx_step::read(&self.exchange(), &ReadOptions::default()).unwrap()
    }

    /// [`Self::imported`] by the numbers of 0.8.0.
    pub(crate) fn imported_as_0_8(&self) -> Imported {
        let old = ReadOptions::default().numbering_by(scx_step::Numbering::V0_8);
        scx_step::read(&self.exchange(), &old).unwrap()
    }
}

/// What a layer of [`plate`] is.
#[derive(Clone, Copy)]
pub(crate) struct Layer {
    /// `ply` or `processed_core`.
    pub category: &'static str,
    /// The angle in degrees.
    pub angle: f64,
    /// The thickness, in the unit `unit`.
    pub thickness: f64,
    /// `#1` for millimetres, `#9` for inches.
    pub unit: u64,
    /// The sequence it is in.
    pub sequence: usize,
}

/// A ply of 0.125 mm.
pub(crate) const fn ply(angle: f64, sequence: usize) -> Layer {
    Layer {
        category: "ply",
        angle,
        thickness: 0.125,
        unit: 1,
        sequence,
    }
}

/// The records of a plate that the tests change.
pub(crate) struct Plate {
    pub file: File,
    pub formation: u64,
    pub part: u64,
    pub table: u64,
    pub sequences: Vec<u64>,
    pub plies: Vec<u64>,
}

/// A plate of 200 × 100 mm with a laid sheet for every layer and a table of `kind`
/// (`PLY_LAMINATE` or `COMPOSITE_ASSEMBLY`), its basis turned by `turned` degrees. The part's own
/// shape is one sheet.
pub(crate) fn plate(kind: &str, layers: &[Layer], turned: f64) -> Plate {
    let mut f = File::new();
    let (formation, part) = f.product("plate", &kind.to_lowercase());
    let own = f.sheet([200.0, 100.0], 0.0);
    let rep = f.add(format!(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('plate',(#{own}),#4)"
    ));
    f.shape(part, rep);
    let table = f.definition(&format!("{kind}_TABLE"), "table 1", "", formation);
    f.made_from(part, table);
    f.base(table);
    let basis = f.cartesian(table, turned);
    let (_, tape) = f.product("carbon tape", "filament_assembly");
    let (_, honeycomb) = f.product("honeycomb", "stock_core");
    let (mut sequences, mut plies) = (Vec::new(), Vec::new());
    let mut z = 0.0;
    for (i, l) in layers.iter().enumerate() {
        if sequences.is_empty() || layers[i - 1].sequence != l.sequence {
            let n = sequences.len() + 1;
            let s = f.definition(
                &format!("{kind}_SEQUENCE_DEFINITION"),
                &format!("sequence {n}"),
                "",
                formation,
            );
            f.uses(sequences.last().copied().unwrap_or(table), s);
            sequences.push(s);
        }
        let (_, d) = f.product(&format!("P{}", i + 1), l.category);
        f.uses(sequences[sequences.len() - 1], d);
        f.made_from(d, if l.category == "ply" { tape } else { honeycomb });
        f.thickness(d, l.thickness, l.unit);
        f.angle(d, l.angle, basis);
        let model = f.sheet([200.0, 100.0], z);
        let rep = f.laid(model);
        f.aspect(d, "laid ply shape", rep);
        plies.push(d);
        z += l.thickness;
    }
    Plate {
        file: f,
        formation,
        part,
        table,
        sequences,
        plies,
    }
}

/// Plies of 0.125 mm at 0°, 45°, −45° and 90°, each in a sequence of its own.
pub(crate) const FOUR: [Layer; 4] = [ply(0.0, 0), ply(45.0, 1), ply(-45.0, 2), ply(90.0, 3)];
